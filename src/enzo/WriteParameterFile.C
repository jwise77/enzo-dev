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
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine writes the parameter file in the argument and sets parameters
//   based on it.

#include "preincludes.h"
#include <time.h>
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "EnzoChemicalRegistry.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"
#include "EnzoHydroConfig.h"
#include "typedefs.h"
#include "global_data.h"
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
int UpdateLocalDatabase(TopGridData &MetaData, int CurrentTimeID, char *dset_uuid, char *Filename);

int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL) {
  MustRefineParticlesMinimumMass *=
      enzo::pow(1 / (Real(MetaData.TopGridDims[0]) *
                     enzo::pow(Real(RefineBy), Real(MustRefineParticlesRefineToLevel))),
                3);

  int dim;

  /* Compute Units. */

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

    /* Change input physical parameters into real units */
    MustRefineParticlesMinimumMass *= massu;
    StarMakerOverDensityThreshold *= rhou;
    //  StarEnergyFeedbackRate = StarEnergyFeedbackRate/pow(LengthUnits,2)*pow(TimeUnits,3);

    if (SinkMergeDistance > 1.0)
      SinkMergeDistance *= lenu;
    DensityFloor *= rhou;
    TemperatureFloor *= tempu;
    IsothermalSoundSpeed *= velu;

    /*
    for (int i = 0; i < MAX_FLAGGING_METHODS; i++) {
      if (MinimumMassForRefinement[i] != FLOAT_UNDEFINED) {
  enzo::print("i = {}, MinMass = {:g}, massu = {:g}\n",i,MinimumMassForRefinement[i],massu);
  MinimumMassForRefinement[i] *= massu;
  enzo::print("i = {}, MinMass = {:g}\n",i,MinimumMassForRefinement[i]);
      }
    }
    */

    /* Check ReadParameterFile for the reason why this is commented out.
       - Ji-hoon Kim in Apr.2010 */
    /*
    if (!ComovingCoordinates && UsePhysicalUnit) {
      for (int i = 0; i < MAX_FLAGGING_METHODS; i++) {
  if (MinimumOverDensityForRefinement[i] != FLOAT_UNDEFINED)
    MinimumOverDensityForRefinement[i] *= rhou;
      }
    }
    */
  }

  /* write data to Parameter output file */

  /* write MetaData parameters */

  enzo::write_param(fptr, "InitialCycleNumber", MetaData.CycleNumber);
  enzo::write_param_full(fptr, "InitialTime", MetaData.Time);
  enzo::write_param(fptr, "InitialCPUTime", MetaData.CPUTime);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "CheckpointRestart", CheckpointRestart);
  enzo::write_param_full(fptr, "StopTime", MetaData.StopTime);
  enzo::write_param(fptr, "StopCycle", MetaData.StopCycle);
  enzo::write_param(fptr, "StopSteps", MetaData.StopSteps);
  enzo::write_param(fptr, "StopCPUTime", MetaData.StopCPUTime);
  enzo::write_param(fptr, "ResubmitOn", MetaData.ResubmitOn);
  enzo::write_param_if_set(fptr, "ResubmitCommand", MetaData.ResubmitCommand);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "MaximumTopGridTimeStep", MetaData.MaximumTopGridTimeStep);

  enzo::write_param(fptr, "TimeLastRestartDump", MetaData.TimeLastRestartDump);
  enzo::write_param(fptr, "dtRestartDump", MetaData.dtRestartDump);
  enzo::write_param_full(fptr, "TimeLastDataDump", MetaData.TimeLastDataDump);
  enzo::write_param_full(fptr, "dtDataDump", MetaData.dtDataDump);
  enzo::write_param_full(fptr, "TimeLastHistoryDump", MetaData.TimeLastHistoryDump);
  enzo::write_param_full(fptr, "dtHistoryDump", MetaData.dtHistoryDump);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "TracerParticleOn", TracerParticleOn);
  enzo::write_param(fptr, "TracerParticleOutputVelocity", TracerParticleOutputVelocity);
  enzo::write_param(fptr, "MonteCarloTracerParticlesOn", MCTracerParams.Enabled);
  if (MCTracerParams.Enabled) {
    enzo::write_param(fptr, "NumberOfMonteCarloTracerParticlesPerCell",
                      MCTracerParams.ParticlesPerCell);
    enzo::write_param(fptr, "MonteCarloTracerTargetMass", MCTracerParams.TargetPacketMass);
    enzo::write_param(fptr, "MonteCarloTracerTargetCount", MCTracerParams.TargetTotalCount);
    enzo::write_param_array(fptr, "MonteCarloTracerCreationLeftEdge",
                            MCTracerParams.CreationLeftEdge,
                            static_cast<std::size_t>(MetaData.TopGridRank));
    enzo::write_param_array(fptr, "MonteCarloTracerCreationRightEdge",
                            MCTracerParams.CreationRightEdge,
                            static_cast<std::size_t>(MetaData.TopGridRank));
    enzo::write_param(fptr, "MonteCarloTracerRecordHistory", MCTracerParams.RecordHistory);
    enzo::write_param(fptr, "NumberOfMonteCarloTracerParticleAttributes",
                      MCTracerParams.effective_num_attributes());
    enzo::write_param(fptr, "MonteCarloTracerParticlesAddToRestart", FALSE);
    enzo::write_param(fptr, "MonteCarloTracerIOFormat", MCTracerParams.IOFormat);
    enzo::write_param(fptr, "NumberOfMonteCarloTracerParticlesPerSupernova",
                      MCTracerParams.TracersPerSupernova);
    enzo::write_param(fptr, "MonteCarloTracerRandomSeed", MCTracerParams.RandomSeed);
  }

  enzo::write_param_full(fptr, "TimeLastTracerParticleDump", MetaData.TimeLastTracerParticleDump);
  enzo::write_param_full(fptr, "dtTracerParticleDump", MetaData.dtTracerParticleDump);
  enzo::write_param_full(fptr, "TimeLastInterpolatedDataDump",
                         MetaData.TimeLastInterpolatedDataDump);
  enzo::write_param_full(fptr, "dtInterpolatedDataDump", MetaData.dtInterpolatedDataDump);

  enzo::write_param_array(fptr, "NewMovieLeftEdge", MetaData.NewMovieLeftEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "NewMovieRightEdge", MetaData.NewMovieRightEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "MovieSkipTimestep", MovieSkipTimestep);
  enzo::write_param(fptr, "Movie3DVolumes", Movie3DVolumes);
  enzo::write_param(fptr, "MovieVertexCentered", MovieVertexCentered);
  enzo::write_param(fptr, "NewMovieParticleOn", NewMovieParticleOn);
  enzo::write_param_array(fptr, "MovieDataField", MovieDataField,
                          static_cast<std::size_t>(MAX_MOVIE_FIELDS));
  enzo::write_param(fptr, "NewMovieDumpNumber", NewMovieDumpNumber);
  enzo::write_param_if_set(fptr, "NewMovieName", NewMovieName);
  enzo::write_param(fptr, "MovieTimestepCounter", MetaData.MovieTimestepCounter);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "CycleLastRestartDump", MetaData.CycleLastRestartDump);
  enzo::write_param(fptr, "CycleSkipRestartDump", MetaData.CycleSkipRestartDump);
  enzo::write_param(fptr, "CycleLastDataDump", MetaData.CycleLastDataDump);
  enzo::write_param(fptr, "CycleSkipDataDump", MetaData.CycleSkipDataDump);
  enzo::write_param(fptr, "CycleLastHistoryDump", MetaData.CycleLastHistoryDump);
  enzo::write_param(fptr, "CycleSkipHistoryDump", MetaData.CycleSkipHistoryDump);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "PythonTopGridSkip", PythonTopGridSkip);
  enzo::write_param(fptr, "PythonSubcycleSkip", PythonSubcycleSkip);
  enzo::write_param(fptr, "PythonReloadScript", PythonReloadScript);
#ifdef USE_PYTHON
  enzo::write_param(fptr, "NumberOfPythonCalls", NumberOfPythonCalls);
  enzo::write_param(fptr, "NumberOfPythonTopGridCalls", NumberOfPythonTopGridCalls);
  enzo::write_param(fptr, "NumberOfPythonSubcycleCalls", NumberOfPythonSubcycleCalls);
#endif
#ifdef USE_LIBYT
  enzo::write_param(fptr, "NumberOfLibytCalls", NumberOfLibytCalls);
  enzo::write_param(fptr, "NumberOfLibytTopGridCalls", NumberOfLibytTopGridCalls);
  enzo::write_param(fptr, "NumberOfLibytSubcycleCalls", NumberOfLibytSubcycleCalls);
  enzo::write_param(fptr, "libyt_script_name", libyt_script_name);
  enzo::write_param(fptr, "libyt_fig_basename", libyt_fig_basename);
  enzo::write_param(fptr, "CycleSkipLibytCall", CycleSkipLibytCall);
  enzo::write_param(fptr, "CycleLastLibytCall", CycleLastLibytCall);
  enzo::write_param(fptr, "TimeLastLibytCall", TimeLastLibytCall);
  enzo::write_param(fptr, "dtLibytCall", dtLibytCall);
#endif

  enzo::write_param(fptr, "TimingCycleSkip", TimingCycleSkip);

  enzo::write_param(fptr, "CycleSkipGlobalDataDump", MetaData.CycleSkipGlobalDataDump);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "SubcycleNumber", MetaData.SubcycleNumber);
  enzo::write_param(fptr, "SubcycleSkipDataDump", MetaData.SubcycleSkipDataDump);
  enzo::write_param(fptr, "SubcycleLastDataDump", MetaData.SubcycleLastDataDump);
  enzo::write_param(fptr, "OutputFirstTimeAtLevel", MetaData.OutputFirstTimeAtLevel);
  enzo::write_param(fptr, "StopFirstTimeAtLevel", MetaData.StopFirstTimeAtLevel);
  enzo::write_param(fptr, "NumberOfOutputsBeforeExit", MetaData.NumberOfOutputsBeforeExit);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "OutputOnDensity", OutputOnDensity);
  enzo::write_param(fptr, "StartDensityOutputs", StartDensityOutputs);
  enzo::write_param(fptr, "CurrentDensityOutput", CurrentDensityOutput);
  enzo::write_param(fptr, "IncrementDensityOutput", IncrementDensityOutput);
  enzo::write_param(fptr, "StopFirstTimeAtDensity", StopFirstTimeAtDensity);
  enzo::write_param(fptr, "StopFirstTimeAtMetalEnrichedDensity",
                    StopFirstTimeAtMetalEnrichedDensity);
  enzo::write_param(fptr, "EnrichedMetalFraction", EnrichedMetalFraction);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "FileDirectedOutput", FileDirectedOutput);

  enzo::write_param(fptr, "HierarchyFileInputFormat", HierarchyFileInputFormat);
  enzo::write_param(fptr, "HierarchyFileOutputFormat", HierarchyFileOutputFormat);

  enzo::write_param(fptr, "RestartDumpNumber", MetaData.RestartDumpNumber);
  enzo::write_param(fptr, "DataDumpNumber", MetaData.DataDumpNumber);
  enzo::write_param(fptr, "TimeDumpNumber", MetaData.TimeDumpNumber);
  enzo::write_param(fptr, "HistoryDumpNumber", MetaData.HistoryDumpNumber);
  enzo::write_param(fptr, "TracerParticleDumpNumber", MetaData.TracerParticleDumpNumber);

  enzo::write_param_if_set(fptr, "RestartDumpName", MetaData.RestartDumpName);
  enzo::write_param_if_set(fptr, "DataDumpName", MetaData.DataDumpName);
  enzo::write_param_if_set(fptr, "TimeDumpName", MetaData.TimeDumpName);
  enzo::write_param_if_set(fptr, "HistoryDumpName", MetaData.HistoryDumpName);
  enzo::write_param_if_set(fptr, "TracerParticleDumpName", MetaData.TracerParticleDumpName);
  enzo::write_param_if_set(fptr, "RedshiftDumpName", MetaData.RedshiftDumpName);
  std::fputc('\n', fptr);

  enzo::write_param_if_set(fptr, "RestartDumpDir", MetaData.RestartDumpDir);
  enzo::write_param_if_set(fptr, "DataDumpDir", MetaData.DataDumpDir);
  enzo::write_param_if_set(fptr, "TimeDumpDir", MetaData.TimeDumpDir);
  enzo::write_param_if_set(fptr, "HistoryDumpDir", MetaData.HistoryDumpDir);
  enzo::write_param_if_set(fptr, "TracerParticleDumpDir", MetaData.TracerParticleDumpDir);
  if (MetaData.RedshiftDumpDir != NULL) {
    enzo::write_param(fptr, "RedshiftDumpDir", MetaData.RedshiftDumpDir);
    std::fputc('\n', fptr);
  }

  enzo::write_param_if_set(fptr, "LocalDir", MetaData.LocalDir);
  enzo::write_param_if_set(fptr, "GlobalDir", MetaData.GlobalDir);

  for (dim = 0; dim < MAX_CUBE_DUMPS; dim++)
    if (CubeDumps[dim] != NULL)
      enzo::write_param_indexed(fptr, "CubeDump", dim, CubeDumps[dim]);

  enzo::write_param(fptr, "NumberOfGhostZones", NumberOfGhostZones);
  enzo::write_param(fptr, "LoadBalancing", LoadBalancing);
  enzo::write_param(fptr, "ResetLoadBalancing", ResetLoadBalancing);
  enzo::write_param(fptr, "LoadBalancingMinLevel", LoadBalancingMinLevel);
  enzo::write_param(fptr, "LoadBalancingMaxLevel", LoadBalancingMaxLevel);
  enzo::lb::WriteLoadBalanceConfigParams(fptr, enzo::lb::GlobalLoadBalanceConfig());

  enzo::write_param(fptr, "ConductionDynamicRebuildHierarchy", ConductionDynamicRebuildHierarchy);
  enzo::write_param(fptr, "ConductionDynamicRebuildMinLevel", ConductionDynamicRebuildMinLevel);
  for (dim = 0; dim < MAX_DEPTH_OF_HIERARCHY; dim++) {
    if (RebuildHierarchyCycleSkip[dim] != 1) {
      enzo::write_param_indexed(fptr, "RebuildHierarchyCycleSkip", dim,
                                RebuildHierarchyCycleSkip[dim]);
    }
  }

  for (dim = 0; dim < MAX_TIME_ACTIONS; dim++)
    if (TimeActionType[dim] > 0) {
      enzo::write_param_indexed(fptr, "TimeActionType", dim, TimeActionType[dim]);
      if (ComovingCoordinates)
        enzo::write_param_indexed_full(fptr, "TimeActionRedshift", dim, TimeActionRedshift[dim]);
      else
        enzo::write_param_indexed_full(fptr, "TimeActionTime", dim, TimeActionTime[dim]);
      enzo::write_param_indexed(fptr, "TimeActionParameter", dim, TimeActionParameter[dim]);
    }

  enzo::write_param(fptr, "StaticHierarchy", MetaData.StaticHierarchy);

  enzo::write_param(fptr, "TopGridRank", MetaData.TopGridRank);
  enzo::write_param_array(fptr, "TopGridDimensions", MetaData.TopGridDims,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "TopGridGravityBoundary", MetaData.GravityBoundary);

#ifdef TRANSFER
  enzo::write_param_if_set(fptr, "RadHydroParamfile", MetaData.RadHydroParameterFname);
#endif
  enzo::write_param(fptr, "ImplicitProblem", ImplicitProblem);
#ifdef EMISSIVITY
  enzo::write_param(fptr, "StarMakerEmissivityField", StarMakerEmissivityField);
  enzo::write_param(fptr, "uv_param", uv_param);
#endif
  enzo::write_param(fptr, "RadiativeTransferFLD", RadiativeTransferFLD);

  enzo::write_param(fptr, "ParticleBoundaryType", MetaData.ParticleBoundaryType);
  enzo::print(fptr, "NumberOfParticles = {} (do not modify)\n", MetaData.NumberOfParticles);

  enzo::write_param(fptr, "CourantSafetyNumber", MetaData.CourantSafetyNumber);
  enzo::write_param(fptr, "PPMFlatteningParameter", MetaData.PPMFlatteningParameter);
  enzo::write_param(fptr, "PPMDiffusionParameter", MetaData.PPMDiffusionParameter);
  enzo::write_param(fptr, "PPMSteepeningParameter", MetaData.PPMSteepeningParameter);
  std::fputc('\n', fptr);

  /* write global Parameters */

  enzo::write_param(fptr, "ProblemType", ProblemType);
#ifdef NEW_PROBLEM_TYPES
  enzo::write_param_if_set(fptr, "ProblemTypeName", ProblemTypeName);
#endif
  enzo::write_param(fptr, "HydroMethod", HydroMethod);
  enzo::write_param(fptr, "huge_number", huge_number);
  enzo::write_param(fptr, "tiny_number", tiny_number);
  enzo::write_param(fptr, "Gamma", Gamma);
  enzo::write_param(fptr, "PressureFree", PressureFree);
  /* FDM: write FDM parameters */
  enzo::write_param(fptr, "QuantumPressure", QuantumPressure);
  enzo::write_param(fptr, "FDMCollapseAbsorbingBoundary", FDMCollapseAbsorbingBoundary);
  enzo::write_param(fptr, "FDMMass", FDMMass);

  enzo::write_param(fptr, "RefineBy", RefineBy);
  enzo::write_param(fptr, "MaximumRefinementLevel", MaximumRefinementLevel);
  enzo::write_param(fptr, "MaximumGravityRefinementLevel", MaximumGravityRefinementLevel);
  enzo::write_param(fptr, "MaximumParticleRefinementLevel", MaximumParticleRefinementLevel);
  enzo::write_param_array(fptr, "CellFlaggingMethod", CellFlaggingMethod,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));
  for (int i = 0; i < EnabledActiveParticlesCount; i++) {
    enzo::write_param(fptr, "AppendActiveParticleType",
                      EnabledActiveParticles[i]->particle_name.c_str());
  }  // This needs to be after CellFlaggingMethod to make sure must
  // refine active particles are configured correctly on restart.
  // There's probably a better way to do this.
  enzo::write_param(fptr, "ActiveParticleDensityThreshold", ActiveParticleDensityThreshold);
  enzo::write_param(fptr, "SmartStarAccretion", SmartStarAccretion);
  enzo::write_param(fptr, "SmartStarFeedback", SmartStarFeedback);
  enzo::write_param(fptr, "SmartStarEddingtonCap", SmartStarEddingtonCap);
  enzo::write_param(fptr, "SmartStarBHFeedback", SmartStarBHFeedback);
  enzo::write_param(fptr, "SmartStarBHRadiativeFeedback", SmartStarBHRadiativeFeedback);
  enzo::write_param(fptr, "SmartStarBHJetFeedback", SmartStarBHJetFeedback);
  enzo::write_param(fptr, "SmartStarBHThermalFeedback", SmartStarBHThermalFeedback);
  enzo::write_param(fptr, "SmartStarStellarRadiativeFeedback", SmartStarStellarRadiativeFeedback);
  enzo::write_param(fptr, "SmartStarFeedbackEnergyCoupling", SmartStarFeedbackEnergyCoupling);
  enzo::write_param(fptr, "SmartStarFeedbackJetsThresholdMass", SmartStarFeedbackJetsThresholdMass);
  enzo::write_param(fptr, "SmartStarJetVelocity", SmartStarJetVelocity);
  enzo::write_param(fptr, "SmartStarSuperEddingtonAdjustment", SmartStarSuperEddingtonAdjustment);
  enzo::write_param(fptr, "SmartStarSMSLifetime", SmartStarSMSLifetime);
  enzo::write_param(fptr, "FluxCorrection", FluxCorrection);
  enzo::write_param(fptr, "UseCoolingTimestep", UseCoolingTimestep);
  enzo::write_param(fptr, "CoolingTimestepSafetyFactor", CoolingTimestepSafetyFactor);
  enzo::write_param(fptr, "InterpolationMethod", InterpolationMethod);
  enzo::write_param(fptr, "ConservativeInterpolation", ConservativeInterpolation);
  enzo::write_param(fptr, "MinimumEfficiency", MinimumEfficiency);
  enzo::write_param(fptr, "SubgridSizeAutoAdjust", SubgridSizeAutoAdjust);
  enzo::write_param(fptr, "OptimalSubgridsPerProcessor", OptimalSubgridsPerProcessor);
  enzo::write_param(fptr, "OptimalStaticSubgridsPerProcessor", OptimalStaticSubgridsPerProcessor);
  enzo::write_param(fptr, "SubgridSizeAutoAdjustMinCells", SubgridSizeAutoAdjustMinCells);
  enzo::write_param(fptr, "SubgridSizeAutoAdjustMaxCells", SubgridSizeAutoAdjustMaxCells);
  enzo::write_param(fptr, "SubgridSizeAutoAdjustCoresPerUnit", SubgridSizeAutoAdjustCoresPerUnit);
  enzo::write_param(fptr, "RepartitionRootGridsOnRestart", RepartitionRootGridsOnRestart);
  enzo::write_param(fptr, "OptimalRootGridsPerComputeUnit", OptimalRootGridsPerComputeUnit);
  enzo::write_param(fptr, "MinimumSubgridEdge", MinimumSubgridEdge);
  enzo::write_param(fptr, "MaximumSubgridSize", MaximumSubgridSize);
  enzo::write_param(fptr, "CriticalGridRatio", CriticalGridRatio);

  enzo::write_param(fptr, "NumberOfBufferZones", NumberOfBufferZones);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "FastSiblingLocatorEntireDomain", FastSiblingLocatorEntireDomain);
  enzo::write_param(fptr, "MustRefineRegionMinRefinementLevel", MustRefineRegionMinRefinementLevel);
  enzo::write_param(fptr, "MetallicityRefinementMinLevel", MetallicityRefinementMinLevel);
  enzo::write_param(fptr, "MetallicityRefinementMinMetallicity",
                    MetallicityRefinementMinMetallicity);
  enzo::write_param(fptr, "MetallicityRefinementMinDensity", MetallicityRefinementMinDensity);

  enzo::write_param_array(fptr, "DomainLeftEdge", DomainLeftEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "DomainRightEdge", DomainRightEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "GridVelocity", GridVelocity,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "RefineRegionAutoAdjust", RefineRegionAutoAdjust);
  enzo::write_param_array(fptr, "RefineRegionLeftEdge", RefineRegionLeftEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "RefineRegionRightEdge", RefineRegionRightEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "MustRefineRegionLeftEdge", MustRefineRegionLeftEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "MustRefineRegionRightEdge", MustRefineRegionRightEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "RefineRegionTimeType", RefineRegionTimeType);
  enzo::write_param(fptr, "MustRefineRegionTimeType", MustRefineRegionTimeType);
  enzo::write_param_array(fptr, "MustRefineParticlesLeftEdge", MustRefineParticlesLeftEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "MustRefineParticlesRightEdge", MustRefineParticlesRightEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  std::fputc('\n', fptr);
  enzo::write_param_if_set(fptr, "RefineRegionFile", RefineRegionFile);
  enzo::write_param_if_set(fptr, "MustRefineRegionFile", MustRefineRegionFile);

  enzo::write_param(fptr, "UseCoolingRefineRegion", UseCoolingRefineRegion);
  enzo::write_param(fptr, "EvolveCoolingRefineRegion", EvolveCoolingRefineRegion);
  enzo::write_param_array(fptr, "CoolingRefineRegionLeftEdge", CoolingRefineRegionLeftEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "CoolingRefineRegionRightEdge", CoolingRefineRegionRightEdge,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "CoolingRefineRegionTimeType", CoolingRefineRegionTimeType);
  enzo::write_param_if_set(fptr, "CoolingRefineRegionFile", CoolingRefineRegionFile);

  std::fputc('\n', fptr);
  std::fputc('\n', fptr);

  enzo::write_param_if_set(fptr, "DatabaseLocation", DatabaseLocation);
  std::fputc('\n', fptr);
  std::fputc('\n', fptr);

  for (dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
    if (DataLabel[dim])
      enzo::write_param_indexed(fptr, "DataLabel", dim, DataLabel[dim]);
    if (DataUnits[dim])
      enzo::write_param_indexed(fptr, "DataUnits", dim, DataUnits[dim]);
    if (DataLabel[dim]) {
      if ((strstr(DataLabel[dim], "Density") != NULL) ||
          (strstr(DataLabel[dim], "Colour") != NULL)) {
        if (strstr(DataLabel[dim], "CR") != NULL) {
          enzo::write_param_indexed(fptr, "#DataCGSConversionFactor", dim,
                                    VelocityUnits * VelocityUnits * DensityUnits);
        } else {
          enzo::write_param_indexed(fptr, "#DataCGSConversionFactor", dim, DensityUnits);
        }
      }
      if (strstr(DataLabel[dim], "velocity") != NULL) {
        enzo::write_param_indexed_full(fptr, "#DataCGSConversionFactor", dim, VelocityUnits);
      }
    }
  }
  enzo::write_param_full(fptr, "#TimeUnits", TimeUnits);
  enzo::write_param_full(fptr, "#TemperatureUnits", TemperatureUnits);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "UniformGravity", UniformGravity);
  enzo::write_param(fptr, "UniformGravityDirection", UniformGravityDirection);
  enzo::write_param_array(fptr, "UniformGravityConstant", UniformGravityConstant, 3);

  enzo::write_param(fptr, "PointSourceGravity", PointSourceGravity);
  enzo::write_param_array(fptr, "PointSourceGravityPosition", PointSourceGravityPosition,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "PointSourceGravityConstant", PointSourceGravityConstant);
  enzo::write_param(fptr, "PointSourceGravityCoreRadius", PointSourceGravityCoreRadius);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "DiskGravity", DiskGravity);
  enzo::write_param_array(fptr, "DiskGravityPosition", DiskGravityPosition,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "DiskGravityAngularMomentum", DiskGravityAngularMomentum,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "DiskGravityStellarDiskMass", DiskGravityStellarDiskMass);
  enzo::write_param(fptr, "DiskGravityStellarDiskScaleHeightR", DiskGravityStellarDiskScaleHeightR);
  enzo::write_param(fptr, "DiskGravityStellarDiskScaleHeightz", DiskGravityStellarDiskScaleHeightz);
  enzo::write_param(fptr, "DiskGravityStellarBulgeMass", DiskGravityStellarBulgeMass);
  enzo::write_param(fptr, "DiskGravityStellarBulgeR", DiskGravityStellarBulgeR);
  enzo::write_param(fptr, "DiskGravityDarkMatterUseNFW", DiskGravityDarkMatterUseNFW);
  enzo::write_param(fptr, "DiskGravityDarkMatterMass", DiskGravityDarkMatterMass);
  enzo::write_param(fptr, "DiskGravityDarkMatterConcentration", DiskGravityDarkMatterConcentration);
  enzo::write_param(fptr, "DiskGravityDarkMatterUseB95", DiskGravityDarkMatterUseB95);
  enzo::write_param(fptr, "DiskGravityDarkMatterR", DiskGravityDarkMatterR);
  enzo::write_param(fptr, "DiskGravityDarkMatterDensity", DiskGravityDarkMatterDensity);

  enzo::write_param(fptr, "ExternalGravity", ExternalGravity);
  enzo::write_param(fptr, "ExternalGravityConstant", ExternalGravityConstant);
  enzo::write_param(fptr, "ExternalGravityRadius", ExternalGravityRadius);
  enzo::write_param(fptr, "ExternalGravityDensity", ExternalGravityDensity);
  enzo::write_param_array(fptr, "ExternalGravityPosition", ExternalGravityPosition,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "ExternalGravityOrientation", ExternalGravityOrientation,
                          static_cast<std::size_t>(MetaData.TopGridRank));

  enzo::write_param(fptr, "SelfGravity", SelfGravity);
  enzo::write_param(fptr, "SelfGravityGasOff", SelfGravityGasOff);
  enzo::write_param(fptr, "AccretionKernal", AccretionKernal);
  enzo::write_param(fptr, "GravitationalConstant", GravitationalConstant);
  enzo::write_param(fptr, "ComputePotential", ComputePotential);
  enzo::write_param(fptr, "PotentialIterations", PotentialIterations);
  enzo::write_param(fptr, "WritePotential", WritePotential);
  enzo::write_param(fptr, "ParticleSubgridDepositMode", ParticleSubgridDepositMode);
  enzo::write_param(fptr, "WriteAcceleration", WriteAcceleration);

  enzo::write_param(fptr, "InlineHaloFinder", InlineHaloFinder);
  enzo::write_param(fptr, "HaloFinderSubfind", HaloFinderSubfind);
  enzo::write_param(fptr, "HaloFinderCycleSkip", HaloFinderCycleSkip);
  enzo::write_param(fptr, "HaloFinderRunAfterOutput", HaloFinderRunAfterOutput);
  enzo::write_param(fptr, "HaloFinderOutputParticleList", HaloFinderOutputParticleList);
  enzo::write_param(fptr, "HaloFinderMinimumSize", HaloFinderMinimumSize);
  enzo::write_param(fptr, "HaloFinderLinkingLength", HaloFinderLinkingLength);
  enzo::write_param(fptr, "HaloFinderTimestep", HaloFinderTimestep);
  enzo::write_param(fptr, "HaloFinderLastTime", HaloFinderLastTime);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "GalaxySimulationRPSWind", GalaxySimulationRPSWind);
  enzo::write_param(fptr, "GalaxySimulationRPSWindShockSpeed", GalaxySimulationRPSWindShockSpeed);
  enzo::write_param(fptr, "GalaxySimulationRPSWindDelay", GalaxySimulationRPSWindDelay);
  enzo::write_param(fptr, "GalaxySimulationRPSWindDensity", GalaxySimulationRPSWindDensity);
  enzo::write_param(fptr, "GalaxySimulationRPSWindTotalEnergy", GalaxySimulationRPSWindTotalEnergy);
  enzo::write_param(fptr, "GalaxySimulationRPSWindPressure", GalaxySimulationRPSWindPressure);
  enzo::write_param_array(fptr, "GalaxySimulationRPSWindVelocity", GalaxySimulationRPSWindVelocity,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param(fptr, "GalaxySimulationPreWindDensity", GalaxySimulationPreWindDensity);
  enzo::write_param(fptr, "GalaxySimulationPreWindTotalEnergy", GalaxySimulationPreWindTotalEnergy);
  enzo::write_param_array(fptr, "GalaxySimulationPreWindVelocity", GalaxySimulationPreWindVelocity,
                          static_cast<std::size_t>(MetaData.TopGridRank));

  enzo::write_param(fptr, "DualEnergyFormalism", DualEnergyFormalism);
  enzo::write_param(fptr, "DualEnergyFormalismEta1", DualEnergyFormalismEta1);
  enzo::write_param(fptr, "DualEnergyFormalismEta2", DualEnergyFormalismEta2);
  enzo::write_param(fptr, "ParticleCourantSafetyNumber", ParticleCourantSafetyNumber);
  std::fputc('\n', fptr);
  enzo::write_param(fptr, "RootGridCourantSafetyNumber", RootGridCourantSafetyNumber);
  std::fputc('\n', fptr);
  enzo::write_param(fptr, "RandomForcing", RandomForcing);
  enzo::write_param_full(fptr, "RandomForcingEdot", RandomForcingEdot);
  enzo::write_param(fptr, "RandomForcingMachNumber", RandomForcingMachNumber);
  enzo::write_param(fptr, "DrivenFlowProfile", DrivenFlowProfile);
  if (DrivenFlowProfile)
    Forcing.WriteParameters(fptr);
  enzo::write_param(fptr, "UseSGSModel", UseSGSModel);
  enzo::write_param(fptr, "SGSFilterWidth", SGSFilterWidth);
  enzo::write_param(fptr, "SGSFilterStencil", SGSFilterStencil);
  enzo::write_param_array(fptr, "SGSFilterWeights", SGSFilterWeights, 4);
  enzo::write_param(fptr, "SGScoeffERS2M2Star", SGScoeffERS2M2Star);
  enzo::write_param(fptr, "SGScoeffEVStarEnS2Star", SGScoeffEVStarEnS2Star);
  enzo::write_param(fptr, "SGScoeffEnS2StarTrace", SGScoeffEnS2StarTrace);
  enzo::write_param(fptr, "SGScoeffNLemfCompr", SGScoeffNLemfCompr);
  enzo::write_param(fptr, "SGScoeffNLu", SGScoeffNLu);
  enzo::write_param(fptr, "SGScoeffNLuNormedEnS2Star", SGScoeffNLuNormedEnS2Star);
  enzo::write_param(fptr, "SGScoeffNLb", SGScoeffNLb);
  enzo::write_param(fptr, "SGScoeffSSu", SGScoeffSSu);
  enzo::write_param(fptr, "SGScoeffSSb", SGScoeffSSb);
  enzo::write_param(fptr, "SGScoeffSSemf", SGScoeffSSemf);
  enzo::write_param(fptr, "use_grackle", use_grackle);
  enzo::write_param(fptr, "RadiativeCooling", RadiativeCooling);
  enzo::write_param(fptr, "RadiativeCoolingModel", RadiativeCoolingModel);
  enzo::write_param(fptr, "GadgetEquilibriumCooling", GadgetEquilibriumCooling);
  enzo::write_param(fptr, "MultiSpecies", MultiSpecies);
  enzo::write_param(fptr, "CIECooling", CIECooling);
  enzo::write_param(fptr, "H2OpticalDepthApproximation", H2OpticalDepthApproximation);
  enzo::write_param(fptr, "ThreeBodyRate", ThreeBodyRate);
  enzo::write_param(fptr, "H2FormationOnDust", H2FormationOnDust);
  enzo::write_param(fptr, "CloudyCoolingGridFile", CloudyCoolingData.CloudyCoolingGridFile);
  enzo::write_param(fptr, "IncludeCloudyHeating", CloudyCoolingData.IncludeCloudyHeating);
  enzo::write_param(fptr, "CMBTemperatureFloor", CloudyCoolingData.CMBTemperatureFloor);
  enzo::write_param(fptr, "CloudyElectronFractionFactor",
                    CloudyCoolingData.CloudyElectronFractionFactor);
  enzo::write_param(fptr, "MetalCooling", MetalCooling);
  enzo::write_param_if_set(fptr, "MetalCoolingTable", MetalCoolingTable);
  enzo::write_param(fptr, "RadiativeTransfer", RadiativeTransfer);
  enzo::write_param(fptr, "RadiationXRaySecondaryIon", RadiationXRaySecondaryIon);
  enzo::write_param(fptr, "RadiationXRayComptonHeating", RadiationXRayComptonHeating);
  enzo::write_param(fptr, "CRModel", CRModel);
  enzo::write_param(fptr, "CRDiffusion", CRDiffusion);
  enzo::write_param(fptr, "CRHeating", CRHeating);
  enzo::write_param(fptr, "CRStreaming", CRStreaming);
  enzo::write_param(fptr, "CRStreamVelocityFactor", CRStreamVelocityFactor);
  enzo::write_param(fptr, "CRStreamStabilityFactor", CRStreamStabilityFactor);
  enzo::write_param(fptr, "CRkappa", CRkappa);
  enzo::write_param(fptr, "CRCourantSafetyNumber", CRCourantSafetyNumber);
  enzo::write_param(fptr, "CRFeedback", CRFeedback);
  enzo::write_param(fptr, "CRdensFloor", CRdensFloor);
  enzo::write_param(fptr, "CRmaxSoundSpeed", CRmaxSoundSpeed);
  enzo::write_param(fptr, "CRgamma", CRgamma);
  enzo::write_param(fptr, "CosmologySimulationUniformCR", CosmologySimulationUniformCR);  // FIXME
  enzo::write_param(fptr, "ShockMethod", ShockMethod);
  enzo::write_param(fptr, "ShockTemperatureFloor", ShockTemperatureFloor);
  enzo::write_param(fptr, "StorePreShockFields", StorePreShockFields);
  enzo::write_param(fptr, "FindShocksOnlyOnOutput", FindShocksOnlyOnOutput);
  enzo::write_param(fptr, "RadiationFieldType", RadiationFieldType);
  enzo::write_param(fptr, "TabulatedLWBackground", TabulatedLWBackground);
  enzo::write_param(fptr, "AdjustUVBackground", AdjustUVBackground);
  enzo::write_param(fptr, "AdjustUVBackgroundHighRedshift", AdjustUVBackgroundHighRedshift);
  enzo::write_param(fptr, "SetUVBAmplitude", SetUVBAmplitude);
  enzo::write_param(fptr, "SetHeIIHeatingScale", SetHeIIHeatingScale);
  enzo::write_param(fptr, "RadiationFieldLevelRecompute", RadiationFieldLevelRecompute);
  enzo::write_param(fptr, "RadiationFieldRedshift", RadiationFieldRedshift);
  enzo::write_param(fptr, "RadiationShield", RadiationData.RadiationShield);
  enzo::write_param(fptr, "RadiationSpectrumNormalization", CoolData.f3);
  enzo::write_param(fptr, "RadiationSpectrumSlope", CoolData.alpha0);
  enzo::write_param(fptr, "CoolDataf0to3", CoolData.f0to3);
  enzo::write_param(fptr, "RadiationRedshiftOn", CoolData.RadiationRedshiftOn);
  enzo::write_param(fptr, "RadiationRedshiftOff", CoolData.RadiationRedshiftOff);
  enzo::write_param(fptr, "RadiationRedshiftFullOn", CoolData.RadiationRedshiftFullOn);
  enzo::write_param(fptr, "RadiationRedshiftDropOff", CoolData.RadiationRedshiftDropOff);
  enzo::write_param(fptr, "HydrogenFractionByMass", CoolData.HydrogenFractionByMass);
  enzo::write_param(fptr, "DeuteriumToHydrogenRatio", CoolData.DeuteriumToHydrogenRatio);
  enzo::write_param(fptr, "SolarMetalFractionByMass", CoolData.SolarMetalFractionByMass);
  enzo::write_param(fptr, "NumberOfTemperatureBins", CoolData.NumberOfTemperatureBins);
  enzo::write_param(fptr, "CoolDataIh2co", CoolData.ih2co);
  enzo::write_param(fptr, "CoolDataIpiht", CoolData.ipiht);
  enzo::write_param(fptr, "TemperatureStart", CoolData.TemperatureStart);
  enzo::write_param(fptr, "TemperatureEnd", CoolData.TemperatureEnd);
  enzo::write_param(fptr, "CoolDataCompXray", CoolData.comp_xray);
  enzo::write_param(fptr, "CoolDataTempXray", CoolData.temp_xray);
  enzo::write_param(fptr, "RateDataCaseBRecombination", RateData.CaseBRecombination);
  enzo::write_param(fptr, "NumberOfDustTemperatureBins", RateData.NumberOfDustTemperatureBins);
  enzo::write_param(fptr, "DustTemperatureStart", RateData.DustTemperatureStart);
  enzo::write_param(fptr, "DustTemperatureEnd", RateData.DustTemperatureEnd);
  enzo::write_param(fptr, "PhotoelectricHeating", PhotoelectricHeating);
  enzo::write_param(fptr, "PhotoelectricHeatingRate", PhotoelectricHeatingRate);

  enzo::write_param(fptr, "VelAnyl", VelAnyl);
  enzo::write_param(fptr, "BAnyl", BAnyl);
  enzo::write_param(fptr, "WriteExternalAccel", WriteExternalAccel);

  // Negative number means that it was flagged from the command line.  Don't propagate.
  if (OutputCoolingTime < 0)
    enzo::write_param(fptr, "OutputCoolingTime", 0);
  else
    enzo::write_param(fptr, "OutputCoolingTime", OutputCoolingTime);
  enzo::write_param(fptr, "OutputTemperature", OutputTemperature);
  if (OutputDustTemperature < 0)
    enzo::write_param(fptr, "OutputDustTemperature", 0);
  else
    enzo::write_param(fptr, "OutputDustTemperature", OutputDustTemperature);

  // Negative number means that it was flagged from the command line.  Don't propagate.
  if (OutputSmoothedDarkMatter < 0)
    enzo::write_param(fptr, "OutputSmoothedDarkMatter", 0);
  else
    enzo::write_param(fptr, "OutputSmoothedDarkMatter", OutputSmoothedDarkMatter);
  enzo::write_param(fptr, "SmoothedDarkMatterNeighbors", SmoothedDarkMatterNeighbors);
  enzo::write_param(fptr, "OutputGriddedStarParticle", OutputGriddedStarParticle);

  enzo::write_param(fptr, "ZEUSLinearArtificialViscosity", ZEUSLinearArtificialViscosity);
  enzo::write_param(fptr, "ZEUSQuadraticArtificialViscosity", ZEUSQuadraticArtificialViscosity);
  enzo::write_param(fptr, "UseMinimumPressureSupport", UseMinimumPressureSupport);
  enzo::write_param(fptr, "MinimumPressureSupportParameter", MinimumPressureSupportParameter);
  enzo::write_param(fptr, "RefineByJeansLengthSafetyFactor", RefineByJeansLengthSafetyFactor);
  enzo::write_param(fptr, "JeansRefinementColdTemperature", JeansRefinementColdTemperature);
  enzo::write_param(fptr, "RefineByResistiveLengthSafetyFactor",
                    RefineByResistiveLengthSafetyFactor);
  enzo::write_param(fptr, "MustRefineParticlesRefineToLevel", MustRefineParticlesRefineToLevel);
  enzo::write_param(fptr, "MustRefineParticlesCreateParticles", MustRefineParticlesCreateParticles);
  enzo::write_param(fptr, "MustRefineParticlesRefineToLevelAutoAdjust",
                    MustRefineParticlesRefineToLevelAutoAdjust);
  enzo::write_param(fptr, "MustRefineParticlesMinimumMass", MustRefineParticlesMinimumMass);
  enzo::write_param(fptr, "ParticleTypeInFile", ParticleTypeInFile);
  enzo::write_param(fptr, "WriteGhostZones", WriteGhostZones);
  enzo::write_param(fptr, "ReadGhostZones", ReadGhostZones);
  enzo::write_param(fptr, "OutputParticleTypeGrouping", OutputParticleTypeGrouping);
  enzo::write_param(fptr, "ParticleIOFormat", ParticleIOFormat);
  enzo::write_param(fptr, "ParticleMortonSort", ParticleMortonSort);
  enzo::write_param(fptr, "StarParticleTrueDeletion", StarParticleTrueDeletion);
  enzo::write_param(fptr, "StarOverlapMode", StarOverlapMode);
  enzo::write_param(fptr, "MoveParticlesBetweenSiblings", MoveParticlesBetweenSiblings);
  enzo::write_param(fptr, "ParticleSplitterIterations", ParticleSplitterIterations);
  enzo::write_param(fptr, "ParticleSplitterRandomSeed", ParticleSplitterRandomSeed);
  enzo::write_param(fptr, "ParticleSplitterChildrenParticleSeparation",
                    ParticleSplitterChildrenParticleSeparation);
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    enzo::write_param_indexed_array(fptr, "ParticleSplitterFraction", dim,
                                    ParticleSplitterFraction[dim],
                                    static_cast<std::size_t>(MAX_SPLIT_ITERATIONS));
  }
  enzo::write_param_array(fptr, "ParticleSplitterCenter", ParticleSplitterCenter,
                          static_cast<std::size_t>(MAX_DIMENSION));
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    enzo::write_param_indexed_array(fptr, "ParticleSplitterCenterRegion", dim,
                                    ParticleSplitterCenterRegion[dim],
                                    static_cast<std::size_t>(MAX_SPLIT_ITERATIONS));
  }
  enzo::write_param(fptr, "ParticleSplitterMustRefine", ParticleSplitterMustRefine);
  enzo::write_param_if_set(fptr, "ParticleSplitterMustRefineIDFile",
                           ParticleSplitterMustRefineIDFile);
  enzo::write_param(fptr, "ParticleSplitterMustRefineOnly", ParticleSplitterMustRefineOnly);
  enzo::write_param(fptr, "ResetMagneticField", ResetMagneticField);
  enzo::write_param_array(fptr, "ResetMagneticFieldAmplitude", ResetMagneticFieldAmplitude, 3);

  for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
    if (AvoidRefineRegionLevel[ireg] != INT_UNDEFINED) {
      enzo::write_param_indexed(fptr, "AvoidRefineRegionLevel", ireg, AvoidRefineRegionLevel[ireg]);
      enzo::write_param_indexed_array(fptr, "AvoidRefineRegionLeftEdge", ireg,
                                      AvoidRefineRegionLeftEdge[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));
      enzo::write_param_indexed_array(fptr, "AvoidRefineRegionRightEdge", ireg,
                                      AvoidRefineRegionRightEdge[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));
    }
  }

  enzo::write_param(fptr, "MultiRefineRegionMaximumOuterLevel", MultiRefineRegionMaximumOuterLevel);
  enzo::write_param(fptr, "MultiRefineRegionMinimumOuterLevel", MultiRefineRegionMinimumOuterLevel);

  for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
    if (MultiRefineRegionGeometry[ireg] >= 0) {
      enzo::write_param_indexed(fptr, "MultiRefineRegionMaximumLevel", ireg,
                                MultiRefineRegionMaximumLevel[ireg]);

      enzo::write_param_indexed(fptr, "MultiRefineRegionMinimumLevel", ireg,
                                MultiRefineRegionMinimumLevel[ireg]);

      enzo::write_param_indexed(fptr, "MultiRefineRegionGeometry", ireg,
                                MultiRefineRegionGeometry[ireg]);

      enzo::write_param_indexed_full(fptr, "MultiRefineRegionRadius", ireg,
                                     MultiRefineRegionRadius[ireg]);

      enzo::write_param_indexed_full(fptr, "MultiRefineRegionWidth", ireg,
                                     MultiRefineRegionWidth[ireg]);

      enzo::write_param_indexed_full(fptr, "MultiRefineRegionStaggeredRefinement", ireg,
                                     MultiRefineRegionStaggeredRefinement[ireg]);

      enzo::write_param_indexed_array(fptr, "MultiRefineRegionLeftEdge", ireg,
                                      MultiRefineRegionLeftEdge[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));

      enzo::write_param_indexed_array(fptr, "MultiRefineRegionRightEdge", ireg,
                                      MultiRefineRegionRightEdge[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));

      enzo::write_param_indexed_array(fptr, "MultiRefineRegionCenter", ireg,
                                      MultiRefineRegionCenter[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));

      enzo::write_param_indexed_array(fptr, "MultiRefineRegionOrientation", ireg,
                                      MultiRefineRegionOrientation[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));

      std::fputc('\n', fptr);
    }
  }

  for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
    if (StaticRefineRegionLevel[ireg] != INT_UNDEFINED) {
      enzo::write_param_indexed(fptr, "StaticRefineRegionLevel", ireg,
                                StaticRefineRegionLevel[ireg]);
      enzo::write_param_indexed_array(fptr, "StaticRefineRegionLeftEdge", ireg,
                                      StaticRefineRegionLeftEdge[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));
      enzo::write_param_indexed_array(fptr, "StaticRefineRegionRightEdge", ireg,
                                      StaticRefineRegionRightEdge[ireg],
                                      static_cast<std::size_t>(MAX_DIMENSION));
      std::fputc('\n', fptr);
    }
  }

  enzo::write_param(fptr, "ParallelRootGridIO", ParallelRootGridIO);
  enzo::write_param(fptr, "ParallelParticleIO", ParallelParticleIO);
  enzo::write_param(fptr, "Unigrid", Unigrid);
  enzo::write_param(fptr, "UnigridTranspose", UnigridTranspose);
  enzo::write_param(fptr, "NumberOfRootGridTilesPerDimensionPerProcessor",
                    NumberOfRootGridTilesPerDimensionPerProcessor);
  enzo::write_param(fptr, "HybridParallelRootGridSplit", HybridParallelRootGridSplit);
  enzo::write_param(fptr, "PartitionNestedGrids", PartitionNestedGrids);
  enzo::write_param(fptr, "ExtractFieldsOnly", ExtractFieldsOnly);
  enzo::write_param(fptr, "CubeDumpEnabled", CubeDumpEnabled);
  enzo::write_param_array(fptr, "UserDefinedRootGridLayout", UserDefinedRootGridLayout, 3);

  enzo::write_param(fptr, "Debug1", debug1);
  enzo::write_param(fptr, "Debug2", debug2);

  enzo::write_param(fptr, "MemoryLimit", MemoryLimit);

#ifdef STAGE_INPUT
  enzo::write_param(fptr, "StageInput", StageInput);
  enzo::write_param(fptr, "LocalPath", LocalPath);
  enzo::write_param(fptr, "GlobalPath", GlobalPath);
#endif

#ifdef OOC_BOUNDARY

  enzo::write_param(fptr, "ExternalBoundaryIO", ExternalBoundaryIO);
  enzo::write_param(fptr, "ExternalBoundaryTypeIO", ExternalBoundaryTypeIO);
  enzo::write_param(fptr, "ExternalBoundaryValueIO", ExternalBoundaryValueIO);
  enzo::write_param(fptr, "SimpleConstantBoundary", SimpleConstantBoundary);

#endif

  enzo::write_param_array(fptr, "SlopeFlaggingFields", SlopeFlaggingFields,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));

  enzo::write_param_array(fptr, "MinimumSlopeForRefinement", MinimumSlopeForRefinement,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));

  enzo::write_param_array(fptr, "SecondDerivativeFlaggingFields", SecondDerivativeFlaggingFields,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));

  enzo::write_param_array(fptr, "MinimumSecondDerivativeForRefinement",
                          MinimumSecondDerivativeForRefinement,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));

  enzo::write_param(fptr, "SecondDerivativeEpsilon", SecondDerivativeEpsilon);

  enzo::write_param_array(fptr, "MinimumOverDensityForRefinement", MinimumOverDensityForRefinement,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));

  {
    double scaled_min_mass[MAX_FLAGGING_METHODS];
    for (int k = 0; k < MAX_FLAGGING_METHODS; k++)
      scaled_min_mass[k] = (MinimumMassForRefinement[k] != FLOAT_UNDEFINED)
                               ? MinimumMassForRefinement[k] * massu
                               : FLOAT_UNDEFINED;
    enzo::write_param_array(fptr, "MinimumMassForRefinement", scaled_min_mass);
  }

  enzo::write_param_array(fptr, "MinimumMassForRefinementLevelExponent",
                          MinimumMassForRefinementLevelExponent,
                          static_cast<std::size_t>(MAX_FLAGGING_METHODS));

  enzo::write_param(fptr, "MinimumShearForRefinement", MinimumShearForRefinement);
  enzo::write_param(fptr, "OldShearMethod", OldShearMethod);
  enzo::write_param(fptr, "MinimumPressureJumpForRefinement", MinimumPressureJumpForRefinement);
  enzo::write_param(fptr, "MinimumEnergyRatioForRefinement", MinimumEnergyRatioForRefinement);
  enzo::write_param(fptr, "ShockwaveRefinementMinMach", ShockwaveRefinementMinMach);
  enzo::write_param(fptr, "ShockwaveRefinementMinVelocity", ShockwaveRefinementMinVelocity);
  enzo::write_param(fptr, "ShockwaveRefinementMaxLevel", ShockwaveRefinementMaxLevel);
  enzo::write_param(fptr, "ComovingCoordinates", ComovingCoordinates);
  enzo::write_param(fptr, "StarParticleCreation", StarParticleCreation);
  enzo::write_param(fptr, "BigStarFormation", BigStarFormation);
  enzo::write_param(fptr, "BigStarFormationDone", BigStarFormationDone);
  enzo::write_param(fptr, "BigStarSeparation", BigStarSeparation);
  enzo::write_param(fptr, "SimpleQ", SimpleQ);
  enzo::write_param(fptr, "SimpleRampTime", SimpleRampTime);
  enzo::write_param(fptr, "StarFormationOncePerRootGridTimeStep",
                    StarFormationOncePerRootGridTimeStep);
  enzo::write_param(fptr, "StarParticleFeedback", StarParticleFeedback);
  enzo::write_param(fptr, "StarParticleRadiativeFeedback", StarParticleRadiativeFeedback);
  enzo::write_param(fptr, "NumberOfParticleAttributes", NumberOfParticleAttributes);

  /* Sink particles (for present day star formation) & winds */
  enzo::write_param(fptr, "SinkMergeDistance", SinkMergeDistance);
  enzo::write_param(fptr, "SinkMergeMass", SinkMergeMass);
  enzo::write_param(fptr, "StellarWindFeedback", StellarWindFeedback);
  enzo::write_param(fptr, "StellarWindTurnOnMass", StellarWindTurnOnMass);
  enzo::write_param(fptr, "MSStellarWindTurnOnMass", MSStellarWindTurnOnMass);

  enzo::write_param(fptr, "StarMakerOverDensityThreshold", StarMakerOverDensityThreshold);
  enzo::write_param(fptr, "StarMakerUseOverDensityThreshold", StarMakerUseOverDensityThreshold);
  enzo::write_param(fptr, "StarMakerMaximumFractionCell", StarMakerMaximumFractionCell);
  enzo::write_param(fptr, "StarMakerSHDensityThreshold", StarMakerSHDensityThreshold);
  enzo::write_param(fptr, "StarMakerTimeIndependentFormation", StarMakerTimeIndependentFormation);
  enzo::write_param(fptr, "StarMakerMassEfficiency", StarMakerMassEfficiency);
  enzo::write_param(fptr, "StarMakerMinimumMass", StarMakerMinimumMass);
  enzo::write_param(fptr, "StarMakerMinimumDynamicalTime", StarMakerMinimumDynamicalTime);
  enzo::write_param(fptr, "StarMassEjectionFraction", StarMassEjectionFraction);
  enzo::write_param(fptr, "StarMetalYield", StarMetalYield);
  enzo::write_param(fptr, "StarEnergyToThermalFeedback", StarEnergyToThermalFeedback);
  enzo::write_param(fptr, "StarEnergyToStellarUV", StarEnergyToStellarUV);
  enzo::write_param(fptr, "StarEnergyToQuasarUV", StarEnergyToQuasarUV);
  enzo::write_param(fptr, "StarFeedbackKineticFraction", StarFeedbackKineticFraction);
  enzo::write_param(fptr, "StarMakerExplosionDelayTime", StarMakerExplosionDelayTime);
  enzo::write_param(fptr, "StarFeedbackDistRadius", StarFeedbackDistRadius);
  enzo::write_param(fptr, "StarFeedbackDistCellStep", StarFeedbackDistCellStep);
  enzo::write_param(fptr, "StarMakerUseJeansMass", StarMakerUseJeansMass);
  enzo::write_param(fptr, "StarMakerVelDivCrit", StarMakerVelDivCrit);
  enzo::write_param(fptr, "StarMakerSelfBoundCrit", StarMakerSelfBoundCrit);
  enzo::write_param(fptr, "StarMakerThermalCrit", StarMakerThermalCrit);
  enzo::write_param(fptr, "StarMakerH2Crit", StarMakerH2Crit);
  enzo::write_param(fptr, "StarMakerTemperatureThreshold", StarMakerTemperatureThreshold);
  enzo::write_param(fptr, "StarMakerTypeIaSNe", StarMakerTypeIaSNe);
  enzo::write_param(fptr, "StarMakerTypeIISNeMetalField", StarMakerTypeIISNeMetalField);
  enzo::write_param(fptr, "StarMakerPlanetaryNebulae", StarMakerPlanetaryNebulae);
  enzo::write_param(fptr, "MultiMetals", MultiMetals);
  enzo::chem::WriteChemicalRegistryParams(fptr);
  enzo::star::WriteIndividualStarParams(fptr);
  enzo::star::WritePopIIINSMParams(fptr);
  std::fputc('\n', fptr);
  enzo::write_param(fptr, "IsotropicConduction", IsotropicConduction);
  enzo::write_param(fptr, "AnisotropicConduction", AnisotropicConduction);
  enzo::write_param(fptr, "IsotropicConductionSpitzerFraction", IsotropicConductionSpitzerFraction);
  enzo::write_param(fptr, "AnisotropicConductionSpitzerFraction",
                    AnisotropicConductionSpitzerFraction);
  enzo::write_param(fptr, "ConductionCourantSafetyNumber", ConductionCourantSafetyNumber);
  enzo::write_param(fptr, "SpeedOfLightTimeStepLimit", SpeedOfLightTimeStepLimit);

  enzo::write_param(fptr, "IsothermalSoundSpeed", IsothermalSoundSpeed);

  enzo::write_param(fptr, "StarClusterUseMetalField", StarClusterUseMetalField);
  enzo::write_param(fptr, "StarClusterUnresolvedModel", StarClusterUnresolvedModel);
  enzo::write_param(fptr, "StarClusterMinDynamicalTime", StarClusterMinDynamicalTime);
  enzo::write_param(fptr, "StarClusterIonizingLuminosity", StarClusterIonizingLuminosity);
  enzo::write_param(fptr, "StarClusterHeliumIonization", StarClusterHeliumIonization);
  enzo::write_param(fptr, "StarClusterSNEnergy", StarClusterSNEnergy);
  enzo::write_param(fptr, "StarClusterSNRadius", StarClusterSNRadius);
  enzo::write_param(fptr, "StarClusterFormEfficiency", StarClusterFormEfficiency);
  enzo::write_param(fptr, "StarClusterMinimumMass", StarClusterMinimumMass);
  enzo::write_param(fptr, "StarClusterCombineRadius", StarClusterCombineRadius);
  enzo::write_param_array(fptr, "StarClusterRegionLeftEdge", StarClusterRegionLeftEdge, 3);
  enzo::write_param_array(fptr, "StarClusterRegionRightEdge", StarClusterRegionRightEdge, 3);
  enzo::write_param(fptr, "PopIIIStarMass", PopIIIStarMass);
  enzo::write_param(fptr, "PopIIIInitialMassFunction", PopIIIInitialMassFunction);
  enzo::write_param(fptr, "PopIIIInitialMassFunctionSeed", PopIIIInitialMassFunctionSeed);
  enzo::write_param(fptr, "PopIIIInitialMassFunctionCalls", PopIIIInitialMassFunctionCalls);
  enzo::write_param_multi(fptr, "PopIIIMassRange", PopIIILowerMassCutoff, PopIIIUpperMassCutoff);
  enzo::write_param(fptr, "PopIIIInitialMassFunctionSlope", PopIIIInitialMassFunctionSlope);
  enzo::write_param(fptr, "PopIIIHeliumIonization", PopIIIHeliumIonization);
  enzo::write_param(fptr, "PopIIIBlackHoles", PopIIIBlackHoles);
  enzo::write_param(fptr, "PopIIIBHLuminosityEfficiency", PopIIIBHLuminosityEfficiency);
  enzo::write_param(fptr, "PopIIIOverDensityThreshold", PopIIIOverDensityThreshold);
  enzo::write_param(fptr, "PopIIIH2CriticalFraction", PopIIIH2CriticalFraction);
  enzo::write_param(fptr, "PopIIIMetalCriticalFraction", PopIIIMetalCriticalFraction);
  enzo::write_param(fptr, "PopIIISupernovaExplosions", PopIIISupernovaExplosions);
  enzo::write_param(fptr, "PopIIISupernovaRadius", PopIIISupernovaRadius);
  enzo::write_param(fptr, "PopIIISupernovaUseColour", PopIIISupernovaUseColour);

  enzo::write_param(fptr, "PopIIIColorDensityThreshold", PopIIIColorDensityThreshold);
  enzo::write_param(fptr, "PopIIIColorMass", PopIIIColorMass);
  enzo::write_param(fptr, "PopIIIUseHypernova", PopIIIUseHypernova);
  enzo::write_param(fptr, "PopIIIOutputOnFeedback", PopIIIOutputOnFeedback);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "MBHAccretion", MBHAccretion);
  enzo::write_param(fptr, "MBHAccretionRadius", MBHAccretionRadius);
  enzo::write_param(fptr, "MBHAccretingMassRatio", MBHAccretingMassRatio);
  enzo::write_param(fptr, "MBHAccretionFixedTemperature", MBHAccretionFixedTemperature);
  enzo::write_param(fptr, "MBHAccretionFixedRate", MBHAccretionFixedRate);
  enzo::write_param(fptr, "MBHTurnOffStarFormation", MBHTurnOffStarFormation);
  enzo::write_param(fptr, "MBHCombineRadius", MBHCombineRadius);
  enzo::write_param(fptr, "MBHMinDynamicalTime", MBHMinDynamicalTime);
  enzo::write_param(fptr, "MBHMinimumMass", MBHMinimumMass);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "MBHFeedback", MBHFeedback);
  enzo::write_param(fptr, "MBHFeedbackRadiativeEfficiency", MBHFeedbackRadiativeEfficiency);
  enzo::write_param(fptr, "MBHFeedbackEnergyCoupling", MBHFeedbackEnergyCoupling);
  enzo::write_param(fptr, "MBHFeedbackMassEjectionFraction", MBHFeedbackMassEjectionFraction);
  enzo::write_param(fptr, "MBHFeedbackMetalYield", MBHFeedbackMetalYield);
  enzo::write_param(fptr, "MBHFeedbackThermalRadius", MBHFeedbackThermalRadius);
  enzo::write_param(fptr, "MBHFeedbackJetsThresholdMass", MBHFeedbackJetsThresholdMass);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "MBHParticleIO", MBHParticleIO);
  enzo::write_param_if_set(fptr, "MBHParticleIOFilename", MBHParticleIOFilename);
  if (MBHInsertLocationFilename != NULL) {
    enzo::write_param(fptr, "MBHInsertLocationFilename", MBHInsertLocationFilename);
    std::fputc('\n', fptr);
  }

  enzo::write_param(fptr, "ClusterSMBHFeedback", ClusterSMBHFeedback);
  enzo::write_param(fptr, "ClusterSMBHJetMdot", ClusterSMBHJetMdot);
  enzo::write_param(fptr, "ClusterSMBHJetVelocity", ClusterSMBHJetVelocity);
  enzo::write_param(fptr, "ClusterSMBHJetRadius", ClusterSMBHJetRadius);
  enzo::write_param(fptr, "ClusterSMBHJetLaunchOffset", ClusterSMBHJetLaunchOffset);
  enzo::write_param(fptr, "ClusterSMBHStartTime", ClusterSMBHStartTime);
  enzo::write_param(fptr, "ClusterSMBHTramp", ClusterSMBHTramp);
  enzo::write_param(fptr, "ClusterSMBHJetOpenAngleRadius", ClusterSMBHJetOpenAngleRadius);
  enzo::write_param(fptr, "ClusterSMBHFastJetRadius", ClusterSMBHFastJetRadius);
  enzo::write_param(fptr, "ClusterSMBHFastJetVelocity", ClusterSMBHFastJetVelocity);
  enzo::write_param(fptr, "ClusterSMBHJetEdot", ClusterSMBHJetEdot);
  enzo::write_param(fptr, "ClusterSMBHKineticFraction", ClusterSMBHKineticFraction);
  enzo::write_param(fptr, "ClusterSMBHJetAngleTheta", ClusterSMBHJetAngleTheta);
  enzo::write_param(fptr, "ClusterSMBHJetAnglePhi", ClusterSMBHJetAnglePhi);
  enzo::write_param(fptr, "ClusterSMBHJetPrecessionPeriod", ClusterSMBHJetPrecessionPeriod);
  enzo::write_param(fptr, "ClusterSMBHCalculateGasMass", ClusterSMBHCalculateGasMass);
  enzo::write_param(fptr, "ClusterSMBHFeedbackSwitch", ClusterSMBHFeedbackSwitch);
  enzo::write_param(fptr, "ClusterSMBHEnoughColdGas", ClusterSMBHEnoughColdGas);
  enzo::write_param(fptr, "ClusterSMBHAccretionTime", ClusterSMBHAccretionTime);
  enzo::write_param(fptr, "ClusterSMBHJetDim", ClusterSMBHJetDim);
  enzo::write_param(fptr, "ClusterSMBHAccretionEpsilon", ClusterSMBHAccretionEpsilon);
  enzo::write_param(fptr, "ClusterSMBHDiskRadius", ClusterSMBHDiskRadius);
  enzo::write_param(fptr, "ClusterSMBHBCG", ClusterSMBHBCG);
  enzo::write_param(fptr, "ClusterSMBHMass", ClusterSMBHMass);
  enzo::write_param(fptr, "EllipticalGalaxyRe", EllipticalGalaxyRe);
  enzo::write_param(fptr, "OldStarFeedbackAlpha", OldStarFeedbackAlpha);
  enzo::write_param(fptr, "SNIaFeedbackEnergy", SNIaFeedbackEnergy);
  enzo::write_param(fptr, "StellarWindSpeed", StellarWindSpeed);
  enzo::write_param(fptr, "StellarWindDensity", StellarWindDensity);
  enzo::write_param(fptr, "StellarWindRadius", StellarWindRadius);
  enzo::write_param(fptr, "StellarWindTemperature", StellarWindTemperature);
  enzo::write_param_array(fptr, "StellarWindCenterPosition", StellarWindCenterPosition,
                          static_cast<std::size_t>(MetaData.TopGridRank));

  enzo::write_param(fptr, "H2StarMakerEfficiency", H2StarMakerEfficiency);
  enzo::write_param(fptr, "H2StarMakerNumberDensityThreshold", H2StarMakerNumberDensityThreshold);
  enzo::write_param(fptr, "H2StarMakerMinimumMass", H2StarMakerMinimumMass);
  enzo::write_param(fptr, "H2StarMakerMinimumH2FractionForStarFormation",
                    H2StarMakerMinimumH2FractionForStarFormation);
  enzo::write_param(fptr, "H2StarMakerStochastic", H2StarMakerStochastic);
  enzo::write_param(fptr, "H2StarMakerUseSobolevColumn", H2StarMakerUseSobolevColumn);
  enzo::write_param(fptr, "H2StarMakerSigmaOverR", H2StarMakerSigmaOverR);
  enzo::write_param(fptr, "H2StarMakerAssumeColdWarmPressureBalance",
                    H2StarMakerAssumeColdWarmPressureBalance);
  enzo::write_param(fptr, "H2StarMakerH2DissociationFlux_MW", H2StarMakerH2DissociationFlux_MW);
  enzo::write_param(fptr, "H2StarMakerH2FloorInColdGas", H2StarMakerH2FloorInColdGas);
  std::fputc('\n', fptr);
  enzo::write_param(fptr, "H2StarMakerColdGasTemperature", H2StarMakerColdGasTemperature);
  std::fputc('\n', fptr);

  enzo::write_param(fptr, "StarMakerMinimumMassRamp", StarMakerMinimumMassRamp);
  enzo::write_param(fptr, "StarMakerMinimumMassRampStartTime", StarMakerMinimumMassRampStartTime);
  enzo::write_param(fptr, "StarMakerMinimumMassRampStartMass", StarMakerMinimumMassRampStartMass);
  enzo::write_param(fptr, "StarMakerMinimumMassRampEndTime", StarMakerMinimumMassRampEndTime);
  enzo::write_param(fptr, "StarMakerMinimumMassRampEndMass", StarMakerMinimumMassRampEndMass);

  enzo::write_param(fptr, "StarFeedbackThermalEfficiencyRamp", StarFeedbackThermalEfficiencyRamp);
  enzo::write_param(fptr, "StarFeedbackThermalEfficiencyRampStartTime",
                    StarFeedbackThermalEfficiencyRampStartTime);
  enzo::write_param(fptr, "StarFeedbackThermalEfficiencyRampStartValue",
                    StarFeedbackThermalEfficiencyRampStartValue);
  enzo::write_param(fptr, "StarFeedbackThermalEfficiencyRampEndTime",
                    StarFeedbackThermalEfficiencyRampEndTime);
  enzo::write_param(fptr, "StarFeedbackThermalEfficiencyRampEndValue",
                    StarFeedbackThermalEfficiencyRampEndValue);

  /* Canonical Enzo 3.0 hydrodynamics & MHD parameters */

  enzo::write_param(fptr, "Theta_Limiter", Theta_Limiter);
  enzo::write_param(fptr, "RiemannSolver", RiemannSolver);
  enzo::write_param(fptr, "RiemannSolverFallback", RiemannSolverFallback);
  enzo::write_param(fptr, "ConservativeReconstruction", ConservativeReconstruction);
  enzo::write_param(fptr, "ReconstructionMethod", ReconstructionMethod);
  enzo::write_param(fptr, "TimeStepping", TimeStepping);
  enzo::hp::WriteHPParams(fptr, HPParams);
  enzo::write_param(fptr, "UsePhysicalUnit", UsePhysicalUnit);
  enzo::write_param(fptr, "UseViscosity", UseViscosity);
  enzo::write_param(fptr, "ViscosityCoefficient", ViscosityCoefficient);
  enzo::write_param(fptr, "UseAmbipolarDiffusion", UseAmbipolarDiffusion);
  enzo::write_param(fptr, "UseResistivity", UseResistivity);
  if (!enzo::hydro::is_mhd_ct(HydroMethod) || DensityFloorExplicit) {
    enzo::write_param(fptr, "DensityFloor", DensityFloor);
  }
  if (!enzo::hydro::is_mhd_ct(HydroMethod) || TemperatureFloorExplicit) {
    enzo::write_param(fptr, "TemperatureFloor", TemperatureFloor);
  }
  enzo::write_param(fptr, "Coordinate", Coordinate);
  enzo::write_param(fptr, "EOSType", EOSType);
  enzo::write_param(fptr, "EOSCriticalDensity", EOSCriticalDensity);
  enzo::write_param(fptr, "EOSGamma", EOSGamma);
  enzo::write_param(fptr, "Mu", Mu);
  enzo::write_param(fptr, "DivBDampingLength", DivBDampingLength);

  enzo::write_param(fptr, "UseDrivingField", UseDrivingField);
  enzo::write_param(fptr, "DrivingEfficiency", DrivingEfficiency);
  enzo::write_param(fptr, "StringKick", StringKick);
  enzo::write_param(fptr, "StringKickDimension", StringKickDimension);

  /* Poisson Solver */

  enzo::write_param(fptr, "PoissonDivergenceCleaningBoundaryBuffer",
                    PoissonDivergenceCleaningBoundaryBuffer);
  enzo::write_param(fptr, "UsePoissonDivergenceCleaning", UsePoissonDivergenceCleaning);
  enzo::write_param(fptr, "PoissonDivergenceCleaningThreshold", PoissonDivergenceCleaningThreshold);
  enzo::write_param(fptr, "PoissonApproximationThreshold", PoissonApproximationThreshold);
  enzo::write_param(fptr, "PoissonBoundaryType", PoissonBoundaryType);

  /* Gas Drag */
  enzo::write_param(fptr, "UseGasDrag", UseGasDrag);
  enzo::write_param(fptr, "GasDragCoefficient", GasDragCoefficient);

  /* Shearing Box Boundary parameters */
  enzo::write_param(fptr, "AngularVelocity", AngularVelocity);
  enzo::write_param(fptr, "VelocityGradient", VelocityGradient);
  enzo::write_param(fptr, "ShearingVelocityDirection", ShearingVelocityDirection);
  enzo::write_param(fptr, "ShearingBoxProblemType", ShearingBoxProblemType);
  std::fputc('\n', fptr);

  /* write data which defines the boundary conditions */

  enzo::write_param_array(fptr, "LeftFaceBoundaryCondition",
                          (int *)MetaData.LeftFaceBoundaryCondition,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  enzo::write_param_array(fptr, "RightFaceBoundaryCondition",
                          (int *)MetaData.RightFaceBoundaryCondition,
                          static_cast<std::size_t>(MetaData.TopGridRank));
  if (MetaData.BoundaryConditionName) {
    enzo::write_param(fptr, "BoundaryConditionName", MetaData.BoundaryConditionName);
    std::fputc('\n', fptr);
  }

  /* If appropriate, write Cosmology data. */

  if (ComovingCoordinates) {
    if (CosmologyWriteParameters(fptr, MetaData.StopTime, MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in CosmologyWriteParameters.\n");
    }
  } else {
    if (WriteUnits(fptr) == FAIL) {
      ENZO_FAIL("Error in WriteUnits.\n");
    }
  }

  /* If radiative transfer, write parameters.  If photon test, write
     source data. */

#ifdef TRANSFER
  if (RadiativeTransferWriteParameters(fptr) == FAIL) {
    ENZO_FAIL("Error in RadiativeTransferWriteParameters.\n");
  }

  if (ProblemType == 50)
    if (WritePhotonSources(fptr, MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in WritePhotonSources.\n");
    }
#endif

  /* Write out Grackle specific parameters */

  if (GrackleWriteParameters(fptr) == FAIL) {
    ENZO_FAIL("Error in GrackleWriteParameters.\n");
  }

  if (UsePhysicalUnit) {
    /* Change input physical parameters into code units */

    StarMakerOverDensityThreshold /= rhou;

    if (SinkMergeDistance > 1.0)
      SinkMergeDistance /= lenu;
    DensityFloor /= rhou;
    TemperatureFloor /= tempu;
    IsothermalSoundSpeed /= velu;
    MustRefineParticlesMinimumMass /= massu;
    /*
    for (int i = 0; i < MAX_FLAGGING_METHODS; i++) {
      if (MinimumMassForRefinement[i] != FLOAT_UNDEFINED) {
  MinimumMassForRefinement[i] /= massu;
      }
    }
    */

    /*
    if (!ComovingCoordinates && UsePhysicalUnit) {
      for (int i = 0; i < MAX_FLAGGING_METHODS; i++) {
  if (MinimumOverDensityForRefinement[i] != FLOAT_UNDEFINED)
    MinimumOverDensityForRefinement[i] /= rhou;
      }
    }
    */
  }

  MustRefineParticlesMinimumMass /=
      enzo::pow(1 / (Real(MetaData.TopGridDims[0]) *
                     enzo::pow(Real(RefineBy), Real(MustRefineParticlesRefineToLevel))),
                3);
  //MHDCT variables
  enzo::write_param(fptr, "MHDCTSlopeLimiter", MHDCTSlopeLimiter);
  enzo::write_param(fptr, "MHDCTDualEnergyMethod", MHDCTDualEnergyMethod);
  enzo::write_param(fptr, "MHDCTPowellSource", MHDCTPowellSource);
  enzo::write_param(fptr, "WriteBoundary", WriteBoundary);
  enzo::write_param(fptr, "CT_AthenaDissipation", CT_AthenaDissipation);
  enzo::write_param(fptr, "MHD_WriteElectric", MHD_WriteElectric);
  enzo::write_param(fptr, "MHD_CT_Method", MHD_CT_Method);
  enzo::write_param(fptr, "NumberOfGhostZones", NumberOfGhostZones);
  enzo::write_param(fptr, "MHD_ProjectB", MHD_ProjectB);
  enzo::write_param(fptr, "MHD_ProjectE", MHD_ProjectE);
  for (dim = 0; dim < 3; dim++) {
    if (MHDLabel[dim] != NULL)
      enzo::write_param_indexed(fptr, "MHDLabel", dim, MHDLabel[dim]);
    if (MHDUnits[dim] != NULL)
      enzo::write_param_indexed(fptr, "MHDUnits", dim, MHDUnits[dim]);
    if (MHDeLabel[dim] != NULL)
      enzo::write_param_indexed(fptr, "MHDeLabel", dim, MHDeLabel[dim]);
    if (MHDeUnits[dim] != NULL)
      enzo::write_param_indexed(fptr, "MHDeUnits", dim, MHDeUnits[dim]);
  }
  enzo::write_param_array(fptr, "ExtraOutputs", ExtraOutputs,
                          static_cast<std::size_t>(MAX_EXTRA_OUTPUTS));

  enzo::write_param(fptr, "CorrectParentBoundaryFlux", CorrectParentBoundaryFlux);

  enzo::write_param(fptr, "StoreDomainBoundaryMassFlux", StoreDomainBoundaryMassFlux);
  enzo::write_param_if_set(fptr, "BoundaryMassFluxFilename", BoundaryMassFluxFilename);
  for (dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
    if (BoundaryMassFluxFieldNumbers[dim] >= 0) {
      enzo::write_param_indexed(fptr, "BoundaryMassFluxFieldNumbers", dim,
                                BoundaryMassFluxFieldNumbers[dim]);
      enzo::write_param_indexed(fptr, "BoundaryMassFluxContainer", dim,
                                BoundaryMassFluxContainer[dim]);
    }
  }

  /* Supernova magnetic seed field */
  enzo::write_param(fptr, "UseMagneticSupernovaFeedback", UseMagneticSupernovaFeedback);
  enzo::write_param(fptr, "MagneticSupernovaRadius", MagneticSupernovaRadius);
  enzo::write_param(fptr, "MagneticSupernovaEnergy", MagneticSupernovaEnergy);
  enzo::write_param(fptr, "MagneticSupernovaDuration", MagneticSupernovaDuration);

  /* Rotating PopIII Stars Model */
  enzo::write_param(fptr, "PopIIIRotating", PopIIIRotating);

  /* Output current time */
  time_t ID;
  ID = time(NULL);
  enzo::write_param(fptr, "CurrentTimeIdentifier", int(ID));

  /* If the simulation was given a name, write that. */
  enzo::write_param_if_set(fptr, "MetaDataIdentifier", MetaData.MetaDataIdentifier);
  /* Write unique simulation identifier. */
  enzo::write_param_if_set(fptr, "MetaDataSimulationUUID", MetaData.SimulationUUID);
#ifdef USE_UUID
  /* Give this dataset a unique identifier. */
  char dset_uuid[MAX_LINE_LENGTH];
  get_uuid(dset_uuid);
  enzo::write_param(fptr, "MetaDataDatasetUUID", dset_uuid);
#endif
  /* If the restart data had a UUID, write that. */
  enzo::write_param_if_set(fptr, "MetaDataRestartDatasetUUID", MetaData.RestartDatasetUUID);
  enzo::write_param_if_set(fptr, "MetaDataInitialConditionsUUID", MetaData.InitialConditionsUUID);

  /* write version info */

  enzo::write_param(fptr, "VersionNumber", VERSION);
  std::fputc('\n', fptr);

#ifdef USE_UUID
  if (name != NULL)
    UpdateLocalDatabase(MetaData, ID, dset_uuid, name);
#endif

  return SUCCESS;
}
