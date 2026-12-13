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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "TopGridData.h"
#include "ActiveParticle.h"

/* function prototypes */

void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
Eint CosmologyWriteParameters(FILE *fptr, FLOAT StopTime, FLOAT CurrentTime);
Eint WriteUnits(FILE *fptr);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MAssUnits, FLOAT Time);
void get_uuid(char *buffer);
#ifdef TRANSFER
Eint RadiativeTransferWriteParameters(FILE *fptr);
Eint WritePhotonSources(FILE *fptr, FLOAT CurrentTime);
#endif /* TRANSFER */
Eint GrackleWriteParameters(FILE *fptr);
Eint UpdateLocalDatabase(TopGridData &MetaData, Eint CurrentTimeID, char *dset_uuid,
                         char *Filename);

Eint WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL) {
  MustRefineParticlesMinimumMass *=
      enzo::pow(1 / (Real(MetaData.TopGridDims[0]) *
                     enzo::pow(Real(RefineBy), Real(MustRefineParticlesRefineToLevel))),
                3);

  Eint dim;

  /* Compute Units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, MetaData.Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0, presu = 1.0;
  double massu = 1.0;
  if (UsePhysicalUnit) {
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, &massu, MetaData.Time);
    presu = rhou * lenu * lenu / tu / tu;

    /* Change input physical parameters into real units */
    MustRefineParticlesMinimumMass *= massu;
    StarMakerOverDensityThreshold *= rhou;
    //  StarEnergyFeedbackRate = StarEnergyFeedbackRate/pow(LengthUnits,2)*pow(TimeUnits,3);

    if (SinkMergeDistance > 1.0)
      SinkMergeDistance *= lenu;
    SmallRho *= rhou;
    SmallP *= presu;
    SmallT *= tempu;
    MaximumAlvenSpeed *= velu;
    EOSSoundSpeed *= velu;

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

  enzo::print(fptr, "InitialCycleNumber  = {}\n", MetaData.CycleNumber);
  enzo::print(fptr, "InitialTime         = {}\n", enzo::full_prec(MetaData.Time));
  enzo::print(fptr, "InitialCPUTime      = {:g}\n\n", MetaData.CPUTime);

  enzo::print(fptr, "CheckpointRestart   = {}\n", CheckpointRestart);
  enzo::print(fptr, "StopTime            = {}\n", enzo::full_prec(MetaData.StopTime));
  enzo::print(fptr, "StopCycle           = {}\n", MetaData.StopCycle);
  enzo::print(fptr, "StopSteps           = {}\n", MetaData.StopSteps);
  enzo::print(fptr, "StopCPUTime         = {:g}\n", MetaData.StopCPUTime);
  enzo::print(fptr, "ResubmitOn          = {}\n", MetaData.ResubmitOn);
  enzo::print(fptr, "ResubmitCommand     = {}\n\n", MetaData.ResubmitCommand);

  enzo::print(fptr, "MaximumTopGridTimeStep = {:g}\n", MetaData.MaximumTopGridTimeStep);

  enzo::print(fptr, "TimeLastRestartDump = {:g}\n", MetaData.TimeLastRestartDump);
  enzo::print(fptr, "dtRestartDump       = {:g}\n", MetaData.dtRestartDump);
  enzo::print(fptr, "TimeLastDataDump    = {}\n", enzo::full_prec(MetaData.TimeLastDataDump));
  enzo::print(fptr, "dtDataDump          = {}\n", enzo::full_prec(MetaData.dtDataDump));
  enzo::print(fptr, "TimeLastHistoryDump = {}\n", enzo::full_prec(MetaData.TimeLastHistoryDump));
  enzo::print(fptr, "dtHistoryDump       = {}\n\n", enzo::full_prec(MetaData.dtHistoryDump));

  enzo::print(fptr, "TracerParticleOn           = {}\n", TracerParticleOn);
  enzo::print(fptr, "TracerParticleOutputVelocity           = {}\n", TracerParticleOutputVelocity);

  enzo::print(fptr, "TimeLastTracerParticleDump = {}\n",
              enzo::full_prec(MetaData.TimeLastTracerParticleDump));
  enzo::print(fptr, "dtTracerParticleDump       = {}\n",
              enzo::full_prec(MetaData.dtTracerParticleDump));
  enzo::print(fptr, "TimeLastInterpolatedDataDump    = {}\n",
              enzo::full_prec(MetaData.TimeLastInterpolatedDataDump));
  enzo::print(fptr, "dtInterpolatedDataDump          = {}\n",
              enzo::full_prec(MetaData.dtInterpolatedDataDump));

  enzo::print(fptr, "NewMovieLeftEdge     = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, MetaData.NewMovieLeftEdge);
  enzo::print(fptr, "NewMovieRightEdge    = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, MetaData.NewMovieRightEdge);
  enzo::print(fptr, "MovieSkipTimestep    = {}\n", MovieSkipTimestep);
  enzo::print(fptr, "Movie3DVolumes       = {}\n", Movie3DVolumes);
  enzo::print(fptr, "MovieVertexCentered  = {}\n", MovieVertexCentered);
  enzo::print(fptr, "NewMovieParticleOn   = {}\n", NewMovieParticleOn);
  enzo::print(fptr, "MovieDataField       = ");
  WriteListOfInts(fptr, MAX_MOVIE_FIELDS, MovieDataField);
  enzo::print(fptr, "NewMovieDumpNumber   = {}\n", NewMovieDumpNumber);
  enzo::print(fptr, "NewMovieName         = {}\n", NewMovieName);
  enzo::print(fptr, "MovieTimestepCounter = {}\n", MetaData.MovieTimestepCounter);
  enzo::print(fptr, "\n");

  enzo::print(fptr, "CycleLastRestartDump = {}\n", MetaData.CycleLastRestartDump);
  enzo::print(fptr, "CycleSkipRestartDump = {}\n", MetaData.CycleSkipRestartDump);
  enzo::print(fptr, "CycleLastDataDump    = {}\n", MetaData.CycleLastDataDump);
  enzo::print(fptr, "CycleSkipDataDump    = {}\n", MetaData.CycleSkipDataDump);
  enzo::print(fptr, "CycleLastHistoryDump = {}\n", MetaData.CycleLastHistoryDump);
  enzo::print(fptr, "CycleSkipHistoryDump = {}\n\n", MetaData.CycleSkipHistoryDump);

  enzo::print(fptr, "PythonTopGridSkip       = {}\n", PythonTopGridSkip);
  enzo::print(fptr, "PythonSubcycleSkip      = {}\n", PythonSubcycleSkip);
  enzo::print(fptr, "PythonReloadScript      = {}\n", PythonReloadScript);
#ifdef USE_PYTHON
  enzo::print(fptr, "NumberOfPythonCalls         = {}\n", NumberOfPythonCalls);
  enzo::print(fptr, "NumberOfPythonTopGridCalls  = {}\n", NumberOfPythonTopGridCalls);
  enzo::print(fptr, "NumberOfPythonSubcycleCalls = {}\n", NumberOfPythonSubcycleCalls);
#endif
#ifdef USE_LIBYT
  enzo::print(fptr, "NumberOfLibytCalls         = {}\n", NumberOfLibytCalls);
  enzo::print(fptr, "NumberOfLibytTopGridCalls  = {}\n", NumberOfLibytTopGridCalls);
  enzo::print(fptr, "NumberOfLibytSubcycleCalls = {}\n", NumberOfLibytSubcycleCalls);
  enzo::print(fptr, "libyt_script_name = {}\n", libyt_script_name);
  enzo::print(fptr, "libyt_fig_basename = {}\n", libyt_fig_basename);
  enzo::print(fptr, "CycleSkipLibytCall  = {}\n", CycleSkipLibytCall);
  enzo::print(fptr, "CycleLastLibytCall  = {}\n", CycleLastLibytCall);
  enzo::print(fptr, "TimeLastLibytCall    = {:g}\n", TimeLastLibytCall);
  enzo::print(fptr, "dtLibytCall          = {:g}\n", dtLibytCall);
#endif

  enzo::print(fptr, "TimingCycleSkip             = {}\n", TimingCycleSkip);

  enzo::print(fptr, "CycleSkipGlobalDataDump = {}\n\n", MetaData.CycleSkipGlobalDataDump);

  enzo::print(fptr, "SubcycleNumber          = {}\n", MetaData.SubcycleNumber);
  enzo::print(fptr, "SubcycleSkipDataDump    = {}\n", MetaData.SubcycleSkipDataDump);
  enzo::print(fptr, "SubcycleLastDataDump    = {}\n", MetaData.SubcycleLastDataDump);
  enzo::print(fptr, "OutputFirstTimeAtLevel = {}\n", MetaData.OutputFirstTimeAtLevel);
  enzo::print(fptr, "StopFirstTimeAtLevel    = {}\n", MetaData.StopFirstTimeAtLevel);
  enzo::print(fptr, "NumberOfOutputsBeforeExit = {}\n\n", MetaData.NumberOfOutputsBeforeExit);

  enzo::print(fptr, "OutputOnDensity = {}\n", OutputOnDensity);
  enzo::print(fptr, "StartDensityOutputs = {:g}\n", StartDensityOutputs);
  enzo::print(fptr, "CurrentDensityOutput = {:g}\n", CurrentDensityOutput);
  enzo::print(fptr, "IncrementDensityOutput = {:g}\n", IncrementDensityOutput);
  enzo::print(fptr, "StopFirstTimeAtDensity = {:g}\n", StopFirstTimeAtDensity);
  enzo::print(fptr, "StopFirstTimeAtMetalEnrichedDensity = {:g}\n",
              StopFirstTimeAtMetalEnrichedDensity);
  enzo::print(fptr, "EnrichedMetalFraction = {:g}\n\n", EnrichedMetalFraction);

  enzo::print(fptr, "FileDirectedOutput = {}\n", FileDirectedOutput);

  enzo::print(fptr, "HierarchyFileInputFormat = {}\n", HierarchyFileInputFormat);
  enzo::print(fptr, "HierarchyFileOutputFormat = {}\n", HierarchyFileOutputFormat);

  enzo::print(fptr, "RestartDumpNumber   = {}\n", MetaData.RestartDumpNumber);
  enzo::print(fptr, "DataDumpNumber      = {}\n", MetaData.DataDumpNumber);
  enzo::print(fptr, "HistoryDumpNumber   = {}\n", MetaData.HistoryDumpNumber);
  enzo::print(fptr, "TracerParticleDumpNumber = {}\n", MetaData.TracerParticleDumpNumber);

  enzo::print(fptr, "RestartDumpName     = {}\n", MetaData.RestartDumpName);
  enzo::print(fptr, "DataDumpName        = {}\n", MetaData.DataDumpName);
  enzo::print(fptr, "HistoryDumpName     = {}\n", MetaData.HistoryDumpName);
  enzo::print(fptr, "TracerParticleDumpName = {}\n", MetaData.TracerParticleDumpName);
  enzo::print(fptr, "RedshiftDumpName    = {}\n\n", MetaData.RedshiftDumpName);

  if (MetaData.RestartDumpDir != NULL)
    enzo::print(fptr, "RestartDumpDir        = {}\n", MetaData.RestartDumpDir);
  if (MetaData.DataDumpDir != NULL)
    enzo::print(fptr, "DataDumpDir           = {}\n", MetaData.DataDumpDir);
  if (MetaData.HistoryDumpDir != NULL)
    enzo::print(fptr, "HistoryDumpDir        = {}\n", MetaData.HistoryDumpDir);
  if (MetaData.TracerParticleDumpDir != NULL)
    enzo::print(fptr, "TracerParticleDumpDir = {}\n", MetaData.TracerParticleDumpDir);
  if (MetaData.RedshiftDumpDir != NULL)
    enzo::print(fptr, "RedshiftDumpDir       = {}\n\n", MetaData.RedshiftDumpDir);

  if (MetaData.LocalDir != NULL)
    enzo::print(fptr, "LocalDir            = {}\n", MetaData.LocalDir);
  if (MetaData.GlobalDir != NULL)
    enzo::print(fptr, "GlobalDir           = {}\n", MetaData.GlobalDir);

  for (dim = 0; dim < MAX_CUBE_DUMPS; dim++)
    if (CubeDumps[dim] != NULL)
      enzo::print(fptr, "CubeDump[{}]            = {}\n", dim, CubeDumps[dim]);

  enzo::print(fptr, "NumberOfGhostZones    = {}\n", NumberOfGhostZones);
  enzo::print(fptr, "LoadBalancing          = {}\n", LoadBalancing);
  enzo::print(fptr, "ResetLoadBalancing     = {}\n", ResetLoadBalancing);
  enzo::print(fptr, "LoadBalancingCycleSkip = {}\n", LoadBalancingCycleSkip);
  enzo::print(fptr, "LoadBalancingMinLevel  = {}\n", LoadBalancingMinLevel);
  enzo::print(fptr, "LoadBalancingMaxLevel  = {}\n", LoadBalancingMaxLevel);

  enzo::print(fptr, "ConductionDynamicRebuildHierarchy = {}\n", ConductionDynamicRebuildHierarchy);
  enzo::print(fptr, "ConductionDynamicRebuildMinLevel  = {}\n", ConductionDynamicRebuildMinLevel);
  for (dim = 0; dim < MAX_DEPTH_OF_HIERARCHY; dim++) {
    if (RebuildHierarchyCycleSkip[dim] != 1) {
      enzo::print(fptr, "RebuildHierarchyCycleSkip[{}] = {}\n", dim,
                  RebuildHierarchyCycleSkip[dim]);
    }
  }

  for (dim = 0; dim < MAX_TIME_ACTIONS; dim++)
    if (TimeActionType[dim] > 0) {
      enzo::print(fptr, "TimeActionType[{}]      = {}\n", dim, TimeActionType[dim]);
      if (ComovingCoordinates)
        enzo::print(fptr, "TimeActionRedshift[{}]  = {}\n", dim,
                    enzo::full_prec(TimeActionRedshift[dim]));
      else
        enzo::print(fptr, "TimeActionTime[{}]      = {}\n", dim,
                    enzo::full_prec(TimeActionTime[dim]));
      enzo::print(fptr, "TimeActionParameter[{}] = {:g}\n", dim, TimeActionParameter[dim]);
    }

  enzo::print(fptr, "StaticHierarchy     = {}\n", MetaData.StaticHierarchy);

  enzo::print(fptr, "TopGridRank         = {}\n", MetaData.TopGridRank);
  enzo::print(fptr, "TopGridDimensions   = ");
  WriteListOfInts(fptr, MetaData.TopGridRank, MetaData.TopGridDims);
  enzo::print(fptr, "\n");

  enzo::print(fptr, "TopGridGravityBoundary = {}\n", MetaData.GravityBoundary);

#ifdef TRANSFER
  if (MetaData.RadHydroParameterFname != NULL)
    enzo::print(fptr, "RadHydroParamfile = {}\n", MetaData.RadHydroParameterFname);
#endif
  enzo::print(fptr, "ImplicitProblem = {}\n", ImplicitProblem);
#ifdef EMISSIVITY
  enzo::print(fptr, "StarMakerEmissivityField = {}\n", StarMakerEmissivityField);
  enzo::print(fptr, "uv_param = {:g}\n", uv_param);
#endif
  enzo::print(fptr, "RadiativeTransferFLD   = {}\n", RadiativeTransferFLD);

  enzo::print(fptr, "ParticleBoundaryType   = {}\n", MetaData.ParticleBoundaryType);
  enzo::print(fptr, "NumberOfParticles      = {} (do not modify)\n", MetaData.NumberOfParticles);

  enzo::print(fptr, "CourantSafetyNumber    = {:f}\n", MetaData.CourantSafetyNumber);
  enzo::print(fptr, "PPMFlatteningParameter = {}\n", MetaData.PPMFlatteningParameter);
  enzo::print(fptr, "PPMDiffusionParameter  = {}\n", MetaData.PPMDiffusionParameter);
  enzo::print(fptr, "PPMSteepeningParameter = {}\n\n", MetaData.PPMSteepeningParameter);

  /* write global Parameters */

  enzo::print(fptr, "ProblemType                    = {}\n", ProblemType);
#ifdef NEW_PROBLEM_TYPES
  enzo::print(fptr, "ProblemTypeName                = {}\n", ProblemTypeName);
#endif
  enzo::print(fptr, "HydroMethod                    = {}\n", HydroMethod);
  enzo::print(fptr, "huge_number                    = {:e}\n", huge_number);
  enzo::print(fptr, "tiny_number                    = {:e}\n", tiny_number);
  enzo::print(fptr, "Gamma                          = {:g}\n", Gamma);
  enzo::print(fptr, "PressureFree                   = {}\n", PressureFree);
  /* FDM: write FDM parameters */
  enzo::print(fptr, "QuantumPressure                = {}\n", QuantumPressure);
  enzo::print(fptr, "FDMCollapseAbsorbingBoundary   = {}\n", FDMCollapseAbsorbingBoundary);
  enzo::print(fptr, "FDMMass                        = {:f}\n", FDMMass);

  enzo::print(fptr, "RefineBy                       = {}\n", RefineBy);
  enzo::print(fptr, "MaximumRefinementLevel         = {}\n", MaximumRefinementLevel);
  enzo::print(fptr, "MaximumGravityRefinementLevel  = {}\n", MaximumGravityRefinementLevel);
  enzo::print(fptr, "MaximumParticleRefinementLevel = {}\n", MaximumParticleRefinementLevel);
  enzo::print(fptr, "CellFlaggingMethod             = ");
  WriteListOfInts(fptr, MAX_FLAGGING_METHODS, CellFlaggingMethod);
  for (Eint i = 0; i < EnabledActiveParticlesCount; i++) {
    enzo::print(fptr, "AppendActiveParticleType = {}\n",
                EnabledActiveParticles[i]->particle_name.c_str());
  }  // This needs to be after CellFlaggingMethod to make sure must
  // refine active particles are configured correctly on restart.
  // There's probably a better way to do this.
  enzo::print(fptr, "ActiveParticleDensityThreshold = {:g}\n", ActiveParticleDensityThreshold);
  enzo::print(fptr, "SmartStarAccretion             = {}\n", SmartStarAccretion);
  enzo::print(fptr, "SmartStarFeedback              = {}\n", SmartStarFeedback);
  enzo::print(fptr, "SmartStarEddingtonCap          = {}\n", SmartStarEddingtonCap);
  enzo::print(fptr, "SmartStarBHFeedback              = {}\n", SmartStarBHFeedback);
  enzo::print(fptr, "SmartStarBHRadiativeFeedback        = {}\n", SmartStarBHRadiativeFeedback);
  enzo::print(fptr, "SmartStarBHJetFeedback              = {}\n", SmartStarBHJetFeedback);
  enzo::print(fptr, "SmartStarBHThermalFeedback              = {}\n", SmartStarBHThermalFeedback);
  enzo::print(fptr, "SmartStarStellarRadiativeFeedback        = {}\n",
              SmartStarStellarRadiativeFeedback);
  enzo::print(fptr, "SmartStarFeedbackEnergyCoupling       = {:g}\n",
              SmartStarFeedbackEnergyCoupling);
  enzo::print(fptr, "SmartStarFeedbackJetsThresholdMass    = {:g}\n",
              SmartStarFeedbackJetsThresholdMass);
  enzo::print(fptr, "SmartStarJetVelocity                  = {:g}\n", SmartStarJetVelocity);
  enzo::print(fptr, "SmartStarSuperEddingtonAdjustment     = {}\n",
              SmartStarSuperEddingtonAdjustment);
  enzo::print(fptr, "SmartStarSMSLifetime                  = {:g}\n", SmartStarSMSLifetime);
  enzo::print(fptr, "FluxCorrection                 = {}\n", FluxCorrection);
  enzo::print(fptr, "UseCoolingTimestep             = {}\n", UseCoolingTimestep);
  enzo::print(fptr, "CoolingTimestepSafetyFactor    = {:g}\n", CoolingTimestepSafetyFactor);
  enzo::print(fptr, "InterpolationMethod            = {}\n", InterpolationMethod);
  enzo::print(fptr, "ConservativeInterpolation      = {}\n", ConservativeInterpolation);
  enzo::print(fptr, "MinimumEfficiency              = {:g}\n", MinimumEfficiency);
  enzo::print(fptr, "SubgridSizeAutoAdjust          = {}\n", SubgridSizeAutoAdjust);
  enzo::print(fptr, "OptimalSubgridsPerProcessor    = {}\n", OptimalSubgridsPerProcessor);
  enzo::print(fptr, "MinimumSubgridEdge             = {}\n", MinimumSubgridEdge);
  enzo::print(fptr, "MaximumSubgridSize             = {}\n", MaximumSubgridSize);
  enzo::print(fptr, "CriticalGridRatio              = {:g}\n", CriticalGridRatio);

  enzo::print(fptr, "NumberOfBufferZones            = {}\n\n", NumberOfBufferZones);

  enzo::print(fptr, "FastSiblingLocatorEntireDomain      = {}\n", FastSiblingLocatorEntireDomain);
  enzo::print(fptr, "MustRefineRegionMinRefinementLevel  = {}\n",
              MustRefineRegionMinRefinementLevel);
  enzo::print(fptr, "MetallicityRefinementMinLevel       = {}\n", MetallicityRefinementMinLevel);
  enzo::print(fptr, "MetallicityRefinementMinMetallicity = {:g}\n",
              MetallicityRefinementMinMetallicity);
  enzo::print(fptr, "MetallicityRefinementMinDensity     = {:g}\n",
              MetallicityRefinementMinDensity);

  enzo::print(fptr, "DomainLeftEdge         = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, DomainLeftEdge);
  enzo::print(fptr, "DomainRightEdge        = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, DomainRightEdge);
  enzo::print(fptr, "GridVelocity           = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, GridVelocity);
  enzo::print(fptr, "RefineRegionAutoAdjust = {}\n", RefineRegionAutoAdjust);
  enzo::print(fptr, "RefineRegionLeftEdge   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, RefineRegionLeftEdge);
  enzo::print(fptr, "RefineRegionRightEdge  = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, RefineRegionRightEdge);
  enzo::print(fptr, "MustRefineRegionLeftEdge   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, MustRefineRegionLeftEdge);
  enzo::print(fptr, "MustRefineRegionRightEdge  = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, MustRefineRegionRightEdge);
  enzo::print(fptr, "RefineRegionTimeType   = {}\n", RefineRegionTimeType);
  enzo::print(fptr, "MustRefineRegionTimeType   = {}\n", MustRefineRegionTimeType);
  enzo::print(fptr, "MustRefineParticlesLeftEdge   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, MustRefineParticlesLeftEdge);
  enzo::print(fptr, "MustRefineParticlesRightEdge  = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, MustRefineParticlesRightEdge);
  enzo::print(fptr, "\n");
  if (RefineRegionFile != NULL)
    enzo::print(fptr, "RefineRegionFile       = {}\n", RefineRegionFile);
  if (MustRefineRegionFile != NULL)
    enzo::print(fptr, "MustRefineRegionFile       = {}\n", MustRefineRegionFile);

  enzo::print(fptr, "UseCoolingRefineRegion    = {}\n", UseCoolingRefineRegion);
  enzo::print(fptr, "EvolveCoolingRefineRegion = {}\n", EvolveCoolingRefineRegion);
  enzo::print(fptr, "CoolingRefineRegionLeftEdge   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, CoolingRefineRegionLeftEdge);
  enzo::print(fptr, "CoolingRefineRegionRightEdge  = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, CoolingRefineRegionRightEdge);
  enzo::print(fptr, "CoolingRefineRegionTimeType   = {}\n", CoolingRefineRegionTimeType);
  if (CoolingRefineRegionFile != NULL)
    enzo::print(fptr, "CoolingRefineRegionFile     = {}\n", CoolingRefineRegionFile);

  enzo::print(fptr, "\n");
  enzo::print(fptr, "\n");

  if (DatabaseLocation != NULL)
    enzo::print(fptr, "DatabaseLocation       = {}\n", DatabaseLocation);
  enzo::print(fptr, "\n");
  enzo::print(fptr, "\n");

  for (dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
    if (DataLabel[dim])
      enzo::print(fptr, "DataLabel[{}]              = {}\n", dim, DataLabel[dim]);
    if (DataUnits[dim])
      enzo::print(fptr, "DataUnits[{}]              = {}\n", dim, DataUnits[dim]);
    if (DataLabel[dim]) {
      if ((strstr(DataLabel[dim], "Density") != NULL) ||
          (strstr(DataLabel[dim], "Colour") != NULL)) {
        if (strstr(DataLabel[dim], "CR") != NULL) {
          enzo::print(fptr, "#DataCGSConversionFactor[{}] = {:g}\n", dim,
                      VelocityUnits * VelocityUnits * DensityUnits);
        } else {
          enzo::print(fptr, "#DataCGSConversionFactor[{}] = {:g}\n", dim, DensityUnits);
        }
      }
      if (strstr(DataLabel[dim], "velocity") != NULL) {
        enzo::print(fptr, "#DataCGSConversionFactor[{}] = {}\n", dim,
                    enzo::full_prec(VelocityUnits));
      }
    }
  }
  enzo::print(fptr, "#TimeUnits                 = {}\n", enzo::full_prec(TimeUnits));
  enzo::print(fptr, "#TemperatureUnits          = {}\n", enzo::full_prec(TemperatureUnits));
  enzo::print(fptr, "\n");

  enzo::print(fptr, "UniformGravity             = {}\n", UniformGravity);
  enzo::print(fptr, "UniformGravityDirection    = {}\n", UniformGravityDirection);
  enzo::print(fptr, "UniformGravityConstant     = {:g}\n", UniformGravityConstant);

  enzo::print(fptr, "PointSourceGravity           = {}\n", PointSourceGravity);
  enzo::print(fptr, "PointSourceGravityPosition   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, PointSourceGravityPosition);
  enzo::print(fptr, "PointSourceGravityConstant   = {:g}\n", PointSourceGravityConstant);
  enzo::print(fptr, "PointSourceGravityCoreRadius = {:g}\n\n", PointSourceGravityCoreRadius);

  enzo::print(fptr, "DiskGravity                        = {}\n", DiskGravity);
  enzo::print(fptr, "DiskGravityPosition                = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, DiskGravityPosition);
  enzo::print(fptr, "DiskGravityAngularMomentum         = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, DiskGravityAngularMomentum);
  enzo::print(fptr, "DiskGravityStellarDiskMass         = {:g}\n", DiskGravityStellarDiskMass);
  enzo::print(fptr, "DiskGravityStellarDiskScaleHeightR = {:g}\n",
              DiskGravityStellarDiskScaleHeightR);
  enzo::print(fptr, "DiskGravityStellarDiskScaleHeightz = {:g}\n",
              DiskGravityStellarDiskScaleHeightz);
  enzo::print(fptr, "DiskGravityStellarBulgeMass        = {:g}\n", DiskGravityStellarBulgeMass);
  enzo::print(fptr, "DiskGravityStellarBulgeR           = {:g}\n", DiskGravityStellarBulgeR);
  enzo::print(fptr, "DiskGravityDarkMatterUseNFW        = {}\n", DiskGravityDarkMatterUseNFW);
  enzo::print(fptr, "DiskGravityDarkMatterMass          = {:g}\n", DiskGravityDarkMatterMass);
  enzo::print(fptr, "DiskGravityDarkMatterConcentration = {:g}\n",
              DiskGravityDarkMatterConcentration);
  enzo::print(fptr, "DiskGravityDarkMatterUseB95        = {}\n", DiskGravityDarkMatterUseB95);
  enzo::print(fptr, "DiskGravityDarkMatterR             = {:g}\n", DiskGravityDarkMatterR);
  enzo::print(fptr, "DiskGravityDarkMatterDensity       = {:g}\n", DiskGravityDarkMatterDensity);

  enzo::print(fptr, "ExternalGravity           = {}\n", ExternalGravity);
  enzo::print(fptr, "ExternalGravityConstant     = {:f}\n", ExternalGravityConstant);
  enzo::print(fptr, "ExternalGravityRadius     = {:f}\n", ExternalGravityRadius);
  enzo::print(fptr, "ExternalGravityDensity     = {:f}\n", ExternalGravityDensity);
  enzo::print(fptr, "ExternalGravityPosition   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, ExternalGravityPosition);
  enzo::print(fptr, "ExternalGravityOrientation   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, ExternalGravityOrientation);

  enzo::print(fptr, "SelfGravity                    = {}\n", SelfGravity);
  enzo::print(fptr, "SelfGravityGasOff              = {}\n", SelfGravityGasOff);
  enzo::print(fptr, "AccretionKernal                = {}\n", AccretionKernal);
  enzo::print(fptr, "GravitationalConstant          = {:e}\n", GravitationalConstant);
  enzo::print(fptr, "ComputePotential               = {}\n", ComputePotential);
  enzo::print(fptr, "PotentialIterations            = {}\n", PotentialIterations);
  enzo::print(fptr, "WritePotential                 = {}\n", WritePotential);
  enzo::print(fptr, "ParticleSubgridDepositMode     = {}\n", ParticleSubgridDepositMode);

  enzo::print(fptr, "InlineHaloFinder               = {}\n", InlineHaloFinder);
  enzo::print(fptr, "HaloFinderSubfind              = {}\n", HaloFinderSubfind);
  enzo::print(fptr, "HaloFinderCycleSkip            = {}\n", HaloFinderCycleSkip);
  enzo::print(fptr, "HaloFinderRunAfterOutput       = {}\n", HaloFinderRunAfterOutput);
  enzo::print(fptr, "HaloFinderOutputParticleList   = {}\n", HaloFinderOutputParticleList);
  enzo::print(fptr, "HaloFinderMinimumSize          = {}\n", HaloFinderMinimumSize);
  enzo::print(fptr, "HaloFinderLinkingLength        = {:f}\n", HaloFinderLinkingLength);
  enzo::print(fptr, "HaloFinderTimestep             = {:f}\n", HaloFinderTimestep);
  enzo::print(fptr, "HaloFinderLastTime             = {:f}\n\n", HaloFinderLastTime);

  enzo::print(fptr, "GalaxySimulationRPSWind            = {}\n", GalaxySimulationRPSWind);
  enzo::print(fptr, "GalaxySimulationRPSWindShockSpeed  = {:g}\n",
              GalaxySimulationRPSWindShockSpeed);
  enzo::print(fptr, "GalaxySimulationRPSWindDelay       = {:g}\n", GalaxySimulationRPSWindDelay);
  enzo::print(fptr, "GalaxySimulationRPSWindDensity     = {:g}\n", GalaxySimulationRPSWindDensity);
  enzo::print(fptr, "GalaxySimulationRPSWindTotalEnergy = {:g}\n",
              GalaxySimulationRPSWindTotalEnergy);
  enzo::print(fptr, "GalaxySimulationRPSWindPressure    = {:g}\n", GalaxySimulationRPSWindPressure);
  enzo::print(fptr, "GalaxySimulationRPSWindVelocity    = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, GalaxySimulationRPSWindVelocity);
  enzo::print(fptr, "GalaxySimulationPreWindDensity     = {:g}\n", GalaxySimulationPreWindDensity);
  enzo::print(fptr, "GalaxySimulationPreWindTotalEnergy = {:g}\n",
              GalaxySimulationPreWindTotalEnergy);
  enzo::print(fptr, "GalaxySimulationPreWindVelocity    = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, GalaxySimulationPreWindVelocity);

  enzo::print(fptr, "DualEnergyFormalism         = {}\n", DualEnergyFormalism);
  enzo::print(fptr, "DualEnergyFormalismEta1     = {:e}\n", DualEnergyFormalismEta1);
  enzo::print(fptr, "DualEnergyFormalismEta2     = {:e}\n", DualEnergyFormalismEta2);
  enzo::print(fptr, "ParticleCourantSafetyNumber = {:f}\n\n", ParticleCourantSafetyNumber);
  enzo::print(fptr, "RootGridCourantSafetyNumber = {:f}\n\n", RootGridCourantSafetyNumber);
  enzo::print(fptr, "RandomForcing                  = {}\n", RandomForcing);
  enzo::print(fptr, "RandomForcingEdot              = {}\n", enzo::full_prec(RandomForcingEdot));
  enzo::print(fptr, "DrivenFlowProfile              = {}\n", DrivenFlowProfile);
  if (DrivenFlowProfile)
    Forcing.WriteParameters(fptr);
  enzo::print(fptr, "UseSGSModel                    = {}\n", UseSGSModel);
  enzo::print(fptr, "SGSFilterWidth                 = {:f}\n", SGSFilterWidth);
  enzo::print(fptr, "SGSFilterStencil               = {}\n", SGSFilterStencil);
  enzo::print(fptr, "SGSFilterWeights               = {:f} {:f} {:f} {:f}\n", SGSFilterWeights[0],
              SGSFilterWeights[1], SGSFilterWeights[2], SGSFilterWeights[3]);
  enzo::print(fptr, "SGScoeffERS2M2Star             = {:f}\n", SGScoeffERS2M2Star);
  enzo::print(fptr, "SGScoeffEVStarEnS2Star         = {:f}\n", SGScoeffEVStarEnS2Star);
  enzo::print(fptr, "SGScoeffEnS2StarTrace          = {:f}\n", SGScoeffEnS2StarTrace);
  enzo::print(fptr, "SGScoeffNLemfCompr             = {:f}\n", SGScoeffNLemfCompr);
  enzo::print(fptr, "SGScoeffNLu                    = {:f}\n", SGScoeffNLu);
  enzo::print(fptr, "SGScoeffNLuNormedEnS2Star      = {:f}\n", SGScoeffNLuNormedEnS2Star);
  enzo::print(fptr, "SGScoeffNLb                    = {:f}\n", SGScoeffNLb);
  enzo::print(fptr, "use_grackle                 = {}\n", use_grackle);
  enzo::print(fptr, "RadiativeCooling               = {}\n", RadiativeCooling);
  enzo::print(fptr, "RadiativeCoolingModel          = {}\n", RadiativeCoolingModel);
  enzo::print(fptr, "GadgetEquilibriumCooling       = {}\n", GadgetEquilibriumCooling);
  enzo::print(fptr, "MultiSpecies                   = {}\n", MultiSpecies);
  enzo::print(fptr, "CIECooling                     = {}\n", CIECooling);
  enzo::print(fptr, "H2OpticalDepthApproximation    = {}\n", H2OpticalDepthApproximation);
  enzo::print(fptr, "ThreeBodyRate                  = {}\n", ThreeBodyRate);
  enzo::print(fptr, "H2FormationOnDust              = {}\n", H2FormationOnDust);
  enzo::print(fptr, "CloudyCoolingGridFile          = {}\n",
              CloudyCoolingData.CloudyCoolingGridFile);
  enzo::print(fptr, "IncludeCloudyHeating           = {}\n",
              CloudyCoolingData.IncludeCloudyHeating);
  enzo::print(fptr, "CMBTemperatureFloor            = {}\n", CloudyCoolingData.CMBTemperatureFloor);
  enzo::print(fptr, "CloudyElectronFractionFactor   = {:f}\n",
              CloudyCoolingData.CloudyElectronFractionFactor);
  enzo::print(fptr, "MetalCooling                   = {}\n", MetalCooling);
  enzo::print(fptr, "MetalCoolingTable              = {}\n", MetalCoolingTable);
  enzo::print(fptr, "RadiativeTransfer              = {}\n", RadiativeTransfer);
  enzo::print(fptr, "RadiationXRaySecondaryIon      = {}\n", RadiationXRaySecondaryIon);
  enzo::print(fptr, "RadiationXRayComptonHeating    = {}\n", RadiationXRayComptonHeating);
  enzo::print(fptr, "CRModel                        = {}\n", CRModel);
  enzo::print(fptr, "CRDiffusion                    = {}\n", CRDiffusion);
  enzo::print(fptr, "CRHeating                      = {}\n", CRHeating);
  enzo::print(fptr, "CRStreaming                    = {}\n", CRStreaming);
  enzo::print(fptr, "CRStreamVelocityFactor         = {:f}\n", CRStreamVelocityFactor);
  enzo::print(fptr, "CRStreamStabilityFactor        = {:f}\n", CRStreamStabilityFactor);
  enzo::print(fptr, "CRkappa                        = {:f}\n", CRkappa);
  enzo::print(fptr, "CRCourantSafetyNumber          = {:f}\n", CRCourantSafetyNumber);
  enzo::print(fptr, "CRFeedback                     = {:f}\n", CRFeedback);
  enzo::print(fptr, "CRdensFloor                    = {:f}\n", CRdensFloor);
  enzo::print(fptr, "CRmaxSoundSpeed                = {:f}\n", CRmaxSoundSpeed);
  enzo::print(fptr, "CRgamma                        = {:f}\n", CRgamma);
  enzo::print(fptr, "CosmologySimulationUniformCR   = {:f}\n",
              CosmologySimulationUniformCR);  // FIXME
  enzo::print(fptr, "ShockMethod                    = {}\n", ShockMethod);
  enzo::print(fptr, "ShockTemperatureFloor          = {:f}\n", ShockTemperatureFloor);
  enzo::print(fptr, "StorePreShockFields            = {}\n", StorePreShockFields);
  enzo::print(fptr, "FindShocksOnlyOnOutput         = {}\n", FindShocksOnlyOnOutput);
  enzo::print(fptr, "RadiationFieldType             = {}\n", RadiationFieldType);
  enzo::print(fptr, "TabulatedLWBackground          = {}\n", TabulatedLWBackground);
  enzo::print(fptr, "AdjustUVBackground             = {}\n", AdjustUVBackground);
  enzo::print(fptr, "AdjustUVBackgroundHighRedshift = {}\n", AdjustUVBackgroundHighRedshift);
  enzo::print(fptr, "SetUVBAmplitude                = {:g}\n", SetUVBAmplitude);
  enzo::print(fptr, "SetHeIIHeatingScale            = {:g}\n", SetHeIIHeatingScale);
  enzo::print(fptr, "RadiationFieldLevelRecompute   = {}\n", RadiationFieldLevelRecompute);
  enzo::print(fptr, "RadiationFieldRedshift         = {:f}\n", RadiationFieldRedshift);
  enzo::print(fptr, "RadiationShield                = {}\n", RadiationData.RadiationShield);
  enzo::print(fptr, "RadiationSpectrumNormalization = {:g}\n", CoolData.f3);
  enzo::print(fptr, "RadiationSpectrumSlope         = {:g}\n", CoolData.alpha0);
  enzo::print(fptr, "CoolDataf0to3                  = {:f}\n", CoolData.f0to3);
  enzo::print(fptr, "RadiationRedshiftOn            = {:f}\n", CoolData.RadiationRedshiftOn);
  enzo::print(fptr, "RadiationRedshiftOff           = {:f}\n", CoolData.RadiationRedshiftOff);
  enzo::print(fptr, "RadiationRedshiftFullOn        = {:f}\n", CoolData.RadiationRedshiftFullOn);
  enzo::print(fptr, "RadiationRedshiftDropOff       = {:f}\n", CoolData.RadiationRedshiftDropOff);
  enzo::print(fptr, "HydrogenFractionByMass         = {:f}\n", CoolData.HydrogenFractionByMass);
  enzo::print(fptr, "DeuteriumToHydrogenRatio       = {:f}\n", CoolData.DeuteriumToHydrogenRatio);
  enzo::print(fptr, "SolarMetalFractionByMass       = {:f}\n", CoolData.SolarMetalFractionByMass);
  enzo::print(fptr, "NumberOfTemperatureBins        = {}\n", CoolData.NumberOfTemperatureBins);
  enzo::print(fptr, "CoolDataIh2co                  = {}\n", CoolData.ih2co);
  enzo::print(fptr, "CoolDataIpiht                  = {}\n", CoolData.ipiht);
  enzo::print(fptr, "TemperatureStart               = {:f}\n", CoolData.TemperatureStart);
  enzo::print(fptr, "TemperatureEnd                 = {:f}\n", CoolData.TemperatureEnd);
  enzo::print(fptr, "CoolDataCompXray               = {:f}\n", CoolData.comp_xray);
  enzo::print(fptr, "CoolDataTempXray               = {:f}\n", CoolData.temp_xray);
  enzo::print(fptr, "NumberOfDustTemperatureBins    = {}\n", RateData.NumberOfDustTemperatureBins);
  enzo::print(fptr, "DustTemperatureStart           = {:f}\n", RateData.DustTemperatureStart);
  enzo::print(fptr, "DustTemperatureEnd             = {:f}\n", RateData.DustTemperatureEnd);
  enzo::print(fptr, "PhotoelectricHeating           = {}\n", PhotoelectricHeating);
  enzo::print(fptr, "PhotoelectricHeatingRate       = {:g}\n", PhotoelectricHeatingRate);

  enzo::print(fptr, "VelAnyl                        = {}\n", VelAnyl);
  enzo::print(fptr, "BAnyl                          = {}\n", BAnyl);
  enzo::print(fptr, "WriteExternalAccel             = {}\n", WriteExternalAccel);

  // Negative number means that it was flagged from the command line.  Don't propagate.
  if (OutputCoolingTime < 0)
    enzo::print(fptr, "OutputCoolingTime              = {}\n", 0);
  else
    enzo::print(fptr, "OutputCoolingTime              = {}\n", OutputCoolingTime);
  enzo::print(fptr, "OutputTemperature              = {}\n", OutputTemperature);
  if (OutputDustTemperature < 0)
    enzo::print(fptr, "OutputDustTemperature          = {}\n", 0);
  else
    enzo::print(fptr, "OutputDustTemperature          = {}\n", OutputDustTemperature);

  // Negative number means that it was flagged from the command line.  Don't propagate.
  if (OutputSmoothedDarkMatter < 0)
    enzo::print(fptr, "OutputSmoothedDarkMatter       = {}\n", 0);
  else
    enzo::print(fptr, "OutputSmoothedDarkMatter       = {}\n", OutputSmoothedDarkMatter);
  enzo::print(fptr, "SmoothedDarkMatterNeighbors    = {}\n", SmoothedDarkMatterNeighbors);
  enzo::print(fptr, "OutputGriddedStarParticle      = {}\n", OutputGriddedStarParticle);

  enzo::print(fptr, "ZEUSLinearArtificialViscosity    = {:g}\n", ZEUSLinearArtificialViscosity);
  enzo::print(fptr, "ZEUSQuadraticArtificialViscosity = {:g}\n", ZEUSQuadraticArtificialViscosity);
  enzo::print(fptr, "UseMinimumPressureSupport        = {}\n", UseMinimumPressureSupport);
  enzo::print(fptr, "MinimumPressureSupportParameter  = {:f}\n", MinimumPressureSupportParameter);
  enzo::print(fptr, "RefineByJeansLengthSafetyFactor  = {:f}\n", RefineByJeansLengthSafetyFactor);
  enzo::print(fptr, "JeansRefinementColdTemperature  = {:f}\n", JeansRefinementColdTemperature);
  enzo::print(fptr, "RefineByResistiveLengthSafetyFactor  = {:f}\n",
              RefineByResistiveLengthSafetyFactor);
  enzo::print(fptr, "MustRefineParticlesRefineToLevel = {}\n", MustRefineParticlesRefineToLevel);
  enzo::print(fptr, "MustRefineParticlesCreateParticles = {}\n",
              MustRefineParticlesCreateParticles);
  enzo::print(fptr, "MustRefineParticlesRefineToLevelAutoAdjust = {}\n",
              MustRefineParticlesRefineToLevelAutoAdjust);
  enzo::print(fptr, "MustRefineParticlesMinimumMass = {:f}\n", MustRefineParticlesMinimumMass);
  enzo::print(fptr, "ParticleTypeInFile               = {}\n", ParticleTypeInFile);
  enzo::print(fptr, "WriteGhostZones                  = {}\n", WriteGhostZones);
  enzo::print(fptr, "ReadGhostZones                   = {}\n", ReadGhostZones);
  enzo::print(fptr, "OutputParticleTypeGrouping       = {}\n", OutputParticleTypeGrouping);
  enzo::print(fptr, "MoveParticlesBetweenSiblings     = {}\n", MoveParticlesBetweenSiblings);
  enzo::print(fptr, "ParticleSplitterIterations       = {}\n", ParticleSplitterIterations);
  enzo::print(fptr, "ParticleSplitterRandomSeed       = {}\n", ParticleSplitterRandomSeed);
  enzo::print(fptr, "ParticleSplitterChildrenParticleSeparation     = {:f}\n",
              ParticleSplitterChildrenParticleSeparation);
  enzo::print(fptr, "ParticleSplitterFraction         =  ");
  WriteListOfFloats(fptr, MAX_SPLIT_ITERATIONS, ParticleSplitterFraction);
  enzo::print(fptr, "ParticleSplitterCenter         =  ");
  WriteListOfFloats(fptr, 3, ParticleSplitterCenter);
  enzo::print(fptr, "ParticleSplitterCenterRegion         =  ");
  WriteListOfFloats(fptr, MAX_SPLIT_ITERATIONS, ParticleSplitterCenterRegion);
  enzo::print(fptr, "ParticleSplitterMustRefine       = {}\n", ParticleSplitterMustRefine);
  enzo::print(fptr, "ParticleSplitterMustRefineIDFile = {}\n", ParticleSplitterMustRefineIDFile);
  enzo::print(fptr, "ResetMagneticField               = {}\n", ResetMagneticField);
  enzo::print(fptr, "ResetMagneticFieldAmplitude      = {:g} {:g} {:g}\n",
              ResetMagneticFieldAmplitude[0], ResetMagneticFieldAmplitude[1],
              ResetMagneticFieldAmplitude[2]);

  for (Eint ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
    if (AvoidRefineRegionLevel[ireg] != INT_UNDEFINED) {
      enzo::print(fptr, "AvoidRefineRegionLevel[{}] = {}\n", ireg, AvoidRefineRegionLevel[ireg]);
      enzo::print(fptr, "AvoidRefineRegionLeftEdge[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, AvoidRefineRegionLeftEdge[ireg]);
      enzo::print(fptr, "AvoidRefineRegionRightEdge[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, AvoidRefineRegionRightEdge[ireg]);
    }
  }

  enzo::print(fptr, "MultiRefineRegionMaximumOuterLevel  = {}\n",
              MultiRefineRegionMaximumOuterLevel);
  enzo::print(fptr, "MultiRefineRegionMinimumOuterLevel  = {}\n",
              MultiRefineRegionMinimumOuterLevel);

  for (Eint ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
    if (MultiRefineRegionGeometry[ireg] >= 0) {
      enzo::print(fptr, "MultiRefineRegionMaximumLevel[{}] = {}\n", ireg,
                  MultiRefineRegionMaximumLevel[ireg]);

      enzo::print(fptr, "MultiRefineRegionMinimumLevel[{}] = {}\n", ireg,
                  MultiRefineRegionMinimumLevel[ireg]);

      enzo::print(fptr, "MultiRefineRegionGeometry[{}] = {}\n", ireg,
                  MultiRefineRegionGeometry[ireg]);

      enzo::print(fptr, "MultiRefineRegionRadius[{}] = {}\n", ireg,
                  enzo::full_prec(MultiRefineRegionRadius[ireg]));

      enzo::print(fptr, "MultiRefineRegionWidth[{}] = {}\n", ireg,
                  enzo::full_prec(MultiRefineRegionWidth[ireg]));

      enzo::print(fptr, "MultiRefineRegionStaggeredRefinement[{}] ={}\n", ireg,
                  enzo::full_prec(MultiRefineRegionStaggeredRefinement[ireg]));

      enzo::print(fptr, "MultiRefineRegionLeftEdge[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, MultiRefineRegionLeftEdge[ireg]);

      enzo::print(fptr, "MultiRefineRegionRightEdge[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, MultiRefineRegionRightEdge[ireg]);

      enzo::print(fptr, "MultiRefineRegionCenter[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, MultiRefineRegionCenter[ireg]);

      enzo::print(fptr, "MultiRefineRegionOrientation[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, MultiRefineRegionOrientation[ireg]);

      enzo::print(fptr, "\n");
    }
  }

  for (Eint ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
    if (StaticRefineRegionLevel[ireg] != INT_UNDEFINED) {
      enzo::print(fptr, "StaticRefineRegionLevel[{}] = {}\n", ireg, StaticRefineRegionLevel[ireg]);
      enzo::print(fptr, "StaticRefineRegionLeftEdge[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, StaticRefineRegionLeftEdge[ireg]);
      enzo::print(fptr, "StaticRefineRegionRightEdge[{}] = ", ireg);
      WriteListOfFloats(fptr, MAX_DIMENSION, StaticRefineRegionRightEdge[ireg]);
      enzo::print(fptr, "\n");
    }
  }

  enzo::print(fptr, "ParallelRootGridIO              = {}\n", ParallelRootGridIO);
  enzo::print(fptr, "ParallelParticleIO              = {}\n", ParallelParticleIO);
  enzo::print(fptr, "Unigrid                         = {}\n", Unigrid);
  enzo::print(fptr, "UnigridTranspose                = {}\n", UnigridTranspose);
  enzo::print(fptr, "NumberOfRootGridTilesPerDimensionPerProcessor = {}\n",
              NumberOfRootGridTilesPerDimensionPerProcessor);
  enzo::print(fptr, "HybridParallelRootGridSplit     = {}\n", HybridParallelRootGridSplit);
  enzo::print(fptr, "PartitionNestedGrids            = {}\n", PartitionNestedGrids);
  enzo::print(fptr, "ExtractFieldsOnly               = {}\n", ExtractFieldsOnly);
  enzo::print(fptr, "CubeDumpEnabled                 = {}\n", CubeDumpEnabled);
  enzo::print(fptr, "UserDefinedRootGridLayout       = {} {} {}\n", UserDefinedRootGridLayout[0],
              UserDefinedRootGridLayout[1], UserDefinedRootGridLayout[2]);

  enzo::print(fptr, "Debug1                          = {}\n", debug1);
  enzo::print(fptr, "Debug2                          = {}\n", debug2);

  enzo::print(fptr, "MemoryLimit                     = {}\n", MemoryLimit);

#ifdef STAGE_INPUT
  enzo::print(fptr, "StageInput                      = {}\n", StageInput);
  enzo::print(fptr, "LocalPath                       = {}\n", LocalPath);
  enzo::print(fptr, "GlobalPath                      = {}\n", GlobalPath);
#endif

#ifdef OOC_BOUNDARY

  enzo::print(fptr, "ExternalBoundaryIO              = {}\n", ExternalBoundaryIO);
  enzo::print(fptr, "ExternalBoundaryTypeIO          = {}\n", ExternalBoundaryTypeIO);
  enzo::print(fptr, "ExternalBoundaryValueIO         = {}\n", ExternalBoundaryValueIO);
  enzo::print(fptr, "SimpleConstantBoundary          = {}\n", SimpleConstantBoundary);

#endif

  enzo::print(fptr, "SlopeFlaggingFields = {} {} {} {} {} {} {}\n", SlopeFlaggingFields[0],
              SlopeFlaggingFields[1], SlopeFlaggingFields[2], SlopeFlaggingFields[3],
              SlopeFlaggingFields[4], SlopeFlaggingFields[5], SlopeFlaggingFields[6]);

  enzo::print(fptr, "MinimumSlopeForRefinement = {:g} {:g} {:g} {:g} {:g} {:g} {:g}\n",
              MinimumSlopeForRefinement[0], MinimumSlopeForRefinement[1],
              MinimumSlopeForRefinement[2], MinimumSlopeForRefinement[3],
              MinimumSlopeForRefinement[4], MinimumSlopeForRefinement[5],
              MinimumSlopeForRefinement[6]);

  enzo::print(fptr, "SecondDerivativeFlaggingFields = {} {} {} {} {} {} {}\n",
              SecondDerivativeFlaggingFields[0], SecondDerivativeFlaggingFields[1],
              SecondDerivativeFlaggingFields[2], SecondDerivativeFlaggingFields[3],
              SecondDerivativeFlaggingFields[4], SecondDerivativeFlaggingFields[5],
              SecondDerivativeFlaggingFields[6]);

  enzo::print(fptr, "MinimumSecondDerivativeForRefinement = {:g} {:g} {:g} {:g} {:g} {:g} {:g}\n",
              MinimumSecondDerivativeForRefinement[0], MinimumSecondDerivativeForRefinement[1],
              MinimumSecondDerivativeForRefinement[2], MinimumSecondDerivativeForRefinement[3],
              MinimumSecondDerivativeForRefinement[4], MinimumSecondDerivativeForRefinement[5],
              MinimumSecondDerivativeForRefinement[6]);

  enzo::print(fptr, "SecondDerivativeEpsilon = {:g}\n", SecondDerivativeEpsilon);

  enzo::print(fptr, "MinimumOverDensityForRefinement = {:g} {:g} {:g} {:g} {:g} {:g} {:g}\n",
              MinimumOverDensityForRefinement[0], MinimumOverDensityForRefinement[1],
              MinimumOverDensityForRefinement[2], MinimumOverDensityForRefinement[3],
              MinimumOverDensityForRefinement[4], MinimumOverDensityForRefinement[5],
              MinimumOverDensityForRefinement[6]);

  enzo::print(fptr, "MinimumMassForRefinement = {:.9g} {:.9g} {:.9g} {:.9g} {:.9g} {:.9g} {:.9g}\n",
              MinimumMassForRefinement[0] * massu, MinimumMassForRefinement[1] * massu,
              MinimumMassForRefinement[2] * massu, MinimumMassForRefinement[3] * massu,
              MinimumMassForRefinement[4] * massu, MinimumMassForRefinement[5] * massu,
              MinimumMassForRefinement[6] * massu);

  enzo::print(fptr, "MinimumMassForRefinementLevelExponent = {:f} {:f} {:f} {:f} {:f} {:f} {:f}\n",
              MinimumMassForRefinementLevelExponent[0], MinimumMassForRefinementLevelExponent[1],
              MinimumMassForRefinementLevelExponent[2], MinimumMassForRefinementLevelExponent[3],
              MinimumMassForRefinementLevelExponent[4], MinimumMassForRefinementLevelExponent[5],
              MinimumMassForRefinementLevelExponent[6]);

  enzo::print(fptr, "MinimumShearForRefinement             = {:e}\n", MinimumShearForRefinement);
  enzo::print(fptr, "OldShearMethod                        = {}\n", OldShearMethod);
  enzo::print(fptr, "MinimumPressureJumpForRefinement      = {:e}\n",
              MinimumPressureJumpForRefinement);
  enzo::print(fptr, "MinimumEnergyRatioForRefinement       = {:e}\n",
              MinimumEnergyRatioForRefinement);
  enzo::print(fptr, "ShockwaveRefinementMinMach            = {:f}\n", ShockwaveRefinementMinMach);
  enzo::print(fptr, "ShockwaveRefinementMinVelocity        = {:f}\n",
              ShockwaveRefinementMinVelocity);
  enzo::print(fptr, "ShockwaveRefinementMaxLevel           = {}\n", ShockwaveRefinementMaxLevel);
  enzo::print(fptr, "ComovingCoordinates                   = {}\n", ComovingCoordinates);
  enzo::print(fptr, "StarParticleCreation                  = {}\n", StarParticleCreation);
  enzo::print(fptr, "BigStarFormation                      = {}\n", BigStarFormation);
  enzo::print(fptr, "BigStarFormationDone                  = {}\n", BigStarFormationDone);
  enzo::print(fptr, "BigStarSeparation                     = {:f}\n", BigStarSeparation);
  enzo::print(fptr, "SimpleQ                               = {:g}\n", SimpleQ);
  enzo::print(fptr, "SimpleRampTime                        = {:f}\n", SimpleRampTime);
  enzo::print(fptr, "StarFormationOncePerRootGridTimeStep  = {}\n",
              StarFormationOncePerRootGridTimeStep);
  enzo::print(fptr, "StarParticleFeedback                  = {}\n", StarParticleFeedback);
  enzo::print(fptr, "StarParticleRadiativeFeedback         = {}\n", StarParticleRadiativeFeedback);
  enzo::print(fptr, "NumberOfParticleAttributes            = {}\n", NumberOfParticleAttributes);

  /* Sink particles (for present day star formation) & winds */
  enzo::print(fptr, "SinkMergeDistance                     = {:f}\n", SinkMergeDistance);
  enzo::print(fptr, "SinkMergeMass                         = {:f}\n", SinkMergeMass);
  enzo::print(fptr, "StellarWindFeedback                   = {}\n", StellarWindFeedback);
  enzo::print(fptr, "StellarWindTurnOnMass                 = {:f}\n", StellarWindTurnOnMass);
  enzo::print(fptr, "MSStellarWindTurnOnMass                 = {:f}\n", MSStellarWindTurnOnMass);

  enzo::print(fptr, "StarMakerOverDensityThreshold         = {:g}\n",
              StarMakerOverDensityThreshold);
  enzo::print(fptr, "StarMakerUseOverDensityThreshold      = {}\n",
              StarMakerUseOverDensityThreshold);
  enzo::print(fptr, "StarMakerMaximumFractionCell          = {:g}\n", StarMakerMaximumFractionCell);
  enzo::print(fptr, "StarMakerSHDensityThreshold           = {:g}\n", StarMakerSHDensityThreshold);
  enzo::print(fptr, "StarMakerTimeIndependentFormation     = {}\n",
              StarMakerTimeIndependentFormation);
  enzo::print(fptr, "StarMakerMassEfficiency               = {:g}\n", StarMakerMassEfficiency);
  enzo::print(fptr, "StarMakerMinimumMass                  = {:g}\n", StarMakerMinimumMass);
  enzo::print(fptr, "StarMakerMinimumDynamicalTime         = {:g}\n",
              StarMakerMinimumDynamicalTime);
  enzo::print(fptr, "StarMassEjectionFraction              = {:g}\n", StarMassEjectionFraction);
  enzo::print(fptr, "StarMetalYield                        = {:g}\n", StarMetalYield);
  enzo::print(fptr, "StarEnergyToThermalFeedback           = {:g}\n", StarEnergyToThermalFeedback);
  enzo::print(fptr, "StarEnergyToStellarUV                 = {:g}\n", StarEnergyToStellarUV);
  enzo::print(fptr, "StarEnergyToQuasarUV                  = {:g}\n", StarEnergyToQuasarUV);
  enzo::print(fptr, "StarFeedbackKineticFraction           = {:g}\n", StarFeedbackKineticFraction);
  enzo::print(fptr, "StarMakerExplosionDelayTime           = {:g}\n", StarMakerExplosionDelayTime);
  enzo::print(fptr, "StarFeedbackDistRadius                = {}\n", StarFeedbackDistRadius);
  enzo::print(fptr, "StarFeedbackDistCellStep              = {}\n", StarFeedbackDistCellStep);
  enzo::print(fptr, "StarMakerUseJeansMass                 = {}\n", StarMakerUseJeansMass);
  enzo::print(fptr, "StarMakerVelDivCrit                   = {}\n", StarMakerVelDivCrit);
  enzo::print(fptr, "StarMakerSelfBoundCrit                = {}\n", StarMakerSelfBoundCrit);
  enzo::print(fptr, "StarMakerThermalCrit                  = {}\n", StarMakerThermalCrit);
  enzo::print(fptr, "StarMakerH2Crit                       = {}\n", StarMakerH2Crit);
  enzo::print(fptr, "StarMakerTemperatureThreshold         = {:g}\n",
              StarMakerTemperatureThreshold);
  enzo::print(fptr, "StarMakerTypeIaSNe                    = {}\n", StarMakerTypeIaSNe);
  enzo::print(fptr, "StarMakerTypeIISNeMetalField          = {}\n", StarMakerTypeIISNeMetalField);
  enzo::print(fptr, "StarMakerPlanetaryNebulae             = {}\n", StarMakerPlanetaryNebulae);
  enzo::print(fptr, "MultiMetals                           = {}\n\n", MultiMetals);
  enzo::print(fptr, "IsotropicConduction                   = {}\n", IsotropicConduction);
  enzo::print(fptr, "AnisotropicConduction                 = {}\n", AnisotropicConduction);
  enzo::print(fptr, "IsotropicConductionSpitzerFraction    = {:f}\n",
              IsotropicConductionSpitzerFraction);
  enzo::print(fptr, "AnisotropicConductionSpitzerFraction  = {:f}\n",
              AnisotropicConductionSpitzerFraction);
  enzo::print(fptr, "ConductionCourantSafetyNumber   = {:f}\n", ConductionCourantSafetyNumber);
  enzo::print(fptr, "SpeedOfLightTimeStepLimit             = {}\n", SpeedOfLightTimeStepLimit);

  enzo::print(fptr, "IsothermalSoundSpeed                  = {:g}\n", IsothermalSoundSpeed);

  enzo::print(fptr, "StarClusterUseMetalField              = {}\n", StarClusterUseMetalField);
  enzo::print(fptr, "StarClusterUnresolvedModel            = {}\n", StarClusterUnresolvedModel);
  enzo::print(fptr, "StarClusterMinDynamicalTime           = {:g}\n", StarClusterMinDynamicalTime);
  enzo::print(fptr, "StarClusterIonizingLuminosity         = {:g}\n",
              StarClusterIonizingLuminosity);
  enzo::print(fptr, "StarClusterHeliumIonization           = {}\n", StarClusterHeliumIonization);
  enzo::print(fptr, "StarClusterSNEnergy                   = {:g}\n", StarClusterSNEnergy);
  enzo::print(fptr, "StarClusterSNRadius                   = {:g}\n", StarClusterSNRadius);
  enzo::print(fptr, "StarClusterFormEfficiency             = {:g}\n", StarClusterFormEfficiency);
  enzo::print(fptr, "StarClusterMinimumMass                = {:g}\n", StarClusterMinimumMass);
  enzo::print(fptr, "StarClusterCombineRadius              = {:g}\n", StarClusterCombineRadius);
  enzo::print(fptr, "StarClusterRegionLeftEdge             = {:f} {:f} {:f}\n",
              StarClusterRegionLeftEdge[0], StarClusterRegionLeftEdge[1],
              StarClusterRegionLeftEdge[2]);
  enzo::print(fptr, "StarClusterRegionRightEdge            = {:f} {:f} {:f}\n",
              StarClusterRegionRightEdge[0], StarClusterRegionRightEdge[1],
              StarClusterRegionRightEdge[2]);
  enzo::print(fptr, "PopIIIStarMass                        = {:g}\n", PopIIIStarMass);
  enzo::print(fptr, "PopIIIInitialMassFunction             = {}\n", PopIIIInitialMassFunction);
  enzo::print(fptr, "PopIIIInitialMassFunctionSeed         = {}\n", PopIIIInitialMassFunctionSeed);
  enzo::print(fptr, "PopIIIInitialMassFunctionCalls        = {}\n", PopIIIInitialMassFunctionCalls);
  enzo::print(fptr, "PopIIIMassRange                       = {:f} {:f}\n", PopIIILowerMassCutoff,
              PopIIIUpperMassCutoff);
  enzo::print(fptr, "PopIIIInitialMassFunctionSlope        = {:f}\n",
              PopIIIInitialMassFunctionSlope);
  enzo::print(fptr, "PopIIIHeliumIonization                = {}\n", PopIIIHeliumIonization);
  enzo::print(fptr, "PopIIIBlackHoles                      = {}\n", PopIIIBlackHoles);
  enzo::print(fptr, "PopIIIBHLuminosityEfficiency          = {:f}\n", PopIIIBHLuminosityEfficiency);
  enzo::print(fptr, "PopIIIOverDensityThreshold            = {:g}\n", PopIIIOverDensityThreshold);
  enzo::print(fptr, "PopIIIH2CriticalFraction              = {:g}\n", PopIIIH2CriticalFraction);
  enzo::print(fptr, "PopIIIMetalCriticalFraction           = {:g}\n", PopIIIMetalCriticalFraction);
  enzo::print(fptr, "PopIIISupernovaExplosions             = {}\n", PopIIISupernovaExplosions);
  enzo::print(fptr, "PopIIISupernovaRadius                 = {:g}\n", PopIIISupernovaRadius);
  enzo::print(fptr, "PopIIISupernovaUseColour              = {}\n", PopIIISupernovaUseColour);
  enzo::print(fptr, "PopIIISupernovaMustRefine             = {}\n", PopIIISupernovaMustRefine);
  enzo::print(fptr, "PopIIISupernovaMustRefineResolution   = {}\n",
              PopIIISupernovaMustRefineResolution);

  enzo::print(fptr, "PopIIIColorDensityThreshold           = {:g}\n", PopIIIColorDensityThreshold);
  enzo::print(fptr, "PopIIIColorMass                       = {:g}\n", PopIIIColorMass);
  enzo::print(fptr, "PopIIIUseHypernova                    = {}\n", PopIIIUseHypernova);
  enzo::print(fptr, "PopIIIOutputOnFeedback                = {}\n\n", PopIIIOutputOnFeedback);

  enzo::print(fptr, "MBHAccretion                          = {}\n", MBHAccretion);
  enzo::print(fptr, "MBHAccretionRadius                    = {:g}\n", MBHAccretionRadius);
  enzo::print(fptr, "MBHAccretingMassRatio                 = {:g}\n", MBHAccretingMassRatio);
  enzo::print(fptr, "MBHAccretionFixedTemperature          = {:g}\n", MBHAccretionFixedTemperature);
  enzo::print(fptr, "MBHAccretionFixedRate                 = {:g}\n", MBHAccretionFixedRate);
  enzo::print(fptr, "MBHTurnOffStarFormation               = {}\n", MBHTurnOffStarFormation);
  enzo::print(fptr, "MBHCombineRadius                      = {:g}\n", MBHCombineRadius);
  enzo::print(fptr, "MBHMinDynamicalTime                   = {:g}\n", MBHMinDynamicalTime);
  enzo::print(fptr, "MBHMinimumMass                        = {:g}\n\n", MBHMinimumMass);

  enzo::print(fptr, "MBHFeedback                           = {}\n", MBHFeedback);
  enzo::print(fptr, "MBHFeedbackRadiativeEfficiency        = {:g}\n",
              MBHFeedbackRadiativeEfficiency);
  enzo::print(fptr, "MBHFeedbackEnergyCoupling             = {:g}\n", MBHFeedbackEnergyCoupling);
  enzo::print(fptr, "MBHFeedbackMassEjectionFraction       = {:g}\n",
              MBHFeedbackMassEjectionFraction);
  enzo::print(fptr, "MBHFeedbackMetalYield                 = {:g}\n", MBHFeedbackMetalYield);
  enzo::print(fptr, "MBHFeedbackThermalRadius              = {:g}\n", MBHFeedbackThermalRadius);
  enzo::print(fptr, "MBHFeedbackJetsThresholdMass          = {:g}\n\n",
              MBHFeedbackJetsThresholdMass);

  enzo::print(fptr, "MBHParticleIO                         = {}\n", MBHParticleIO);
  if (MBHParticleIOFilename != NULL)
    enzo::print(fptr, "MBHParticleIOFilename               = {}\n", MBHParticleIOFilename);
  if (MBHInsertLocationFilename != NULL)
    enzo::print(fptr, "MBHInsertLocationFilename           = {}\n\n", MBHInsertLocationFilename);

  enzo::print(fptr, "ClusterSMBHFeedback           = {}\n", ClusterSMBHFeedback);
  enzo::print(fptr, "ClusterSMBHJetMdot            = {:f}\n", ClusterSMBHJetMdot);
  enzo::print(fptr, "ClusterSMBHJetVelocity        = {:f}\n", ClusterSMBHJetVelocity);
  enzo::print(fptr, "ClusterSMBHJetRadius          = {:f}\n", ClusterSMBHJetRadius);
  enzo::print(fptr, "ClusterSMBHJetLaunchOffset    = {:f}\n", ClusterSMBHJetLaunchOffset);
  enzo::print(fptr, "ClusterSMBHStartTime          = {:f}\n", ClusterSMBHStartTime);
  enzo::print(fptr, "ClusterSMBHTramp              = {:f}\n", ClusterSMBHTramp);
  enzo::print(fptr, "ClusterSMBHJetOpenAngleRadius = {:f}\n", ClusterSMBHJetOpenAngleRadius);
  enzo::print(fptr, "ClusterSMBHFastJetRadius      = {:f}\n", ClusterSMBHFastJetRadius);
  enzo::print(fptr, "ClusterSMBHFastJetVelocity    = {:f}\n", ClusterSMBHFastJetVelocity);
  enzo::print(fptr, "ClusterSMBHJetEdot            = {:f}\n", ClusterSMBHJetEdot);
  enzo::print(fptr, "ClusterSMBHKineticFraction    = {:f}\n", ClusterSMBHKineticFraction);
  enzo::print(fptr, "ClusterSMBHJetAngleTheta      = {:f}\n", ClusterSMBHJetAngleTheta);
  enzo::print(fptr, "ClusterSMBHJetAnglePhi        = {:f}\n", ClusterSMBHJetAnglePhi);
  enzo::print(fptr, "ClusterSMBHJetPrecessionPeriod= {:f}\n", ClusterSMBHJetPrecessionPeriod);
  enzo::print(fptr, "ClusterSMBHCalculateGasMass   = {}\n", ClusterSMBHCalculateGasMass);
  enzo::print(fptr, "ClusterSMBHFeedbackSwitch     = {}\n", ClusterSMBHFeedbackSwitch);
  enzo::print(fptr, "ClusterSMBHEnoughColdGas      = {:f}\n", ClusterSMBHEnoughColdGas);
  enzo::print(fptr, "ClusterSMBHAccretionTime      = {:f}\n", ClusterSMBHAccretionTime);
  enzo::print(fptr, "ClusterSMBHJetDim             = {}\n", ClusterSMBHJetDim);
  enzo::print(fptr, "ClusterSMBHAccretionEpsilon   = {:f}\n", ClusterSMBHAccretionEpsilon);
  enzo::print(fptr, "ClusterSMBHDiskRadius         = {:f}\n", ClusterSMBHDiskRadius);
  enzo::print(fptr, "ClusterSMBHBCG                = {:f}\n", ClusterSMBHBCG);
  enzo::print(fptr, "ClusterSMBHMass               = {:f}\n", ClusterSMBHMass);
  enzo::print(fptr, "EllipticalGalaxyRe            = {:f}\n", EllipticalGalaxyRe);
  enzo::print(fptr, "OldStarFeedbackAlpha          = {:f}\n", OldStarFeedbackAlpha);
  enzo::print(fptr, "SNIaFeedbackEnergy            = {:f}\n", SNIaFeedbackEnergy);
  enzo::print(fptr, "StellarWindSpeed              = {:f}\n", StellarWindSpeed);
  enzo::print(fptr, "StellarWindDensity              = {:f}\n", StellarWindDensity);
  enzo::print(fptr, "StellarWindRadius              = {:f}\n", StellarWindRadius);
  enzo::print(fptr, "StellarWindTemperature         = {:f}\n", StellarWindTemperature);
  enzo::print(fptr, "StellarWindCenterPosition   = ");
  WriteListOfFloats(fptr, MetaData.TopGridRank, StellarWindCenterPosition);

  enzo::print(fptr, "H2StarMakerEfficiency              = {:g}\n", H2StarMakerEfficiency);
  enzo::print(fptr, "H2StarMakerNumberDensityThreshold  = {:g}\n",
              H2StarMakerNumberDensityThreshold);
  enzo::print(fptr, "H2StarMakerMinimumMass             = {:g}\n", H2StarMakerMinimumMass);
  enzo::print(fptr, "H2StarMakerMinimumH2FractionForStarFormation = {:g}\n",
              H2StarMakerMinimumH2FractionForStarFormation);
  enzo::print(fptr, "H2StarMakerStochastic              = {}\n", H2StarMakerStochastic);
  enzo::print(fptr, "H2StarMakerUseSobolevColumn        = {}\n", H2StarMakerUseSobolevColumn);
  enzo::print(fptr, "H2StarMakerSigmaOverR              = {:g}\n", H2StarMakerSigmaOverR);
  enzo::print(fptr, "H2StarMakerAssumeColdWarmPressureBalance = {}\n",
              H2StarMakerAssumeColdWarmPressureBalance);
  enzo::print(fptr, "H2StarMakerH2DissociationFlux_MW   = {:g}\n",
              H2StarMakerH2DissociationFlux_MW);
  enzo::print(fptr, "H2StarMakerH2FloorInColdGas        = {:g}\n\n", H2StarMakerH2FloorInColdGas);
  enzo::print(fptr, "H2StarMakerColdGasTemperature      = {:g}\n\n", H2StarMakerColdGasTemperature);

  enzo::print(fptr, "StarMakerMinimumMassRamp           = {}\n", StarMakerMinimumMassRamp);
  enzo::print(fptr, "StarMakerMinimumMassRampStartTime  = {:g}\n",
              StarMakerMinimumMassRampStartTime);
  enzo::print(fptr, "StarMakerMinimumMassRampStartMass  = {:g}\n",
              StarMakerMinimumMassRampStartMass);
  enzo::print(fptr, "StarMakerMinimumMassRampEndTime    = {:g}\n", StarMakerMinimumMassRampEndTime);
  enzo::print(fptr, "StarMakerMinimumMassRampEndMass    = {:g}\n", StarMakerMinimumMassRampEndMass);

  enzo::print(fptr, "StarFeedbackThermalEfficiencyRamp           = {}\n",
              StarFeedbackThermalEfficiencyRamp);
  enzo::print(fptr, "StarFeedbackThermalEfficiencyRampStartTime  = {:g}\n",
              StarFeedbackThermalEfficiencyRampStartTime);
  enzo::print(fptr, "StarFeedbackThermalEfficiencyRampStartValue  = {:g}\n",
              StarFeedbackThermalEfficiencyRampStartValue);
  enzo::print(fptr, "StarFeedbackThermalEfficiencyRampEndTime    = {:g}\n",
              StarFeedbackThermalEfficiencyRampEndTime);
  enzo::print(fptr, "StarFeedbackThermalEfficiencyRampEndValue   = {:g}\n",
              StarFeedbackThermalEfficiencyRampEndValue);

  /* Most Stanford additions: */

  enzo::print(fptr, "UseHydro                   = {}\n", UseHydro);
  enzo::print(fptr, "Theta_Limiter              = {:f}\n", Theta_Limiter);
  enzo::print(fptr, "RiemannSolver              = {}\n", RiemannSolver);
  enzo::print(fptr, "RiemannSolverFallback      = {}\n", RiemannSolverFallback);
  enzo::print(fptr, "ConservativeReconstruction = {}\n", ConservativeReconstruction);
  enzo::print(fptr, "PositiveReconstruction     = {}\n", PositiveReconstruction);
  enzo::print(fptr, "ReconstructionMethod       = {}\n", ReconstructionMethod);
  enzo::print(fptr, "UsePhysicalUnit            = {}\n", UsePhysicalUnit);
  enzo::print(fptr, "UseFloor                   = {}\n", UseFloor);
  enzo::print(fptr, "UseViscosity               = {}\n", UseViscosity);
  enzo::print(fptr, "ViscosityCoefficient       = {:g}\n", ViscosityCoefficient);
  enzo::print(fptr, "UseAmbipolarDiffusion      = {}\n", UseAmbipolarDiffusion);
  enzo::print(fptr, "UseResistivity             = {}\n", UseResistivity);
  enzo::print(fptr, "SmallRho                   = {:g}\n", SmallRho);
  enzo::print(fptr, "SmallP                     = {:g}\n", SmallP);
  enzo::print(fptr, "SmallT                     = {:g}\n", SmallT);
  enzo::print(fptr, "MaximumAlvenSpeed          = {:g}\n", MaximumAlvenSpeed);
  enzo::print(fptr, "Coordinate                 = {}\n", Coordinate);
  enzo::print(fptr, "EOSType                    = {}\n", EOSType);
  enzo::print(fptr, "EOSSoundSpeed              = {:g}\n", EOSSoundSpeed);
  enzo::print(fptr, "EOSCriticalDensity         = {:g}\n", EOSCriticalDensity);
  enzo::print(fptr, "EOSGamma                   = {:g}\n", EOSGamma);
  enzo::print(fptr, "Mu                         = {:g}\n", Mu);
  enzo::print(fptr, "DivBDampingLength          = {:g}\n", DivBDampingLength);
  enzo::print(fptr, "UseConstantAcceleration    = {}\n", UseConstantAcceleration);
  enzo::print(fptr, "ConstantAcceleration       = {:g} {:g} {:g}\n", ConstantAcceleration[0],
              ConstantAcceleration[1], ConstantAcceleration[2]);

  enzo::print(fptr, "UseDrivingField            = {}\n", UseDrivingField);
  enzo::print(fptr, "DrivingEfficiency          = {:f}\n", DrivingEfficiency);
  enzo::print(fptr, "MixSpeciesAndColors     = {}\n", MixSpeciesAndColors);
#ifdef ECUDA
  enzo::print(fptr, "UseCUDA = {}\n", UseCUDA);
#endif

  /* Poisson Solver */

  enzo::print(fptr, "PoissonDivergenceCleaningBoundaryBuffer = {}\n",
              PoissonDivergenceCleaningBoundaryBuffer);
  enzo::print(fptr, "UsePoissonDivergenceCleaning            = {}\n", UsePoissonDivergenceCleaning);
  enzo::print(fptr, "PoissonDivergenceCleaningThreshold      = {:g}\n",
              PoissonDivergenceCleaningThreshold);
  enzo::print(fptr, "PoissonApproximationThreshold    = {:g}\n", PoissonApproximationThreshold);
  enzo::print(fptr, "PoissonBoundaryType    = {}\n", PoissonBoundaryType);

  /* Gas Drag */
  enzo::print(fptr, "UseGasDrag                       = {}\n", UseGasDrag);
  enzo::print(fptr, "GasDragCoefficient               = {:f}\n", GasDragCoefficient);

  /* Shearing Box Boundary parameters */
  enzo::print(fptr, "AngularVelocity              = {:f}\n", AngularVelocity);
  enzo::print(fptr, "VelocityGradient             = {:f}\n", VelocityGradient);
  enzo::print(fptr, "ShearingVelocityDirection    = {}\n", ShearingVelocityDirection);
  enzo::print(fptr, "ShearingBoxProblemType    = {}\n\n", ShearingBoxProblemType);

  /* write data which defines the boundary conditions */

  enzo::print(fptr, "LeftFaceBoundaryCondition  = ");
  WriteListOfInts(fptr, MetaData.TopGridRank, (Eint *)MetaData.LeftFaceBoundaryCondition);
  enzo::print(fptr, "RightFaceBoundaryCondition = ");
  WriteListOfInts(fptr, MetaData.TopGridRank, (Eint *)MetaData.RightFaceBoundaryCondition);
  if (MetaData.BoundaryConditionName)
    enzo::print(fptr, "BoundaryConditionName      = {}\n\n", MetaData.BoundaryConditionName);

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
    SmallRho /= rhou;
    SmallP /= presu;
    SmallT /= tempu;
    MaximumAlvenSpeed /= velu;
    EOSSoundSpeed /= velu;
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
  enzo::print(fptr, "MHDCTSlopeLimiter          = {}\n", MHDCTSlopeLimiter);
  enzo::print(fptr, "MHDCTDualEnergyMethod          = {}\n", MHDCTDualEnergyMethod);
  enzo::print(fptr, "MHDCTPowellSource          = {}\n", MHDCTPowellSource);
  enzo::print(fptr, "WriteBoundary          = {}\n", WriteBoundary);
  enzo::print(fptr, "CT_AthenaDissipation          ={:g}\n", CT_AthenaDissipation);
  enzo::print(fptr, "MHD_WriteElectric             ={}\n", MHD_WriteElectric);
  enzo::print(fptr, "tiny_pressure                 ={:g}\n", tiny_pressure);
  enzo::print(fptr, "MHD_CT_Method                 ={}\n", MHD_CT_Method);
  enzo::print(fptr, "NumberOfGhostZones           ={}\n", NumberOfGhostZones);
  enzo::print(fptr, "IsothermalSoundSpeed          ={:g}\n", IsothermalSoundSpeed);
  enzo::print(fptr, "MHD_ProjectB                  ={}\n", MHD_ProjectB);
  enzo::print(fptr, "MHD_ProjectE                  ={}\n", MHD_ProjectE);
  enzo::print(fptr, "EquationOfState               ={}\n", EquationOfState);

  enzo::print(fptr, "CorrectParentBoundaryFlux          = {}\n", CorrectParentBoundaryFlux);

  enzo::print(fptr, "StoreDomainBoundaryMassFlux = {}\n", StoreDomainBoundaryMassFlux);
  enzo::print(fptr, "BoundaryMassFluxFilename = {}\n", BoundaryMassFluxFilename);
  for (dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
    if (BoundaryMassFluxFieldNumbers[dim] >= 0) {
      enzo::print(fptr, "BoundaryMassFluxFieldNumbers[{}]     = {}\n", dim,
                  BoundaryMassFluxFieldNumbers[dim]);
      enzo::print(fptr, "BoundaryMassFluxContainer[{}]        = {:e}\n", dim,
                  BoundaryMassFluxContainer[dim]);
    }
  }

  /* Supernova magnetic seed field */
  enzo::print(fptr, "UseMagneticSupernovaFeedback = {}\n", UseMagneticSupernovaFeedback);
  enzo::print(fptr, "MagneticSupernovaRadius = {:g}\n", MagneticSupernovaRadius);
  enzo::print(fptr, "MagneticSupernovaEnergy = {:g}\n", MagneticSupernovaEnergy);
  enzo::print(fptr, "MagneticSupernovaDuration = {:g}\n", MagneticSupernovaDuration);

  /* Rotating PopIII Stars Model */
  enzo::print(fptr, "PopIIIRotating = {}\n", PopIIIRotating);

  /* Output current time */
  time_t ID;
  ID = time(NULL);
  enzo::print(fptr, "CurrentTimeIdentifier = {}\n", Eint(ID));

  /* If the simulation was given a name, write that. */
  if (MetaData.MetaDataIdentifier != NULL) {
    enzo::print(fptr, "MetaDataIdentifier              = {}\n", MetaData.MetaDataIdentifier);
  }
  /* Write unique simulation identifier. */
  enzo::print(fptr, "MetaDataSimulationUUID          = {}\n", MetaData.SimulationUUID);
#ifdef USE_UUID
  /* Give this dataset a unique identifier. */
  char dset_uuid[MAX_LINE_LENGTH];
  get_uuid(dset_uuid);
  enzo::print(fptr, "MetaDataDatasetUUID             = {}\n", dset_uuid);
#endif
  /* If the restart data had a UUID, write that. */
  if (MetaData.RestartDatasetUUID != NULL) {
    enzo::print(fptr, "MetaDataRestartDatasetUUID      = {}\n", MetaData.RestartDatasetUUID);
  }
  if (MetaData.InitialConditionsUUID != NULL) {
    enzo::print(fptr, "MetaDataInitialConditionsUUID   = {}\n", MetaData.InitialConditionsUUID);
  }

  /* write version info */

  enzo::print(fptr, "VersionNumber              = {:f}\n\n", VERSION);

#ifdef USE_UUID
  if (name != NULL)
    UpdateLocalDatabase(MetaData, ID, dset_uuid, name);
#endif

  return SUCCESS;
}
