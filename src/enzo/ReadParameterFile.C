/***********************************************************************
/
/  READ A PARAMETER FILE
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       June 25, 2006
/  modified2:  Robert Harkness
/  date:       February 29th, 2008
/  modified3:  Robert Harkness
/  date:       May, 2008
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine reads the parameter file in the argument and sets parameters
//   based on it.

#include "preincludes.h"
#include <cmath>
#include <stdlib.h>
#include <unistd.h>
#include <vector>
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "graph/GpuGraphBackend.h"
#include "EnzoChemicalRegistry.h"
#include "cooling/CoupledDust.h"
#include "star/DcbhSvmClassifier.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"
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
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "ActiveParticle.h"
#include "lb/EnzoLoadBalanceConfig.h"

/* This variable is declared here and only used in Grid_ReadGrid. */

/* function prototypes */

void my_exit(int status);
int CosmologyReadParameters(FILE *fptr, FLOAT *StopTime, FLOAT *InitTime);
int GrackleReadParameters(FILE *fptr, FLOAT InitTime);
int GrackleSetDefaultParameters(FILE *fptr);
int ReadUnits(FILE *fptr);
int InitializeCosmicRayData();
int InitializeRateData(FLOAT Time);
int InitializeEquilibriumCoolData(FLOAT Time);
int InitializeGadgetEquilibriumCoolData(FLOAT Time);
int InitializeRadiationFieldData(FLOAT Time);
int ReadEvolveRefineFile(void);

int CheckShearingBoundaryConsistency(TopGridData &MetaData);
void get_uuid(char *buffer);

namespace {

/*
 * Transient parser context shared across the cold startup parameter-line
 * parsers and post-EOF migration, validation, and finalization phases.
 * Owns the scratch string buffer `dummy` (transferred into MetaData/global
 * C-string slots when non-empty) and the pending active-particle name list.
 */
struct ParamParseCtx {
  FILE *fptr = nullptr;
  TopGridData &MetaData;
  Real *Initialdt = nullptr;

  char *dummy = nullptr;
  int dim = 0;
  int int_dummy = 0;
  Real TempFloat = Real(0.0);

  char **active_particle_types = nullptr;
  int active_particles = 0;

  /* Version-gated deprecation tracking (evaluated at EOF once VersionNumber is known). */
  double file_version = 2.6;
  bool version_seen = false;
  enzo::hydro::DeprecationTracker deprecations;

  int legacy_use_hydro = -1;
  int legacy_use_mhd = -1;
  int legacy_use_mhd_ct = -1;
  int legacy_eos = -1;
  Real legacy_eos_cs = Real(0.0);
  bool legacy_eos_cs_seen = false;
  int legacy_use_const_accel = -1;
  Real legacy_const_accel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  bool legacy_const_accel_seen = false;

  Real ug_scalar_val = Real(0.0);
  bool ug_scalar_seen = false;
  bool ug_vec_seen = false;

  int legacy_pos_recon = 0;
  Real legacy_angular_velocity = Real(0.0);
  bool legacy_angular_velocity_seen = false;
  bool sb_angular_velocity_seen = false;
  Real legacy_velocity_gradient = Real(0.0);
  bool legacy_velocity_gradient_seen = false;
  bool sb_velocity_gradient_seen = false;

  Real legacy_discard_real = Real(0.0);
  FLOAT legacy_discard_float = FLOAT(0.0);
  FLOAT legacy_discard_vec[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  int legacy_discard_int = 0;
  std::int64_t legacy_discard_i64 = 0;
  char legacy_discard_str[MAX_LINE_LENGTH] = {};

  // Allocate the active line-value scratch buffer and fixed-capacity type-name table;
  // caller retains ownership of in_fptr, in_meta, and in_dt.
  ParamParseCtx(FILE *in_fptr, TopGridData &in_meta, Real *in_dt)
      : fptr(in_fptr),
        MetaData(in_meta),
        Initialdt(in_dt),
        dummy(new char[MAX_LINE_LENGTH]),
        active_particle_types(new char *[MAX_ACTIVE_PARTICLE_TYPES]) {
    dummy[0] = 0;
  }

  // Free only the current unrotated dummy buffer (rotated slots belong to globals)
  // and the first active_particles pending type-name entries before the array itself.
  ~ParamParseCtx() {
    delete[] dummy;
    if (active_particle_types != nullptr) {
      for (int idx = 0; idx < active_particles; idx++) {
        delete[] active_particle_types[idx];
      }
      delete[] active_particle_types;
    }
  }

  ParamParseCtx(const ParamParseCtx &) = delete;
  ParamParseCtx &operator=(const ParamParseCtx &) = delete;
};

/*
 * ParseMetaDataAndOutputLine
 *
 * Purpose:
 *   Parse simulation lifecycle, output cadence, file/directory naming,
 *   hierarchy I/O, movie, embedded-analysis (Python/libyt/halo finder),
 *   UUID, and diagnostic output parameters from a single parameter line.
 *
 * Inputs/Outputs:
 *   line - Null-terminated parameter line read from the parameter file.
 *   ctx  - Mutable parser context holding MetaData, Initialdt, dummy, and
 *          deprecation tracking state.
 *   Returns the number of parameter keys matched on `line`.
 *
 * Algorithm Steps:
 *   Step 1: Cycle, time, stop, resubmit, and dump-cadence keys.
 *   Step 2: Particle I/O flags, density/subcycle triggers, dump names/dirs.
 *   Step 3: Field labels/units, diagnostic outputs, debug/legacy I/O keys.
 *   Step 4: Metadata UUIDs, VersionNumber, movie, Python/libyt, halo finder.
 *
 * Invariants:
 *   Cold startup rank-collective I/O; string values written into `ctx.dummy`
 *   are rotated by the caller loop once `*ctx.dummy != 0`.
 */
int ParseMetaDataAndOutputLine(const char *line, ParamParseCtx &ctx) {
  TopGridData &MetaData = ctx.MetaData;
  Real *Initialdt = ctx.Initialdt;
  char *&dummy = ctx.dummy;
  int &dim = ctx.dim;
  Real &TempFloat = ctx.TempFloat;
  auto &deprecations = ctx.deprecations;
  int &legacy_discard_int = ctx.legacy_discard_int;
  Real &legacy_discard_real = ctx.legacy_discard_real;
  FLOAT &legacy_discard_float = ctx.legacy_discard_float;
  std::int64_t &legacy_discard_i64 = ctx.legacy_discard_i64;
  char (&legacy_discard_str)[MAX_LINE_LENGTH] = ctx.legacy_discard_str;
  int ret = 0;

  // Step 1: Cycle, time, stop, resubmit, and dump-cadence keys.
  ret += enzo::read_param(line, "InitialCycleNumber", MetaData.CycleNumber);
  ret += enzo::read_param(line, "InitialTime", MetaData.Time);
  ret += enzo::read_param(line, "InitialCPUTime", MetaData.CPUTime);
  ret += enzo::read_param(line, "Initialdt", *(Initialdt));

  ret += enzo::read_param(line, "CheckpointRestart", CheckpointRestart);
  ret += enzo::read_param(line, "StopTime", MetaData.StopTime);
  ret += enzo::read_param(line, "StopCycle", MetaData.StopCycle);
  if (enzo::read_param(line, "StopSteps", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kStopSteps);
    ret++;
  }
  ret += enzo::read_param(line, "StopCPUTime", MetaData.StopCPUTime);
  ret += enzo::read_param(line, "ResubmitOn", MetaData.ResubmitOn);
  if (enzo::read_param_str(line, "ResubmitCommand", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.ResubmitCommand = dummy;

  ret += enzo::read_param(line, "MaximumTopGridTimeStep", MetaData.MaximumTopGridTimeStep);

  ret += enzo::read_param(line, "TimeLastRestartDump", MetaData.TimeLastRestartDump);
  ret += enzo::read_param(line, "dtRestartDump", MetaData.dtRestartDump);
  ret += enzo::read_param(line, "TimeLastDataDump", MetaData.TimeLastDataDump);
  ret += enzo::read_param(line, "dtDataDump", MetaData.dtDataDump);
  if (enzo::read_param(line, "TimeLastHistoryDump", legacy_discard_float) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kTimeLastHistoryDump);
    ret++;
  }
  if (enzo::read_param(line, "dtHistoryDump", legacy_discard_float) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kDtHistoryDump);
    ret++;
  }

  // Step 2: Particle I/O flags, density/subcycle triggers, dump names/dirs.
  ret += enzo::read_param(line, "WriteGhostZones", WriteGhostZones);
  ret += enzo::read_param(line, "ReadGhostZones", ReadGhostZones);
  ret += enzo::read_param(line, "OutputParticleTypeGrouping", OutputParticleTypeGrouping);
  ret += enzo::read_param(line, "ParticleIOFormat", ParticleIOFormat);
  ret += enzo::read_param(line, "ParticleMortonSort", ParticleMortonSort);
  ret += enzo::read_param(line, "TimeLastTracerParticleDump", MetaData.TimeLastTracerParticleDump);
  ret += enzo::read_param(line, "dtTracerParticleDump", MetaData.dtTracerParticleDump);
  ret +=
      enzo::read_param(line, "TimeLastInterpolatedDataDump", MetaData.TimeLastInterpolatedDataDump);
  ret += enzo::read_param(line, "dtInterpolatedDataDump", MetaData.dtInterpolatedDataDump);

  ret += enzo::read_param_array(line, "NewMovieLeftEdge", MetaData.NewMovieLeftEdge, 3);
  ret += enzo::read_param_array(line, "NewMovieRightEdge", MetaData.NewMovieRightEdge, 3);

  ret += enzo::read_param(line, "CycleLastRestartDump", MetaData.CycleLastRestartDump);
  ret += enzo::read_param(line, "CycleSkipRestartDump", MetaData.CycleSkipRestartDump);
  ret += enzo::read_param(line, "CycleLastDataDump", MetaData.CycleLastDataDump);
  ret += enzo::read_param(line, "CycleSkipDataDump", MetaData.CycleSkipDataDump);
  if (enzo::read_param(line, "CycleLastHistoryDump", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kCycleLastHistoryDump);
    ret++;
  }
  if (enzo::read_param(line, "CycleSkipHistoryDump", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kCycleSkipHistoryDump);
    ret++;
  }
  ret += enzo::read_param(line, "CycleSkipGlobalDataDump", MetaData.CycleSkipGlobalDataDump);
  ret += enzo::read_param(line, "OutputFirstTimeAtLevel", MetaData.OutputFirstTimeAtLevel);
  ret += enzo::read_param(line, "StopFirstTimeAtLevel", MetaData.StopFirstTimeAtLevel);
  ret += enzo::read_param(line, "NumberOfOutputsBeforeExit", MetaData.NumberOfOutputsBeforeExit);

  /* Maximum density directed output */
  ret += enzo::read_param(line, "OutputOnDensity", OutputOnDensity);
  if (enzo::read_param(line, "StartDensityOutputs", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kStartDensityOutputs);
    ret++;
  }
  ret += enzo::read_param(line, "CurrentDensityOutput", CurrentDensityOutput);
  ret += enzo::read_param(line, "IncrementDensityOutput", IncrementDensityOutput);
  ret += enzo::read_param(line, "StopFirstTimeAtDensity", StopFirstTimeAtDensity);
  ret += enzo::read_param(line, "StopFirstTimeAtMetalEnrichedDensity",
                          StopFirstTimeAtMetalEnrichedDensity);
  ret += enzo::read_param(line, "EnrichedMetalFraction", EnrichedMetalFraction);

  /* Subcycle directed output */
  ret += enzo::read_param(line, "SubcycleSkipDataDump", MetaData.SubcycleSkipDataDump);
  ret += enzo::read_param(line, "SubcycleLastDataDump", MetaData.SubcycleLastDataDump);
  ret += enzo::read_param(line, "SubcycleNumber", MetaData.SubcycleNumber);

  ret += enzo::read_param(line, "FileDirectedOutput", FileDirectedOutput);

  ret += enzo::read_param(line, "HierarchyFileInputFormat", HierarchyFileInputFormat);
  ret += enzo::read_param(line, "HierarchyFileOutputFormat", HierarchyFileOutputFormat);

  ret += enzo::read_param(line, "RestartDumpNumber", MetaData.RestartDumpNumber);
  ret += enzo::read_param(line, "DataDumpNumber", MetaData.DataDumpNumber);
  ret += enzo::read_param(line, "TimeDumpNumber", MetaData.TimeDumpNumber);
  if (enzo::read_param(line, "HistoryDumpNumber", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kHistoryDumpNumber);
    ret++;
  }
  ret += enzo::read_param(line, "TracerParticleDumpNumber", MetaData.TracerParticleDumpNumber);

  /* Output dump file prefixes and directory paths */
  if (enzo::read_param_str(line, "RestartDumpName", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.RestartDumpName = dummy;
  if (enzo::read_param_str(line, "DataDumpName", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.DataDumpName = dummy;
  if (enzo::read_param_str(line, "TimeDumpName", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.TimeDumpName = dummy;
  if (enzo::read_param_str(line, "HistoryDumpName", legacy_discard_str, MAX_LINE_LENGTH) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kHistoryDumpName);
    ret++;
  }
  if (enzo::read_param_str(line, "TracerParticleDumpName", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.TracerParticleDumpName = dummy;
  if (enzo::read_param_str(line, "RedshiftDumpName", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.RedshiftDumpName = dummy;

  // Dump output directories (legacy history/tracer dirs recorded as deprecated) and cube dumps.
  if (enzo::read_param_str(line, "RestartDumpDir", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.RestartDumpDir = dummy;
  if (enzo::read_param_str(line, "DataDumpDir", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.DataDumpDir = dummy;
  if (enzo::read_param_str(line, "TimeDumpDir", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.TimeDumpDir = dummy;
  if (enzo::read_param_str(line, "HistoryDumpDir", legacy_discard_str, MAX_LINE_LENGTH) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kHistoryDumpDir);
    ret++;
  }
  if (enzo::read_param_str(line, "TracerParticleDumpDir", legacy_discard_str, MAX_LINE_LENGTH) ==
      1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kTracerParticleDumpDir);
    ret++;
  }
  if (enzo::read_param_str(line, "RedshiftDumpDir", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.RedshiftDumpDir = dummy;

  if (enzo::read_param_str(line, "LocalDir", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.LocalDir = dummy;
  if (enzo::read_param_str(line, "GlobalDir", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.GlobalDir = dummy;

  if (enzo::read_param_indexed_str(line, "CubeDump", dim, dummy, MAX_LINE_LENGTH) == 1) {
    if (dim < 0 || dim >= MAX_CUBE_DUMPS) {
      ENZO_VFAIL("CubeDump {} > maximum allowed.\n", dim)
    }
    ret++;
    CubeDumps[dim] = dummy;
  }

  // Step 3: Field labels/units, diagnostic outputs, debug/legacy I/O keys.
  if (enzo::read_param_indexed_str(line, "DataLabel", dim, dummy, MAX_LINE_LENGTH) == 1 &&
      dim >= 0 && dim < MAX_NUMBER_OF_BARYON_FIELDS)
    DataLabel[dim] = dummy;
  if (enzo::read_param_indexed_str(line, "DataUnits", dim, dummy, MAX_LINE_LENGTH) == 1 &&
      dim >= 0 && dim < MAX_NUMBER_OF_BARYON_FIELDS)
    DataUnits[dim] = dummy;

  ret += enzo::read_param(line, "OutputCoolingTime", OutputCoolingTime);
  ret += enzo::read_param(line, "OutputTemperature", OutputTemperature);
  ret += enzo::read_param(line, "OutputDustTemperature", OutputDustTemperature);

  ret += enzo::read_param(line, "OutputSmoothedDarkMatter", OutputSmoothedDarkMatter);
  ret += enzo::read_param(line, "SmoothedDarkMatterNeighbors", SmoothedDarkMatterNeighbors);
  if (enzo::read_param(line, "OutputGriddedStarParticle", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kOutputGriddedStarParticle);
    ret++;
  }

  if (enzo::read_param(line, "ExtractFieldsOnly", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kExtractFieldsOnly);
    ret++;
  }

  ret += enzo::read_param(line, "CubeDumpEnabled", CubeDumpEnabled);
  ret += enzo::read_param(line, "Debug1", debug1);
  ret += enzo::read_param(line, "Debug2", debug2);

  if (enzo::read_param(line, "MemoryLimit", legacy_discard_i64) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kMemoryLimit);
    ret++;
  }
  if (enzo::read_param(line, "StageInput", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kStageInput);
    ret++;
  }
  if (enzo::read_param(line, "ExternalBoundaryIO", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kExternalBoundaryIO);
    ret++;
  }

  // Step 4: Metadata UUIDs, VersionNumber, movie, Python/libyt, halo finder.
  if (enzo::read_param_str(line, "MetaDataIdentifier", dummy, MAX_LINE_LENGTH) == 1) {
    MetaData.MetaDataIdentifier = dummy;
    ret++;
  }
  if (enzo::read_param_str(line, "MetaDataSimulationUUID", dummy, MAX_LINE_LENGTH) == 1) {
    MetaData.SimulationUUID = dummy;
    ret++;
  }
  if (enzo::read_param_str(line, "MetaDataDatasetUUID", dummy, MAX_LINE_LENGTH) == 1) {
    delete[] MetaData.RestartDatasetUUID;
    MetaData.RestartDatasetUUID = dummy;
    ret++;
  }
  if (MetaData.RestartDatasetUUID == NULL) {
    if (enzo::read_param_str(line, "MetaDataRestartDatasetUUID", dummy, MAX_LINE_LENGTH) == 1) {
      MetaData.RestartDatasetUUID = dummy;
      ret++;
    }
  } else {
    char ignored_uuid[MAX_LINE_LENGTH];
    if (enzo::read_param_str(line, "MetaDataRestartDatasetUUID", ignored_uuid, MAX_LINE_LENGTH) ==
        1) {
      ret++;
    }
  }
  if (enzo::read_param_str(line, "MetaDataInitialConditionsUUID", dummy, MAX_LINE_LENGTH) == 1) {
    delete[] MetaData.InitialConditionsUUID;
    MetaData.InitialConditionsUUID = dummy;
    ret++;
  }

  /* Check version number. */
  if (enzo::read_param(line, "VersionNumber", TempFloat) == 1) {
    ret++;
    ctx.file_version = static_cast<double>(TempFloat);
    ctx.version_seen = true;
    if (fabs(TempFloat - VERSION) >= 1.0e-3 && MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "Warning: File VersionNumber = {:.1f} (current Enzo VERSION = {:.1f}).\n",
                  static_cast<double>(TempFloat), static_cast<double>(VERSION));
  }

  /* Read Movie Dump parameters */
  ret += enzo::read_param(line, "MovieSkipTimestep", MovieSkipTimestep);
  ret += enzo::read_param(line, "Movie3DVolumes", Movie3DVolumes);
  ret += enzo::read_param(line, "MovieVertexCentered", MovieVertexCentered);
  ret += enzo::read_param(line, "NewMovieParticleOn", NewMovieParticleOn);
  ret += enzo::read_param_array(line, "MovieDataField", MovieDataField, 6);
  ret += enzo::read_param(line, "NewMovieDumpNumber", NewMovieDumpNumber);
  if (enzo::read_param_str(line, "NewMovieName", dummy, MAX_LINE_LENGTH) == 1)
    NewMovieName = dummy;
  ret += enzo::read_param(line, "MovieTimestepCounter", MetaData.MovieTimestepCounter);

  if (enzo::read_param_str(line, "LocalPath", legacy_discard_str, MAX_LINE_LENGTH) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kLocalPath);
    ret++;
  }
  if (enzo::read_param_str(line, "GlobalPath", legacy_discard_str, MAX_LINE_LENGTH) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kGlobalPath);
    ret++;
  }

  /* Embedded Python */
  ret += enzo::read_param(line, "PythonTopGridSkip", PythonTopGridSkip);
  ret += enzo::read_param(line, "PythonSubcycleSkip", PythonSubcycleSkip);
  ret += enzo::read_param(line, "PythonReloadScript", PythonReloadScript);
#ifdef USE_PYTHON
  ret += enzo::read_param(line, "NumberOfPythonCalls", NumberOfPythonCalls);
  ret += enzo::read_param(line, "NumberOfPythonTopGridCalls", NumberOfPythonTopGridCalls);
  ret += enzo::read_param(line, "NumberOfPythonSubcycleCalls", NumberOfPythonSubcycleCalls);
#endif

#ifdef USE_LIBYT
  ret += enzo::read_param(line, "NumberOfLibytCalls", NumberOfLibytCalls);
  ret += enzo::read_param(line, "NumberOfLibytTopGridCalls", NumberOfLibytTopGridCalls);
  ret += enzo::read_param(line, "NumberOfLibytSubcycleCalls", NumberOfLibytSubcycleCalls);
  ret += enzo::read_param(line, "libyt_script_name", libyt_script_name);
  ret += enzo::read_param(line, "libyt_fig_basename", libyt_fig_basename);
  ret += enzo::read_param(line, "CycleSkipLibytCall", CycleSkipLibytCall);
  ret += enzo::read_param(line, "CycleLastLibytCall", CycleLastLibytCall);
  ret += enzo::read_param(line, "dtLibytCall", dtLibytCall);
  ret += enzo::read_param(line, "TimeLastLibytCall", TimeLastLibytCall);
#endif

  /* EnzoTiming Parameters */
  ret += enzo::read_param(line, "TimingCycleSkip", TimingCycleSkip);

  /* Inline halo finder */
  ret += enzo::read_param(line, "InlineHaloFinder", InlineHaloFinder);
  ret += enzo::read_param(line, "HaloFinderSubfind", HaloFinderSubfind);
  ret += enzo::read_param(line, "HaloFinderOutputParticleList", HaloFinderOutputParticleList);
  ret += enzo::read_param(line, "HaloFinderRunAfterOutput", HaloFinderRunAfterOutput);
  ret += enzo::read_param(line, "HaloFinderLinkingLength", HaloFinderLinkingLength);
  ret += enzo::read_param(line, "HaloFinderMinimumSize", HaloFinderMinimumSize);
  ret += enzo::read_param(line, "HaloFinderCycleSkip", HaloFinderCycleSkip);
  ret += enzo::read_param(line, "HaloFinderTimestep", HaloFinderTimestep);
  ret += enzo::read_param(line, "HaloFinderLastTime", HaloFinderLastTime);

  ret += enzo::read_param(line, "VelAnyl", VelAnyl);
  ret += enzo::read_param(line, "BAnyl", BAnyl);
  ret += enzo::read_param(line, "WriteExternalAccel", WriteExternalAccel);
  ret += enzo::read_param_array(line, "ExtraOutputs", ExtraOutputs, MAX_EXTRA_OUTPUTS);
  ret += enzo::read_param(line, "WriteBoundary", WriteBoundary);
  ret += enzo::read_param(line, "TracerParticlesAddToRestart", TracerParticlesAddToRestart);

  return ret;
}

/*
 * ParseAMRAndBoundaryLine
 *
 * Purpose:
 *   Parse AMR refinement hierarchy controls, load balancing, root-grid
 *   partitioning, static/evolving/cooling refine regions, flagging thresholds,
 *   domain boundary conditions, and galaxy wind boundary inputs.
 *
 * Inputs/Outputs:
 *   line - Null-terminated parameter line read from the parameter file.
 *   ctx  - Mutable parser context holding MetaData, dummy, dim, int_dummy,
 *          and deprecation tracking state.
 *   Returns the number of parameter keys matched on `line`.
 *
 * Algorithm Steps:
 *   Step 1: Ghost zones, load balancing, hierarchy rebuild, top-grid shape.
 *   Step 2: AMR refinement levels, subgrid sizing, domain edges, refine regions.
 *   Step 3: Boundary mass flux, Jeans/MRP/static/avoid regions, root layout.
 *   Step 4: Flagging thresholds, face boundary conditions, galaxy RPS wind.
 *
 * Invariants:
 *   Validates 0-based region and hierarchy level array bounds on read so
 *   out-of-range indices abort immediately via ENZO_VFAIL.
 */
int ParseAMRAndBoundaryLine(const char *line, ParamParseCtx &ctx) {
  TopGridData &MetaData = ctx.MetaData;
  char *&dummy = ctx.dummy;
  int &dim = ctx.dim;
  int &int_dummy = ctx.int_dummy;
  auto &deprecations = ctx.deprecations;
  int &legacy_discard_int = ctx.legacy_discard_int;
  int ret = 0;

  // Step 1: Ghost zones, load balancing, hierarchy rebuild, top-grid shape.
  ret += enzo::read_param(line, "NumberOfGhostZones", NumberOfGhostZones);
  ret += enzo::read_param(line, "LoadBalancing", LoadBalancing);
  ret += enzo::read_param(line, "ResetLoadBalancing", ResetLoadBalancing);
  ret += enzo::read_param(line, "LoadBalancingMinLevel", LoadBalancingMinLevel);
  ret += enzo::read_param(line, "LoadBalancingMaxLevel", LoadBalancingMaxLevel);
  ret += enzo::lb::ReadLoadBalanceConfigParam(line, enzo::lb::GlobalLoadBalanceConfig());

  ret += enzo::read_param(line, "ConductionDynamicRebuildHierarchy",
                          ConductionDynamicRebuildHierarchy);
  ret +=
      enzo::read_param(line, "ConductionDynamicRebuildMinLevel", ConductionDynamicRebuildMinLevel);
  if (enzo::read_param(line, "RebuildHierarchyCycleSkip", int_dummy) == 1) {
    if (int_dummy < 1) {
      ENZO_VFAIL("RebuildHierarchyCycleSkip must be >= 1 (got {}).\n", int_dummy);
    }
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
      RebuildHierarchyCycleSkip[lvl] = int_dummy;
    }
    ret++;
  }
  if (enzo::read_param_indexed_scalar(line, "RebuildHierarchyCycleSkip", dim, int_dummy) == 1) {
    if (dim < 0 || dim >= MAX_DEPTH_OF_HIERARCHY) {
      ENZO_VFAIL("Cannot set RebuildHierarchyCycleSkip[{}], max hierarchy depth = {}.\n", dim,
                 MAX_DEPTH_OF_HIERARCHY);
    }
    if (int_dummy < 1) {
      ENZO_VFAIL("RebuildHierarchyCycleSkip[{}] must be >= 1 (got {}).\n", dim, int_dummy);
    }
    RebuildHierarchyCycleSkip[dim] = int_dummy;
    ret++;
  }

  ret += enzo::read_param(line, "StaticHierarchy", MetaData.StaticHierarchy);
  ret += enzo::read_param(line, "TopGridRank", MetaData.TopGridRank);
  ret += enzo::read_param_array(line, "TopGridDimensions", MetaData.TopGridDims, 3);
  ret += enzo::read_param(line, "TopGridGravityBoundary", MetaData.GravityBoundary);
  ret += enzo::read_param(line, "ParticleBoundaryType", MetaData.ParticleBoundaryType);
  ret += enzo::read_param(line, "NumberOfParticles", MetaData.NumberOfParticles);

  // Step 2: AMR refinement levels, subgrid sizing, domain edges, refine regions.
  ret += enzo::read_param(line, "RefineBy", RefineBy);
  ret += enzo::read_param(line, "MaximumRefinementLevel", MaximumRefinementLevel);
  ret += enzo::read_param(line, "MaximumGravityRefinementLevel", MaximumGravityRefinementLevel);
  ret += enzo::read_param(line, "MaximumParticleRefinementLevel", MaximumParticleRefinementLevel);
  ret +=
      enzo::read_param_array(line, "CellFlaggingMethod", CellFlaggingMethod, MAX_FLAGGING_METHODS);
  ret += enzo::read_param(line, "FluxCorrection", FluxCorrection);
  ret += enzo::read_param(line, "UseCoolingTimestep", UseCoolingTimestep);
  ret += enzo::read_param(line, "CoolingTimestepSafetyFactor", CoolingTimestepSafetyFactor);
  ret += enzo::read_param(line, "InterpolationMethod", InterpolationMethod);
  ret += enzo::read_param(line, "ConservativeInterpolation", ConservativeInterpolation);
  ret += enzo::read_param(line, "MinimumEfficiency", MinimumEfficiency);
  ret += enzo::read_param(line, "SubgridSizeAutoAdjust", SubgridSizeAutoAdjust);
  ret += enzo::read_param(line, "OptimalSubgridsPerProcessor", OptimalSubgridsPerProcessor);
  ret += enzo::read_param(line, "OptimalStaticSubgridsPerProcessor",
                          OptimalStaticSubgridsPerProcessor);
  ret += enzo::read_param(line, "SubgridSizeAutoAdjustMinCells", SubgridSizeAutoAdjustMinCells);
  ret += enzo::read_param(line, "SubgridSizeAutoAdjustMaxCells", SubgridSizeAutoAdjustMaxCells);
  ret += enzo::read_param(line, "SubgridSizeAutoAdjustCoresPerUnit",
                          SubgridSizeAutoAdjustCoresPerUnit);
  ret += enzo::read_param(line, "RepartitionRootGridsOnRestart", RepartitionRootGridsOnRestart);
  ret += enzo::read_param(line, "OptimalRootGridsPerComputeUnit", OptimalRootGridsPerComputeUnit);
  ret += enzo::read_param(line, "MinimumSubgridEdge", MinimumSubgridEdge);
  ret += enzo::read_param(line, "MaximumSubgridSize", MaximumSubgridSize);
  ret += enzo::read_param(line, "CriticalGridRatio", CriticalGridRatio);
  ret += enzo::read_param(line, "NumberOfBufferZones", NumberOfBufferZones);
  ret += enzo::read_param(line, "ProperNestingBufferZones", ProperNestingBufferZones);
  ret += enzo::read_param(line, "FastSiblingLocatorEntireDomain", FastSiblingLocatorEntireDomain);
  ret += enzo::read_param(line, "MustRefineRegionMinRefinementLevel",
                          MustRefineRegionMinRefinementLevel);
  ret += enzo::read_param(line, "MetallicityRefinementMinLevel", MetallicityRefinementMinLevel);
  ret += enzo::read_param(line, "MetallicityRefinementMinMetallicity",
                          MetallicityRefinementMinMetallicity);
  ret += enzo::read_param(line, "MetallicityRefinementMinDensity", MetallicityRefinementMinDensity);

  // Domain bounds, comoving/frame velocity, and static/must-refine box extents.
  ret += enzo::read_param_array(line, "DomainLeftEdge", DomainLeftEdge, 3);
  ret += enzo::read_param_array(line, "DomainRightEdge", DomainRightEdge, 3);
  ret += enzo::read_param_array(line, "GridVelocity", GridVelocity, 3);
  ret += enzo::read_param(line, "RefineRegionAutoAdjust", RefineRegionAutoAdjust);
  ret += enzo::read_param_array(line, "RefineRegionLeftEdge", RefineRegionLeftEdge, 3);
  ret += enzo::read_param_array(line, "RefineRegionRightEdge", RefineRegionRightEdge, 3);
  ret += enzo::read_param_array(line, "MustRefineRegionLeftEdge", MustRefineRegionLeftEdge, 3);
  ret += enzo::read_param_array(line, "MustRefineRegionRightEdge", MustRefineRegionRightEdge, 3);

  /* Parameters for the MultiRefineRegion mechanics */
  ret += enzo::read_param(line, "MultiRefineRegionMaximumOuterLevel",
                          MultiRefineRegionMaximumOuterLevel);
  ret += enzo::read_param(line, "MultiRefineRegionMinimumOuterLevel",
                          MultiRefineRegionMinimumOuterLevel);
  if (enzo::read_param_indexed_scalar(line, "MultiRefineRegionMaximumLevel", dim, int_dummy) == 1) {
    if (dim < 0 || dim > MAX_STATIC_REGIONS - 1)
      ENZO_VFAIL("MultiRefineRegion number {} (MAX_STATIC_REGIONS) > MAX allowed\n", dim);
    ret++;
    MultiRefineRegionMaximumLevel[dim] = int_dummy;
  }
  ret += enzo::read_param_indexed(line, "MultiRefineRegionGeometry", MultiRefineRegionGeometry);
  ret += enzo::read_param_indexed(line, "MultiRefineRegionMinimumLevel",
                                  MultiRefineRegionMinimumLevel);
  ret += enzo::read_param_indexed(line, "MultiRefineRegionRadius", MultiRefineRegionRadius);
  ret += enzo::read_param_indexed(line, "MultiRefineRegionWidth", MultiRefineRegionWidth);
  ret += enzo::read_param_indexed(line, "MultiRefineRegionStaggeredRefinement",
                                  MultiRefineRegionStaggeredRefinement);
  ret += enzo::read_param_indexed_array(line, "MultiRefineRegionCenter", MultiRefineRegionCenter);
  ret += enzo::read_param_indexed_array(line, "MultiRefineRegionOrientation",
                                        MultiRefineRegionOrientation);
  ret +=
      enzo::read_param_indexed_array(line, "MultiRefineRegionLeftEdge", MultiRefineRegionLeftEdge);
  ret += enzo::read_param_indexed_array(line, "MultiRefineRegionRightEdge",
                                        MultiRefineRegionRightEdge);

  /* Read evolving RefineRegion and MustRefineRegion */
  ret += enzo::read_param(line, "RefineRegionTimeType", RefineRegionTimeType);
  if (enzo::read_param_str(line, "RefineRegionFile", dummy, MAX_LINE_LENGTH) == 1) {
    RefineRegionFile = dummy;
    ret++;
  }
  ret += enzo::read_param(line, "MustRefineRegionTimeType", MustRefineRegionTimeType);
  if (enzo::read_param_str(line, "MustRefineRegionFile", dummy, MAX_LINE_LENGTH) == 1) {
    MustRefineRegionFile = dummy;
    ret++;
  }

  /* cooling refinement region inputs */
  ret += enzo::read_param(line, "UseCoolingRefineRegion", UseCoolingRefineRegion);
  if (enzo::read_param(line, "EvolveCoolingRefineRegion", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kEvolveCoolingRefineRegion);
    ret++;
  }
  ret +=
      enzo::read_param_array(line, "CoolingRefineRegionLeftEdge", CoolingRefineRegionLeftEdge, 3);
  ret +=
      enzo::read_param_array(line, "CoolingRefineRegionRightEdge", CoolingRefineRegionRightEdge, 3);
  ret += enzo::read_param(line, "CoolingRefineRegionTimeType", CoolingRefineRegionTimeType);
  if (enzo::read_param_str(line, "CoolingRefineRegionFile", dummy, MAX_LINE_LENGTH) == 1) {
    CoolingRefineRegionFile = dummy;
    ret++;
  }

  // Step 3: Boundary mass flux, Jeans/MRP/static/avoid regions, root layout.
  ret += enzo::read_param(line, "StoreDomainBoundaryMassFlux", StoreDomainBoundaryMassFlux);
  if (enzo::read_param_str(line, "BoundaryMassFluxFilename", dummy, MAX_LINE_LENGTH) == 1) {
    BoundaryMassFluxFilename = dummy;
    ret++;
  }
  ret +=
      enzo::read_param_indexed(line, "BoundaryMassFluxFieldNumbers", BoundaryMassFluxFieldNumbers);
  ret += enzo::read_param_indexed(line, "BoundaryMassFluxContainer", BoundaryMassFluxContainer);

  ret += enzo::read_param(line, "RefineByJeansLengthSafetyFactor", RefineByJeansLengthSafetyFactor);
  ret += enzo::read_param(line, "JeansRefinementColdTemperature", JeansRefinementColdTemperature);
  ret += enzo::read_param(line, "RefineByResistiveLengthSafetyFactor",
                          RefineByResistiveLengthSafetyFactor);
  ret +=
      enzo::read_param(line, "MustRefineParticlesRefineToLevel", MustRefineParticlesRefineToLevel);
  ret += enzo::read_param(line, "MustRefineParticlesCreateParticles",
                          MustRefineParticlesCreateParticles);
  ret +=
      enzo::read_param_array(line, "MustRefineParticlesLeftEdge", MustRefineParticlesLeftEdge, 3);
  ret +=
      enzo::read_param_array(line, "MustRefineParticlesRightEdge", MustRefineParticlesRightEdge, 3);
  ret += enzo::read_param(line, "MustRefineParticlesRefineToLevelAutoAdjust",
                          MustRefineParticlesRefineToLevelAutoAdjust);
  ret += enzo::read_param(line, "MustRefineParticlesMinimumMass", MustRefineParticlesMinimumMass);
  ret += enzo::read_param(line, "ParticleTypeInFile", ParticleTypeInFile);

  /* Static and avoid-refinement subgrid regions */
  if (enzo::read_param_indexed_scalar(line, "AvoidRefineRegionLevel", dim, int_dummy) == 1) {
    if (dim < 0 || dim > MAX_STATIC_REGIONS - 1) {
      ENZO_VFAIL("AvoidRegion number {} (MAX_STATIC_REGIONS) > MAX allowed\n", dim)
    }
    ret++;
    AvoidRefineRegionLevel[dim] = int_dummy;
  }
  ret +=
      enzo::read_param_indexed_array(line, "AvoidRefineRegionLeftEdge", AvoidRefineRegionLeftEdge);
  ret += enzo::read_param_indexed_array(line, "AvoidRefineRegionRightEdge",
                                        AvoidRefineRegionRightEdge);

  if (enzo::read_param_indexed_scalar(line, "StaticRefineRegionLevel", dim, int_dummy) == 1) {
    if (dim < 0 || dim > MAX_STATIC_REGIONS - 1) {
      ENZO_VFAIL("StaticRegion number {} > MAX allowed\n", dim)
    }
    ret++;
    StaticRefineRegionLevel[dim] = int_dummy;
  }
  ret += enzo::read_param_indexed_array(line, "StaticRefineRegionLeftEdge",
                                        StaticRefineRegionLeftEdge);
  ret += enzo::read_param_indexed_array(line, "StaticRefineRegionRightEdge",
                                        StaticRefineRegionRightEdge);

  ret += enzo::read_param(line, "ParallelRootGridIO", ParallelRootGridIO);
  ret += enzo::read_param(line, "ParallelParticleIO", ParallelParticleIO);
  ret += enzo::read_param(line, "Unigrid", Unigrid);
  ret += enzo::read_param(line, "UnigridTranspose", UnigridTranspose);
  ret += enzo::read_param(line, "NumberOfRootGridTilesPerDimensionPerProcessor",
                          NumberOfRootGridTilesPerDimensionPerProcessor);
  ret += enzo::read_param(line, "HybridParallelRootGridSplit", HybridParallelRootGridSplit);
  ret += enzo::read_param_array(line, "UserDefinedRootGridLayout", UserDefinedRootGridLayout, 3);
  ret += enzo::read_param(line, "PartitionNestedGrids", PartitionNestedGrids);

  // Step 4: Flagging thresholds, face boundary conditions, galaxy RPS wind.
#ifdef OOC_BOUNDARY
  ret += enzo::read_param(line, "ExternalBoundaryTypeIO", ExternalBoundaryTypeIO);
  ret += enzo::read_param(line, "ExternalBoundaryValueIO", ExternalBoundaryValueIO);
  ret += enzo::read_param(line, "SimpleConstantBoundary", SimpleConstantBoundary);
#endif

  ret += enzo::read_param_array(line, "SlopeFlaggingFields", SlopeFlaggingFields,
                                MAX_FLAGGING_METHODS);
  ret += enzo::read_param_array(line, "MinimumSlopeForRefinement", MinimumSlopeForRefinement,
                                MAX_FLAGGING_METHODS);
  ret += enzo::read_param_array(line, "SecondDerivativeFlaggingFields",
                                SecondDerivativeFlaggingFields, MAX_FLAGGING_METHODS);
  ret += enzo::read_param_array(line, "MinimumSecondDerivativeForRefinement",
                                MinimumSecondDerivativeForRefinement, MAX_FLAGGING_METHODS);
  ret += enzo::read_param(line, "SecondDerivativeEpsilon", SecondDerivativeEpsilon);
  ret += enzo::read_param_array(line, "MinimumOverDensityForRefinement",
                                MinimumOverDensityForRefinement, MAX_FLAGGING_METHODS);
  ret += enzo::read_param_array(line, "MinimumMassForRefinement", MinimumMassForRefinement,
                                MAX_FLAGGING_METHODS);
  ret += enzo::read_param_array(line, "MinimumMassForRefinementLevelExponent",
                                MinimumMassForRefinementLevelExponent, MAX_FLAGGING_METHODS);
  ret +=
      enzo::read_param(line, "MinimumPressureJumpForRefinement", MinimumPressureJumpForRefinement);
  ret += enzo::read_param(line, "OldShearMethod", OldShearMethod);
  ret += enzo::read_param(line, "MinimumShearForRefinement", MinimumShearForRefinement);
  ret += enzo::read_param(line, "MinimumEnergyRatioForRefinement", MinimumEnergyRatioForRefinement);
  ret += enzo::read_param(line, "ShockwaveRefinementMinMach", ShockwaveRefinementMinMach);
  ret += enzo::read_param(line, "ShockwaveRefinementMinVelocity", ShockwaveRefinementMinVelocity);
  ret += enzo::read_param(line, "ShockwaveRefinementMaxLevel", ShockwaveRefinementMaxLevel);

  /* read data which defines the boundary conditions */
  ret += enzo::read_param_array(line, "LeftFaceBoundaryCondition",
                                MetaData.LeftFaceBoundaryCondition, 3);
  ret += enzo::read_param_array(line, "RightFaceBoundaryCondition",
                                MetaData.RightFaceBoundaryCondition, 3);
  if (enzo::read_param_str(line, "BoundaryConditionName", dummy, MAX_LINE_LENGTH) == 1)
    MetaData.BoundaryConditionName = dummy;

  /* Read Galaxy Simulation Wind Boundary Variables */
  ret += enzo::read_param(line, "GalaxySimulationRPSWind", GalaxySimulationRPSWind);
  ret += enzo::read_param(line, "GalaxySimulationRPSWindShockSpeed",
                          GalaxySimulationRPSWindShockSpeed);
  ret += enzo::read_param(line, "GalaxySimulationRPSWindDelay", GalaxySimulationRPSWindDelay);
  ret += enzo::read_param(line, "GalaxySimulationRPSWindDensity", GalaxySimulationRPSWindDensity);
  ret += enzo::read_param(line, "GalaxySimulationRPSWindTotalEnergy",
                          GalaxySimulationRPSWindTotalEnergy);
  ret += enzo::read_param(line, "GalaxySimulationRPSWindPressure", GalaxySimulationRPSWindPressure);
  ret += enzo::read_param_array(line, "GalaxySimulationRPSWindVelocity",
                                GalaxySimulationRPSWindVelocity, 3);
  ret += enzo::read_param(line, "GalaxySimulationPreWindDensity", GalaxySimulationPreWindDensity);
  ret += enzo::read_param(line, "GalaxySimulationPreWindTotalEnergy",
                          GalaxySimulationPreWindTotalEnergy);
  ret += enzo::read_param_array(line, "GalaxySimulationPreWindVelocity",
                                GalaxySimulationPreWindVelocity, 3);

  ret += enzo::read_param(line, "CorrectParentBoundaryFlux", CorrectParentBoundaryFlux);

  return ret;
}

/*
 * ParseHydroMHDAndCoolingLine
 *
 * Purpose:
 *   Parse hydrodynamics, MHD, MHD-CT, equation-of-state, density/temperature
 *   floors, RK/PPM/Zeus/HP solvers, cosmic rays, thermal conduction, SGS
 *   turbulence, radiative cooling, chemistry, and radiation-background keys.
 *
 * Inputs/Outputs:
 *   line - Null-terminated parameter line read from the parameter file.
 *   ctx  - Mutable parser context holding legacy hydro/EOS/acceleration flags,
 *          dummy, dim, and deprecation tracking state.
 *   Returns the number of parameter keys matched on `line`.
 *
 * Algorithm Steps:
 *   Step 1: Core hydro/PPM/Zeus, dual energy, and SGS model parameters.
 *   Step 2: Radiative cooling, Cloudy/metal cooling, cosmic rays, shocks.
 *   Step 3: Radiation field/rate tables, chemistry registry, conduction.
 *   Step 4: Legacy hydro/MHD toggles, floors, Riemann/HP/EOS, MHD-CT, drag.
 *
 * Invariants:
 *   Records deprecated keys into `ctx.deprecations` without failing early
 *   until `VersionNumber` is known; aborts immediately on retired `UseCUDA`
 *   or obsolete `MHDcLabel` restarts.
 */
int ParseHydroMHDAndCoolingLine(const char *line, ParamParseCtx &ctx) {
  char *&dummy = ctx.dummy;
  int &dim = ctx.dim;
  auto &deprecations = ctx.deprecations;
  int &legacy_use_hydro = ctx.legacy_use_hydro;
  int &legacy_use_mhd = ctx.legacy_use_mhd;
  int &legacy_use_mhd_ct = ctx.legacy_use_mhd_ct;
  int &legacy_eos = ctx.legacy_eos;
  Real &legacy_eos_cs = ctx.legacy_eos_cs;
  int &legacy_use_const_accel = ctx.legacy_use_const_accel;
  Real(&legacy_const_accel)[3] = ctx.legacy_const_accel;
  int &legacy_pos_recon = ctx.legacy_pos_recon;
  Real &legacy_discard_real = ctx.legacy_discard_real;
  int &legacy_discard_int = ctx.legacy_discard_int;
  char (&legacy_discard_str)[MAX_LINE_LENGTH] = ctx.legacy_discard_str;
  int ret = 0;

  // Step 1: Core hydro/PPM/Zeus, dual energy, and SGS model parameters.
  ret += enzo::read_param(line, "CourantSafetyNumber", ctx.MetaData.CourantSafetyNumber);
  ret += enzo::read_param(line, "PPMFlatteningParameter", ctx.MetaData.PPMFlatteningParameter);
  ret += enzo::read_param(line, "PPMDiffusionParameter", ctx.MetaData.PPMDiffusionParameter);
  ret += enzo::read_param(line, "PPMSteepeningParameter", ctx.MetaData.PPMSteepeningParameter);

  ret += enzo::read_param(line, "HydroMethod", HydroMethod);
  ret += enzo::read_param(line, "huge_number", huge_number);
  ret += enzo::read_param(line, "tiny_number", tiny_number);
  ret += enzo::read_param(line, "Gamma", Gamma);
  ret += enzo::read_param(line, "PressureFree", PressureFree);

  ret += enzo::read_param(line, "DualEnergyFormalism", DualEnergyFormalism);
  ret += enzo::read_param(line, "DualEnergyFormalismEta1", DualEnergyFormalismEta1);
  ret += enzo::read_param(line, "DualEnergyFormalismEta2", DualEnergyFormalismEta2);
  ret += enzo::read_param(line, "ParticleCourantSafetyNumber", ParticleCourantSafetyNumber);
  ret += enzo::read_param(line, "RootGridCourantSafetyNumber", RootGridCourantSafetyNumber);

  ret +=
      enzo::read_param(line, "ZEUSQuadraticArtificialViscosity", ZEUSQuadraticArtificialViscosity);
  ret += enzo::read_param(line, "ZEUSLinearArtificialViscosity", ZEUSLinearArtificialViscosity);
  ret += enzo::read_param(line, "UseMinimumPressureSupport", UseMinimumPressureSupport);
  ret += enzo::read_param(line, "MinimumPressureSupportParameter", MinimumPressureSupportParameter);

  ret += enzo::read_param(line, "UseSGSModel", UseSGSModel);
  ret += enzo::read_param(line, "SGSFilterStencil", SGSFilterStencil);
  ret += enzo::read_param(line, "SGSFilterWidth", SGSFilterWidth);
  ret += enzo::read_param_array(line, "SGSFilterWeights", SGSFilterWeights, 4);
  ret += enzo::read_param(line, "SGScoeffERS2M2Star", SGScoeffERS2M2Star);
  ret += enzo::read_param(line, "SGScoeffEVStarEnS2Star", SGScoeffEVStarEnS2Star);
  ret += enzo::read_param(line, "SGScoeffEnS2StarTrace", SGScoeffEnS2StarTrace);
  ret += enzo::read_param(line, "SGScoeffNLemfCompr", SGScoeffNLemfCompr);
  ret += enzo::read_param(line, "SGScoeffNLu", SGScoeffNLu);
  ret += enzo::read_param(line, "SGScoeffNLuNormedEnS2Star", SGScoeffNLuNormedEnS2Star);
  ret += enzo::read_param(line, "SGScoeffNLb", SGScoeffNLb);
  ret += enzo::read_param(line, "SGScoeffSSu", SGScoeffSSu);
  ret += enzo::read_param(line, "SGScoeffSSb", SGScoeffSSb);
  ret += enzo::read_param(line, "SGScoeffSSemf", SGScoeffSSemf);

  // Step 2: Radiative cooling, Cloudy/metal cooling, cosmic rays, shocks.
  if (enzo::read_param_str(line, "DatabaseLocation", legacy_discard_str, MAX_LINE_LENGTH) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kDatabaseLocation);
    ret++;
  }
  ret += enzo::read_param(line, "RadiativeCooling", RadiativeCooling);
  ret += enzo::read_param(line, "RadiativeCoolingModel", RadiativeCoolingModel);
  ret += enzo::read_param(line, "GadgetEquilibriumCooling", GadgetEquilibriumCooling);
  ret += enzo::read_param(line, "MultiSpecies", MultiSpecies);
  ret += enzo::read_param(line, "CIECooling", CIECooling);
  ret += enzo::read_param(line, "H2OpticalDepthApproximation", H2OpticalDepthApproximation);
  ret += enzo::read_param(line, "H2ChemistryTimestepLimiter", H2ChemistryTimestepLimiter);
  ret += enzo::read_param(line, "ChemistrySolver", ChemistrySolver);
  ret += enzo::read_param(line, "ChemistryRosenbrockSwitchIters", ChemistryRosenbrockSwitchIters);
  ret += enzo::read_param(line, "ChemistryRosenbrockMaxSubcycles", ChemistryRosenbrockMaxSubcycles);
  ret += enzo::read_param(line, "ChemistryRosenbrockRTol", ChemistryRosenbrockRTol);
  ret += enzo::read_param(line, "ChemistryRosenbrockATol", ChemistryRosenbrockATol);
  ret += enzo::read_param(line, "ChemistryStrangSplit", ChemistryStrangSplit);
  ret += enzo::read_param(line, "ThreeBodyRate", ThreeBodyRate);
  ret += enzo::read_param(line, "H2FormationOnDust", H2FormationOnDust);
  if (enzo::read_param_str(line, "CloudyCoolingGridFile", dummy, MAX_LINE_LENGTH) == 1) {
    CloudyCoolingData.CloudyCoolingGridFile = dummy;
    ret++;
  }
  ret += enzo::read_param(line, "IncludeCloudyHeating", CloudyCoolingData.IncludeCloudyHeating);
  ret += enzo::read_param(line, "CMBTemperatureFloor", CloudyCoolingData.CMBTemperatureFloor);
  ret += enzo::read_param(line, "CloudyElectronFractionFactor",
                          CloudyCoolingData.CloudyElectronFractionFactor);
  ret += enzo::read_param(line, "MetalCooling", MetalCooling);
  if (enzo::read_param_str(line, "MetalCoolingTable", dummy, MAX_LINE_LENGTH) == 1) {
    MetalCoolingTable = dummy;
    ret++;
  }

  // Cosmic-ray transport/feedback (two-fluid model) and shock-finding switches.
  ret += enzo::read_param(line, "CRModel", CRModel);
  ret += enzo::read_param(line, "CRDiffusion", CRDiffusion);
  ret += enzo::read_param(line, "CRHeating", CRHeating);
  ret += enzo::read_param(line, "CRStreaming", CRStreaming);
  ret += enzo::read_param(line, "CRStreamVelocityFactor", CRStreamVelocityFactor);
  ret += enzo::read_param(line, "CRStreamStabilityFactor", CRStreamStabilityFactor);
  ret += enzo::read_param(line, "CRkappa", CRkappa);
  ret += enzo::read_param(line, "CRCourantSafetyNumber", CRCourantSafetyNumber);
  ret += enzo::read_param(line, "CRFeedback", CRFeedback);
  ret += enzo::read_param(line, "CRdensFloor", CRdensFloor);
  ret += enzo::read_param(line, "CRmaxSoundSpeed", CRmaxSoundSpeed);
  ret += enzo::read_param(line, "CRgamma", CRgamma);
  ret += enzo::read_param(line, "CosmologySimulationUniformCR",
                          CosmologySimulationUniformCR);  // FIXME

  ret += enzo::read_param(line, "ShockMethod", ShockMethod);
  ret += enzo::read_param(line, "ShockTemperatureFloor", ShockTemperatureFloor);
  ret += enzo::read_param(line, "StorePreShockFields", StorePreShockFields);
  ret += enzo::read_param(line, "FindShocksOnlyOnOutput", FindShocksOnlyOnOutput);

  // Step 3: Radiation field/rate tables, chemistry registry, conduction.
  ret += enzo::read_param(line, "RadiationFieldType", RadiationFieldType);
  ret += enzo::read_param(line, "RadiationFieldRedshift", RadiationFieldRedshift);
  ret += enzo::read_param(line, "TabulatedLWBackground", TabulatedLWBackground);
  if (enzo::read_param_str(line, "LymanWernerTableFile", dummy, MAX_LINE_LENGTH) == 1) {
    RadiationData.LymanWernerTableFile = dummy;
    ret++;
  }
  if (enzo::read_param_str(line, "HM12PhotoratesFile", dummy, MAX_LINE_LENGTH) == 1) {
    RateData.HM12PhotoratesFile = dummy;
    ret++;
  }
  ret += enzo::read_param(line, "AdjustUVBackground", AdjustUVBackground);
  ret += enzo::read_param(line, "AdjustUVBackgroundHighRedshift", AdjustUVBackgroundHighRedshift);
  ret += enzo::read_param(line, "SetUVBAmplitude", SetUVBAmplitude);
  ret += enzo::read_param(line, "SetHeIIHeatingScale", SetHeIIHeatingScale);
  ret += enzo::read_param(line, "RadiationFieldLevelRecompute", RadiationFieldLevelRecompute);
  ret += enzo::read_param(line, "RadiationShield", RadiationData.RadiationShield);
  ret += enzo::read_param(line, "RadiationSpectrumNormalization", CoolData.f3);
  ret += enzo::read_param(line, "RadiationSpectrumSlope", CoolData.alpha0);
  ret += enzo::read_param(line, "CoolDataf0to3", CoolData.f0to3);
  ret += enzo::read_param(line, "RadiationRedshiftOn", CoolData.RadiationRedshiftOn);
  ret += enzo::read_param(line, "RadiationRedshiftOff", CoolData.RadiationRedshiftOff);
  ret += enzo::read_param(line, "RadiationRedshiftFullOn", CoolData.RadiationRedshiftFullOn);
  ret += enzo::read_param(line, "RadiationRedshiftDropOff", CoolData.RadiationRedshiftDropOff);
  ret += enzo::read_param(line, "HydrogenFractionByMass", CoolData.HydrogenFractionByMass);
  ret += enzo::read_param(line, "DeuteriumToHydrogenRatio", CoolData.DeuteriumToHydrogenRatio);
  ret += enzo::read_param(line, "SolarMetalFractionByMass", CoolData.SolarMetalFractionByMass);
  ret += enzo::read_param(line, "NumberOfTemperatureBins", CoolData.NumberOfTemperatureBins);
  ret += enzo::read_param(line, "CoolDataIh2co", CoolData.ih2co);
  ret += enzo::read_param(line, "CoolDataIpiht", CoolData.ipiht);
  ret += enzo::read_param(line, "TemperatureStart", CoolData.TemperatureStart);
  ret += enzo::read_param(line, "TemperatureEnd", CoolData.TemperatureEnd);
  ret += enzo::read_param(line, "CoolDataCompXray", CoolData.comp_xray);
  ret += enzo::read_param(line, "CoolDataTempXray", CoolData.temp_xray);
  ret += enzo::read_param(line, "RateDataCaseBRecombination", RateData.CaseBRecombination);
  ret +=
      enzo::read_param(line, "NumberOfDustTemperatureBins", RateData.NumberOfDustTemperatureBins);
  ret += enzo::read_param(line, "DustTemperatureStart", RateData.DustTemperatureStart);
  ret += enzo::read_param(line, "DustTemperatureEnd", RateData.DustTemperatureEnd);
  ret += enzo::read_param(line, "PhotoelectricHeating", PhotoelectricHeating);
  ret += enzo::read_param(line, "PhotoelectricHeatingRate", PhotoelectricHeatingRate);

  // Metal/chemistry registry extensions, Spitzer thermal conduction, and c-limit timestep.
  ret += enzo::read_param(line, "MultiMetals", MultiMetals);
  ret += enzo::chem::ReadChemicalRegistryParam(line);
  ret += enzo::dust::ReadCoupledDustParam(line);
  ret += enzo::read_param(line, "IsotropicConduction", IsotropicConduction);
  ret += enzo::read_param(line, "AnisotropicConduction", AnisotropicConduction);
  ret += enzo::read_param(line, "IsotropicConductionSpitzerFraction",
                          IsotropicConductionSpitzerFraction);
  ret += enzo::read_param(line, "AnisotropicConductionSpitzerFraction",
                          AnisotropicConductionSpitzerFraction);
  ret += enzo::read_param(line, "ConductionCourantSafetyNumber", ConductionCourantSafetyNumber);
  ret += enzo::read_param(line, "SpeedOfLightTimeStepLimit", SpeedOfLightTimeStepLimit);

  // Step 4: Legacy hydro/MHD toggles, floors, Riemann/HP/EOS, MHD-CT, drag.
  if (enzo::read_param(line, "UseHydro", legacy_use_hydro) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kUseHydro);
    ret++;
  }
  if (enzo::read_param(line, "UseMHD", legacy_use_mhd) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kUseMHD);
    ret++;
  }
  if (enzo::read_param(line, "UseMHDCT", legacy_use_mhd_ct) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kUseMHDCT);
    ret++;
  }

  /* Read MHD Parameters */
  ret += enzo::read_param(line, "UsePoissonDivergenceCleaning", UsePoissonDivergenceCleaning);
  ret += enzo::read_param(line, "PoissonDivergenceCleaningBoundaryBuffer",
                          PoissonDivergenceCleaningBoundaryBuffer);
  ret += enzo::read_param(line, "PoissonDivergenceCleaningThreshold",
                          PoissonDivergenceCleaningThreshold);
  ret += enzo::read_param(line, "PoissonApproximationThreshold", PoissonApproximationThreshold);
  ret += enzo::read_param(line, "PoissonBoundaryType", PoissonBoundaryType);
  // Read old parameter names for kindness.
  ret += enzo::read_param(line, "UseDivergenceCleaning", UsePoissonDivergenceCleaning);
  ret += enzo::read_param(line, "DivergenceCleaningBoundaryBuffer",
                          PoissonDivergenceCleaningBoundaryBuffer);
  ret += enzo::read_param(line, "DivergenceCleaningThreshold", PoissonDivergenceCleaningThreshold);

  ret += enzo::read_param(line, "UseDrivingField", UseDrivingField);
  ret += enzo::read_param(line, "DrivingEfficiency", DrivingEfficiency);
  ret += enzo::read_param(line, "StringKick", StringKick);
  ret += enzo::read_param(line, "StringKickDimension", StringKickDimension);
  ret += enzo::read_param(line, "UsePhysicalUnit", UsePhysicalUnit);
  {
    int legacy_use_cuda = 0;
    const int cuda_hit = enzo::read_param(line, "UseCUDA", legacy_use_cuda);
    if (cuda_hit > 0) {
      ret += cuda_hit;
      if (legacy_use_cuda != 0) {
        ENZO_FAIL(
            "UseCUDA (legacy CUDA backend) has been retired; rebuild with "
            "-DENZO_OMP_OFFLOAD=ON for GPU offloading.\n");
      }
    }
  }
  ret += enzo::read_param(line, "Theta_Limiter", Theta_Limiter);
  if (enzo::read_param(line, "UseFloor", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kUseFloor);
    ret++;
  }
  /* Viscosity, resistivity, and density/temperature floors */
  ret += enzo::read_param(line, "UseViscosity", UseViscosity);
  ret += enzo::read_param(line, "ViscosityCoefficient", ViscosityCoefficient);
  ret += enzo::read_param(line, "UseAmbipolarDiffusion", UseAmbipolarDiffusion);
  ret += enzo::read_param(line, "UseResistivity", UseResistivity);
  if (enzo::read_param(line, "DensityFloor", DensityFloor) == 1) {
    DensityFloorExplicit = 1;
    ret++;
  }
  if (enzo::read_param(line, "SmallRho", DensityFloor) == 1) {
    DensityFloorExplicit = 1;
    deprecations.record(enzo::hydro::DeprecatedParamId::kSmallRho);
    ret++;
  }
  if (enzo::read_param(line, "SmallP", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kSmallP);
    ret++;
  }
  if (enzo::read_param(line, "SmallEint", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kSmallEint);
    ret++;
  }
  if (enzo::read_param(line, "TemperatureFloor", TemperatureFloor) == 1) {
    TemperatureFloorExplicit = 1;
    ret++;
  }
  if (enzo::read_param(line, "SmallT", TemperatureFloor) == 1) {
    TemperatureFloorExplicit = 1;
    deprecations.record(enzo::hydro::DeprecatedParamId::kSmallT);
    ret++;
  }
  if (enzo::read_param(line, "MaximumAlvenSpeed", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kMaximumAlvenSpeed);
    ret++;
  }
  /* Riemann solver, reconstruction, time-stepping, and EOS parameters */
  ret += enzo::read_param(line, "Coordinate", Coordinate);
  ret += enzo::read_param(line, "RiemannSolver", RiemannSolver);
  ret += enzo::read_param(line, "RiemannSolverFallback", RiemannSolverFallback);
  ret += enzo::read_param(line, "ConservativeReconstruction", ConservativeReconstruction);
  if (enzo::read_param(line, "UseGpuGraphs", UseGpuGraphs) == 1) {
    enzo::graph::set_runtime_enabled(UseGpuGraphs != 0 ? 1 : 0);
    ret++;
  }
  if (enzo::read_param(line, "PositiveReconstruction", legacy_pos_recon) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kPositiveReconstruction);
    ret++;
  }
  ret += enzo::read_param(line, "ReconstructionMethod", ReconstructionMethod);
  ret += enzo::read_param(line, "TimeStepping", TimeStepping);
  if (enzo::hp::ReadHPParamLine(line, HPParams)) {
    ret++;
  }
  if (enzo::hydro::ReadHighOrderSolverParamLine(line, HighOrderParams)) {
    ret++;
  }
  if (enzo::read_param(line, "MixSpeciesAndColors", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kMixSpeciesAndColors);
    ret++;
  }

  // EOS configuration, legacy constant-acceleration deprecation, mean molecular weight, div-B.
  ret += enzo::read_param(line, "EOSType", EOSType);
  if (enzo::read_param(line, "EOSSoundSpeed", legacy_eos_cs) == 1) {
    ctx.legacy_eos_cs_seen = true;
    deprecations.record(enzo::hydro::DeprecatedParamId::kEOSSoundSpeed);
    ret++;
  }
  ret += enzo::read_param(line, "EOSCriticalDensity", EOSCriticalDensity);
  ret += enzo::read_param(line, "EOSGamma", EOSGamma);
  if (enzo::read_param(line, "UseConstantAcceleration", legacy_use_const_accel) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kUseConstantAcceleration);
    ret++;
  }
  {
    const int n_ca = enzo::read_param_array(line, "ConstantAcceleration", legacy_const_accel, 3);
    if (n_ca == 3) {
      ctx.legacy_const_accel_seen = true;
      deprecations.record(enzo::hydro::DeprecatedParamId::kConstantAcceleration);
      ret++;
    } else if (n_ca > 0) {
      ENZO_VFAIL("Deprecated ConstantAcceleration expects 3 components (got {}).\n", n_ca);
    }
  }
  ret += enzo::read_param(line, "Mu", Mu);
  ret += enzo::read_param(line, "DivBDampingLength", DivBDampingLength);

  // MHDCT variables
  ret += enzo::read_param(line, "MHDCTPowellSource", MHDCTPowellSource);
  ret += enzo::read_param(line, "MHDCTDualEnergyMethod", MHDCTDualEnergyMethod);
  ret += enzo::read_param(line, "MHDCTSlopeLimiter", MHDCTSlopeLimiter);
  ret += enzo::read_param(line, "IsothermalSoundSpeed", IsothermalSoundSpeed);
  ret += enzo::read_param(line, "CT_AthenaDissipation", CT_AthenaDissipation);
  ret += enzo::read_param(line, "MHD_WriteElectric", MHD_WriteElectric);
  if (enzo::read_param(line, "tiny_pressure", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kTinyPressure);
    ret++;
  }
  ret += enzo::read_param(line, "MHD_CT_Method", MHD_CT_Method);
  ret += enzo::read_param(line, "MHD_ProjectB", MHD_ProjectB);
  ret += enzo::read_param(line, "MHD_ProjectE", MHD_ProjectE);
  if (enzo::read_param(line, "EquationOfState", legacy_eos) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kEquationOfState);
    ret++;
  }
  // MHD field/EMF labels (rejecting retired cell-centered MHDcLabel), B reset, and gas drag.
  if (enzo::read_param_indexed_str(line, "MHDLabel", dim, dummy, MAX_LINE_LENGTH) == 1 &&
      dim >= 0 && dim < 3)
    MHDLabel[dim] = dummy;
  if (enzo::read_param_indexed_str(line, "MHDUnits", dim, dummy, MAX_LINE_LENGTH) == 1 &&
      dim >= 0 && dim < 3)
    MHDUnits[dim] = dummy;
  if (enzo::read_param_indexed_str(line, "MHDcLabel", dim, dummy, MAX_LINE_LENGTH) == 1) {
    ENZO_FAIL(
        "Looks like you're restarting an OLD MHDCT run. \n Run src/CenteredBremover.py on your "
        "dataset.\n");
  }
  if (enzo::read_param_indexed_str(line, "MHDeLabel", dim, dummy, MAX_LINE_LENGTH) == 1 &&
      dim >= 0 && dim < 3)
    MHDeLabel[dim] = dummy;
  if (enzo::read_param_indexed_str(line, "MHDeUnits", dim, dummy, MAX_LINE_LENGTH) == 1 &&
      dim >= 0 && dim < 3)
    MHDeUnits[dim] = dummy;

  ret += enzo::read_param(line, "ResetMagneticField", ResetMagneticField);
  ret +=
      enzo::read_param_array(line, "ResetMagneticFieldAmplitude", ResetMagneticFieldAmplitude, 3);
  ret += enzo::read_param(line, "UseGasDrag", UseGasDrag);
  ret += enzo::read_param(line, "GasDragCoefficient", GasDragCoefficient);

  return ret;
}

/*
 * ParseSubgridRTAndProblemLine
 *
 * Purpose:
 *   Parse tracer/MCTP, radiative transfer/FLD, star formation/feedback,
 *   PopIII/MBH/SmartStar/active particles, gravity, turbulence forcing,
 *   shearing box, FDM, particle splitting, and problem-prefix keys.
 *
 * Inputs/Outputs:
 *   line - Null-terminated parameter line read from the parameter file.
 *   ctx  - Mutable parser context holding MetaData, active-particle list,
 *          uniform gravity/shearing-box scratch state, dummy, and deprecations.
 *   Returns the number of parameter keys matched on `line`.
 *
 * Algorithm Steps:
 *   Step 1: Tracers/MCTP, time actions, RT/FLD, ProblemType, and FDM.
 *   Step 2: Gravity sources, random/driven turbulence forcing, cosmology flag.
 *   Step 3: Star formation, StarCluster, PopIII, MBH, H2StarMaker, ramps.
 *   Step 4: Shearing box, sink/cluster SMBH/wind feedback, splitter,
 *           active particles, SmartStar, and test-problem prefix checks.
 *
 * Invariants:
 *   Preserves exact `strstr(line, ...)` test-problem prefix suppression so
 *   problem-specific initializers can re-read `fptr` without spurious warnings.
 */
int ParseSubgridRTAndProblemLine(const char *line, ParamParseCtx &ctx) {
  char *&dummy = ctx.dummy;
  int &dim = ctx.dim;
  int &int_dummy = ctx.int_dummy;
  char **active_particle_types = ctx.active_particle_types;
  int &active_particles = ctx.active_particles;
  auto &deprecations = ctx.deprecations;
  Real &legacy_angular_velocity = ctx.legacy_angular_velocity;
  Real &legacy_velocity_gradient = ctx.legacy_velocity_gradient;
  Real &legacy_discard_real = ctx.legacy_discard_real;
  FLOAT &legacy_discard_float = ctx.legacy_discard_float;
  FLOAT(&legacy_discard_vec)[3] = ctx.legacy_discard_vec;
  int &legacy_discard_int = ctx.legacy_discard_int;
  int ret = 0;

  // Step 1: Tracers/MCTP, time actions, RT/FLD, ProblemType, and FDM.
  ret += enzo::read_param(line, "TracerParticleOn", TracerParticleOn);
  ret += enzo::read_param(line, "TracerParticleOutputVelocity", TracerParticleOutputVelocity);
  ret += enzo::read_param(line, "MonteCarloTracerParticlesOn", MCTracerParams.Enabled);
  ret += enzo::read_param(line, "NumberOfMonteCarloTracerParticlesPerCell",
                          MCTracerParams.ParticlesPerCell);
  ret += enzo::read_param(line, "MonteCarloTracerTargetMass", MCTracerParams.TargetPacketMass);
  ret += enzo::read_param(line, "MonteCarloTracerTargetCount", MCTracerParams.TargetTotalCount);
  ret += enzo::read_param_array(line, "MonteCarloTracerCreationLeftEdge",
                                MCTracerParams.CreationLeftEdge, 3);
  ret += enzo::read_param_array(line, "MonteCarloTracerCreationRightEdge",
                                MCTracerParams.CreationRightEdge, 3);
  ret += enzo::read_param(line, "MonteCarloTracerRecordHistory", MCTracerParams.RecordHistory);
  ret += enzo::read_param(line, "NumberOfMonteCarloTracerParticleAttributes",
                          MCTracerParams.NumAttributes);
  ret +=
      enzo::read_param(line, "MonteCarloTracerParticlesAddToRestart", MCTracerParams.AddToRestart);
  ret += enzo::read_param(line, "MonteCarloTracerIOFormat", MCTracerParams.IOFormat);
  ret += enzo::read_param(line, "MonteCarloTracerRandomSeed", MCTracerParams.RandomSeed);
  ret += enzo::read_param(line, "StarParticleTrueDeletion", StarParticleTrueDeletion);
  ret += enzo::read_param(line, "StarOverlapMode", StarOverlapMode);

  // Scheduled TimeAction triggers, radiation-hydrodynamics/FLD file, and emissivity flags.
  if (enzo::read_param_indexed_scalar(line, "TimeActionType", dim, int_dummy) == 1) {
    if (dim < 0 || dim >= MAX_TIME_ACTIONS) {
      ENZO_VFAIL("Time action {} > maximum allowed.\n", dim)
    }
    ret++;
    TimeActionType[dim] = int_dummy;
  }
  ret += enzo::read_param_indexed(line, "TimeActionRedshift", TimeActionRedshift);
  ret += enzo::read_param_indexed(line, "TimeActionTime", TimeActionTime);
  ret += enzo::read_param_indexed(line, "TimeActionParameter", TimeActionParameter);

#ifdef TRANSFER
  if (enzo::read_param_str(line, "RadHydroParamfile", dummy, MAX_LINE_LENGTH) == 1)
    ctx.MetaData.RadHydroParameterFname = dummy;
#endif
  ret += enzo::read_param(line, "ImplicitProblem", ImplicitProblem);
  ret += enzo::read_param(line, "RadiativeTransferFLD", RadiativeTransferFLD);
#ifdef EMISSIVITY
  ret += enzo::read_param(line, "StarMakerEmissivityField", StarMakerEmissivityField);
  ret += enzo::read_param(line, "uv_param", uv_param);
#endif

  /* read global ProblemType and FDM Parameters */
  ret += enzo::read_param(line, "ProblemType", ProblemType);
#ifdef NEW_PROBLEM_TYPES
  if (enzo::read_param_str(line, "ProblemTypeName", dummy, MAX_LINE_LENGTH) == 1) {
    ProblemTypeName = dummy;
    ProblemType = -978;
    ret++;
  }
#endif
  ret += enzo::read_param(line, "QuantumPressure", QuantumPressure);
  ret += enzo::read_param(line, "FDMCollapseAbsorbingBoundary", FDMCollapseAbsorbingBoundary);
  ret += enzo::read_param(line, "FDMMass", FDMMass);

  // Step 2: Gravity sources, random/driven turbulence forcing, cosmology flag.
  ret += enzo::read_param(line, "UniformGravity", UniformGravity);
  ret += enzo::read_param(line, "UniformGravityDirection", UniformGravityDirection);
  {
    Real ug_tmp[3] = {Real(0.0), Real(0.0), Real(0.0)};
    const int n_ug = enzo::read_param_array(line, "UniformGravityConstant", ug_tmp, 3);
    if (n_ug == 3) {
      UniformGravityConstant[0] = ug_tmp[0];
      UniformGravityConstant[1] = ug_tmp[1];
      UniformGravityConstant[2] = ug_tmp[2];
      ctx.ug_vec_seen = true;
      ctx.ug_scalar_seen = false;
      ret++;
    } else if (n_ug == 1) {
      ctx.ug_scalar_val = ug_tmp[0];
      ctx.ug_scalar_seen = true;
      ctx.ug_vec_seen = false;
      ret++;
    } else if (n_ug == 2) {
      ENZO_FAIL("UniformGravityConstant must have either 1 (scalar) or 3 (vector) components.\n");
    }
  }

  // Point-source and analytic disk/bulge/halo (NFW or B95) external gravity potentials.
  ret += enzo::read_param(line, "PointSourceGravity", PointSourceGravity);
  ret += enzo::read_param_array(line, "PointSourceGravityPosition", PointSourceGravityPosition, 3);
  ret += enzo::read_param(line, "PointSourceGravityConstant", PointSourceGravityConstant);
  ret += enzo::read_param(line, "PointSourceGravityCoreRadius", PointSourceGravityCoreRadius);

  ret += enzo::read_param(line, "DiskGravity", DiskGravity);
  ret += enzo::read_param_array(line, "DiskGravityPosition", DiskGravityPosition, 3);
  ret += enzo::read_param_array(line, "DiskGravityAngularMomentum", DiskGravityAngularMomentum, 3);
  ret += enzo::read_param(line, "DiskGravityStellarDiskMass", DiskGravityStellarDiskMass);
  ret += enzo::read_param(line, "DiskGravityStellarDiskScaleHeightR",
                          DiskGravityStellarDiskScaleHeightR);
  ret += enzo::read_param(line, "DiskGravityStellarDiskScaleHeightz",
                          DiskGravityStellarDiskScaleHeightz);
  ret += enzo::read_param(line, "DiskGravityStellarBulgeMass", DiskGravityStellarBulgeMass);
  ret += enzo::read_param(line, "DiskGravityStellarBulgeR", DiskGravityStellarBulgeR);
  ret += enzo::read_param(line, "DiskGravityDarkMatterUseNFW", DiskGravityDarkMatterUseNFW);
  ret += enzo::read_param(line, "DiskGravityDarkMatterMass", DiskGravityDarkMatterMass);
  ret += enzo::read_param(line, "DiskGravityDarkMatterConcentration",
                          DiskGravityDarkMatterConcentration);
  ret += enzo::read_param(line, "DiskGravityDarkMatterUseB95", DiskGravityDarkMatterUseB95);
  ret += enzo::read_param(line, "DiskGravityDarkMatterR", DiskGravityDarkMatterR);
  ret += enzo::read_param(line, "DiskGravityDarkMatterDensity", DiskGravityDarkMatterDensity);

  /* External potential, self-gravity, and driven-turbulence parameters */
  ret += enzo::read_param(line, "ExternalGravity", ExternalGravity);
  ret += enzo::read_param(line, "ExternalGravityConstant", ExternalGravityConstant);
  ret += enzo::read_param(line, "ExternalGravityRadius", ExternalGravityRadius);
  ret += enzo::read_param(line, "ExternalGravityDensity", ExternalGravityDensity);
  ret += enzo::read_param_array(line, "ExternalGravityPosition", ExternalGravityPosition, 3);
  if (enzo::read_param_array(line, "ExternalGravityOrientation", legacy_discard_vec, 3) > 0) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kExternalGravityOrientation);
    ret++;
  }

  ret += enzo::read_param(line, "SelfGravity", SelfGravity);
  ret += enzo::read_param(line, "SelfGravityGasOff", SelfGravityGasOff);
  ret += enzo::read_param(line, "AccretionKernal", AccretionKernal);
  ret += enzo::read_param(line, "GravitationalConstant", GravitationalConstant);
  ret += enzo::read_param(line, "ComputePotential", ComputePotential);
  ret += enzo::read_param(line, "PotentialIterations", PotentialIterations);
  ret += enzo::read_param(line, "WritePotential", WritePotential);
  ret += enzo::read_param(line, "ParticleSubgridDepositMode", ParticleSubgridDepositMode);
  ret += enzo::read_param(line, "WriteAcceleration", WriteAcceleration);

  ret += enzo::read_param(line, "RandomForcing", RandomForcing);          // AK
  ret += enzo::read_param(line, "RandomForcingEdot", RandomForcingEdot);  // AK
  ret += enzo::read_param(line, "RandomForcingMachNumber", RandomForcingMachNumber);

  ret += enzo::read_param(line, "DrivenFlowProfile", DrivenFlowProfile);
  ret += enzo::read_param(line, "DrivenFlowWeight", DrivenFlowWeight);
  ret += enzo::read_param_array(line, "DrivenFlowAlpha", DrivenFlowAlpha, 3);
  ret += enzo::read_param(line, "DrivenFlowSeed", DrivenFlowSeed);
  ret += enzo::read_param_array(line, "DrivenFlowBandWidth", DrivenFlowBandWidth, 3);
  ret += enzo::read_param_array(line, "DrivenFlowVelocity", DrivenFlowVelocity, 3);
  ret += enzo::read_param_array(line, "DrivenFlowAutoCorrl", DrivenFlowAutoCorrl, 3);

  ret += enzo::read_param(line, "ComovingCoordinates", ComovingCoordinates);

  // Step 3: Star formation, StarCluster, PopIII, MBH, H2StarMaker, ramps.
  ret += enzo::read_param(line, "StarParticleCreation", StarParticleCreation);
  ret += enzo::read_param(line, "BigStarFormation", BigStarFormation);
  ret += enzo::read_param(line, "BigStarFormationDone", BigStarFormationDone);
  ret += enzo::read_param(line, "BigStarSeparation", BigStarSeparation);
  ret += enzo::read_param(line, "SimpleQ", SimpleQ);
  ret += enzo::read_param(line, "SimpleRampTime", SimpleRampTime);
  ret += enzo::read_param(line, "StarFormationOncePerRootGridTimeStep",
                          StarFormationOncePerRootGridTimeStep);
  ret += enzo::read_param(line, "StarParticleFeedback", StarParticleFeedback);
  ret += enzo::read_param(line, "StarParticleRadiativeFeedback", StarParticleRadiativeFeedback);
  ret += enzo::read_param(line, "NumberOfParticleAttributes", NumberOfParticleAttributes);

  /* StarMaker formation criteria and feedback partitioning */
  ret += enzo::read_param(line, "StarMakerTypeIaSNe", StarMakerTypeIaSNe);
  ret += enzo::read_param(line, "StarMakerTypeIISNeMetalField", StarMakerTypeIISNeMetalField);
  ret += enzo::read_param(line, "StarMakerPlanetaryNebulae", StarMakerPlanetaryNebulae);
  ret += enzo::read_param(line, "StarMakerOverDensityThreshold", StarMakerOverDensityThreshold);
  ret +=
      enzo::read_param(line, "StarMakerUseOverDensityThreshold", StarMakerUseOverDensityThreshold);
  ret += enzo::read_param(line, "StarMakerMaximumFractionCell", StarMakerMaximumFractionCell);
  ret += enzo::read_param(line, "StarMakerSHDensityThreshold", StarMakerSHDensityThreshold);
  ret += enzo::read_param(line, "StarMakerTimeIndependentFormation",
                          StarMakerTimeIndependentFormation);
  ret += enzo::read_param(line, "StarMakerMassEfficiency", StarMakerMassEfficiency);
  ret += enzo::read_param(line, "StarMakerMinimumMass", StarMakerMinimumMass);
  ret += enzo::read_param(line, "StarMakerMinimumDynamicalTime", StarMakerMinimumDynamicalTime);
  ret += enzo::read_param(line, "StarMakerVelDivCrit", StarMakerVelDivCrit);
  ret += enzo::read_param(line, "StarMakerSelfBoundCrit", StarMakerSelfBoundCrit);
  ret += enzo::read_param(line, "StarMakerThermalCrit", StarMakerThermalCrit);
  ret += enzo::read_param(line, "StarMakerUseJeansMass", StarMakerUseJeansMass);
  ret += enzo::read_param(line, "StarMakerH2Crit", StarMakerH2Crit);
  ret += enzo::read_param(line, "StarMakerTemperatureThreshold", StarMakerTemperatureThreshold);
  ret += enzo::read_param(line, "StarMassEjectionFraction", StarMassEjectionFraction);
  ret += enzo::read_param(line, "StarMetalYield", StarMetalYield);
  ret += enzo::read_param(line, "StarEnergyToThermalFeedback", StarEnergyToThermalFeedback);
  ret += enzo::read_param(line, "StarEnergyToStellarUV", StarEnergyToStellarUV);
  ret += enzo::read_param(line, "StarEnergyToQuasarUV", StarEnergyToQuasarUV);
  ret += enzo::read_param(line, "StarFeedbackKineticFraction", StarFeedbackKineticFraction);
  ret += enzo::read_param(line, "StarMakerExplosionDelayTime", StarMakerExplosionDelayTime);
  ret += enzo::read_param(line, "StarFeedbackDistRadius", StarFeedbackDistRadius);
  ret += enzo::read_param(line, "StarFeedbackDistCellStep", StarFeedbackDistCellStep);

  /* StarCluster feedback and IMF/PopIII formation parameters */
  ret += enzo::read_param(line, "StarClusterUseMetalField", StarClusterUseMetalField);
  ret += enzo::read_param(line, "StarClusterMinDynamicalTime", StarClusterMinDynamicalTime);
  ret += enzo::read_param(line, "StarClusterHeliumIonization", StarClusterHeliumIonization);
  ret += enzo::read_param(line, "StarClusterUnresolvedModel", StarClusterUnresolvedModel);
  ret += enzo::read_param(line, "StarClusterIonizingLuminosity", StarClusterIonizingLuminosity);
  ret += enzo::read_param(line, "StarClusterSNEnergy", StarClusterSNEnergy);
  ret += enzo::read_param(line, "StarClusterSNRadius", StarClusterSNRadius);
  ret += enzo::read_param(line, "StarClusterFormEfficiency", StarClusterFormEfficiency);
  ret += enzo::read_param(line, "StarClusterMinimumMass", StarClusterMinimumMass);
  ret += enzo::read_param(line, "StarClusterCombineRadius", StarClusterCombineRadius);
  ret += enzo::read_param_array(line, "StarClusterRegionLeftEdge", StarClusterRegionLeftEdge, 3);
  ret += enzo::read_param_array(line, "StarClusterRegionRightEdge", StarClusterRegionRightEdge, 3);

  // Pop III IMF, remnant black hole, formation thresholds, and SN/hypernova feedback flags.
  ret += enzo::read_param(line, "PopIIIStarMass", PopIIIStarMass);
  ret += enzo::read_param(line, "PopIIIInitialMassFunction", PopIIIInitialMassFunction);
  ret += enzo::read_param(line, "PopIIIInitialMassFunctionSeed", PopIIIInitialMassFunctionSeed);
  ret += enzo::read_param(line, "PopIIIInitialMassFunctionCalls", PopIIIInitialMassFunctionCalls);
  ret +=
      enzo::read_param_multi(line, "PopIIIMassRange", PopIIILowerMassCutoff, PopIIIUpperMassCutoff);
  ret += enzo::read_param(line, "PopIIIInitialMassFunctionSlope", PopIIIInitialMassFunctionSlope);
  ret += enzo::read_param(line, "PopIIIBlackHoles", PopIIIBlackHoles);
  ret += enzo::read_param(line, "PopIIIBHLuminosityEfficiency", PopIIIBHLuminosityEfficiency);
  ret += enzo::read_param(line, "PopIIIOverDensityThreshold", PopIIIOverDensityThreshold);
  ret += enzo::read_param(line, "PopIIIH2CriticalFraction", PopIIIH2CriticalFraction);
  ret += enzo::read_param(line, "PopIIIMetalCriticalFraction", PopIIIMetalCriticalFraction);
  ret += enzo::read_param(line, "PopIIISupernovaRadius", PopIIISupernovaRadius);
  ret += enzo::read_param(line, "PopIIISupernovaUseColour", PopIIISupernovaUseColour);
  if (enzo::read_param(line, "PopIIISupernovaMustRefine", int_dummy) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kPopIIISupernovaMustRefine);
    ret++;
  }
  if (enzo::read_param(line, "PopIIISupernovaMustRefineResolution", int_dummy) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kPopIIISupernovaMustRefineResolution);
    ret++;
  }
  ret += enzo::read_param(line, "PopIIIHeliumIonization", PopIIIHeliumIonization);
  ret += enzo::read_param(line, "PopIIIColorDensityThreshold", PopIIIColorDensityThreshold);
  ret += enzo::read_param(line, "PopIIIColorMass", PopIIIColorMass);
  ret += enzo::read_param(line, "PopIIIUseHypernova", PopIIIUseHypernova);
  ret += enzo::read_param(line, "PopIIISupernovaExplosions", PopIIISupernovaExplosions);
  ret += enzo::read_param(line, "PopIIIOutputOnFeedback", PopIIIOutputOnFeedback);

  /* Massive Black Hole (MBH) accretion, feedback, and seeding parameters */
  ret += enzo::read_param(line, "MBHAccretion", MBHAccretion);
  ret += enzo::read_param(line, "MBHAccretionRadius", MBHAccretionRadius);
  ret += enzo::read_param(line, "MBHAccretingMassRatio", MBHAccretingMassRatio);
  ret += enzo::read_param(line, "MBHAccretionFixedTemperature", MBHAccretionFixedTemperature);
  ret += enzo::read_param(line, "MBHAccretionFixedRate", MBHAccretionFixedRate);
  ret += enzo::read_param(line, "MBHTurnOffStarFormation", MBHTurnOffStarFormation);
  ret += enzo::read_param(line, "MBHCombineRadius", MBHCombineRadius);
  ret += enzo::read_param(line, "MBHMinDynamicalTime", MBHMinDynamicalTime);
  if (enzo::read_param(line, "MBHMinimumMass", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kMBHMinimumMass);
    ret++;
  }
  ret += enzo::read_param(line, "MBHFeedback", MBHFeedback);
  ret += enzo::read_param(line, "MBHFeedbackRadiativeEfficiency", MBHFeedbackRadiativeEfficiency);
  ret += enzo::read_param(line, "MBHFeedbackEnergyCoupling", MBHFeedbackEnergyCoupling);
  ret += enzo::read_param(line, "MBHFeedbackMassEjectionFraction", MBHFeedbackMassEjectionFraction);
  ret += enzo::read_param(line, "MBHFeedbackMetalYield", MBHFeedbackMetalYield);
  ret += enzo::read_param(line, "MBHFeedbackThermalRadius", MBHFeedbackThermalRadius);
  ret += enzo::read_param(line, "MBHFeedbackJetsThresholdMass", MBHFeedbackJetsThresholdMass);
  ret += enzo::read_param(line, "MBHParticleIO", MBHParticleIO);
  if (enzo::read_param_str(line, "MBHParticleIOFilename", dummy, MAX_LINE_LENGTH) == 1)
    MBHParticleIOFilename = dummy;
  if (enzo::read_param_str(line, "MBHInsertLocationFilename", dummy, MAX_LINE_LENGTH) == 1)
    MBHInsertLocationFilename = dummy;

  /* H2-regulated star formation, mass/efficiency ramps, and individual-star/NSM models */
  ret += enzo::read_param(line, "H2StarMakerEfficiency", H2StarMakerEfficiency);
  ret += enzo::read_param(line, "H2StarMakerNumberDensityThreshold",
                          H2StarMakerNumberDensityThreshold);
  ret += enzo::read_param(line, "H2StarMakerMinimumMass", H2StarMakerMinimumMass);
  ret += enzo::read_param(line, "H2StarMakerMinimumH2FractionForStarFormation",
                          H2StarMakerMinimumH2FractionForStarFormation);
  ret += enzo::read_param(line, "H2StarMakerStochastic", H2StarMakerStochastic);
  ret += enzo::read_param(line, "H2StarMakerUseSobolevColumn", H2StarMakerUseSobolevColumn);
  ret += enzo::read_param(line, "H2StarMakerSigmaOverR", H2StarMakerSigmaOverR);
  ret += enzo::read_param(line, "H2StarMakerAssumeColdWarmPressureBalance",
                          H2StarMakerAssumeColdWarmPressureBalance);
  ret +=
      enzo::read_param(line, "H2StarMakerH2DissociationFlux_MW", H2StarMakerH2DissociationFlux_MW);
  ret += enzo::read_param(line, "H2StarMakerH2FloorInColdGas", H2StarMakerH2FloorInColdGas);
  ret += enzo::read_param(line, "H2StarMakerColdGasTemperature", H2StarMakerColdGasTemperature);

  ret += enzo::read_param(line, "StarMakerMinimumMassRamp", StarMakerMinimumMassRamp);
  ret += enzo::read_param(line, "StarMakerMinimumMassRampStartTime",
                          StarMakerMinimumMassRampStartTime);
  ret += enzo::read_param(line, "StarMakerMinimumMassRampStartMass",
                          StarMakerMinimumMassRampStartMass);
  ret += enzo::read_param(line, "StarMakerMinimumMassRampEndTime", StarMakerMinimumMassRampEndTime);
  ret += enzo::read_param(line, "StarMakerMinimumMassRampEndMass", StarMakerMinimumMassRampEndMass);

  ret += enzo::read_param(line, "StarFeedbackThermalEfficiencyRamp",
                          StarFeedbackThermalEfficiencyRamp);
  ret += enzo::read_param(line, "StarFeedbackThermalEfficiencyRampStartTime",
                          StarFeedbackThermalEfficiencyRampStartTime);
  ret += enzo::read_param(line, "StarFeedbackThermalEfficiencyRampStartValue",
                          StarFeedbackThermalEfficiencyRampStartValue);
  ret += enzo::read_param(line, "StarFeedbackThermalEfficiencyRampEndTime",
                          StarFeedbackThermalEfficiencyRampEndTime);
  ret += enzo::read_param(line, "StarFeedbackThermalEfficiencyRampEndValue",
                          StarFeedbackThermalEfficiencyRampEndValue);

  ret += enzo::star::ReadIndividualStarParam(line);
  ret += enzo::star::ReadPopIIINSMParam(line);

  // Step 4: Shearing box, sink/cluster SMBH/wind feedback, splitter,
  // active particles, SmartStar, and test-problem prefix checks.
  ret += enzo::read_param(line, "RadiativeTransfer", RadiativeTransfer);
  if (enzo::read_param(line, "RadiativeTransferPropagationDistance", legacy_discard_float) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kRadiativeTransferPropagationDistance);
    ret++;
  }
  ret += enzo::read_param(line, "RadiationXRaySecondaryIon", RadiationXRaySecondaryIon);
  ret += enzo::read_param(line, "RadiationXRayComptonHeating", RadiationXRayComptonHeating);

  /* Shearing Box Boundary parameters */
  if (enzo::read_param(line, "ShearingBoxAngularVelocity", AngularVelocity) == 1) {
    ctx.sb_angular_velocity_seen = true;
    ret++;
  }
  if (enzo::read_param(line, "ShearingBoxVelocityGradient", VelocityGradient) == 1) {
    ctx.sb_velocity_gradient_seen = true;
    ret++;
  }
  if (enzo::read_param(line, "AngularVelocity", legacy_angular_velocity) == 1) {
    ctx.legacy_angular_velocity_seen = true;
    ret++;
  }
  if (enzo::read_param(line, "VelocityGradient", legacy_velocity_gradient) == 1) {
    ctx.legacy_velocity_gradient_seen = true;
    deprecations.record(enzo::hydro::DeprecatedParamId::kVelocityGradient);
    ret++;
  }
  ret += enzo::read_param(line, "ShearingVelocityDirection", ShearingVelocityDirection);
  ret += enzo::read_param(line, "ShearingBoxProblemType", ShearingBoxProblemType);

  /* Sink particles (for present day star formation) & winds */
  ret += enzo::read_param(line, "SinkMergeDistance", SinkMergeDistance);
  ret += enzo::read_param(line, "SinkMergeMass", SinkMergeMass);
  ret += enzo::read_param(line, "StellarWindFeedback", StellarWindFeedback);
  ret += enzo::read_param(line, "StellarWindTurnOnMass", StellarWindTurnOnMass);
  ret += enzo::read_param(line, "MSStellarWindTurnOnMass", MSStellarWindTurnOnMass);

  /* Cluster SMBH jet/accretion and stellar wind feedback parameters */
  ret += enzo::read_param(line, "ClusterSMBHFeedback", ClusterSMBHFeedback);
  ret += enzo::read_param(line, "ClusterSMBHJetMdot", ClusterSMBHJetMdot);
  if (enzo::read_param(line, "ClusterSMBHJetVelocity", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kClusterSMBHJetVelocity);
    ret++;
  }
  ret += enzo::read_param(line, "ClusterSMBHJetRadius", ClusterSMBHJetRadius);
  ret += enzo::read_param(line, "ClusterSMBHJetLaunchOffset", ClusterSMBHJetLaunchOffset);
  ret += enzo::read_param(line, "ClusterSMBHStartTime", ClusterSMBHStartTime);
  ret += enzo::read_param(line, "ClusterSMBHTramp", ClusterSMBHTramp);
  ret += enzo::read_param(line, "ClusterSMBHJetOpenAngleRadius", ClusterSMBHJetOpenAngleRadius);
  if (enzo::read_param(line, "ClusterSMBHFastJetRadius", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kClusterSMBHFastJetRadius);
    ret++;
  }
  if (enzo::read_param(line, "ClusterSMBHFastJetVelocity", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kClusterSMBHFastJetVelocity);
    ret++;
  }
  ret += enzo::read_param(line, "ClusterSMBHJetEdot", ClusterSMBHJetEdot);
  ret += enzo::read_param(line, "ClusterSMBHKineticFraction", ClusterSMBHKineticFraction);
  ret += enzo::read_param(line, "ClusterSMBHJetAngleTheta", ClusterSMBHJetAngleTheta);
  ret += enzo::read_param(line, "ClusterSMBHJetAnglePhi", ClusterSMBHJetAnglePhi);
  ret += enzo::read_param(line, "ClusterSMBHJetPrecessionPeriod", ClusterSMBHJetPrecessionPeriod);
  ret += enzo::read_param(line, "ClusterSMBHCalculateGasMass", ClusterSMBHCalculateGasMass);
  ret += enzo::read_param(line, "ClusterSMBHFeedbackSwitch", ClusterSMBHFeedbackSwitch);
  ret += enzo::read_param(line, "ClusterSMBHEnoughColdGas", ClusterSMBHEnoughColdGas);
  ret += enzo::read_param(line, "ClusterSMBHAccretionTime", ClusterSMBHAccretionTime);
  ret += enzo::read_param(line, "ClusterSMBHJetDim", ClusterSMBHJetDim);
  ret += enzo::read_param(line, "ClusterSMBHAccretionEpsilon", ClusterSMBHAccretionEpsilon);
  ret += enzo::read_param(line, "ClusterSMBHDiskRadius", ClusterSMBHDiskRadius);
  ret += enzo::read_param(line, "ClusterSMBHBCG", ClusterSMBHBCG);
  ret += enzo::read_param(line, "ClusterSMBHMass", ClusterSMBHMass);
  // Elliptical galaxy old-star/SN Ia heating and spherical stellar-wind boundary parameters.
  ret += enzo::read_param(line, "EllipticalGalaxyRe", EllipticalGalaxyRe);
  ret += enzo::read_param(line, "OldStarFeedbackAlpha", OldStarFeedbackAlpha);
  ret += enzo::read_param(line, "SNIaFeedbackEnergy", SNIaFeedbackEnergy);
  ret += enzo::read_param(line, "StellarWindSpeed", StellarWindSpeed);
  ret += enzo::read_param(line, "StellarWindDensity", StellarWindDensity);
  ret += enzo::read_param(line, "StellarWindRadius", StellarWindRadius);
  ret += enzo::read_param(line, "StellarWindTemperature", StellarWindTemperature);
  ret += enzo::read_param_array(line, "StellarWindCenterPosition", StellarWindCenterPosition, 3);

  /* Particle splitting parameters */
  if (enzo::read_param(line, "MoveParticlesBetweenSiblings", legacy_discard_int) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kMoveParticlesBetweenSiblings);
    ret++;
  }
  ret += enzo::read_param(line, "ParticleSplitterIterations", ParticleSplitterIterations);
  ret += enzo::read_param(line, "ParticleSplitterRandomSeed", ParticleSplitterRandomSeed);
  ret += enzo::read_param(line, "ParticleSplitterChildrenParticleSeparation",
                          ParticleSplitterChildrenParticleSeparation);
  ret += enzo::read_param(line, "ParticleSplitterMustRefine", ParticleSplitterMustRefine);
  if (enzo::read_param_str(line, "ParticleSplitterMustRefineIDFile", dummy, MAX_LINE_LENGTH) == 1)
    ParticleSplitterMustRefineIDFile = dummy;
  ret += enzo::read_param(line, "ParticleSplitterMustRefineOnly", ParticleSplitterMustRefineOnly);
  {
    auto read_splitter_2d = [&](const char *name,
                                Real(&arr)[MAX_DIMENSION][MAX_SPLIT_ITERATIONS]) -> int {
      int parsed = enzo::read_param_array(line, name, arr[0], MAX_SPLIT_ITERATIONS);
      if (parsed > 0) {
        for (int d = 1; d < MAX_DIMENSION; d++) {
          for (int it = 0; it < MAX_SPLIT_ITERATIONS; it++) {
            arr[d][it] = arr[0][it];
          }
        }
      }
      parsed += enzo::read_param_indexed_array(line, name, arr);
      return parsed;
    };
    ret += read_splitter_2d("ParticleSplitterFraction", ParticleSplitterFraction);
    ret += enzo::read_param_array(line, "ParticleSplitterCenter", ParticleSplitterCenter, 3);
    ret += read_splitter_2d("ParticleSplitterCenterRegion", ParticleSplitterCenterRegion);
  }

  /* Active particle types and SmartStar accretion/feedback parameters */
  if (enzo::read_param_str(line, "AppendActiveParticleType", dummy, MAX_LINE_LENGTH) == 1) {
    if (active_particles >= MAX_ACTIVE_PARTICLE_TYPES) {
      ENZO_VFAIL(
          "ReadParameterFile: AppendActiveParticleType count exceeds "
          "MAX_ACTIVE_PARTICLE_TYPES ({}).\n",
          MAX_ACTIVE_PARTICLE_TYPES);
    }
    if (debug)
      enzo::print("ReadParameterFile: Found Active Particle {}\n", dummy);
    active_particle_types[active_particles] = dummy;
    active_particles++;
  }
  ret += enzo::read_param(line, "ActiveParticleDensityThreshold", ActiveParticleDensityThreshold);
  ret += enzo::read_param(line, "SmartStarAccretion", SmartStarAccretion);
  ret += enzo::read_param(line, "SmartStarFeedback", SmartStarFeedback);
  ret += enzo::read_param(line, "SmartStarEddingtonCap", SmartStarEddingtonCap);
  ret += enzo::read_param(line, "SmartStarBHFeedback", SmartStarBHFeedback);
  ret += enzo::read_param(line, "SmartStarBHJetFeedback", SmartStarBHJetFeedback);
  ret += enzo::read_param(line, "SmartStarBHThermalFeedback", SmartStarBHThermalFeedback);
  ret += enzo::read_param(line, "SmartStarBHRadiativeFeedback", SmartStarBHRadiativeFeedback);
  ret += enzo::read_param(line, "SmartStarStellarRadiativeFeedback",
                          SmartStarStellarRadiativeFeedback);
  if (enzo::read_param(line, "SmartStarFeedbackEnergyCoupling", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kSmartStarFeedbackEnergyCoupling);
    ret++;
  }
  if (enzo::read_param(line, "SmartStarFeedbackJetsThresholdMass", legacy_discard_real) == 1) {
    deprecations.record(enzo::hydro::DeprecatedParamId::kSmartStarFeedbackJetsThresholdMass);
    ret++;
  }
  // Pries & Wise (2026) SVM heavy-seed DCBH classifier parameters.
  ret += enzo::read_param(line, "SmartStarSMSLifetime", SmartStarSMSLifetime);
  ret += enzo::read_param(line, "SmartStarSVMSeeding", SmartStarSVMSeeding);
  if (enzo::read_param_str(line, "SmartStarSVMModelFile", dummy, MAX_LINE_LENGTH) == 1) {
    SmartStarSVMModelFile = dummy;
    ret++;
  }
  if (enzo::read_param_str(line, "SmartStarSVMSubset", dummy, MAX_LINE_LENGTH) == 1) {
    SmartStarSVMSubset = dummy;
    ret++;
  }
  ret += enzo::read_param(line, "SmartStarSVMThreshold", SmartStarSVMThreshold);
  ret += enzo::read_param(line, "SmartStarSVMApertureRadiusPc", SmartStarSVMApertureRadiusPc);
  ret += enzo::read_param(line, "SmartStarSVMPromoteDirectBH", SmartStarSVMPromoteDirectBH);
  ret += enzo::read_param(line, "SmartStarSMSWindFeedback", SmartStarSMSWindFeedback);
  ret += enzo::read_param(line, "SmartStarSMSMassLossMode", SmartStarSMSMassLossMode);
  if (enzo::read_param_str(line, "SmartStarSMSYieldsFilename", dummy, MAX_LINE_LENGTH) == 1) {
    SmartStarSMSYieldsFilename = dummy;
    ret++;
  }
  ret += enzo::read_param(line, "SmartStarSMSWindVelocityKmS", SmartStarSMSWindVelocityKmS);
  ret += enzo::read_param(line, "NuclearCutoutTrigger", NuclearCutoutTrigger);
  ret += enzo::read_param(line, "NuclearCutoutSMSMassMsun", NuclearCutoutSMSMassMsun);
  ret += enzo::read_param(line, "NuclearCutoutMdotMsunYr", NuclearCutoutMdotMsunYr);
  ret += enzo::read_param(line, "NuclearCutoutNSCSigmaMsunPc2", NuclearCutoutNSCSigmaMsunPc2);
  ret += enzo::read_param(line, "NuclearCutoutLbolErgS", NuclearCutoutLbolErgS);
  ret += enzo::read_param(line, "NuclearCutoutColumnNHCm2", NuclearCutoutColumnNHCm2);
  ret += enzo::read_param(line, "NuclearCutoutMinIntervalMyr", NuclearCutoutMinIntervalMyr);
  ret += enzo::read_param(line, "NuclearCutoutRadiusPc", NuclearCutoutRadiusPc);
  if (enzo::read_param_str(line, "NuclearCutoutManifestFilename", dummy, MAX_LINE_LENGTH) == 1) {
    NuclearCutoutManifestFilename = dummy;
    ret++;
  }
  ret += enzo::read_param(line, "SmartStarSuperEddingtonAdjustment",
                          SmartStarSuperEddingtonAdjustment);
  ret += enzo::read_param(line, "SmartStarJetVelocity", SmartStarJetVelocity);
  ret += enzo::read_param(line, "SmartStarSpin", SmartStarSpin);

  // Parameters for magnetic feedback from supernovae
  ret += enzo::read_param(line, "UseMagneticSupernovaFeedback", UseMagneticSupernovaFeedback);
  ret += enzo::read_param(line, "MagneticSupernovaRadius", MagneticSupernovaRadius);
  ret += enzo::read_param(line, "MagneticSupernovaEnergy", MagneticSupernovaEnergy);
  ret += enzo::read_param(line, "MagneticSupernovaDuration", MagneticSupernovaDuration);

  // Rotating Pop III Models
  ret += enzo::read_param(line, "PopIIIRotating", PopIIIRotating);

  /* check to see if the line belongs to one of the test problems */
  if (strstr(line, "ShockTube"))
    ret++;
  if (strstr(line, "WavePool"))
    ret++;
  if (strstr(line, "ShockPool"))
    ret++;
  if (strstr(line, "DoubleMach"))
    ret++;
  if (strstr(line, "Implosion"))
    ret++;
  if (strstr(line, "SedovBlast"))
    ret++;
  if (strstr(line, "Units"))
    ret++;
  if (strstr(line, "RadiatingShock"))
    ret++;
  if (strstr(line, "RotatingCylinder"))
    ret++;
  if (strstr(line, "RotatingDisk"))
    ret++;
  if (strstr(line, "RotatingSphere"))
    ret++;
  if (strstr(line, "StratifiedMediumExplosion"))
    ret++;
  if (strstr(line, "TestOrbit"))
    ret++;
  if (strstr(line, "KelvinHelmholtz"))
    ret++;
  if (strstr(line, "KH"))
    ret++;
  if (strstr(line, "Noh"))
    ret++;
  if (strstr(line, "TestProblem"))
    ret++;
  /* Cosmology, gravity, galaxy, conduction, and driven-turbulence test prefixes */
  if (strstr(line, "ZeldovichPancake"))
    ret++;
  if (strstr(line, "PressurelessCollapse"))
    ret++;
  if (strstr(line, "AdiabaticExpansion"))
    ret++;
  if (strstr(line, "CosmologySimulation"))
    ret++;
  if (strstr(line, "TestGravity"))
    ret++;
  if (strstr(line, "SphericalInfall"))
    ret++;
  if (strstr(line, "TestGravitySphere"))
    ret++;
  if (strstr(line, "Cluster"))
    ret++;
  if (strstr(line, "CollapseTest"))
    ret++;
  if (strstr(line, "Cosmology"))
    ret++;
  if (strstr(line, "SupernovaRestart"))
    ret++;
  if (strstr(line, "TracerParticleCreation"))
    ret++;
  if (strstr(line, "TurbulenceSimulation"))
    ret++;
  if (strstr(line, "ProtostellarCollapse"))
    ret++;
  if (strstr(line, "GalaxySimulation") && !strstr(line, "RPSWind") && !strstr(line, "PreWind"))
    ret++;
  if (strstr(line, "AgoraRestart"))
    ret++;
  /* Conduction, cooling, shearing-box, and Poisson-solver test prefixes */
  if (strstr(line, "ConductionTest"))
    ret++;
  if (strstr(line, "ConductionBubble"))
    ret++;
  if (strstr(line, "ConductionCloud"))
    ret++;
  if (strstr(line, "CoolingTest"))
    ret++;
  if (strstr(line, "OneZoneFreefall"))
    ret++;
  if (strstr(line, "ShearingBox"))
    ret++;
  if (strstr(line, "PoissonSolverTest"))
    ret++;
  /* 7.22.10 - CBH: Added 5 following lines to avoid runtime warnings from
     extra params previously added to code (but not read_params) by others.*/
  if (strstr(line, "Cloudy"))
    ret++;
  if (strstr(line, "dtPhoton"))
    ret++;
  if (strstr(line, "CurrentTimeIdentifier"))
    ret++;
  if (strstr(line, "MetaDataRestart"))
    ret++;
  if (strstr(line, "MustRefine"))
    ret++;
  if (strstr(line, "AccretionKernal"))
    ret++;
  if (strstr(line, "PopIII"))
    ret++;
  if (strstr(line, "TestStar"))
    ret++;
  if (strstr(line, "ChemicalEvolutionTest"))
    ret++;
  if (strstr(line, "MolecularCloud"))
    ret++;
#ifdef TRANSFER
  if (strstr(line, "Radiative"))
    ret++;
  if (strstr(line, "PhotonTest"))
    ret++;
#endif
  if (strstr(line, "MHDDRF"))
    ret++;
  if (strstr(line, "DrivenFlowMach"))
    ret++;
  if (strstr(line, "DrivenFlowMagField"))
    ret++;
  if (strstr(line, "DrivenFlowDensity"))
    ret++;
  if (strstr(line, "DrivenFlowPressure"))
    ret++;

  return ret;
}

/*
 * MigrateAndValidateParameters
 *
 * Purpose:
 *   Enable selected active particle types, release line-parser scratch buffers,
 *   initialize stochastic forcing on restarts, finalize version-gated
 *   deprecation diagnostics, migrate legacy hydro/EOS/gravity aliases, and
 *   validate core solver, HP-refinement, I/O, and MHD-CT floor constraints.
 *
 * Inputs/Outputs:
 *   ctx - Mutable parser context containing MetaData, fptr, active-particle
 *         list, file_version, deprecations, and legacy compatibility flags.
 *
 * Algorithm Steps:
 *   Step 1: Enable active particles, validate hierarchy I/O and MultiRefineRegion,
 *           rewind `fptr`, initialize restart `Forcing`, and check SGS flags.
 *   Step 2: Apply legacy HydroMethod/Reconstruction/ProblemType/shearing-box
 *           migrations and call `deprecations.finalize(...)`.
 *   Step 3: Apply legacy hydro/MHD/EOS/acceleration compatibility overrides and
 *           validate particle I/O, subgrid sizing, repartitioning, and MHD floors.
 *   Step 4: Set default Riemann/reconstruction/PPM parameters, run
 *           `ValidateSolverConfig` and `ValidateAndNormalizeHPParams`, and set
 *           `MaxVelocityIndex`, `CorrectParentBoundaryFlux`, and MHDCT dual energy.
 *
 * Invariants:
 *   Executed strictly after EOF on `fptr` so `VersionNumber` and `HydroMethod`
 *   are known before version-gated deprecation checks and solver validation.
 */
void MigrateAndValidateParameters(ParamParseCtx &ctx) {
  TopGridData &MetaData = ctx.MetaData;

  // Validate SmartStar SVM heavy-seed parameters before enabling active particles.
  if (SmartStarSVMSeeding < 0 || SmartStarSVMSeeding > 2) {
    ENZO_VFAIL("SmartStarSVMSeeding = {} must be 0 (off), 1 (decision score), or 2 (Platt).\n",
               SmartStarSVMSeeding);
  }
  if (SmartStarSVMPromoteDirectBH != 0 && SmartStarSVMPromoteDirectBH != 1) {
    ENZO_VFAIL("SmartStarSVMPromoteDirectBH = {} must be 0 (SMS) or 1 (direct BH).\n",
               SmartStarSVMPromoteDirectBH);
  }
  if (!std::isfinite(static_cast<double>(SmartStarSVMApertureRadiusPc)) ||
      !(SmartStarSVMApertureRadiusPc > Real(0.0))) {
    ENZO_VFAIL("SmartStarSVMApertureRadiusPc = {:g} must be finite and > 0.\n",
               SmartStarSVMApertureRadiusPc);
  }
  if (!std::isfinite(static_cast<double>(SmartStarSVMThreshold))) {
    ENZO_VFAIL("SmartStarSVMThreshold = {:g} must be finite.\n", SmartStarSVMThreshold);
  }
  if (SmartStarSVMSeeding > 0 &&
      (SmartStarSVMModelFile == nullptr || SmartStarSVMModelFile[0] == '\0' ||
       SmartStarSVMSubset == nullptr || SmartStarSVMSubset[0] == '\0')) {
    ENZO_FAIL(
        "SmartStarSVMSeeding > 0 requires non-empty SmartStarSVMModelFile and "
        "SmartStarSVMSubset.\n");
  }
  if (SmartStarSMSWindFeedback < 0 || SmartStarSMSWindFeedback > 2) {
    ENZO_VFAIL("SmartStarSMSWindFeedback = {} must be 0 (off), 1 (continuous), or 2 (collapse).\n",
               SmartStarSMSWindFeedback);
  }
  if (SmartStarSMSMassLossMode < 0 || SmartStarSMSMassLossMode > 2) {
    ENZO_VFAIL("SmartStarSMSMassLossMode = {} must be 0 (10%), 1 (50%), or 2 (CO-core).\n",
               SmartStarSMSMassLossMode);
  }
  if (!std::isfinite(static_cast<double>(SmartStarSMSWindVelocityKmS)) ||
      SmartStarSMSWindVelocityKmS < Real(0.0)) {
    ENZO_VFAIL("SmartStarSMSWindVelocityKmS = {:g} must be finite and >= 0.\n",
               SmartStarSMSWindVelocityKmS);
  }
  if (SmartStarSMSWindFeedback > 0 &&
      (SmartStarSMSYieldsFilename == nullptr || SmartStarSMSYieldsFilename[0] == '\0')) {
    ENZO_FAIL("SmartStarSMSWindFeedback > 0 requires non-empty SmartStarSMSYieldsFilename.\n");
  }
  if (NuclearCutoutTrigger != 0 && NuclearCutoutTrigger != 1) {
    ENZO_VFAIL("NuclearCutoutTrigger = {} must be 0 (off) or 1 (on).\n", NuclearCutoutTrigger);
  }
  if (!std::isfinite(static_cast<double>(NuclearCutoutSMSMassMsun)) ||
      !(NuclearCutoutSMSMassMsun > Real(0.0))) {
    ENZO_VFAIL("NuclearCutoutSMSMassMsun = {:g} must be finite and > 0.\n",
               NuclearCutoutSMSMassMsun);
  }
  if (!std::isfinite(static_cast<double>(NuclearCutoutMdotMsunYr)) ||
      NuclearCutoutMdotMsunYr < Real(0.0)) {
    ENZO_VFAIL("NuclearCutoutMdotMsunYr = {:g} must be finite and >= 0.\n",
               NuclearCutoutMdotMsunYr);
  }
  if (!std::isfinite(static_cast<double>(NuclearCutoutNSCSigmaMsunPc2)) ||
      !(NuclearCutoutNSCSigmaMsunPc2 > Real(0.0))) {
    ENZO_VFAIL("NuclearCutoutNSCSigmaMsunPc2 = {:g} must be finite and > 0.\n",
               NuclearCutoutNSCSigmaMsunPc2);
  }
  if (!std::isfinite(NuclearCutoutLbolErgS) || !(NuclearCutoutLbolErgS > 0.0)) {
    ENZO_VFAIL("NuclearCutoutLbolErgS = {:g} must be finite and > 0.\n", NuclearCutoutLbolErgS);
  }
  if (!std::isfinite(static_cast<double>(NuclearCutoutColumnNHCm2)) ||
      !(NuclearCutoutColumnNHCm2 > Real(0.0))) {
    ENZO_VFAIL("NuclearCutoutColumnNHCm2 = {:g} must be finite and > 0.\n",
               NuclearCutoutColumnNHCm2);
  }
  if (!std::isfinite(static_cast<double>(NuclearCutoutMinIntervalMyr)) ||
      NuclearCutoutMinIntervalMyr < Real(0.0)) {
    ENZO_VFAIL("NuclearCutoutMinIntervalMyr = {:g} must be finite and >= 0.\n",
               NuclearCutoutMinIntervalMyr);
  }
  if (!std::isfinite(static_cast<double>(NuclearCutoutRadiusPc)) ||
      !(NuclearCutoutRadiusPc > Real(0.0))) {
    ENZO_VFAIL("NuclearCutoutRadiusPc = {:g} must be finite and > 0.\n", NuclearCutoutRadiusPc);
  }
  if (NuclearCutoutTrigger > 0 &&
      (NuclearCutoutManifestFilename == nullptr || NuclearCutoutManifestFilename[0] == '\0')) {
    ENZO_FAIL("NuclearCutoutTrigger > 0 requires non-empty NuclearCutoutManifestFilename.\n");
  }

  // Step 1: Enable active particles, validate hierarchy I/O and
  // MultiRefineRegion, rewind `fptr`, initialize restart `Forcing`, and check SGS.
  for (int i = 0; i < ctx.active_particles; i++) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stdout, "Enabling particle type {}\n", ctx.active_particle_types[i]);
    }
    ActiveParticlesIMFSeed = MetaData.CycleNumber;
    EnableActiveParticleType(ctx.active_particle_types[i]);
    delete[] ctx.active_particle_types[i];
    ctx.active_particle_types[i] = nullptr;
  }
  ctx.active_particles = 0;
  delete[] ctx.active_particle_types;
  ctx.active_particle_types = nullptr;

  // HierarchyFile IO sanity check: HierarchyFileInputFormat=2 (both ASCII and
  // HDF5 input) is supported internally for debugging only.
  if ((HierarchyFileInputFormat < 0) || (HierarchyFileInputFormat > 1))
    ENZO_FAIL("Invalid HierarchyFileInputFormat. Must be 0 (HDF5) or 1 (ASCII).")

  if ((HierarchyFileOutputFormat < 0) || (HierarchyFileOutputFormat > 2))
    ENZO_FAIL("Invalid HierarchyFileOutputFormat. Must be 0 (HDF5), 1 (ASCII), or 2 (both).")

  // Check that MultiRefineRegion doesn't demand more refinement than allowed.
  for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++)
    if (MultiRefineRegionGeometry[ireg] >= 0)
      if (MultiRefineRegionMaximumLevel[ireg] > MaximumRefinementLevel)
        ENZO_VFAIL("MultiRefineRegionMaximumLevel[{}] = {}  > MaximumRefinementLevel\n", ireg,
                   MultiRefineRegionMaximumLevel[ireg]);

  /* clean up scratch string buffer and rewind for subsystem parameter readers */
  delete[] ctx.dummy;
  ctx.dummy = nullptr;
  rewind(ctx.fptr);

  /* If stochastic forcing is used, initialize the object on restarts only. */
  if (DrivenFlowProfile && MetaData.Time != 0.) {
    for (int dim = 0; dim < MetaData.TopGridRank; dim++)
      DrivenFlowDomainLength[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

    Forcing.Init(MetaData.TopGridRank, DrivenFlowProfile, DrivenFlowAlpha, DrivenFlowDomainLength,
                 DrivenFlowBandWidth, DrivenFlowVelocity, DrivenFlowAutoCorrl, DrivenFlowWeight,
                 DrivenFlowSeed);
  }

  /* In order to use filtered fields we need additional ghost zones */
  if (SGSFilterStencil / 2 + 2 > NumberOfGhostZones)
    ENZO_FAIL("SGS filtering needs additional ghost zones!\n");

  // All these models are calculated based on partial derivatives of primitive quantities.
  if (SGScoeffERS2M2Star != 0. || SGScoeffEVStarEnS2Star != 0. || SGScoeffEnS2StarTrace != 0. ||
      SGScoeffNLemfCompr != 0. || SGScoeffNLu != 0. || SGScoeffNLuNormedEnS2Star != 0. ||
      SGScoeffNLb != 0.)
    SGSNeedJacobians = 1;

  // The scale-similarity type models need filtered mixed quantities.
  if (SGScoeffSSu != 0. || SGScoeffSSb != 0. || SGScoeffSSemf != 0.)
    SGSNeedMixedFilteredQuantities = 1;

  if (!(HydroMethod == MHD_Li || HydroMethod == MHD_RK) &&
      (SGScoeffNLemfCompr != 0. || SGScoeffNLb != 0. || SGScoeffERS2M2Star != 0. ||
       SGScoeffSSb != 0. || SGScoeffSSemf != 0))
    ENZO_FAIL("SGS terms related to MHD should be set to 0 for hydro sims.\n");

  // Step 2: Apply legacy migrations and finalize version-gated deprecations.
  if (HydroMethod == -1) {
    HydroMethod = NoHydro;
    ctx.deprecations.record(enzo::hydro::DeprecatedParamId::kHydroMethodLegacyNoHydro);
  }
  if (ReconstructionMethod == 7) {
    ReconstructionMethod = ZERO;
    ctx.deprecations.record(enzo::hydro::DeprecatedParamId::kReconstructionMethod7);
  }
  if (ProblemType == 100 && (enzo::hydro::is_mhd_ct(HydroMethod) || ctx.legacy_use_mhd_ct == 1)) {
    ProblemType = 500;
    ctx.deprecations.record(enzo::hydro::DeprecatedParamId::kMHDCTLegacyProblemType100);
  }
  if (ctx.legacy_angular_velocity_seen && ProblemType != 106) {
    ctx.deprecations.record(enzo::hydro::DeprecatedParamId::kAngularVelocity);
    if (!ctx.sb_angular_velocity_seen) {
      AngularVelocity = ctx.legacy_angular_velocity;
    }
  }
  if (ctx.legacy_velocity_gradient_seen && !ctx.sb_velocity_gradient_seen) {
    VelocityGradient = ctx.legacy_velocity_gradient;
  }
  if (!ctx.version_seen) {
    ctx.file_version = 2.6;
  }
  ctx.deprecations.finalize(ctx.file_version, MyProcessorNumber == ROOT_PROCESSOR);

  // Step 3: Legacy compatibility overrides and core I/O / AMR / MHD-CT checks.
  if (ctx.legacy_use_hydro == 0) {
    HydroMethod = NoHydro;
  }
  if (ctx.legacy_use_mhd == 1 && !enzo::hydro::is_mhd(HydroMethod)) {
    ENZO_VFAIL("Deprecated UseMHD = 1 conflicts with non-MHD HydroMethod = {}.\n", HydroMethod);
  }
  if (ctx.legacy_use_mhd == 0 && enzo::hydro::is_mhd(HydroMethod)) {
    ENZO_VFAIL("Deprecated UseMHD = 0 conflicts with MHD HydroMethod = {}.\n", HydroMethod);
  }
  if (ctx.legacy_use_mhd_ct == 1 && !enzo::hydro::is_mhd_ct(HydroMethod)) {
    ENZO_VFAIL("Deprecated UseMHDCT = 1 conflicts with HydroMethod = {} (expected 6 [MHD_Li]).\n",
               HydroMethod);
  }
  if (ctx.legacy_eos == 1) {
    EOSType = 3;
  } else if (ctx.legacy_eos == 0 && EOSType == 3) {
    EOSType = 0;
  }
  if (ctx.legacy_eos_cs_seen) {
    IsothermalSoundSpeed = ctx.legacy_eos_cs;
  }
  if (ctx.ug_scalar_seen && !ctx.ug_vec_seen) {
    UniformGravityConstant[0] = Real(0.0);
    UniformGravityConstant[1] = Real(0.0);
    UniformGravityConstant[2] = Real(0.0);
    if (UniformGravityDirection >= 0 && UniformGravityDirection < 3) {
      UniformGravityConstant[UniformGravityDirection] = ctx.ug_scalar_val;
    }
  }
  if (ctx.legacy_use_const_accel >= 0) {
    UniformGravity = ctx.legacy_use_const_accel;
  }
  if (ctx.legacy_const_accel_seen) {
    /* Overwrite rather than double-sum when legacy decks specify both. */
    UniformGravityConstant[0] = ctx.legacy_const_accel[0];
    UniformGravityConstant[1] = ctx.legacy_const_accel[1];
    UniformGravityConstant[2] = ctx.legacy_const_accel[2];
  }
  if (ctx.legacy_pos_recon != 0) {
    ENZO_FAIL(
        "PositiveReconstruction is no longer supported; use RiemannSolverFallback = 1 instead.\n");
  }
  if (ParticleIOFormat != 0 && ParticleIOFormat != 1) {
    ENZO_VFAIL("ParticleIOFormat ({}) must be 0 or 1.\n", ParticleIOFormat);
  }
  if (ParticleMortonSort != 0 && ParticleMortonSort != 1) {
    ENZO_VFAIL("ParticleMortonSort ({}) must be 0 or 1.\n", ParticleMortonSort);
  }
  if (StarParticleTrueDeletion != 0 && StarParticleTrueDeletion != 1) {
    ENZO_VFAIL("StarParticleTrueDeletion ({}) must be 0 or 1.\n", StarParticleTrueDeletion);
  }
  if (StarOverlapMode != 0 && StarOverlapMode != 1) {
    ENZO_VFAIL("StarOverlapMode ({}) must be 0 or 1.\n", StarOverlapMode);
  }
  /* Validate subgrid auto-adjust bounds, root-grid repartitioning, and MHD-CT floors */
  if (OptimalStaticSubgridsPerProcessor <= 0) {
    ENZO_VFAIL("OptimalStaticSubgridsPerProcessor ({}) must be >= 1.\n",
               OptimalStaticSubgridsPerProcessor);
  }
  if (SubgridSizeAutoAdjustMinCells <= 0) {
    ENZO_VFAIL("SubgridSizeAutoAdjustMinCells ({}) must be >= 1.\n", SubgridSizeAutoAdjustMinCells);
  }
  if (SubgridSizeAutoAdjustMaxCells < 0 ||
      (SubgridSizeAutoAdjustMaxCells > 0 &&
       SubgridSizeAutoAdjustMaxCells < SubgridSizeAutoAdjustMinCells)) {
    ENZO_VFAIL(
        "SubgridSizeAutoAdjustMaxCells ({}) must be 0 (uncapped) or >= "
        "SubgridSizeAutoAdjustMinCells ({}).\n",
        SubgridSizeAutoAdjustMaxCells, SubgridSizeAutoAdjustMinCells);
  }
  if (SubgridSizeAutoAdjustCoresPerUnit <= 0) {
    ENZO_VFAIL("SubgridSizeAutoAdjustCoresPerUnit ({}) must be >= 1.\n",
               SubgridSizeAutoAdjustCoresPerUnit);
  }
  if (ProperNestingBufferZones < -1) {
    ENZO_VFAIL(
        "ProperNestingBufferZones ({}) must be >= -1 (-1 = auto prolongation stencil, "
        "0 = disabled, >= 1 = explicit parent cells).\n",
        ProperNestingBufferZones);
  }
  if (RepartitionRootGridsOnRestart == TRUE &&
      (CheckpointRestart == TRUE || enzo::hydro::is_mhd_ct(HydroMethod) ||
       EnabledActiveParticlesCount > 0 || ParticleIOFormat != 0)) {
    ENZO_VFAIL(
        "RepartitionRootGridsOnRestart = 1 is not supported with CheckpointRestart = {}, "
        "MHD-CT (HydroMethod = {}), active particles (EnabledActiveParticlesCount = {}), "
        "or ParticleIOFormat = {}.\n",
        CheckpointRestart, HydroMethod, EnabledActiveParticlesCount, ParticleIOFormat);
  }
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    if (!DensityFloorExplicit) {
      DensityFloor = Real(1.0e-6);
    }
    if (TemperatureFloorExplicit && (TemperatureFloor < Real(0.0) || Mu <= Real(0.0))) {
      ENZO_VFAIL("Invalid TemperatureFloor={} or Mu={} for MHD_Li.\n", TemperatureFloor, Mu);
    }
  }

  // Step 4: Solver defaults, ValidateSolverConfig, HP-refinement, and derived hydro state.
  if (HydroMethod == PPM_DirectEuler) {
    if (RiemannSolver == INT_UNDEFINED)
      RiemannSolver = TwoShock;
    if (ReconstructionMethod == INT_UNDEFINED)
      ReconstructionMethod = PPM;
    if (RiemannSolver == -HLL)
      RiemannSolver = HLL;
  } else if (HydroMethod == HD_RK || HydroMethod == MHD_RK) {
    if (RiemannSolver == INT_UNDEFINED)
      RiemannSolver = HLL;
    if (ReconstructionMethod == INT_UNDEFINED)
      ReconstructionMethod = PLM;
  } else if (HydroMethod == MHD_Li) {
    if (RiemannSolver == INT_UNDEFINED)
      RiemannSolver = (MHD_CT_Method == CT_UCT_HLL) ? HLL : HLLD;
    if (ReconstructionMethod == INT_UNDEFINED)
      ReconstructionMethod = PLM;
  }

  if (MetaData.PPMFlatteningParameter == INT_UNDEFINED) {
    MetaData.PPMFlatteningParameter = 0;
  }
  if (MetaData.PPMSteepeningParameter == INT_UNDEFINED) {
    const bool rk_uses_ppm =
        (enzo::hydro::is_rk(HydroMethod) ||
         enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method)) &&
        (ReconstructionMethod == PPM || (HPParams.enabled != 0 && HPParams.mid_scheme == PPM &&
                                         HPParams.max_order >= enzo::hp::kOrderMid));
    MetaData.PPMSteepeningParameter = rk_uses_ppm ? 1 : 0;
  }

  /* Validate solver combination and normalize high-order HP parameters */
  {
    enzo::hydro::SolverConfigInput cfg;
    cfg.hydro = HydroMethod;
    cfg.recon = ReconstructionMethod;
    cfg.riemann = RiemannSolver;
    cfg.coordinate = Coordinate;
    cfg.time_stepping = TimeStepping;
    cfg.interp = InterpolationMethod;
    cfg.cr_model = CRModel;
    cfg.dual_energy = DualEnergyFormalism;
    cfg.ct_method = MHD_CT_Method;
    cfg.mhd_ct_use_specific_energy = MHDCTUseSpecificEnergy;
    const auto vr = enzo::hydro::ValidateSolverConfig(cfg);
    if (!vr.ok) {
      ENZO_VFAIL("{}", vr.message);
    }
  }

  enzo::hp::ValidateAndNormalizeHPParams(HPParams, NumberOfGhostZones, HydroMethod,
                                         ReconstructionMethod, MHD_CT_Method);
  enzo::hydro::ValidateHighOrderSolverParams(HighOrderParams, HydroMethod, RiemannSolver,
                                             MHD_CT_Method);
  if (HPParams.enabled != 0 && HPParams.max_order >= enzo::hp::kOrderMid && TimeStepping == 1) {
    ENZO_FAIL(
        "UseHPRefinement = 1 with HPMaxOrder >= 2 requires TimeStepping = 2 (RK2), "
        "3 (SSPRK3), or 4 (SSPRK54); Forward Euler (TimeStepping = 1) is unstable.\n");
  }

  MaxVelocityIndex = enzo::hydro::expected_velocity_count(HydroMethod, MetaData.TopGridRank,
                                                          ShearingBoxProblemType != 0);
  if (enzo::hydro::is_mhd_ct(HydroMethod))
    CorrectParentBoundaryFlux = TRUE;

  if (DualEnergyFormalism == FALSE)
    MHDCTDualEnergyMethod = 0;
  else if (MHDCTDualEnergyMethod == INT_UNDEFINED || MHDCTDualEnergyMethod == 0)
    MHDCTDualEnergyMethod = 2;
}

/*
 * FinalizeDerivedGlobalDefaults
 *
 * Purpose:
 *   Read secondary subsystem parameter blocks (cosmology/units, Grackle,
 *   evolving refine regions, external lookup tables), convert physical-unit
 *   parameters to code units, compute derived global defaults, and enforce
 *   cross-subsystem consistency checks.
 *
 * Inputs/Outputs:
 *   ctx - Mutable parser context holding `fptr`, `MetaData`, and `Initialdt`.
 *   Returns SUCCESS or FAIL (from LoadBalanceConfig validation).
 *
 * Algorithm Steps:
 *   Step 1: Read cosmology/units, convert `UsePhysicalUnit` inputs to code
 *           units, preload rank-0 tables, and read/initialize cooling/Grackle.
 *   Step 2: Apply Zeus/MBH/star-feedback/species/gravity/IO derived defaults
 *           and validate CellFlaggingMethod and Monte Carlo tracer bounds.
 *   Step 3: Finalize output directories, UUIDs, `TopGridDx`, feature-macro
 *           guards, load-balancing config, shearing/domain BCs, and star ramps.
 *
 * Invariants:
 *   Preserves exact chronological order of `CosmologyReadParameters`/`ReadUnits`
 *   before `GetUnits`, `GrackleReadParameters` before rate/cooling table init,
 *   and `CheckShearingBoundaryConsistency` before `SyncDomainBoundaryConditions`.
 */
int FinalizeDerivedGlobalDefaults(ParamParseCtx &ctx) {
  TopGridData &MetaData = ctx.MetaData;
  FILE *fptr = ctx.fptr;

  // Step 1: Cosmology/units, physical-to-code conversions, rank-0 tables, cooling/Grackle.
  /* Even if this is not cosmology, due to a check for nested grid cosmology
     in ProtoSubgrid_AcceptableGrid.C, we'll set the default for this here. */
  CosmologySimulationNumberOfInitialGrids = 1;

  if (!enzo::hydro::is_mhd(HydroMethod))
    BAnyl = 0;  // set this to zero no matter what unless we have a magnetic field to analyze.

  if ((HydroMethod != MHD_RK) && (UseGasDrag != 0)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "WARNING:  UseGasDrag != 0 yet HydroMethod != MHD_RK \n");
      enzo::print(stderr, "WARNING:  setting UseGasDrag = 0. I.e no Gas drag included. \n");
    }
    UseGasDrag = 0;
  }

  /* Count static nested grids since this isn't written in the parameter file */
  for (int i = 0; i < MAX_STATIC_REGIONS; i++)
    if (StaticRefineRegionLevel[i] != INT_UNDEFINED)
      CosmologySimulationNumberOfInitialGrids++;

  /* If we have turned on Comoving coordinates, read cosmology parameters. */
  if (ComovingCoordinates) {
    // Always output temperature in cosmology runs
    OutputTemperature = TRUE;

    if (CosmologyReadParameters(fptr, &MetaData.StopTime, &MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in ReadCosmologyParameters.\n");
    }
    rewind(fptr);
  } else {
    if (ReadUnits(fptr) == FAIL) {
      ENZO_FAIL("Error in ReadUnits. ");
    }
    rewind(fptr);
  }

  // Anisotropic conduction requires MHD and >= 2D.
  if (AnisotropicConduction == TRUE && !enzo::hydro::is_mhd(HydroMethod)) {
    ENZO_FAIL("AnisotropicConduction can only be used if MHD is turned on!\n");
  }
  if (AnisotropicConduction == TRUE && MetaData.TopGridRank < 2) {
    ENZO_FAIL("AnisotropicConduction can only be used if TopGridRank is >= 2!\n");
  }

  /* convert MustRefineParticlesMinimumMass from a mass into a density,
     ASSUMING CUBE simulation space */
  MustRefineParticlesMinimumMass /=
      enzo::pow(1 / (Real(MetaData.TopGridDims[0]) *
                     enzo::pow(Real(RefineBy), Real(MustRefineParticlesRefineToLevel))),
                3);

  /* Use Physical units stuff */
  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;
  if (UsePhysicalUnit) {
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
             MetaData.Time);
    /* IMPORTANT: If change anything here must change both equivalent parts in
       WriteParameterFile.C as well */

    /* Change input physical parameters into code units */
    MustRefineParticlesMinimumMass /= MassUnits;
    StarMakerOverDensityThreshold /= DensityUnits;

    if (SinkMergeDistance > 1.0)
      SinkMergeDistance /= LengthUnits;
    DensityFloor /= DensityUnits;
    TemperatureFloor /= TemperatureUnits;
    IsothermalSoundSpeed /= VelocityUnits;
    if (debug && enzo::hydro::is_rk(HydroMethod))
      enzo::print("DensityFloor={:g}, TemperatureFloor={:g}, DensityUnits={:g}\n", DensityFloor,
                  TemperatureFloor, DensityUnits);
    for (int i = 0; i < MAX_FLAGGING_METHODS; i++)
      if (MinimumMassForRefinement[i] != FLOAT_UNDEFINED) {
        MinimumMassForRefinement[i] /= MassUnits;
      }
    if (GravitationalConstant > 12.49 && GravitationalConstant < 12.61) {
      GravitationalConstant = 4.0 * pi * GravConst * DensityUnits * pow(TimeUnits, 2);
      enzo::print("Gravitational Constant recalculated from 4pi to 4piG in code units\n");
    }
  }

  /* If TimeType is 0 or 1 for RefineRegion, MustRefineRegion, or CoolingRefineRegion,
     read in the input file. */
  if ((RefineRegionTimeType == 0) || (RefineRegionTimeType == 1) ||
      (MustRefineRegionTimeType == 0) || (MustRefineRegionTimeType == 1) ||
      (CoolingRefineRegionTimeType == 0) || (CoolingRefineRegionTimeType == 1)) {
    if (ReadEvolveRefineFile() == FAIL) {
      ENZO_FAIL("Error in ReadEvolveRefineFile.");
    }
  }

  /* Collectively preload optional external tables on rank 0 + broadcast so
     per-grid routines never open files on all MPI ranks or call MPI_Bcast
     non-collectively. */
  if (STARMAKE_METHOD(MBH_PARTICLE) && MBHInsertLocationFilename != NULL) {
    if (InitializeMBHInsertLocationTable() == FAIL) {
      ENZO_FAIL("Error in InitializeMBHInsertLocationTable.");
    }
  }
  if (GalaxySimulationRPSWind == 2) {
    if (InitializeGalaxySimulationRPSWindTable() == FAIL) {
      ENZO_FAIL("Error in InitializeGalaxySimulationRPSWindTable.");
    }
  }

  if (((RefineRegionTimeType == 1) || (MustRefineRegionTimeType == 1) ||
       (CoolingRefineRegionTimeType == 1)) &&
      (ComovingCoordinates == 0)) {
    ENZO_FAIL("You cannot have ComovingCoordinates turned off if your RegionTimeType is set to 1!");
  }

  // Check if Grackle is being used, and read in parameters if so
  if (GrackleReadParameters(fptr, MetaData.Time) == FAIL) {
    ENZO_FAIL("Error in GrackleReadParameters.\n");
  }
  rewind(fptr);

  if (ChemistrySolver < 0 || ChemistrySolver > 2) {
    ENZO_VFAIL("ChemistrySolver must be 0, 1, or 2; got {}.\n", ChemistrySolver);
  }
  if (ChemistryRosenbrockSwitchIters < 1) {
    ENZO_VFAIL("ChemistryRosenbrockSwitchIters must be >= 1; got {}.\n",
               ChemistryRosenbrockSwitchIters);
  }
  if (ChemistryRosenbrockMaxSubcycles < 1) {
    ENZO_VFAIL("ChemistryRosenbrockMaxSubcycles must be >= 1; got {}.\n",
               ChemistryRosenbrockMaxSubcycles);
  }
  if (!(ChemistryRosenbrockRTol > Real(0.0) && ChemistryRosenbrockRTol < Real(1.0))) {
    ENZO_VFAIL("ChemistryRosenbrockRTol must be in (0, 1); got {}.\n", ChemistryRosenbrockRTol);
  }
  if (!(ChemistryRosenbrockATol > Real(0.0))) {
    ENZO_VFAIL("ChemistryRosenbrockATol must be > 0; got {}.\n", ChemistryRosenbrockATol);
  }
  if (ChemistrySolver > 0 && use_grackle != FALSE && MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(stderr,
                "WARNING: ChemistrySolver = {} applies to Enzo's native chemistry solver "
                "and is ignored when use_grackle = 1.\n",
                ChemistrySolver);
  }

  if (use_grackle == FALSE) {
    if (ChemistrySolver > 0 && MetalCooling == CEN_METAL_COOLING &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr,
                  "WARNING: ChemistrySolver = {} is not supported with MetalCooling = 2 "
                  "(Cen); falling back to legacy Fortran solver.\n",
                  ChemistrySolver);
    }
    /* If Grackle is not being used, handle other possible cooling / chemistry settings */
    if (GadgetEquilibriumCooling == TRUE) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "WARNING:  GadgetEquilibriumCooling = 1.  Forcing\n");
        enzo::print(stderr, "WARNING:  RadiationFieldType = 0, MultiSpecies = 0, and\n");
        enzo::print(stderr, "WARNING:  RadiativeCooling = 1.\n");
      }

      RadiationFieldType = 0;
      MultiSpecies = 0;
      RadiativeCooling = 1;

      if (InitializeGadgetEquilibriumCoolData(MetaData.Time) == FAIL) {
        ENZO_FAIL("Error in InitializeGadgetEquilibriumCoolData.");
      }
    }

    if (H2ChemistryTimestepLimiter != 0 && H2ChemistryTimestepLimiter != 1) {
      ENZO_VFAIL("H2ChemistryTimestepLimiter must be 0 or 1; got {}.\n",
                 H2ChemistryTimestepLimiter);
    }
    if (ChemistryStrangSplit != 0 && ChemistryStrangSplit != 1) {
      ENZO_VFAIL("ChemistryStrangSplit must be 0 or 1; got {}.\n", ChemistryStrangSplit);
    }

    /* If set, initialize the RadiativeCooling and RateEquations data. */
    if (MultiSpecies > 0) {
      if (InitializeRateData(MetaData.Time) == FAIL) {
        ENZO_FAIL("Error in InitializeRateData.");
      }
    }

    if (MultiSpecies == 0 && MetalCooling == 0 && GadgetEquilibriumCooling == 0 &&
        RadiativeCooling > 0) {
      if (InitializeEquilibriumCoolData(MetaData.Time) == FAIL) {
        ENZO_FAIL("Error in InitializeEquilibriumCoolData.");
      }
    }

    /* If using the internal radiation field, initialize it. */
    if (RadiationFieldType == 11)
      RadiationData.RadiationShield = TRUE;
    else if (RadiationFieldType == 10)
      RadiationData.RadiationShield = FALSE;

    if ((RadiationFieldType >= 10 && RadiationFieldType <= 11) ||
        RadiationData.RadiationShield == TRUE)
      if (InitializeRadiationFieldData(MetaData.Time) == FAIL) {
        ENZO_FAIL("Error in InitializeRadiationFieldData.");
      }
  }

  // Step 2: Zeus/MBH/star-feedback/species/gravity defaults, flagging, and MCTP checks.
  /* If using MBHFeedback = 2 to 5 (Star->FeedbackFlag = MBH_JETS),
     you need MBHParticleIO for angular momentum */
  if (MBHFeedback >= 2 && MBHFeedback <= 5)
    MBHParticleIO = TRUE;

  /* Turn off DualEnergyFormalism for zeus hydro (and a few other things). */
  if (HydroMethod == Zeus_Hydro) {
    ConservativeInterpolation = FALSE;
    DualEnergyFormalism = FALSE;
  }

  if (DualEnergyFormalism > 0 && EOSType > 0)
    ENZO_FAIL("DualEnergyFormalism should be off for EOSType > 0");

  /* Set some star feedback parameters. */
  if (StarFeedbackDistRadius > 0) {
    StarFeedbackDistRadius = enzo::min(StarFeedbackDistRadius, StarFeedbackDistCellStep);
    StarFeedbackDistTotalCells = 0;
    for (int k = -StarFeedbackDistRadius; k <= StarFeedbackDistRadius; k++) {
      for (int j = -StarFeedbackDistRadius; j <= StarFeedbackDistRadius; j++) {
        for (int i = -StarFeedbackDistRadius; i <= StarFeedbackDistRadius; i++) {
          int cell_step = enzo::abs(k) + enzo::abs(j) + enzo::abs(i);
          if (cell_step <= StarFeedbackDistCellStep) {
            StarFeedbackDistTotalCells++;
          }
        }
      }
    }
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Total cells for star feedback smoothing: {}.\n",
                  StarFeedbackDistTotalCells);
    }
  }

  if (CRModel && HydroMethod == HD_RK) {
    ENZO_FAIL(
        "CRModel is not supported with HydroMethod == HD_RK (use MHD_RK or PPM_DirectEuler).");
  }

  enzo::star::FinalizePopIIINSMParams();
  enzo::dust::FinalizeCoupledDustConfig(enzo::chem::GlobalConfig());
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals);
  enzo::star::FinalizeIndividualStarParams();

  // Determine species count (excluding free electron field); NColor is resolved per Grid.
  switch (MultiSpecies) {
    case 0:
      NSpecies = 0;
      break;
    case 1:
      NSpecies = 5;
      break;
    case 2:
      NSpecies = 8;
      break;
    case 3:
      NSpecies = 11;
      break;
    default:
      NSpecies = 0;
      break;
  }

  if (MaximumGravityRefinementLevel == INT_UNDEFINED)
    MaximumGravityRefinementLevel = MaximumRefinementLevel;

  MaximumGravityRefinementLevel = enzo::min(MaximumGravityRefinementLevel, MaximumRefinementLevel);

  /* If MultiSpecies < 2, we can't simulate Pop III star formation */
  if (MultiSpecies < 2 && STARMAKE_METHOD(POP3_STAR)) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "Cannot form Pop III stars without H2 cooling!\nTurning Pop III star formation OFF.\n");
    StarParticleCreation -= 1 << POP3_STAR;
  }

  /* Use MaximumParticleRefinementLevel to set the particle smoothing radius. */
  if (MaximumParticleRefinementLevel >= 0)
    DepositPositionsParticleSmoothRadius =
        (DomainRightEdge[0] - DomainLeftEdge[0]) /
        (Real(MetaData.TopGridDims[0]) *
         enzo::pow(Real(RefineBy), Real(MaximumParticleRefinementLevel)));
  else
    DepositPositionsParticleSmoothRadius = 0;

  // NOTE: PPMDiffusion with 3 ghost zones is only enabled for explicit test problems.
  if (MetaData.PPMDiffusionParameter != 0 && ProblemType != 60  // Turbulence
      && ProblemType != 4                                       // Double Mach Reflection test
      && ProblemType != 6                                       // Implosion test
      && ProblemType != 7                                       // SedovBlast test
      && ProblemType != 8                                       // KH test
      && ProblemType != 9                                       // Noh test
      && ProblemType != 11                                      // Radiating shock test
  ) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("WARNING! Setting MetaData.PPMDiffusionParameter = 0\n");
    MetaData.PPMDiffusionParameter = 0;
  }

  if (PartitionNestedGrids == 1) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("WARNING! PartitionNestedGrids = 1 forces Parallel IO = 1\n");
    ParallelRootGridIO = 1;
    ParallelParticleIO = 1;
  }

  if (ProblemType == 70 && enzo::hydro::is_active(HydroMethod)) {
    enzo::print("ReadParameterFile: ProblemType=70.  Disabling hydrodynamics!\n");
    HydroMethod = NoHydro;
  }

  /* Disable legacy 5-hour default restart dumps unless explicitly overridden. */
  Real tol = 1e-6;
  if (enzo::abs(MetaData.dtRestartDump - 3600.0 * 5) / (3600.0 * 5) < tol &&
      enzo::abs(MetaData.TimeLastRestartDump) < tol) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "==================================================\n-> Turning off restart dumps "
          "because the previous\ndefault was set to 5 hours but not used.  To avoid this "
          "warning,\nset dtRestartDump to a negative value.  If you wanted to use\nrestart dumps, "
          "please set it != 18000.\n==================================================\n");
    MetaData.dtRestartDump = FLOAT_UNDEFINED;
  }

  /* Reject removed CellFlaggingMethod 5 (baryon overdensity; use method 2). */
  int method;
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 5) {
      ENZO_FAIL(
          "CellFlaggingMethod = 5 (baryon overdensity) has been removed; "
          "use CellFlaggingMethod = 2.");
    }
  }
  /* Require method 8 when must-refine particles are active, and auto-enable method 4. */
  bool has_mrp_flagging = false;
  bool TurnOnParticleMassRefinement = false;
  for (method = 0; method < MAX_FLAGGING_METHODS; method++)
    if (CellFlaggingMethod[method] == 8) {
      has_mrp_flagging = true;
      TurnOnParticleMassRefinement = true;
      break;
    }
  const bool mrp_requested =
      (MustRefineParticlesCreateParticles > 0) || (MustRefineParticlesRefineToLevel > 0) ||
      (MustRefineParticlesRefineToLevelAutoAdjust > 0) ||
      (MustRefineParticlesMinimumMass > Real(0.0)) || (ParticleSplitterMustRefine == TRUE);
  if (mrp_requested && !has_mrp_flagging) {
    ENZO_FAIL(
        "Must-refine particle parameters are set, but CellFlaggingMethod does not include 8 "
        "(MustRefineParticles). Add 8 to CellFlaggingMethod.\n");
  }
  for (method = 0; method < MAX_FLAGGING_METHODS; method++)
    if (CellFlaggingMethod[method] == 4) {
      TurnOnParticleMassRefinement = false;
      break;
    }
  if (TurnOnParticleMassRefinement) {
    method = 0;
    while (method < MAX_FLAGGING_METHODS && CellFlaggingMethod[method] != INT_UNDEFINED)
      method++;
    if (method >= MAX_FLAGGING_METHODS)
      ENZO_FAIL("CellFlaggingMethod is full; cannot enable particle mass refinement.");
    CellFlaggingMethod[method] = 4;
  }

  if (TracerParticleOn) {
    ParticleTypeInFile = TRUE;
  }

  /* Validate Monte Carlo tracer particle constraints and creation bounds */
  if (MCTracerParams.Enabled) {
    if (HydroMethod != PPM_DirectEuler && HydroMethod != HD_RK && HydroMethod != MHD_RK) {
      ENZO_VFAIL(
          "MonteCarloTracerParticlesOn requires HydroMethod = 0 (PPM_DirectEuler), "
          "3 (HD_RK), or 4 (MHD_RK); got HydroMethod = {}.\n",
          static_cast<int>(HydroMethod));
    }
    if (MCTracerParams.ParticlesPerCell < 0) {
      ENZO_VFAIL("NumberOfMonteCarloTracerParticlesPerCell ({}) must be >= 0.\n",
                 MCTracerParams.ParticlesPerCell);
    }
    if (MCTracerParams.TargetPacketMass < static_cast<Real>(0)) {
      ENZO_VFAIL("MonteCarloTracerTargetMass ({:g}) must be >= 0.\n",
                 MCTracerParams.TargetPacketMass);
    }
    if (MCTracerParams.TargetTotalCount < 0) {
      ENZO_VFAIL("MonteCarloTracerTargetCount ({}) must be >= 0.\n",
                 MCTracerParams.TargetTotalCount);
    }
    if (MCTracerParams.IOFormat != 0 && MCTracerParams.IOFormat != 1) {
      ENZO_VFAIL("MonteCarloTracerIOFormat ({}) must be 0 (/Grid) or 1 (/RankMCTracers).\n",
                 MCTracerParams.IOFormat);
    }
    if (MCTracerParams.NumAttributes > enzo::mctp::kMaxMCTracerAttrs) {
      ENZO_VFAIL("NumberOfMonteCarloTracerParticleAttributes ({}) exceeds maximum ({}).\n",
                 MCTracerParams.NumAttributes, enzo::mctp::kMaxMCTracerAttrs);
    }
    // Default undefined MCTP creation bounds to the full domain and check ordering.
    for (int dim = 0; dim < MetaData.TopGridRank; ++dim) {
      if (MCTracerParams.CreationLeftEdge[dim] == FLOAT_UNDEFINED) {
        MCTracerParams.CreationLeftEdge[dim] = DomainLeftEdge[dim];
      }
      if (MCTracerParams.CreationRightEdge[dim] == FLOAT_UNDEFINED) {
        MCTracerParams.CreationRightEdge[dim] = DomainRightEdge[dim];
      }
      if (MCTracerParams.CreationRightEdge[dim] < MCTracerParams.CreationLeftEdge[dim]) {
        ENZO_VFAIL(
            "MonteCarloTracerCreationRightEdge[{}] ({}) < MonteCarloTracerCreationLeftEdge[{}] "
            "({}).\n",
            dim, enzo::full_prec(MCTracerParams.CreationRightEdge[dim]), dim,
            enzo::full_prec(MCTracerParams.CreationLeftEdge[dim]));
      }
    }
  }

  // Step 3: Output directories, UUIDs, TopGridDx, feature guards, LB, BCs, and star ramps.
  if (OutputParticleTypeGrouping && (!ParticleTypeInFile)) {
    OutputParticleTypeGrouping = FALSE;
  }

  if ((WritePotential || ComputePotential) && SelfGravity) {
    CopyGravPotential = TRUE;
  }

  // Keep track of number of outputs left until exit.
  MetaData.OutputsLeftBeforeExit = MetaData.NumberOfOutputsBeforeExit;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (MetaData.GlobalDir != NULL) {
      enzo::print(stderr, "Output to Global Dir {}\n", MetaData.GlobalDir);
    }

    if (MetaData.LocalDir != NULL) {
      enzo::print(stderr, "Output to Local Dir {}\n", MetaData.LocalDir);
    }
  }

  if ((MetaData.GlobalDir != NULL) && (MetaData.LocalDir != NULL)) {
    ENZO_FAIL("Cannot select GlobalDir AND LocalDir!\n");
  }

  if ((MetaData.GlobalDir == NULL) && (MetaData.LocalDir == NULL)) {
    char *cwd_buffer = new char[MAX_LINE_LENGTH];
    enzo::copy_str(cwd_buffer, MAX_LINE_LENGTH, ".");
    MetaData.GlobalDir = cwd_buffer;
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "Global Dir set to {}\n", cwd_buffer);
  }

#ifdef USE_UUID
  /* Generate unique identifier if one wasn't found. */
  if (MetaData.SimulationUUID == NULL) {
    MetaData.SimulationUUID = new char[MAX_LINE_LENGTH];
    get_uuid(MetaData.SimulationUUID);
  }
#endif

  for (int i = 0; i < MetaData.TopGridRank; i++)
    TopGridDx[i] = (DomainRightEdge[i] - DomainLeftEdge[i]) / MetaData.TopGridDims[i];

  // Enzo's self-gravity solvers assume isotropic (cubic) cells.
  if (SelfGravity && MetaData.TopGridRank > 1) {
    for (int i = 1; i < MetaData.TopGridRank; i++) {
      const FLOAT dx_scale = enzo::max(enzo::abs(TopGridDx[0]), enzo::abs(TopGridDx[i]));
      if (dx_scale > FLOAT(0) && enzo::abs(TopGridDx[i] - TopGridDx[0]) > FLOAT(1e-6) * dx_scale) {
        ENZO_VFAIL(
            "SelfGravity requires cubic top-grid cells (equal dx along all axes), "
            "but TopGridDx[0] = {:g} and TopGridDx[{}] = {:g}. "
            "Set DomainRightEdge - DomainLeftEdge proportional to TopGridDimensions "
            "(e.g., DomainRightEdge = 1 1 2 for TopGridDimensions = 16 16 32).\n",
            static_cast<double>(TopGridDx[0]), i, static_cast<double>(TopGridDx[i]));
      }
    }
  }

  /* Cosmic ray diffusion should be off if Cosmic rays are off */
  if (CRDiffusion > 0 && CRModel == 0) {
    ENZO_FAIL("CRDiffusion can only be used if CRModel is turned on!!\n");
  }

#ifndef WINDS
  if (StellarWindFeedback) {
    ENZO_FAIL("StellarWindFeedback requires compiling with -DWINDS.\n");
  }
#endif

#ifndef TRANSFER
  if (RadiativeTransfer || RadiativeTransferFLD) {
    ENZO_FAIL(
        "RadiativeTransfer and RadiativeTransferFLD require compiling with "
        "-DENZO_TRANSFER=ON (-DTRANSFER).\n");
  }
#endif

  if (debug)
    enzo::print("Initialdt in ReadParameterFile = {:e}\n", *(ctx.Initialdt));

  /* Validate LoadBalancing (modes 2 and 3 have been removed). */
  if (LoadBalancing != 0 && LoadBalancing != 1 && LoadBalancing != 4 && LoadBalancing != 5) {
    ENZO_VFAIL(
        "Unsupported LoadBalancing = {} (valid values: 0 [off], 1 [global work balance], "
        "4 [Hilbert space-filling curve], 5 [topology- & tree-aware hybrid AMR + particle]; "
        "modes 2 and 3 have been removed).\n",
        LoadBalancing);
  }
  if (LoadBalancingMaxLevel < LoadBalancingMinLevel) {
    ENZO_VFAIL("LoadBalancingMaxLevel ({}) must be >= LoadBalancingMinLevel ({}).\n",
               LoadBalancingMaxLevel, LoadBalancingMinLevel);
  }
  if (enzo::lb::ValidateLoadBalanceConfig(enzo::lb::GlobalLoadBalanceConfig()) == FAIL) {
    return FAIL;
  }

  /* Turn off resetting LB if we're running serially */
  if (NumberOfProcessors == 1 && ResetLoadBalancing)
    ResetLoadBalancing = FALSE;

  if (HybridParallelRootGridSplit == FALSE)
    NumberOfCores = NumberOfProcessors;

  CheckShearingBoundaryConsistency(MetaData);
  SyncDomainBoundaryConditions(MetaData.LeftFaceBoundaryCondition,
                               MetaData.RightFaceBoundaryCondition);

  /* Validate minimum stellar mass and thermal feedback efficiency ramps. */
  if (StarMakerMinimumMassRamp > 0) {
    if (StarMakerMinimumMassRampStartTime == FLOAT_UNDEFINED ||
        StarMakerMinimumMassRampStartMass == FLOAT_UNDEFINED ||
        StarMakerMinimumMassRampEndTime == FLOAT_UNDEFINED ||
        StarMakerMinimumMassRampEndMass == FLOAT_UNDEFINED) {
      enzo::print(stderr,
                  "You're using StarMakerMinimumMassRamp but need to set ALL of your start and end "
                  "times and masses!\n");
      my_exit(EXIT_FAILURE);
    }
  }

  if (StarFeedbackThermalEfficiencyRamp > 0) {
    if (StarFeedbackThermalEfficiencyRampStartTime == FLOAT_UNDEFINED ||
        StarFeedbackThermalEfficiencyRampStartValue == FLOAT_UNDEFINED ||
        StarFeedbackThermalEfficiencyRampEndTime == FLOAT_UNDEFINED ||
        StarFeedbackThermalEfficiencyRampEndValue == FLOAT_UNDEFINED) {
      enzo::print(stderr,
                  "You're using StarFeedbackThermalEfficiencyRamp but need to set ALL of your "
                  "start and end times and values!\n");
      my_exit(EXIT_FAILURE);
    }
  }

  enzo::star::EnsureParticleAttributeCountForStarMethods(/*set_default_when_unset=*/false);

  if (SmartStarSpin < Real(0.0) || SmartStarSpin > Real(1.0) || !(SmartStarSpin >= Real(0.0))) {
    ENZO_VFAIL("SmartStarSpin = {:g} must lie in [0.0, 1.0].\n", SmartStarSpin);
  }

  // Preload SVM bundle collectively on all ranks so restarts and OpenMP grid loops see a
  // populated read-only cache without invoking MPI_Bcast inside EvaluateFormation.
  if (SmartStarSVMSeeding > 0) {
    enzo::star::DcbhSvmModelSet::instance().ensure_loaded(SmartStarSVMModelFile,
                                                          SmartStarSVMSubset);
  }
  if (SmartStarSMSWindFeedback > 0) {
    enzo::star::StellarYieldTableSet::instance().ensure_sms_loaded(SmartStarSMSYieldsFilename);
  }

  return SUCCESS;
}

}  // namespace

/*
 * ReadParameterFile
 *
 * Purpose:
 *   Top-level simulation parameter file reader executed at startup and restart.
 *   Pre-applies Grackle defaults, scans each line through the four domain
 *   parsers, flags unrecognized assignments, migrates and validates parameters,
 *   and initializes derived global defaults and subsystem configurations.
 *
 * Inputs/Outputs:
 *   fptr      - Open parameter file stream (rewound repeatedly for sub-readers).
 *   MetaData  - TopGridData structure populated with cycle, time, dump, and
 *               domain-boundary metadata.
 *   Initialdt - Optional initial timestep pointer populated from `Initialdt`.
 *   Returns SUCCESS or FAIL.
 *
 * Algorithm Steps:
 *   Step 1: Apply Grackle default parameter overrides and rewind stream.
 *   Step 2: Loop over lines up to EOF or closing `"""`, dispatching each line
 *           across the four domain line parsers and rotating `ctx.dummy`.
 *   Step 3: Run post-EOF legacy migrations and solver/config validation.
 *   Step 4: Finalize derived global defaults and secondary subsystem setups.
 */
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt) {
  ParamParseCtx ctx(fptr, MetaData, Initialdt);

  // Step 1: Check if use_grackle is True and copy over default parameters.
  if (GrackleSetDefaultParameters(fptr) == FAIL) {
    ENZO_FAIL("Error in GrackleSetDefaultParameters.\n");
  }
  rewind(fptr);

  // Step 2: Read parameter lines until EOF or embedded hierarchy block (`"""`).
  char line[MAX_LINE_LENGTH];
  int comment_count = 0;
  while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL) && (comment_count < 2)) {
    int ret = 0;
    ret += ParseMetaDataAndOutputLine(line, ctx);
    ret += ParseAMRAndBoundaryLine(line, ctx);
    ret += ParseHydroMHDAndCoolingLine(line, ctx);
    ret += ParseSubgridRTAndProblemLine(line, ctx);

    /* Rotate scratch buffer when a C-string parameter claimed `ctx.dummy`. */
    if (*ctx.dummy != 0) {
      ctx.dummy = new char[MAX_LINE_LENGTH];
      ctx.dummy[0] = 0;
      ret++;
    }

    if (strstr(line, "\"\"\""))
      comment_count++;

    if (ret == 0 && strstr(line, "=") != NULL && line[0] != '#') {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}", line);
    }
  }

  // Step 3: Enable active particles, migrate legacy keys, and validate solver config.
  MigrateAndValidateParameters(ctx);

  // Step 4: Finalize derived global defaults, units, tables, and subsystems.
  if (FinalizeDerivedGlobalDefaults(ctx) == FAIL) {
    return FAIL;
  }

  return SUCCESS;
}
