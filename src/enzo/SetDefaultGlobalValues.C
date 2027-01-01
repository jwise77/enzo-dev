/***********************************************************************
/
/  SETS THE DEFAULT GLOBAL VALUES
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified:   Robert Harkness
/  date:       February 29th, 2008
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoHydroConfig.h"
#include "graph/GpuGraphBackend.h"
#include "HPRefinementParameters.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "TopGridData.h"
#include "StarParticleData.h"
#include "phys_constants.h"
#include "EnzoChemicalRegistry.h"
#include "cooling/CoupledDust.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"
#include "lb/EnzoLoadBalanceConfig.h"
#ifdef TRANSFER
#include "rt/DistributedSourceLET.h"
#endif

/* character strings */

char DefaultDimUnits[] = "cm";
const char *DefaultDimLabel[] = {"x", "y", "z"};

char DefaultRestartName[] = "restart";
char DefaultDataName[] = "data";
char DefaultRedshiftName[] = "RedshiftOutput";
char DefaultNewMovieName[] = "MoviePack";
char DefaultTracerParticleName[] = "TracerOutput";

char DefaultRestartDir[] = "RS";
char DefaultDataDir[] = "DD";
char DefaultRedshiftDir[] = "RD";
char DefaultExtraName[] = "ExtraDumpXX";
char DefaultExtraDir[] = "ED00";

/***********************************************************************
 * Purpose:
 *   Populate every global simulation parameter, TopGridData MetaData
 *   field, and modular parameter struct with baseline defaults before
 *   ReadParameterFile overrides them from the parameter file and
 *   command-line or problem-initializer setup runs.
 *
 * Units, Sentinels, & Conventions:
 *   Sentinel values (INT_UNDEFINED, FLOAT_UNDEFINED, negative flags)
 *   mark parameters whose effective defaults are resolved later by the
 *   selected solver or problem initializer (for example, PPM flattening
 *   and steepening differ between PPM_DE and RK-PPM). Physical defaults
 *   carry mixed legacy units noted inline (e.g., Msun, pc, Mpc, yr,
 *   Myr, K, Gauss, or CGS densities/energies) alongside dimensionless
 *   fractions and code-unit box coordinates [0, 1].
 *
 * Algorithm Steps:
 *   Step 1: Scalar sentinels, MetaData output/dump schedules, UUIDs,
 *           load-balance config, boundary conditions, and PPM defaults.
 *   Step 2: Core hydro/AMR controls, subgrid sizing, flagging arrays,
 *           domain and refinement-region bounds, and parallel I/O.
 *   Step 3: Gravity models, RPS wind, dual-energy, turbulence forcing,
 *           and SGS filter/model coefficients.
 *   Step 4: Radiative cooling/transfer, chemistry, cosmic rays, shocks,
 *           UV/X-ray background, CoolData, RateData, and Cloudy tables.
 *   Step 5: Artificial viscosity, pressure support, specialized
 *           refinement criteria, and comoving-coordinate flag.
 *   Step 6: Star/feedback, conduction, SMBH/Pop III/MBH, H2 star maker,
 *           ramps, movies, sinks, and Stanford hydro / RK-MHD defaults.
 *   Step 7: TestProblemData primordial, inner-region, metal, and Glover
 *           chemistry defaults plus cooling bounds.
 *   Step 8: Inline Python/libyt state, EvolveLevel counters, shearing
 *           box, MHDCT, particle splitter, and B-field resetter.
 *   Step 9: Active particle registries, RT load balancing/clustering,
 *           env-overridable star/sort flags, SmartStar, drag, magnetic
 *           SNe, rotating Pop III, and modular default reset hooks.
 *
 * MPI / OpenMP / GPU Residency & Determinism:
 *   Host-only, single-threaded initialization run independently on each
 *   MPI rank with no collectives, OpenMP regions, or GPU allocations.
 *   MyProcessorNumber is read only inside #ifdef USE_PYTHON. Process
 *   environment overrides (ENZO_STAR_TRUE_DELETION,
 *   ENZO_STAR_LEGACY_OVERLAP, ENZO_PARTICLE_MORTON_SORT, and
 *   ResolveLWOpeningAngleFromEnv under TRANSFER) should match across
 *   ranks to preserve identical runtime configuration.
 *   Returns SUCCESS unconditionally.
 **********************************************************************/
int SetDefaultGlobalValues(TopGridData &MetaData) {
  /* declarations */

  int dim, i, j;

  // Step 1: Scalar sentinels, MetaData dump/UUID state, load balance,
  // hierarchy I/O, boundaries, Courant factor, and PPM defaults.
  huge_number = 1.0e+20;
  tiny_number = 1.0e-20;

  MetaData.CycleNumber = 0;
  MetaData.SubcycleNumber = 0;
  MetaData.Time = 0.0;
  MetaData.CPUTime = 0.0;

  MetaData.StopTime = FLOAT_UNDEFINED;    // This must be set be the user
  MetaData.StopCycle = 100000;            // 10000 timesteps
  MetaData.StopCPUTime = 720.0 * 3600.0;  // 30 days
  MetaData.ResubmitOn = FALSE;
  MetaData.ResubmitCommand = NULL;

  MetaData.MaximumTopGridTimeStep = huge_number;

  MetaData.TimeLastRestartDump = 0.0;
  MetaData.dtRestartDump = FLOAT_UNDEFINED;
  MetaData.TimeLastDataDump = FLOAT_UNDEFINED;
  MetaData.dtDataDump = 0.0;
  MetaData.TimeLastTracerParticleDump = FLOAT_UNDEFINED;
  MetaData.dtTracerParticleDump = 0.0;
  MetaData.TimeLastInterpolatedDataDump = FLOAT_UNDEFINED;
  MetaData.dtInterpolatedDataDump = 0.0;
  MetaData.WroteData = FALSE;

  MetaData.CycleLastRestartDump = 0;
  MetaData.CycleSkipRestartDump = 0;
  MetaData.CycleLastDataDump = INT_UNDEFINED;
  MetaData.CycleSkipDataDump = 0;
  MetaData.SubcycleLastDataDump = 0;
  MetaData.SubcycleSkipDataDump = 0;
  MetaData.CycleSkipGlobalDataDump = 0;  //AK

  MetaData.OutputFirstTimeAtLevel = 0;  // zero is off
  MetaData.StopFirstTimeAtLevel = 0;    // zero is off

  MetaData.NumberOfOutputsBeforeExit = 0;
  MetaData.OutputsLeftBeforeExit = 0;

  MetaData.RestartDumpNumber = 0;  // starting restart id number
  MetaData.RestartDumpName = DefaultRestartName;
  MetaData.RestartDumpDir = DefaultRestartDir;
  MetaData.DataDumpNumber = 0;
  MetaData.DataDumpName = DefaultDataName;
  MetaData.DataDumpDir = DefaultDataDir;
  MetaData.TimeDumpNumber = 0;
  MetaData.TimeDumpName = NULL;
  MetaData.TimeDumpDir = NULL;
  MetaData.TracerParticleDumpNumber = 0;
  MetaData.TracerParticleDumpName = DefaultTracerParticleName;
  //MetaData.RedshiftDumpNumber  = 0;
  MetaData.RedshiftDumpName = DefaultRedshiftName;
  MetaData.RedshiftDumpDir = DefaultRedshiftDir;
  MetaData.ExtraDumpDir = DefaultExtraDir;
  MetaData.ExtraDumpName = DefaultExtraName;

  MetaData.MetaDataIdentifier = NULL;
  MetaData.SimulationUUID = NULL;
  MetaData.RestartDatasetUUID = NULL;
  MetaData.InitialConditionsUUID = NULL;

  MetaData.LocalDir = NULL;
  MetaData.GlobalDir = NULL;

  NumberOfGhostZones = 3;
  LoadBalancing = 1;  // On, work equalization method
  ResetLoadBalancing = FALSE;
  LoadBalancingMinLevel = 0;                       // All Levels
  LoadBalancingMaxLevel = MAX_DEPTH_OF_HIERARCHY;  // All Levels
  enzo::lb::SetDefaultLoadBalanceConfig(enzo::lb::GlobalLoadBalanceConfig());

  FileDirectedOutput = 1;

  // Default Hierarchy File IO settings (1 = ASCII; 2 = HDF5+ASCII)
  HierarchyFileInputFormat = 1;
  HierarchyFileOutputFormat = 1;

  ConductionDynamicRebuildHierarchy = FALSE;
  ConductionDynamicRebuildMinLevel = 0;
  for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    RebuildHierarchyCycleSkip[i] = 1;
  }

  for (i = 0; i < MAX_TIME_ACTIONS; i++) {
    TimeActionType[i] = 0;
    TimeActionRedshift[i] = -1;
    TimeActionTime[i] = 0;
    TimeActionParameter[i] = FLOAT_UNDEFINED;
  }

  for (i = 0; i < MAX_CUBE_DUMPS; i++) {
    CubeDumps[i] = NULL;
  }

  MetaData.StaticHierarchy = TRUE;
  FastSiblingLocatorEntireDomain = TRUE;

  MetaData.TopGridRank = INT_UNDEFINED;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    MetaData.TopGridDims[dim] = INT_UNDEFINED;
    MetaData.LeftFaceBoundaryCondition[dim] = reflecting;
    MetaData.RightFaceBoundaryCondition[dim] = reflecting;
    DomainLeftBoundaryCondition[dim] = reflecting;
    DomainRightBoundaryCondition[dim] = reflecting;
  }
  MetaData.BoundaryConditionName = NULL;

  MetaData.GravityBoundary = TopGridPeriodic;

#ifdef TRANSFER
  MetaData.RadHydroParameterFname = NULL;
#endif

  MetaData.ParticleBoundaryType = periodic;  // only one implemented!
  MetaData.NumberOfParticles = 0;            // no particles

  MetaData.CourantSafetyNumber = 0.6;
  MetaData.PPMFlatteningParameter = INT_UNDEFINED;  // defaults to 0 across PPM_DE and RK-PPM
  MetaData.PPMDiffusionParameter = 0;               // off
  MetaData.PPMSteepeningParameter = INT_UNDEFINED;  // resolved per solver (0 PPM_DE, 1 RK-PPM)

  MetaData.FirstTimestepAfterRestart = TRUE;

  // Step 2: Core hydro/AMR controls, subgrid sizing, flagging arrays,
  // refinement regions, parallel/unigrid I/O, and tracer defaults.
  CheckpointRestart = 0;

  // Debug flag set in main
  ProblemType = 0;  // None
#ifdef NEW_PROBLEM_TYPES
  ProblemTypeName = NULL;
#endif
  HydroMethod = PPM_DirectEuler;  //
  Gamma = 5.0 / 3.0;              // 5/3
  PressureFree = FALSE;           // use pressure (duh)
  QuantumPressure = FALSE;        // FDM: no fuzzy dark matter
  FDMMass = 1.0;                  // FDM: FDM mass 1e-22 eV

  RefineBy = 2;                // Refinement factor
  MaximumRefinementLevel = 2;  // three levels (w/ topgrid)
  MaximumGravityRefinementLevel = INT_UNDEFINED;
  MaximumParticleRefinementLevel = -1;      // unused if negative
  MustRefineRegionMinRefinementLevel = -1;  // unused if negative
  MetallicityRefinementMinLevel = -1;
  MetallicityRefinementMinMetallicity = 1.0e-5;
  MetallicityRefinementMinDensity = FLOAT_UNDEFINED;
  FluxCorrection = TRUE;

  UseCoolingTimestep = FALSE;
  CoolingTimestepSafetyFactor = 0.1;

  InterpolationMethod = SecondOrderA;  // ?
  ConservativeInterpolation = TRUE;    // true for ppm
  MinimumEfficiency = 0.2;             // between 0-1, usually ~0.1
  MinimumSubgridEdge = 6;              // min for acceptable subgrid
  MaximumSubgridSize = 32768;          // max for acceptable subgrid
  CriticalGridRatio = 3.0;             // max grid ratio

  SubgridSizeAutoAdjust = TRUE;      // true for adjusting maxsize and minedge
  OptimalSubgridsPerProcessor = 16;  // Subgrids per processor
  OptimalStaticSubgridsPerProcessor = 4;
  SubgridSizeAutoAdjustMinCells = 1024;
  SubgridSizeAutoAdjustMaxCells = 16384;
  SubgridSizeAutoAdjustCoresPerUnit = 4;
  RepartitionRootGridsOnRestart = FALSE;
  OptimalRootGridsPerComputeUnit = 0;  // 0 = auto (4/GPU rank, 2/CPU workgroup)
  NumberOfBufferZones = 1;
  ProperNestingBufferZones = -1;  // -1 = auto p-order-coupled prolongation stencil

  for (i = 0; i < MAX_FLAGGING_METHODS; i++) {
    MinimumSlopeForRefinement[i] = 0.3;
    SlopeFlaggingFields[i] = INT_UNDEFINED;
    CellFlaggingMethod[i] = INT_UNDEFINED;
    MinimumMassForRefinement[i] = FLOAT_UNDEFINED;  // usually set by:
    MinimumOverDensityForRefinement[i] = 1.5;
    MinimumMassForRefinementLevelExponent[i] = 0;
    MinimumSecondDerivativeForRefinement[i] = 0.3;
    SecondDerivativeFlaggingFields[i] = INT_UNDEFINED;
  }
  SecondDerivativeEpsilon = 1.0e-2;

  // Initialize unit-box [0, 1] domain edges, labels/units, and default
  // sub-region/source coordinates; orient disk spin on the last axis.
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    DomainLeftEdge[dim] = 0.0;
    DomainRightEdge[dim] = 1.0;
    GridVelocity[dim] = 0.0;
    DimLabels[dim] = DefaultDimLabel[dim];
    DimUnits[dim] = DefaultDimUnits;
    RefineRegionLeftEdge[dim] = FLOAT_UNDEFINED;
    RefineRegionRightEdge[dim] = FLOAT_UNDEFINED;
    RefineRegionAutoAdjust = FALSE;
    MetaData.NewMovieLeftEdge[dim] = 0.0;
    MetaData.NewMovieRightEdge[dim] = 1.0;
    PointSourceGravityPosition[dim] = 0.0;
    MustRefineRegionLeftEdge[dim] = 0.0;
    MustRefineRegionRightEdge[dim] = 1.0;
    MustRefineParticlesLeftEdge[dim] = 0.0;
    MustRefineParticlesRightEdge[dim] = 0.0;
    CoolingRefineRegionLeftEdge[dim] = 0.0;
    CoolingRefineRegionRightEdge[dim] = 1.0;
    DiskGravityPosition[dim] = 0.0;
    DiskGravityAngularMomentum[dim] = 0.0;
    GalaxySimulationRPSWindVelocity[dim] = 0.0;
    GalaxySimulationPreWindVelocity[dim] = 0.0;
    StellarWindCenterPosition[dim] = 0.5;
  }
  if (MAX_DIMENSION > 0)
    DiskGravityAngularMomentum[MAX_DIMENSION - 1] = 1.0;

  // Sentinel defaults for multi-shape, static, and avoided refinement
  // regions across MAX_STATIC_REGIONS slots until parameter input.
  MultiRefineRegionMaximumOuterLevel = INT_UNDEFINED;
  MultiRefineRegionMinimumOuterLevel = INT_UNDEFINED;
  for (i = 0; i < MAX_STATIC_REGIONS; i++) {
    MultiRefineRegionMaximumLevel[i] = INT_UNDEFINED;
    MultiRefineRegionMinimumLevel[i] = 0;
    MultiRefineRegionGeometry[i] = -1;
    MultiRefineRegionRadius[i] = INT_UNDEFINED;
    MultiRefineRegionWidth[i] = 3.0;
    MultiRefineRegionStaggeredRefinement[i] = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      MultiRefineRegionLeftEdge[i][dim] = FLOAT_UNDEFINED;
      MultiRefineRegionRightEdge[i][dim] = FLOAT_UNDEFINED;
      MultiRefineRegionCenter[i][dim] = FLOAT_UNDEFINED;
      MultiRefineRegionOrientation[i][dim] = FLOAT_UNDEFINED;
    }
  }

  for (i = 0; i < MAX_STATIC_REGIONS; i++) {
    StaticRefineRegionLevel[i] = INT_UNDEFINED;
    AvoidRefineRegionLevel[i] = INT_UNDEFINED;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      AvoidRefineRegionLeftEdge[i][dim] = FLOAT_UNDEFINED;
      AvoidRefineRegionRightEdge[i][dim] = FLOAT_UNDEFINED;
    }
  }

  /* For evolving refinement regions. */
  RefineRegionFile = NULL;
  RefineRegionTimeType = -1; /* 0=time bins 1=redshift bins*/
  for (i = 0; i < MAX_REFINE_REGIONS; i++) {
    EvolveRefineRegionTime[i] = FLOAT_UNDEFINED;
    for (j = 0; j < MAX_DIMENSION; j++) {
      EvolveRefineRegionLeftEdge[i][j] = FLOAT_UNDEFINED;
      EvolveRefineRegionRightEdge[i][j] = FLOAT_UNDEFINED;
    }
  }

  /* for cooling refinement regions. */

  UseCoolingRefineRegion = FALSE;
  CoolingRefineRegionFile = NULL;
  CoolingRefineRegionTimeType = -1; /* 0=time bins 1=redshift bins*/

  for (i = 0; i < MAX_REFINE_REGIONS; i++) {
    EvolveCoolingRefineRegionTime[i] = FLOAT_UNDEFINED;
    for (j = 0; j < MAX_DIMENSION; j++) {
      EvolveCoolingRefineRegionLeftEdge[i][j] = FLOAT_UNDEFINED;
      EvolveCoolingRefineRegionRightEdge[i][j] = FLOAT_UNDEFINED;
    }
  }

  /* For evolving MustRefine regions. */
  MustRefineRegionFile = NULL;
  MustRefineRegionTimeType = -1; /* 0=time bins 1=redshift bins*/
  for (i = 0; i < MAX_REFINE_REGIONS; i++) {
    EvolveMustRefineRegionTime[i] = FLOAT_UNDEFINED;
    EvolveMustRefineRegionMinLevel[i] = INT_UNDEFINED;
    for (j = 0; j < MAX_DIMENSION; j++) {
      EvolveMustRefineRegionLeftEdge[i][j] = FLOAT_UNDEFINED;
      EvolveMustRefineRegionRightEdge[i][j] = FLOAT_UNDEFINED;
    }
  }

  /* For storing mass of density fields living domain */
  StoreDomainBoundaryMassFlux = 0;
  BoundaryMassFluxFilename = "boundary_mass_flux.dat";
  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    BoundaryMassFluxFieldNumbers[i] = -1;
    BoundaryMassFluxContainer[i] = 0.0;
  }

  ParallelRootGridIO = FALSE;
  ParallelParticleIO = FALSE;
  Unigrid = FALSE;
  UnigridTranspose = 2;
  NumberOfRootGridTilesPerDimensionPerProcessor = 1;
  HybridParallelRootGridSplit = TRUE;
  PartitionNestedGrids = FALSE;
  for (i = 0; i < MAX_DIMENSION; i++) {
    UserDefinedRootGridLayout[i] = INT_UNDEFINED;
  }

  ExternalBoundaryTypeIO = FALSE;
  ExternalBoundaryValueIO = FALSE;
  SimpleConstantBoundary = FALSE;

  debug1 = 0;
  debug2 = 0;

  TracerParticleOn = FALSE;
  TracerParticleOutputVelocity = FALSE;
  MCTracerParams = enzo::mctp::MonteCarloTracerParameters{};

  OutputOnDensity = 0;
  CurrentDensityOutput = 999;
  IncrementDensityOutput = 999;
  CurrentMaximumDensity = -999;
  StopFirstTimeAtDensity = 0.0;
  StopFirstTimeAtMetalEnrichedDensity = 0.0;
  CurrentMaximumMetalEnrichedDensity = -999;
  EnrichedMetalFraction = 1.e-8;

  CubeDumpEnabled = 0;

  First_Pass = 0;

  // Step 3: Gravity models, galaxy RPS wind, dual-energy parameters,
  // Courant limits, random/driven forcing, and SGS turbulence model.
  ExternalGravity = FALSE;  // off
  ExternalGravityDensity = 0.0;
  ExternalGravityRadius = 0.0;

  UniformGravity = FALSE;       // off
  UniformGravityDirection = 0;  // x-direction
  UniformGravityConstant[0] = 1.0;
  UniformGravityConstant[1] = 0.0;
  UniformGravityConstant[2] = 0.0;

  PointSourceGravity = FALSE;  // off
  PointSourceGravityConstant = 1.0;
  PointSourceGravityCoreRadius = 0.0;

  DiskGravity = FALSE;
  DiskGravityStellarDiskMass = 1.0E11;          // Solar Masses
  DiskGravityStellarDiskScaleHeightR = 4.0E-3;  // Mpc
  DiskGravityStellarDiskScaleHeightz = 2.5E-4;  // Mpc
  DiskGravityStellarBulgeMass = 1.0E10;         // Solar Masses
  DiskGravityStellarBulgeR = 4.0E-4;            // Mpc
  DiskGravityDarkMatterUseNFW = FALSE;
  DiskGravityDarkMatterMass = 1.0e12;  // Solar Masses
  DiskGravityDarkMatterConcentration = 10.0;
  DiskGravityDarkMatterUseB95 = FALSE;
  DiskGravityDarkMatterR = 2.3e-2;             // Mpc
  DiskGravityDarkMatterDensity = 3.81323e-25;  // cgs

  SelfGravity = FALSE;             // off
  SelfGravityGasOff = FALSE;       // off
  AccretionKernal = FALSE;         // off
  CopyGravPotential = FALSE;       // off
  PotentialIterations = 4;         // ~4 is reasonable
  GravitationalConstant = 4 * pi;  // G = 1
  ComputePotential = FALSE;
  WritePotential = FALSE;
  ParticleSubgridDepositMode = CIC_DEPOSIT_SMALL;

  GalaxySimulationRPSWind = 0;
  GalaxySimulationRPSWindShockSpeed = 0.0;
  GalaxySimulationRPSWindDelay = 0.0;

  GalaxySimulationRPSWindDensity = 1.0;
  GalaxySimulationRPSWindTotalEnergy = 1.0;
  GalaxySimulationRPSWindPressure = 1.0;

  GalaxySimulationPreWindDensity = 1.0;
  GalaxySimulationPreWindTotalEnergy = 1.0;

  DualEnergyFormalism = FALSE;      // off
  DualEnergyFormalismEta1 = 0.001;  // typical 0.001
  DualEnergyFormalismEta2 = 0.1;    // 0.08-0.1
  ParticleCourantSafetyNumber = 0.5;
  RootGridCourantSafetyNumber = 1.0;
  RandomForcing = FALSE;          // off //AK
  RandomForcingEdot = -1.0;       //AK
  RandomForcingMachNumber = 0.0;  //AK

  DrivenFlowProfile = 0;  // off
  DrivenFlowSeed = 0;
  DrivenFlowWeight = 0.0;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    DrivenFlowAlpha[dim] = 0;
    DrivenFlowBandWidth[dim] = 0.0;
    DrivenFlowAutoCorrl[dim] = 0.0;
    DrivenFlowVelocity[dim] = 0.0;
    DrivenFlowDomainLength[dim] = 0.0;
  }

  UseSGSModel = 0;                     // off
  SGSFilterStencil = 0;                // the one-dimensional stencil of the complete filter
  SGSNeedJacobians = 0;                // set automatically in ReadParameter file
  SGSNeedMixedFilteredQuantities = 0;  // set automatically in ReadParameter file
  SGSFilterWidth = 0.;                 // off, i.e. use grid-scale quantities
  for (i = 0; i < 4; i++)
    // discrete filter weights of explicit filter
    SGSFilterWeights[i] = 0.;
  SGScoeffERS2M2Star = 0.0;         // off
  SGScoeffEVStarEnS2Star = 0.0;     // off
  SGScoeffEnS2StarTrace = 0.0;      // off
  SGScoeffNLemfCompr = 0.0;         // off
  SGScoeffNLu = 0.0;                // off
  SGScoeffNLuNormedEnS2Star = 0.0;  // off
  SGScoeffNLb = 0.0;                // off
  SGScoeffSSu = 0.0;
  SGScoeffSSb = 0.0;
  SGScoeffSSemf = 0.0;

  // Step 4: Radiative cooling/transfer, chemistry, cosmic rays, shocks,
  // UV/X-ray background, CoolData, RateData, Cloudy, and Grackle flags.
  RadiativeCooling = FALSE;          // off
  RadiativeCoolingModel = 1;         //1=cool_rates.in table lookup
                                     //3=Koyama&Inutsuka 2002
  GadgetEquilibriumCooling = FALSE;  // off
  RadiativeTransfer = 0;             // off
  RadiativeTransferFLD = 0;          // off
#ifdef TRANSFER
  RadiativeTransferTraceSpectrumTable = const_cast<char *>("spectrum_table.dat");
#endif
  ImplicitProblem = 0;           // off
  StarMakerEmissivityField = 0;  // off
  uv_param = 1.1e-5;             // consistent with Razoumov Norman 2002

  MultiSpecies = FALSE;             // off
  NoMultiSpeciesButColors = FALSE;  // off
  ThreeBodyRate = 0;                // ABN02
  CIECooling = 1;
  H2OpticalDepthApproximation = 1;
  H2ChemistryTimestepLimiter = 0;
  ChemistrySolver = 0;  // 0=legacy BDF, 1=hybrid BDF->ROS2, 2=pure ROS2
  ChemistryRosenbrockSwitchIters = 16;
  ChemistryRosenbrockMaxSubcycles = 1000;
  ChemistryRosenbrockRTol = Real(1.0e-3);
  ChemistryRosenbrockATol = Real(1.0e-10);
  ChemistryStrangSplit = FALSE;
  H2FormationOnDust = FALSE;
  GloverChemistryModel = 0;          // 0ff
  CRModel = 0;                       // off
  CRDiffusion = 0;                   // off
  CRHeating = 0;                     // off
  CRStreaming = 0;                   // off
  CRStreamVelocityFactor = 1.0;      // Alfven velocity (only relevant when CRStreaming == 1)
  CRStreamStabilityFactor = 1000.0;  // This should be large and calibrated for each simulation
  CRkappa = 0.0;
  CRCourantSafetyNumber = 0.5;
  CRFeedback = 0.0;                      // no stellar feedback into CRs
  CRdensFloor = tiny_number;             // off
  CRmaxSoundSpeed = 0.0;                 // off
  CRgamma = 4.0 / 3.0;                   // relativistic, adiabatic gas
  CosmologySimulationUniformCR = 1e-20;  // FIXME
  ShockMethod = 0;                       // off
  ShockTemperatureFloor = 1.0;           // Set to 1K
  StorePreShockFields = 0;
  FindShocksOnlyOnOutput = 0;  // Find at every cycle and
                               // during output by default.
  RadiationFieldType = 0;
  RadiationFieldRedshift = FLOAT_UNDEFINED;
  TabulatedLWBackground = 0;
  RadiationData.LymanWernerTableFile = "LW_J21.in";
  RadiationData.NumberOfLWRedshiftBins = 0;
  RadiationData.LymanWerner_J21 = NULL;
  RadiationData.LymanWerner_redshift = NULL;
  RadiationFieldLevelRecompute = 0;
  RadiationData.RadiationShield = 0;
  AdjustUVBackground = 1;
  AdjustUVBackgroundHighRedshift = 0;
  SetUVBAmplitude = 1.0;
  SetHeIIHeatingScale = 1.8;
  PhotoelectricHeating = 0;
  PhotoelectricHeatingRate = 8.5e-26;  // ergs cm-3 s-1
  RadiationXRaySecondaryIon = 0;
  RadiationXRayComptonHeating = 0;

  CoolData.alpha0 = 1.5;  // radiation spectral slope
  CoolData.f3 = 1.0e-21;  // radiation normalization
  CoolData.f0to3 = 0.1;
  CoolData.RadiationRedshiftOn = 7.0;
  CoolData.RadiationRedshiftOff = 0.0;
  CoolData.RadiationRedshiftFullOn = 6.0;
  CoolData.RadiationRedshiftDropOff = 0.0;
  CoolData.HydrogenFractionByMass = 0.76;
  /* The DToHRatio is by mass in the code, so multiply by 2. */
  CoolData.DeuteriumToHydrogenRatio = 2.0 * 3.4e-5;  // Burles & Tytler 1998

  /*
     Previously, the solar metal mass fraction was 0.02041.
     This is close to 0.0194 of Anders & Grevesse (1989), but significantly
     higher than the more recent value of 0.0122 from Asplund et al. (2005).
     Now, the solar metal mass fraction has been set to 0.01295,
     which is consistent with the abundances used in Cloudy when generating the
     Grackle cooling tables.
  */
  CoolData.SolarMetalFractionByMass = enzo::phys::Zsun_Cloudy;  // Cloudy v13 abundances

  CoolData.NumberOfTemperatureBins = 600;
  CoolData.ih2co = 1;
  CoolData.ipiht = 1;
  CoolData.TemperatureStart = 1.0;
  CoolData.TemperatureEnd = 1.0e8;
  CoolData.comp_xray = 0;
  CoolData.temp_xray = 0;
  RateData.CaseBRecombination = 0;  // default to case A rates
  RateData.NumberOfDustTemperatureBins = 250;
  RateData.DustTemperatureStart = 1.0;
  RateData.DustTemperatureEnd = 1500.0;
  RateData.HM12PhotoratesFile = "hm12_photorates.dat";
  RateData.HM12NumberOfRedshiftBins = 0;
  RateData.HM12RedshiftLo = 0.0;
  RateData.HM12RedshiftHi = 0.0;
  RateData.HM12Redshifts = NULL;
  RateData.HM12GH1 = NULL;
  RateData.HM12GHe1 = NULL;
  RateData.HM12GHe2 = NULL;
  RateData.HM12GhH1 = NULL;
  RateData.HM12GhHe1 = NULL;
  RateData.HM12GhHe2 = NULL;
  RateData.HM12Compton = NULL;

  CloudyCoolingData.CloudyCoolingGridRank = 0;
  CloudyCoolingData.CloudyCoolingGridFile = "";
  CloudyCoolingData.IncludeCloudyHeating = 0;
  CloudyCoolingData.CMBTemperatureFloor = 1;  // use CMB floor.
  CloudyCoolingData.CloudyElectronFractionFactor =
      9.153959e-3;  // calculated using Cloudy 07.02 abundances

  use_grackle = FALSE;

  OutputCoolingTime = FALSE;
  OutputTemperature = FALSE;
  OutputDustTemperature = FALSE;

  OutputSmoothedDarkMatter = FALSE;
  SmoothedDarkMatterNeighbors = 32;

  // Step 5: ZEUS artificial viscosity, minimum pressure support,
  // specialized refinement criteria, and comoving-coordinate flag.
  ZEUSLinearArtificialViscosity = 0.0;
  ZEUSQuadraticArtificialViscosity = 2.0;
  UseMinimumPressureSupport = FALSE;
  MinimumPressureSupportParameter = 100.0;

  //MinimumSlopeForRefinement        = 0.3;          // 30% change in value
  MinimumShearForRefinement = 1.0;  //AK
  OldShearMethod = 0;
  MinimumPressureJumpForRefinement = 0.33;  // As in PPM method paper
  MinimumEnergyRatioForRefinement = 0.1;    // conservative!
  RefineByJeansLengthSafetyFactor = 4.0;
  JeansRefinementColdTemperature = -1.0;
  RefineByResistiveLengthSafetyFactor = 2.0;
  ShockwaveRefinementMinMach = 1.3;        // Only above M=1.3
  ShockwaveRefinementMinVelocity = 1.0e7;  //1000 km/s
  ShockwaveRefinementMaxLevel = 0;
  MustRefineParticlesRefineToLevel = 0;
  MustRefineParticlesCreateParticles = 0;
  MustRefineParticlesRefineToLevelAutoAdjust = FALSE;
  MustRefineParticlesMinimumMass = 0.0;
  ComovingCoordinates = FALSE;  // No comoving coordinates
  // Step 6: Star formation/feedback, conduction, SMBH/Pop III/MBH, H2
  // star maker, ramps, movies, sinks, and Stanford hydro/RK-MHD params.
  StarParticleCreation = FALSE;
  StarParticleFeedback = FALSE;
  StarParticleRadiativeFeedback = FALSE;
  BigStarFormation = FALSE;
  BigStarFormationDone = FALSE;
  BigStarSeparation = 0.25;
  SimpleQ = 1e50;
  SimpleRampTime = 0.1;
  StarFormationOncePerRootGridTimeStep = FALSE;
  StarMakerTypeIaSNe = FALSE;
  StarMakerTypeIISNeMetalField = FALSE;
  StarMakerPlanetaryNebulae = FALSE;
  StarMakerUseOverDensityThreshold = TRUE;
  StarMakerMaximumFractionCell = 0.5;
  StarMakerOverDensityThreshold = 100;  // times mean total density
  StarMakerSHDensityThreshold =
      7e-26;  // cgs density for rho_crit in Springel & Hernquist star_maker5
  StarMakerTimeIndependentFormation = FALSE;
  StarMakerMassEfficiency = 1;
  StarMakerMinimumMass = 1.0e9;           // in solar masses
  StarMakerMinimumDynamicalTime = 1.0e6;  // in years
  StarMakerVelDivCrit = TRUE;
  StarMakerSelfBoundCrit = FALSE;
  StarMakerThermalCrit = TRUE;
  StarMakerUseJeansMass = TRUE;
  StarMakerH2Crit = FALSE;
  StarMakerTemperatureThreshold = 1.1e4;  // in K
  StarMassEjectionFraction = 0.25;
  StarMetalYield = 0.02;
  StarEnergyToThermalFeedback = 1.0e-5;
  StarEnergyToStellarUV = 3.0e-6;
  StarEnergyToQuasarUV = 5.0e-6;
  StarFeedbackKineticFraction = 0.0;
  StarMakerExplosionDelayTime = -1.0;  //in Myrs if >= 0.0
  StarFeedbackDistRadius = 0;
  StarFeedbackDistCellStep = 0;
  StarFeedbackDistTotalCells = 1;
  StarMakerUseJeansMass = TRUE;
  MultiMetals = FALSE;
  enzo::chem::ResetGlobalConfigDefaults();
  NumberOfParticleAttributes = INT_UNDEFINED;
  ParticleTypeInFile = TRUE;
  ReadGhostZones = FALSE;
  WriteGhostZones = FALSE;
  OutputParticleTypeGrouping = FALSE;

  // Isotropic/anisotropic Spitzer thermal conduction and light-speed dt limit.
  IsotropicConduction = FALSE;
  AnisotropicConduction = FALSE;
  IsotropicConductionSpitzerFraction = 0.0;
  AnisotropicConductionSpitzerFraction = 0.0;
  ConductionCourantSafetyNumber = 0.5;
  SpeedOfLightTimeStepLimit = FALSE;

  // Cluster SMBH accretion, jet geometry, precession, and cold-gas trigger.
  ClusterSMBHFeedback = FALSE;
  ClusterSMBHJetMdot = 3.0;
  ClusterSMBHJetRadius = 6.0;
  ClusterSMBHJetLaunchOffset = 10.0;
  ClusterSMBHStartTime = 1.0;
  ClusterSMBHTramp = 0.1;
  ClusterSMBHJetOpenAngleRadius = 0.0;
  ClusterSMBHJetEdot = 1.0;
  ClusterSMBHKineticFraction = 1.0;
  ClusterSMBHJetAngleTheta = 0.0;
  ClusterSMBHJetAnglePhi = 0.0;
  ClusterSMBHJetPrecessionPeriod = 0.0;
  ClusterSMBHCalculateGasMass = 1;
  ClusterSMBHFeedbackSwitch = FALSE;
  ClusterSMBHEnoughColdGas = 1.0e7;
  ClusterSMBHAccretionTime = 5.0;
  ClusterSMBHJetDim = 2;
  ClusterSMBHAccretionEpsilon = 0.001;
  ClusterSMBHDiskRadius = 0.5;
  ClusterSMBHBCG = 1.0;
  ClusterSMBHMass = 0.0;

  EllipticalGalaxyRe = 0.0;
  OldStarFeedbackAlpha = 0.0;
  SNIaFeedbackEnergy = 1.0;

  StellarWindSpeed = 0.0;          // in cgs
  StellarWindDensity = 1.0;        // in code unit
  StellarWindRadius = 0.01;        // in code unit
  StellarWindTemperature = 100.0;  // in K

  PythonTopGridSkip = 0;
  PythonSubcycleSkip = 1;
  PythonReloadScript = FALSE;

  // EnzoTiming Dump Frequency
  TimingCycleSkip = 1;

  InlineHaloFinder = FALSE;
  HaloFinderSubfind = FALSE;
  HaloFinderOutputParticleList = FALSE;
  HaloFinderRunAfterOutput = TRUE;
  HaloFinderMinimumSize = 50;
  HaloFinderLinkingLength = 0.2;
  HaloFinderCycleSkip = 3;
  HaloFinderTimestep = FLOAT_UNDEFINED;
  HaloFinderLastTime = 0.0;

  StarClusterUseMetalField = FALSE;
  StarClusterUnresolvedModel = FALSE;
  StarClusterHeliumIonization = FALSE;
  StarClusterMinDynamicalTime = 10e6;    // in years
  StarClusterIonizingLuminosity = 1e47;  // ph/s / Msun
  StarClusterSNEnergy = 6.8e48;          // erg / Msun (Woosley&Weaver86)
  StarClusterSNRadius = 10;              // pc
  StarClusterFormEfficiency = 0.1;
  StarClusterMinimumMass = 1000;  // Msun
  StarClusterCombineRadius = 10;  // pc
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    StarClusterRegionLeftEdge[dim] = 0.0;
    StarClusterRegionRightEdge[dim] = 1.0;
  }

  PopIIIStarMass = 100;
  PopIIIInitialMassFunction = FALSE;
  PopIIIInitialMassFunctionSeed = INT_UNDEFINED;
  PopIIIInitialMassFunctionCalls = 0;
  PopIIIHeliumIonization = FALSE;
  PopIIILowerMassCutoff = 1.0;
  PopIIIUpperMassCutoff = 300.0;
  PopIIIInitialMassFunctionSlope = -1.3;  // high mass slope
  PopIIIBlackHoles = FALSE;
  PopIIIBHLuminosityEfficiency = 0.1;
  PopIIIOverDensityThreshold = 1e6;  // times mean total density
  PopIIIH2CriticalFraction = 5e-4;
  PopIIIMetalCriticalFraction = 1e-4;
  PopIIISupernovaRadius = 1;  // pc
  PopIIISupernovaUseColour = FALSE;
  PopIIIColorDensityThreshold = 1e6;  // times mean total density
  PopIIIColorMass = 1e6;              // total mass to color
  PopIIIUseHypernova = TRUE;          // TRUE for HN yields, FALSE for CCSN
  PopIIISupernovaExplosions = TRUE;   // TRUE for supernova energy injection
  PopIIIOutputOnFeedback = FALSE;     // TRUE to output at creation and supernova
  IMFData = NULL;

  MBHAccretion =
      FALSE;  // 1: Bondi rate, 2: fix temperature, 3: fix rate, 4: Bondi with v_rel=0, 5: Bondi with v_rel=0 and vorticity
  MBHAccretionRadius = 50;             // pc
  MBHAccretingMassRatio = 1.0;         // 100%, check Star_CalculateMassAccretion.C
  MBHAccretionFixedTemperature = 3e5;  // K,       for MBHAccretion = 2
  MBHAccretionFixedRate = 1e-3;        // Msun/yr, for MBHAccretion = 3
  MBHTurnOffStarFormation = FALSE;     // check Grid_StarParticleHandler.C
  MBHCombineRadius = 50;               // pc
  MBHMinDynamicalTime = 10e6;          // in years

  MBHFeedback =
      FALSE;  // 1: isotropic thermal, 2: jet along z, 3: jet along L, 4: jet along L with 10deg noise, 5: jet along random direction
  MBHFeedbackRadiativeEfficiency = 0.1;   // Shakura & Sunyaev (1973)
  MBHFeedbackEnergyCoupling = 0.05;       // Springel (2005), Di Matteo (2005)
  MBHFeedbackMassEjectionFraction = 0.1;  // 10%, check Star_CalculateFeedbackParameters.C
  MBHFeedbackMetalYield = 0.02;           // 2%, check Star_CalculateFeedbackParameters.C
  MBHFeedbackThermalRadius = 50;          // pc
  MBHFeedbackJetsThresholdMass = 10;      // Msun

  /* Star Class MBH Particle IO (PARTICLE_TYPE_MBH) */
  MBHParticleIO = FALSE;
  MBHParticleIOFilename = (char *)"mbh_particle_io.dat";
  MBHInsertLocationFilename = (char *)"mbh_insert_location.in";
  OutputWhenJetsHaveNotEjected = FALSE;

  // H2-regulated star formation defaults; H2DissociationFlux_MW is
  // normalized to the Milky Way interstellar radiation field.
  H2StarMakerEfficiency = 0.01;
  H2StarMakerNumberDensityThreshold = 0.0;
  H2StarMakerMinimumMass = 0.0;
  H2StarMakerMinimumH2FractionForStarFormation = 1e-5;
  H2StarMakerStochastic = 1;
  H2StarMakerUseSobolevColumn = 0;
  H2StarMakerSigmaOverR = 1.0 / 30.0;
  H2StarMakerAssumeColdWarmPressureBalance = 0;
  H2StarMakerH2DissociationFlux_MW = 1.0;
  H2StarMakerH2FloorInColdGas = 0.0;
  H2StarMakerColdGasTemperature = 1e4;

  // Optional piecewise time ramps for minimum star mass and feedback
  // thermal efficiency, plus particle attribute count defaults.
  StarMakerMinimumMassRamp = 0;
  StarMakerMinimumMassRampStartTime = FLOAT_UNDEFINED;
  StarMakerMinimumMassRampStartMass = FLOAT_UNDEFINED;
  StarMakerMinimumMassRampEndTime = FLOAT_UNDEFINED;
  StarMakerMinimumMassRampEndMass = FLOAT_UNDEFINED;

  StarFeedbackThermalEfficiencyRamp = 0;
  StarFeedbackThermalEfficiencyRampStartTime = FLOAT_UNDEFINED;
  StarFeedbackThermalEfficiencyRampStartValue = FLOAT_UNDEFINED;
  StarFeedbackThermalEfficiencyRampEndTime = FLOAT_UNDEFINED;
  StarFeedbackThermalEfficiencyRampEndValue = FLOAT_UNDEFINED;

  NumberOfParticleAttributes = INT_UNDEFINED;
  AddParticleAttributes = FALSE;
  LastSupernovaTime = FLOAT_UNDEFINED;

  // Movie output fields/flags, PRNG initialization flags, sink merging,
  // and stellar-wind turn-on mass thresholds.
  for (i = 0; i < MAX_MOVIE_FIELDS; i++)
    MovieDataField[i] = INT_UNDEFINED;
  MovieSkipTimestep = INT_UNDEFINED;
  NewMovieName = DefaultNewMovieName;
  NewMovieDumpNumber = 0;
  NewMovieParticleOn = FALSE;
  Movie3DVolumes = FALSE;
  MovieVertexCentered = FALSE;
  MetaData.MovieTimestepCounter = 0;

  ran1_init = 0;
  rand_init = 0;

  SinkMergeDistance = 1e16;
  SinkMergeMass = 0.1;
  TotalSinkMass = 0.0;
  StellarWindFeedback = 0;
  StellarWindTurnOnMass = 0.1;
  MSStellarWindTurnOnMass = 10.0;

  // Stanford hydro / RK-MHD solver defaults (closed below): geometry,
  // limiters, floors, EOS, SSP-RK2, HPRefinementParams, non-ideal MHD,
  // and divergence cleaning.
  Coordinate = Cartesian;
  NSpecies = INT_UNDEFINED;
  NColor = INT_UNDEFINED;
  Theta_Limiter = 1.5;
  UsePhysicalUnit = 0;
  DensityFloor = 1e-30;
  TemperatureFloor = 1e-10;
  DensityFloorExplicit = 0;
  TemperatureFloorExplicit = 0;
  RiemannSolver = INT_UNDEFINED;
  RiemannSolverFallback = 1;
  ReconstructionMethod = INT_UNDEFINED;
  ConservativeReconstruction = 0;
  UseGpuGraphs = 0;
  enzo::graph::set_runtime_enabled(-1);
  TimeStepping = 2;  // SSP-RK2 default
  enzo::hp::SetDefaultHPParams(HPParams);
  HighOrderParams = enzo::hydro::HighOrderSolverParams{};
  EOSType = 0;
  EOSCriticalDensity = 1e-13;
  EOSGamma = 1.667;
  Mu = 0.6;
  DivBDampingLength = 1.;
  UseViscosity = 0;
  ViscosityCoefficient = 0.;
  UseAmbipolarDiffusion = 0;
  UseResistivity = 0;

  StringKick = 0;
  StringKickDimension = 0;

  UsePoissonDivergenceCleaning = 0;
  PoissonDivergenceCleaningBoundaryBuffer = 0;
  PoissonDivergenceCleaningThreshold = 0.001;
  PoissonApproximationThreshold = 0.001;
  PoissonBoundaryType = 0;

  UseDrivingField = 0;
  DrivingEfficiency = 1.0;

  /* End of Stanford Hydro additions */

  // Step 7: TestProblemData defaults (primordial neutral gas, inner
  // blast region, metals, Glover chemistry, and cooling table bounds).
  TestProblemData.HydrogenFractionByMass = 0.76;

  /* The DToHRatio is by mass in the code, so multiply by 2. */
  TestProblemData.DeuteriumToHydrogenRatio = 2.0 * 3.4e-5;  // Burles & Tytler 1998

  // multispecies default values assume completely neutral gas with primordial D/H ratio
  TestProblemData.MultiSpecies = 0;
  TestProblemData.HI_Fraction = 1.0;
  TestProblemData.HII_Fraction = tiny_number;
  TestProblemData.HeI_Fraction = 1.0;
  TestProblemData.HeII_Fraction = tiny_number;
  TestProblemData.HeIII_Fraction = tiny_number;
  TestProblemData.HM_Fraction = tiny_number;
  TestProblemData.H2I_Fraction = tiny_number;
  TestProblemData.H2II_Fraction = tiny_number;
  TestProblemData.DI_Fraction = 2.0 * 3.4e-5;
  TestProblemData.DII_Fraction = tiny_number;
  TestProblemData.HDI_Fraction = tiny_number;

  // This is for ionized gas (within a supernova blast, for example)
  TestProblemData.HI_Fraction_Inner = 1.0;
  TestProblemData.HII_Fraction_Inner = tiny_number;
  TestProblemData.HeI_Fraction_Inner = 1.0;
  TestProblemData.HeII_Fraction_Inner = tiny_number;
  TestProblemData.HeIII_Fraction_Inner = tiny_number;
  TestProblemData.HM_Fraction_Inner = tiny_number;
  TestProblemData.H2I_Fraction_Inner = tiny_number;
  TestProblemData.H2II_Fraction_Inner = tiny_number;
  TestProblemData.DI_Fraction_Inner = 2.0 * 3.4e-5;
  TestProblemData.DII_Fraction_Inner = tiny_number;
  TestProblemData.HDI_Fraction_Inner = tiny_number;

  TestProblemData.UseMetallicityField = 0;
  TestProblemData.MetallicityField_Fraction = tiny_number;
  TestProblemData.MetallicitySNIaField_Fraction = tiny_number;
  TestProblemData.MetallicitySNIIField_Fraction = tiny_number;

  TestProblemData.UseMassInjection = 0;
  TestProblemData.InitialHydrogenMass = tiny_number;
  TestProblemData.InitialDeuteriumMass = tiny_number;
  TestProblemData.InitialHeliumMass = tiny_number;
  TestProblemData.InitialMetalMass = tiny_number;

  TestProblemData.MultiMetals = 0;
  TestProblemData.MultiMetalsField1_Fraction = tiny_number;
  TestProblemData.MultiMetalsField2_Fraction = tiny_number;

  TestProblemData.GloverChemistryModel = 0;
  // This is for the gas in the surrounding medium, for the blast wave problem.
  TestProblemData.CI_Fraction = tiny_number;
  TestProblemData.CII_Fraction = tiny_number;
  TestProblemData.OI_Fraction = tiny_number;
  TestProblemData.OII_Fraction = tiny_number;
  TestProblemData.SiI_Fraction = tiny_number;
  TestProblemData.SiII_Fraction = tiny_number;
  TestProblemData.SiIII_Fraction = tiny_number;
  TestProblemData.CHI_Fraction = tiny_number;
  TestProblemData.CH2I_Fraction = tiny_number;
  TestProblemData.CH3II_Fraction = tiny_number;
  TestProblemData.C2I_Fraction = tiny_number;
  TestProblemData.COI_Fraction = tiny_number;
  TestProblemData.HCOII_Fraction = tiny_number;
  TestProblemData.OHI_Fraction = tiny_number;
  TestProblemData.H2OI_Fraction = tiny_number;
  TestProblemData.O2I_Fraction = tiny_number;

  // This is for the gas in the region where the blast wave energy is injected
  TestProblemData.CI_Fraction_Inner = tiny_number;
  TestProblemData.CII_Fraction_Inner = tiny_number;
  TestProblemData.OI_Fraction_Inner = tiny_number;
  TestProblemData.OII_Fraction_Inner = tiny_number;
  TestProblemData.SiI_Fraction_Inner = tiny_number;
  TestProblemData.SiII_Fraction_Inner = tiny_number;
  TestProblemData.SiIII_Fraction_Inner = tiny_number;
  TestProblemData.CHI_Fraction_Inner = tiny_number;
  TestProblemData.CH2I_Fraction_Inner = tiny_number;
  TestProblemData.CH3II_Fraction_Inner = tiny_number;
  TestProblemData.C2I_Fraction_Inner = tiny_number;
  TestProblemData.COI_Fraction_Inner = tiny_number;
  TestProblemData.HCOII_Fraction_Inner = tiny_number;
  TestProblemData.OHI_Fraction_Inner = tiny_number;
  TestProblemData.H2OI_Fraction_Inner = tiny_number;
  TestProblemData.O2I_Fraction_Inner = tiny_number;

  TestProblemData.MinimumHNumberDensity = 1;
  TestProblemData.MaximumHNumberDensity = 1e6;
  TestProblemData.MinimumMetallicity = 1e-6;
  TestProblemData.MaximumMetallicity = 1;
  TestProblemData.MinimumTemperature = 10;
  TestProblemData.MaximumTemperature = 1e7;
  TestProblemData.ResetEnergies = 1;

  // This should only be false for analysis.
  // It could also be used (cautiously) for other purposes.
  LoadGridDataAtStart = TRUE;

  IsothermalSoundSpeed = 1.0;

  MetalCooling = FALSE;
  MetalCoolingTable = (char *)"metal_cool.dat";

// Step 8: Optional Python/libyt state, EvolveLevel timers/counters,
// shearing box, MHDCT, particle splitter, and B-field resetter.
#ifdef USE_PYTHON
  NumberOfPythonCalls = 0;
  NumberOfPythonTopGridCalls = 0;
  NumberOfPythonSubcycleCalls = 0;
  grid_dictionary = PyDict_New();
  old_grid_dictionary = PyDict_New();
  hierarchy_information = PyDict_New();
  yt_parameter_file = PyDict_New();
  conversion_factors = PyDict_New();
  my_processor = PyLong_FromLong((int)MyProcessorNumber);
#endif

#ifdef USE_LIBYT
  enzo::copy_str(libyt_script_name, "inline");
  enzo::copy_str(libyt_fig_basename, "Fig");
  // cycle-based libyt call
  CycleSkipLibytCall = 1;
  CycleLastLibytCall = 0;
  // time-based libyt call
  TimeLastLibytCall = FLOAT_UNDEFINED;
  dtLibytCall = 0.0;
#endif

  /* Some stateful variables for EvolveLevel */
  for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    LevelCycleCount[i] = LevelSubCycleCount[i] = 0;
    StepsSinceRebuildHierarchy[i] = 0;
    dtRebuildHierarchy[i] = -1.0;
    TimeSinceRebuildHierarchy[i] = 0.0;
    dtThisLevelSoFar[i] = dtThisLevel[i] = 0.0;
  }

  /* Shearing Boundary Conditions variables */

  AngularVelocity = 0.001;
  VelocityGradient = 1.0;
  ShearingBoundaryDirection = -1;
  ShearingVelocityDirection = -1;
  ShearingBoxProblemType = 0;
  MaxVelocityIndex = 3;

  //MHDCT variables
  MHDCTSlopeLimiter = 1;
  MHDCTDualEnergyMethod = INT_UNDEFINED;
  MHDCTPowellSource = 0;
  MHDCTUseSpecificEnergy = TRUE;
  WriteBoundary = FALSE;
  CT_AthenaDissipation = 0.1;
  MHD_WriteElectric = TRUE;
  MHD_CT_Method = 2;
  NumberOfGhostZones = 3;
  IsothermalSoundSpeed = 1.0;
  MHD_ProjectB = FALSE;
  MHD_ProjectE = TRUE;
  for (i = 0; i < 3; i++) {
    MHDLabel[i] = NULL;
    MHDUnits[i] = NULL;
    MHDeLabel[i] = NULL;
    MHDeUnits[i] = NULL;
  }
  for (int dccdbg = 0; dccdbg < MAX_EXTRA_OUTPUTS; dccdbg++)
    ExtraOutputs[dccdbg] = INT_UNDEFINED;
  WriteAcceleration = FALSE;

  CorrectParentBoundaryFlux =
      FALSE;  //Corrects (or doesn't) parent flux when subgrid shares an exposed face with parent.

  /* Particle Splitter */

  ParticleSplitterIterations = FALSE;
  ParticleSplitterChildrenParticleSeparation = 1.0;
  ParticleSplitterRandomSeed = 131180;
  ParticleSplitterMustRefine = FALSE;
  ParticleSplitterMustRefineIDFile = NULL;
  ParticleSplitterMustRefineOnly = FALSE;
  for (int d = 0; d < MAX_DIMENSION; d++) {
    for (int i = 0; i < MAX_SPLIT_ITERATIONS; i++) {
      ParticleSplitterFraction[d][i] = 1.0;
      ParticleSplitterCenterRegion[d][i] = -1.0;
    }
  }
  for (int i = 0; i < MAX_DIMENSION; i++)
    ParticleSplitterCenter[i] = -1.0;

  /* Magnetic Field Resetter */

  ResetMagneticField = FALSE;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ResetMagneticFieldAmplitude[dim] = 0.0;  // in Gauss
  }

  VelAnyl = 0;
  BAnyl = 0;
  WriteExternalAccel = 0;

  // Step 9: Active particle registries, ID counters, and unfulfilled
  // star-formation mass accumulator.
  for (i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++)
    EnabledActiveParticles[i] = NULL;
  EnabledActiveParticlesCount = 0;
  UnfulfilledStarFormationMass = 0;
  NextActiveParticleID = INT_UNDEFINED;
  NextParticleID = INT_UNDEFINED;
  NumberOfStarParticles = 0;
  NumberOfOtherParticles = 0;
  NumberOfDeletedParticles = 0;
  NumberOfActiveParticles = 0;
  // Radiative-transfer load balancing, sub-cell clustering, and env-
  // resolved LW opening angle (defaults to 0.25 if env var is unset).
#ifdef TRANSFER
  RadiativeTransferLoadBalance = FALSE;
  RadiativeTransferLoadBalanceMaxReplicas = 0;
  RadiativeTransferLoadBalanceHysteresis = static_cast<Real>(0.10);
  RadiativeTransferLoadBalanceCostModel = 1;
  RadiativeTransferSubCellSourceClustering = TRUE;
  RadiativeTransferGlobalClusterLeafThreshold = 16384;
  RadiativeTransferOutputRaySegments = FALSE;
  RadiativeTransferLWOpeningAngle = enzo::rt::ResolveLWOpeningAngleFromEnv(static_cast<Real>(0.25));
#endif
  // Star deletion/overlap and Morton-sort toggles overridable via
  // ENZO_* environment variables (match across MPI ranks).
  // BITWISE_IDENTICALITY disables ParticleMortonSort unless overridden.
  StarParticleTrueDeletion = TRUE;
  if (const char *env_del = std::getenv("ENZO_STAR_TRUE_DELETION")) {
    StarParticleTrueDeletion = (std::atoi(env_del) != 0) ? TRUE : FALSE;
  }
  StarOverlapMode = 0;
  if (const char *env_ov = std::getenv("ENZO_STAR_LEGACY_OVERLAP")) {
    if (std::atoi(env_ov) != 0) {
      StarOverlapMode = 1;
    }
  }
  ParticleIOFormat = 0;
#ifdef BITWISE_IDENTICALITY
  ParticleMortonSort = FALSE;
#else
  ParticleMortonSort = TRUE;
#endif
  if (const char *env_ms = std::getenv("ENZO_PARTICLE_MORTON_SORT")) {
    if (env_ms[0] != '\0') {
      ParticleMortonSort = (std::atoi(env_ms) != 0) ? TRUE : FALSE;
    }
  }
  ActiveParticleDensityThreshold = 1e8;  //in cm^-3
  //SmartStar Feedback modes
  SmartStarAccretion = 8;
  SmartStarFeedback = FALSE;
  SmartStarEddingtonCap = FALSE;
  SmartStarBHFeedback = FALSE;
  SmartStarBHRadiativeFeedback = FALSE;
  SmartStarBHJetFeedback = FALSE;
  SmartStarBHThermalFeedback = FALSE;
  SmartStarStellarRadiativeFeedback = FALSE;
  ActiveParticlesIMFSeed = -1;

  //SmartStar Feedback parameters - should be as minimal as possible
  SmartStarJetVelocity = 1e-1;  //as a fraction of clight
  SmartStarSuperEddingtonAdjustment = TRUE;
  SmartStarSpin = 0.674351;    // This gives eta_disk = 0.1
  SmartStarSMSLifetime = 1e6;  // 1 Myr
  SmartStarSVMSeeding = 0;
  SmartStarSVMModelFile = const_cast<char *>("input/pries_wise_2026_svm.h5");
  SmartStarSVMSubset = const_cast<char *>("star_main");
  SmartStarSVMThreshold = 0.0;
  SmartStarSVMApertureRadiusPc = 50.0;
  SmartStarSVMPromoteDirectBH = 0;
  SmartStarSMSWindFeedback = 0;
  SmartStarSMSMassLossMode = 0;
  SmartStarSMSYieldsFilename = const_cast<char *>("input/nandal_2026_sms_yields.h5");
  SmartStarSMSWindVelocityKmS = 300.0;
  NuclearCutoutTrigger = 0;
  NuclearCutoutSMSMassMsun = 1000.0;
  NuclearCutoutMdotMsunYr = 0.04;
  NuclearCutoutNSCSigmaMsunPc2 = 3.0e5;
  NuclearCutoutLbolErgS = 1.0e43;
  NuclearCutoutColumnNHCm2 = 1.0e23;
  NuclearCutoutMinIntervalMyr = 0.5;
  NuclearCutoutRadiusPc = 32.0;
  NuclearCutoutManifestFilename = const_cast<char *>("nuclear_cutout_triggers.jsonl");
  /* Gas drag parameters */
  UseGasDrag = 0;
  GasDragCoefficient = 0.;

  /* Supernova magnetic feedback */
  /* Default == 0 -> no magnetic field contribution */
  UseMagneticSupernovaFeedback =
      0;  // 0 = off; 1+ = on;  2 = Radius and duration calculated during runtime
  MagneticSupernovaRadius = 300.0;   // Total injection radius of magnetic field in parsecs
  MagneticSupernovaDuration = 5e4;   // Total duration of magnetic feedback in years
  MagneticSupernovaEnergy = 1.0e51;  // Total energy (ergs) injected per star particle (supernova)

  /* Rotating Pop III Stars Model */
  PopIIIRotating = 0;  // 0 = off; 1 = rotating; 2 = non-rotating

  enzo::chem::ResetGlobalConfigDefaults();
  enzo::dust::ResetCoupledDustDefaults();
  enzo::star::ResetIndividualStarParamsDefaults();
  enzo::star::ResetPopIIINSMParamsDefaults();

  return SUCCESS;
}
