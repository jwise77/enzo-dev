/***********************************************************************
/
/  GLOBAL DATA DECLARATIONS
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified:   Robert Harkness
/  date:       February, 2004
/  modified:   Robert Harkness, August 12th 2006
/
/  PURPOSE:
/    This is the global data, which should be held to a minimum.  Any changes
/    in this file require changes in: WriteGlobalData,
/    ReadGlobalData and InitializeNew.
/    This file is dual-purposed:
/        1) read with    DEFINE_STORAGE defined for the (single) definition
/        2) read without DEFINE_STORAGE defined for external linkage
/
************************************************************************/
#ifndef GLOBAL_DATA_DEFINED__
#define GLOBAL_DATA_DEFINED__

#include <stdio.h>
#include "EnzoHydroConfig.h"
#include "HPRefinementParameters.h"
#ifdef MEMORY_POOL
namespace MPool {
class MemoryPool;
}
#endif
#ifdef DEFINE_STORAGE
#define EXTERN
#else /* DEFINE_STORAGE */
#define EXTERN extern
#endif

#ifdef NEW_PROBLEM_TYPES
class EnzoProblemType;
#endif

/* Load Balancing:
     0 = off (keep child grids on parent processor)
     1 = equalize per-level work across all processors
     4 = balance along a 3D Hilbert space-filling curve
*/
EXTERN int NumberOfGhostZones;
EXTERN int LoadBalancing;
EXTERN int ResetLoadBalancing;
EXTERN int LoadBalancingMinLevel;
EXTERN int LoadBalancingMaxLevel;
EXTERN int HybridParallelRootGridSplit;

/* FileDirectedOutput checks for file existence:
   stopNow (writes, stops), stopNext (stops after next top-grid output),
   outputNow, subcycleCount, checkpointDump */
EXTERN int FileDirectedOutput;

/* These two flags determine the format of the hierarchy file for
   input and output:

   HierarchyFileInputFormat  = 0 -- HDF5 (default)
   HierarchyFileInputFormat  = 1 -- ASCII

   HierarchyFileOutputFormat = 0 -- HDF5 (default)
   HierarchyFileOutputFormat = 1 -- ASCII
   HierarchyFileOutputFormat = 2 -- both HDF5 and ASCII
*/
EXTERN int HierarchyFileInputFormat;
EXTERN int HierarchyFileOutputFormat;

/* LevelLookupTable is read in from the HDF5 hierarchy file. Its
   purpose is to allow one to quickly determine while level an input
   grid is on from its grid ID. This is needed to access the
   corresponding hierarchy dataset. The array is only valid during the
   reading of the HDF5 hierarchy file (i.e. in ReadAllData and
   below). */
EXTERN int *LevelLookupTable;
/* This is useful for loops over all grids. */
EXTERN int TotalNumberOfGrids;

/* debugging flags */

EXTERN int debug;
EXTERN int debug1;
EXTERN int debug2;

/* Problem: 00 = None                    01 = ShockTube
            02 = WavePool                03 = ShockPool
      04 = Double-Mach reflection  05 = ShockInABox
      06 = Implosion               07 = SedovBlast
      08 = KelvinHelmholtz instability
      20 = 1D Zeldovich Pancake    21 = 1D pressureless collapse
      22 = Adiabatic expansion     23 = TestGravity
            24 = Spherical infall        25 = TestGravitySphere
      26 = GravityEquilibriumTest  27 = CollapseTest
      28 = TestGravityMotion
      30 = Cosmology simulation
      50 = ThermalInstability simulation
      51 = ThermalPancake test
      60 = TurbulenceSimulation
                                                                    */
EXTERN int CheckpointRestart;
EXTERN int WriteGhostZones;
EXTERN int ReadGhostZones;
EXTERN int ProblemType;
#ifdef NEW_PROBLEM_TYPES
EXTERN char *ProblemTypeName;
EXTERN EnzoProblemType *CurrentProblemType;
#endif

/* Hydrodynamics method:
       0 - PPM_DE      1 - PPM_LR (not working)    2 - ZEUS    3 - RK hydro   4 - RK MHD    */

EXTERN hydro_method HydroMethod;

/* Large and small numbers (i.e. compared to any real quantity).  This may
   be machine and problem dependent. */

EXTERN Real huge_number;
EXTERN Real tiny_number;

/* Gamma: Ideal gas law constant. */

EXTERN Real Gamma;

/* Flag indicating if the gas is pressureless. */

EXTERN int PressureFree;

/* FDM: Flag indicating if fuzzy dark matter is turned on, using quantum pressure */

EXTERN int QuantumPressure;

/* FDM: Parameter for FDM Mass, in unit of 1e-22 eV */

EXTERN Real FDMMass;

/* FDM: Whether Adding Absorbing Boundary in FDMCollapse */

EXTERN int FDMCollapseAbsorbingBoundary;

/* Factor to refine by */

EXTERN int RefineBy;

/* Maximum refinement level (0 = topgrid). */

EXTERN int MaximumRefinementLevel;
EXTERN int MaximumGravityRefinementLevel;
EXTERN int MaximumParticleRefinementLevel;
EXTERN int FastSiblingLocatorEntireDomain;

/* Cell Flagging method:  0 = None
                          1 = FlagCellsToBeRefinedBySlope
        2 = FlagCellsToBeRefinedByMass (baryon only)
        3 = FlagCellsToBeRefinedByShocks
        4 = FlagCellsToBeRefinedByMass (particles only)
        6 = FlagCellsToBeRefinedByJeansLength
                          7 = FlagCellsToBeRefinedByCoolingTime
                          8 = FlagCellsToBeRefinedByMustRefineParticles
                          9 = FlagCellsToBeRefinedByShear
       11 = FlagCellsToBeRefinedByResistiveLength
                         12 = FlagCellsToBeRefinedByMustRefineRegion
       13 = FlagCellsToBeRefinedByMetallicity
       15 = FlagCellsToBeRefinedBySecondDerivative
 */

EXTERN int CellFlaggingMethod[MAX_FLAGGING_METHODS];

/* left and right boundaries of the 'must refine region'
   for CellFlaggingMethod = 10 */

EXTERN FLOAT MustRefineRegionLeftEdge[MAX_DIMENSION];   // left edge
EXTERN FLOAT MustRefineRegionRightEdge[MAX_DIMENSION];  // right edge

/* left and right boundaries of the 'avoid refine region'
   for CellFlaggingMethod = 101 */

EXTERN int AvoidRefineRegionLevel[MAX_STATIC_REGIONS];
EXTERN FLOAT AvoidRefineRegionLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT AvoidRefineRegionRightEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];

/* specifies the level to which FlagCellsToBeRefinedByMustRefineRegion
   will refine up to (does not prevent refinement to higher levels) */

EXTERN int MustRefineRegionMinRefinementLevel;

/* specifies the level to which FlagGridCellsToBeRefinedByMetallicity
   will refine up to (does not prevent refinement to higher levels) */
EXTERN int MetallicityRefinementMinLevel;

/* threshold metallicity and density for FlagGridCellsToBeRefinedByMetallicity */
EXTERN Real MetallicityRefinementMinMetallicity;
EXTERN Real MetallicityRefinementMinDensity;

/* Velocity to limit timesteps */

EXTERN Real TimestepSafetyVelocity;

/* Flag indicating if the flux correction should be applied. */

EXTERN int FluxCorrection;

/* Cooling time timestep limit. */

EXTERN int UseCoolingTimestep;
EXTERN Real CoolingTimestepSafetyFactor;

/* This specifies the interpolation method (see typedefs.h). */

EXTERN interpolation_type InterpolationMethod;
EXTERN int ConservativeInterpolation;

/* This is the minimum efficiency of combined grid needs to achieve in
   order to be considered better than the two grids from which it formed. */

EXTERN Real MinimumEfficiency;

/* This flag will automatically adjust MinimumSubgridEdge and
   MaximumSubgridSize.  It will select MaximumSubgridSize from
   OptimalSubgridPerProcessor. */

EXTERN int SubgridSizeAutoAdjust;
EXTERN int OptimalSubgridsPerProcessor;
EXTERN int OptimalStaticSubgridsPerProcessor;
EXTERN int SubgridSizeAutoAdjustMinCells;
EXTERN int SubgridSizeAutoAdjustMaxCells;
EXTERN int SubgridSizeAutoAdjustCoresPerUnit;

/* Restart-time Level-0 grid repartitioning via HDF5 hyperslab reads. */
EXTERN int RepartitionRootGridsOnRestart;
EXTERN int OptimalRootGridsPerComputeUnit;

/* This is the minimum allowable edge size for a new subgrid (>=4) */

EXTERN int MinimumSubgridEdge;

/* This is the maximum allowable size for a new subgrid (>=2000) */

EXTERN int MaximumSubgridSize;

/* This is the maximum allowed ratio for a new subgrid */

EXTERN Real CriticalGridRatio;

/* The number of zones that will be refined around each flagged zone. */

EXTERN int NumberOfBufferZones;

/* The left and right boundaries of the entire computational domain. */

EXTERN FLOAT DomainLeftEdge[MAX_DIMENSION];
EXTERN FLOAT DomainRightEdge[MAX_DIMENSION];

/* Domain external boundary conditions (synced from TopGridData for Grid helpers). */

EXTERN boundary_type DomainLeftBoundaryCondition[MAX_DIMENSION];
EXTERN boundary_type DomainRightBoundaryCondition[MAX_DIMENSION];

inline void SyncDomainBoundaryConditions(const boundary_type left_bc[],
                                         const boundary_type right_bc[]) noexcept {
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftBoundaryCondition[d] = left_bc[d];
    DomainRightBoundaryCondition[d] = right_bc[d];
  }
}

inline bool IsDomainPeriodicAxis(int dim) noexcept {
  return dim >= 0 && dim < MAX_DIMENSION && DomainLeftBoundaryCondition[dim] == periodic &&
         DomainRightBoundaryCondition[dim] == periodic;
}

/* Velocity of entire computational domain. */

EXTERN Real GridVelocity[MAX_DIMENSION];

/* HDF names for labels and scales. */

EXTERN const char *DimUnits[MAX_DIMENSION];
EXTERN const char *DimLabels[MAX_DIMENSION];
EXTERN const char *DataLabel[MAX_NUMBER_OF_BARYON_FIELDS];
EXTERN const char *DataUnits[MAX_NUMBER_OF_BARYON_FIELDS];

/* Region in which refinement is allowed (in problem space). */

EXTERN FLOAT RefineRegionLeftEdge[MAX_DIMENSION];
EXTERN FLOAT RefineRegionRightEdge[MAX_DIMENSION];
EXTERN int RefineRegionAutoAdjust;

EXTERN int MultiRefineRegion;
EXTERN FLOAT MultiRefineRegionLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT MultiRefineRegionRightEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN int MultiRefineRegionGeometry[MAX_STATIC_REGIONS];
EXTERN FLOAT MultiRefineRegionCenter[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT MultiRefineRegionOrientation[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT MultiRefineRegionRadius[MAX_STATIC_REGIONS];
EXTERN FLOAT MultiRefineRegionWidth[MAX_STATIC_REGIONS];
EXTERN int MultiRefineRegionMaximumLevel[MAX_STATIC_REGIONS];
EXTERN int MultiRefineRegionMinimumLevel[MAX_STATIC_REGIONS];
EXTERN int MultiRefineRegionMaximumOuterLevel;
EXTERN int MultiRefineRegionMinimumOuterLevel;
EXTERN FLOAT MultiRefineRegionStaggeredRefinement[MAX_STATIC_REGIONS];

/* Uniform gravity: on/off flag, direction, and strength. */

EXTERN int UniformGravity;
EXTERN int UniformGravityDirection;
EXTERN Real UniformGravityConstant[3];

/* point source gravity: on/off flag position, and strength. */

EXTERN int PointSourceGravity;
EXTERN FLOAT PointSourceGravityPosition[MAX_DIMENSION];
EXTERN Real PointSourceGravityConstant;
EXTERN Real PointSourceGravityCoreRadius;

/* disk gravity */
EXTERN int DiskGravity;
EXTERN FLOAT DiskGravityPosition[MAX_DIMENSION];
EXTERN FLOAT DiskGravityAngularMomentum[MAX_DIMENSION];
EXTERN double DiskGravityStellarDiskMass;
EXTERN double DiskGravityStellarDiskScaleHeightR;
EXTERN double DiskGravityStellarDiskScaleHeightz;
EXTERN double DiskGravityStellarBulgeMass;
EXTERN double DiskGravityStellarBulgeR;
EXTERN int DiskGravityDarkMatterUseNFW;
EXTERN double DiskGravityDarkMatterMass;
EXTERN double DiskGravityDarkMatterConcentration;
EXTERN int DiskGravityDarkMatterUseB95;
EXTERN double DiskGravityDarkMatterR;
EXTERN double DiskGravityDarkMatterDensity;

/* SelfGravity (TRUE or FALSE) */

EXTERN int SelfGravity;
EXTERN int SelfGravityGasOff;
EXTERN int AccretionKernal;

/* CopyGravPotential (TRUE or FALSE) */

EXTERN int CopyGravPotential;

/* Number of iterations to solve the potential */

EXTERN int PotentialIterations;

/* Flag indicating whether or not to use the baryon self-gravity approximation
   (subgrid cells influence are approximated by their projection to the
   current grid). */

/* Coefficient in front of source term in Poisson's equations.
   (i.e. Del^phi = GravitationConstant * density, usually 4*Pi*G). */

EXTERN Real GravitationalConstant;

/* Flag to indicate if gravitational potential field should be computed
   and stored. */

EXTERN int ComputePotential;

/* Flag to indicate output for gravitational potential field. */

EXTERN int WritePotential;

/* Parameter to control how particles in a subgrid are deposited in
   the target grid.  Options are:
     CIC_DEPOSIT - cloud in cell using cloud size equal to target grid size
     CIC_DEPOSIT_SMALL - CIC using cloud size equal to source grid size
     NGP_DEPOSIT - nearest grid point */

EXTERN int ParticleSubgridDepositMode;

/* Dual energy formalism (TRUE or FALSE). */

EXTERN int DualEnergyFormalism;

/* Two parameters for the dual energy formalism. */

EXTERN Real DualEnergyFormalismEta1;
EXTERN Real DualEnergyFormalismEta2;

/* This is the particle equivalent of the Courant factor.  It is the maximum
   number of cells a particle is allowed to travel in a single timestep. */

EXTERN Real ParticleCourantSafetyNumber;

/* This is a parameter to control root grid time steps, and is basically
   a hack to ensure that star particles don't get ejected out of grids. */

EXTERN Real RootGridCourantSafetyNumber;

/* Radiative cooling on/off flag and associated data. */

EXTERN int RadiativeCooling;
EXTERN CoolDataType CoolData;
EXTERN int RadiativeCoolingModel;
EXTERN int use_grackle;

/* Cloudy cooling parameters and data. */

EXTERN CloudyCoolingDataType CloudyCoolingData;

/* Table of equilibrium chem values for initialization */

EXTERN EquilibriumTableType EquilibriumTable;

/* Gadget Equilibrium cooling on/off flag */

EXTERN int GadgetEquilibriumCooling;

/* Random Forcing on/off flag and associated data. */  //AK

EXTERN int RandomForcing;
EXTERN FLOAT RandomForcingEdot;
EXTERN FLOAT RandomForcingMachNumber;  //#####
EXTERN fpos_t BaryonFileNamePosition;

/* StochasticForcing variables */

EXTERN forcing_type DrivenFlowProfile;
EXTERN int DrivenFlowAlpha[MAX_DIMENSION];
EXTERN int DrivenFlowSeed;
EXTERN Real DrivenFlowWeight;
EXTERN Real DrivenFlowBandWidth[MAX_DIMENSION];
EXTERN Real DrivenFlowAutoCorrl[MAX_DIMENSION];
EXTERN Real DrivenFlowVelocity[MAX_DIMENSION];
EXTERN Real DrivenFlowDomainLength[MAX_DIMENSION];

/* Subgrid-scale model variables */
EXTERN int UseSGSModel;
EXTERN int SGSFilterStencil;
EXTERN int SGSNeedJacobians;
EXTERN int SGSNeedMixedFilteredQuantities;
EXTERN Real SGSFilterWidth;
EXTERN Real SGSFilterWeights[4];
EXTERN Real SGScoeffERS2M2Star;
EXTERN Real SGScoeffEVStarEnS2Star;
EXTERN Real SGScoeffEnS2StarTrace;
EXTERN Real SGScoeffNLemfCompr;
EXTERN Real SGScoeffNLu;
EXTERN Real SGScoeffNLuNormedEnS2Star;
EXTERN Real SGScoeffNLb;
EXTERN Real SGScoeffSSu;
EXTERN Real SGScoeffSSb;
EXTERN Real SGScoeffSSemf;

/* Multi-species rate equation flag and associated data. */

EXTERN int MultiSpecies;
EXTERN int NoMultiSpeciesButColors;
EXTERN int ThreeBodyRate;
EXTERN RateDataType RateData;
EXTERN int H2FormationOnDust;

/* Glover chemistry/cooling network flags */
EXTERN int GloverChemistryModel;  // 0 is off, on is 1-7, excluding 6

/* Multi-element metallicity field flag and count. */

EXTERN int MultiMetals;

/* Cosmic Ray Model
 * 0: Off - default
 * 1: On, (two fluid model)
 */
EXTERN int CRModel;

/* Cosmic Ray Diffusion
 * 0: Off - default
 * 1: On, CRkappa is constant across grid
 * 2: On, anisotropic diffusion with constant CRkappa
 */
EXTERN int CRDiffusion;

/* Cosmic Ray Feedback
 *    0.0 -- No CR feedback
 *    1.0 -- All feedback into CR field
 */
EXTERN Real CRFeedback;

EXTERN int CRHeating;    // 0 is off, 1 is on
EXTERN int CRStreaming;  // 0 is off, 1 is on
EXTERN Real CRStreamVelocityFactor;
EXTERN Real CRStreamStabilityFactor;
EXTERN Real CRkappa;
EXTERN Real CRCourantSafetyNumber;
EXTERN Real CRdensFloor;
EXTERN Real CRmaxSoundSpeed;
EXTERN Real CRgamma;
EXTERN Real CosmologySimulationUniformCR;  // FIXME

/* Shock Finding Method
 * 0: Off - default
 * 1: temperature unsplit
 * 2: temperature split
 * 3: velocity unsplit
 * 4: velocity split
 */
EXTERN int ShockMethod;
EXTERN Real ShockTemperatureFloor;
EXTERN int StorePreShockFields;
EXTERN int FindShocksOnlyOnOutput;

/* Type of radiation field.
   0 - none,                    1 - Haardt & Madau alpha=-1.5
   2 - H&M alpha = -1.8
   10 - homogenous internal radiation field (a la Renyue's work) */

EXTERN int RadiationFieldType;
EXTERN int AdjustUVBackground;
EXTERN int AdjustUVBackgroundHighRedshift;
EXTERN Real SetUVBAmplitude;
EXTERN Real SetHeIIHeatingScale;
EXTERN RadiationFieldDataType RadiationData;
EXTERN int RadiationFieldLevelRecompute;
EXTERN int RadiationXRaySecondaryIon;
EXTERN int RadiationXRayComptonHeating;
EXTERN int TabulatedLWBackground;
EXTERN Real RadiationFieldRedshift;

/* Photoelectric cooling turn on/off */

EXTERN int PhotoelectricHeating;
EXTERN Real PhotoelectricHeatingRate;

/* Output cooling time with grid data. */

EXTERN int OutputCoolingTime;

/* Output temperature with grid data. */

EXTERN int OutputTemperature;

/* Output dust temperature with grid data. */

EXTERN int OutputDustTemperature;

/* Output smoothed dark matter fields. */

EXTERN int OutputSmoothedDarkMatter;
EXTERN int SmoothedDarkMatterNeighbors;

/* ZEUS Hydro artificial viscosity parameters (C1, C2 of Stone & Norman). */

EXTERN Real ZEUSLinearArtificialViscosity;
EXTERN Real ZEUSQuadraticArtificialViscosity;

/* Parameters for MinimumPressureSupport. */

EXTERN int UseMinimumPressureSupport;
EXTERN Real MinimumPressureSupportParameter;

/* Parameters for statically refined regions. */
EXTERN FLOAT StaticRefineRegionLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT StaticRefineRegionRightEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN int StaticRefineRegionLevel[MAX_STATIC_REGIONS];

/* Evolving refinement region. */
EXTERN char *RefineRegionFile;
EXTERN int RefineRegionTimeType;  // 0=time 1=redshift
EXTERN int EvolveRefineRegionNtimes;
EXTERN FLOAT EvolveRefineRegionTime[MAX_REFINE_REGIONS];          // time bins
EXTERN FLOAT EvolveRefineRegionLeftEdge[MAX_REFINE_REGIONS][3];   // left corners
EXTERN FLOAT EvolveRefineRegionRightEdge[MAX_REFINE_REGIONS][3];  // right corners

/* Evolving MustRefine region. */
EXTERN char *MustRefineRegionFile;
EXTERN int MustRefineRegionTimeType;  // 0=time 1=redshift
EXTERN int EvolveMustRefineRegionNtimes;
EXTERN FLOAT EvolveMustRefineRegionTime[MAX_REFINE_REGIONS];          // time bins
EXTERN FLOAT EvolveMustRefineRegionLeftEdge[MAX_REFINE_REGIONS][3];   // left corners
EXTERN FLOAT EvolveMustRefineRegionRightEdge[MAX_REFINE_REGIONS][3];  // right corners
EXTERN int EvolveMustRefineRegionMinLevel[MAX_REFINE_REGIONS];        // minimum allowable level

/* Cooling refinement region. */

// user parameters for cooling refinement region
EXTERN int UseCoolingRefineRegion;
EXTERN FLOAT CoolingRefineRegionLeftEdge[MAX_DIMENSION];   // left edge
EXTERN FLOAT CoolingRefineRegionRightEdge[MAX_DIMENSION];  // right edge
EXTERN char *CoolingRefineRegionFile;
EXTERN int CoolingRefineRegionTimeType;  // 0=time 1=redshift

// internal parameters for cooling refinement region
EXTERN int EvolveCoolingRefineRegionNtimes;
EXTERN FLOAT EvolveCoolingRefineRegionTime[MAX_REFINE_REGIONS];          // time bins
EXTERN FLOAT EvolveCoolingRefineRegionLeftEdge[MAX_REFINE_REGIONS][3];   // left corners
EXTERN FLOAT EvolveCoolingRefineRegionRightEdge[MAX_REFINE_REGIONS][3];  // right corners

/* Processor identifier for this thread/processor */

EXTERN int MyProcessorNumber;
EXTERN int NumberOfProcessors;
EXTERN int NumberOfCores;
EXTERN Real CommunicationTime;

/* Parameter to indicate if top grid should do parallel IO
   (currently only works for ProblemType == 30). */

EXTERN int ParallelRootGridIO;
EXTERN int ParallelParticleIO;
EXTERN int Unigrid;
EXTERN int CubeDumpEnabled;
EXTERN int PartitionNestedGrids;
EXTERN int StaticPartitionNestedGrids;
EXTERN int First_Pass;
EXTERN int UnigridTranspose;
EXTERN int NumberOfRootGridTilesPerDimensionPerProcessor;
EXTERN int CosmologySimulationNumberOfInitialGrids;
EXTERN int UserDefinedRootGridLayout[3];

/* Parameters that control density dex output */

EXTERN int OutputOnDensity;
EXTERN Real CurrentDensityOutput;
EXTERN Real CurrentMaximumDensity;
EXTERN Real IncrementDensityOutput;
EXTERN Real StopFirstTimeAtDensity;
EXTERN Real StopFirstTimeAtMetalEnrichedDensity;
EXTERN Real CurrentMaximumMetalEnrichedDensity;
EXTERN Real EnrichedMetalFraction;

/* Parameter(s) for embedded python execution */
EXTERN int PythonTopGridSkip;
EXTERN int PythonSubcycleSkip;
EXTERN int PythonReloadScript;

/* Parameters to control inline halo finding */

EXTERN int InlineHaloFinder;
EXTERN int HaloFinderSubfind;
EXTERN int HaloFinderOutputParticleList;
EXTERN int HaloFinderMinimumSize;
EXTERN int HaloFinderCycleSkip;
EXTERN int HaloFinderRunAfterOutput;
EXTERN Real HaloFinderLinkingLength;
EXTERN Real HaloFinderTimestep;
EXTERN FLOAT HaloFinderLastTime;

/************************************************/
/* Global data for specific problems or methods */
/************************************************/

/* For CellFlaggingMethod = 1,
   The minimum relative slope (da/dx over a) required for refinement. */

EXTERN Real MinimumSlopeForRefinement[MAX_FLAGGING_METHODS];
EXTERN int SlopeFlaggingFields[MAX_FLAGGING_METHODS];

/* For CellFlaggingMethod = 2,
   The minimum refined mass for the ByMass refining scheme
   (Usually, user sets OverDensity and code sets MinimumMass but this can be
    overridden by directely setting MinimumMass).
   The LevelExponent is used to change the minimum mass with level,
   the formula is MinimumMassForRefinement*pow(RefineBy, level*LevelExponent)*/

EXTERN Real MinimumOverDensityForRefinement[MAX_FLAGGING_METHODS];
EXTERN Real MinimumMassForRefinement[MAX_FLAGGING_METHODS];
EXTERN Real MinimumMassForRefinementLevelExponent[MAX_FLAGGING_METHODS];
EXTERN Real DepositPositionsParticleSmoothRadius;

/* For CellFlaggingMethod = 3,
   The minimum pressure jump required to be a shock.
   The minimum internal/total energy ratio for a shock. */

EXTERN Real MinimumPressureJumpForRefinement;
EXTERN Real MinimumEnergyRatioForRefinement;

/* For CellFlaggingMethod = 6,
   The number of cells by which the Jeans length should be resolved. */

EXTERN Real RefineByJeansLengthSafetyFactor;

/* If > 0, this will be used instead of the temperature at all locations */

EXTERN Real JeansRefinementColdTemperature;

/* For CellFlaggingMethod = 8,
   The level to which the must refine particles apply */

EXTERN int MustRefineParticlesRefineToLevel;

/* For CellFlaggingMethod = 8,
   The physical length (in pc) to which the must refine particles apply
   The above parameter will be automatically adjusted to match this length */

EXTERN int MustRefineParticlesRefineToLevelAutoAdjust;

/* For CellFlaggingMethod = 8,
   For new particle system only refine around particles above the minimum mass */

EXTERN Real MustRefineParticlesMinimumMass;

/* For CellFlaggingMethod = 8,
   region in which particles are flagged as MustRefine particles */

EXTERN FLOAT MustRefineParticlesLeftEdge[MAX_DIMENSION];
EXTERN FLOAT MustRefineParticlesRightEdge[MAX_DIMENSION];

/* For CellFlaggingMethod = 8,
   binary switch that allows must refine particles to be created by the
   routines MustRefineParticlesFlagFromList or MustRefineParticlesFlagInRegion*/
EXTERN int MustRefineParticlesCreateParticles;

/* For CellFlaggingMethod = 9,
   The minimum shear (roughly, dv accross two zones) required for
   refinement.    */

EXTERN Real MinimumShearForRefinement;

/* For CellFlaggingMethod = 9,
   Whether to use the old method for calculating shear refinement.    */

EXTERN int OldShearMethod;

/* For CellFlaggingMethod = 11,
   The number of cells by which the Resistive length abs(B)/abs(curl(B))
   should be resolved. */

EXTERN Real RefineByResistiveLengthSafetyFactor;

/* For CellFlaggingMethod = 14,
   Minimum mach number required for refinement.    */

EXTERN Real ShockwaveRefinementMinMach;
EXTERN Real ShockwaveRefinementMinVelocity;
EXTERN int ShockwaveRefinementMaxLevel;

/* For CellFlaggingMethod = 15,
   Minimum second derivative required for refinement.    */
EXTERN Real MinimumSecondDerivativeForRefinement[MAX_FLAGGING_METHODS];
EXTERN int SecondDerivativeFlaggingFields[MAX_FLAGGING_METHODS];
EXTERN Real SecondDerivativeEpsilon;

/* Noh problem switch: Upper-Right quadrant or full domain */

EXTERN int NohProblemFullBox;

/* A boolean flag indicating if we are using coordinate comoving with the
   expansion of the universe. */

EXTERN int ComovingCoordinates;

/* A flag indicating if we are using star particles. */

EXTERN int StarParticleCreation;
EXTERN int StarParticleFeedback;
EXTERN int StarParticleRadiativeFeedback;
EXTERN int NumberOfParticleAttributes;
EXTERN int AddParticleAttributes;
EXTERN int BigStarFormation;
EXTERN int BigStarFormationDone;
EXTERN Real BigStarSeparation;
EXTERN double SimpleQ;
EXTERN Real SimpleRampTime;

/* Set this flag to allow star formation only once per root grid time
   step (at the beginning) and with a SFR proportional to the full
   root grid time step (as in Kravtsov 2004, for example). Currently
   only implemented for H2REG_STAR. */
EXTERN int StarFormationOncePerRootGridTimeStep;

/* Parameters governing certain time or redshift-dependent actions. */

EXTERN int TimeActionType[MAX_TIME_ACTIONS];
EXTERN FLOAT TimeActionTime[MAX_TIME_ACTIONS];
EXTERN FLOAT TimeActionRedshift[MAX_TIME_ACTIONS];
EXTERN Real TimeActionParameter[MAX_TIME_ACTIONS];

/* Parameters for direct unigrid dumps of entire top grid */

EXTERN char *CubeDumps[MAX_CUBE_DUMPS];

/* Parameters governing whether tracer particles are on or off. */

EXTERN int TracerParticleOn;
EXTERN int TracerParticleOutputVelocity;
EXTERN FLOAT TracerParticleCreationSpacing;
EXTERN FLOAT TracerParticleCreationLeftEdge[MAX_DIMENSION];
EXTERN FLOAT TracerParticleCreationRightEdge[MAX_DIMENSION];

/* Parameters governing Monte Carlo tracer particles (arXiv:1305.2195). */

#include "mctp/MonteCarloTracerTypes.h"
EXTERN enzo::mctp::MonteCarloTracerParameters MCTracerParams;

EXTERN int ParticleTypeInFile;
EXTERN int OutputParticleTypeGrouping;

EXTERN int ExternalBoundaryTypeIO;
EXTERN int ExternalBoundaryValueIO;
EXTERN int ExternalBoundaryField;
EXTERN int SimpleConstantBoundary;

EXTERN int StoreDomainBoundaryMassFlux;
EXTERN int BoundaryMassFluxFieldNumbers[MAX_NUMBER_OF_BARYON_FIELDS];
EXTERN Real BoundaryMassFluxContainer[MAX_NUMBER_OF_BARYON_FIELDS];
EXTERN const char *BoundaryMassFluxFilename;

EXTERN std::int64_t TaskMemory[MAX_NUMBER_OF_TASKS];
EXTERN int TaskMap[MAX_NUMBER_OF_TASKS];

EXTERN double NodeMem[MAX_NUMBER_OF_NODES];
EXTERN int NodeMap[MAX_NUMBER_OF_NODES];

/* Boolean to control reading when fields and particles get read in. */

EXTERN int LoadGridDataAtStart;

/* Storing the parameter file name for rebuilding the */
/* cpu and grid file names */
EXTERN char PrevParameterFileName[MAX_NAME_LENGTH];

/* Zhiling Lan's modified code */

#ifdef MPI_INSTRUMENTATION
EXTERN double GlobalCommunication;
EXTERN double RecvComm;
EXTERN double WaitComm;
EXTERN double timer[MAX_COUNTERS];
EXTERN int counter[MAX_COUNTERS];
EXTERN FILE *filePtr;
EXTERN char tracename[MAX_NAME_LENGTH];
EXTERN double starttime;
EXTERN double endtime;
EXTERN double Start_Wall_Time;
EXTERN double End_Wall_Time;
EXTERN double WallTime;
EXTERN int flagging_count;
EXTERN int in_count;
EXTERN int out_count;
EXTERN int moving_count;
EXTERN Real flagging_pct;
EXTERN Real moving_pct;
#endif /* MPI_INSTRUMENTATION */
EXTERN char name[MAX_NAME_LENGTH];
EXTERN FILE *tracePtr;
EXTERN int traceMPI;
#ifdef MEM_TRACE
EXTERN FILE *memtracePtr;
EXTERN int traceMEM;
EXTERN char memtracename[MAX_NAME_LENGTH];
#endif

/* New Movie Data */

EXTERN int MovieDataField[MAX_MOVIE_FIELDS];
EXTERN int MovieSkipTimestep;
EXTERN int Movie3DVolumes;
EXTERN int MovieVertexCentered;
EXTERN char *NewMovieName;
EXTERN int NewMovieDumpNumber;
EXTERN int NewMovieParticleOn;
EXTERN FLOAT *StarParticlesOnProcOnLvl_Position[128][3];
EXTERN Real *StarParticlesOnProcOnLvl_Velocity[128][3];
EXTERN Real *StarParticlesOnProcOnLvl_Mass[128];
EXTERN Real *StarParticlesOnProcOnLvl_Attr[128][MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
EXTERN int *StarParticlesOnProcOnLvl_Type[128];
EXTERN PINT *StarParticlesOnProcOnLvl_Number[128];

/* Stanford Hydro Solver variables */

/* Hydro parameters (Enzo 3.0 canonical names) */

EXTERN int Coordinate;
EXTERN int NSpecies;
EXTERN int NColor;
EXTERN Real Theta_Limiter;
EXTERN int UsePhysicalUnit;
EXTERN Real DensityFloor;
EXTERN Real TemperatureFloor;
EXTERN int DensityFloorExplicit;
EXTERN int TemperatureFloorExplicit;
EXTERN int ReconstructionMethod;
EXTERN int RiemannSolverFallback;
EXTERN int RiemannSolver;
EXTERN int ConservativeReconstruction;
EXTERN int TimeStepping;
EXTERN enzo::hp::HPRefinementParams HPParams;
EXTERN enzo::hydro::HighOrderSolverParams HighOrderParams;
EXTERN int EOSType;
EXTERN Real EOSCriticalDensity;
EXTERN Real EOSGamma;
EXTERN Real C_h;
EXTERN Real C_p;
EXTERN Real DivBDampingLength;
EXTERN Real Mu;
EXTERN int ExternalGravity;
EXTERN Real StringKick;
EXTERN int StringKickDimension;
EXTERN int UseViscosity;
EXTERN Real ViscosityCoefficient;
EXTERN int UseAmbipolarDiffusion;
EXTERN int UseResistivity;

/* Gravity parameters */

EXTERN double HaloMass;
EXTERN Real HaloConcentration;
EXTERN Real HaloRedshift;
EXTERN double HaloCentralDensity;
EXTERN double HaloVirialRadius;
EXTERN Real ExternalGravityConstant;
EXTERN Real ExternalGravityDensity;
EXTERN FLOAT ExternalGravityPosition[MAX_DIMENSION];
EXTERN double ExternalGravityRadius;

/* Poisson Clean */

EXTERN int UsePoissonDivergenceCleaning;
EXTERN int PoissonDivergenceCleaningBoundaryBuffer;
EXTERN Real PoissonDivergenceCleaningThreshold;
EXTERN Real PoissonApproximationThreshold;
EXTERN int PoissonBoundaryType;

/* Star Particle paramters */

EXTERN int ShiningParticleID;
EXTERN Real SinkMergeDistance;
EXTERN Real SinkMergeMass;
EXTERN Real TotalSinkMass;
EXTERN int StellarWindFeedback;
EXTERN Real StellarWindTurnOnMass;
EXTERN Real MSStellarWindTurnOnMass;
EXTERN int NBodyDirectSummation;

/* Turbulence simulation parameters */
EXTERN int UseDrivingField;
EXTERN Real DrivingEfficiency;

/* End of Stanford block */

/* ran1 initialization flag for star_maker5 */

EXTERN int ran1_init;

/* random number initialization flag */

EXTERN int rand_init;

/* test problem stuff */
EXTERN TestProblemDataType TestProblemData;

/* Memory Limit */

/* Staged input */

EXTERN int NumberOfPythonCalls;
EXTERN int NumberOfPythonTopGridCalls;
EXTERN int NumberOfPythonSubcycleCalls;
#ifdef USE_PYTHON
EXTERN PyObject *grid_dictionary;
EXTERN PyObject *old_grid_dictionary;
EXTERN PyObject *hierarchy_information;
EXTERN PyObject *yt_parameter_file;
EXTERN PyObject *conversion_factors;
EXTERN PyObject *my_processor;
#endif

#ifdef USE_LIBYT
#include <vector>
EXTERN char libyt_script_name[512];
EXTERN char libyt_fig_basename[512];
EXTERN int CycleSkipLibytCall;
EXTERN int CycleLastLibytCall;
EXTERN Real dtLibytCall;
EXTERN Real TimeLastLibytCall;
EXTERN void *param_libyt;
EXTERN void *param_yt;
struct LibytAllocatedBuffer {
  void *ptr;
  void (*deleter)(void *);
};
EXTERN std::vector<LibytAllocatedBuffer> libyt_generated_data;
EXTERN int libyt_field_lookup[MAX_NUMBER_OF_BARYON_FIELDS];
EXTERN int NumberOfLibytCalls;
EXTERN int NumberOfLibytTopGridCalls;
EXTERN int NumberOfLibytSubcycleCalls;
#endif

/* Multi-species rate equation flag and associated data. */

EXTERN int MetalCooling;
EXTERN char *MetalCoolingTable;
EXTERN int CIECooling;
EXTERN int H2OpticalDepthApproximation;

//   1 - Adaptive ray tracing transfer
//   0 - none
EXTERN int RadiativeTransfer;
EXTERN int RadiativeTransferHydrogenOnly;
#ifdef TRANSFER
EXTERN FLOAT PhotonTime;
EXTERN Real dtPhoton;
struct RadiationSourceEntry;
struct SuperSourceEntry;
#include "RadiativeTransferParameters.h"
EXTERN RadiationSourceEntry *GlobalRadiationSources;
EXTERN SuperSourceEntry *SourceClusteringTree;
EXTERN SuperSourceEntry *OldSourceClusteringTree;

#include "RadiativeTransferSpectrumTable.h"
EXTERN RadiativeTransferSpectrumTableType RadiativeTransferSpectrumTable;

#endif /* TRANSFER  */

EXTERN int LevelCycleCount[MAX_DEPTH_OF_HIERARCHY];
EXTERN int LevelSubCycleCount[MAX_DEPTH_OF_HIERARCHY];
EXTERN int StepsSinceRebuildHierarchy[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real dtRebuildHierarchy[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real TimeSinceRebuildHierarchy[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real dtThisLevelSoFar[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real dtThisLevel[MAX_DEPTH_OF_HIERARCHY];

/* RebuildHierarchy on this level every N cycles. */
EXTERN int RebuildHierarchyCycleSkip[MAX_DEPTH_OF_HIERARCHY];
EXTERN int ConductionDynamicRebuildHierarchy;
EXTERN int ConductionDynamicRebuildMinLevel;

/* Coupled radiative transfer, cooling, and rate solver */
EXTERN int RadiativeTransferCoupledRateSolver;

//   2 - FLD radiation transfer only (no ray-tracing at all)
//   1 - FLD radiation transfer (for optically-thin LW radiation)
//   0 - none
EXTERN int RadiativeTransferFLD;

/* Implicit problem decision flag (only 0 through 3 work for now)
      0 => do not use any implicit solver
      1 => use the gFLDProblem module for single-group coupled FLD
      2 => use the FSProb module for free-streaming FLD radiation
      3 => use the gFLDSplit module for single-group split FLD
      4 => use the MFProb, multi-frequency fully implicit module
      5 => use the MFSplit, multi-frequency split implicit module
*/
EXTERN int ImplicitProblem;

/* Star-Maker emissivity field generator and uv_param used in calculating Geoffrey's Emissivity0 baryon field */

EXTERN int StarMakerEmissivityField;
EXTERN Real uv_param;

/* Shearing Boundary Conditions */

EXTERN Real AngularVelocity;
EXTERN Real VelocityGradient;
EXTERN int ShearingBoundaryDirection;
EXTERN int ShearingVelocityDirection;
EXTERN int ShearingOtherDirection;
EXTERN int MaxVelocityIndex;
EXTERN FLOAT TopGridDx[MAX_DIMENSION];
EXTERN int
    ShearingBoxProblemType;  // 0 = advecting sphere; 1 = shearing box; 2 = vortex wave ; 3 = stratified

EXTERN Real IsothermalSoundSpeed;

/* Particle Splitter */

EXTERN int ParticleSplitterIterations;
EXTERN Real ParticleSplitterChildrenParticleSeparation;
EXTERN int ParticleSplitterRandomSeed;
EXTERN int ParticleSplitterMustRefine;
EXTERN char *ParticleSplitterMustRefineIDFile;
EXTERN int ParticleSplitterMustRefineOnly;
EXTERN Real ParticleSplitterFraction[MAX_DIMENSION][MAX_SPLIT_ITERATIONS];
EXTERN FLOAT ParticleSplitterCenter[MAX_DIMENSION];
EXTERN Real ParticleSplitterCenterRegion[MAX_DIMENSION][MAX_SPLIT_ITERATIONS];

/* Magnetic Field Resetter */

EXTERN int ResetMagneticField;
EXTERN Real ResetMagneticFieldAmplitude[MAX_DIMENSION];

/* Star Class MBH Particle IO (PARTICLE_TYPE_MBH) */

EXTERN int MBHParticleIO;
EXTERN char *MBHParticleIOFilename;
EXTERN char *MBHInsertLocationFilename;
EXTERN int OutputWhenJetsHaveNotEjected;

/* Star Class Radiation Particle IO (PARTICLE_TYPE_RAD) */
EXTERN char *RadiationSourcesFileName;
EXTERN int NumberOfRadiationParticles;
EXTERN double PhotonsPerSecond;
EXTERN int NumberOfEnergyBins;
EXTERN Real RadiationEnergyInBin[255];
EXTERN Real RadiationBinSED[255];

/* Vorticity Calculations */

EXTERN int VelAnyl;
EXTERN int BAnyl;

/* Write Out External Acceleration Field */
EXTERN int WriteExternalAccel;

/* Gas drag */
EXTERN int UseGasDrag;
EXTERN Real GasDragCoefficient;

/* Thermal conduction */

EXTERN int IsotropicConduction;                    // TRUE OR FALSE
EXTERN int AnisotropicConduction;                  // TRUE OR FALSE
EXTERN Real IsotropicConductionSpitzerFraction;    // f_Spitzer
EXTERN Real AnisotropicConductionSpitzerFraction;  // f_Spitzer
EXTERN Real ConductionCourantSafetyNumber;
EXTERN int SpeedOfLightTimeStepLimit;  // TRUE OR FALSE

/* SMBH Feedback in galaxy clusters*/
EXTERN int ClusterSMBHFeedback;              // TRUE OR FALSE
EXTERN Real ClusterSMBHJetMdot;              // JetMdot in SolarMass/yr
EXTERN Real ClusterSMBHJetRadius;            // JetRadius in cellwidth
EXTERN Real ClusterSMBHJetLaunchOffset;      //in cellwidth
EXTERN Real ClusterSMBHStartTime;            // in codeunits, usually is InitialTime of restart
EXTERN Real ClusterSMBHTramp;                // in Myr
EXTERN Real ClusterSMBHJetOpenAngleRadius;   // in cellwidth
EXTERN Real ClusterSMBHJetEdot;              // Total feedback Edot in 10^44 ergs/s
EXTERN Real ClusterSMBHKineticFraction;      // fraction of kinetic feedback (0-1)
EXTERN Real ClusterSMBHJetAngleTheta;        // from 0 to 1/2, in pi
EXTERN Real ClusterSMBHJetAnglePhi;          // from 0 to 2, in pi
EXTERN Real ClusterSMBHJetPrecessionPeriod;  //in Myr
EXTERN int ClusterSMBHCalculateGasMass;      // TRUE OR FALSE
EXTERN int ClusterSMBHFeedbackSwitch;        // TRUE OR FALSE
EXTERN Real ClusterSMBHEnoughColdGas;        // To turn jet on, in SolarMass
EXTERN Real ClusterSMBHAccretionTime;        // Used only when CalculateGasMass=2
EXTERN int ClusterSMBHJetDim;                // Jet dimension
EXTERN Real ClusterSMBHAccretionEpsilon;     // Edot=epsilon*Mdot(accreted/removed)*c^2
EXTERN Real ClusterSMBHDiskRadius;           // The size of the "disk" (actually a cube) in kpc
EXTERN Real ClusterSMBHBCG;                  // 1.0 is including BCG gravity; 0.0 makes it 0
EXTERN Real ClusterSMBHMass;                 // The mass of the SMBH in SolarMass

/* Stellar Feedback in Elliptical galaxies*/
EXTERN Real EllipticalGalaxyRe;
EXTERN Real OldStarFeedbackAlpha;
EXTERN Real SNIaFeedbackEnergy;

/* Stellar Wind from a single AGB star */
EXTERN Real StellarWindRadius;
EXTERN Real StellarWindDensity;
EXTERN Real StellarWindSpeed;
EXTERN Real StellarWindTemperature;
EXTERN FLOAT StellarWindCenterPosition[3];

EXTERN int MHDCTSlopeLimiter;
EXTERN int MHDCTDualEnergyMethod;
EXTERN int MHDCTPowellSource;
EXTERN int MHDCTUseSpecificEnergy;
EXTERN int WriteBoundary;
EXTERN int WriteAcceleration;
EXTERN int
    TracerParticlesAddToRestart;  // forces addition of tracer particles to already initialized simulations
EXTERN int MHD_ProjectThisFace[3];  //Used for determining face projection/communication needs for
                                    //face centered fields
EXTERN Real CT_AthenaDissipation;
EXTERN int MHD_WriteElectric;
EXTERN int MHD_CT_Method;
EXTERN int
    MHD_ProjectB;  // Should always be FALSE for the evoloution. May be used in initialization.
EXTERN int MHD_ProjectE;  // Should always be TRUE for the evoloution
EXTERN const char *MHDLabel[3];
EXTERN const char *MHDUnits[3];
EXTERN const char *MHDeLabel[3];
EXTERN const char *MHDeUnits[3];

EXTERN int ExtraOutputs[MAX_EXTRA_OUTPUTS];
EXTERN int CorrectParentBoundaryFlux;

/* Active particles */
class ActiveParticleType_info;
EXTERN ActiveParticleType_info *EnabledActiveParticles[MAX_ACTIVE_PARTICLE_TYPES];
EXTERN int EnabledActiveParticlesCount;
EXTERN Real ActiveParticleDensityThreshold;
EXTERN int SmartStarAccretion;
EXTERN int SmartStarFeedback;
EXTERN int SmartStarEddingtonCap;
EXTERN int SmartStarBHFeedback;
EXTERN int SmartStarBHJetFeedback;
EXTERN int SmartStarBHThermalFeedback;
EXTERN int SmartStarBHRadiativeFeedback;
EXTERN int SmartStarStellarRadiativeFeedback;
EXTERN Real SmartStarJetVelocity;
EXTERN Real SmartStarSpin;
EXTERN int SmartStarSuperEddingtonAdjustment;
EXTERN Real SmartStarSMSLifetime;

/* For EnzoTiming Behavior */
EXTERN int TimingCycleSkip;  // Frequency of timing data dumps.

/* For the galaxy simulation boundary method */
EXTERN int GalaxySimulationRPSWind;
/* GalaxySimulationRPSWind
 *   0 - OFF
 *   1 - Simple Shock w/ angle and delay
 *   2 - Lookup table of density and velocity
 */
EXTERN Real GalaxySimulationRPSWindShockSpeed;
EXTERN Real GalaxySimulationRPSWindDelay;

EXTERN Real GalaxySimulationRPSWindDensity;
EXTERN Real GalaxySimulationRPSWindTotalEnergy;
EXTERN Real GalaxySimulationRPSWindVelocity[MAX_DIMENSION];
EXTERN Real GalaxySimulationRPSWindPressure;

EXTERN Real GalaxySimulationPreWindDensity;
EXTERN Real GalaxySimulationPreWindTotalEnergy;
EXTERN Real GalaxySimulationPreWindVelocity[MAX_DIMENSION];

/* Supernova magnetic seed field */
EXTERN int UseMagneticSupernovaFeedback;
EXTERN Real MagneticSupernovaRadius;
EXTERN Real MagneticSupernovaDuration;
EXTERN Real MagneticSupernovaEnergy;

/* Rotating Pop III Stars Model */
EXTERN int PopIIIRotating;

#ifdef TRANSFER
#include "star/IndividualStarParams.h"
#endif

namespace enzo::rt {

/* Single-source query helpers for FUV (5.6 - 11.2 eV), IR (< 5.6 eV), and LW (11.2 - 13.6 eV)
   ray-traced vs. optically-thin 1/r^2 Barnes-Hut LET transport modes. Photon transport in
   Moray and DistributedSourceLET depends strictly on photon energy band and these active
   transport flags rather than on which star or active-particle model emitted the photons. */
inline bool IsFUVPhotoelectricHeatingEnabled() noexcept {
#ifdef TRANSFER
  return enzo::star::GlobalIndividualStarParams().fuv_heating != 0;
#else
  return false;
#endif
}

/* Returns true when FUV (5.6 - 11.2 eV) is transported by Moray rays rather than
   the optically-thin 1/r^2 path; always false when TRANSFER is disabled. */
inline bool IsRayTracedFUVActive() noexcept {
#ifdef TRANSFER
  const auto &p = enzo::star::GlobalIndividualStarParams();
  return (RadiativeTransfer != FALSE) && (p.fuv_heating != 0) && (p.rt_optically_thin_fuv == 0);
#else
  return false;
#endif
}

/* Returns true when FUV heating uses the optically-thin 1/r^2 solver (either
   without Moray or with rt_optically_thin_fuv enabled); false without TRANSFER. */
inline bool IsOpticallyThinFUVActive() noexcept {
#ifdef TRANSFER
  const auto &p = enzo::star::GlobalIndividualStarParams();
  return (p.fuv_heating != 0) && (RadiativeTransfer == FALSE || p.rt_optically_thin_fuv != 0);
#else
  return false;
#endif
}

/* Returns true when RadiativeTransfer is active and IR (< 5.6 eV) is ray-traced:
   whenever rt_optically_thin_ir == 0, or (with ir_radiation == 0 and
   rt_optically_thin_ir != 0) when RadiativeTransferOpticallyThinH2 == FALSE. */
inline bool IsRayTracedIRActive() noexcept {
#ifdef TRANSFER
  if (RadiativeTransfer == FALSE) {
    return false;
  }
  const auto &p = enzo::star::GlobalIndividualStarParams();
  if (p.ir_radiation != 0 || p.rt_optically_thin_ir == 0) {
    return p.rt_optically_thin_ir == 0;
  }
  return RadiativeTransferOpticallyThinH2 == FALSE;
#else
  return false;
#endif
}

/* Returns true when IR radiation uses the optically-thin 1/r^2 path (either
   without Moray or with rt_optically_thin_ir enabled); false without TRANSFER. */
inline bool IsOpticallyThinIRActive() noexcept {
#ifdef TRANSFER
  const auto &p = enzo::star::GlobalIndividualStarParams();
  return (p.ir_radiation != 0) && (RadiativeTransfer == FALSE || p.rt_optically_thin_ir != 0);
#else
  return false;
#endif
}

/* Returns true when LW (11.2 - 13.6 eV) is treated optically thin, either with
   Moray (RadiativeTransferOpticallyThinH2) or standalone (lw_radiation != 0). */
inline bool IsOpticallyThinLWActive() noexcept {
#ifdef TRANSFER
  const auto &p = enzo::star::GlobalIndividualStarParams();
  return (RadiativeTransfer != FALSE && RadiativeTransferOpticallyThinH2 != FALSE) ||
         (RadiativeTransfer == FALSE && p.lw_radiation != 0);
#else
  return false;
#endif
}

/* Returns true when neither Moray nor FLD runs, yet optically-thin 1/r^2 transport
   is still required for FUV heating or for LW/IR with MultiSpecies > 1 chemistry. */
inline bool IsStandaloneOpticallyThinActive() noexcept {
#ifdef TRANSFER
  const auto &p = enzo::star::GlobalIndividualStarParams();
  return (RadiativeTransfer == FALSE) && (RadiativeTransferFLD == FALSE) &&
         ((p.fuv_heating != 0) ||
          ((p.lw_radiation != 0 || p.ir_radiation != 0) && MultiSpecies > 1));
#else
  return false;
#endif
}

/* Packs the active RT/optically-thin transport flags, pop3_radiation_model (bits
   7-9), and blackbody_only (bit 10) into a 64-bit signature for cache invalidation
   across transport-mode changes; returns 0 when TRANSFER is disabled. */
inline std::uint64_t OpticallyThinTransportModeSignature() noexcept {
#ifdef TRANSFER
  const auto &p = enzo::star::GlobalIndividualStarParams();
  return (static_cast<std::uint64_t>(RadiativeTransfer != 0) << 0) |
         (static_cast<std::uint64_t>(RadiativeTransferOpticallyThinH2 != 0) << 1) |
         (static_cast<std::uint64_t>(p.lw_radiation != 0) << 2) |
         (static_cast<std::uint64_t>(p.fuv_heating != 0) << 3) |
         (static_cast<std::uint64_t>(p.ir_radiation != 0) << 4) |
         (static_cast<std::uint64_t>(p.rt_optically_thin_fuv != 0) << 5) |
         (static_cast<std::uint64_t>(p.rt_optically_thin_ir != 0) << 6) |
         (static_cast<std::uint64_t>(p.pop3_radiation_model & 0x7) << 7) |
         (static_cast<std::uint64_t>(p.blackbody_only != 0) << 10);
#else
  return 0;
#endif
}

/* Returns true when the H- photodetachment rate field (kphHM / HM_kph) is
   actually populated by radiative transfer or optically-thin FUV / IR
   radiation. With optically thin H2 enabled (RadiativeTransferOpticallyThinH2 == TRUE),
   Moray skips ray-tracing E <= 13.6 eV bands unless IR rays are active, while
   ProblemType == 50, active-particle sources, and optically thin FUV / IR
   accumulate 1/r^2 H- and H2+ photoreaction rates. */
inline bool NeedsHMRadiationField() noexcept {
#ifdef TRANSFER
  if (MultiSpecies <= 1 || RadiativeTransferFLD)
    return false;
  if (!RadiativeTransfer) {
    return IsOpticallyThinFUVActive() || IsOpticallyThinIRActive();
  }
  return (RadiativeTransferOpticallyThinH2 == FALSE) || (ProblemType == 50) ||
         (EnabledActiveParticlesCount > 0) || IsOpticallyThinFUVActive() ||
         IsOpticallyThinIRActive() || IsRayTracedIRActive();
#else
  return false;
#endif
}

/* Returns true when the H2+ photodissociation rate field (kdissH2II / H2II_kdiss)
   is actively tracked by radiative transfer. */
inline bool NeedsH2IIRadiationField() noexcept {
#ifdef TRANSFER
  return NeedsHMRadiationField() && (RadiativeTransferH2IIDiss == TRUE);
#else
  return false;
#endif
}

/* Computes the exact list and count of radiative-transfer / star-feedback baryon
   fields that RadiativeTransferInitialize will append to grids lacking them.
   Defined in RadiativeTransferInitialize.C (single source of truth). */
#ifdef TRANSFER
int ComputePendingRestartFields(const int *existing_types, int num_existing,
                                int *out_types = nullptr) noexcept;
#else
/* No-TRANSFER stub: fills out_types (if non-null) with FieldUndefined and reports
   zero pending radiative-transfer restart fields. */
inline int ComputePendingRestartFields(const int *, int, int *out_types = nullptr) noexcept {
  if (out_types != nullptr) {
    for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
      out_types[i] = FieldUndefined;
    }
  }
  return 0;
}
#endif

}  // namespace enzo::rt

#endif
