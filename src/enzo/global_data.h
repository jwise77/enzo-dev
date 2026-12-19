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

/* Load Balancing.  Currently only memory count method implemented
                          0 = off
                          1 = Equalize processor memory count
                         2 = Load balance only on a node
*/
EXTERN Eint NumberOfGhostZones;
EXTERN Eint LoadBalancing;
EXTERN Eint LoadBalancingCycleSkip;
EXTERN Eint ResetLoadBalancing;
EXTERN Eint CoresPerNode;
EXTERN Eint PreviousMaxTask;
EXTERN Eint LoadBalancingMinLevel;
EXTERN Eint LoadBalancingMaxLevel;
EXTERN Eint HybridParallelRootGridSplit;

/* FileDirectedOutput checks for file existence: 
   stopNow (writes, stops),   outputNow, subgridcycleCount */
EXTERN Eint FileDirectedOutput;

/* These two flags determine the format of the hierarchy file for
   input and output:

   HierarchyFileInputFormat  = 0 -- HDF5 (default)
   HierarchyFileInputFormat  = 1 -- ASCII

   HierarchyFileOutputFormat = 0 -- HDF5 (default)
   HierarchyFileOutputFormat = 1 -- ASCII
   HierarchyFileOutputFormat = 2 -- both HDF5 and ASCII
*/
EXTERN Eint HierarchyFileInputFormat;
EXTERN Eint HierarchyFileOutputFormat;

/* LevelLookupTable is read in from the HDF5 hierarchy file. Its
   purpose is to allow one to quickly determine while level an input
   grid is on from its grid ID. This is needed to access the
   corresponding hierarchy dataset. The array is only valid during the
   reading of the HDF5 hierarchy file (i.e. in ReadAllData and
   below). */
EXTERN Eint *LevelLookupTable;
/* This is useful for loops over all grids. */
EXTERN Eint TotalNumberOfGrids;

/* debugging, extraction flags */

EXTERN Eint debug;
EXTERN Eint debug1;
EXTERN Eint debug2;
EXTERN Eint extract;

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
EXTERN Eint CheckpointRestart;
EXTERN Eint WriteGhostZones;
EXTERN Eint ReadGhostZones;
EXTERN Eint ProblemType;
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

EXTERN Eint PressureFree;

/* FDM: Flag indicating if fuzzy dark matter is turned on, using quantum pressure */

EXTERN Eint QuantumPressure;

/* FDM: Parameter for FDM Mass, in unit of 1e-22 eV */

EXTERN Real FDMMass;

/* FDM: Whether Adding Absorbing Boundary in FDMCollapse */

EXTERN Eint FDMCollapseAbsorbingBoundary;

/* Factor to refine by */

EXTERN Eint RefineBy;

/* Maximum refinement level (0 = topgrid). */

EXTERN Eint MaximumRefinementLevel;
EXTERN Eint MaximumGravityRefinementLevel;
EXTERN Eint MaximumParticleRefinementLevel;
EXTERN Eint FastSiblingLocatorEntireDomain;

/* Cell Flagging method:  0 = None
                          1 = FlagCellsToBeRefinedBySlope
			  2 = FlagCellsToBeRefinedByMass (baryon only)
			  3 = FlagCellsToBeRefinedByShocks
			  4 = FlagCellsToBeRefinedByMass (particles only)
	     (disabled)	  5 = FlagCellsToBeRefinedByOverdensity (baryon only)
			  6 = FlagCellsToBeRefinedByJeansLength
                          7 = FlagCellsToBeRefinedByCoolingTime
                          8 = FlagCellsToBeRefinedByMustRefineParticles
                          9 = FlagCellsToBeRefinedByShear
			 11 = FlagCellsToBeRefinedByResistiveLength
                         12 = FlagCellsToBeRefinedByMustRefineRegion
			 13 = FlagCellsToBeRefinedByMetallicity
       15 = FlagCellsToBeRefinedBySecondDerivative
 */

EXTERN Eint CellFlaggingMethod[MAX_FLAGGING_METHODS];

/* left and right boundaries of the 'must refine region'
   for CellFlaggingMethod = 10 */

EXTERN FLOAT MustRefineRegionLeftEdge[MAX_DIMENSION];   // left edge
EXTERN FLOAT MustRefineRegionRightEdge[MAX_DIMENSION];  // right edge

/* left and right boundaries of the 'avoid refine region'
   for CellFlaggingMethod = 101 */

EXTERN Eint AvoidRefineRegionLevel[MAX_STATIC_REGIONS];
EXTERN FLOAT AvoidRefineRegionLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT AvoidRefineRegionRightEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];

/* specifies the level to which FlagCellsToBeRefinedByMustRefineRegion
   will refine up to (does not prevent refinement to higher levels) */

EXTERN Eint MustRefineRegionMinRefinementLevel;

/* specifies the level to which FlagGridCellsToBeRefinedByMetallicity
   will refine up to (does not prevent refinement to higher levels) */
EXTERN Eint MetallicityRefinementMinLevel;

/* threshold metallicity and density for FlagGridCellsToBeRefinedByMetallicity */
EXTERN Real MetallicityRefinementMinMetallicity;
EXTERN Real MetallicityRefinementMinDensity;

/* Velocity to limit timesteps */

EXTERN Real TimestepSafetyVelocity;

/* Flag indicating if the flux correction should be applied. */

EXTERN Eint FluxCorrection;

/* Cooling time timestep limit. */

EXTERN Eint UseCoolingTimestep;
EXTERN Real CoolingTimestepSafetyFactor;

/* This specifies the interpolation method (see typedefs.h). */

EXTERN interpolation_type InterpolationMethod;
EXTERN Eint ConservativeInterpolation;

/* This is the minimum efficiency of combined grid needs to achieve in
   order to be considered better than the two grids from which it formed. */

EXTERN Real MinimumEfficiency;

/* This flag will automatically adjust MinimumSubgridEdge and
   MaximumSubgridSize.  It will select MaximumSubgridSize from
   OptimalSubgridPerProcessor. */

EXTERN Eint SubgridSizeAutoAdjust;
EXTERN Eint OptimalSubgridsPerProcessor;

/* This is the minimum allowable edge size for a new subgrid (>=4) */

EXTERN Eint MinimumSubgridEdge;

/* This is the maximum allowable size for a new subgrid (>=2000) */

EXTERN Eint MaximumSubgridSize;

/* This is the maximum allowed ratio for a new subgrid */

EXTERN Real CriticalGridRatio;

/* The number of zones that will be refined around each flagged zone. */

EXTERN Eint NumberOfBufferZones;

/* The left and right boundaries of the entire computational domain. */

EXTERN FLOAT DomainLeftEdge[MAX_DIMENSION];
EXTERN FLOAT DomainRightEdge[MAX_DIMENSION];

/* Domain external boundary conditions (synced from TopGridData for Grid helpers). */

EXTERN boundary_type DomainLeftBoundaryCondition[MAX_DIMENSION];
EXTERN boundary_type DomainRightBoundaryCondition[MAX_DIMENSION];

inline void SyncDomainBoundaryConditions(const boundary_type left_bc[],
                                         const boundary_type right_bc[]) noexcept {
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftBoundaryCondition[d] = left_bc[d];
    DomainRightBoundaryCondition[d] = right_bc[d];
  }
}

inline bool IsDomainPeriodicAxis(Eint dim) noexcept {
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
EXTERN Eint RefineRegionAutoAdjust;

EXTERN Eint MultiRefineRegion;
EXTERN FLOAT MultiRefineRegionLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT MultiRefineRegionRightEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN Eint MultiRefineRegionGeometry[MAX_STATIC_REGIONS];
EXTERN FLOAT MultiRefineRegionCenter[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT MultiRefineRegionOrientation[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT MultiRefineRegionRadius[MAX_STATIC_REGIONS];
EXTERN FLOAT MultiRefineRegionWidth[MAX_STATIC_REGIONS];
EXTERN Eint MultiRefineRegionMaximumLevel[MAX_STATIC_REGIONS];
EXTERN Eint MultiRefineRegionMinimumLevel[MAX_STATIC_REGIONS];
EXTERN Eint MultiRefineRegionMaximumOuterLevel;
EXTERN Eint MultiRefineRegionMinimumOuterLevel;
EXTERN FLOAT MultiRefineRegionStaggeredRefinement[MAX_STATIC_REGIONS];

/* Uniform gravity: on/off flag, direction, and strength. */

EXTERN Eint UniformGravity;
EXTERN Eint UniformGravityDirection;
EXTERN Real UniformGravityConstant;

/* point source gravity: on/off flag position, and strength. */

EXTERN Eint PointSourceGravity;
EXTERN FLOAT PointSourceGravityPosition[MAX_DIMENSION];
EXTERN Real PointSourceGravityConstant;
EXTERN Real PointSourceGravityCoreRadius;

/* disk gravity */
EXTERN Eint DiskGravity;
EXTERN FLOAT DiskGravityPosition[MAX_DIMENSION];
EXTERN FLOAT DiskGravityAngularMomentum[MAX_DIMENSION];
EXTERN double DiskGravityStellarDiskMass;
EXTERN double DiskGravityStellarDiskScaleHeightR;
EXTERN double DiskGravityStellarDiskScaleHeightz;
EXTERN double DiskGravityStellarBulgeMass;
EXTERN double DiskGravityStellarBulgeR;
EXTERN Eint DiskGravityDarkMatterUseNFW;
EXTERN double DiskGravityDarkMatterMass;
EXTERN double DiskGravityDarkMatterConcentration;
EXTERN Eint DiskGravityDarkMatterUseB95;
EXTERN double DiskGravityDarkMatterR;
EXTERN double DiskGravityDarkMatterDensity;

/* SelfGravity (TRUE or FALSE) */

EXTERN Eint SelfGravity;
EXTERN Eint SelfGravityGasOff;
EXTERN Eint AccretionKernal;

/* CopyGravPotential (TRUE or FALSE) */

EXTERN Eint CopyGravPotential;

/* Number of iterations to solve the potential */

EXTERN Eint PotentialIterations;

/* Flag indicating whether or not to use the baryon self-gravity approximation
   (subgrid cells influence are approximated by their projection to the
   current grid). */

EXTERN Eint BaryonSelfGravityApproximation;

/* Coefficient in front of source term in Poisson's equations.
   (i.e. Del^phi = GravitationConstant * density, usually 4*Pi*G). */

EXTERN Real GravitationalConstant;

/* Flag to indicate if gravitational potential field should be computed
   and stored. */

EXTERN Eint ComputePotential;

/* Flag to indicate output for gravitational potential field. */

EXTERN Eint WritePotential;

/* Parameter to control how particles in a subgrid are deposited in
   the target grid.  Options are: 
     CIC_DEPOSIT - cloud in cell using cloud size equal to target grid size
     CIC_DEPOSIT_SMALL - CIC using cloud size equal to source grid size
     NGP_DEPOSIT - nearest grid point */

EXTERN Eint ParticleSubgridDepositMode;

/* Dual energy formalism (TRUE or FALSE). */

EXTERN Eint DualEnergyFormalism;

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

EXTERN Eint RadiativeCooling;
EXTERN CoolDataType CoolData;
EXTERN Eint RadiativeCoolingModel;
EXTERN Eint use_grackle;

/* Cloudy cooling parameters and data. */

EXTERN CloudyCoolingDataType CloudyCoolingData;

/* Table of equilibrium chem values for initialization */

EXTERN EquilibriumTableType EquilibriumTable;

/* Gadget Equilibrium cooling on/off flag */

EXTERN Eint GadgetEquilibriumCooling;

/* Random Forcing on/off flag and associated data. */  //AK

EXTERN Eint RandomForcing;
EXTERN FLOAT RandomForcingEdot;
EXTERN FLOAT RandomForcingMachNumber;  //#####
EXTERN fpos_t BaryonFileNamePosition;

/* StochasticForcing variables */

EXTERN forcing_type DrivenFlowProfile;
EXTERN Eint DrivenFlowAlpha[MAX_DIMENSION];
EXTERN Eint DrivenFlowSeed;
EXTERN Real DrivenFlowWeight;
EXTERN Real DrivenFlowBandWidth[MAX_DIMENSION];
EXTERN Real DrivenFlowAutoCorrl[MAX_DIMENSION];
EXTERN Real DrivenFlowVelocity[MAX_DIMENSION];
EXTERN Real DrivenFlowDomainLength[MAX_DIMENSION];

/* Subgrid-scale model variables */
EXTERN Eint UseSGSModel;
EXTERN Eint SGSFilterStencil;
EXTERN Eint SGSNeedJacobians;
EXTERN Eint SGSNeedMixedFilteredQuantities;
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

EXTERN Eint MultiSpecies;
EXTERN Eint NoMultiSpeciesButColors;
EXTERN Eint ThreeBodyRate;
EXTERN RateDataType RateData;
EXTERN Eint H2FormationOnDust;
EXTERN Eint MixSpeciesAndColors;

/* Glover chemistry/cooling network flags */
EXTERN Eint GloverChemistryModel;  // 0 is off, on is 1-7, excluding 6

/* Multi-element metallicity field flag and count. */

EXTERN Eint MultiMetals;

/* Cosmic Ray Model
 * 0: Off - default
 * 1: On, (two fluid model)
 */
EXTERN Eint CRModel;

/* Cosmic Ray Diffusion
 * 0: Off - default
 * 1: On, CRkappa is constant across grid
 * 2: On, anisotropic diffusion with constant CRkappa
 */
EXTERN Eint CRDiffusion;

/* Cosmic Ray Feedback
 *    0.0 -- No CR feedback
 *    1.0 -- All feedback into CR field
 */
EXTERN Real CRFeedback;

EXTERN Eint CRHeating;    // 0 is off, 1 is on
EXTERN Eint CRStreaming;  // 0 is off, 1 is on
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
EXTERN Eint ShockMethod;
EXTERN Real ShockTemperatureFloor;
EXTERN Eint StorePreShockFields;
EXTERN Eint FindShocksOnlyOnOutput;

/* Type of radiation field. 
   0 - none,                    1 - Haardt & Madau alpha=-1.5
   2 - H&M alpha = -1.8       
   10 - homogenous internal radiation field (a la Renyue's work) */

EXTERN Eint RadiationFieldType;
EXTERN Eint AdjustUVBackground;
EXTERN Eint AdjustUVBackgroundHighRedshift;
EXTERN Real SetUVBAmplitude;
EXTERN Real SetHeIIHeatingScale;
EXTERN RadiationFieldDataType RadiationData;
EXTERN Eint RadiationFieldLevelRecompute;
EXTERN Eint RadiationXRaySecondaryIon;
EXTERN Eint RadiationXRayComptonHeating;
EXTERN Eint TabulatedLWBackground;
EXTERN Real RadiationFieldRedshift;

/* Photoelectric cooling turn on/off */

EXTERN Eint PhotoelectricHeating;
EXTERN Real PhotoelectricHeatingRate;

/* Output cooling time with grid data. */

EXTERN Eint OutputCoolingTime;

/* Output temperature with grid data. */

EXTERN Eint OutputTemperature;

/* Output dust temperature with grid data. */

EXTERN Eint OutputDustTemperature;

/* Output smoothed dark matter fields. */

EXTERN Eint OutputSmoothedDarkMatter;
EXTERN Eint SmoothedDarkMatterNeighbors;

/* Output gridded star particle fields. */

EXTERN Eint OutputGriddedStarParticle;

/* ZEUS Hydro artificial viscosity parameters (C1, C2 of Stone & Norman). */

EXTERN Real ZEUSLinearArtificialViscosity;
EXTERN Real ZEUSQuadraticArtificialViscosity;

/* Parameters for MinimumPressureSupport. */

EXTERN Eint UseMinimumPressureSupport;
EXTERN Real MinimumPressureSupportParameter;

/* Parameters for statically refined regions. */
EXTERN FLOAT StaticRefineRegionLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN FLOAT StaticRefineRegionRightEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
EXTERN Eint StaticRefineRegionLevel[MAX_STATIC_REGIONS];

/* Evolving refinement region. */
EXTERN char *RefineRegionFile;
EXTERN Eint RefineRegionTimeType;  // 0=time 1=redshift
EXTERN Eint EvolveRefineRegionNtimes;
EXTERN FLOAT EvolveRefineRegionTime[MAX_REFINE_REGIONS];          // time bins
EXTERN FLOAT EvolveRefineRegionLeftEdge[MAX_REFINE_REGIONS][3];   // left corners
EXTERN FLOAT EvolveRefineRegionRightEdge[MAX_REFINE_REGIONS][3];  // right corners

/* Evolving MustRefine region. */
EXTERN char *MustRefineRegionFile;
EXTERN Eint MustRefineRegionTimeType;  // 0=time 1=redshift
EXTERN Eint EvolveMustRefineRegionNtimes;
EXTERN FLOAT EvolveMustRefineRegionTime[MAX_REFINE_REGIONS];          // time bins
EXTERN FLOAT EvolveMustRefineRegionLeftEdge[MAX_REFINE_REGIONS][3];   // left corners
EXTERN FLOAT EvolveMustRefineRegionRightEdge[MAX_REFINE_REGIONS][3];  // right corners
EXTERN Eint EvolveMustRefineRegionMinLevel[MAX_REFINE_REGIONS];       // minimum allowable level

/* Cooling refinement region. */

// user parameters for cooling refinement region
EXTERN Eint UseCoolingRefineRegion;
EXTERN Eint EvolveCoolingRefineRegion;
EXTERN FLOAT CoolingRefineRegionLeftEdge[MAX_DIMENSION];   // left edge
EXTERN FLOAT CoolingRefineRegionRightEdge[MAX_DIMENSION];  // right edge
EXTERN char *CoolingRefineRegionFile;
EXTERN Eint CoolingRefineRegionTimeType;  // 0=time 1=redshift

// internal parameters for cooling refinement region
EXTERN Eint EvolveCoolingRefineRegionNtimes;
EXTERN FLOAT EvolveCoolingRefineRegionTime[MAX_REFINE_REGIONS];          // time bins
EXTERN FLOAT EvolveCoolingRefineRegionLeftEdge[MAX_REFINE_REGIONS][3];   // left corners
EXTERN FLOAT EvolveCoolingRefineRegionRightEdge[MAX_REFINE_REGIONS][3];  // right corners

/* Processor identifier for this thread/processor */

EXTERN Eint MyProcessorNumber;
EXTERN Eint NumberOfProcessors;
EXTERN Eint NumberOfCores;
EXTERN Real CommunicationTime;

/* Parameter to indicate if top grid should do parallel IO
   (currently only works for ProblemType == 30). */

EXTERN Eint ParallelRootGridIO;
EXTERN Eint ParallelParticleIO;
EXTERN Eint Unigrid;
EXTERN Eint CubeDumpEnabled;
EXTERN Eint PartitionNestedGrids;
EXTERN Eint StaticPartitionNestedGrids;
EXTERN Eint ExtractFieldsOnly;
EXTERN Eint First_Pass;
EXTERN Eint UnigridTranspose;
EXTERN Eint NumberOfRootGridTilesPerDimensionPerProcessor;
EXTERN Eint CosmologySimulationNumberOfInitialGrids;
EXTERN Eint UserDefinedRootGridLayout[3];

/* Parameters that control density dex output */

EXTERN Eint OutputOnDensity;
EXTERN Real StartDensityOutputs;
EXTERN Real CurrentDensityOutput;
EXTERN Real CurrentMaximumDensity;
EXTERN Real IncrementDensityOutput;
EXTERN Real StopFirstTimeAtDensity;
EXTERN Real StopFirstTimeAtMetalEnrichedDensity;
EXTERN Real CurrentMaximumMetalEnrichedDensity;
EXTERN Real EnrichedMetalFraction;

/* Parameter(s) for embedded python execution */
EXTERN Eint PythonTopGridSkip;
EXTERN Eint PythonSubcycleSkip;
EXTERN Eint PythonReloadScript;

/* Parameters to control inline halo finding */

EXTERN Eint InlineHaloFinder;
EXTERN Eint HaloFinderSubfind;
EXTERN Eint HaloFinderOutputParticleList;
EXTERN Eint HaloFinderMinimumSize;
EXTERN Eint HaloFinderCycleSkip;
EXTERN Eint HaloFinderRunAfterOutput;
EXTERN Real HaloFinderLinkingLength;
EXTERN Real HaloFinderTimestep;
EXTERN FLOAT HaloFinderLastTime;

/************************************************/
/* Global data for specific problems or methods */
/************************************************/

/* For CellFlaggingMethod = 1,
   The minimum relative slope (da/dx over a) required for refinement. */

EXTERN Real MinimumSlopeForRefinement[MAX_FLAGGING_METHODS];
EXTERN Eint SlopeFlaggingFields[MAX_FLAGGING_METHODS];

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

EXTERN Eint MustRefineParticlesRefineToLevel;

/* For CellFlaggingMethod = 8,
   The physical length (in pc) to which the must refine particles apply 
   The above parameter will be automatically adjusted to match this length */

EXTERN Eint MustRefineParticlesRefineToLevelAutoAdjust;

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
EXTERN Eint MustRefineParticlesCreateParticles;

/* For CellFlaggingMethod = 9,   
   The minimum shear (roughly, dv accross two zones) required for 
   refinement.    */

EXTERN Real MinimumShearForRefinement;

/* For CellFlaggingMethod = 9,   
   Whether to use the old method for calculating shear refinement.    */

EXTERN Eint OldShearMethod;

/* For CellFlaggingMethod = 11,
   The number of cells by which the Resistive length abs(B)/abs(curl(B)) 
   should be resolved. */

EXTERN Real RefineByResistiveLengthSafetyFactor;

/* For CellFlaggingMethod = 14,   
   Minimum mach number required for refinement.    */

EXTERN Real ShockwaveRefinementMinMach;
EXTERN Real ShockwaveRefinementMinVelocity;
EXTERN Eint ShockwaveRefinementMaxLevel;

/* For CellFlaggingMethod = 15,   
   Minimum second derivative required for refinement.    */
EXTERN Real MinimumSecondDerivativeForRefinement[MAX_FLAGGING_METHODS];
EXTERN Eint SecondDerivativeFlaggingFields[MAX_FLAGGING_METHODS];
EXTERN Real SecondDerivativeEpsilon;

/* Noh problem switch: Upper-Right quadrant or full domain */

EXTERN Eint NohProblemFullBox;

/* A boolean flag indicating if we are using coordinate comoving with the
   expansion of the universe. */

EXTERN Eint ComovingCoordinates;

/* A flag indicating if we are using star particles. */

EXTERN Eint StarParticleCreation;
EXTERN Eint StarParticleFeedback;
EXTERN Eint StarParticleRadiativeFeedback;
EXTERN Eint NumberOfParticleAttributes;
EXTERN Eint AddParticleAttributes;
EXTERN Eint BigStarFormation;
EXTERN Eint BigStarFormationDone;
EXTERN Real BigStarSeparation;
EXTERN double SimpleQ;
EXTERN Real SimpleRampTime;

/* Set this flag to allow star formation only once per root grid time
   step (at the beginning) and with a SFR proportional to the full
   root grid time step (as in Kravtsov 2004, for example). Currently
   only implemented for H2REG_STAR. */
EXTERN Eint StarFormationOncePerRootGridTimeStep;

/* Parameters governing certain time or redshift-dependent actions. */

EXTERN Eint TimeActionType[MAX_TIME_ACTIONS];
EXTERN FLOAT TimeActionTime[MAX_TIME_ACTIONS];
EXTERN FLOAT TimeActionRedshift[MAX_TIME_ACTIONS];
EXTERN Real TimeActionParameter[MAX_TIME_ACTIONS];

/* Parameters for direct unigrid dumps of entire top grid */

EXTERN char *CubeDumps[MAX_CUBE_DUMPS];

/* Parameters governing whether tracer particles are on or off. */

EXTERN Eint TracerParticleOn;
EXTERN Eint TracerParticleOutputVelocity;
EXTERN FLOAT TracerParticleCreationSpacing;
EXTERN FLOAT TracerParticleCreationLeftEdge[MAX_DIMENSION];
EXTERN FLOAT TracerParticleCreationRightEdge[MAX_DIMENSION];

EXTERN Eint ParticleTypeInFile;
EXTERN Eint OutputParticleTypeGrouping;

EXTERN Eint ExternalBoundaryIO;
EXTERN Eint ExternalBoundaryTypeIO;
EXTERN Eint ExternalBoundaryValueIO;
EXTERN Eint ExternalBoundaryField;
EXTERN Eint SimpleConstantBoundary;

EXTERN Eint StoreDomainBoundaryMassFlux;
EXTERN Eint BoundaryMassFluxFieldNumbers[MAX_NUMBER_OF_BARYON_FIELDS];
EXTERN Real BoundaryMassFluxContainer[MAX_NUMBER_OF_BARYON_FIELDS];
EXTERN const char *BoundaryMassFluxFilename;

EXTERN std::int64_t TaskMemory[MAX_NUMBER_OF_TASKS];
EXTERN Eint TaskMap[MAX_NUMBER_OF_TASKS];

EXTERN double NodeMem[MAX_NUMBER_OF_NODES];
EXTERN Eint NodeMap[MAX_NUMBER_OF_NODES];

/* Boolean to control reading when fields and particles get read in. */

EXTERN Eint LoadGridDataAtStart;

/* Storing the parameter file name for rebuilding the */
/* cpu and grid file names */
EXTERN char PrevParameterFileName[MAX_NAME_LENGTH];

/* MetaData identifier string */
EXTERN char *MetaDataIdentifier;

/* Zhiling Lan's modified code */

#ifdef MPI_INSTRUMENTATION
EXTERN double GlobalCommunication;
EXTERN double RecvComm;
EXTERN double WaitComm;
EXTERN double timer[MAX_COUNTERS];
EXTERN Eint counter[MAX_COUNTERS];
EXTERN FILE *filePtr;
EXTERN char tracename[MAX_NAME_LENGTH];
EXTERN double starttime;
EXTERN double endtime;
EXTERN double Start_Wall_Time;
EXTERN double End_Wall_Time;
EXTERN double WallTime;
EXTERN Eint flagging_count;
EXTERN Eint in_count;
EXTERN Eint out_count;
EXTERN Eint moving_count;
EXTERN Real flagging_pct;
EXTERN Real moving_pct;
#endif /* MPI_INSTRUMENTATION */
EXTERN char name[MAX_NAME_LENGTH];
EXTERN FILE *tracePtr;
EXTERN Eint traceMPI;
#ifdef MEM_TRACE
EXTERN FILE *memtracePtr;
EXTERN Eint traceMEM;
EXTERN char memtracename[MAX_NAME_LENGTH];
#endif

/* New Movie Data */

EXTERN Eint MovieDataField[MAX_MOVIE_FIELDS];
EXTERN Eint MovieSkipTimestep;
EXTERN Eint Movie3DVolumes;
EXTERN Eint MovieVertexCentered;
EXTERN char *NewMovieName;
EXTERN Eint NewMovieDumpNumber;
EXTERN Eint NewMovieParticleOn;
EXTERN FLOAT *StarParticlesOnProcOnLvl_Position[128][3];
EXTERN Real *StarParticlesOnProcOnLvl_Velocity[128][3];
EXTERN Real *StarParticlesOnProcOnLvl_Mass[128];
EXTERN Real *StarParticlesOnProcOnLvl_Attr[128][MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
EXTERN Eint *StarParticlesOnProcOnLvl_Type[128];
EXTERN PINT *StarParticlesOnProcOnLvl_Number[128];

/* Stanford Hydro Solver variables */

/* Hydro parameters */

EXTERN Eint UseHydro;
EXTERN Eint Coordinate;
EXTERN Eint NSpecies;
EXTERN Eint NColor;
EXTERN Real Theta_Limiter;
EXTERN Eint UsePhysicalUnit;
EXTERN Eint iden;
EXTERN Eint ietot;
EXTERN Eint ivx;
EXTERN Eint ivy;
EXTERN Eint ivz;
EXTERN Eint iBx;
EXTERN Eint iBy;
EXTERN Eint iBz;
EXTERN Eint iPhi;
EXTERN Eint ieint;
EXTERN Eint iD;
EXTERN Eint iEtot;
EXTERN Eint iS1;
EXTERN Eint iS2;
EXTERN Eint iS3;
EXTERN Eint iEint;
EXTERN Eint iCR;
EXTERN Real SmallRho;
EXTERN Real SmallP;
EXTERN Real SmallEint;
EXTERN Real SmallT;
EXTERN Real MaximumAlvenSpeed;
EXTERN Eint NEQ_HYDRO;
EXTERN Eint NEQ_MHD;
EXTERN Eint ReconstructionMethod;
EXTERN Eint PositiveReconstruction;
EXTERN Eint RiemannSolverFallback;
EXTERN Eint RiemannSolver;
EXTERN Eint ConservativeReconstruction;
EXTERN Eint EOSType;
EXTERN Real EOSSoundSpeed;
EXTERN Real EOSCriticalDensity;
EXTERN Real EOSGamma;
EXTERN Real C_h;
EXTERN Real C_p;
EXTERN Real DivBDampingLength;
EXTERN Eint UseConstantAcceleration;
EXTERN Real ConstantAcceleration[3];
EXTERN Real Mu;
EXTERN Eint ExternalGravity;
EXTERN Real StringKick;
EXTERN Eint StringKickDimension;
EXTERN Eint UseFloor;
EXTERN Eint UseViscosity;
EXTERN Real ViscosityCoefficient;
EXTERN Eint UseAmbipolarDiffusion;
EXTERN Eint UseResistivity;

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
EXTERN FLOAT ExternalGravityOrientation[MAX_DIMENSION];

/* Poisson Clean */

EXTERN Eint UsePoissonDivergenceCleaning;
EXTERN Eint PoissonDivergenceCleaningBoundaryBuffer;
EXTERN Real PoissonDivergenceCleaningThreshold;
EXTERN Real PoissonApproximationThreshold;
EXTERN Eint PoissonBoundaryType;

/* Star Particle paramters */

EXTERN Eint ShiningParticleID;
EXTERN Real SinkMergeDistance;
EXTERN Real SinkMergeMass;
EXTERN Real TotalSinkMass;
EXTERN Eint StellarWindFeedback;
EXTERN Real StellarWindTurnOnMass;
EXTERN Real MSStellarWindTurnOnMass;
EXTERN Eint NBodyDirectSummation;

/* Turbulence simulation parameters */
EXTERN Eint UseDrivingField;
EXTERN Real DrivingEfficiency;

/* End of Stanford block */

/* ran1 initialization flag for star_maker5 */

EXTERN Eint ran1_init;

/* random number initialization flag */

EXTERN Eint rand_init;

/* test problem stuff */
EXTERN TestProblemDataType TestProblemData;

/* Memory Limit */

EXTERN std::int64_t MemoryLimit;

/* Staged input */

#ifdef STAGE_INPUT
EXTERN Eint StageInput;
EXTERN char LocalPath[MAX_LINE_LENGTH];
EXTERN char GlobalPath[MAX_LINE_LENGTH];
#endif

EXTERN Eint NumberOfPythonCalls;
EXTERN Eint NumberOfPythonTopGridCalls;
EXTERN Eint NumberOfPythonSubcycleCalls;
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
EXTERN Eint CycleSkipLibytCall;
EXTERN Eint CycleLastLibytCall;
EXTERN Real dtLibytCall;
EXTERN Real TimeLastLibytCall;
EXTERN void *param_libyt;
EXTERN void *param_yt;
struct LibytAllocatedBuffer {
  void *ptr;
  void (*deleter)(void *);
};
EXTERN std::vector<LibytAllocatedBuffer> libyt_generated_data;
EXTERN Eint libyt_field_lookup[FieldUndefined];
EXTERN Eint NumberOfLibytCalls;
EXTERN Eint NumberOfLibytTopGridCalls;
EXTERN Eint NumberOfLibytSubcycleCalls;
#endif

/* Multi-species rate equation flag and associated data. */

EXTERN Eint MetalCooling;
EXTERN char *MetalCoolingTable;
EXTERN Eint CIECooling;
EXTERN Eint H2OpticalDepthApproximation;

//   1 - Adaptive ray tracing transfer
//   0 - none
EXTERN Eint RadiativeTransfer;
EXTERN Eint RadiativeTransferHydrogenOnly;
#ifdef TRANSFER
EXTERN FLOAT PhotonTime;
EXTERN Real dtPhoton;
struct RadiationSourceEntry;
struct SuperSourceEntry;
#include "RadiativeTransferParameters.h"
EXTERN RadiationSourceEntry *GlobalRadiationSources;
EXTERN SuperSourceEntry *SourceClusteringTree;
EXTERN SuperSourceEntry *OldSourceClusteringTree;

/* [0]: Emitted photons
   [1]: escaped past 0.5 RadiativeTransferPhotonEscapeRadius
   [2]:              1.0           -"-
   [3]:              2.0           -"-
*/
EXTERN double EscapedPhotonCount[4];
EXTERN double TotalEscapedPhotonCount[4];
EXTERN char *PhotonEscapeFilename;
EXTERN Eint FieldsToInterpolate[MAX_NUMBER_OF_BARYON_FIELDS];

#include "RadiativeTransferSpectrumTable.h"
EXTERN RadiativeTransferSpectrumTableType RadiativeTransferSpectrumTable;

#endif /* TRANSFER  */

EXTERN Eint LevelCycleCount[MAX_DEPTH_OF_HIERARCHY];
EXTERN Eint LevelSubCycleCount[MAX_DEPTH_OF_HIERARCHY];
EXTERN Eint StepsSinceRebuildHierarchy[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real dtRebuildHierarchy[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real TimeSinceRebuildHierarchy[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real dtThisLevelSoFar[MAX_DEPTH_OF_HIERARCHY];
EXTERN Real dtThisLevel[MAX_DEPTH_OF_HIERARCHY];

/* RebuildHierarchy on this level every N cycles. */
EXTERN Eint RebuildHierarchyCycleSkip[MAX_DEPTH_OF_HIERARCHY];
EXTERN Eint ConductionDynamicRebuildHierarchy;
EXTERN Eint ConductionDynamicRebuildMinLevel;

/* Coupled radiative transfer, cooling, and rate solver */
EXTERN Eint RadiativeTransferCoupledRateSolver;

//   2 - FLD radiation transfer only (no ray-tracing at all)
//   1 - FLD radiation transfer (for optically-thin LW radiation)
//   0 - none
EXTERN Eint RadiativeTransferFLD;

/* Implicit problem decision flag (only 0 through 3 work for now)
      0 => do not use any implicit solver
      1 => use the gFLDProblem module for single-group coupled FLD
      2 => use the FSProb module for free-streaming FLD radiation 
      3 => use the gFLDSplit module for single-group split FLD
      4 => use the MFProb, multi-frequency fully implicit module
      5 => use the MFSplit, multi-frequency split implicit module
*/
EXTERN Eint ImplicitProblem;

/* Star-Maker emissivity field generator and uv_param used in calculating Geoffrey's Emissivity0 baryon field */

EXTERN Eint StarMakerEmissivityField;
EXTERN Real uv_param;

/* Shearing Boundary Conditions */

EXTERN Real AngularVelocity;
EXTERN Real VelocityGradient;
EXTERN Eint ShearingBoundaryDirection;
EXTERN Eint ShearingVelocityDirection;
EXTERN Eint ShearingOtherDirection;
EXTERN Eint UseMHD;
EXTERN Eint MaxVelocityIndex;
EXTERN FLOAT TopGridDx[MAX_DIMENSION];
EXTERN Eint
    ShearingBoxProblemType;  // 0 = advecting sphere; 1 = shearing box; 2 = vortex wave ; 3 = stratified

EXTERN Real IsothermalSoundSpeed;

EXTERN Eint MoveParticlesBetweenSiblings;

/* Particle Splitter */

EXTERN Eint ParticleSplitterIterations;
EXTERN Real ParticleSplitterChildrenParticleSeparation;
EXTERN Eint ParticleSplitterRandomSeed;
EXTERN Eint ParticleSplitterMustRefine;
EXTERN char *ParticleSplitterMustRefineIDFile;
EXTERN Eint ParticleSplitterMustRefineOnly;
EXTERN Real ParticleSplitterFraction[MAX_DIMENSION][MAX_SPLIT_ITERATIONS];
EXTERN FLOAT ParticleSplitterCenter[MAX_DIMENSION];
EXTERN Real ParticleSplitterCenterRegion[MAX_DIMENSION][MAX_SPLIT_ITERATIONS];

/* Magnetic Field Resetter */

EXTERN Eint ResetMagneticField;
EXTERN Real ResetMagneticFieldAmplitude[MAX_DIMENSION];

/* Star Class MBH Particle IO (PARTICLE_TYPE_MBH) */

EXTERN Eint MBHParticleIO;
EXTERN char *MBHParticleIOFilename;
EXTERN double MBHParticleIOTemp[30][5 + MAX_DIMENSION];
EXTERN char *MBHInsertLocationFilename;
EXTERN Eint OutputWhenJetsHaveNotEjected;

/* Star Class Radiation Particle IO (PARTICLE_TYPE_RAD) */
EXTERN char *RadiationSourcesFileName;
EXTERN Eint NumberOfRadiationParticles;
EXTERN double PhotonsPerSecond;
EXTERN Eint NumberOfEnergyBins;
EXTERN Real RadiationEnergyInBin[255];
EXTERN Real RadiationBinSED[255];

/* Vorticity Calculations */

EXTERN Eint VelAnyl;
EXTERN Eint BAnyl;

/* Write Out External Acceleration Field */
EXTERN Eint WriteExternalAccel;

/* Gas drag */
EXTERN Eint UseGasDrag;
EXTERN Real GasDragCoefficient;

/* Thermal conduction */

EXTERN Eint IsotropicConduction;                   // TRUE OR FALSE
EXTERN Eint AnisotropicConduction;                 // TRUE OR FALSE
EXTERN Real IsotropicConductionSpitzerFraction;    // f_Spitzer
EXTERN Real AnisotropicConductionSpitzerFraction;  // f_Spitzer
EXTERN Real ConductionCourantSafetyNumber;
EXTERN Eint SpeedOfLightTimeStepLimit;  // TRUE OR FALSE

/* SMBH Feedback in galaxy clusters*/
EXTERN Eint ClusterSMBHFeedback;             // TRUE OR FALSE
EXTERN Real ClusterSMBHJetMdot;              // JetMdot in SolarMass/yr
EXTERN Real ClusterSMBHJetVelocity;          // JetVelocity in km/s
EXTERN Real ClusterSMBHJetRadius;            // JetRadius in cellwidth
EXTERN Real ClusterSMBHJetLaunchOffset;      //in cellwidth
EXTERN Real ClusterSMBHStartTime;            // in codeunits, usually is InitialTime of restart
EXTERN Real ClusterSMBHTramp;                // in Myr
EXTERN Real ClusterSMBHJetOpenAngleRadius;   // in cellwidth
EXTERN Real ClusterSMBHFastJetRadius;        // FastJetRadius in cellwidth
EXTERN Real ClusterSMBHFastJetVelocity;      // FastJetVelocity in km/s
EXTERN Real ClusterSMBHJetEdot;              // Total feedback Edot in 10^44 ergs/s
EXTERN Real ClusterSMBHKineticFraction;      // fraction of kinetic feedback (0-1)
EXTERN Real ClusterSMBHJetAngleTheta;        // from 0 to 1/2, in pi
EXTERN Real ClusterSMBHJetAnglePhi;          // from 0 to 2, in pi
EXTERN Real ClusterSMBHJetPrecessionPeriod;  //in Myr
EXTERN Eint ClusterSMBHCalculateGasMass;     // TRUE OR FALSE
EXTERN Eint ClusterSMBHFeedbackSwitch;       // TRUE OR FALSE
EXTERN Real ClusterSMBHEnoughColdGas;        // To turn jet on, in SolarMass
EXTERN Real ClusterSMBHAccretionTime;        // Used only when CalculateGasMass=2
EXTERN Eint ClusterSMBHJetDim;               // Jet dimension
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

EXTERN Eint MHDCTSlopeLimiter;
EXTERN Eint MHDCTDualEnergyMethod;
EXTERN Eint MHDCTPowellSource;
EXTERN Eint MHDCTUseSpecificEnergy;
EXTERN Eint WriteBoundary;
EXTERN Eint WriteAcceleration;
EXTERN Eint
    TracerParticlesAddToRestart;  // forces addition of tracer particles to already initialized simulations
EXTERN Eint MHD_ProjectThisFace[3];  //Used for determining face projection/communication needs for
                                     //face centered fields
EXTERN Real CT_AthenaDissipation;
EXTERN Eint MHD_WriteElectric;
EXTERN Real tiny_pressure;
EXTERN Eint MHD_CT_Method;
EXTERN Eint
    MHD_ProjectB;  // Should always be FALSE for the evoloution. May be used in initialization.
EXTERN Eint MHD_ProjectE;  // Should always be TRUE for the evoloution
EXTERN Eint UseMHDCT;
EXTERN Eint EquationOfState;
EXTERN const char *MHDLabel[3];
EXTERN const char *MHDUnits[3];
EXTERN const char *MHDeLabel[3];
EXTERN const char *MHDeUnits[3];

/* For the database */
EXTERN char *DatabaseLocation;
EXTERN Eint ExtraOutputs[MAX_EXTRA_OUTPUTS];
EXTERN Eint CorrectParentBoundaryFlux;

/* Active particles */
class ActiveParticleType_info;
EXTERN ActiveParticleType_info *EnabledActiveParticles[MAX_ACTIVE_PARTICLE_TYPES];
EXTERN Eint EnabledActiveParticlesCount;
EXTERN Real ActiveParticleDensityThreshold;
EXTERN Eint SmartStarAccretion;
EXTERN Eint SmartStarFeedback;
EXTERN Eint SmartStarEddingtonCap;
EXTERN Eint SmartStarBHFeedback;
EXTERN Eint SmartStarBHJetFeedback;
EXTERN Eint SmartStarBHThermalFeedback;
EXTERN Eint SmartStarBHRadiativeFeedback;
EXTERN Eint SmartStarStellarRadiativeFeedback;
EXTERN Real SmartStarFeedbackEnergyCoupling;
EXTERN Real SmartStarFeedbackJetsThresholdMass;
EXTERN Real SmartStarJetVelocity;
EXTERN Real SmartStarSpin;
EXTERN Eint SmartStarSuperEddingtonAdjustment;
EXTERN Real SmartStarSMSLifetime;

/* For EnzoTiming Behavior */
EXTERN Eint TimingCycleSkip;  // Frequency of timing data dumps.

/* For the galaxy simulation boundary method */
EXTERN Eint GalaxySimulationRPSWind;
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
EXTERN Eint UseMagneticSupernovaFeedback;
EXTERN Real MagneticSupernovaRadius;
EXTERN Real MagneticSupernovaDuration;
EXTERN Real MagneticSupernovaEnergy;

/* Rotating Pop III Stars Model */
EXTERN Eint PopIIIRotating;

#endif
