/***********************************************************************
/
/  GRID CLASS (CONSTRUCTOR)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <atomic>
#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "list.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "SuperNova.h"

// Default-initializes a grid instance prior to hierarchy setup, grid restart, or subgrid
// creation, setting all scalar metadata, geometry bounds, SoA slab descriptors, particle/star
// counters, radiative-transfer state, and MHD-CT staggered field pointers to null/default.
//
// Initializes GridDimension to 1, GridLeftEdge/GridRightEdge to DomainLeftEdge/DomainRightEdge,
// ghost-zone counts to NumberOfGhostZones, SoA slab pointers/offsets to NULL/0
// (ParticleStoreLocalGridIdx_ = -1), and MHD-CT array dimensions to sentinel -100.
//
// Algorithm steps:
//   Step 1: Initialize scalar state, AMR/ghost metrics, compute timers, and load-balance data.
//   Step 2: Initialize per-dimension geometry, field/particle pointers, phase factors, and SGS.
//   Step 3: Clear baryon-field pointers and zero-initialize contiguous SoA slab descriptors.
//   Step 4: Nullify remaining scalar particle/gravity pointers, flagging fields, and RT state.
//   Step 5: Reset star/active-particle counters and MHD-CT staggered field/prolongation state.
//
// Host-only CPU construction; performs no heap or GPU device allocations.
grid::grid() {
  // Step 1: Initialize scalar state, timers, and load-balance metadata.
  static std::atomic<std::uint64_t> next_grid_instance_id{1u};
  GridInstanceID_ = next_grid_instance_id.fetch_add(1u, std::memory_order_relaxed);

  GridRank = 0;
  GridLevel = 0;
  Time = 0.0;
  OldTime = 0.0;
  NumberOfBaryonFields = 0;
  dtFixed = 0.0;
  NumberOfParticles = 0;
  NumberOfMonteCarloTracers = 0;
  GravitatingMassFieldCellSize = FLOAT_UNDEFINED;
  GravitatingMassFieldParticlesCellSize = FLOAT_UNDEFINED;
  SubgridsAreStatic = FALSE;
  ProcessorNumber = ROOT_PROCESSOR;

  SubgridFluxStorage = NULL;
  NumberOfSubgrids = 0;
  ID = 0;
  sfSeed = 0;
  CourantSafetyNumber = Real(0.6);
  PPMFlatteningParameter = 0;
  PPMDiffusionParameter = 0;
  PPMSteepeningParameter = 0;
  PotentialSum = Real(0.0);
  TimestepsSinceCreation = 0;
  LocalReconstructionOrder = -1;
  ActiveGhostZones = NumberOfGhostZones;
  EffectiveGhostZones = NumberOfGhostZones;
  SmoothnessMetric = Real(0.0);
  MaxSmoothnessMetric = Real(0.0);
  TruncationErrorMetric = Real(0.0);
  for (int ct = 0; ct < MAX_COMPUTE_TIMERS; ct++) {
    ParentCostPerCell[ct] = Real(0.0);
    ParentEstimatedCostPerCell[ct] = Real(0.0);
    ObservedCost[ct] = Real(0.0);
    EstimatedCost[ct] = Real(0.0);
  }
  LoadBalanceStiffnessEta = 1.0f;
  LoadBalanceStiffnessVar = 1.0f;
  LoadBalanceHostPhysSec = 0.0;
  LoadBalanceGpuWarpSubsteps = 0u;
  LoadBalanceSubsphereCells = 0;

  // Step 2: Clear per-dimension geometry, particle/acceleration vectors, and phase factors.

  int i, j;
  for (i = 0; i < MAX_DIMENSION; i++) {
    GridDimension[i] = 1;
    GridStartIndex[i] = 0;
    GridEndIndex[i] = 0;
    GridLeftEdge[i] = DomainLeftEdge[i];
    GridRightEdge[i] = DomainRightEdge[i];
    CellLeftEdge[i] = NULL;
    CellWidth[i] = NULL;
    ParticlePosition[i] = NULL;
    ParticleVelocity[i] = NULL;
    ParticleAcceleration[i] = NULL;
    ActiveParticleAcceleration[i] = NULL;
    AccelerationField[i] = NULL;
    OldAccelerationField[i] = NULL;
    GravitatingMassFieldDimension[i] = 0;
    GravitatingMassFieldLeftEdge[i] = FLOAT(0.0);
    GravitatingMassFieldParticlesLeftEdge[i] = FLOAT(0.0);
    GravitatingMassFieldParticlesDimension[i] = 0;
    ProcLayout[i] = 1;
    ProcLocation[i] = 0;
    ProcNeighbors[i][0] = 0;
    ProcNeighbors[i][1] = 0;
    RandomForcingField[i] = NULL;
    PhaseFctMultEven[i] = NULL;  // WS
    PhaseFctMultOdd[i] = NULL;   // WS
  }
  PhaseFctInitEven = NULL;  // WS
  PhaseFctInitOdd = NULL;   // WS

  // Zero-initialize SGS Jacobian, filtered-field, and mixed-moment buffers unconditionally
  // so toggling UseSGSModel after construction cannot expose uninitialized pointers in ~grid().
  for (i = 0; i < MAX_DIMENSION; i++)
    for (j = 0; j < MAX_DIMENSION; j++) {
      JacVel[i][j] = NULL;
      JacB[i][j] = NULL;
    }

  for (i = 0; i < 7; i++)
    FilteredFields[i] = NULL;

  for (i = 0; i < 6; i++) {
    FltrhoUU[i] = NULL;
    FltBB[i] = NULL;
  }
  for (i = 0; i < 3; i++)
    FltUB[i] = NULL;

  ParticleAcceleration[MAX_DIMENSION] = NULL;
  ActiveParticleAcceleration[MAX_DIMENSION] = NULL;

  // Step 3: Clear baryon-field arrays and zero-initialize contiguous SoA slab descriptors.

  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    BaryonField[i] = NULL;
    OldBaryonField[i] = NULL;
    InterpolatedField[i] = NULL;
    FieldType[i] = FieldUndefined;
    grid_BoundaryMassFluxContainer[i] = Real(0.0);
  }

  // Baryon, old-baryon, and MHD field SoA slab offsets, byte sizes, and dirty-zero masks.
  BaryonSlab_ = NULL;
  BaryonSlabEnd_ = NULL;
  BaryonSlabBytes_ = 0;
  BaryonFieldStride_ = 0;
  BaryonSlabCapacityFields_ = 0;
  ZeroBaryonFieldMask_ = 0;
  ZeroBaryonFieldHostPendingMask_ = 0;
  OldBaryonSlab_ = NULL;
  OldBaryonSlabEnd_ = NULL;
  OldBaryonSlabBytes_ = 0;
  OldBaryonFieldStride_ = 0;
  OldBaryonSlabCapacityFields_ = 0;
  MHDFieldSlab_ = NULL;
  MHDFieldSlabEnd_ = NULL;
  MHDFieldSlabBytes_ = 0;
  for (i = 0; i < 9; i++) {
    MHDFieldOffsets_[i] = 0;
  }
  OldMHDFieldSlab_ = NULL;
  OldMHDFieldSlabEnd_ = NULL;
  OldMHDFieldSlabBytes_ = 0;
  // Clear MHD-CT face-centered B, edge-centered E, prolongation temps, and derivative arrays.
  for (i = 0; i < 3; i++) {
    OldMHDFieldOffsets_[i] = 0;
    Rk4BAccSlab_[i] = NULL;
    Rk4BAccBytes_[i] = 0;
  }
  Rk4UAccSlab_ = NULL;
  Rk4UAccBytes_ = 0;
  Rk4AccOnDevice_ = false;
  BorisRhoASlab_ = NULL;
  BorisRhoABytes_ = 0;
  BorisRhoAOnDevice_ = false;
  DenseSlope0Host_ = NULL;
  DenseSlope1Host_ = NULL;
  DenseSlope0Dev_ = NULL;
  DenseSlope1Dev_ = NULL;
  DenseSlopeBytes_ = 0;
  DenseSlopeStride_ = 0;
  DenseSlopeNumFields_ = 0;
  DenseSlopeHostValid_ = false;
  DenseSlopeDevValid_ = false;
  DenseSlopeValid_ = false;
  for (i = 0; i < 3; i++) {
    DenseMagSlope0Host_[i] = NULL;
    DenseMagSlope1Host_[i] = NULL;
    DenseMagSlope0Dev_[i] = NULL;
    DenseMagSlope1Dev_[i] = NULL;
    DenseMagSlopeBytes_[i] = 0;
    DenseMagSlopeSize_[i] = 0;
  }
  DenseMagSlopeHostValid_ = false;
  DenseMagSlopeDevValid_ = false;
  DenseMagSlopeValid_ = false;
  // Gravity potential, gravitating mass, acceleration, and flagging field slab descriptors.
  PotentialSlab_ = NULL;
  PotentialSlabEnd_ = NULL;
  PotentialSlabBytes_ = 0;
  PotentialSlabSize_ = 0;
  GravMassSlab_ = NULL;
  GravMassSlabEnd_ = NULL;
  GravMassSlabBytes_ = 0;
  GravMassSlabSize_ = 0;
  GravMassParticlesSlab_ = NULL;
  GravMassParticlesSlabEnd_ = NULL;
  GravMassParticlesSlabBytes_ = 0;
  GravMassParticlesSlabSize_ = 0;
  AccelSlab_ = NULL;
  AccelSlabEnd_ = NULL;
  AccelSlabBytes_ = 0;
  AccelFieldStride_ = 0;
  OldAccelSlab_ = NULL;
  OldAccelSlabEnd_ = NULL;
  OldAccelSlabBytes_ = 0;
  OldAccelFieldStride_ = 0;
  // Particle and particle-store slice SoA slab offsets and particle acceleration slabs.
  ParticleSlab_ = NULL;
  ParticleSlabEnd_ = NULL;
  ParticleSlabBytes_ = 0;
  ParticleSlabCapacity_ = 0;
  ParticleSlabNumAttributes_ = 0;
  ParticleStoreLocalGridIdx_ = -1;
  ParticleSliceBegin_ = 0;
  ParticleSliceCount_ = 0;
  ParticleStoreLevel_ = 0;
  for (i = 0; i < MAX_DIMENSION; i++) {
    ParticlePosOffsetBytes_[i] = 0;
    ParticleVelOffsetBytes_[i] = 0;
  }
  ParticleMassOffsetBytes_ = 0;
  ParticleNumberOffsetBytes_ = 0;
  ParticleTypeOffsetBytes_ = 0;
  for (i = 0; i < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; i++) {
    ParticleAttrOffsetBytes_[i] = 0;
  }
  ParticleAccelSlab_ = NULL;
  ParticleAccelSlabEnd_ = NULL;
  ParticleAccelSlabBytes_ = 0;
  ParticleAccelStride_ = 0;
  ParticleAccelNumComponents_ = 0;
  ParticleAccelIsStoreSlice_ = false;
  FlaggingSlab_ = NULL;
  FlaggingSlabEnd_ = NULL;
  FlaggingSlabBytes_ = 0;
  FlaggingSlabSize_ = 0;

  /*
  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    for (j = 0; j < MAX_DIMENSION; j++ ) {
      BoundaryFluxes->LeftFluxes[i][j]  = NULL;
      BoundaryFluxes->RightFluxes[i][j] = NULL;
    }
  }
*/

  // Step 4: Nullify remaining scalar particle/gravity pointers, flagging fields, and RT state.

  ParticleMass = NULL;
  ParticleNumber = NULL;
  ParticleType = NULL;
  PotentialField = NULL;
  GravitatingMassField = NULL;
  GravitatingMassFieldParticles = NULL;
  GravityBoundaryType = GravityUndefined;
  for (i = 0; i < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; i++)
    ParticleAttribute[i] = NULL;

  BoundaryFluxes = NULL;
  EnergyInjection = NULL;
  freefall_density = NULL;
  freefall_pressure = NULL;

  /* Clear flagging field pointers */

  ParticleMassFlaggingField = NULL;
  MassFlaggingField = NULL;
  FlaggingField = NULL;

#ifdef TRANSFER
  NumberOfPhotonPackages = 0;

  HasRadiation = FALSE;
  RTFieldsDirty = TRUE;
  OldRTFieldsDirty = TRUE;
  kdissH2IDirty = TRUE;
  OldKdissH2IDirty = TRUE;
  kdissH2IActiveNonZero = TRUE;
  kdissH2ICacheGen = 0;
  RTGridFlatID = -1;
  RTRaySegmentsLastStep = 0;
  SubgridMarker = NULL;

  MaximumkphIfront = 0;
  IndexOfMaximumkph = INT_UNDEFINED;

  /* Initialize maximum radiation time step size */
  MaxRadiationDt = huge_number;

#endif

  // Step 5: Reset star/active-particle counters and MHD-CT staggered field/prolongation state.

  NumberOfStars = 0;
  NewStarScanDirty = false;
  StarParticlesDirty = false;
  MarkNewStarScanDirtyFromCtor();
  MarkStarParticlesDirty();
  HasNewParticlesForIndex = false;
  RecordedNumberOfParticles = 0;

  NumberOfActiveParticles = 0;
  for (i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    ActiveParticleTypeCount[i] = 0;
  }

  // Clear MHD-CT face-centered B, edge-centered E, prolongation temps, and derivative arrays.
  for (i = 0; i < 3; i++) {
    MagneticField[i] = NULL;
    ElectricField[i] = NULL;
    AvgElectricField[i] = NULL;
    OldMagneticField[i] = NULL;
    OldElectricField[i] = NULL;
    MHDParentTemp[i] = NULL;
    MHDChildTemp[i] = NULL;
    MHDParentTempPermanent[i] = 0;
    MHDRefinementFactors[i] = 1;
    MHDProlongOffset[i] = 0;
    MHDProlongTempDim[i] = 1;
  }
  MHDProlongActive = false;
  MHDCT_temp_conserved_energy = NULL;
  dtParent = -1;
  ParentDx = FLOAT(0.0);
  ParentDy = FLOAT(0.0);
  ParentDz = FLOAT(0.0);

  DyBx = NULL;
  DzBx = NULL;
  DyzBx = NULL;
  DBxFlag = NULL;

  DxBy = NULL;
  DzBy = NULL;
  DxzBy = NULL;
  DByFlag = NULL;

  DxBz = NULL;
  DyBz = NULL;
  DxyBz = NULL;
  DBzFlag = NULL;

  // Initialize staggered MHD array dimensions to sentinel -100 and axis-stagger MHDAdd.
  for (int field = 0; field < 3; field++) {
    MagneticSize[field] = -100;
    ElectricSize[field] = -100;
    for (int dim = 0; dim < 3; dim++) {
      MHDAdd[field][dim] = (field == dim) ? 1 : 0;
      MagneticDims[field][dim] = -100;
      ElectricDims[field][dim] = -100;
      MHDStartIndex[field][dim] = 0;
      MHDEndIndex[field][dim] = 0;
      MHDeStartIndex[field][dim] = 0;
      MHDeEndIndex[field][dim] = 0;
    }
  }

  /* For once-per-rootgrid-timestep star formation, the following flag
     determines whether SF is about to occur or not. It's currently
     (April 2012) only implemented for H2REG_STAR and completely
     ignored for all other star makers. */
  MakeStars = 0;
}
