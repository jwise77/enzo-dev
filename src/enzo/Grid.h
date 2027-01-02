/***********************************************************************
/
/  GRID CLASS
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified:   Many times by AK, DC, RH, JB, DR...
/
/  PURPOSE:
/
************************************************************************/
#ifndef GRID_DEFINED__
#define GRID_DEFINED__
#include <array>
#include <atomic>
#include <vector>
#include <hdf5.h>
#include "ProtoSubgrid.h"
#include "region.h"
#include "StarParticleData.h"
#include "ActiveParticleList.h"
#include "GridDeviceState.h"
#include "EnzoBoundaryTarget.h"
#include "EnzoGridContextFwd.h"

class SuperNova;

namespace enzo {
class ScratchScope;
namespace init {
class FieldSchema;
}  // namespace init
}  // namespace enzo

struct ListOfParticles;
struct ChainingMeshStructure;
struct SiblingGridList;
class AMRHDF5Writer;
class Star;
struct particle_data;
struct FOF_particle_data;
struct FOFData;
struct TopGridData;
struct HierarchyEntry;

template <typename T>
class EnzoArray;
#ifndef EnzoArrayFLOAT
#define EnzoArrayFLOAT EnzoArray<FLOAT>
#define EnzoArrayFloat EnzoArray<Real>
#define EnzoArrayInt EnzoArray<int>
#define EnzoArrayPINT EnzoArray<PINT>
#define EnzoArrayBool EnzoArray<bool>
#endif

//#ifdef ANALYSIS_TOOLS
struct AnalyzeClusterParameters;
//#endif

#ifdef TRANSFER
#include "PhotonPackage.h"
struct RadiationSourceEntry;
namespace enzo_rt {
class SuperSourceTable;
}
#endif /* TRANSFER */

#ifdef NEW_PROBLEM_TYPES
class EnzoProblemType;
#endif

#ifdef USE_LIBYT
struct yt_grid;
#endif

//extern int CommunicationDirection;

//struct ParticleEntry {
//  FLOAT Position[3];
//  float Mass;
//  float Velocity[3];
//  float Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
//  int Number;
// int Type;
//};

extern int CommunicationDirection;
struct LevelHierarchyEntry;
class ActiveParticleType;
class ActiveParticle_AccretingParticle;
namespace enzo::level {
struct LevelPipeline;
}
namespace enzo::rt {
class RTLoadBalanceOverlay;
struct MorayTransportPhaseAccess;
}  // namespace enzo::rt
namespace enzo::star {
struct StarParticleHandlerAccess;
}  // namespace enzo::star
namespace enzo {
namespace init {
struct Riemann2DParameters;
struct MHD2DInitializeAccess;
}  // namespace init
}  // namespace enzo

class grid {
  friend struct enzo::level::LevelPipeline;
  friend class enzo::rt::RTLoadBalanceOverlay;
  friend struct enzo::rt::MorayTransportPhaseAccess;
  friend struct enzo::star::StarParticleHandlerAccess;
  friend struct enzo::init::MHD2DInitializeAccess;
#ifdef NEW_PROBLEM_TYPES
 protected:
#else
 private:
#endif
  //
  //  General grid class data
  //
  int GridRank;                        // number of dimensions
  int GridDimension[MAX_DIMENSION];    // total dimensions of all grids
  int GridStartIndex[MAX_DIMENSION];   // starting index of the active region
                                       //   (zero based)
  int GridEndIndex[MAX_DIMENSION];     // stoping index of the active region
                                       //   (zero based)
  FLOAT GridLeftEdge[MAX_DIMENSION];   // starting pos (active problem space)
  FLOAT GridRightEdge[MAX_DIMENSION];  // ending pos (active problem space)
  int GridLevel;                       // hierarchy level where this grid lives
  Real dtFixed;                        // current (fixed) timestep
  FLOAT Time;                          // current problem time
  FLOAT OldTime;                       // time corresponding to OldBaryonField
  int SubgridsAreStatic;               //
  int ID;                              // Grid ID Number
  std::uint64_t GridInstanceID_;       // Process-local monotonic construction ID (ABA-safe)
  int sfSeed;
  //
  //  Baryon grid data
  //
  int NumberOfBaryonFields;                              // active baryon fields
  Real *BaryonField[MAX_NUMBER_OF_BARYON_FIELDS];        // pointers to arrays
  Real *OldBaryonField[MAX_NUMBER_OF_BARYON_FIELDS];     // pointers to old arrays
  Real *InterpolatedField[MAX_NUMBER_OF_BARYON_FIELDS];  // For smoothed DM/star output and movies
  Real *RandomForcingField[MAX_DIMENSION];               // pointers to arrays //AK
  int FieldType[MAX_NUMBER_OF_BARYON_FIELDS];

  // Contiguous 128-byte-padded slab backing & host/device residency state
  Real *BaryonSlab_;
  Real *BaryonSlabEnd_;
  std::size_t BaryonSlabBytes_;
  int BaryonFieldStride_;
  int BaryonSlabCapacityFields_;
  // Bitmask of slab-owned BaryonField slots [0..63] known to be identically zero so
  // discrete-GPU RequireOnDevice can zero them on device instead of uploading host bytes.
  std::uint64_t ZeroBaryonFieldMask_;
  // Subset of ZeroBaryonFieldMask_ whose host-slab memset was deferred (e.g., appended RT
  // fields in Grid::AddFields while gpu_active() && !is_device_valid()). Must be materialized
  // on host (memset to 0 and bit cleared) before any host read/write, slab growth or repack
  // (EnsureBaryonSlabCapacity / RepackBaryonSlab), field compaction (DeleteObsoleteFields),
  // or RequireOnHost transition, or cleared once RequireOnDevice zeroes the device slab.
  std::uint64_t ZeroBaryonFieldHostPendingMask_;
  Real *OldBaryonSlab_;
  Real *OldBaryonSlabEnd_;
  std::size_t OldBaryonSlabBytes_;
  int OldBaryonFieldStride_;
  int OldBaryonSlabCapacityFields_;
  Real *MHDFieldSlab_;
  Real *MHDFieldSlabEnd_;
  std::size_t MHDFieldSlabBytes_;
  std::size_t MHDFieldOffsets_[9];
  Real *OldMHDFieldSlab_;
  Real *OldMHDFieldSlabEnd_;
  std::size_t OldMHDFieldSlabBytes_;
  std::size_t OldMHDFieldOffsets_[3];
  /* Transient SSP-RK(5,4) low-storage accumulator (allocated on stage 2, freed after stage 4). */
  Real *Rk4UAccSlab_;
  std::size_t Rk4UAccBytes_;
  Real *Rk4BAccSlab_[3];
  std::size_t Rk4BAccBytes_[3];
  bool Rk4AccOnDevice_;
  /* Transient frozen per-cell adaptive Boris inertia rho_A (He 2026; 0 B when off). */
  Real *BorisRhoASlab_;
  std::size_t BorisRhoABytes_;
  bool BorisRhoAOnDevice_;
  /* Transient RK dense-output endpoint slopes S0, S1 (dt_c * dq/dt at t^n and t^{n+1}) for
     AMRHighOrderTimeInterp = 1 on non-leaf parent levels (0 B on leaves / when disabled). */
  Real *DenseSlope0Host_;
  Real *DenseSlope1Host_;
  Real *DenseSlope0Dev_;
  Real *DenseSlope1Dev_;
  std::size_t DenseSlopeBytes_;
  int DenseSlopeStride_;
  int DenseSlopeNumFields_;
  bool DenseSlopeHostValid_;
  bool DenseSlopeDevValid_;
  bool DenseSlopeValid_;
  /* Transient divergence-free staggered CT magnetic dense-output slopes (S0_B, S1_B). */
  Real *DenseMagSlope0Host_[3];
  Real *DenseMagSlope1Host_[3];
  Real *DenseMagSlope0Dev_[3];
  Real *DenseMagSlope1Dev_[3];
  std::size_t DenseMagSlopeBytes_[3];
  int DenseMagSlopeSize_[3];
  bool DenseMagSlopeHostValid_;
  bool DenseMagSlopeDevValid_;
  bool DenseMagSlopeValid_;
  Real *PotentialSlab_;
  Real *PotentialSlabEnd_;
  std::size_t PotentialSlabBytes_;
  int PotentialSlabSize_;
  Real *GravMassSlab_;
  Real *GravMassSlabEnd_;
  std::size_t GravMassSlabBytes_;
  int GravMassSlabSize_;
  Real *GravMassParticlesSlab_;
  Real *GravMassParticlesSlabEnd_;
  std::size_t GravMassParticlesSlabBytes_;
  int GravMassParticlesSlabSize_;
  Real *AccelSlab_;
  Real *AccelSlabEnd_;
  std::size_t AccelSlabBytes_;
  int AccelFieldStride_;
  Real *OldAccelSlab_;
  Real *OldAccelSlabEnd_;
  std::size_t OldAccelSlabBytes_;
  int OldAccelFieldStride_;
  std::uint8_t *ParticleSlab_;
  std::uint8_t *ParticleSlabEnd_;
  std::size_t ParticleSlabBytes_;
  int ParticleSlabCapacity_;
  int ParticleSlabNumAttributes_;
  int ParticleStoreLocalGridIdx_;
  int ParticleSliceBegin_;
  int ParticleSliceCount_;
  int ParticleStoreLevel_;
  std::size_t ParticlePosOffsetBytes_[MAX_DIMENSION];
  std::size_t ParticleVelOffsetBytes_[MAX_DIMENSION];
  std::size_t ParticleMassOffsetBytes_;
  std::size_t ParticleNumberOffsetBytes_;
  std::size_t ParticleTypeOffsetBytes_;
  std::size_t ParticleAttrOffsetBytes_[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  Real *ParticleAccelSlab_;
  Real *ParticleAccelSlabEnd_;
  std::size_t ParticleAccelSlabBytes_;
  int ParticleAccelStride_;
  int ParticleAccelNumComponents_;
  bool ParticleAccelIsStoreSlice_;
  int *FlaggingSlab_;
  int *FlaggingSlabEnd_;
  std::size_t FlaggingSlabBytes_;
  int FlaggingSlabSize_;
  enzo::GridDeviceState DeviceState_;
  FLOAT *CellLeftEdge[MAX_DIMENSION];
  FLOAT *CellWidth[MAX_DIMENSION];
  Real grid_BoundaryMassFluxContainer
      [MAX_NUMBER_OF_BARYON_FIELDS];  // locally stores mass flux across domain boundary
  fluxes *BoundaryFluxes;

  // For restart dumps

  int NumberOfSubgrids;
  fluxes **SubgridFluxStorage;

  Real CourantSafetyNumber;      // Hydro parameter
  int PPMFlatteningParameter;    // PPM parameter
  int PPMDiffusionParameter;     // PPM parameter
  int PPMSteepeningParameter;    // PPM parameter
  int LocalReconstructionOrder;  // -1 = global ReconstructionMethod; else 0, 1, 2, 4
  int ActiveGhostZones;          // Ghost layers required by this patch's own p-order
  int EffectiveGhostZones;       // max(ActiveGhostZones, parent-prolongation requirement)
  Real SmoothnessMetric;         // Quantile/discontinuity sensor S_q in [0, 1]
  Real MaxSmoothnessMetric;      // True patch-maximum discontinuity sensor S_max in [0, 1]
  Real TruncationErrorMetric;    // High-vs-low-order truncation sensor E_trunc
                                 //
                                 //  Particle data
                                 //
  int NumberOfParticles;
  FLOAT *ParticlePosition[MAX_DIMENSION];         // pointers to position arrays
  Real *ParticleVelocity[MAX_DIMENSION];          // pointers to velocity arrays
  Real *ParticleAcceleration[MAX_DIMENSION + 1];  //
  Real *ParticleMass;                             // pointer to mass array
  PINT *ParticleNumber;                           // unique identifier
  int *ParticleType;                              // type of particle
  Real *ParticleAttribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  //
  //  Star particle data
  //
  int NumberOfStars;
  bool NewStarScanDirty;
  bool StarParticlesDirty;
  inline static std::atomic<std::uint64_t> NewStarScanDirtyGen_{1};
  inline static std::atomic<std::uint64_t> NewStarMutationGen_{1};
  inline static std::atomic<std::uint64_t> StarParticlesDirtyGen_{1};
  bool HasNewParticlesForIndex;
  int RecordedNumberOfParticles;

  //
  //  Active particle data
  //
  Real *ActiveParticleAcceleration[MAX_DIMENSION + 1];
  int NumberOfActiveParticles;
  ActiveParticleList<ActiveParticleType> ActiveParticles;
  // At present this is synched up in CommunicationSyncNumberOfParticles.
  // Therefore below should be accurate as often as NumberOfParticles and
  // NumberOfActiveParticles are.
  int ActiveParticleTypeCount[MAX_ACTIVE_PARTICLE_TYPES];

  // For once-per-rootgrid-timestep star formation, the following flag
  // determines whether SF is about to occur or not. It's currently
  // (September 2023) only implemented for H2REG_STAR and NORMAL_STAR
  // but completely ignored for all other star makers.
  int MakeStars;

  //
  //  Gravity data
  //
  Real *PotentialField;
  Real *AccelerationField[MAX_DIMENSION];     // cell cntr acceleration at n+1/2
  Real *OldAccelerationField[MAX_DIMENSION];  // previous-step acceleration for parent prolongation
  Real *GravitatingMassField;
  FLOAT GravitatingMassFieldLeftEdge[MAX_DIMENSION];
  int GravitatingMassFieldDimension[MAX_DIMENSION];
  FLOAT GravitatingMassFieldCellSize;   // all dimensions must be the same
  Real *GravitatingMassFieldParticles;  // for particles only
  FLOAT GravitatingMassFieldParticlesLeftEdge[MAX_DIMENSION];
  FLOAT GravitatingMassFieldParticlesCellSize;
  int GravitatingMassFieldParticlesDimension[MAX_DIMENSION];
  gravity_boundary_type GravityBoundaryType;
  Real PotentialSum;

  //
  //  WS: total energy injection by stochastic forcing
  //
  Real *EnergyInjection;
  //
  //  WS: Initial phase factors and multiplicators for stochastic forcing
  //
  Real *PhaseFctInitEven;
  Real *PhaseFctInitOdd;
  Real *PhaseFctMultEven[MAX_DIMENSION];
  Real *PhaseFctMultOdd[MAX_DIMENSION];

  //
  //  Top grid parallelism (for implicit solvers)
  //
  int ProcLayout[MAX_DIMENSION];
  int ProcLocation[MAX_DIMENSION];
  int ProcNeighbors[MAX_DIMENSION][2];
//
//  Radiation data
//
#ifdef TRANSFER
  Real MaxRadiationDt;
#endif
  //
  //  Rebuild Hierarchy Temporaries
  //
  int *FlaggingField;               // Boolean flagging field (for refinement)
  Real *MassFlaggingField;          // Used by mass flagging criteria
  Real *ParticleMassFlaggingField;  // Used by particle mass flagging criteria
                                    //
                                    //  Parallel Information
                                    //
  int ProcessorNumber;
  //
  // Movie Data Format
  //
  int TimestepsSinceCreation;  // Not really since creation anymore...
                               // resets everytime the grid outputs

  // density and pressure history for one-zone collapse
  // for calculating effective gamma
  Real **freefall_density;
  Real **freefall_pressure;

  //
  // Performance counters & Scale-2 stiffness filter for load balancing
  //
  Real ParentCostPerCell[MAX_COMPUTE_TIMERS];
  Real ParentEstimatedCostPerCell[MAX_COMPUTE_TIMERS];
  Real ObservedCost[MAX_COMPUTE_TIMERS];
  Real EstimatedCost[MAX_COMPUTE_TIMERS];
  float LoadBalanceStiffnessEta;
  float LoadBalanceStiffnessVar;
  double LoadBalanceHostPhysSec;
  std::uint32_t LoadBalanceGpuWarpSubsteps;
  std::int64_t LoadBalanceSubsphereCells;

  //
  // Friends
  //
  friend int ExternalBoundary::Prepare(grid *TopGrid);
  friend class Star;
  friend class ActiveParticleType;
  friend class ActiveParticleType_AccretingParticle;
  friend class ActiveParticleType_CenOstriker;
  friend class ActiveParticleType_GalaxyParticle;
  friend class ActiveParticleType_Kravtsov;
  friend class ActiveParticleType_PopIII;
  friend class ActiveParticleType_RadiationParticle;
  friend class ActiveParticleType_Skeleton;
  friend class ActiveParticleType_SmartStar;
  friend class ActiveParticleType_SpringelHernquist;

#ifdef NEW_PROBLEM_TYPES
  friend class EnzoProblemType;
#endif

#ifdef TRANSFER
#include "PhotonGrid_Variables.h"
#endif

 public:
  // -------------------------------------------------------------------------
  //  Main hydro/AMR functions
  //

  /* Grid constructor (Set all data to null/default state). */

  grid();

  /* Grid deconstructor (free up memory usage) */

  ~grid();

  /* Read grid data from a group file (returns: success/failure) */

  int Group_ReadGrid(FILE *main_file_pointer, int GridID, hid_t file_id, char DataFilename[],
                     int ReadText = TRUE, int ReadData = TRUE, bool ReadParticlesOnly = false,
                     int ReadEverything = FALSE);

  /* Get field or particle data based on name or integer
   defined in typedefs.h. Details are in Grid_CreateFieldArray.C. */

  EnzoArrayBool *CreateFieldArrayBool(field_type field);
  EnzoArrayBool *CreateFieldArrayBool(const char *field_name);

  EnzoArrayInt *CreateFieldArrayInt(field_type field);
  EnzoArrayInt *CreateFieldArrayInt(const char *field_name);

  EnzoArrayFloat *CreateFieldArrayFloat(field_type field);
  EnzoArrayFloat *CreateFieldArrayFloat(const char *field_name);

  EnzoArrayFLOAT *CreateFieldArrayFLOAT(field_type field);
  EnzoArrayFLOAT *CreateFieldArrayFLOAT(const char *field_name);

  EnzoArrayPINT *CreateFieldArrayPINT(field_type field);
  EnzoArrayPINT *CreateFieldArrayPINT(const char *field_name);

  /* Write unigrid cubes to a file (returns: success/failure) */

  int WriteCube(char *base_name, int grid_id, int TGdims[], int TotalParticlesOnLevel = -1,
                int ParticleOffsetOnLevel = 0);

  /* Write grid data to a group file (returns: success/failure) */

  int Group_WriteGrid(FILE *main_file_pointer, char *base_name, int grid_id, hid_t file_id,
                      int WriteEverything = FALSE);

  int WriteAllFluxes(hid_t grid_node);
  int WriteFluxGroup(hid_t top_group, fluxes *fluxgroup);

  int ReadAllFluxes(hid_t grid_node);
  int ReadFluxGroup(hid_t top_group, fluxes *fluxgroup);

  // Transfer ownership of SubgridFluxStorage to *fluxgroup and null out the grid pointer.
  // Writes NumberOfSubgrids; returns -1 on non-owning ranks and 0 on the owning rank.
  int FillFluxesFromStorage(int *ThisNumberOfSubgrids, fluxes ***fluxgroup) {
    *ThisNumberOfSubgrids = this->NumberOfSubgrids;
    *fluxgroup = this->SubgridFluxStorage;
    this->SubgridFluxStorage = NULL;
    if (ProcessorNumber != MyProcessorNumber)
      return -1;
    return 0;
  }

  /* Routines for writing/reading grid hierarchy information to/from
   HDF5 hierarchy file */
  int WriteHierarchyInformationHDF5(char *base_name, hid_t level_group_id, int level,
                                    int ParentGridIDs[], int NumberOfDaughterGrids,
                                    int DaughterGridIDs[], int NextGridThisLevelID,
                                    int NextGridNextLevelID, FILE *log_fptr);

  int ReadHierarchyInformationHDF5(hid_t Hfile_id, int GridID, int &Task, int &NextGridThisLevelID,
                                   int &NextGridNextLevelID, char DataFilename[], FILE *log_fptr);

  /* Write task memory map */

  int WriteMemoryMap(FILE *file_pointer, char *base_name, int grid_id);

  /* Write grid-to-task map */

  int WriteTaskMap(FILE *file_pointer, char *base_name, int grid_id);

  /* Write grid hierarchy only */

  int WriteStuff(FILE *main_file_pointer, char *base_name, int grid_id);

  /* Interpolate to specified time and write unigrid cube data to a file
   (returns: success/failure). */

  int WriteCubeInterpolate(FLOAT WriteTime, char *base_name, int grid_id, int TGdims[],
                           int TotalParticlesOnLevel = -1, int ParticleOffsetOnLevel = 0);

  /* Interpolate to specified time and write grid data to a group file
   (returns: success/failure). */

  int Group_WriteGridInterpolate(FLOAT WriteTime, FILE *main_file_pointer, char *base_name,
                                 int grid_id, hid_t file_id);

  int ComputeVectorAnalysisFields(field_type fx, field_type fy, field_type fz, Real *&curl_x,
                                  Real *&curl_y, Real *&curl_z, Real *&div);

 private:
  int write_dataset(int ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                    void *data, int active_only = TRUE, Real *temp = NULL,
                    int *grid_start_index = NULL, int *grid_end_index = NULL,
                    int *active_dims = NULL, int *data_dims = NULL);
  int read_dataset(int ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                   void *read_to, int copy_back_active = FALSE, Real *copy_to = NULL,
                   int *active_dims = NULL, int *grid_start_index = NULL,
                   int *grid_end_index = NULL, int *data_dims = NULL);
  int ReadExtraFields(hid_t group_id);

 public:
  /* Compute the timestep constraint for this grid
    (for steps #3 and #4) */

  Real ComputeTimeStep();

  /* Set the timestep in this grid to the timestep in the argument
    (for step #3) */

  void SetTimeStep(Real dt) { dtFixed = dt; };

  /* Check timestep (dtFixed) against argument (return fail if dtFixed > dt).
    (for step #4) */

  int CheckTimeStep(Real dt) { return ((dtFixed > dt) ? FAIL : SUCCESS); };

  /* Return time, timestep */

  FLOAT ReturnTime() { return Time; };
  FLOAT ReturnOldTime() { return OldTime; };
  void SetOldTime(FLOAT NewOldTime) noexcept { OldTime = NewOldTime; };
  Real ReturnTimeStep() { return dtFixed; };
  // Get the volume of one cell on this grid
  Real GetVCell() { return CellWidth[0][0] * CellWidth[1][0] * CellWidth[2][0]; };

  /* Return, set grid ID */

  void SetGridID(int id) { ID = id; };
  int GetGridID(void) { return ID; };
  std::uint64_t GetGridInstanceID(void) const noexcept { return GridInstanceID_; };

  /* Return, set level of this grid */
  int GetLevel() const noexcept { return GridLevel; };
  // Set the AMR refinement level (0 = root); returns FAIL if level < 0 without modifying state.
  int SetLevel(int level) {
    if (level >= 0) {
      GridLevel = level;
      return SUCCESS;
    } else {
      return FAIL;
    }
  };

  /* Baryons: return field types. */

  int ReturnFieldType(int type[]) {
    for (int i = 0; i < NumberOfBaryonFields; i++)
      type[i] = FieldType[i];
    return SUCCESS;
  };
  void SetFieldTypes(int num, const int types[]) {
    const int n = (num > MAX_NUMBER_OF_BARYON_FIELDS) ? MAX_NUMBER_OF_BARYON_FIELDS : num;
    NumberOfBaryonFields = (n > 0) ? n : 0;
    for (int i = 0; i < NumberOfBaryonFields; i++)
      FieldType[i] = types[i];
  };

  /* Baryons: Interpolate (parental) grid in argument to current grid.
            (returns success or fail).
    (for step #16) */

  int InterpolateBoundaryFromParent(grid *ParentGrid, enzo::amr::BoundaryFieldTarget target =
                                                          enzo::amr::BoundaryFieldTarget::Baryons);
  static int InterpolateBoundaryFromParentBatch(
      HierarchyEntry *Grids[], const int *local_indices, int count,
      enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

  /* Member functions for dealing with thermal conduction */
  int ComputeHeat(Real dedt[]);             /* Compute Heat */
  int ConductHeat();                        /* Conduct Heat */
  Real ComputeConductionTimeStep(Real &dt); /* Estimate conduction time-step */

  /* FDM: functions for lightboson dark matter */
  int ComputeQuantumTimeStep(Real &dt); /* Estimate quantum time-step */
  /* Solver for Schrodinger Equation */
  int SchrodingerSolver(int nhy);

  /* Member functions for dealing with Cosmic Ray Diffusion */

  int ComputeAnisotropicCRDiffusion();  // Anisotropic CR Diffusion Method
  int ComputeCRDiffusion();             // Isotropic CR Diffusion Method
  int ComputeCRDiffusionTimeStep(Real &dt);
  int ComputeCRStreaming();  // Anisotropic CR Streaming Method
  int ComputeCRStreamingTimeStep(Real &dt);

  /* Baryons: Copy current solution to Old solution (returns success/fail)
    (for step #16) */

  int CopyBaryonFieldToOldBaryonField();
  int CopyBaryonFieldToOldBaryonField(bool copy_old_accel);
  static int CopyBaryonFieldToOldBaryonFieldBatch(grid *const grids[], int num_grids,
                                                  bool copy_old_accel = true);
  static bool PrepareCopyOldDeviceDescs(grid *const grids[], int num_grids, bool copy_old_accel,
                                        void *out_descs_vec);
  static void MarkCopyOldTimeBatch(grid *const grids[], int num_grids);
  int CopyOldBaryonFieldToBaryonField();

  /* Copy potential field to baryon potential for output purposes. */

  int CopyPotentialToBaryonField();

  /* Baryons: Update boundary according to the external boundary values
    (for step #16) */

  int SetExternalBoundaryValues(ExternalBoundary *Exterior);

  /* Baryons: solve hydro equations in this grid (returns: the fluxes of the
           subgrids in the argument).  Returns SUCCESS or FAIL.
    (for step #16) */

  int SolveHydroEquations(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                          int level);

  /* Baryons: return pointer to the BoundaryFluxes of this grid */

  fluxes *ReturnBoundaryFluxesPtr() const noexcept { return BoundaryFluxes; };
  int ReturnFluxDims(fluxes &f, int RefinementFactors[]);

  /* Baryons: prepare and clear the accumulated boundary fluxes for this grid.
    (for step #16) */

  void PrepareBoundaryFluxes();
  void ClearBoundaryFluxes();

  /* Baryons: projected solution in current grid to the grid in the
           argument which must have a lower resolution (i.e. downsample
           the current grid to the appropriate level).
    (for step #18) */

  int ProjectSolutionToParentGrid(grid &ParentGrid);
  static int ProjectSolutionToParentGridBatch(grid *const *Parents, grid *const *Subgrids,
                                              int npairs);
  static int ProjectBaryonSolutionToParentGridBatchGpu(grid *const *Parents, grid *const *Subgrids,
                                                       int npairs);
  static bool ExchangeAndProjectSolutionToParentDevice(int level, HierarchyEntry *Grids[],
                                                       int NumberOfGrids);

  /* Baryons: return boundary fluxes from this grid.  Downsample them to
           the refinement factors specified in the argument.
     Returns FAIL or SUCCESS.
    (for step #19) */

  int GetProjectedBoundaryFluxes(grid *ParentGrid, fluxes &ProjectedFluxes);

  /* Return the refinement factors as compared to the grid in the argument
   (integer version) (for step #19) */

  void ComputeRefinementFactors(grid *SubGrid, int RefinementFactors[]) {
    int dim;
    for (dim = 0; dim < GridRank; dim++)
      RefinementFactors[dim] = int(CellWidth[dim][0] / SubGrid->CellWidth[dim][0] + 0.5);
    for (dim = GridRank; dim < MAX_DIMENSION; dim++)
      RefinementFactors[dim] = 1;
  };

  /* Return the refinement factors as compared to the grid in the argument
   (float version) (for step #19) */

  void ComputeRefinementFactorsFloat(grid *SubGrid, Real Factors[]) {
    int dim;
    for (dim = 0; dim < GridRank; dim++)
      Factors[dim] = (*CellWidth[dim]) / (*(SubGrid->CellWidth[dim]));
    ;
    for (dim = GridRank; dim < MAX_DIMENSION; dim++)
      Factors[dim] = 1.0;
  };

  /* Baryons: Search for redundant overlap between two sets of fluxes (other
            and refined).  If found, set the refined fluxes equal to the
      initial fluxes so there will be no double corrections.(step #19) */

  void CorrectRedundantFluxes(fluxes *OtherFluxes, fluxes *InitialFluxes, fluxes *RefinedFluxes);

  /* Baryons: correct for better flux estimates produced by subgrids
           (i.e given the initial flux estimates and the subgrid flux
     estimates, correct the grid to account for the subgrid
     flux estimates).  Returns SUCCESS or FAIL.
    (for step #19) */

  int CorrectForRefinedFluxes(fluxes *InitialFluxes, fluxes *RefinedFluxes,
                              fluxes *BoundaryFluxesThisTimeStep, int SUBlingGrid,
                              TopGridData *MetaData);

  /* Baryons: add the fluxes pointed to by the argument to the boundary fluxes
            of this grid (sort of for step #16).  Note that the two fluxes
      must have the same size. */

  int AddToBoundaryFluxes(fluxes *BoundaryFluxesToBeAdded);

  /* set new time (time += dt)
    (step #21) */

  void SetTimeNextTimestep() { Time += dtFixed; };
  void SetTimePreviousTimestep() { Time -= dtFixed; };

  /* set time of this grid (used in setup) */

  void SetTime(FLOAT NewTime) { Time = NewTime; };

  /* set hydro parameters (used in setup) */

  void SetHydroParameters(Real co, int p1, int p2, int p3) {
    CourantSafetyNumber = co;
    PPMFlatteningParameter = p1;
    PPMDiffusionParameter = p2;
    PPMSteepeningParameter = p3;
  }

  /* Per-patch hp-refinement metadata accessors. */
  int GetLocalReconstructionOrder() const noexcept { return LocalReconstructionOrder; }
  void SetLocalReconstructionOrder(int order) noexcept { LocalReconstructionOrder = order; }
  int GetActiveGhostZones() const noexcept { return ActiveGhostZones; }
  void SetActiveGhostZones(int ng) noexcept { ActiveGhostZones = ng; }
  int GetEffectiveGhostZones() const noexcept { return EffectiveGhostZones; }
  void SetEffectiveGhostZones(int ng) noexcept { EffectiveGhostZones = ng; }
  Real GetSmoothnessMetric() const noexcept { return SmoothnessMetric; }
  void SetSmoothnessMetric(Real s) noexcept { SmoothnessMetric = s; }
  Real GetMaxSmoothnessMetric() const noexcept { return MaxSmoothnessMetric; }
  void SetMaxSmoothnessMetric(Real s) noexcept { MaxSmoothnessMetric = s; }
  Real GetTruncationErrorMetric() const noexcept { return TruncationErrorMetric; }
  void SetTruncationErrorMetric(Real e) noexcept { TruncationErrorMetric = e; }
  int ComputeHPSmoothnessAndOrder();
  Real ComputeHPGridWorkFactor() const noexcept;

  /* Problem-type-specific: compute approximate ratio of pressure
gradient force to gravitational force for one-zone collapse test. */

  int ComputeOneZoneCollapseFactor(Real *force_factor);

  /* Baryons: compute the pressure at the requested time. */

  int ComputePressure(FLOAT time, Real *pressure, Real MinimumSupportEnergyCoefficient = 0,
                      int IncludeCRs = 0);

  /* Baryons: compute the temperature. */

  int ComputeTemperatureField(Real *temperature, int IncludeCRs = 0);

  /* Baryons: compute the temperature at the requested time using
   Gadget equilibrium cooling. */

  int GadgetComputeTemperature(FLOAT time, Real *temperature);

  /* Baryons: compute the dust temperature. */

  int ComputeDustTemperatureField(Real *temperature, Real *dust_temperature);

  /* Baryons: compute X-ray emissivity in specified band. */

  int ComputeXrayEmissivity(Real *temperature, Real *xray_emissivity, Real keV1, Real keV2,
                            char *XrayFileName);

  /* Baryons: compute number density of ionized elements (just O7 and O8). */

  int ComputeElementalDensity(Real *temperature, Real *elemental_density, int Type);

  /* Baryons: compute the ratio of specific heats. */

  int ComputeGammaField(Real *GammaField);

  /* Baryons: compute the cooling time. */

  int ComputeCoolingTime(Real *cooling_time, int CoolingTimeOnly = FALSE);

  /* Baryons: compute cooling rate for user supplied data */

  int GrackleCustomCoolRate(int rank, int *dim, Real *cool_rate, Real *dens, Real *thrmeng,
                            Real *velx, Real *vely, Real *velz, Real *HIdens = NULL,
                            Real *HIIdens = NULL, Real *HeIdens = NULL, Real *HeIIdens = NULL,
                            Real *HeIIIdens = NULL, Real *edens = NULL, Real *HMdens = NULL,
                            Real *H2Idens = NULL, Real *H2IIdens = NULL, Real *DIdens = NULL,
                            Real *DIIdens = NULL, Real *HDIdens = NULL, Real *metaldens = NULL,
                            Real *kphHI = NULL, Real *kphHeI = NULL, Real *kphHeII = NULL,
                            Real *kdissH2I = NULL, Real *gamma = NULL);

  /* Baryons & DualEnergyFormalism: Restore consistency between total and
                                  internal energy fields. */

  int RestoreEnergyConsistency(int Region);

  /* Returns some grid info. */

  int ReturnGridInfo(int *Rank, int Dims[], FLOAT Left[], FLOAT Right[]);

  /* Subtracts kinetic component from total energy. */

  int ConvertTotalEnergyToGasEnergy();

  /* Sets the energy to provide Jean's level support (Zeus: returns coeff). */

  int SetMinimumSupport(Real &MinimumSupportEnergyCoefficient);

  /* Debugging support. */

  int DebugCheck(const char *message = "Debug");

  // -------------------------------------------------------------------------
  // Functions used for analysis
  //

  /* Calculate the angular momentum of a grid (given center). */

  int CalculateAngularMomentum(FLOAT Center[], Real AngularMomentum[], Real MeanVelocity[],
                               Real DMVelocity[], FLOAT CenterOfMass[], FLOAT DMCofM[]);

  /* Find and track density peaks. */

  int AnalyzeTrackPeaks(int level, int ReportLevel);

  /* Project some of the fields to a plane. */

  int ProjectToPlane(FLOAT ProjectedFieldLeftEdge[], FLOAT ProjectedFieldRightEdge[],
                     int ProjectedFieldDims[], Real *ProjectedField[], int ProjectionDimension,
                     int ProjectionSmooth, int NumberOfProjectedFields, int level,
                     int XrayUseLookupTable, Real XrayLowerCutoffkeV, Real XrayUpperCutoffkeV,
                     char *XrayFileName);

  int ProjectToPlane2(FLOAT ProjectedFieldLeftEdge[], FLOAT ProjectedFieldRightEdge[],
                      int ProjectedFieldDims[], Real *ProjectedField[], int ProjectionDimension,
                      int ProjectionSmooth, int NumberOfProjectedFields, int level,
                      int MetalLinesUseLookupTable, char *MetalLinesFilename);

  /* Set the fields to zero under the active region of the specified subgrid. */

  int ZeroSolutionUnderSubgrid(grid *Subgrid, int FieldsToZero, Real Value = 1.0,
                               int AllProcessors = FALSE, int IncludeGhostZones = FALSE);

  /* Convert the grid data to particle data for output. */

  int OutputAsParticleData(FLOAT RegionLeftEdge[], FLOAT RegionRightEdge[],
                           ListOfParticles *ParticleList[NUM_PARTICLE_TYPES], Real BaseRadius);

  /* Output star particles to a binary file */

  int OutputStarParticleInformation(FILE *StarFile);

  /* Return some information about the grid. */

  int CollectGridInformation(int &GridMemory, Real &GridVolume, int &NumberOfCells,
                             Real &AxialRatio, int &CellsTotal, int &Particles);

  /* Output grid information (for movie generation). */

  int OutputGridMovieData(FILE *Gridfptr, FILE *DMfptr, FILE *Starfptr, FLOAT RegionLeftEdge[],
                          FLOAT RegionRightEdge[], FLOAT WriteOutTime, int NumberOfPoints[3],
                          int NumberOfValuesPerPoint[3], char *PointValueNames[3][20],
                          Real BaseRadius);

  /* Output movie data (sequential format) */

  int WriteNewMovieData(FLOAT RegionLeftEdge[], FLOAT RegionRightEdge[], int RootResolution,
                        FLOAT StopTime, AMRHDF5Writer &AmiraGrid, int lastMovieStep,
                        int TopGridCycle, int WriteMe, int MovieTimestepCounter, int open,
                        FLOAT WriteTime, int alreadyopened[][MAX_DEPTH_OF_HIERARCHY] = NULL,
                        int NumberOfStarParticlesOnProcOnLvl[][MAX_DEPTH_OF_HIERARCHY] = NULL);

  int WriteNewMovieDataSeparateParticles(FLOAT RegionLeftEdge[], FLOAT RegionRightEdge[],
                                         FLOAT StopTime, AMRHDF5Writer &AmiraGrid,
                                         int lastMovieStep, int WriteMe, FLOAT WriteTime,
                                         int alreadyopened[], int NumberOfStarParticlesOnProc[]);

  int ReturnMovieTimestep() { return TimestepsSinceCreation; };

  /* Output tracer particle information (interpolated from baryon grid). */

  int TracerParticleOutputData(FILE *ptr, FLOAT WriteOutTime);

  // -------------------------------------------------------------------------
  // Functions for radiative cooling and multi-species rate equations
  //

  /* Handle the selection of cooling and chemistry modules */

  int MultiSpeciesHandler(Real dt_factor = Real(1.0), Real time_offset_frac = Real(0.5));

  /* Wrap the grackle chemistry solver. */

  int GrackleWrapper(Real dt_factor = Real(1.0), Real time_offset_frac = Real(0.5));
  static int GrackleWrapperCoupledBatch(grid *const *grids, int ngrids);

  /* Handle the selection of shock finding algorithm */

  int ShocksHandler();

  /* Solve the radiative cooling/heating equations  */

  int SolveRadiativeCooling(Real dt_factor = Real(1.0), Real time_offset_frac = Real(0.5));

  /* Solve the rate equations. */

  int SolveRateEquations(Real dt_factor = Real(1.0), Real time_offset_frac = Real(0.5));

  /* Solve the joint rate and radiative cooling/heating equations  */

  int SolveRateAndCoolEquations(int RTCoupledSolverIntermediateStep, Real dt_factor = Real(1.0),
                                Real time_offset_frac = Real(0.5));

  /* Compute densities of various species for RadiationFieldUpdate. */

  int RadiationComputeDensities(int level);

  // -------------------------------------------------------------------------
  // Functions for Gadget cooling

  /* Driving routine for Gadget equilibrium cooling */

  int GadgetCalculateCooling(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, int *in,
                             int *jn, int *kn, int *iexpand, hydro_method *imethod, int *idual,
                             int *idim, int *is, int *js, int *ks, int *ie, int *je, int *ke,
                             Real *dt, Real *aye, Real *fh, Real *utem, Real *uxyz, Real *uaye,
                             Real *urho, Real *utim, Real *gamma);

  /* Computes cooling time using gadget equilibrium cooling */

  int GadgetCoolingTime(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *cooltime,
                        int *in, int *jn, int *kn, int *iexpand, hydro_method *imethod, int *idual,
                        int *idim, int *is, int *js, int *ks, int *ie, int *je, int *ke, Real *dt,
                        Real *aye, Real *fh, Real *utem, Real *uxyz, Real *uaye, Real *urho,
                        Real *utim, Real *gamma);

  /* calculates abundances and rates using Gadget equilibrium cooling */

  void Gadgetfind_abundances_and_rates(Real logT, Real rho, Real *ne_guess);

  /* calculates temperature using Gadget equilibrium cooling */

  Real Gadgetconvert_u_to_temp(Real u, Real rho, Real *ne_guess);

  /* calculates cooling rates (not cooling time) using Gadget equilibrium cooling
   and gas temperature */

  Real GadgetCoolingRate(Real logT, Real rho, Real *nelec, Real redshift);

  /* wrapper for GadgetCoolingRate */

  Real Gadget_EquilibriumCooling(Real u_old, Real rho, Real dt, Real *ne_guess, Real *utem,
                                 Real *uxyz, Real *uaye, Real *urho, Real *utim, Real redshift);

  /* calculates cooling rate (not cooling time) using energy instead of temperature
   for Gadget equil. cooling */

  Real GadgetCoolingRateFromU(Real u, Real rho, Real *ne_guess, Real redshift);

  // Functions for shock finding
  //
  int FindShocks();
  int FindTempSplitShocks();
  int FindVelShocks();
  int FindVelSplitShocks();

  // -------------------------------------------------------------------------
  // Functions for grid (re)generation.
  //

  /* Remove un-needed arrays before rebuilding. */

  void CleanUp();

  /* Delete all the fields, but leave other grid data. */

  void DeleteAllFields();

  /* Delete all the fields except for the particle data */

  void DeleteAllButParticles();

  /* Delete all the baryon fields */

  void DeleteBaryonFields();

  /* Sum particle mass flagging fields into ProcessorNumber if particles
   aren't local. */

  int SetParticleMassFlaggingField(int level = -1, int ParticleMassMethod = -1,
                                   int MustRefineMethod = -1, int *SendProcs = NULL,
                                   int NumberOfSends = 0);
  void ClearParticleMassFlaggingField(void);

  /* Clear mass flagging field (gg #1) */

  void ClearMassFlaggingField();

  /* Clear boolean flagging field (gg #0) */

  void ClearFlaggingField();

  /* Set boolean flagging field */

  int SetFlaggingField(int &NumberOfFlaggedCells, int level);

  /* Set flagging field from refine regions */

  int SetFlaggingFieldMultiRefineRegions(int level);

  /* Delete flagging field */

  void DeleteFlaggingField();

  /* Particles: deposit particles living in this grid into the Mass Flagging
             field (gg #2) */

  void DepositParticlesToMassFlaggingField() {};

  /* Particles: deposit particles to particle mass flagging field. */

  int DepositMustRefineParticles(int pmethod, int level, bool KeepFlaggingField);

  /* baryons: add baryon density to mass flaggin field (so the mass flagging
            field contains the mass in the cell (not the density)
            (gg #3) */

  int AddFieldMassToMassFlaggingField();

  /* Flag all points where we are forbidding refinement from a color field */

  int FlagCellsToAvoidRefinement();

  /* Flag all points in a region where refinement is not needed */

  int FlagCellsToAvoidRefinementRegion(int level);

  /* Flag all points that require refining  (and delete Mass Flagging Field).
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  int FlagCellsToBeRefinedByMass(int level, int method, int RestrictFlag);

  /* Flag all points that require refining by their slope.
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  int FlagCellsToBeRefinedBySlope();

  /* Flag all points that require refining by their slope.
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  int FlagCellsToBeRefinedBySecondDerivative();

  /* Flag all points that require refinging by the presence of shocks.
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  int FlagCellsToBeRefinedByShocks(bool hot_shock_mode = false);

  /* Flag all points based on the Mach number of the shock. */

  int FlagCellsToBeRefinedByShockwaves(int level);

  /* Flag all points that require refining by the Jean's length criterion. */

  int FlagCellsToBeRefinedByJeansLength();

  /* Flag all points that require refining by the total Jean's length criterion. (Tom Abel 10/2010) */

  int FlagCellsToBeRefinedByTotalJeansLength();

  /* Flag all points that require refining by the Resistive Scale length criterion.
   abs(B)/abs(curl(B)) should be larger than cell size*/

  int FlagCellsToBeRefinedByResistiveLength();

  /* Flag all points that require refining by Shear. */

  int FlagCellsToBeRefinedByShear();

  /* Flag all cells for which tcool < dx/sound_speed. */

  int FlagCellsToBeRefinedByCoolingTime();

  /* Flag particles within the MustRefineParticles region as MustRefine Particles */
  int MustRefineParticlesFlagInRegion();

  /* Flag MustRefine Particles from list */

  int MustRefineParticlesFlagFromList();

  /* Flag all cells which are within a user-specified refinement region. */

  int FlagCellsToBeRefinedByMustRefineRegion(int level);

  /* Flag all cells which are above a user-specified metallicity. */

  int FlagCellsToBeRefinedByMetallicity(int level);

  /* Flag all cells which have more than a specified metal mass */

  int FlagCellsToBeRefinedByMetalMass(int level);

  /* Inherit properties (rank, baryon field types, etc.) from ParentGrid
   (gg # 5,6) */

  void InheritProperties(grid *ParentGrid);

  /* set the grid dimensions, left, right edges and cell quantities based
   on arguments (gg #5,6) */

  void PrepareGrid(int Rank, int Dimensions[], FLOAT LeftEdge[], FLOAT RightEdge[],
                   int NumParticles);

  /* Allocates space for grids (dims and NumberOfBaryonFields must be set). */

  void AllocateGrids();

  /* set the grid derived quantites (CellLeftEdge, CellWidth & BoundaryFluxes) */

  void PrepareGridDerivedQuantities();

  /* baryons: interpolate field values from the Parent Grid (gg #6).
            Returns SUCCESS or FAIL. */

  int InterpolateFieldValues(grid *ParentGrid, LevelHierarchyEntry *OldFineLevel,
                             TopGridData *MetaData);
  static int InterpolateFieldValuesBatch(HierarchyEntry *Subgrids[], const int *local_indices,
                                         int count, LevelHierarchyEntry *OldFineLevel,
                                         TopGridData *MetaData);
  static int InterpolateFieldValuesCrossRankBatch(HierarchyEntry *Subgrids[], int subgrid_count,
                                                  LevelHierarchyEntry *OldFineLevel,
                                                  TopGridData *MetaData);

  /* Interpolate one radiation field.  Based on InterpolateFieldValues
   but removed all of the conservative stuff. */

  int InterpolateRadiationFromParent(grid *ParentGrid, int Field);

  /* baryons: check for coincident zones between grids & copy if found.
            (correctly includes periodic boundary conditions). */

  int CheckForOverlap(grid *OtherGrid, boundary_type LeftFaceBoundaryCondition[],
                      boundary_type RightFaceBoundaryCondition[],
                      int (grid::*CopyFunction)(grid *OtherGrid, FLOAT EdgeOffset[]));

  /* baryons: check for subgrids adjacent to external boundary with reflecting BCs. */

  int CheckForExternalReflections(
      boundary_type LeftFaceBoundaryCondition[], boundary_type RightFaceBoundaryCondition[],
      enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

  /* David Collins flux correction - July 2005 */
  int CheckForSharedFace(grid *OtherGrid, boundary_type LeftFaceBoundaryCondition[],
                         boundary_type RightFaceBoundaryCondition[]);

  int CheckForSharedFaceHelper(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* baryons: check for overlap between grids & return TRUE if it exists
            (correctly includes periodic boundary conditions). */

  int CheckForPossibleOverlap(grid *OtherGrid, boundary_type LeftFaceBoundaryCondition[],
                              boundary_type RightFaceBoundaryCondition[]);
  int CheckForPossibleOverlapHelper(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* baryons: copy coincident zone from the (old) grid in the argument
            (gg #7).  Return SUCCESS or FAIL. */

  int CopyZonesFromGrid(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION],
                        enzo::amr::BoundaryFieldTarget target);
  int CopyZonesFromGrid(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION]);
  int CopyAccelerationZonesFromGrid(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION]);
  int CopyZonesFromGridFields(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION],
                              int FieldStart, int FieldEnd);
  struct LocalCopyPair {
    grid *src;
    grid *dst;
  };
  static int CopyZonesFromOldGridsBatchDevice(const LocalCopyPair *pairs, int count);
  static int CopyZonesFromOldGridsBatch(const LocalCopyPair *local_pairs, int local_count,
                                        const LocalCopyPair *remote_pairs, int remote_count);

  int CopyActiveZonesFromGrid(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION],
                              int SendField);

  /* gravity: copy coincident potential field zones from grid in the argument
            (gg #7).  Return SUCCESS or FAIL. */

  int CopyPotentialField(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION]);
  static void BeginCopyPotentialBatch();
  static int FlushCopyPotentialBatch();

  /* Returns whether or not the subgrids of this grid are static. */

  int AreSubgridsStatic() { return SubgridsAreStatic; };

  /* Check the energy conservation. */

  int ComputeEnergy(Real EnergySum[]);

  /* These two routines add grids to the chaining mesh used in the
   FastSiblingLocator method and use the chaining mesh to find
   possible siblings. */

  int FastSiblingLocatorAddGrid(ChainingMeshStructure *mesh);

  int FastSiblingLocatorFindSiblings(ChainingMeshStructure *mesh, SiblingGridList *list,
                                     boundary_type LeftBoundaryCondition[],
                                     boundary_type RightBoundaryCondition[]);

  void PrintBaryonFieldValues(int field, int index) {
    enzo::print(stdout, "Baryonfield[field = {}][index = {}] = {:g}\n", field, index,
                BaryonField[field][index]);
  };

  // -------------------------------------------------------------------------
  // Functions for use with gravity.
  //

  /* Set the gravity boundary type of a grid. */

  void SetGravityParameters(gravity_boundary_type Boundary) { GravityBoundaryType = Boundary; };
  gravity_boundary_type ReturnGravityBoundaryType() { return GravityBoundaryType; };

  /* Gravity: Initialize, the gravitating Mass Field
    (for steps #5, #6). */

  int InitializeGravitatingMassField(int RefinementFactor);

  /* Gravity: Initialize, the particle component of the mass field. */

  int InitializeGravitatingMassFieldParticles(int RefinementFactor);

  /* Gravity: allocate & clear the GravitatingMassField. */

  int ClearGravitatingMassField();

  /* Gravity & baryons: Copy the parent density field to the extra boundary
      region of GravitatingMassField (if any). */

  int CopyParentToGravitatingFieldBoundary(grid *ParentGrid);

  /* Gravity & Particles: allocate & clear the GravitatingMassFieldParticles. */

  int ClearGravitatingMassFieldParticles();

  /* Generic deposit particles/grids to grid (either GravitatingMassField or
   GravitatingMassFieldParticles depending on the value of DepositField). */

  int DepositPositions(FLOAT *Positions[], Real *Mass, int Number, int DepositField);

  /* deposit particles/grids to grid (if they are on the grid). */

  /* int DepositPositionsEdgeOff(float *Positions[], float *Mass, int Number);*/

  /* Gravity: Difference potential to get acceleration field. */

  int ComputeAccelerationField(int DifferenceType, int level);

  /* Gravity: Interpolate accelerations from other grid. */

  int InterpolateAccelerations(grid *FromGrid);

  /* Gravity: Compute particle and grid accelerations. */

  int ComputeAccelerations(int level);

  /* Particles: add overlapping ParticleMassField to Target's
   GravitatingMassField. */

  int CopyOverlappingMassField(grid *TargetGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* Gravity: Allocate and make initial guess for PotentialField. */

  int PreparePotentialField(grid *ParentGrid);

  /* Gravity: Allocate and make initial guess for PotentialField. */

  int SolveForPotential(int level, FLOAT PotentialTime = -1);
  int PreparePotentialRHS(FLOAT PotentialTime, Real *out_rhs, Real &out_tol);
  int SolveForPotentialWithRHS(int level, Real *rhs, Real tol_dim);
  static int SolveForPotentialBatchWithRHS(grid *Grids[], Real *const rhs_ptrs[], const Real tols[],
                                           int NumberOfGrids, int level);
  static int SolveForPotentialBatch(grid *Grids[], int NumberOfGrids, int level,
                                    FLOAT PotentialTime = -1);
  static int SolveForPotentialIterativeBatch(grid *Grids[], int NumberOfGrids, int level,
                                             FLOAT PotentialTime, int NumIterations,
                                             const void *pot_dests, int num_pot_dests,
                                             const void *pot_overlaps, int num_pot_overlaps,
                                             int max_pot_shell);

  /* Gravity: Prepare the Greens Function. */

  int PreparePeriodicGreensFunction(region *GreensRegion);

  /* Gravity: Copy potential/density into/out of FFT regions. */

  int PrepareFFT(region *InitialRegion, int Field, int DomainDim[]);
  int FinishFFT(region *InitialRegion, int Field, int DomainDim[]);

  /* Gravity: set the potential boundary for isolated BC's */

  int SetIsolatedPotentialBoundary(bool external_only = false);

  /* Gravity: Set the external acceleration fields. */

  int ComputeAccelerationFieldExternal();

  /* Gravity: Set the external acceleration fields from external potential. */

  int ComputeAccelerationsFromExternalPotential(int DifferenceType, Real *ExternalPotential,
                                                Real *Field[]);

  /* Gravity: Add fixed, external potential to baryons & particles. */

  int AddExternalPotentialField(Real *field);

  /* Particles + Gravity: Clear ParticleAccleration. */

  int ClearParticleAccelerations();

  /* Baryons + Gravity: Interpolate the AccelerationField in FromGrid to
             AccelerationFieldForCells at the GridPositions in this grid. */

  int InterpolateGridPositions(grid *FromGrid);

  /* Particles + Gravity: Interpolate the AccelerationField in FromGrid to
             ParticleAcceleration at the ParticlePositions in this grid. */

  int InterpolateParticlePositions(grid *FromGrid, int DifferenceType,
                                   bool allow_replicated_source = false);

  /* Generic routine for interpolating particles/grid. */

  int InterpolatePositions(FLOAT *Positions[], int dim, Real *Field, int Number,
                           FLOAT LeftEdgeOffset = FLOAT(0.0), bool allow_replicated_source = false);

  /* Gravity: Delete GravitatingMassField. */

  void DeleteGravitatingMassField() { this->ReleaseGravMassSlab(); };

  /* Gravity: Init GravitatingMassField. */

  void InitGravitatingMassField(int size) { this->AllocateGravMassSlab(size, false); }

  /* Gravity */

  int ReturnGravitatingMassFieldDimension(int dim) { return GravitatingMassFieldDimension[dim]; }
  FLOAT ReturnGravitatingMassFieldLeftEdge(int dim) const {
    return GravitatingMassFieldLeftEdge[dim];
  }
  FLOAT ReturnGravitatingMassFieldCellSize() const { return GravitatingMassFieldCellSize; }
  int ReturnGravitatingMassFieldParticlesDimension(int dim) const noexcept {
    return GravitatingMassFieldParticlesDimension[dim];
  }
  FLOAT ReturnGravitatingMassFieldParticlesLeftEdge(int dim) const noexcept {
    return GravitatingMassFieldParticlesLeftEdge[dim];
  }
  FLOAT ReturnGravitatingMassFieldParticlesCellSize() const noexcept {
    return GravitatingMassFieldParticlesCellSize;
  }

  /* Gravity: Delete AccelerationField. */

  void DeleteAccelerationField() {
    if (!enzo::amr::any_gravity_source_active(SelfGravity, UniformGravity, PointSourceGravity,
                                              DiskGravity, ExternalGravity))
      return;
    this->ReleaseAccelSlab();
  };

  /* Gravity: deposit baryons into target GravitatingMassField. */

  int DepositBaryons(grid *TargetGrid, FLOAT DepositTime);

  // -------------------------------------------------------------------------
  // Functions for accessing various grid-based information
  //
  int GetGridRank() { return GridRank; }
  int ReturnPPMDiffusionParameter() const { return PPMDiffusionParameter; }
  int ReturnPPMFlatteningParameter() const { return PPMFlatteningParameter; }
  int ReturnPPMSteepeningParameter() const { return PPMSteepeningParameter; }
  int GetGridDimension(int Dimension) { return GridDimension[Dimension]; }
  int GetActiveDimension(int Dimension) {
    return GridEndIndex[Dimension] - GridStartIndex[Dimension] + 1;
  }
  int GetGridStartIndex(int Dimension) { return GridStartIndex[Dimension]; }
  int GetGridEndIndex(int Dimension) { return GridEndIndex[Dimension]; }
  int GetActiveSize() {
    int dim, size;
    for (dim = 0, size = 1; dim < GridRank; dim++) {
      size *= GridEndIndex[dim] - GridStartIndex[dim] + 1;
    }
    return size;
  }
  int GetGridSize() {
    int dim, size;
    for (dim = 0, size = 1; dim < GridRank; dim++)
      size *= GridDimension[dim];
    return size;
  }
  FLOAT GetGridLeftEdge(int Dimension) { return GridLeftEdge[Dimension]; }
  FLOAT GetGridRightEdge(int Dimension) { return GridRightEdge[Dimension]; }
  FLOAT GetCellWidth(int Dimension, int index) { return CellWidth[Dimension][index]; }
  FLOAT GetCellWidthSafe(int Dimension) const noexcept {
    return (Dimension >= 0 && Dimension < MAX_DIMENSION && CellWidth[Dimension] != NULL)
               ? CellWidth[Dimension][0]
               : FLOAT(0);
  }
  FLOAT GetCellLeftEdge(int Dimension, int index) { return CellLeftEdge[Dimension][index]; }

  int PrepareBoundaryMassFluxFieldNumbers();
  int ComputeDomainBoundaryMassFlux(Real *allgrid_BoundaryMassFluxContainer, TopGridData *MetaData);

#ifdef TRANSFER
  // -------------------------------------------------------------------------
  // Functions for use with coupled radiation-hydrodynamics solver.
  //
  void SetMaxRadiationDt(Real MaxRadDt) { MaxRadiationDt = MaxRadDt; }
#endif

  // -------------------------------------------------------------------------
  // Functions for accessing specific baryon fields
  // (all sources combined in the file Grid_AccessBaryonFields.C)
  //
  Real *AccessDensity();
  Real *AccessTotalEnergy();
  Real *AccessGasEnergy();
  Real *AccessVelocity1();
  Real *AccessVelocity2();
  Real *AccessVelocity3();
  Real *AccessElectronDensity();
  Real *AccessHIDensity();
  Real *AccessHIIDensity();
  Real *AccessHeIDensity();
  Real *AccessHeIIDensity();
  Real *AccessHeIIIDensity();
  Real *AccessHMDensity();
  Real *AccessH2IDensity();
  Real *AccessH2IIDensity();
  Real *AccessDIDensity();
  Real *AccessDIIDensity();
  Real *AccessHDIDensity();
  Real *AccessSNColour();
  Real *AccessMetallicity();
  Real *AccessExtraType0();
  Real *AccessExtraType1();
  Real *AccessKPhHI();
  Real *AccessPhotoGamma();
  Real *AccessKPhHeI();
  Real *AccessGammaHeI();
  Real *AccessKPhHeII();
  Real *AccessGammaHeII();
  Real *AccessKDissH2I();
  Real *AccessKPhHM();
  Real *AccessKDissH2II();
  Real *AccessGravPotential();
  Real *AccessAcceleration0();
  Real *AccessAcceleration1();
  Real *AccessAcceleration2();
  Real *AccessRadPressure0();
  Real *AccessRadPressure1();
  Real *AccessRadPressure2();
  Real *AccessEmissivity0();
  Real *AccessRadiationFrequency0();
  Real *AccessRadiationFrequency1();
  Real *AccessRadiationFrequency2();
  Real *AccessRadiationFrequency3();
  Real *AccessRadiationFrequency4();
  Real *AccessRadiationFrequency5();
  Real *AccessRadiationFrequency6();
  Real *AccessRadiationFrequency7();
  Real *AccessRadiationFrequency8();
  Real *AccessRadiationFrequency9();

  // -------------------------------------------------------------------------
  // Functions for accessing top-grid parallelism information
  // (note: information only available/valid for this level)
  //

  /* Processor layout: get and set the number of procs in each
   dim within the cartesian processor grid
   (1-based, i.e. {1 1 1} defines a single-processor layout) */
  int GetProcessorLayout(int Dimension) { return ProcLayout[Dimension]; }
  // Set the 1-based MPI rank count (> 0) along Dimension in ProcLayout; logs on invalid input.
  void SetProcessorLayout(int Dimension, int procs) {
    if (Dimension < 0 || Dimension > MAX_DIMENSION)
      enzo::print(stderr, "SetProcessorLayout: invalid Dimension.\n");
    else if (procs > 0)
      ProcLayout[Dimension] = procs;
    else
      enzo::print(stderr, "SetProcessorLayout: invalid procs value.\n");
  }

  /* Processor location: get and set the location of this grid's proc
   within the cartesian processor grid defined in ProcLayout
   (0-based, i.e. {0 0 0} defines the 1st proc in each dimension) */
  int GetProcessorLocation(int Dimension) { return ProcLocation[Dimension]; }
  // Set this grid's 0-based Cartesian rank coordinate along Dimension; logs on invalid input.
  void SetProcessorLocation(int Dimension, int location) {
    if (Dimension < 0 || Dimension > MAX_DIMENSION)
      enzo::print(stderr, "SetProcessorLocation: invalid Dimension.\n");
    else if (location >= 0)
      ProcLocation[Dimension] = location;
    else
      enzo::print(stderr, "SetProcessorLocation: invalid location.\n");
  }

  /* Processor neighbors: get and set the grid IDs (not MPI process IDs) of this
   grid's neighbors within the cartesian processor grid defined in ProcLayout.
     Get... returns the {left=0,right=1} neighbor grid ID in a given dim
     Set... provides access to set neighbor information into the grid */
  int GetProcessorNeighbors(int Dimension, int LR) { return ProcNeighbors[Dimension][LR]; }
  // Set the neighbor grid ID (not MPI rank) on face LR (0=left, 1=right) along Dimension.
  // Logs to stderr and leaves ProcNeighbors unchanged on out-of-range inputs.
  void SetProcessorNeighbors(int Dimension, int LR, int NBid) {
    if (Dimension < 0 || Dimension > MAX_DIMENSION)
      enzo::print(stderr, "SetProcessorNeighbors: invalid Dimension.\n");
    else if (LR < 0 || LR > 1)
      enzo::print(stderr, "SetProcessorNeighbors: invalid neighbor.\n");
    else if (NBid >= 0)
      ProcNeighbors[Dimension][LR] = NBid;
    else
      enzo::print(stderr, "SetProcessorNeighbors: invalid grid ID.\n");
  }

  // -------------------------------------------------------------------------
  // Functions for use with particles.
  //

  /* Particles: Deposit particles in the specified field (DepositField) of the
              TargetGrid at the given time. */

  int DepositParticlePositions(grid *TargetGrid, FLOAT DepositTime, int DepositField);

  int DepositParticlePositionsLocal(FLOAT DepositTime, int DepositField, bool BothFlags);

  /* Particles: add overlapping ParticleMassField to Target's
   GravitatingMassField. */

  int AddOverlappingParticleMassField(grid *TargetGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* Particles: Apply particle acceleration to velocity for particles in this
              grid
    (for step #9) */

  int UpdateParticleVelocity(Real TimeStep);

  /* Particles: Update particle positions (push)
    (for step #13) */

  int UpdateParticlePosition(Real TimeStep, int OffProcessorUpdate = FALSE);
  int UpdateParticlePositionsFused(Real TimeStep);

  /* Particles: Compact marked/deleted particles or ingest births from a temporary grid. */

  int CompactMarkedParticles();
  int IngestNewParticlesFromTempGrid(grid *TempGrid);

  /* Reallocate active particle acceleration. Useful when a particle
     is created in an adjacent grid after a merger. Needed when this
     happens when multiple timesteps are taken between RebuildHierarchy
     calls, which reallocates it in that case. */

  void ReallocateActiveParticleAcceleration() {
    if (!((SelfGravity || UniformGravity || PointSourceGravity)))
      return;
    if (MyProcessorNumber != ProcessorNumber)
      return;
    for (int dim = 0; dim < GridRank + ComputePotential; dim++) {
      if (ActiveParticleAcceleration[dim] != NULL) {
        delete[] ActiveParticleAcceleration[dim];
        ActiveParticleAcceleration[dim] = NULL;
      }
    }
    // Will be recalculated in the next timestep
    if (NumberOfActiveParticles > 0) {
      for (int dim = 0; dim < GridRank + ComputePotential; dim++) {
        ActiveParticleAcceleration[dim] = new Real[NumberOfActiveParticles];
        for (int i = 0; i < NumberOfActiveParticles; i++) {
          ActiveParticleAcceleration[dim][i] = 0.0;
        }
      }
    }
  };

  /* Particles: delete accleration fields. */

  void DeleteParticleAcceleration() {
    if (!((SelfGravity || UniformGravity || PointSourceGravity)))
      return;
    this->ReleaseParticleAccelSlab();
    for (int dim = 0; dim < GridRank + ComputePotential; dim++) {
      delete[] ActiveParticleAcceleration[dim];
      ActiveParticleAcceleration[dim] = NULL;
    }
  };

  /* Particles & Gravity: Delete GravitatingMassField. */

  void DeleteGravitatingMassFieldParticles() {
    this->ReleaseGravMassParticlesSlab();
    GravitatingMassFieldParticlesCellSize = FLOAT_UNDEFINED;
  };

  /* Particles: return number of particles. */

  int ReturnNumberOfParticles() { return NumberOfParticles; };
  int ReturnNumberOfActiveParticles() { return NumberOfActiveParticles; };
  int ReturnNumberOfActiveParticlesOfThisType(int ActiveParticleIDToFind);
  ActiveParticleList<ActiveParticleType> &ReturnActiveParticles() {
    return Act\
iveParticles;
  };

  int ReturnNumberOfStarParticles(void);

  /* Particles: set number of particles. */

  void SetNumberOfParticles(int num) { NumberOfParticles = num; };
  void SetNumberOfActiveParticles(int num) { NumberOfActiveParticles = num; };
  void SetActiveParticleTypeCounts(int type, int count) { ActiveParticleTypeCount[type] = count; };

  static std::uint64_t NewStarScanDirtyGen() noexcept {
    return NewStarScanDirtyGen_.load(std::memory_order_relaxed);
  }
  static std::uint64_t NewStarMutationGen() noexcept {
    return NewStarMutationGen_.load(std::memory_order_relaxed);
  }
  static std::uint64_t StarParticlesDirtyGen() noexcept {
    return StarParticlesDirtyGen_.load(std::memory_order_relaxed);
  }
  bool ReturnNewStarScanDirty() const noexcept { return NewStarScanDirty; };
  void MarkNewStarScanDirty() noexcept {
    NewStarMutationGen_.fetch_add(1, std::memory_order_relaxed);
    if (!NewStarScanDirty) {
      NewStarScanDirty = true;
      NewStarScanDirtyGen_.fetch_add(1, std::memory_order_relaxed);
    }
  };
  void MarkNewStarScanDirtyFromCtor() noexcept {
    if (!NewStarScanDirty) {
      NewStarScanDirty = true;
      NewStarScanDirtyGen_.fetch_add(1, std::memory_order_relaxed);
    }
  };
  void ClearNewStarScanDirty() noexcept { NewStarScanDirty = false; };
  bool ReturnStarParticlesDirty() const noexcept { return StarParticlesDirty; };
  void MarkStarParticlesDirty() noexcept {
    if (!StarParticlesDirty) {
      StarParticlesDirty = true;
      StarParticlesDirtyGen_.fetch_add(1, std::memory_order_relaxed);
    }
  };
  void ClearStarParticlesDirty() noexcept { StarParticlesDirty = false; };
  bool ReturnHasNewParticlesForIndex() const noexcept { return HasNewParticlesForIndex; };
  void MarkHasNewParticlesForIndex() noexcept { HasNewParticlesForIndex = true; };
  void ClearHasNewParticlesForIndex() noexcept { HasNewParticlesForIndex = false; };
  int ReturnRecordedNumberOfParticles() const noexcept { return RecordedNumberOfParticles; };
  void SetRecordedNumberOfParticles(int num) noexcept { RecordedNumberOfParticles = num; };

  /* Particles: delete particle fields and set null. */

  void DeleteParticles() { this->ReleaseParticleSlab(); };

  void DeleteActiveParticles() {
    NumberOfActiveParticles = 0;
    this->ActiveParticles.clear();
  }

  void CorrectActiveParticleCounts() { NumberOfActiveParticles = ActiveParticles.size(); }

  /* Particles: allocate new particle fields. */

  void AllocateNewParticles(int NumberOfNewParticles) {
    this->AllocateParticleSlab(NumberOfNewParticles);
  };

  /* Particles: Copy pointers passed into into grid. */

  void SetParticlePointers(Real *Mass, PINT *Number, int *Type, FLOAT *Position[], Real *Velocity[],
                           Real *Attribute[]) {
    if (IsStoreBackedParticleSlice()) {
      this->DetachFromParticleStoreForStandaloneRebind();
    }
    ParticleMass = Mass;
    ParticleNumber = Number;
    ParticleType = Type;
    for (int dim = 0; dim < GridRank; dim++) {
      ParticlePosition[dim] = Position[dim];
      ParticleVelocity[dim] = Velocity[dim];
    }
    for (int i = 0; i < NumberOfParticleAttributes; i++)
      ParticleAttribute[i] = Attribute[i];
    MarkNewStarScanDirty();
    MarkStarParticlesDirty();
    if (!IsSlabOwnedParticlePtr(Mass)) {
      DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);
    } else {
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kParticles);
    }
  };

  /* Particles: Set new star particle index. */

  void CountUnindexedParticles(int &NewStarCount, int &NewOtherCount);
  void SetNewParticleIndex(PINT &NumberCount1, PINT &NumberCount2, PINT &NextID);
  void SetNewActiveParticleIndex(PINT &NumberCount);

  /* Particles: Set new star particle index. - Old version */

  void SetNewParticleIndexOld(int &NumberCount, int BaseNumber) {
    for (int n = 0; n < NumberOfParticles; n++)
      if (ParticleNumber[n] == INT_UNDEFINED)
        ParticleNumber[n] = BaseNumber + NumberCount++;
  };

  /* Particles: Add given number to particle index. */

  void AddToParticleNumber(PINT *Count) {
    if (MyProcessorNumber == ProcessorNumber)
      for (int n = 0; n < NumberOfParticles; n++)
        ParticleNumber[n] += *Count;
    *Count += NumberOfParticles;
  }

  // Sum ParticleMass * dx^3 (code mass) over local PARTICLE_TYPE_MUST_REFINE particles.
  // Assumes cubic cells of width CellWidth[0][0]; returns 0 on non-owning ranks.
  Real ReturnTotalSinkMass() {
    Real total = 0;
    double dx3 = CellWidth[0][0] * CellWidth[0][0] * CellWidth[0][0];
    if (MyProcessorNumber == ProcessorNumber)
      for (int n = 0; n < NumberOfParticles; n++)
        if (ParticleType[n] == PARTICLE_TYPE_MUST_REFINE)
          total += ParticleMass[n] * dx3;
    return total;
  };

  /* Particles: return particle type (1 - dm, 2 - star).   Note that this
   has now been superceded by a real particle type field. */

  int ReturnParticleType(int index) {
    if (NumberOfParticleAttributes > 0 && StarParticleCreation > 0)
      if (ParticleAttribute[0][index] > 0)
        return PARTICLE_TYPE_STAR;
    return PARTICLE_TYPE_DARK_MATTER;
  }

  /* Particles: set mass of merged particles to be -1 */

  void RemoveMergedParticles(ParticleEntry *List, const int &Size, int *Flag);

  int CheckGridBoundaries(FLOAT *Position);

  /* Particles: sort particle data in ascending order by number (id) or type. */

  void SortParticlesByNumber();
  void SortActiveParticlesByNumber();
  void SortParticlesByType();

  int CreateParticleTypeGrouping(hid_t ptype_dset, hid_t ptype_dspace, hid_t parent_group,
                                 hid_t file_id);

  // -------------------------------------------------------------------------
  // Communication functions
  //

  /* Set grid's processor number. */

  void SetProcessorNumber(int Proc) { ProcessorNumber = Proc; };

  /* Return grid's processor number. */

  int ReturnProcessorNumber() { return ProcessorNumber; }

  /* Performance counters for load balancing */

  void ResetCost(void) {
    for (int i = 0; i < MAX_COMPUTE_TIMERS; i++)
      ObservedCost[i] = 0.0;
  }
  void ResetCost(int i) { ObservedCost[i] = 0.0; }
  Real ReturnCost(int i) { return ObservedCost[i]; }
  void SetCost(Real a, int i) { ObservedCost[i] = a; }
  Real ReturnEstimatedCost(int i) { return EstimatedCost[i]; }
  void SetEstimatedCost(Real a, int i) { EstimatedCost[i] = a; }
  void AddToCost(int i, double a) {
    if (MyProcessorNumber == ProcessorNumber)
      ObservedCost[i] += a;
  }
  float GetLoadBalanceStiffnessEta() const noexcept { return LoadBalanceStiffnessEta; }
  float GetLoadBalanceStiffnessVar() const noexcept { return LoadBalanceStiffnessVar; }
  void SetLoadBalanceStiffness(float eta, float var) noexcept {
    LoadBalanceStiffnessEta = eta;
    LoadBalanceStiffnessVar = var;
  }
  double GetLoadBalanceHostPhysSec() const noexcept { return LoadBalanceHostPhysSec; }
  void AddLoadBalanceHostPhysSec(double sec) noexcept {
    if (sec > 0.0) {
      LoadBalanceHostPhysSec += sec;
    }
  }
  std::uint32_t GetLoadBalanceGpuWarpSubsteps() const noexcept {
    return LoadBalanceGpuWarpSubsteps;
  }
  void AddLoadBalanceGpuWarpSubsteps(std::uint32_t w) noexcept { LoadBalanceGpuWarpSubsteps += w; }
  std::int64_t GetLoadBalanceSubsphereCells() const noexcept { return LoadBalanceSubsphereCells; }
  void AddLoadBalanceSubsphereCells(std::int64_t c) noexcept {
    if (c > 0) {
      LoadBalanceSubsphereCells += c;
    }
  }
  void ResetLoadBalanceSubcycleMetrics() noexcept {
    LoadBalanceHostPhysSec = 0.0;
    LoadBalanceGpuWarpSubsteps = 0u;
    LoadBalanceSubsphereCells = 0;
  }
  // Seed this child grid's per-timer ObservedCost and EstimatedCost by scaling Parent's
  // recorded and estimated costs linearly by total grid cell count (including ghost zones).
  // Stores FLOAT_UNDEFINED for timers with non-positive parent cost; owning rank only.
  void SetParentCost(grid *Parent) {
    if (MyProcessorNumber == ProcessorNumber) {
      const Real parent_size = static_cast<Real>(Parent->GetGridSize());
      const Real this_size = static_cast<Real>(this->GetGridSize());
      for (int i = 0; i < MAX_COMPUTE_TIMERS; i++) {
        if (Parent->ReturnCost(i) > 0) {
          this->ParentCostPerCell[i] = Parent->ReturnCost(i) / parent_size;
          this->ObservedCost[i] = this->ParentCostPerCell[i] * this_size;
        } else {
          this->ParentCostPerCell[i] = FLOAT_UNDEFINED;
          this->ObservedCost[i] = FLOAT_UNDEFINED;
        }
        if (Parent->ReturnEstimatedCost(i) > 0) {
          this->ParentEstimatedCostPerCell[i] = Parent->ReturnEstimatedCost(i) / parent_size;
          this->EstimatedCost[i] = this->ParentEstimatedCostPerCell[i] * this_size;
        } else {
          this->ParentEstimatedCostPerCell[i] = FLOAT_UNDEFINED;
          this->EstimatedCost[i] = FLOAT_UNDEFINED;
        }
      }
    }
  }

  /* Send a region from a real grid to a 'fake' grid on another processor. */

  int CommunicationSendRegion(grid *ToGrid, int ToProcessor, int SendField, int NewOrOld,
                              int RegionStart[], int RegionDim[], bool PreblendHighOrder = false,
                              Real BlendCoef1 = Real(0.0), Real BlendCoef2 = Real(1.0));

  /* Send a region from a 'fake' grid to a real grid on another processor. */

  int CommunicationReceiveRegion(grid *ToGrid, int ToProcessor, int SendField, int NewOrOld,
                                 int RegionStart[], int RegionDim[], int IncludeBoundary);

  /* Move a grid from one processor to another. */

  int CommunicationMoveGrid(int ToProcessor, int MoveParticles = TRUE, int DeleteAllFields = TRUE,
                            int MoveSubgridMarker = FALSE);
  int CommunicationMoveGrid1(int ToProcessor);
  int CommunicationMoveGrid2(int ToProcessor, int MoveParticles = TRUE);

  /* Send particles from one grid to another. */

  int CommunicationSendParticles(grid *ToGrid, int ToProcessor, int FromStart, int FromNumber,
                                 int ToStart);

  // -------------------------------------------------------------------------
  // Helper functions (should be made private)
  //

  /* This is a simple helper function which determines if the method
     should return immediately because of communication-mode reasons.
     Assumes that info is being sent from the "other-grid" processor to
     the "this-grid" processor (i.e. the one that holds this object). */

  int CommunicationMethodShouldExit(grid *OtherGrid) {
    /* Return if neither grid lives on this processor. */
    //    if (NumberOfProcessors == 1) return SUCCESS;

    if (MyProcessorNumber != ProcessorNumber && MyProcessorNumber != OtherGrid->ProcessorNumber)
      return SUCCESS;

    /* If the two grids are on the same processor then return if
       either in post-receive or receive modes to avoid duplicating method
       (i.e. action is only carried out if in send mode (or send-receive)). */

    if (ProcessorNumber == OtherGrid->ProcessorNumber)
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
          CommunicationDirection == COMMUNICATION_RECEIVE)
        return SUCCESS;

    /* If in send mode then exit if the send grid is not on this processor. */

    if (CommunicationDirection == COMMUNICATION_SEND &&
        MyProcessorNumber != OtherGrid->ProcessorNumber)
      return SUCCESS;

    /* If in either receive phase then exit if receive grid is not on this
       processor. */

    if ((CommunicationDirection == COMMUNICATION_RECEIVE ||
         CommunicationDirection == COMMUNICATION_POST_RECEIVE) &&
        MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

    return FAIL; /* i.e. method should not exit immediately. */
  }

  /* Baryons: find certain commonly used variables from the list of fields. */

  int IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num, int &Vel3Num,
                                 int &TENum);

  int IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num, int &Vel3Num,
                                 int &TENum, int &CRNum);

  int IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num, int &Vel3Num,
                                 int &TENum, int &B1Num, int &B2Num, int &B3Num);

  int IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num, int &Vel3Num,
                                 int &TENum, int &B1Num, int &B2Num, int &B3Num, int &PhiNum);

  int IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num, int &Vel2Num, int &Vel3Num,
                                 int &TENum, int &B1Num, int &B2Num, int &B3Num, int &PhiNum,
                                 int &CRNum);

  /* Identify magnetic field indices */

  int IdentifyMHDQuantities(int &B1Num, int &B2Num, int &B3Num);
  int IdentifyMHDQuantities(int &B1Num, int &B2Num, int &B3Num, int &PhiNum);

  /* Pre-loop grid physics context & shared cooling/scratch helpers */

  int GetGridSize() const;
  enzo::ctx::CosmoUnitContext BuildUnitContext(
      enzo::ctx::TimeEvalPolicy unit_policy = enzo::ctx::TimeEvalPolicy::AtGridTime,
      enzo::ctx::TimeEvalPolicy expansion_policy = enzo::ctx::TimeEvalPolicy::AtGridTime,
      Real dt_override = Real(-1), FLOAT custom_time = FLOAT(0)) const;
  enzo::ctx::GridPhysicsContext BuildPhysicsContext(const enzo::ctx::PhysicsContextOptions &opts);
  Real *ResolveTotalMetalField(int size, const enzo::ctx::ColourFieldIndices &colours,
                               enzo::ScratchScope &scratch, int &MetalFieldPresent) const;
  Real *PrepareMHDStrippedTotalEnergy(int size, const enzo::ctx::HydroFieldIndices &h,
                                      const enzo::ctx::MHDFieldIndices &m,
                                      enzo::ScratchScope &scratch) const;
  void RestoreMHDTotalEnergyAfterCooling(int size, const enzo::ctx::HydroFieldIndices &h,
                                         const enzo::ctx::MHDFieldIndices &m,
                                         const Real *stripped_te);

  /* Identify driving fields */

  int IdentifyDrivingFields(int &Drive1Num, int &Drive2Num, int &Drive3Num);

  /* Identify potential field */
  int IdentifyPotentialField(int &PotenNum);
  int IdentifyPotentialField(int &PotenNum, int &Acce1Num, int &Acce2Num, int &Acce3Num);

  /* Identify colour field */

  int IdentifyColourFields(int &SNColourNum, int &MetalNum, int &MetalIaNum, int &MetalIINum,
                           int &MBHColourNum, int &Galaxy1ColourNum, int &Galaxy2ColourNum);

  /* Identify Multi-species fields. */

  int IdentifySpeciesFields(int &DeNum, int &HINum, int &HIINum, int &HeINum, int &HeIINum,
                            int &HeIIINum, int &HMNum, int &H2INum, int &H2IINum, int &DINum,
                            int &DIINum, int &HDINum);

  /* Identify shock fields. */
  int IdentifyShockSpeciesFields(int &MachNum, int &PSTempNum, int &PSDenNum);

  // Identify Simon Glover Species Fields
  int IdentifyGloverSpeciesFields(int &HIINum, int &HINum, int &H2INum, int &DINum, int &DIINum,
                                  int &HDINum, int &HeINum, int &HeIINum, int &HeIIINum, int &CINum,
                                  int &CIINum, int &OINum, int &OIINum, int &SiINum, int &SiIINum,
                                  int &SiIIINum, int &CHINum, int &CH2INum, int &CH3IINum,
                                  int &C2INum, int &COINum, int &HCOIINum, int &OHINum,
                                  int &H2OINum, int &O2INum);

  /* Zeus Solver. */

  int ZeusSolver(Real *gamma, int igamfield, int nhy, Real dx[], Real dy[], Real dz[], int gravity,
                 int NumberOfSubgrids, std::int64_t GridGlobalStart[], fluxes *SubgridFluxes[],
                 int NumberOfColours, int colnum[], int bottom, Real minsupecoef);

  /* PPM Direct Euler Solver. */

  int PreparePPM_DE_Context(int NumberOfSubgrids, fluxes *SubgridFluxes[], int level,
                            std::int64_t GridGlobalStart[MAX_DIMENSION],
                            Real *CellWidthTemp[MAX_DIMENSION], int &GravityOn,
                            int &NumberOfColours, int colnum[],
                            Real &MinimumSupportEnergyCoefficient);

  int SolvePPM_DE(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                  Real *CellWidthTemp[], std::int64_t GridGlobalStart[], int GravityOn,
                  int NumberOfColours, int colnum[], Real MinimumSupportEnergyCoefficient);

  int SolvePPM_DE_SingleSource(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                               Real *CellWidthTemp[], std::int64_t GridGlobalStart[], int GravityOn,
                               int NumberOfColours, int colnum[],
                               Real MinimumSupportEnergyCoefficient);

  static int SolvePPM_DE_Batch(grid *const *Grids, int NumberOfGrids, int CycleNumber,
                               const int *NumberOfSubgridsPerGrid,
                               fluxes *const *const *SubgridFluxesPerGrid,
                               const std::int64_t *const *GridGlobalStartPerGrid,
                               const Real *const *const *CellWidthTempPerGrid,
                               const int *GravityOnPerGrid, const int *NumberOfColoursPerGrid,
                               const int *const *ColnumPerGrid, const Real *MinSupportCoeffPerGrid,
                               int defer_copy_old_accel = -1);

  int xEulerSweep(int k, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                  std::int64_t GridGlobalStart[], Real *CellWidthTemp[], int GravityOn,
                  int NumberOfColours, int colnum[], Real *pressure);

  int yEulerSweep(int i, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                  std::int64_t GridGlobalStart[], Real *CellWidthTemp[], int GravityOn,
                  int NumberOfColours, int colnum[], Real *pressure);

  int zEulerSweep(int j, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                  std::int64_t GridGlobalStart[], Real *CellWidthTemp[], int GravityOn,
                  int NumberOfColours, int colnum[], Real *pressure);

  int inteuler(int idim, Real *dslice, Real *pslice, int gravity, Real *grslice, Real *geslice,
               Real *uslice, Real *vslice, Real *wslice, Real *dxi, Real *flatten, Real *dls,
               Real *drs, Real *pls, Real *prs, Real *gels, Real *gers, Real *uls, Real *urs,
               Real *vls, Real *vrs, Real *wls, Real *wrs, int ncolors, Real *colslice, Real *colls,
               Real *colrs);

  // -------------------------------------------------------------------------
  // Functions for Specific problems (usually problem generator functions).
  //

  /* Apply a unified FieldSchema to FieldType[] and NumberOfBaryonFields */
  void ApplyFieldSchema(const enzo::init::FieldSchema &schema);

  Real *AccessBaryonField(int field) { return BaryonField[field]; }
  const Real *AccessBaryonField(int field) const { return BaryonField[field]; }
  Real *AccessOldBaryonField(int field) { return OldBaryonField[field]; }
  const Real *AccessOldBaryonField(int field) const { return OldBaryonField[field]; }
  Real *const *AccessBaryonFieldArray() { return BaryonField; }
  // Return the first BaryonField slot matching field type ftype, or -1 if absent.
  int FindBaryonFieldIndex(int ftype) const noexcept {
    for (int f = 0; f < NumberOfBaryonFields; ++f) {
      if (FieldType[f] == ftype) {
        return f;
      }
    }
    return -1;
  }
  int GetParticleTypeAt(int i) const noexcept { return ParticleType[i]; }
  PINT GetParticleNumberAt(int i) const noexcept { return ParticleNumber[i]; }
  Real GetParticleAttributeAt(int a, int i) const noexcept {
    return (a >= 0 && a < NumberOfParticleAttributes && ParticleAttribute[a] != NULL)
               ? ParticleAttribute[a][i]
               : static_cast<Real>(0);
  }
  void SetParticleAttributeAt(int a, int i, Real val) noexcept {
    if (a >= 0 && a < NumberOfParticleAttributes && ParticleAttribute[a] != NULL) {
      ParticleAttribute[a][i] = val;
    }
  }
  // Overwrite slot i across all non-null SoA particle arrays and mark cached star-scan flags
  // dirty. Inputs: mass (code mass density per cell), num (64-bit global ID), type (particle
  // enum), pos/vel (code units, length GridRank), and attr (up to min(n_attr, nattr) entries).
  // Caller ensures i is in bounds, host residency, and dirty marking for active device mirrors.
  void SetParticleAt(int i, Real mass, PINT num, int type, const FLOAT pos[], const Real vel[],
                     const Real attr[], int n_attr) noexcept {
    if (ParticleMass != NULL) {
      ParticleMass[i] = mass;
    }
    if (ParticleNumber != NULL) {
      ParticleNumber[i] = num;
    }
    if (ParticleType != NULL) {
      ParticleType[i] = type;
    }
    for (int dim = 0; dim < GridRank; dim++) {
      if (ParticlePosition[dim] != NULL) {
        ParticlePosition[dim][i] = pos[dim];
      }
      if (ParticleVelocity[dim] != NULL) {
        ParticleVelocity[dim][i] = vel[dim];
      }
    }
    for (int a = 0; a < n_attr && a < NumberOfParticleAttributes; a++) {
      if (ParticleAttribute[a] != NULL) {
        ParticleAttribute[a][i] = attr[a];
      }
    }
    MarkNewStarScanDirty();
    MarkStarParticlesDirty();
  }

  /* Protostellar Collapse problem: initialize grid (returns SUCCESS or FAIL) */
  int ProtostellarCollapseInitializeGrid(Real CoreDensity, Real CoreEnergy, Real CoreRadius,
                                         Real AngularVelocity);

  /* HydroShockTubes problems: initialize grid (returns SUCCESS or FAIL) */

  int HydroShockTubesInitializeGrid(Real InitialDiscontinuity, Real LeftDensity, Real RightDensity,
                                    Real LeftVelocityX, Real RightVelocityX, Real LeftVelocityY,
                                    Real RightVelocityY, Real LeftVelocityZ, Real RightVelocityZ,
                                    Real LeftPressure, Real RightPressure);
  int HydroShockTubesInitializeGrid(Real InitialDiscontinuity, Real SecondDiscontinuity,
                                    Real LeftDensity, Real RightDensity, Real CenterDensity,
                                    Real LeftVelocityX, Real RightVelocityX, Real CenterVelocityX,
                                    Real LeftVelocityY, Real RightVelocityY, Real CenterVelocityY,
                                    Real LeftVelocityZ, Real RightVelocityZ, Real CenterVelocityZ,
                                    Real LeftPressure, Real RightPressure, Real CenterPressure);

  /* Cosmic Ray Shock Tube Problems: Initialize grid (returns SUCCESS or FAIL) */

  int CRShockTubesInitializeGrid(Real InitialDiscontinuity, Real LeftDensity, Real RightDensity,
                                 Real LeftVelocityX, Real RightVelocityX, Real LeftVelocityY,
                                 Real RightVelocityY, Real LeftVelocityZ, Real RightVelocityZ,
                                 Real LeftPressure, Real RightPressure, Real LeftCRDensity,
                                 Real RightCRDensity, Real LeftBx, Real RightBx, Real LeftBy,
                                 Real RightBy, Real LeftBz, Real RightBz);
  int CRShockTubesInitializeGrid(Real InitialDiscontinuity, Real SecondDiscontinuity,
                                 Real LeftDensity, Real RightDensity, Real CenterDensity,
                                 Real LeftVelocityX, Real RightVelocityX, Real CenterVelocityX,
                                 Real LeftVelocityY, Real RightVelocityY, Real CenterVelocityY,
                                 Real LeftVelocityZ, Real RightVelocityZ, Real CenterVelocityZ,
                                 Real LeftPressure, Real RightPressure, Real CenterPressure,
                                 Real LeftCRDensity, Real RightCRDensity, Real CenterCRDensity,
                                 Real LeftBx, Real RightBx, Real CenterBx, Real LeftBy,
                                 Real RightBy, Real CenterBy, Real LeftBz, Real RightBz,
                                 Real CenterBz);

  int CRTransportTestInitializeGrid(int test_type, Real center, Real rho, Real vx, Real vy, Real vz,
                                    Real pg, Real ecr, Real bx, Real by, Real bz);

  /* Initialize for a uniform grid (returns SUCCESS or FAIL) */

  int InitializeUniformGrid(Real UniformDensity, Real UniformTotalEnergy, Real UniformGasEnergy,
                            Real UniformVelocity[], Real UniformBField[], Real UniformCR = 0.0);

  /* Initialize a grid for the Double Mach reflection problem. */

  int DoubleMachInitializeGrid(Real d0, Real e0, Real u0, Real v0, Real w0);

  /* Initialize a grid for Implosion test problem */

  int ImplosionInitializeGrid(Real ImplosionDiamondDensity, Real ImplosionDiamondTotalEnergy);

  /* Initialize a grid for Sedov Explosion */

  int SedovBlastInitializeGrid(Real SedovBlastInitialRadius, Real SedovBlastInnerTotalEnergy);

  int SedovBlastInitializeGrid3D(const char *fname);

  int SedovBlastInitializeGrid3DFixedR(Real dr);

  /* Initialize a grid for RadiatingShock (Sedov+Cooling) Explosion */

  int RadiatingShockInitializeGrid(
      FLOAT RadiatingShockInitialRadius, Real RadiatingShockInnerDensity,
      Real RadiatingShockInnerTotalEnergy, int RadiatingShockUseDensityFluctuations,
      int RadiatingShockRandomSeed, Real RadiatingShockDensityFluctuationLevel,
      int RadiatingShockInitializeWithKE, int RadiatingShockUseSedovProfile,
      FLOAT RadiatingShockSedovBlastRadius, Real RadiatingShockEnergy, Real RadiatingShockPressure,
      Real RadiatingShockKineticEnergyFraction, Real RadiatingShockRhoZero,
      Real RadiatingShockVelocityZero, int RadiatingShockRandomSeedInitialize,
      FLOAT RadiatingShockCenterPosition[MAX_DIMENSION]);

  /* Initialize a grid for a rotating cylinder collapse */
  int RotatingCylinderInitializeGrid(FLOAT RotatingCylinderRadius,
                                     FLOAT RotatingCylinderCenterPosition[MAX_DIMENSION],
                                     Real RotatingCylinderLambda, Real RotatingCylinderOverdensity);

  int RotatingDiskInitializeGrid(Real RDScaleRadius, Real RDScaleHeight, Real RDTemperature,
                                 Real RDDMConcentration, Real RDTotalDMMass, Real RDCentralDensity,
                                 Real RDOuterEdge);

  int RotatingSphereInitializeGrid(Real RotatingSphereNFWMass, Real RotatingSphereNFWConcentration,
                                   Real RotatingSphereCoreRadius, Real RotatingSphereCentralDensity,
                                   Real RotatingSphereCoreDensityExponent,
                                   Real RotatingSphereOuterDensityExponent,
                                   Real RotatingSphereExternalTemperature,
                                   Real RotatingSphereSpinParameter,
                                   Real RotatingSphereAngularMomentumExponent,
                                   int RotatingSphereUseTurbulence,
                                   Real RotatingSphereTurbulenceRMS, Real RotatingSphereRedshift);

  /* Initialize a grid for the KH instability problem. */

  int KHInitializeGrid(Real KHInnerDensity, Real KHInnerInternalEnergy, Real KHOuterInternalEnergy,
                       Real KHPerturbationAmplitude, Real KHInnerVx, Real KHOuterVx,
                       Real KHInnerPressure, Real KHOuterPressure, int KHRandomSeed);

  /* Initialize a grid for the KH instability problem including a ramp. */

  int KHInitializeGridRamp(Real KHInnerDensity, Real KHOuterDensity, Real KHInnerInternalEnergy,
                           Real KHOuterInternalEnergy, Real KHPerturbationAmplitude, Real KHInnerVx,
                           Real KHOuterVx, Real KHInnerPressure, Real KHOuterPressure,
                           Real KHRampWidth);

  /* Initialize a grid and set boundary for the 2D/3D Noh problem. */

  int NohInitializeGrid(Real d0, Real p0, Real u0);
  int ComputeExternalNohBoundary();

  /* Initialize a grid for the 2D four-quadrant Riemann problem. */

  int Riemann2DInitializeGrid(const enzo::init::Riemann2DParameters &params);

  /* Zeldovich Pancake: initial grid (returns SUCCESS or FAIL). */

  int ZeldovichPancakeInitializeGrid(
      int ZeldovichPancakeDirection, Real ZeldovichPancakeCentralOffset,
      Real ZeldovichPancakeOmegaBaryonNow, Real ZeldovichPancakeOmegaCDMNow,
      Real ZeldovichPancakeCollapseRedshift, Real ZeldovichPancakeInitialTemperature,
      Real ZeldovichPancakeInitialGasVelocity, Real ZeldovichPancakeInitialUniformBField[]);

  /* 1D Pressureless Collapse: initialize grid. */

  int PressurelessCollapseInitializeGrid(int PressurelessCollapseDirection,
                                         Real PressurelessCollapseInitialDensity,
                                         int PressurelessCollapseNumberOfCells);

  /* Gravity Test: particles in isolated boundaries */
  int TestOrbitInitializeGrid(int NumberOfTestParticles, FLOAT TestRadius, Real CentralMass,
                              Real TestMass, int UseBaryons);

  /* Star Particle test: initialize particle */
  int TestStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                     FLOAT TestStarParticleStarVelocity[],
                                     FLOAT TestStarParticleStarPosition[],
                                     int TestStarParticleIsothermalSphere = 0,
                                     int TestStarParticleUseSmartStar = 0,
                                     Real TestStarParticleSmartStarAge = 0.0);

  /* Gravity Test: initialize grid. */

  int TestGravityInitializeGrid(Real CentralDensity, int NumberOfNewParticles, int UseBaryons);

  /* Gravity Test: check results. */

  int TestGravityCheckResults(FILE *fptr, grid *TopGrid);

  /* Gravity Test Motion: initialize grid. */

  int TestGravityMotionInitializeGrid(Real InitialVelocity);

  /* Gravity Test (Sphere): initialize grid. */

  int TestGravitySphereInitializeGrid(Real InteriorDensity, Real ExteriorDensity, Real SphereRadius,
                                      int SphereType, int UseBaryons, FLOAT SphereCenter[]);

  /* Gravity Test (Sphere): check results. */

  int TestGravitySphereCheckResults(FILE *fptr);

  /* Conduction Test: initialize grid. */

  int ConductionTestInitialize(Real PulseHeight, FLOAT PulseWidth, int PulseType,
                               FLOAT PulseCenter[MAX_DIMENSION], int FieldGeometry, Real Bfield);

  /* Conduction Cloud: initialize grid. */

  int ConductionCloudInitialize(Real CloudOverdensity, FLOAT CloudWidth, int CloudType);

  /* Conducting Bubble Test: initialize grid. */

  int ConductionBubbleInitialize(FLOAT BubbleRadius, int PulseType, Real DeltaEntropy,
                                 Real MidpointEntropy, Real EntropyGradient,
                                 Real MidpointTemperature, FLOAT BubbleCenter[MAX_DIMENSION]);

  /* Exploding Stratified Medium Test: initialize grid. */

  int StratifiedMediumExplosionInitialize(FLOAT BubbleRadius, int PulseType, Real ExplosionEnergy,
                                          FLOAT BubbleCenter[MAX_DIMENSION]);

  /* Spherical Infall Test: initialize grid. */

  int SphericalInfallInitializeGrid(Real InitialPerturbation, int UseBaryons,
                                    Real SphericalInfallOmegaBaryonNow,
                                    Real SphericalInfallOmegaCDMNow, int SubgridIsStatic);

  /* Spherical Infall Test: get the profile from the center. */

  int SphericalInfallGetProfile(int level, int ReportLevel);

  /* GravityEquilibriumTest: initialize grid. */

  int GravityEquilibriumTestInitializeGrid(Real ScaleHeight);

  /* CollapseTest: initialize grid. */

#define MAX_SPHERES 10

  int CollapseTestInitializeGrid(
      int NumberOfSpheres, FLOAT SphereRadius[MAX_SPHERES], FLOAT SphereCoreRadius[MAX_SPHERES],
      Real SphereDensity[MAX_SPHERES], Real SphereTemperature[MAX_SPHERES],
      Real SphereMetallicity[MAX_SPHERES], FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
      Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION], Real SphereFracKeplarianRot[MAX_SPHERES],
      int SphereTurbulenceType, Real SphereTurbulence[MAX_SPHERES],
      Real SphereDispersion[MAX_SPHERES], Real SphereCutOff[MAX_SPHERES],
      Real SphereAng1[MAX_SPHERES], Real SphereAng2[MAX_SPHERES], int SphereNumShells[MAX_SPHERES],
      int SphereType[MAX_SPHERES], int SphereConstantPressure[MAX_SPHERES],
      int SphereSmoothSurface[MAX_SPHERES], Real SphereSmoothRadius[MAX_SPHERES],
      Real SphereHII[MAX_SPHERES], Real SphereHeII[MAX_SPHERES], Real SphereHeIII[MAX_SPHERES],
      Real SphereH2I[MAX_SPHERES], int SphereUseParticles, Real ParticleMeanDensity,
      Real UniformVelocity[MAX_DIMENSION], int SphereUseColour, int SphereUseMetals,
      Real InitialTemperature, Real InitialDensity, int level, Real CollapseTestInitialFractionHII,
      Real CollapseTestInitialFractionHeII, Real CollapseTestInitialFractionHeIII,
      Real CollapseTestInitialFractionHM, Real CollapseTestInitialFractionH2I,
      Real CollapseTestInitialFractionH2II);

  /* Cluster: initialize grid. */

  int ClusterInitializeGrid(int NumberOfSpheres, FLOAT SphereRadius[MAX_SPHERES],
                            FLOAT SphereCoreRadius[MAX_SPHERES], Real SphereDensity[MAX_SPHERES],
                            Real SphereTemperature[MAX_SPHERES],
                            FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
                            Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION],
                            int SphereType[MAX_SPHERES], int SphereUseParticles,
                            Real UniformVelocity[MAX_DIMENSION], int SphereUseColour,
                            Real InitialTemperature, Real ClusterInitialSpinParameter, int level);

  /* CosmologySimulation: initialize grid. */
  int CosmologySimulationInitializeGrid(
      int InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
      Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
      char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
      char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
      char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
      char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[],
      int CosmologySimulationSubgridsAreStatic, int TotalRefinement,
      Real CosmologySimulationInitialFractionHII, Real CosmologySimulationInitialFractionHeII,
      Real CosmologySimulationInitialFractionHeIII, Real CosmologySimulationInitialFractionHM,
      Real CosmologySimulationInitialFractionH2I, Real CosmologySimulationInitialFractionH2II,
      Real CosmologySimulationInitialFractionMetal, Real CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
      Real RadHydroInitialRadiationEnergy,
#endif
      int CosmologySimulationUseMetallicityField, PINT &CurrentNumberOfParticles,
      int CosmologySimulationManuallySetParticleMassRatio,
      Real CosmologySimulationManualParticleMassRatio, int CosmologySimulationCalculatePositions,
      Real CosmologySimulationInitialUniformBField[]);

  int CosmologyReadParticles3D(char *CosmologySimulationParticleVelocityName,
                               char *CosmologySimulationParticleMassName,
                               char *CosmologySimulationParticleTypeName,
                               char *CosmologySimulationParticleParticleNames[],
                               char *CosmologySimulationParticleVelocityNames[],
                               Real CosmologySimulationOmegaBaryonNow, int *Offset, int level);

  int CosmologyInitializeParticles(char *CosmologySimulationParticleVelocityName,
                                   char *CosmologySimulationParticleDisplacementName,
                                   char *CosmologySimulationParticleMassName,
                                   char *CosmologySimulationParticleTypeName,
                                   char *CosmologySimulationParticleVelocityNames[],
                                   char *CosmologySimulationParticleDisplacementNames[],
                                   Real CosmologySimulationOmegaBaryonNow, int *Offset, int level);

  /* Shared implementation for CosmologyInitializeParticles and CosmologyReadParticles3D. */
  int CosmologyReadGridParticlesImpl(
      bool calculate_positions, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
      char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[], Real CosmologySimulationOmegaBaryonNow,
      int *Offset, int level);

  /* CosmologySimulation: initialize partitioned nested grids. */
  int NestedCosmologySimulationInitializeGrid(
      int InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
      Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
      char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
      char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
      char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[],
      int CosmologySimulationSubgridsAreStatic, int TotalRefinement,
      Real CosmologySimulationInitialFractionHII, Real CosmologySimulationInitialFractionHeII,
      Real CosmologySimulationInitialFractionHeIII, Real CosmologySimulationInitialFractionHM,
      Real CosmologySimulationInitialFractionH2I, Real CosmologySimulationInitialFractionH2II,
      Real CosmologySimulationInitialFractionMetal, Real CosmologySimulationInitialFractionMetalIa,
      int CosmologySimulationUseMetallicityField, PINT &CurrentNumberOfParticles,
      int CosmologySimulationManuallySetParticleMassRatio,
      Real CosmologySimulationManualParticleMassRatio, int CosmologySimulationCalculatePositions,
      FLOAT SubDomainLeftEdge[], FLOAT SubDomainRightEdge[],
      Real CosmologySimulationInitialUniformBField[]);

  /* Shared implementation for CosmologySimulationInitializeGrid and
     NestedCosmologySimulationInitializeGrid. */
  int CosmologySimulationInitializeGridImpl(
      bool is_nested, int InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
      Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
      char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
      char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
      char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
      char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[],
      int CosmologySimulationSubgridsAreStatic, int TotalRefinement,
      Real CosmologySimulationInitialFractionHII, Real CosmologySimulationInitialFractionHeII,
      Real CosmologySimulationInitialFractionHeIII, Real CosmologySimulationInitialFractionHM,
      Real CosmologySimulationInitialFractionH2I, Real CosmologySimulationInitialFractionH2II,
      Real CosmologySimulationInitialFractionMetal, Real CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
      Real RadHydroInitialRadiationEnergy,
#endif
      int CosmologySimulationUseMetallicityField, PINT &CurrentNumberOfParticles,
      int CosmologySimulationManuallySetParticleMassRatio,
      Real CosmologySimulationManualParticleMassRatio, int CosmologySimulationCalculatePositions,
      FLOAT SubDomainLeftEdge[], FLOAT SubDomainRightEdge[],
      Real CosmologySimulationInitialUniformBField[]);

  /* Initialization for isolated galaxy sims */
  int _GalaxySimulationInitialization = 0;
  int GalaxySimulationInitializeGrid(
      double DiskRadius, double GalaxyMass, double GasMass, FLOAT DiskPosition[MAX_DIMENSION],
      double ScaleHeightz, double ScaleHeightR, double GalaxyTruncationRadius,
      double DiskDensityCap, double DMConcentration, double DiskTemperature,
      int DiskPressureBalance, double InitialTemperature, double UniformDensity,
      int EquilibrateChem, int GasHalo, double GasHaloScaleRadius, double GasHaloDensity,
      double GasHaloDensity2, double GasTemperature, double GasAlpha, double GasZeta,
      double GasZeta2, double GasCoreEntropy, double GasHaloRatio, double GasMetallicity,
      int UseHaloRotation, double RotationScaleVelocity, double RotationScaleRadius,
      double RotationPowerLawIndex, double DiskMetallicityEnhancementFactor,
      double AngularMomentum[MAX_DIMENSION], double UniformVelocity[MAX_DIMENSION],
      int UseMetallicityField, FLOAT GalaxySimulationInflowTime,
      double GalaxySimulationInflowDensity, int level, double GalaxySimulationCR = 0.0);

  /* Free expansion test */
  int FreeExpansionInitializeGrid(int FreeExpansionFullBox, Real FreeExpansionDensity,
                                  double FreeExpansionEnergy, Real FreeExpansionMaxVelocity,
                                  Real FreeExpansionMass, Real FreeExpansionRadius,
                                  Real DensityUnits, Real VelocityUnits, Real LengthUnits,
                                  Real TimeUnits);

  /* Supernova restart initialize grid. */
  int SupernovaRestartInitialize(Real EjectaDensity, Real EjectaRadius, Real EjectaThermalEnergy,
                                 FLOAT EjectaCenter[3], int ColourField, int *NumberOfCellsSet);

  /* Put Sink restart initialize grid. */
  int PutSinkRestartInitialize(int level, int *NumberOfCellsSet);

  /* PhotonTest restart initialize grid. */
  int PhotonTestRestartInitialize(int level, int *NumberOfCellsSet);

  /* Free-streaming radiation test problem: initialize grid (SUCCESS or FAIL) */
  int FSMultiSourceInitializeGrid(Real DensityConst, Real V0Const, Real V1Const, Real V2Const,
                                  Real TEConst, Real RadConst, int local);

  /* FLD Radiation test problem: initialize grid (SUCCESS or FAIL) */
  int RadHydroConstTestInitializeGrid(int NumChem, Real DensityConst, Real V0Const, Real V1Const,
                                      Real V2Const, Real IEConst, Real EgConst, Real HMassFrac,
                                      Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                      int local);

  /* FLD Radiation ionization test problem: initialize grid (SUCCESS or FAIL) */
  int RHIonizationTestInitializeGrid(int NumChem, Real DensityConst, Real V0Const, Real V1Const,
                                     Real V2Const, Real IEConst, Real EgConst, Real HMassFrac,
                                     Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                     int local);

  /* FLD Radiation clump ionization problem: initialize grid (SUCCESS or FAIL) */
  int RHIonizationClumpInitializeGrid(int NumChem, Real NumDensityIn, Real NumDensityOut,
                                      Real V0Const, Real V1Const, Real V2Const, Real IEConstIn,
                                      Real IEConstOut, Real EgConst, Real HMassFrac,
                                      Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                      Real ClumpCenterX0, Real ClumpCenterX1, Real ClumpCenterX2,
                                      Real ClumpRadius, int local);

  /* FLD Rad r^{-2} density ionization problem: initialize grid (SUCCESS or FAIL) */
  int RHIonizationSteepInitializeGrid(int NumChem, Real NumDensity, Real DensityRadius,
                                      Real DensityCenter0, Real DensityCenter1, Real DensityCenter2,
                                      Real V0Const, Real V1Const, Real V2Const, Real IEConst,
                                      Real EgConst, Real HMassFrac, Real InitFracHII,
                                      Real InitFracHeII, Real InitFracHeIII, int local);

  /* FLD Radiation test problem: cosmological HII ioniztion (SUCCESS or FAIL) */
  int CosmoIonizationInitializeGrid(int NumChem, Real VxConst, Real VyConst, Real VzConst,
                                    Real IEConst, Real EgConst, Real HMassFrac, Real InitFracHII,
                                    Real InitFracHeII, Real InitFracHeIII, Real OmegaBaryonNow,
                                    int local);

  /* FLD Radiation test problem: stream test (SUCCESS or FAIL) */
  int RadHydroStreamTestInitializeGrid(Real DensityConst, Real EgConst, int RadStreamDim,
                                       int RadStreamDir, int local);

  /* FLD Radiation test problem: pulse test (SUCCESS or FAIL) */
  int RadHydroPulseTestInitializeGrid(Real DensityConst, Real EgConst, int RadPulseDim, int local);

  /* FLD Radiation test problem: grey Marshak wave test (SUCCESS or FAIL) */
  int RadHydroGreyMarshakWaveInitializeGrid(Real DensityConst, Real IEConst, Real EgConst,
                                            int GreyMarshDir, int local);

  /* FLD Radiation test problem: radiating shock test (SUCCESS or FAIL) */
  int RadHydroRadShockInitializeGrid(Real DensityConst, Real TEConst, Real REConst,
                                     Real VelocityConst, int ShockDir, int local);

  /* Cooling test initialization */
  int CoolingTestInitializeGrid();

  /* Reset internal energy to initial values for cooling test. */
  int CoolingTestResetEnergies();

  /* One-zone free-fall test initialization */
  int OneZoneFreefallTestInitializeGrid(Real InitialDensity, Real MinimumTemperature,
                                        Real MaximumTemperature, Real MinimumMetallicity,
                                        Real MaximumMetallicity);

  /* Solve free-fall analytical solution. */
  int SolveOneZoneFreefall();

  /* Tricks for Random Forcing. */

  int ReturnNumberOfBaryonFields() { return NumberOfBaryonFields; };
  bool HasAccelerationField(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION && AccelerationField[dim] != NULL);
  }
  void UpdateMaxDensityDiagnosticsHost(enzo::ScratchScope &scratch);
  int SetNumberOfBaryonFields(int &number) {
    NumberOfBaryonFields = number;
    return 0;
  };
  int AppendForcingToBaryonFields();
  int DetachForcingFromBaryonFields();
  int RemoveForcingFromBaryonFields();
  // Allocate and zero-initialize the 128B-padded baryon slab for NumberOfBaryonFields fields.
  // Returns SUCCESS as a no-op on non-owning ranks, or FAIL if BaryonField[0] is already set.
  int AllocateAndZeroBaryonField() {
    if (MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

    if (BaryonField[0] != NULL)
      return FAIL;

    int size = this->GetGridSize();
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);

    return SUCCESS;
  };

  /* Contiguous 128-byte-padded slab allocation, safe slot frees, and device residency API. */
  static int ComputePaddedFieldStride(int grid_size) noexcept;
  void AllocateBaryonSlab(int num_fields, int grid_size, bool zero_init = true,
                          int capacity_fields = 0);
  void AllocateOldBaryonSlab(int num_fields, int grid_size, bool zero_init = false);
  void EnsureOldBaryonSlab(int num_fields, int grid_size);
  void EnsureBaryonSlabCapacity(int required_fields, int grid_size,
                                int active_fields_to_preserve = -1, bool zero_new_fields = true);
  void MaterializePendingZeroBaryonFields(std::uint64_t field_mask) noexcept;
  void PrepareHostBaryonFieldWrite(int field_index);
  void RepackBaryonSlab(int active_fields, int grid_size);
  void AllocateMHDSlab(bool zero_init = true);
  void EnsureMHDSlabAdopted();
  void EnsureOldMHDSlab();
  void EnsureOldMHDSlabAdopted();

  bool IsSlabOwnedBaryonPtr(const Real *ptr) const noexcept {
    return ptr != NULL && BaryonSlab_ != NULL && ptr >= BaryonSlab_ && ptr < BaryonSlabEnd_;
  }
  bool IsSlabOwnedOldBaryonPtr(const Real *ptr) const noexcept {
    return ptr != NULL && OldBaryonSlab_ != NULL && ptr >= OldBaryonSlab_ &&
           ptr < OldBaryonSlabEnd_;
  }
  bool IsSlabOwnedMHDPtr(const Real *ptr) const noexcept {
    return ptr != NULL && MHDFieldSlab_ != NULL && ptr >= MHDFieldSlab_ && ptr < MHDFieldSlabEnd_;
  }
  bool IsSlabOwnedOldMHDPtr(const Real *ptr) const noexcept {
    return ptr != NULL && OldMHDFieldSlab_ != NULL && ptr >= OldMHDFieldSlab_ &&
           ptr < OldMHDFieldSlabEnd_;
  }
  // Return true if ptr aliases any non-null RandomForcingField slot so slab teardown skips it.
  bool IsRandomForcingAlias(const Real *ptr) const noexcept {
    if (ptr == NULL)
      return false;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (RandomForcingField[d] == ptr)
        return true;
    }
    return false;
  }

  void FreeBaryonFieldSlot(int slot) noexcept;
  void FreeOldBaryonFieldSlot(int slot) noexcept;
  void FreeMagneticFieldSlot(int slot) noexcept;
  void FreeOldMagneticFieldSlot(int slot) noexcept;
  void FreeElectricFieldSlot(int slot) noexcept;
  void FreeAvgElectricFieldSlot(int slot) noexcept;
  void ReleaseBaryonSlab() noexcept;
  void ReleaseOldBaryonSlab() noexcept;
  void ReleaseMHDSlab() noexcept;
  void ReleaseOldMHDSlab() noexcept;

  /* Transient SSP-RK(5,4) accumulator & RK dense-output endpoint-slope slab API. */
  void AllocateRk4Accumulator(std::size_t u_elems, const int b_elems[3], bool on_device);
  void ReleaseRk4Accumulator() noexcept;
  Real *GetRk4UAccSlab() const noexcept { return Rk4UAccSlab_; }
  Real *GetRk4BAccSlab(int f) const noexcept { return (f >= 0 && f < 3) ? Rk4BAccSlab_[f] : NULL; }
  bool IsRk4AccOnDevice() const noexcept { return Rk4AccOnDevice_; }

  /* Transient frozen per-cell adaptive Boris inertia slab API (He 2026). */
  void AllocateBorisRhoA(std::size_t elems, bool on_device);
  void ReleaseBorisRhoA() noexcept;
  Real *GetBorisRhoASlab() const noexcept { return BorisRhoASlab_; }
  bool IsBorisRhoAOnDevice() const noexcept { return BorisRhoAOnDevice_; }

  void AllocateDenseOutputSlopes(bool on_device, bool zero_init = true);
  void EnsureDenseOutputSlopesOnHost() noexcept;
  void EnsureDenseOutputSlopesOnDevice() noexcept;
  void InvalidateDenseOutputSlopes() noexcept {
    DenseSlopeValid_ = false;
    DenseMagSlopeValid_ = false;
  }
  std::size_t EvictDenseOutputSlopes(bool discard_device) noexcept;
  void ReleaseDenseOutputSlopes() noexcept;
  void ReleaseDenseMagSlopes() noexcept;
  bool HasValidDenseOutputSlopes() const noexcept {
    return DenseSlopeValid_ && DenseSlopeNumFields_ == NumberOfBaryonFields &&
           DenseSlopeStride_ > 0 &&
           ((DenseSlopeHostValid_ && DenseSlope0Host_ != NULL && DenseSlope1Host_ != NULL) ||
            (DenseSlopeDevValid_ && DenseSlope0Dev_ != NULL && DenseSlope1Dev_ != NULL));
  }
  // Returns true when staggered CT magnetic dense-output slopes are allocated and valid.
  bool HasValidDenseMagSlopes() const noexcept {
    if (!DenseMagSlopeValid_) {
      return false;
    }
    bool any_face = false;
    for (int f = 0; f < 3; ++f) {
      if (MagneticSize[f] <= 0) {
        continue;
      }
      any_face = true;
      if (DenseMagSlopeSize_[f] != MagneticSize[f]) {
        return false;
      }
      const bool ok_h = DenseMagSlopeHostValid_ && DenseMagSlope0Host_[f] != NULL &&
                        DenseMagSlope1Host_[f] != NULL;
      const bool ok_d =
          DenseMagSlopeDevValid_ && DenseMagSlope0Dev_[f] != NULL && DenseMagSlope1Dev_[f] != NULL;
      if (!ok_h && !ok_d) {
        return false;
      }
    }
    return any_face;
  }
  int GetDenseOutputSlopeStride() const noexcept { return DenseSlopeStride_; }
  Real *GetDenseOutputSlope0Host() const noexcept { return DenseSlope0Host_; }
  Real *GetDenseOutputSlope1Host() const noexcept { return DenseSlope1Host_; }
  Real *GetDeviceDenseOutputSlope0() const noexcept { return DenseSlope0Dev_; }
  Real *GetDeviceDenseOutputSlope1() const noexcept { return DenseSlope1Dev_; }
  Real *GetDenseMagSlope0Host(int f) const noexcept {
    return (f >= 0 && f < 3) ? DenseMagSlope0Host_[f] : NULL;
  }
  Real *GetDenseMagSlope1Host(int f) const noexcept {
    return (f >= 0 && f < 3) ? DenseMagSlope1Host_[f] : NULL;
  }
  Real *GetDeviceDenseMagSlope0(int f) const noexcept {
    return (f >= 0 && f < 3) ? DenseMagSlope0Dev_[f] : NULL;
  }
  Real *GetDeviceDenseMagSlope1(int f) const noexcept {
    return (f >= 0 && f < 3) ? DenseMagSlope1Dev_[f] : NULL;
  }
  std::size_t GetDeviceDenseOutputSlopeBytes() const noexcept {
    if (enzo::target::unified_memory_compiled()) {
      return std::size_t(0);
    }
    std::size_t tot = (DenseSlope0Dev_ != NULL) ? (std::size_t(2) * DenseSlopeBytes_) : 0u;
    for (int f = 0; f < 3; ++f) {
      if (DenseMagSlope0Dev_[f] != NULL) {
        tot += std::size_t(2) * DenseMagSlopeBytes_[f];
      }
    }
    return tot;
  }
  void MarkDenseOutputSlopesHostModified() noexcept {
    DenseSlopeHostValid_ = true;
    DenseSlopeDevValid_ = enzo::target::unified_memory_compiled();
  }
  void MarkDenseOutputSlopesDeviceModified() noexcept {
    DenseSlopeDevValid_ = true;
    DenseSlopeHostValid_ = enzo::target::unified_memory_compiled();
  }
  void MarkDenseMagSlopesHostModified() noexcept {
    DenseMagSlopeHostValid_ = true;
    DenseMagSlopeDevValid_ = enzo::target::unified_memory_compiled();
  }
  void MarkDenseMagSlopesDeviceModified() noexcept {
    DenseMagSlopeDevValid_ = true;
    DenseMagSlopeHostValid_ = enzo::target::unified_memory_compiled();
  }

  /* Gravity, Acceleration, Particle, & Flagging 128B-padded slab API. */
  void AllocatePotentialSlab(int size, bool zero_init = false);
  void EnsurePotentialSlab(int size, bool zero_init = false);
  void ReleasePotentialSlab() noexcept;
  bool IsSlabOwnedPotentialPtr(const Real *ptr) const noexcept {
    return ptr != NULL && PotentialSlab_ != NULL && ptr >= PotentialSlab_ &&
           ptr < PotentialSlabEnd_;
  }

  void AllocateGravMassSlab(int size, bool zero_init = false);
  void EnsureGravMassSlab(int size, bool zero_init = false);
  void ReleaseGravMassSlab() noexcept;
  bool IsSlabOwnedGravMassPtr(const Real *ptr) const noexcept {
    return ptr != NULL && GravMassSlab_ != NULL && ptr >= GravMassSlab_ && ptr < GravMassSlabEnd_;
  }

  void AllocateGravMassParticlesSlab(int size, bool zero_init = false);
  void EnsureGravMassParticlesSlab(int size, bool zero_init = false);
  void ReleaseGravMassParticlesSlab() noexcept;
  bool IsSlabOwnedGravMassParticlesPtr(const Real *ptr) const noexcept {
    return ptr != NULL && GravMassParticlesSlab_ != NULL && ptr >= GravMassParticlesSlab_ &&
           ptr < GravMassParticlesSlabEnd_;
  }

  void AllocateAccelSlab(int grid_size, bool zero_init = false);
  void EnsureAccelSlab(int grid_size, bool zero_init = false);
  void FreeAccelerationFieldSlot(int dim) noexcept;
  void ReleaseAccelSlab() noexcept;
  bool IsSlabOwnedAccelPtr(const Real *ptr) const noexcept {
    return ptr != NULL && AccelSlab_ != NULL && ptr >= AccelSlab_ && ptr < AccelSlabEnd_;
  }

  void AllocateOldAccelSlab(int grid_size, bool zero_init = false);
  void EnsureOldAccelSlab(int grid_size, bool zero_init = false);
  void FreeOldAccelerationFieldSlot(int dim) noexcept;
  void ReleaseOldAccelSlab() noexcept;
  bool IsSlabOwnedOldAccelPtr(const Real *ptr) const noexcept {
    return ptr != NULL && OldAccelSlab_ != NULL && ptr >= OldAccelSlab_ && ptr < OldAccelSlabEnd_;
  }

  void AllocateParticleSlab(int capacity);
  void EnsureParticleSlab();
  void EnsureParticleSlabCapacity(int min_capacity, bool keep_on_device);
  void ReleaseParticleSlab() noexcept;
  static void ComputeParticleSlabLayout(int capacity, int rank, int nattr,
                                        std::size_t pos_off[MAX_DIMENSION],
                                        std::size_t vel_off[MAX_DIMENSION], std::size_t &mass_off,
                                        std::size_t &num_off, std::size_t &type_off,
                                        std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES],
                                        std::size_t &total_bytes) noexcept;
  void AdoptNewDeviceParticleSlab(int count, void *d_slab, std::size_t bytes);
  void AdoptNewHostParticleSlabFromDevice(int count, void *d_slab, std::size_t bytes);
  bool IsStoreBackedParticleSlice() const noexcept { return ParticleStoreLocalGridIdx_ >= 0; }
  int GetParticleStoreLocalGridIdx() const noexcept { return ParticleStoreLocalGridIdx_; }
  int GetParticleSliceBegin() const noexcept { return ParticleSliceBegin_; }
  int GetParticleSliceCount() const noexcept { return ParticleSliceCount_; }
  int GetStoreGridLevel() const noexcept { return ParticleStoreLevel_; }
  void SetStoreGridLevel(int lvl) noexcept { ParticleStoreLevel_ = lvl; }
  void BindParticleStoreSlice(int local_grid_idx, int slice_begin, int slice_count, int rank,
                              int nattr, FLOAT *pos[], Real *vel[], Real *mass, PINT *number,
                              int *type, Real *attr[]) noexcept;
  void UnbindParticleStoreSlice() noexcept;
  void DetachFromParticleStoreForStandaloneRebind() noexcept;
  // Return true if ptr falls within [ParticleSlab_, ParticleSlabEnd_), or unconditionally true
  // when particle arrays are views into a rank-level particle store slice.
  bool IsSlabOwnedParticlePtr(const void *ptr) const noexcept {
    if (IsStoreBackedParticleSlice())
      return true;
    if (ptr == NULL || ParticleSlab_ == NULL)
      return false;
    const auto *bptr = static_cast<const std::uint8_t *>(ptr);
    return bptr >= ParticleSlab_ && bptr < ParticleSlabEnd_;
  }

  void AllocateParticleAccelSlab(int count, bool include_pot = false, bool zero_init = false);
  void ReleaseParticleAccelSlab() noexcept;
  bool IsStoreBackedParticleAccelSlice() const noexcept { return ParticleAccelIsStoreSlice_; }
  int GetParticleAccelNumComponents() const noexcept { return ParticleAccelNumComponents_; }
  void BindStoreParticleAccelSlice(int ncomp, Real *acc_ptrs[]) noexcept;
  bool IsSlabOwnedParticleAccelPtr(const Real *ptr) const noexcept {
    if (ParticleAccelIsStoreSlice_)
      return true;
    return ptr != NULL && ParticleAccelSlab_ != NULL && ptr >= ParticleAccelSlab_ &&
           ptr < ParticleAccelSlabEnd_;
  }

  void AllocateFlaggingSlab(int size, bool zero_init = true);
  void ReleaseFlaggingSlab() noexcept;
  bool IsSlabOwnedFlaggingPtr(const int *ptr) const noexcept {
    return ptr != NULL && FlaggingSlab_ != NULL && ptr >= FlaggingSlab_ && ptr < FlaggingSlabEnd_;
  }

  void RequireOnDevice(std::uint32_t group_mask, enzo::target::AccessMode mode);
  // O(1) inline fast-path check: true when kBaryons is strictly device-resident with no
  // host-valid mirror and no pending lazy-zero masks (so GPU-only read/write passes need
  // neither legacy pointer adoption nor residency state transitions).
  bool IsBaryonsStrictlyDeviceResident() const noexcept {
    return ProcessorNumber == MyProcessorNumber && NumberOfBaryonFields > 0 &&
           BaryonSlab_ != NULL && BaryonFieldStride_ > 0 && ZeroBaryonFieldMask_ == 0 &&
           ZeroBaryonFieldHostPendingMask_ == 0 &&
           DeviceState_.residency(enzo::target::FieldGroupIndex::kBaryons) ==
               enzo::target::Residency::kDeviceValid &&
           DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kBaryons) != nullptr;
  }
  // True when field group `idx` currently holds a valid mirror on the GPU device.
  bool IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex idx) const noexcept {
    const auto r = DeviceState_.residency(idx);
    return (r == enzo::target::Residency::kDeviceValid ||
            r == enzo::target::Residency::kBothValid) &&
           DeviceState_.device_ptr(idx) != nullptr;
  }
  void RequireOnHost(std::uint32_t group_mask,
                     enzo::target::AccessMode mode = enzo::target::AccessMode::kReadOnly);
  std::size_t EvictFromDevice(std::uint32_t group_mask, bool discard_device = false);
  void StageBaryonSubsetToHost(const int *field_indices, int count);
  void CommitBaryonSubsetFromHost(const int *field_indices, int count);
  // Mark field group idx modified on host so subsequent device reads sync from host memory.
  // Clears zero-field tracking masks for kBaryons and forwards store-backed particle and
  // particle-acceleration slices to the rank-level store dirty markers.
  void MarkHostDirty(enzo::target::FieldGroupIndex idx) noexcept {
    if (idx == enzo::target::FieldGroupIndex::kBaryons) {
      ZeroBaryonFieldMask_ = 0;
      ZeroBaryonFieldHostPendingMask_ = 0;
    }
    if (idx == enzo::target::FieldGroupIndex::kParticles && IsStoreBackedParticleSlice()) {
      this->MarkStoreParticlesHostDirty();
      return;
    }
    if (idx == enzo::target::FieldGroupIndex::kParticleAccel && ParticleAccelIsStoreSlice_) {
      this->MarkStoreParticleAccelHostDirty();
      return;
    }
    DeviceState_.mark_host_dirty(idx);
  }
  // Mark field group idx modified on device so subsequent host reads pull updates back.
  // Forwards store-backed particle and particle-accel slices to rank-level store markers.
  void MarkDeviceDirty(enzo::target::FieldGroupIndex idx) noexcept {
    if (idx == enzo::target::FieldGroupIndex::kParticles && IsStoreBackedParticleSlice()) {
      this->MarkStoreParticlesDeviceDirty();
      return;
    }
    if (idx == enzo::target::FieldGroupIndex::kParticleAccel && ParticleAccelIsStoreSlice_) {
      this->MarkStoreParticleAccelDeviceDirty();
      return;
    }
    DeviceState_.mark_device_dirty(idx);
  }
  void MarkStoreParticlesHostDirty() noexcept;
  void MarkStoreParticlesDeviceDirty() noexcept;
  void MarkStoreParticleAccelHostDirty() noexcept;
  void MarkStoreParticleAccelDeviceDirty() noexcept;

  int GetBaryonFieldStride() const noexcept { return BaryonFieldStride_; }
  int GetOldBaryonFieldStride() const noexcept { return OldBaryonFieldStride_; }
  int GetAccelFieldStride() const noexcept { return AccelFieldStride_; }
  int GetOldAccelFieldStride() const noexcept { return OldAccelFieldStride_; }
  int GetParticleSlabCapacity() const noexcept { return ParticleSlabCapacity_; }
  int GetParticleAccelStride() const noexcept { return ParticleAccelStride_; }
  Real *GetBaryonSlabHost() const noexcept { return BaryonSlab_; }
  Real *GetOldBaryonSlabHost() const noexcept { return OldBaryonSlab_; }
  Real *GetMHDSlabHost() const noexcept { return MHDFieldSlab_; }
  Real *GetOldMHDSlabHost() const noexcept { return OldMHDFieldSlab_; }
  std::size_t GetMHDSlabBytes() const noexcept { return MHDFieldSlabBytes_; }
  std::size_t GetOldMHDSlabBytes() const noexcept { return OldMHDFieldSlabBytes_; }
  std::size_t GetMHDFieldOffset(int slot) const noexcept {
    return (slot >= 0 && slot < 9) ? MHDFieldOffsets_[slot] : 0;
  }
  std::size_t GetOldMHDFieldOffset(int slot) const noexcept {
    return (slot >= 0 && slot < 3) ? OldMHDFieldOffsets_[slot] : 0;
  }
  int GetMagneticDim(int field, int axis) const noexcept {
    return (field >= 0 && field < 3 && axis >= 0 && axis < 3) ? MagneticDims[field][axis] : 1;
  }
  int GetMagneticSize(int field) const noexcept {
    return (field >= 0 && field < 3) ? MagneticSize[field] : 0;
  }
  int GetElectricDim(int field, int axis) const noexcept {
    return (field >= 0 && field < 3 && axis >= 0 && axis < 3) ? ElectricDims[field][axis] : 1;
  }
  int GetElectricSize(int field) const noexcept {
    return (field >= 0 && field < 3) ? ElectricSize[field] : 0;
  }
  Real *GetMagneticFieldHost(int field) const noexcept {
    return (field >= 0 && field < 3) ? MagneticField[field] : NULL;
  }
  Real *GetOldMagneticFieldHost(int field) const noexcept {
    return (field >= 0 && field < 3) ? OldMagneticField[field] : NULL;
  }
  Real *GetElectricFieldHost(int field) const noexcept {
    return (field >= 0 && field < 3) ? ElectricField[field] : NULL;
  }
  Real *GetDeviceOldMHDSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kOldMhdCt));
  }
  Real *GetPotentialFieldHost() const noexcept { return PotentialField; }
  int GetPotentialSlabSize() const noexcept { return PotentialSlabSize_; }
  Real *GetGravitatingMassFieldHost() const noexcept { return GravitatingMassField; }
  Real *GetGravitatingMassFieldParticlesHost() const noexcept {
    return GravitatingMassFieldParticles;
  }
  Real *GetAccelSlabHost() const noexcept { return AccelSlab_; }
  Real *GetAccelerationFieldHost(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION) ? AccelerationField[dim] : NULL;
  }
  Real *GetParticleAccelerationHost(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION + 1) ? ParticleAcceleration[dim] : NULL;
  }
  Real *GetActiveParticleAccelerationHost(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION + 1) ? ActiveParticleAcceleration[dim] : NULL;
  }
  Real *GetParticleMassFlaggingFieldHost() const noexcept { return ParticleMassFlaggingField; }
  void DeleteParticleMassFlaggingField() noexcept {
    delete[] ParticleMassFlaggingField;
    ParticleMassFlaggingField = NULL;
  }
  FLOAT GetCellLeftEdgeOrigin(int dim) const noexcept {
    return (dim >= 0 && dim < GridRank && CellLeftEdge[dim] != NULL) ? CellLeftEdge[dim][0]
                                                                     : FLOAT(0);
  }
  Real GetCourantSafetyNumber() const noexcept { return CourantSafetyNumber; }
  Real *GetOldAccelSlabHost() const noexcept { return OldAccelSlab_; }
  Real *GetOldAccelerationFieldHost(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION) ? OldAccelerationField[dim] : NULL;
  }
  int GetBoundaryTargetNumFields(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? GridRank : NumberOfBaryonFields;
  }
  field_type GetBoundaryTargetFieldType(enzo::amr::BoundaryFieldTarget t, int f) const noexcept {
    if (enzo::amr::is_accel_target(t)) {
      return (f >= 0 && f < GridRank) ? enzo::amr::accel_component_field_type(f) : FieldUndefined;
    }
    return (f >= 0 && f < NumberOfBaryonFields) ? static_cast<field_type>(FieldType[f])
                                                : FieldUndefined;
  }
  Real *GetBoundaryTargetFieldHost(enzo::amr::BoundaryFieldTarget t, int f) const noexcept {
    if (enzo::amr::is_accel_target(t)) {
      return (f >= 0 && f < MAX_DIMENSION) ? AccelerationField[f] : NULL;
    }
    return (f >= 0 && f < MAX_NUMBER_OF_BARYON_FIELDS) ? BaryonField[f] : NULL;
  }
  Real *GetBoundaryTargetOldFieldHost(enzo::amr::BoundaryFieldTarget t, int f) const noexcept {
    if (enzo::amr::is_accel_target(t)) {
      return (f >= 0 && f < MAX_DIMENSION) ? OldAccelerationField[f] : NULL;
    }
    return (f >= 0 && f < MAX_NUMBER_OF_BARYON_FIELDS) ? OldBaryonField[f] : NULL;
  }
  Real *GetBoundaryTargetSlabHost(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? AccelSlab_ : BaryonSlab_;
  }
  Real *GetBoundaryTargetOldSlabHost(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? OldAccelSlab_ : OldBaryonSlab_;
  }
  int GetBoundaryTargetStride(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? AccelFieldStride_ : BaryonFieldStride_;
  }
  int GetBoundaryTargetOldStride(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? OldAccelFieldStride_ : OldBaryonFieldStride_;
  }
  Real *GetDeviceBoundaryTargetSlab(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? GetDeviceAccelSlab() : GetDeviceBaryonSlab();
  }
  Real *GetDeviceBoundaryTargetOldSlab(enzo::amr::BoundaryFieldTarget t) const noexcept {
    return enzo::amr::is_accel_target(t) ? GetDeviceOldAccelSlab() : GetDeviceOldBaryonSlab();
  }
  int *GetFlaggingFieldHost() const noexcept { return FlaggingField; }
  FLOAT *GetParticlePositionHost(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION) ? ParticlePosition[dim] : NULL;
  }
  Real *GetParticleVelocityHost(int dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION) ? ParticleVelocity[dim] : NULL;
  }
  Real *GetParticleMassHost() const noexcept { return ParticleMass; }
  PINT *GetParticleNumberHost() const noexcept { return ParticleNumber; }
  int *GetParticleTypeHost() const noexcept { return ParticleType; }
  Real *GetParticleAttributeHost(int attr) const noexcept {
    return (attr >= 0 && attr < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) ? ParticleAttribute[attr] : NULL;
  }

  Real *GetDeviceBaryonSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kBaryons));
  }
  Real *GetDeviceOldBaryonSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kOldBaryons));
  }
  Real *GetDeviceMHDSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kMhdCt));
  }
  Real *GetDevicePotentialField() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kPotential));
  }
  Real *GetDeviceGravitatingMassField() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kGravMass));
  }
  Real *GetDeviceGravitatingMassFieldParticles() const noexcept {
    return static_cast<Real *>(
        DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kGravMassParticles));
  }
  Real *GetDeviceAccelSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kAccel));
  }
  Real *GetDeviceAccelerationField(int dim) const noexcept {
    Real *base = GetDeviceAccelSlab();
    if (base == NULL || dim < 0 || dim >= GridRank || AccelFieldStride_ <= 0)
      return NULL;
    return base + static_cast<std::size_t>(dim) * static_cast<std::size_t>(AccelFieldStride_);
  }
  Real *GetDeviceOldAccelSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kOldAccel));
  }
  Real *GetDeviceOldAccelerationField(int dim) const noexcept {
    Real *base = GetDeviceOldAccelSlab();
    if (base == NULL || dim < 0 || dim >= GridRank || OldAccelFieldStride_ <= 0)
      return NULL;
    return base + static_cast<std::size_t>(dim) * static_cast<std::size_t>(OldAccelFieldStride_);
  }
  FLOAT *GetStoreDeviceParticlePosition(int dim) const noexcept;
  Real *GetStoreDeviceParticleVelocity(int dim) const noexcept;
  Real *GetStoreDeviceParticleMass() const noexcept;
  PINT *GetStoreDeviceParticleNumber() const noexcept;
  int *GetStoreDeviceParticleType() const noexcept;
  Real *GetStoreDeviceParticleAttribute(int attr) const noexcept;
  Real *GetStoreDeviceParticleAcceleration(int dim) const noexcept;
  std::uint8_t *GetDeviceParticleSlab() const noexcept {
    return static_cast<std::uint8_t *>(
        DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kParticles));
  }
  // Return device pointer to particle position component dim (code coords, 0..GridRank-1),
  // routing store-backed slices to the rank-level store; returns NULL if absent/out of range.
  FLOAT *GetDeviceParticlePosition(int dim) const noexcept {
    if (IsStoreBackedParticleSlice())
      return GetStoreDeviceParticlePosition(dim);
    std::uint8_t *base = GetDeviceParticleSlab();
    if (base == NULL || dim < 0 || dim >= GridRank)
      return NULL;
    return reinterpret_cast<FLOAT *>(base + ParticlePosOffsetBytes_[dim]);
  }
  // Return device pointer to particle velocity component dim (code units, 0..GridRank-1),
  // routing store-backed slices to the rank-level store; returns NULL if absent/out of range.
  Real *GetDeviceParticleVelocity(int dim) const noexcept {
    if (IsStoreBackedParticleSlice())
      return GetStoreDeviceParticleVelocity(dim);
    std::uint8_t *base = GetDeviceParticleSlab();
    if (base == NULL || dim < 0 || dim >= GridRank)
      return NULL;
    return reinterpret_cast<Real *>(base + ParticleVelOffsetBytes_[dim]);
  }
  Real *GetDeviceParticleMass() const noexcept {
    if (IsStoreBackedParticleSlice())
      return GetStoreDeviceParticleMass();
    std::uint8_t *base = GetDeviceParticleSlab();
    return (base != NULL) ? reinterpret_cast<Real *>(base + ParticleMassOffsetBytes_) : NULL;
  }
  PINT *GetDeviceParticleNumber() const noexcept {
    if (IsStoreBackedParticleSlice())
      return GetStoreDeviceParticleNumber();
    std::uint8_t *base = GetDeviceParticleSlab();
    return (base != NULL) ? reinterpret_cast<PINT *>(base + ParticleNumberOffsetBytes_) : NULL;
  }
  int *GetDeviceParticleType() const noexcept {
    if (IsStoreBackedParticleSlice())
      return GetStoreDeviceParticleType();
    std::uint8_t *base = GetDeviceParticleSlab();
    return (base != NULL) ? reinterpret_cast<int *>(base + ParticleTypeOffsetBytes_) : NULL;
  }
  // Return device pointer to particle attribute attr (0..ParticleSlabNumAttributes_-1),
  // routing store-backed slices to the rank-level store; returns NULL if absent/out of range.
  Real *GetDeviceParticleAttribute(int attr) const noexcept {
    if (IsStoreBackedParticleSlice())
      return GetStoreDeviceParticleAttribute(attr);
    std::uint8_t *base = GetDeviceParticleSlab();
    if (base == NULL || attr < 0 || attr >= ParticleSlabNumAttributes_)
      return NULL;
    return reinterpret_cast<Real *>(base + ParticleAttrOffsetBytes_[attr]);
  }
  Real *GetDeviceParticleAccelSlab() const noexcept {
    return static_cast<Real *>(
        DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kParticleAccel));
  }
  // Return device pointer to particle acceleration component dim (code units) using stride
  // ParticleAccelStride_, or from the rank-level store if slice-backed; NULL if absent/invalid.
  Real *GetDeviceParticleAcceleration(int dim) const noexcept {
    if (ParticleAccelIsStoreSlice_)
      return GetStoreDeviceParticleAcceleration(dim);
    Real *base = GetDeviceParticleAccelSlab();
    if (base == NULL || dim < 0 || dim >= ParticleAccelNumComponents_ || ParticleAccelStride_ <= 0)
      return NULL;
    return base + static_cast<std::size_t>(dim) * static_cast<std::size_t>(ParticleAccelStride_);
  }
  int *GetDeviceFlaggingField() const noexcept {
    return static_cast<int *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kFlagging));
  }
  const enzo::GridDeviceState &GetDeviceState() const noexcept { return DeviceState_; }

  /* Batched level timestep reduction. */
  static Real ComputeTimeStepBatched(HierarchyEntry *Grids[], int NumberOfGrids, int level);
  int AddRandomForcing(Real *norm, Real dtTopGrid);
  int PrepareRandomForcingNormalization(Real *GlobVal, int GlobNum);
  int ReadRandomForcingFields(FILE *main_file_pointer, char DataFilename[]);

  int AddFields(int TypesToAdd[], int NumberOfFields);
  int DeleteObsoleteFields(int *ObsoleteFields, int NumberOfObsoleteFields);

  inline bool isLocal() { return MyProcessorNumber == ProcessorNumber; };

 private:
  //  int ReadRandomForcingFields(FILE *main_file_pointer);
 public:
  /* TurbulenceSimulation: initialize grid. */

#define TURBULENCE_INIT_PARAMETERS_DECL                                                           \
  Real TurbulenceSimulationInitialDensity,                                                        \
      Real TurbulenceSimulationInitialDensityPerturbationAmplitude,                               \
      Real TurbulenceSimulationInitialTemperature, Real TurbulenceSimulationInitialPressure,      \
      Real TurbulenceSimulationInitialMagneticField[], char *TurbulenceSimulationMagneticNames[], \
      char *TurbulenceSimulationDensityName, char *TurbulenceSimulationTotalEnergyName,           \
      char *TurbulenceSimulationGasPressureName, char *TurbulenceSimulationGasEnergyName,         \
      char *TurbulenceSimulationVelocityNames[], char *TurbulenceSimulationRandomForcingNames[],  \
      int TurbulenceSimulationSubgridsAreStatic, int TotalRefinement

#define TURBULENCE_INIT_PARAMETERS                                                             \
  TurbulenceSimulationInitialDensity, TurbulenceSimulationInitialDensityPerturbationAmplitude, \
      TurbulenceSimulationInitialTemperature, TurbulenceSimulationInitialPressure,             \
      TurbulenceSimulationInitialMagneticField, TurbulenceSimulationMagneticNames,             \
      TurbulenceSimulationDensityName, TurbulenceSimulationTotalEnergyName,                    \
      TurbulenceSimulationGasPressureName, TurbulenceSimulationGasEnergyName,                  \
      TurbulenceSimulationVelocityNames, TurbulenceSimulationRandomForcingNames,               \
      TurbulenceSimulationSubgridsAreStatic, TotalRefinement

  int TurbulenceSimulationInitializeGrid(TURBULENCE_INIT_PARAMETERS_DECL);
  int ComputeRandomForcingFields(int mode);

  // The following are private since they should only be called by
  // TurbulenceSimulationInitializeGrid()

 private:
  //  int TurbulenceSimulationInitializeGrid(TURBULENCE_INIT_PARAMETERS_DECL);
 public:
  /* Stochastic forcing: initialization. */

  int DrivenFlowInitializeGrid(Real StochasticFlowDensity, Real StochasticFlowPressure,
                               Real InitialBField, int SetBaryonFields);  // WS

  /* Stochastic forcing: Calculate initial phase factors and phase multiplicators
    for the inverse FT of the forcing spectrum onto a particular grid domain */

  void Phases();  // WS

  /* Stochastic forcing: Compute physical force field via inverse FT of the forcing pectrum */

  int FTStochasticForcing(int FieldDim);  // WS

  /* START Subgrid-scale modeling framework by P. Grete */

  // Jacobians to be used in SGS model
  Real *JacVel[MAX_DIMENSION][MAX_DIMENSION];
  Real *JacB[MAX_DIMENSION][MAX_DIMENSION];

  Real *FilteredFields[7];  // filtered fields: rho, xyz-vel, Bxyz

  // the scale-similarity model needs mixed filtered quantities
  Real *FltrhoUU[6];
  Real *FltBB[6];
  Real *FltUB[3];

  int SGSUtil_ComputeJacobian(Real *Jac[][MAX_DIMENSION], Real *field1, Real *field2, Real *field3);
  int SGSUtil_ComputeMixedFilteredQuantities();
  int SGSUtil_FilterFields();

  // the general functions that add the SGS terms to the dynamic eqns.
  int SGS_AddEMFTerms(Real **dU);
  int SGS_AddMomentumTerms(Real **dU);

  // the different SGS models
  void SGS_AddEMF_eddy_resistivity(Real **EMF);
  void SGS_AddEMF_nonlinear_compressive(Real **EMF);
  void SGS_AddMom_nonlinear_kinetic(Real **Tau);
  void SGS_AddMom_nonlinear_kinetic_scaled(Real **Tau);
  void SGS_AddMom_nonliner_magnetic(Real **Tau);
  void SGS_AddMom_eddy_viscosity_scaled(Real **Tau);
  void SGS_AddMom_scale_similarity_kinetic(Real **Tau);
  void SGS_AddMom_scale_similarity_magnetic(Real **Tau);
  void SGS_AddEMF_scale_similarity(Real **EMF);

  /* END Subgrid-scale modeling framework by P. Grete */

  /* Comoving coordinate expansion terms. */

  int ComovingExpansionTerms();

  /* Adjust the gravity source terms for comoving coordinates. */

  int ComovingGravitySourceTerm();

  /* Star Particle handler routine. */

  int StarParticleHandler(HierarchyEntry *SubgridPointer, int level, Real dtLevelAbove,
                          Real TopGridTimeStep);

  int ActiveParticleHandler(HierarchyEntry *SubgridPointer, int level, Real dtLevelAbove,
                            int &NumberOfNewActiveParticles);

  int ActiveParticleHandler_Convert(HierarchyEntry *SubgridPointer, int level, int gridnum,
                                    int &NumberOfNewActiveParticles);

  int DetermineActiveParticleTypes(char **ActiveParticleType);
  /* Append and detach active particles data to 'normal' particle
     arrays */

  int AddActiveParticles(ActiveParticleList<ActiveParticleType> &NewParticles, int start, int end);
  int AddActiveParticle(ActiveParticleType *ThisParticle);
  int DebugActiveParticles(int level);

  /* Create flat arrays of active particle data */

  void GetActiveParticlePosition(FLOAT *ActiveParticlePosition[]);

  /* Get the active particle mass as a flat array (1D) */

  void GetActiveParticleMass(Real *ActiveParticleMass);
  void GetActiveParticleFixedInSpace(int *ActiveParticleFixedInSpace);

  /* Calculate the potential across the grid. */
  void CalculatePotentialField(Real *PotentialField, int DensNum, Real DensityUnits, Real TimeUnits,
                               Real LengthUnits);

  /* Find the minumum of the potential in a given region */
  Real FindMinimumPotential(FLOAT *cellpos, FLOAT radius, Real *PotentialField);

  /* Find the Jeans mass for the grid */
  Real CalculateJeansMass(int DensNum, Real *T, Real DensityUnits);
  /* Find the total thermal energy in a given region */
  Real FindTotalThermalEnergy(FLOAT *cellpos, FLOAT radius, int GENum);

  /* Find the total  energy in a given region */
  Real FindTotalEnergy(FLOAT *cellpos, FLOAT radius, int TENum);

  /* Find the total mass in the grid */
  Real FindMassinGrid(int DensNum);

  /* Find the average temperature in the control region */
  Real FindAverageTemperatureinRegion(Real *temperature, FLOAT *cellpos, FLOAT radius);

  /* Find the total gravitational energy in a given region */
  Real FindTotalGravitationalEnergy(FLOAT *cellpos, FLOAT radius, int gpotNum, int densNum,
                                    Real DensityUnits, Real LengthUnits, Real VelocityUnits);

  /* Find the total kinetic energy in a given region */
  Real FindTotalKineticEnergy(FLOAT *cellpos, FLOAT radius, int densNum, int vel1Num, int vel2Num,
                              int vel3Num);

  /* Returns averaged velocity from the 6 neighbor cells and itself */

  std::array<Real, MAX_DIMENSION> AveragedVelocityAtCell(int index, int DensNum, int Vel1Num);
  std::array<Real, MAX_DIMENSION> AveragedVelocityAtCell3D(int index, int DensNum, int Vel1Num);

  /* Particle splitter routine. */

  int ParticleSplitter(int level, int iter, int NumberOfIDs, long *MustRefineIDs);

  int CreateChildParticles(Real dx, int NumberOfParticles, Real *ParticleMass, int *ParticleType,
                           FLOAT *ParticlePosition[], Real *ParticleVelocity[],
                           Real *ParticleAttribute[], FLOAT *CellLeftEdge[], int *GridDimension,
                           int MaximumNumberOfNewParticles, int iter, int *NumberOfNewParticles);

  /* Magnetic field resetting routine. */

  int MagneticFieldResetter(int level);

  /* Apply a time-action to a grid. */

  int ApplyTimeAction(int Type, Real Parameter);

  /* Routine to set the tracer particle velocities from the grid velocity. */

  int TracerParticleSetVelocity();

  /* Creates tracer particles in this grid. */

  int TracerParticleCreateParticles(FLOAT LeftEdge[], FLOAT RightEdge[], FLOAT Spacing,
                                    PINT &TotalParticleCount);

  /* ShearingBox: initialize grid. */

  int ShearingBoxInitializeGrid(Real ThermalMagneticRatio, Real fraction, Real ShearingGeometry,
                                int InitialMagneticFieldConfiguration);

  int ShearingBox2DInitializeGrid(Real ThermalMagneticRatio, Real fraction, Real ShearingGeometry,
                                  int InitialMagneticFieldConfiguration);

  int ShearingBoxStratifiedInitializeGrid(Real ThermalMagneticRatio, Real fraction,
                                          Real ShearingGeometry,
                                          int InitialMagneticFieldConfiguration);

  /* FDM: Test Problem Initialize Grid for Fuzzy Dark Matter */
  int LightBosonInitializeGrid(Real CenterPosition, int LightBosonProblemType);
  /* FDM: Test Problem Initialize Grid for Fuzzy Dark Matter */
  int FDMCollapseInitializeGrid(int UseParticles, Real ParticleMeanDensity);
  /* FDM: ParallelIO version of the problem */
  int ParallelFDMCollapseInitializeGrid(char *FDMCollapseRePsiName, char *FDMCollapseImPsiName,
                                        char *FDMCollapseAbsBdName, int FDMUseParticles,
                                        Real FDMParticleMeanDensity,
                                        int FDMCollapseSubgridsAreStatic, int TotalRefinement);
  // -------------------------------------------------------------------------
  // Analysis functions for AnalysisBaseClass and it's derivatives.
  //

  // Flag cells that overlap a subgrid (used for analysis).
  int FlagRefinedCells(grid *Subgrid);

  // Return TRUE if [GridLeftEdge, GridRightEdge) strictly overlaps [LeftEdge, RightEdge) on
  // all GridRank axes (code coords); touching faces return FALSE.
  inline int IsInVolume(float *LeftEdge, float *RightEdge) {
    for (int i = 0; i < GridRank; i++) {
      if ((GridLeftEdge[i] >= RightEdge[i]) || (GridRightEdge[i] <= LeftEdge[i])) {
        return FALSE;
      }
    }
    return TRUE;
  }
  // Double-precision overload: TRUE on strict box overlap in code coords (FALSE if touching).
  inline int IsInVolume(double *LeftEdge, double *RightEdge) {
    for (int i = 0; i < GridRank; i++) {
      if ((GridLeftEdge[i] >= RightEdge[i]) || (GridRightEdge[i] <= LeftEdge[i])) {
        return FALSE;
      }
    }
    return TRUE;
  }
  // Extended-precision overload: TRUE on strict box overlap in code coords (FALSE if touching).
  inline int IsInVolume(long double *LeftEdge, long double *RightEdge) {
    for (int i = 0; i < GridRank; i++) {
      if ((GridLeftEdge[i] >= RightEdge[i]) || (GridRightEdge[i] <= LeftEdge[i])) {
        return FALSE;
      }
    }
    return TRUE;
  }

  // Check to see if a FLOAT point is in the grid.
  inline int PointInGrid(float *point) {
    for (int i = 0; i < GridRank; i++) {
      if (((point[i] >= GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline int PointInGrid(double *point) {
    for (int i = 0; i < GridRank; i++) {
      if (((point[i] >= GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline int PointInGrid(long double *point) {
    for (int i = 0; i < GridRank; i++) {
      if (((point[i] >= GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }

  // Check to see if a FLOAT point is in the grid (excluding boundaries)
  inline int PointInGridNB(float *point) {
    for (int i = 0; i < GridRank; i++) {
      if (((point[i] > GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline int PointInGridNB(double *point) {
    for (int i = 0; i < GridRank; i++) {
      if (((point[i] > GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline int PointInGridNB(long double *point) {
    for (int i = 0; i < GridRank; i++) {
      if (((point[i] > GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }

  // Flags a 3D array where the grid overlaps.
  // Very similar to the FastSib stuff. (I think.)
  void FlagGridArray(HierarchyEntry ***GridArray, int *dx, Real *cell_width, HierarchyEntry *my_HE);

  /* Includes for analysis tools */

//#ifdef ANALYSIS_TOOLS
#include "../anyl/Grid_AnalyzeClusters.h"
  //#endif

#ifdef USE_PYTHON
  void ConvertToNumpy(int GridID, PyArrayObject *container[], int ParentID, int level,
                      FLOAT WriteTime);
#endif
#ifdef USE_LIBYT
  void ConvertToLibyt(int LocalGridID, int GlobalGridID, int ParentID, int level,
                      yt_grid &GridInfo);
#endif
  //------------------------------------------------------------------------
  // Methods for star formation
  //------------------------------------------------------------------------

  int ReturnNumberOfStars(void) { return NumberOfStars; };
  void SetNumberOfStars(int value) { NumberOfStars = value; };

  // For once-per-rootgrid-timestep star formation.
  void SetMakeStars(void) { MakeStars = 1; };

  int RemoveParticle(PINT ID, bool disable = false);

  int RemoveActiveParticle(PINT ID, int NewProcessorNumber);

  int AddFeedbackSphere(Star *cstar, int level, Real radius, Real DensityUnits, Real LengthUnits,
                        Real VelocityUnits, Real TemperatureUnits, Real TimeUnits,
                        double EjectaDensity, double EjectaMetalDensity, double EjectaThermalEnergy,
                        double Q_HI, double sigma_HI, Real deltaE, int &CellsModified);

  int AddH2Dissociation(int NumberOfSources);
  static int AddH2DissociationBatch(grid **Grids, int NumberOfGrids, int NumberOfSources);
  static int EvaluateOpticallyThinRadiationBatch(grid **Grids, int NumberOfGrids, FLOAT EvalTime,
                                                 int NumberOfSources = 0);

  int AddH2DissociationFromTree(void);
  int AddH2DissociationFromSources(void);

  int ReturnStarStatistics(int &Number, Real &minLife);

  int AccreteOntoAccretingParticle(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                   Real *AccretionRate);

  Real CalculateSmartStarAccretionRate(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                       FLOAT *KernelRadius, FLOAT *KernelNormalization);
  int CalculateSpecificQuantities(FLOAT *SinkParticlePos, FLOAT *CLEdge, Real *vgas, Real msink,
                                  Real *vsink, int *numpoints);
  int RemoveMassFromGrid(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                         Real AccretionRate, Real *AccretedMass, Real *DeltaV, FLOAT KernelRadius,
                         FLOAT KernelNormalization, Real MaxAccretionRate);

  int GetVorticityComponent(FLOAT *pos, FLOAT *vorticity);
  Real CenAccretionRate(Real density, FLOAT AccretionRadius, FLOAT *pos, Real *vel, Real mparticle);
  Real ConvergentMassFlowSurface(int DensNum, int Vel1Num, FLOAT AccretionRadius, FLOAT *pos,
                                 Real *vel, Real SSmass, Real Gcode, int GENum);
  Real ConvergentMassFlowGauss(int DensNum, int Vel1Num, FLOAT AccretionRadius, FLOAT *pos,
                               Real *vel, Real SSmass, Real Gcode, int GENum);
  Real CalculateCirculisationSpeed(int Vel1Num, FLOAT AccretionRadius, FLOAT *pos, Real *vel);
  FLOAT CalculateBondiHoyleRadius(Real mparticle, Real *vparticle, Real CellTemperature);
  int AddMassAndMomentumToAccretingParticle(Real GlobalSubtractedMass,
                                            Real GlobalSubtractedMomentum[],
                                            ActiveParticleType *ThisParticle,
                                            LevelHierarchyEntry *LevelArray[]);

  int ApplyGalaxyParticleFeedback(ActiveParticleType **ThisParticle);

  int ApplyGalaxyParticleGravity(ActiveParticleType **ThisParticle);

  int ApplySmartStarParticleFeedback(ActiveParticleType **ThisParticle);

  int ApplySphericalFeedbackToGrid(ActiveParticleType **ThisParticle, Real EjectaDensity,
                                   Real EjectaThermalEnergy, Real EjectaMetalDensity,
                                   FLOAT FeedbackRadius = -1.0);

  //------------------------------------------------------------------------
  // Radiative transfer methods that don't fit in the TRANSFER define
  //------------------------------------------------------------------------

  int IdentifyRadiativeTransferFields(int &kphHINum, int &gammaNum, int &kphHeINum, int &kphHeIINum,
                                      int &kdissH2INum, int &kphHMNum, int &kdissH2IINum);

#ifdef TRANSFER
#include "PhotonGrid_Methods.h"
#endif /* TRANSFER */

  //------------------------------------------------------------------------
  // Vertex interpolation (for streaming data)
  //------------------------------------------------------------------------

  int ComputeVertexCenteredField(int Num);

  Real ComputeInterpolatedValue(int Num, int vci, int vcj, int vck, Real mx, Real my, Real mz);

  int NeighborIndices(int index, int vi[]);
  int NeighborVertexIndices(int index, int vi[]);

  // Release and null out all allocated vertex-centered InterpolatedField streaming buffers.
  void DeleteInterpolatedFields() {
    int i;
    for (i = 0; i < NumberOfBaryonFields; i++)
      if (InterpolatedField[i] != NULL) {
        delete[] InterpolatedField[i];
        InterpolatedField[i] = NULL;
      }
  }

  void ConvertColorFieldsToFractions();
  void ConvertColorFieldsFromFractions();
  void CopyDarkMatterFieldForSubgrid(int level, Real *dmfield);

  //-----------------------------------------------------------------------
  //  Returns radiative cooling by component
  //-----------------------------------------------------------------------

  int ComputeLuminosity(Real *luminosity, int NumberOfLuminosityFields);
  int ComputeMetalLineLuminosity(Real *total_luminosity, Real *all_emis, Real *temperature);

  //------------------------------------------------------------------------
  //  Shearing Boundary Conditions
  //------------------------------------------------------------------------

  bool isTopGrid() {
    for (int i = 0; i < GridRank; i++) {
      if (CellWidth[i][0] < TopGridDx[i] * 0.95)
        return FALSE;
      if (CellWidth[i][0] > TopGridDx[i] * 1.05)
        return FALSE;
    }
    return TRUE;
  };

  //------------------------------------------------------------------------
  //  Misc.
  //------------------------------------------------------------------------

  int FindMinimumParticleMass(Real &min_mass, int level);

  int FindMassiveParticles(Real min_mass, int level, FLOAT *pos[], int &npart, int CountOnly);

  //------------------------------------------------------------------------
  //  Inline FOF halo finder and particle interpolation using a tree
  //------------------------------------------------------------------------

  int MoveParticlesFOF(int level, FOF_particle_data *&P, int &Index, FOFData AllVars,
                       Real VelocityUnits, double MassUnits, int CopyDirection);

  int InterpolateParticlesToGrid(FOFData *D);

  //------------------------------------------------------------------------
  // new hydro & MHD routines
  //------------------------------------------------------------------------

  int ClusterSMBHFeedback(int level);
  int ClusterSMBHEachGridGasMass(int level);
  int OldStarFeedback();
  int AddStellarWind();
  int SetNumberOfColours(void);
  int CollectAdvectedColourFields(int colnum[], int max_col, int &num_colours_out) const;
  int CollectRKPassiveScalarFields(int &nspecies_out, int &ncolor_out, int *bf_slots_out,
                                   int max_slots) const;
  void ZeroFluxes(fluxes *SubgridFluxes[], int NumberOfSubgrids);
  int RungeKutta2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                          ExternalBoundary *Exterior);
  int RungeKutta2_2ndStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                          ExternalBoundary *Exterior);
  static int SolveRK2_Batch(grid *const grids[], int num_grids, int stage, int level,
                            const int num_subgrids[], fluxes *const *const subgrid_fluxes[],
                            int region_mode = 0, std::uint8_t *dep_tok = nullptr,
                            void *session_void = nullptr, int fallback_mode = 0,
                            int *failed_flags = nullptr, int fb_substeps = 1, int fb_sub_idx = 0);
  static void FinalizeRK2_BatchStage(grid *const grids[], int num_grids, int stage);
  int TurbulenceInitializeGrid(Real CloudDensity, Real CloudSoundSpeed, FLOAT CloudRadius,
                               Real CloudMachNumber, Real CloudAngularVelocity, Real InitialBField,
                               int SetTurbulence, int CloudType, int TurbulenceSeed, int PutSink,
                               int level, int SetBaryonFields);
  int Collapse3DInitializeGrid(int n_sphere, FLOAT r_sphere[MAX_SPHERES],
                               FLOAT rc_sphere[MAX_SPHERES], Real rho_sphere[MAX_SPHERES],
                               Real p_sphere[MAX_SPHERES], Real cs_sphere[MAX_SPHERES],
                               FLOAT sphere_position[MAX_SPHERES][MAX_DIMENSION],
                               Real omega_sphere[MAX_SPHERES], int sphere_type[MAX_SPHERES],
                               Real rho_medium, Real p_medium, int level);
  int Collapse1DInitializeGrid(FLOAT r_sphere, FLOAT rc_sphere, Real rho_sphere, Real p_sphere,
                               Real cs_sphere, Real omega_sphere, int sphere_type, Real rho_medium,
                               Real p_medium);
  int MHD1DTestInitializeGrid(Real rhol, Real rhor, Real vxl, Real vxr, Real vyl, Real vyr,
                              Real vzl, Real vzr, Real pl, Real pr, Real Bxl, Real Bxr, Real Byl,
                              Real Byr, Real Bzl, Real Bzr);
  int MHD1DTestWavesInitializeGrid(Real rhol, Real vxl, Real vyl, Real vzl, Real etotl, Real Bxl,
                                   Real Byl, Real Bzl);
  int MHD2DTestInitializeGrid(int MHD2DProblemType, int UseColour, Real RampWidth, Real rhol,
                              Real rhou, Real vxl, Real vxu, Real vyl, Real vyu, Real pl, Real pu,
                              Real Bxl, Real Bxu, Real Byl, Real Byu, int SetBaryonFields);
  int MHD3DTestInitializeGrid(int MHD3DProblemType, Real rhol, Real rhou, Real vxl, Real vxu,
                              Real vyl, Real vyu, Real pl, Real pu, Real Bxl, Real Bxu, Real Byl,
                              Real Byu);
  int CollapseMHD3DInitializeGrid(int n_sphere, FLOAT r_sphere[MAX_SPHERES],
                                  FLOAT rc_sphere[MAX_SPHERES], Real rho_sphere[MAX_SPHERES],
                                  Real p_sphere[MAX_SPHERES], Real cs_sphere[MAX_SPHERES],
                                  FLOAT sphere_position[MAX_SPHERES][MAX_DIMENSION],
                                  Real omega_sphere[MAX_SPHERES], Real turb_sphere[MAX_SPHERES],
                                  Real Bnaught, Real theta_B, int Bdirection,
                                  int sphere_type[MAX_SPHERES], Real rho_medium, Real p_medium,
                                  int level, int SetBaryonFields);
  int MHDTurbulenceInitializeGrid(Real rho_medium, Real cs_medium, Real mach, Real Bnaught,
                                  int seed, int level, int SetBaryonFields);
  int MHDDecayingRandomFieldInitializeGrid(Real rho_medium, Real cs_medium, Real mach, Real Bnaught,
                                           int seed, Real Sindex, Real Skmin, Real Skmax, int level,
                                           int SetBaryonFields);

  int PrepareVelocityNormalization(double *v_rms, double *Volume);
  int NormalizeVelocities(Real factor);

  int PrepareAlfvenVelocityNormalization(double *v_rms, double *Volume);
  int NormalizeMagneticFields(Real factor);

  int GalaxyDiskInitializeGrid(
      int NumberOfHalos, FLOAT HaloRadius[MAX_SPHERES], FLOAT HaloCoreRadius[MAX_SPHERES],
      Real HaloDensity[MAX_SPHERES], Real HaloTemperature[MAX_SPHERES],
      FLOAT HaloPosition[MAX_SPHERES][MAX_DIMENSION], Real HaloSpin[MAX_SPHERES],
      Real HaloVelocity[MAX_SPHERES][MAX_DIMENSION], Real HaloAngVel[MAX_SPHERES],
      Real HaloMagneticField, FLOAT DiskRadius[MAX_SPHERES], FLOAT DiskHeight[MAX_SPHERES],
      Real DiskDensity[MAX_SPHERES], Real DiskTemperature[MAX_SPHERES],
      Real DiskMassFraction[MAX_SPHERES], Real DiskFlaringParameter[MAX_SPHERES],
      int GalaxyType[MAX_SPHERES], int UseParticles, int UseGas,
      Real UniformVelocity[MAX_DIMENSION], Real MediumTemperature, Real MediumDensity, int level);
  int AGNDiskInitializeGrid(Real BlackHoleMass, int BlackHoleType, int DiskType, Real DiskDensity,
                            Real DiskTemperature, FLOAT DiskRadius, FLOAT DiskHeight, int UseGas,
                            int level);
  int MHDRK2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                     ExternalBoundary *Exterior);
  int MHDRK2_2ndStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                     ExternalBoundary *Exterior);

  /* Poisson clean routines */

  int PoissonSolver(int level, bool *cleaned_out = NULL);

  int PoissonSolverSOR();
  int PoissonSolverSOR2();
  int PoissonSolverFFT();
  int PoissonSolverMultigrid();

  int PoissonSolverCGA(int difftype, double *divB_p);
  template <typename T>
  int multA(T *input, T *output, int *MatrixStartIndex, int *MatrixEndIndex);
  template <typename T>
  int multA2(T *input, T *output, int *MatrixStartIndex, int *MatrixEndIndex);
  template <typename T>
  T dot(T *a, T *b, int size);
  template <typename T>
  int setNeumannBC(T *x, int *MatrixStartIndex, int *MatrixEndIndex, int type);
  template <typename T>
  int setDirichletBC(T *x, int *MatrixStartIndex, int *MatrixEndIndex);

  int PoissonCleanStep(int level);

  int GetIndex(int i, int j, int k) {
    return i + j * (GridDimension[0]) + k * (GridDimension[0]) * (GridDimension[1]);
  }

  int PoissonSolverTestInitializeGrid(int TestType, Real GeometryControl);

  int PrintToScreenBoundaries(Real *field, const char *display, int direction, int slice, int check,
                              Real diffvalue);
  int PrintToScreenBoundaries(Real *field, const char *display, int direction, int slice);
  int PrintToScreenBoundaries(Real *field, const char *display);
  int PrintToScreenBoundaries();
  int PrintToScreenBoundaries(int field);

  int getField(int i) { return FieldType[i]; };

  int ReduceWindBoundary();

  /* New particle routines */
  int CheckParticle();

  int ReturnMaximumParticleNumber();

  int ReturnNumberOfNewParticles() {
    int np = 0;
    for (int n = 0; n < NumberOfParticles; n++)
      if (ParticleNumber[n] < 0)
        np++;
    return np;
  };

  /* Non-ideal effects */

  int AddViscosity();
  int ComputeViscosity(Real *viscosity, int DensNum);
  static int AddViscosityBatch(grid *const grids[], int num_grids);

  int AddAmbipolarDiffusion();
  static int AddAmbipolarDiffusionBatch(grid *const grids[], int num_grids);

  int AddResistivity();
  int ComputeResistivity(Real *resistivity, int DensNum);
  static int AddResistivityBatch(grid *const grids[], int num_grids);
  /* END OF NEW STANFORD HYDRO/MHD ROUTINES */

  int SolveMHD_Li(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                  Real *CellWidthTemp[], std::int64_t GridGlobalStart[], int GravityOn,
                  int NumberOfColours, int colnum[], Real **Fluxes);

  //Variables
  //CenteredB is used in the Riemann solver (SolveMHDequations) and the timestep (dtMagnetic)
  //MagneticField is the face centered magnetic field, and is the quantity ultimately updated by the
  //CT style algorithm.
  Real *MagneticField[3];
  Real *ElectricField[3];
  Real *AvgElectricField[3];
  Real *OldMagneticField[3];
  Real *OldElectricField[3];
  //Magnetic dimensions: MagneticDims[field][axis]
  int MagneticDims[3][3], ElectricDims[3][3];
  int MHDStartIndex[3][3], MHDEndIndex[3][3];    //For the MagneticField
  int MHDeStartIndex[3][3], MHDeEndIndex[3][3];  //Electric Field
  int MHDAdd[3][3];  //How much to add to Barryon Dimensions.  MHDAdd[i][j]=KronikerDelta(i,j)
  int MagneticSize[3];
  int ElectricSize[3];

  Real dtParent;  //used for the Electric Field update.

  //MHDParentTemp is used for the interpolation.
  //It's a member of the grid class because it's also used in CopyZonesFromGrid,
  //for the prolongation (see Balsara's AMR MHD paper), which has no knowledge of the parent.

  Real *MHDParentTemp[3];
  Real *MHDChildTemp[3];
  int MHDParentTempPermanent[3];
  int MHDRefinementFactors[3];
  int MHDProlongOffset[3];
  int MHDProlongTempDim[3];
  bool MHDProlongActive;
  FLOAT ParentDx, ParentDy, ParentDz;

  Real *DyBx, *DzBx, *DyzBx;
  Real *DxBy, *DzBy, *DxzBy;
  Real *DxBz, *DyBz, *DxyBz;
  int *DBxFlag, *DByFlag, *DBzFlag;

  int MHD_Diagnose(const char *message, Real *&DivB);
  inline int indexb1(int i, int j, int k) {
    return i + MagneticDims[0][0] * (j + MagneticDims[0][1] * k);
  }
  inline int indexb2(int i, int j, int k) {
    return i + MagneticDims[1][0] * (j + MagneticDims[1][1] * k);
  }
  inline int indexb3(int i, int j, int k) {
    return i + MagneticDims[2][0] * (j + MagneticDims[2][1] * k);
  }
  int MHD_CID(LevelHierarchyEntry *OldFineLevel, TopGridData *MetaData, int Offset[], int TempDim[],
              int Refinement[]);
  int MHD_CIDFromParent(LevelHierarchyEntry *OldFineLevel, grid *ParentGrid, TopGridData *MetaData);
  int MHD_CIDWorker(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]);
  int MHD_ProlongFinalize(void);
  int MHD_ProlongAllocate(int *ChildDim);
  int MHD_DCheck(int *ChildDim, const char *mess);
  int MHD_ProlongFree();
  void MHD_SetupDims(void);
  //Evolution/AMR routines
  int SolveMHDEquations(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[], int level,
                        int grid);
  int ComputeElectricField(Real dT, Real **Fluxes);
  int MHD_Curl(int *Start, int *End, int Method);
  int CenterMagneticField(int *Start = NULL, int *End = NULL, bool preserve_thermal_energy = false);
  int CenterMagneticFieldGhostOnly(bool preserve_thermal_energy = true);

  int ClearAvgElectricField();
  int MHD_UpdateMagneticField(int level, LevelHierarchyEntry *Level,
                              int TimeIsBeforeSetLevelTimestep);
  int MHD_ProjectFace(grid &ParentGrid, boundary_type LeftFaceBoundaryCondition[],
                      boundary_type RightFaceBoundaryCondition[]);
  int MHD_ProjectFaceShift(grid &ParentGrid, const int shift[3]);

  //Test Problems
  int MHDBlastInitializeGrid(Real Density0, Real Density1, Real Energy0, Real Energy1,
                             Real Velocity0[], Real Velocity1[], Real B0[], Real B1[],
                             Real MetalDensity0, Real MetalDensity1, int UseMetal,
                             Real MetalOffsetInX, Real Radius, Real MHDBlastCenter[],
                             int LongDimension, Real PerturbAmplitude, int PerturbMethod,
                             Real PerturbWavelength[], int InitStyle);
  int MHDOrszagTangInitGrid(Real Density, Real Pressure, Real V0, Real B0);
  int MHDLoopInitGrid(Real LoopDensity, Real Pressure, Real Vx, Real Vy, Real Vz, Real B0, FLOAT R0,
                      FLOAT Center[], int CurrentAxis);

  //See Grid_MHDCTEnergyToggle.C for details on these functions.
  Real *MHDCT_temp_conserved_energy;
  int MHDCT_ConvertEnergyToConservedC();
  int MHDCT_ConvertEnergyToSpecificC();
  int MHDCT_ConvertEnergyToConservedS();
  int MHDCT_ConvertEnergyToSpecificS();

  // used if UseMagneticSupernovaFeedback is turned on
  int AddMagneticSupernovaeToList();
  //List of SuperNova objects that each grid needs to keep track of
  std::vector<SuperNova> MagneticSupernovaList;

  // Monte Carlo tracer particle per-grid count cache (synchronized across ranks).
  int NumberOfMonteCarloTracers;
  int ReturnNumberOfMonteCarloTracers() const { return NumberOfMonteCarloTracers; }
  void SetNumberOfMonteCarloTracers(int num) { NumberOfMonteCarloTracers = num; }
};

int InitializeMBHInsertLocationTable();
int InitializeXrayEmissivityTable(const char *XrayTableFileName);
int InitializeElementalDensityTable();

// inline int grid::ReadRandomForcingFields (FILE *main_file_pointer);

// inline int grid::TurbulenceSimulationInitializeGrid (TURBULENCE_INIT_PARAMETERS_DECL);

#endif
