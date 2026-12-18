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
#include <vector>
#ifndef USE_HDF4
#include <hdf5.h>
#endif
#include "ProtoSubgrid.h"
#include "region.h"
#include "StarParticleData.h"
#include "ActiveParticleList.h"
#include "GridDeviceState.h"
#include "hydro_rk/SuperNova.h"
#include "EnzoGridContext.h"
#ifdef ECUDA
#include "hydro_rk/CudaMHD.h"
#endif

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
#define EnzoArrayInt EnzoArray<Eint>
#define EnzoArrayPINT EnzoArray<PINT>
#define EnzoArrayBool EnzoArray<bool>
#endif

//#ifdef ANALYSIS_TOOLS
#include "../anyl/AnalyzeClusters.h"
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

extern Eint CommunicationDirection;
struct LevelHierarchyEntry;
class ActiveParticleType;
class ActiveParticle_AccretingParticle;
namespace enzo::level {
struct LevelPipeline;
}

class grid {
  friend struct enzo::level::LevelPipeline;
#ifdef NEW_PROBLEM_TYPES
 protected:
#else
 private:
#endif
  //
  //  General grid class data
  //
  Eint GridRank;                       // number of dimensions
  Eint GridDimension[MAX_DIMENSION];   // total dimensions of all grids
  Eint GridStartIndex[MAX_DIMENSION];  // starting index of the active region
                                       //   (zero based)
  Eint GridEndIndex[MAX_DIMENSION];    // stoping index of the active region
                                       //   (zero based)
  FLOAT GridLeftEdge[MAX_DIMENSION];   // starting pos (active problem space)
  FLOAT GridRightEdge[MAX_DIMENSION];  // ending pos (active problem space)
  Eint GridLevel;                      // hierarchy level where this grid lives
  Real dtFixed;                        // current (fixed) timestep
  FLOAT Time;                          // current problem time
  FLOAT OldTime;                       // time corresponding to OldBaryonField
  Eint SubgridsAreStatic;              //
  Eint ID;                             // Grid ID Number
  Eint sfSeed;
  //
  //  Baryon grid data
  //
  Eint NumberOfBaryonFields;                             // active baryon fields
  Real *BaryonField[MAX_NUMBER_OF_BARYON_FIELDS];        // pointers to arrays
  Real *OldBaryonField[MAX_NUMBER_OF_BARYON_FIELDS];     // pointers to old arrays
  Real *InterpolatedField[MAX_NUMBER_OF_BARYON_FIELDS];  // For RT and movies
  Real *RandomForcingField[MAX_DIMENSION];               // pointers to arrays //AK
  Eint FieldType[MAX_NUMBER_OF_BARYON_FIELDS];

  // Contiguous 128-byte-padded slab backing & host/device residency state
  Real *BaryonSlab_;
  Real *BaryonSlabEnd_;
  std::size_t BaryonSlabBytes_;
  Eint BaryonFieldStride_;
  Eint BaryonSlabCapacityFields_;
  Real *OldBaryonSlab_;
  Real *OldBaryonSlabEnd_;
  std::size_t OldBaryonSlabBytes_;
  Eint OldBaryonFieldStride_;
  Eint OldBaryonSlabCapacityFields_;
  Real *MHDFieldSlab_;
  Real *MHDFieldSlabEnd_;
  std::size_t MHDFieldSlabBytes_;
  Eint MHDFieldOffsets_[9];
  Real *OldMHDFieldSlab_;
  Real *OldMHDFieldSlabEnd_;
  std::size_t OldMHDFieldSlabBytes_;
  Eint OldMHDFieldOffsets_[3];
  Real *PotentialSlab_;
  Real *PotentialSlabEnd_;
  std::size_t PotentialSlabBytes_;
  Eint PotentialSlabSize_;
  Real *GravMassSlab_;
  Real *GravMassSlabEnd_;
  std::size_t GravMassSlabBytes_;
  Eint GravMassSlabSize_;
  Real *GravMassParticlesSlab_;
  Real *GravMassParticlesSlabEnd_;
  std::size_t GravMassParticlesSlabBytes_;
  Eint GravMassParticlesSlabSize_;
  Real *AccelSlab_;
  Real *AccelSlabEnd_;
  std::size_t AccelSlabBytes_;
  Eint AccelFieldStride_;
  Real *OldAccelSlab_;
  Real *OldAccelSlabEnd_;
  std::size_t OldAccelSlabBytes_;
  Eint OldAccelFieldStride_;
  std::uint8_t *ParticleSlab_;
  std::uint8_t *ParticleSlabEnd_;
  std::size_t ParticleSlabBytes_;
  Eint ParticleSlabCapacity_;
  Eint ParticleSlabNumAttributes_;
  std::size_t ParticlePosOffsetBytes_[MAX_DIMENSION];
  std::size_t ParticleVelOffsetBytes_[MAX_DIMENSION];
  std::size_t ParticleMassOffsetBytes_;
  std::size_t ParticleNumberOffsetBytes_;
  std::size_t ParticleTypeOffsetBytes_;
  std::size_t ParticleAttrOffsetBytes_[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  Real *ParticleAccelSlab_;
  Real *ParticleAccelSlabEnd_;
  std::size_t ParticleAccelSlabBytes_;
  Eint ParticleAccelStride_;
  Eint ParticleAccelNumComponents_;
  Eint *FlaggingSlab_;
  Eint *FlaggingSlabEnd_;
  std::size_t FlaggingSlabBytes_;
  Eint FlaggingSlabSize_;
  enzo::GridDeviceState DeviceState_;
  FLOAT *CellLeftEdge[MAX_DIMENSION];
  FLOAT *CellWidth[MAX_DIMENSION];
  Real grid_BoundaryMassFluxContainer
      [MAX_NUMBER_OF_BARYON_FIELDS];  // locally stores mass flux across domain boundary
  fluxes *BoundaryFluxes;

  // For restart dumps

  Eint NumberOfSubgrids;
  fluxes **SubgridFluxStorage;

  Real CourantSafetyNumber;     // Hydro parameter
  Eint PPMFlatteningParameter;  // PPM parameter
  Eint PPMDiffusionParameter;   // PPM parameter
  Eint PPMSteepeningParameter;  // PPM parameter
                                //
                                //  Particle data
                                //
  Eint NumberOfParticles;
  FLOAT *ParticlePosition[MAX_DIMENSION];         // pointers to position arrays
  Real *ParticleVelocity[MAX_DIMENSION];          // pointers to velocity arrays
  Real *ParticleAcceleration[MAX_DIMENSION + 1];  //
  Real *ParticleMass;                             // pointer to mass array
  PINT *ParticleNumber;                           // unique identifier
  Eint *ParticleType;                             // type of particle
  Real *ParticleAttribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  //
  //  Star particle data
  //
  Eint NumberOfStars;
  Star *Stars;

  //
  //  Active particle data
  //
  Real *ActiveParticleAcceleration[MAX_DIMENSION + 1];
  Eint NumberOfActiveParticles;
  ActiveParticleList<ActiveParticleType> ActiveParticles;
  // At present this is synched up in CommunicationSyncNumberOfParticles.
  // Therefore below should be accurate as often as NumberOfParticles and
  // NumberOfActiveParticles are.
  Eint ActiveParticleTypeCount[MAX_ACTIVE_PARTICLE_TYPES];

  // For once-per-rootgrid-timestep star formation, the following flag
  // determines whether SF is about to occur or not. It's currently
  // (September 2023) only implemented for H2REG_STAR and NORMAL_STAR
  // but completely ignored for all other star makers.
  Eint MakeStars;

  //
  //  Gravity data
  //
  Real *PotentialField;
  Real *AccelerationField[MAX_DIMENSION];  // cell cntr acceleration at n+1/2
  Real *GravitatingMassField;
  FLOAT GravitatingMassFieldLeftEdge[MAX_DIMENSION];
  Eint GravitatingMassFieldDimension[MAX_DIMENSION];
  FLOAT GravitatingMassFieldCellSize;   // all dimensions must be the same
  Real *GravitatingMassFieldParticles;  // for particles only
  FLOAT GravitatingMassFieldParticlesLeftEdge[MAX_DIMENSION];
  FLOAT GravitatingMassFieldParticlesCellSize;
  Eint GravitatingMassFieldParticlesDimension[MAX_DIMENSION];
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
  Eint ProcLayout[MAX_DIMENSION];
  Eint ProcLocation[MAX_DIMENSION];
  Eint ProcNeighbors[MAX_DIMENSION][2];
//
//  Radiation data
//
#ifdef TRANSFER
  Real MaxRadiationDt;
#endif
  //
  //  Rebuild Hierarchy Temporaries
  //
  Eint *FlaggingField;              // Boolean flagging field (for refinement)
  Real *MassFlaggingField;          // Used by mass flagging criteria
  Real *ParticleMassFlaggingField;  // Used by particle mass flagging criteria
                                    //
                                    //  Parallel Information
                                    //
  Eint ProcessorNumber;
  //
  // Movie Data Format
  //
  Eint TimestepsSinceCreation;  // Not really since creation anymore...
                                // resets everytime the grid outputs

  // density and pressure history for one-zone collapse
  // for calculating effective gamma
  Real **freefall_density;
  Real **freefall_pressure;

  //
  // Performance counters for load balancing
  //
  Real ParentCostPerCell[MAX_COMPUTE_TIMERS];
  Real ParentEstimatedCostPerCell[MAX_COMPUTE_TIMERS];
  Real ObservedCost[MAX_COMPUTE_TIMERS];
  Real EstimatedCost[MAX_COMPUTE_TIMERS];

  //
  // Friends
  //
  friend Eint ExternalBoundary::Prepare(grid *TopGrid);
  friend Eint ProtoSubgrid::CopyFlaggedZonesFromGrid(grid *Grid);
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

#ifdef ECUDA
  //
  // CUDA MHD solver data
  //
  cuMHDData MHDData;
#endif

 public:
  // -------------------------------------------------------------------------
  //  Main hydro/AMR functions
  //

  /* Grid constructor (Set all data to null/default state). */

  grid();

  /* Grid deconstructor (free up memory usage) */

  ~grid();

  /* Read grid data from a file (returns: success/failure) */

  Eint ReadGrid(FILE *main_file_pointer, Eint GridID, char DataFilename[], Eint ReadText = TRUE,
                Eint ReadData = TRUE);

  /* Read grid data from a group file (returns: success/failure) */

#ifndef NEW_GRID_IO
  Eint Group_ReadGrid(FILE *fptr, Eint GridID, hid_t file_id, char DataFilename[], Eint ReadText,
                      Eint ReadData, bool ReadParticlesOnly = false);
#else
  Eint Group_ReadGrid(FILE *main_file_pointer, Eint GridID, hid_t file_id, char DataFilename[],
                      Eint ReadText = TRUE, Eint ReadData = TRUE, bool ReadParticlesOnly = false,
                      Eint ReadEverything = FALSE);
#endif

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

  Eint WriteCube(char *base_name, Eint grid_id, Eint TGdims[]);

  /* Write grid data to a file (returns: success/failure) */

  Eint WriteGrid(FILE *main_file_pointer, char *base_name, Eint grid_id);

  /* Write grid data to a group file (returns: success/failure) */

#ifndef NEW_GRID_IO
  Eint Group_WriteGrid(FILE *fptr, char *base_name, Eint grid_id, hid_t file_id);
#else
  Eint Group_WriteGrid(FILE *main_file_pointer, char *base_name, Eint grid_id, hid_t file_id,
                       Eint WriteEverything = FALSE);
#endif

  Eint WriteAllFluxes(hid_t grid_node);
  Eint WriteFluxGroup(hid_t top_group, fluxes *fluxgroup);

  Eint ReadAllFluxes(hid_t grid_node);
  Eint ReadFluxGroup(hid_t top_group, fluxes *fluxgroup);

  Eint FillFluxesFromStorage(Eint *ThisNumberOfSubgrids, fluxes ***fluxgroup) {
    *ThisNumberOfSubgrids = this->NumberOfSubgrids;
    *fluxgroup = this->SubgridFluxStorage;
    this->SubgridFluxStorage = NULL;
    if (ProcessorNumber != MyProcessorNumber)
      return -1;
    return 0;
  }

  /* Routines for writing/reading grid hierarchy information to/from
   HDF5 hierarchy file */
  Eint WriteHierarchyInformationHDF5(char *base_name, hid_t level_group_id, Eint level,
                                     Eint ParentGridIDs[], Eint NumberOfDaughterGrids,
                                     Eint DaughterGridIDs[], Eint NextGridThisLevelID,
                                     Eint NextGridNextLevelID, FILE *log_fptr);

  Eint ReadHierarchyInformationHDF5(hid_t Hfile_id, Eint GridID, Eint &Task,
                                    Eint &NextGridThisLevelID, Eint &NextGridNextLevelID,
                                    char DataFilename[], FILE *log_fptr);

  /* Write grid data to separate files (returns: success/failure) */

  Eint WriteGridX(FILE *main_file_pointer, char *base_name, Eint grid_id);

  /* Write task memory map */

  Eint WriteMemoryMap(FILE *file_pointer, char *base_name, Eint grid_id);

  /* Write grid-to-task map */

  Eint WriteTaskMap(FILE *file_pointer, char *base_name, Eint grid_id);

  /* Write grid hierarchy only */

  Eint WriteStuff(FILE *main_file_pointer, char *base_name, Eint grid_id);

  /* Interpolate to specified time and write unigrid cube data to a file
   (returns: success/failure). */

  Eint WriteCubeInterpolate(FLOAT WriteTime, char *base_name, Eint grid_id, Eint TGdims[]);

  /* Interpolate to specified time and write grid data to a file
   (returns: success/failure). */

  Eint WriteGridInterpolate(FLOAT WriteTime, FILE *main_file_pointer, char *base_name,
                            Eint grid_id);

  /* Interpolate to specified time and write grid data to a group file
   (returns: success/failure). */

  Eint Group_WriteGridInterpolate(FLOAT WriteTime, FILE *main_file_pointer, char *base_name,
                                  Eint grid_id, hid_t file_id);

  Eint ComputeVectorAnalysisFields(field_type fx, field_type fy, field_type fz, Real *&curl_x,
                                   Real *&curl_y, Real *&curl_z, Real *&div);

 private:
  Eint write_dataset(Eint ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                     void *data, Eint active_only = TRUE, Real *temp = NULL,
                     Eint *grid_start_index = NULL, Eint *grid_end_index = NULL,
                     Eint *active_dims = NULL, Eint *data_dims = NULL);
  Eint read_dataset(Eint ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                    void *read_to, Eint copy_back_active = FALSE, Real *copy_to = NULL,
                    Eint *active_dims = NULL, Eint *grid_start_index = NULL,
                    Eint *grid_end_index = NULL, Eint *data_dims = NULL);
  Eint ReadExtraFields(hid_t group_id);

 public:
  /* Compute the timestep constraint for this grid
    (for steps #3 and #4) */

  Real ComputeTimeStep();

  /* Set the timestep in this grid to the timestep in the argument
    (for step #3) */

  void SetTimeStep(Real dt) { dtFixed = dt; };

  /* Check timestep (dtFixed) against argument (return fail if dtFixed > dt).
    (for step #4) */

  Eint CheckTimeStep(Real dt) { return ((dtFixed > dt) ? FAIL : SUCCESS); };

  /* Return time, timestep */

  FLOAT ReturnTime() { return Time; };
  FLOAT ReturnOldTime() { return OldTime; };
  Real ReturnTimeStep() { return dtFixed; };
  // Get the volume of one cell on this grid
  Real GetVCell() { return CellWidth[0][0] * CellWidth[1][0] * CellWidth[2][0]; };

  /* Return, set grid ID */

  void SetGridID(Eint id) { ID = id; };
  Eint GetGridID(void) { return ID; };

  /* Return, set level of this grid */
  Eint GetLevel() { return GridLevel; };
  Eint SetLevel(Eint level) {
    if (level >= 0) {
      GridLevel = level;
      return SUCCESS;
    } else {
      return FAIL;
    }
  };

  /* Baryons: return field types. */

  Eint ReturnFieldType(Eint type[]) {
    for (Eint i = 0; i < NumberOfBaryonFields; i++)
      type[i] = FieldType[i];
    return SUCCESS;
  };

  /* Baryons: Interpolate (parental) grid in argument to current grid.
            (returns success or fail).
    (for step #16) */

  Eint InterpolateBoundaryFromParent(grid *ParentGrid);
  static Eint InterpolateBoundaryFromParentBatch(HierarchyEntry *Grids[], const Eint *local_indices,
                                                 Eint count);

  /* Member functions for dealing with thermal conduction */
  Eint ComputeHeat(Real dedt[]);            /* Compute Heat */
  Eint ConductHeat();                       /* Conduct Heat */
  Real ComputeConductionTimeStep(Real &dt); /* Estimate conduction time-step */

  /* FDM: functions for lightboson dark matter */
  Eint ComputeQuantumTimeStep(Real &dt); /* Estimate quantum time-step */
  /* Solver for Schrodinger Equation */
  Eint SchrodingerSolver(Eint nhy);

  /* Member functions for dealing with Cosmic Ray Diffusion */

  Eint ComputeAnisotropicCRDiffusion();  // Anisotropic CR Diffusion Method
  Eint ComputeCRDiffusion();             // Isotropic CR Diffusion Method
  Eint ComputeCRDiffusionTimeStep(Real &dt);
  Eint ComputeCRStreaming();  // Anisotropic CR Streaming Method
  Eint ComputeCRStreamingTimeStep(Real &dt);

  /* Baryons: Copy current solution to Old solution (returns success/fail)
    (for step #16) */

  Eint CopyBaryonFieldToOldBaryonField();
  static Eint CopyBaryonFieldToOldBaryonFieldBatch(grid *const grids[], Eint num_grids);
  Eint CopyOldBaryonFieldToBaryonField();

  /* Copy potential field to baryon potential for output purposes. */

  Eint CopyPotentialToBaryonField();

  /* Baryons: Update boundary according to the external boundary values
    (for step #16) */

  Eint SetExternalBoundaryValues(ExternalBoundary *Exterior);

  /* Baryons: solve hydro equations in this grid (returns: the fluxes of the
           subgrids in the argument).  Returns SUCCESS or FAIL.
    (for step #16) */

  Eint SolveHydroEquations(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                           Eint level);

  /* Baryons: return pointer to the BoundaryFluxes of this grid */

  Eint ReturnFluxDims(fluxes &f, Eint RefinementFactors[]);

  /* Baryons: prepare and clear the accumulated boundary fluxes for this grid.
    (for step #16) */

  void PrepareBoundaryFluxes();
  void ClearBoundaryFluxes();

  /* Baryons: projected solution in current grid to the grid in the 
           argument which must have a lower resolution (i.e. downsample 
           the current grid to the appropriate level).
    (for step #18) */

  Eint ProjectSolutionToParentGrid(grid &ParentGrid);
  static Eint ProjectSolutionToParentGridBatch(grid *const *Parents, grid *const *Subgrids,
                                               Eint npairs);

  /* Baryons: return boundary fluxes from this grid.  Downsample them to
           the refinement factors specified in the argument.
	   Returns FAIL or SUCCESS.
    (for step #19) */

  Eint GetProjectedBoundaryFluxes(grid *ParentGrid, fluxes &ProjectedFluxes);

  /* Return the refinement factors as compared to the grid in the argument
   (integer version) (for step #19) */

  void ComputeRefinementFactors(grid *SubGrid, Eint RefinementFactors[]) {
    Eint dim;
    for (dim = 0; dim < GridRank; dim++)
      RefinementFactors[dim] = Eint(CellWidth[dim][0] / SubGrid->CellWidth[dim][0] + 0.5);
    for (dim = GridRank; dim < MAX_DIMENSION; dim++)
      RefinementFactors[dim] = 1;
  };

  /* Return the refinement factors as compared to the grid in the argument
   (float version) (for step #19) */

  void ComputeRefinementFactorsFloat(grid *SubGrid, Real Factors[]) {
    Eint dim;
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

  Eint CorrectForRefinedFluxes(fluxes *InitialFluxes, fluxes *RefinedFluxes,
                               fluxes *BoundaryFluxesThisTimeStep, Eint SUBlingGrid,
                               TopGridData *MetaData);

  /* Baryons: add the fluxes pointed to by the argument to the boundary fluxes
            of this grid (sort of for step #16).  Note that the two fluxes
	    must have the same size. */

  Eint AddToBoundaryFluxes(fluxes *BoundaryFluxesToBeAdded);

  /* set new time (time += dt)
    (step #21) */

  void SetTimeNextTimestep() { Time += dtFixed; };
  void SetTimePreviousTimestep() { Time -= dtFixed; };

  /* set time of this grid (used in setup) */

  void SetTime(FLOAT NewTime) { Time = NewTime; };

  /* set hydro parameters (used in setup) */

  void SetHydroParameters(Real co, Eint p1, Eint p2, Eint p3) {
    CourantSafetyNumber = co;
    PPMFlatteningParameter = p1;
    PPMDiffusionParameter = p2;
    PPMSteepeningParameter = p3;
  }

  /* Problem-type-specific: compute approximate ratio of pressure 
gradient force to gravitational force for one-zone collapse test. */

  Eint ComputeOneZoneCollapseFactor(Real *force_factor);

  /* Baryons: compute the pressure at the requested time. */

  Eint ComputePressure(FLOAT time, Real *pressure, Real MinimumSupportEnergyCoefficient = 0,
                       Eint IncludeCRs = 0);

  /* Baryons: compute the temperature. */

  Eint ComputeTemperatureField(Real *temperature, Eint IncludeCRs = 0);

  /* Baryons: compute the temperature at the requested time using
   Gadget equilibrium cooling. */

  Eint GadgetComputeTemperature(FLOAT time, Real *temperature);

  /* Baryons: compute the dust temperature. */

  Eint ComputeDustTemperatureField(Real *temperature, Real *dust_temperature);

  /* Baryons: compute X-ray emissivity in specified band. */

  Eint ComputeXrayEmissivity(Real *temperature, Real *xray_emissivity, Real keV1, Real keV2,
                             char *XrayFileName);

  /* Baryons: compute number density of ionized elements (just O7 and O8). */

  Eint ComputeElementalDensity(Real *temperature, Real *elemental_density, Eint Type);

  /* Baryons: compute the ratio of specific heats. */

  Eint ComputeGammaField(Real *GammaField);

  /* Baryons: compute the cooling time. */

  Eint ComputeCoolingTime(Real *cooling_time, Eint CoolingTimeOnly = FALSE);

  /* Baryons: compute cooling rate for user supplied data */

  Eint GrackleCustomCoolRate(Eint rank, Eint *dim, Real *cool_rate, Real *dens, Real *thrmeng,
                             Real *velx, Real *vely, Real *velz, Real *HIdens = NULL,
                             Real *HIIdens = NULL, Real *HeIdens = NULL, Real *HeIIdens = NULL,
                             Real *HeIIIdens = NULL, Real *edens = NULL, Real *HMdens = NULL,
                             Real *H2Idens = NULL, Real *H2IIdens = NULL, Real *DIdens = NULL,
                             Real *DIIdens = NULL, Real *HDIdens = NULL, Real *metaldens = NULL,
                             Real *kphHI = NULL, Real *kphHeI = NULL, Real *kphHeII = NULL,
                             Real *kdissH2I = NULL, Real *gamma = NULL);

  /* Baryons & DualEnergyFormalism: Restore consistency between total and
                                  internal energy fields. */

  Eint RestoreEnergyConsistency(Eint Region);

  /* Returns some grid info. */

  Eint ReturnGridInfo(Eint *Rank, Eint Dims[], FLOAT Left[], FLOAT Right[]);

  /* Subtracts kinetic component from total energy. */

  Eint ConvertTotalEnergyToGasEnergy();

  /* Sets the energy to provide Jean's level support (Zeus: returns coeff). */

  Eint SetMinimumSupport(Real &MinimumSupportEnergyCoefficient);

  /* Debugging support. */

  Eint DebugCheck(const char *message = "Debug");

#ifdef EMISSIVITY
  /* define function prototype as a grid member function */
  Eint ClearEmissivity();
  Eint CheckEmissivity();
#endif

  // -------------------------------------------------------------------------
  // Functions used for analysis
  //

  /* Calculate the angular momentum of a grid (given center). */

  Eint CalculateAngularMomentum(FLOAT Center[], Real AngularMomentum[], Real MeanVelocity[],
                                Real DMVelocity[], FLOAT CenterOfMass[], FLOAT DMCofM[]);

  /* Find and track density peaks. */

  Eint AnalyzeTrackPeaks(Eint level, Eint ReportLevel);

  /* Project some of the fields to a plane. */

  Eint ProjectToPlane(FLOAT ProjectedFieldLeftEdge[], FLOAT ProjectedFieldRightEdge[],
                      Eint ProjectedFieldDims[], Real *ProjectedField[], Eint ProjectionDimension,
                      Eint ProjectionSmooth, Eint NumberOfProjectedFields, Eint level,
                      Eint XrayUseLookupTable, Real XrayLowerCutoffkeV, Real XrayUpperCutoffkeV,
                      char *XrayFileName);

  Eint ProjectToPlane2(FLOAT ProjectedFieldLeftEdge[], FLOAT ProjectedFieldRightEdge[],
                       Eint ProjectedFieldDims[], Real *ProjectedField[], Eint ProjectionDimension,
                       Eint ProjectionSmooth, Eint NumberOfProjectedFields, Eint level,
                       Eint MetalLinesUseLookupTable, char *MetalLinesFilename);

  /* Set the fields to zero under the active region of the specified subgrid. */

  Eint ZeroSolutionUnderSubgrid(grid *Subgrid, Eint FieldsToZero, Real Value = 1.0,
                                Eint AllProcessors = FALSE, Eint IncludeGhostZones = FALSE);

  /* Convert the grid data to particle data for output. */

  Eint OutputAsParticleData(FLOAT RegionLeftEdge[], FLOAT RegionRightEdge[],
                            ListOfParticles *ParticleList[NUM_PARTICLE_TYPES], Real BaseRadius);

  /* Output star particles to a binary file */

  Eint OutputStarParticleInformation(FILE *StarFile);

  /* Return some information about the grid. */

  Eint CollectGridInformation(Eint &GridMemory, Real &GridVolume, Eint &NumberOfCells,
                              Real &AxialRatio, Eint &CellsTotal, Eint &Particles);

  /* Output grid information (for movie generation). */

  Eint OutputGridMovieData(FILE *Gridfptr, FILE *DMfptr, FILE *Starfptr, FLOAT RegionLeftEdge[],
                           FLOAT RegionRightEdge[], FLOAT WriteOutTime, Eint NumberOfPoints[3],
                           Eint NumberOfValuesPerPoint[3], char *PointValueNames[3][20],
                           Real BaseRadius);

  /* Output movie data (sequential format) */

  Eint WriteNewMovieData(FLOAT RegionLeftEdge[], FLOAT RegionRightEdge[], Eint RootResolution,
                         FLOAT StopTime, AMRHDF5Writer &AmiraGrid, Eint lastMovieStep,
                         Eint TopGridCycle, Eint WriteMe, Eint MovieTimestepCounter, Eint open,
                         FLOAT WriteTime, Eint alreadyopened[][MAX_DEPTH_OF_HIERARCHY] = NULL,
                         Eint NumberOfStarParticlesOnProcOnLvl[][MAX_DEPTH_OF_HIERARCHY] = NULL);

  Eint WriteNewMovieDataSeparateParticles(FLOAT RegionLeftEdge[], FLOAT RegionRightEdge[],
                                          FLOAT StopTime, AMRHDF5Writer &AmiraGrid,
                                          Eint lastMovieStep, Eint WriteMe, FLOAT WriteTime,
                                          Eint alreadyopened[], Eint NumberOfStarParticlesOnProc[]);

  Eint ReturnMovieTimestep() { return TimestepsSinceCreation; };

  /* Output tracer particle information (interpolated from baryon grid). */

  Eint TracerParticleOutputData(FILE *ptr, FLOAT WriteOutTime);

  // -------------------------------------------------------------------------
  // Functions for radiative cooling and multi-species rate equations
  //

  /* Handle the selection of cooling and chemistry modules */

  Eint MultiSpeciesHandler();

  /* Wrap the grackle chemistry solver. */

  Eint GrackleWrapper();
  static Eint GrackleWrapperCoupledBatch(grid *const *grids, Eint ngrids);

  /* Handle the selection of shock finding algorithm */

  Eint ShocksHandler();

  /* Solve the radiative cooling/heating equations  */

  Eint SolveRadiativeCooling();

  /* Solve the rate equations. */

  Eint SolveRateEquations();

  /* Solve the joint rate and radiative cooling/heating equations  */

  Eint SolveRateAndCoolEquations(Eint RTCoupledSolverIntermediateStep);

  /* Compute densities of various species for RadiationFieldUpdate. */

  Eint RadiationComputeDensities(Eint level);

  // -------------------------------------------------------------------------
  // Functions for Gadget cooling

  /* Driving routine for Gadget equilibrium cooling */

  Eint GadgetCalculateCooling(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Eint *in,
                              Eint *jn, Eint *kn, Eint *iexpand, hydro_method *imethod, Eint *idual,
                              Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je,
                              Eint *ke, Real *dt, Real *aye, Real *fh, Real *utem, Real *uxyz,
                              Real *uaye, Real *urho, Real *utim, Real *gamma);

  /* Computes cooling time using gadget equilibrium cooling */

  Eint GadgetCoolingTime(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *cooltime,
                         Eint *in, Eint *jn, Eint *kn, Eint *iexpand, hydro_method *imethod,
                         Eint *idual, Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je,
                         Eint *ke, Real *dt, Real *aye, Real *fh, Real *utem, Real *uxyz,
                         Real *uaye, Real *urho, Real *utim, Real *gamma);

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
  Eint FindShocks();
  Eint FindTempSplitShocks();
  Eint FindVelShocks();
  Eint FindVelSplitShocks();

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

  Eint SetParticleMassFlaggingField(Eint StartProc = 0, Eint EndProc = 0, Eint level = -1,
                                    Eint ParticleMassMethod = -1, Eint MustRefineMethod = -1,
                                    Eint *SendProcs = NULL, Eint NumberOfSends = 0);
  Eint CollectParticleMassFlaggingField(void);
  void ClearParticleMassFlaggingField(void);

  /* Clear mass flagging field (gg #1) */

  void ClearMassFlaggingField();

  /* Clear boolean flagging field (gg #0) */

  void ClearFlaggingField();

  /* Set boolean flagging field */

  Eint SetFlaggingField(Eint &NumberOfFlaggedCells, Eint level);

  /* Set flagging field from refine regions */

  Eint SetFlaggingFieldMultiRefineRegions(Eint level);

  /* Set flagging field from static regions */

  Eint SetFlaggingFieldStaticRegions(Eint level, Eint &NumberOfFlaggedCells);

  /* Delete flagging field */

  void DeleteFlaggingField();

  /* Particles: deposit particles living in this grid into the Mass Flagging
             field (gg #2) */

  void DepositParticlesToMassFlaggingField() {};

  /* Particles: deposit particles to particle mass flagging field. */

  Eint DepositMustRefineParticles(Eint pmethod, Eint level, bool KeepFlaggingField);

  /* Particles: deposit regions in the feedback zone to ensure flagging */

  Eint DepositRefinementZone(Eint level, FLOAT *ParticlePosition, FLOAT RefinementRadius);

  /* baryons: add baryon density to mass flaggin field (so the mass flagging
            field contains the mass in the cell (not the density) 
            (gg #3) */

  Eint AddFieldMassToMassFlaggingField();

  /* Flag all points where we are forbidding refinement from a color field */

  Eint FlagCellsToAvoidRefinement();

  /* Flag all points in a region where refinement is not needed */

  Eint FlagCellsToAvoidRefinementRegion(Eint level);

  /* Flag all points that require refining  (and delete Mass Flagging Field).
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  Eint FlagCellsToBeRefinedByMass(Eint level, Eint method, Eint RestrictFlag);

  /* Flag all points that require refining by their slope.
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  Eint FlagCellsToBeRefinedBySlope();

  /* Flag all points that require refining by their slope.
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  Eint FlagCellsToBeRefinedBySecondDerivative();

  /* Flag all points that require refinging by the presence of shocks.
     Returns the number of flagged cells.  Returns the number of flagged cells
     (gg #4) */

  Eint FlagCellsToBeRefinedByShocks();

  /* Flag all points based on the Mach number of the shock. */

  Eint FlagCellsToBeRefinedByShockwaves(Eint level);

  /* Flag all points that require refining by the Jean's length criterion. */

  Eint FlagCellsToBeRefinedByJeansLength();

  /* Flag all points that require refining by the total Jean's length criterion. (Tom Abel 10/2010) */

  Eint FlagCellsToBeRefinedByTotalJeansLength();

  /* Flag all points that require refining by the Resistive Scale length criterion. 
   abs(B)/abs(curl(B)) should be larger than cell size*/

  Eint FlagCellsToBeRefinedByResistiveLength();

  /* Flag all points that require refining by Shear. */

  Eint FlagCellsToBeRefinedByShear();

  /* Flag all cells for which tcool < dx/sound_speed. */

  Eint FlagCellsToBeRefinedByCoolingTime();

  /* Flag particles within the MustRefineParticles region as MustRefine Particles */
  Eint MustRefineParticlesFlagInRegion();

  /* Flag MustRefine Particles from list */

  Eint MustRefineParticlesFlagFromList();

  /* Flag all cells which are within a user-specified refinement region. */

  Eint FlagCellsToBeRefinedByMustRefineRegion(Eint level);

  /* Flag all cells which are above a user-specified metallicity. */

  Eint FlagCellsToBeRefinedByMetallicity(Eint level);

  /* Flag all cells which have more than a specified metal mass */

  Eint FlagCellsToBeRefinedByMetalMass(Eint level);

  /* Flagging all cell adjacent to a previous flagged cell.  Also, remove all
   Flagged cells in the boundary zones and within one zone of the boundary. */

  Eint FlagBufferZones();

  /* Identify new subgrids for this grid (and prove Fermat's last theorem too)
   (gg #5) */

  void IdentifyNewSubgrids(GridList &list);

  /* Identify new subgrids for this grid (1x1x1 subgrids).
   (gg #5) */

  void IdentifyNewSubgridsSmall(GridList &list);

  /* Coalesce neighbouring subgrids */

  // void CoalesceSubgrids(GridList &list);

  /* Inherit properties (rank, baryon field types, etc.) from ParentGrid
   (gg # 5,6) */

  void InheritProperties(grid *ParentGrid);

  /* set the grid dimensions, left, right edges and cell quantities based
   on arguments (gg #5,6) */

  void PrepareGrid(Eint Rank, Eint Dimensions[], FLOAT LeftEdge[], FLOAT RightEdge[],
                   Eint NumParticles);

  /* Allocates space for grids (dims and NumberOfBaryonFields must be set). */

  void AllocateGrids();

  /* set the grid derived quantites (CellLeftEdge, CellWidth & BoundaryFluxes) */

  void PrepareGridDerivedQuantities();

  /* baryons: interpolate field values from the Parent Grid (gg #6).
            Returns SUCCESS or FAIL. */

  Eint InterpolateFieldValues(grid *ParentGrid, LevelHierarchyEntry *OldFineLevel,
                              TopGridData *MetaData);
  static Eint InterpolateFieldValuesBatch(HierarchyEntry *Subgrids[], const Eint *local_indices,
                                          Eint count, LevelHierarchyEntry *OldFineLevel,
                                          TopGridData *MetaData);

  /* Interpolate one radiation field.  Based on InterpolateFieldValues
   but removed all of the conservative stuff. */

  Eint InterpolateRadiationFromParent(grid *ParentGrid, Eint Field);

  /* baryons: check for coincident zones between grids & copy if found.
            (correctly includes periodic boundary conditions). */

  Eint CheckForOverlap(grid *OtherGrid, boundary_type LeftFaceBoundaryCondition[],
                       boundary_type RightFaceBoundaryCondition[],
                       Eint (grid::*CopyFunction)(grid *OtherGrid, FLOAT EdgeOffset[]));

  /* baryons: check for subgrids adjacent to external boundary with reflecting BCs. */

  Eint CheckForExternalReflections(boundary_type LeftFaceBoundaryCondition[],
                                   boundary_type RightFaceBoundaryCondition[]);

  /* David Collins flux correction - July 2005 */
  Eint CheckForSharedFace(grid *OtherGrid, boundary_type LeftFaceBoundaryCondition[],
                          boundary_type RightFaceBoundaryCondition[]);

  Eint CheckForSharedFaceHelper(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* baryons: check for overlap between grids & return TRUE if it exists
            (correctly includes periodic boundary conditions). */

  Eint CheckForPossibleOverlap(grid *OtherGrid, boundary_type LeftFaceBoundaryCondition[],
                               boundary_type RightFaceBoundaryCondition[]);
  Eint CheckForPossibleOverlapHelper(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* baryons: copy coincident zone from the (old) grid in the argument
            (gg #7).  Return SUCCESS or FAIL. */

  Eint CopyZonesFromGrid(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION]);
  Eint CopyZonesFromGridFields(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION],
                               Eint FieldStart, Eint FieldEnd);
  struct LocalCopyPair {
    grid *src;
    grid *dst;
  };
  static Eint CopyZonesFromOldGridsBatchDevice(const LocalCopyPair *pairs, Eint count);

  Eint CopyActiveZonesFromGrid(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION],
                               Eint SendField);

  /* gravity: copy coincident potential field zones from grid in the argument
            (gg #7).  Return SUCCESS or FAIL. */

  Eint CopyPotentialField(grid *GridOnSameLevel, FLOAT EdgeOffset[MAX_DIMENSION]);
  static void BeginCopyPotentialBatch();
  static Eint FlushCopyPotentialBatch();

  /* baryons: check for coincident zone from the (old) grid in the argument
            (gg #7).  Return SUCCESS or FAIL. */

  Eint CopyZonesFromGridCountOnly(grid *GridOnSameLevel, Eint &Overlap);

  /* Returns whether or not the subgrids of this grid are static. */

  Eint AreSubgridsStatic() { return SubgridsAreStatic; };

  /* Check the energy conservation. */

  Eint ComputeEnergy(Real EnergySum[]);

  /* These two routines add grids to the chaining mesh used in the
   FastSiblingLocator method and use the chaining mesh to find
   possible siblings. */

  Eint FastSiblingLocatorAddGrid(ChainingMeshStructure *mesh);

  Eint FastSiblingLocatorFindSiblings(ChainingMeshStructure *mesh, SiblingGridList *list,
                                      boundary_type LeftBoundaryCondition[],
                                      boundary_type RightBoundaryCondition[]);

  /* hack: add density squared field to grid (used in ExtractSection). */

  void CreateDensitySquaredField() {
    Eint size = GridDimension[0] * GridDimension[1] * GridDimension[2];
    BaryonField[NumberOfBaryonFields] = new Real[size];
    for (Eint i = 0; i < size; i++)
      BaryonField[NumberOfBaryonFields][i] = BaryonField[0][i] * BaryonField[0][i];
    FieldType[NumberOfBaryonFields++] = Density;
  };

  void PrintBaryonFieldValues(Eint field, Eint index) {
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

  Eint InitializeGravitatingMassField(Eint RefinementFactor);

  /* Gravity: Initialize, the particle component of the mass field. */

  Eint InitializeGravitatingMassFieldParticles(Eint RefinementFactor);

  /* Gravity: allocate & clear the GravitatingMassField. */

  Eint ClearGravitatingMassField();

  /* Gravity & baryons: Copy the parent density field to the extra boundary
      region of GravitatingMassField (if any). */

  Eint CopyParentToGravitatingFieldBoundary(grid *ParentGrid);

  /* Gravity & Particles: allocate & clear the GravitatingMassFieldParticles. */

  Eint ClearGravitatingMassFieldParticles();

  /* Baryons: add the baryon mass to the GravitatingMassField. */

  Eint AddBaryonsToGravitatingMassField();

  /* Generic deposit particles/grids to grid (either GravitatingMassField or
   GravitatingMassFieldParticles depending on the value of DepositField). */

  Eint DepositPositions(FLOAT *Positions[], Real *Mass, Eint Number, Eint DepositField);

  /* deposit particles/grids to grid (if they are on the grid). */

  /* int DepositPositionsEdgeOff(float *Positions[], float *Mass, int Number);*/

  /* Gravity: Difference potential to get acceleration field. */

  Eint ComputeAccelerationField(Eint DifferenceType, Eint level);

  /* Gravity: Interpolate accelerations from other grid. */

  Eint InterpolateAccelerations(grid *FromGrid);

  /* Gravity: Compute particle and grid accelerations. */

  Eint ComputeAccelerations(Eint level);

  /* Particles: add overlapping ParticleMassField to Target's 
   GravitatingMassField. */

  Eint CopyOverlappingMassField(grid *TargetGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* Gravity: Allocate and make initial guess for PotentialField. */

  Eint PreparePotentialField(grid *ParentGrid);

  /* Gravity: Allocate and make initial guess for PotentialField. */

  Eint SolveForPotential(Eint level, FLOAT PotentialTime = -1);
  static Eint SolveForPotentialBatch(grid *Grids[], Eint NumberOfGrids, Eint level,
                                     FLOAT PotentialTime = -1);
  static Eint SolveForPotentialIterativeBatch(grid *Grids[], Eint NumberOfGrids, Eint level,
                                              FLOAT PotentialTime, Eint NumIterations,
                                              const void *pot_dests, Eint num_pot_dests,
                                              const void *pot_overlaps, Eint num_pot_overlaps,
                                              Eint max_pot_shell);

  /* Gravity: Prepare the Greens Function. */

  Eint PrepareGreensFunction();
  Eint PreparePeriodicGreensFunction(region *GreensRegion);

  /* Gravity: Copy potential/density into/out of FFT regions. */

  Eint PrepareFFT(region *InitialRegion, Eint Field, Eint DomainDim[]);
  Eint FinishFFT(region *InitialRegion, Eint Field, Eint DomainDim[]);

  /* Gravity: set the potential boundary for isolated BC's */

  Eint SetIsolatedPotentialBoundary();

  /* Gravity: Set the external acceleration fields. */

  Eint ComputeAccelerationFieldExternal();

  /* Gravity: Set the external acceleration fields from external potential. */

  Eint ComputeAccelerationsFromExternalPotential(Eint DifferenceType, Real *ExternalPotential,
                                                 Real *Field[]);

  /* Gravity: Add fixed, external potential to baryons & particles. */

  Eint AddExternalPotentialField(Real *field);

  /* Particles + Gravity: Clear ParticleAccleration. */

  Eint ClearParticleAccelerations();

  /* Baryons + Gravity: Interpolate the AccelerationField in FromGrid to
             AccelerationFieldForCells at the GridPositions in this grid. */

  Eint InterpolateGridPositions(grid *FromGrid);

  /* Particles + Gravity: Interpolate the AccelerationField in FromGrid to
             ParticleAcceleration at the ParticlePositions in this grid. */

  Eint InterpolateParticlePositions(grid *FromGrid, Eint DifferenceType);

  /* Generic routine for interpolating particles/grid. */

  Eint InterpolatePositions(FLOAT *Positions[], Eint dim, Real *Field, Eint Number);

  /* Gravity: Delete GravitatingMassField. */

  void DeleteGravitatingMassField() { this->ReleaseGravMassSlab(); };

  /* Gravity: Init GravitatingMassField. */

  void InitGravitatingMassField(Eint size) { this->AllocateGravMassSlab(size, false); }

  /* Gravity */

  Eint ReturnGravitatingMassFieldDimension(Eint dim) { return GravitatingMassFieldDimension[dim]; }
  FLOAT ReturnGravitatingMassFieldLeftEdge(Eint dim) const {
    return GravitatingMassFieldLeftEdge[dim];
  }
  FLOAT ReturnGravitatingMassFieldCellSize() const { return GravitatingMassFieldCellSize; }

  /* Gravity: Delete AccelerationField. */

  void DeleteAccelerationField() {
    if (!((SelfGravity || UniformGravity || PointSourceGravity || ExternalGravity)))
      return;
    this->ReleaseAccelSlab();
  };

  /* Gravity: Add fixed, external acceleration to baryons & particles. */

  Eint AddExternalAcceleration();

  /* Gravity: deposit baryons into target GravitatingMassField. */

  Eint DepositBaryons(grid *TargetGrid, FLOAT DepositTime);

  // -------------------------------------------------------------------------
  // Functions for accessing various grid-based information
  //
  Eint GetGridRank() { return GridRank; }
  Eint GetGridDimension(Eint Dimension) { return GridDimension[Dimension]; }
  Eint GetActiveDimension(Eint Dimension) {
    return GridEndIndex[Dimension] - GridStartIndex[Dimension] + 1;
  }
  Eint GetGridStartIndex(Eint Dimension) { return GridStartIndex[Dimension]; }
  Eint GetGridEndIndex(Eint Dimension) { return GridEndIndex[Dimension]; }
  Eint GetActiveSize() {
    Eint dim, size;
    for (dim = 0, size = 1; dim < GridRank; dim++) {
      size *= GridEndIndex[dim] - GridStartIndex[dim] + 1;
    }
    return size;
  }
  Eint GetGridSize() {
    Eint dim, size;
    for (dim = 0, size = 1; dim < GridRank; dim++)
      size *= GridDimension[dim];
    return size;
  }
  FLOAT GetGridLeftEdge(Eint Dimension) { return GridLeftEdge[Dimension]; }
  FLOAT GetGridRightEdge(Eint Dimension) { return GridRightEdge[Dimension]; }
  FLOAT GetCellWidth(Eint Dimension, Eint index) { return CellWidth[Dimension][index]; }
  FLOAT GetCellLeftEdge(Eint Dimension, Eint index) { return CellLeftEdge[Dimension][index]; }

  Eint PrepareBoundaryMassFluxFieldNumbers();
  Eint ComputeDomainBoundaryMassFlux(Real *allgrid_BoundaryMassFluxContainer,
                                     TopGridData *MetaData);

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
  Eint GetProcessorLayout(Eint Dimension) { return ProcLayout[Dimension]; }
  void SetProcessorLayout(Eint Dimension, Eint procs) {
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
  Eint GetProcessorLocation(Eint Dimension) { return ProcLocation[Dimension]; }
  void SetProcessorLocation(Eint Dimension, Eint location) {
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
  Eint GetProcessorNeighbors(Eint Dimension, Eint LR) { return ProcNeighbors[Dimension][LR]; }
  void SetProcessorNeighbors(Eint Dimension, Eint LR, Eint NBid) {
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

  Eint DepositParticlePositions(grid *TargetGrid, FLOAT DepositTime, Eint DepositField);

  Eint DepositParticlePositionsLocal(FLOAT DepositTime, Eint DepositField, bool BothFlags);

  /* Particles: add overlapping ParticleMassField to Target's 
   GravitatingMassField. */

  Eint AddOverlappingParticleMassField(grid *TargetGrid, FLOAT EdgeOffset[MAX_DIMENSION]);

  /* Particles: Apply particle acceleration to velocity for particles in this 
              grid
    (for step #9) */

  Eint UpdateParticleVelocity(Real TimeStep);

  /* Particles: Update particle positions (push)
    (for step #13) */

  Eint UpdateParticlePosition(Real TimeStep, Eint OffProcessorUpdate = FALSE);
  Eint UpdateParticlePositionsFused(Real TimeStep);

  /* Particles: Move particles from TargetGrid to this grid. */

  Eint MoveAllParticles(Eint NumberOfGrids, grid *TargetGrids[]);

  Eint MoveAllParticlesOld(Eint NumberOfGrids, grid *TargetGrids[]);

  /* Particles: Move particles that lie within this grid from the TargetGrid
              to this grid. */

  //   int MoveSubgridParticles(grid *TargetGrid);

  Eint MoveSubgridParticles(grid *TargetGrid, Eint *Counter, PINT *Number, Eint *Type, Real *Mass,
                            FLOAT *Position[], Real *Velocity[], Real *Attribute[]);

  /* Particles: same as above, but a version that is much more efficient. */

  Eint MoveSubgridParticlesFast(Eint NumberOfSubgrids, grid *ToGrids[], Eint AllLocal);

  /* Particles: Clean up moved particles (from MoveSubgridParticles). */

  Eint CleanUpMovedParticles();

  /* Reallocate active particle acceleration. Useful when a particle
     is created in an adjacent grid after a merger. Needed when this
     happens when multiple timesteps are taken between RebuildHierarchy
     calls, which reallocates it in that case. */

  void ReallocateActiveParticleAcceleration() {
    if (!((SelfGravity || UniformGravity || PointSourceGravity)))
      return;
    if (MyProcessorNumber != ProcessorNumber)
      return;
    for (Eint dim = 0; dim < GridRank + ComputePotential; dim++) {
      if (ActiveParticleAcceleration[dim] != NULL) {
        delete[] ActiveParticleAcceleration[dim];
        ActiveParticleAcceleration[dim] = NULL;
      }
    }
    // Will be recalculated in the next timestep
    if (NumberOfActiveParticles > 0) {
      for (Eint dim = 0; dim < GridRank + ComputePotential; dim++) {
        ActiveParticleAcceleration[dim] = new Real[NumberOfActiveParticles];
        for (Eint i = 0; i < NumberOfActiveParticles; i++) {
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
    for (Eint dim = 0; dim < GridRank + ComputePotential; dim++) {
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

  Eint ReturnNumberOfParticles() { return NumberOfParticles; };
  Eint ReturnNumberOfActiveParticles() { return NumberOfActiveParticles; };
  Eint ReturnNumberOfActiveParticlesOfThisType(Eint ActiveParticleIDToFind);
  ActiveParticleList<ActiveParticleType> &ReturnActiveParticles() {
    return Act\
iveParticles;
  };

  Eint ReturnNumberOfStarParticles(void);

  /* Particles: set number of particles. */

  void SetNumberOfParticles(Eint num) { NumberOfParticles = num; };
  void SetNumberOfActiveParticles(Eint num) { NumberOfActiveParticles = num; };
  void SetActiveParticleTypeCounts(Eint type, Eint count) {
    ActiveParticleTypeCount[type] = count;
  };

  /* Particles: delete particle fields and set null. */

  void DeleteParticles() { this->ReleaseParticleSlab(); };

  void DeleteActiveParticles() {
    NumberOfActiveParticles = 0;
    this->ActiveParticles.clear();
  }

  void CorrectActiveParticleCounts() { NumberOfActiveParticles = ActiveParticles.size(); }

  /* Particles: allocate new particle fields. */

  void AllocateNewParticles(Eint NumberOfNewParticles) {
    this->AllocateParticleSlab(NumberOfNewParticles);
  };

  /* Particles: Copy pointers passed into into grid. */

  void SetParticlePointers(Real *Mass, PINT *Number, Eint *Type, FLOAT *Position[],
                           Real *Velocity[], Real *Attribute[]) {
    ParticleMass = Mass;
    ParticleNumber = Number;
    ParticleType = Type;
    for (Eint dim = 0; dim < GridRank; dim++) {
      ParticlePosition[dim] = Position[dim];
      ParticleVelocity[dim] = Velocity[dim];
    }
    for (Eint i = 0; i < NumberOfParticleAttributes; i++)
      ParticleAttribute[i] = Attribute[i];
    if (!IsSlabOwnedParticlePtr(Mass)) {
      DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);
    } else {
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kParticles);
    }
  };

  /* Particles: Set new star particle index. */

  void SetNewParticleIndex(Eint &NumberCount1, PINT &NumberCount2);
  void SetNewActiveParticleIndex(PINT &NumberCount);

  /* Particles: Set new star particle index. - Old version */

  void SetNewParticleIndexOld(Eint &NumberCount, Eint BaseNumber) {
    for (Eint n = 0; n < NumberOfParticles; n++)
      if (ParticleNumber[n] == INT_UNDEFINED)
        ParticleNumber[n] = BaseNumber + NumberCount++;
  };

  /* Particles: Add given number to particle index. */

  void AddToParticleNumber(PINT *Count) {
    if (MyProcessorNumber == ProcessorNumber)
      for (Eint n = 0; n < NumberOfParticles; n++)
        ParticleNumber[n] += *Count;
    *Count += NumberOfParticles;
  }

  Real ReturnTotalSinkMass() {
    Real total = 0;
    double dx3 = CellWidth[0][0] * CellWidth[0][0] * CellWidth[0][0];
    if (MyProcessorNumber == ProcessorNumber)
      for (Eint n = 0; n < NumberOfParticles; n++)
        if (ParticleType[n] == PARTICLE_TYPE_MUST_REFINE)
          total += ParticleMass[n] * dx3;
    return total;
  };

  /* Particles: return particle type (1 - dm, 2 - star).   Note that this
   has now been superceded by a real particle type field. */

  Eint ReturnParticleType(Eint index) {
    if (NumberOfParticleAttributes > 0 && StarParticleCreation > 0)
      if (ParticleAttribute[0][index] > 0)
        return PARTICLE_TYPE_STAR;
    return PARTICLE_TYPE_DARK_MATTER;
  }

  /* Particles: return particle information in structure array */

  Eint ReturnParticleEntry(ParticleEntry *ParticleList);

  /* Particles: set mass of merged particles to be -1 */

  void RemoveMergedParticles(ParticleEntry *List, const Eint &Size, Eint *Flag);

  /* Particles: append particles belonging to this grid from a list */

  Eint AddParticlesFromList(ParticleEntry *List, const Eint &Size, Eint *AddedNewParticleNumber);
  Eint AddOneParticleFromList(ParticleEntry *List, const Eint place);
  Eint CheckGridBoundaries(FLOAT *Position);

  /* Particles: sort particle data in ascending order by number (id) or type. */

  void SortParticlesByNumber();
  void SortActiveParticlesByNumber();
  void SortParticlesByType();

  Eint CreateParticleTypeGrouping(hid_t ptype_dset, hid_t ptype_dspace, hid_t parent_group,
                                  hid_t file_id);

  Eint ChangeParticleTypeBeforeSN(Eint _type, Eint level, Eint *ParticleBufferSize = NULL);

  // -------------------------------------------------------------------------
  // Communication functions
  //

  /* Set grid's processor number. */

  void SetProcessorNumber(Eint Proc) { ProcessorNumber = Proc; };

  /* Return grid's processor number. */

  Eint ReturnProcessorNumber() { return ProcessorNumber; }

  /* Performance counters for load balancing */

  void ResetCost(void) {
    for (Eint i = 0; i < MAX_COMPUTE_TIMERS; i++)
      ObservedCost[i] = 0.0;
  }
  void ResetCost(Eint i) { ObservedCost[i] = 0.0; }
  Real ReturnCost(Eint i) { return ObservedCost[i]; }
  Real ReturnEstimatedCost(Eint i) { return EstimatedCost[i]; }
  void SetEstimatedCost(Real a, Eint i) { EstimatedCost[i] = a; }
  void AddToCost(Eint i, double a) {
    if (MyProcessorNumber == ProcessorNumber)
      ObservedCost[i] += a;
  }
  void SetParentCost(grid *Parent) {
    if (MyProcessorNumber == ProcessorNumber) {
      const Real parent_size = static_cast<Real>(Parent->GetGridSize());
      const Real this_size = static_cast<Real>(this->GetGridSize());
      for (Eint i = 0; i < MAX_COMPUTE_TIMERS; i++) {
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

  Eint CommunicationSendRegion(grid *ToGrid, Eint ToProcessor, Eint SendField, Eint NewOrOld,
                               Eint RegionStart[], Eint RegionDim[]);

  /* Send a region from a 'fake' grid to a real grid on another processor. */

  Eint CommunicationReceiveRegion(grid *ToGrid, Eint ToProcessor, Eint SendField, Eint NewOrOld,
                                  Eint RegionStart[], Eint RegionDim[], Eint IncludeBoundary);

  /* Move a grid from one processor to another. */

  Eint CommunicationMoveGrid(Eint ToProcessor, Eint MoveParticles = TRUE,
                             Eint DeleteAllFields = TRUE, Eint MoveSubgridMarker = FALSE);
  Eint CommunicationMoveGrid1(Eint ToProcessor);
  Eint CommunicationMoveGrid2(Eint ToProcessor, Eint MoveParticles = TRUE);

  /* Send particles from one grid to another. */

  Eint CommunicationSendParticles(grid *ToGrid, Eint ToProcessor, Eint FromStart, Eint FromNumber,
                                  Eint ToStart);

  /* Transfer particle amount level 0 grids. */

  Eint CommunicationTransferParticles(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                      Eint TopGridDims[], Eint *&NumberToMove, Eint StartIndex,
                                      Eint EndIndex, particle_data *&List, Eint *Layout,
                                      Eint *GStartIndex[], Eint *GridMap, Eint CopyDirection);
  Eint CommunicationTransferStars(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                  Eint TopGridDims[], Eint *&NumberToMove, Eint StartIndex,
                                  Eint EndIndex, star_data *&List, Eint *Layout,
                                  Eint *GStartIndex[], Eint *GridMap, Eint CopyDirection);
  Eint CommunicationTransferActiveParticles(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                            Eint TopGridDims[], Eint *&NumberToMove,
                                            Eint StartIndex, Eint EndIndex,
                                            ActiveParticleList<ActiveParticleType> &List,
                                            Eint *Layout, Eint *GStartIndex[], Eint *GridMap,
                                            Eint CopyDirection);

  Eint CollectParticles(Eint GridNum, Eint *&NumberToMove, Eint &StartIndex, Eint &EndIndex,
                        particle_data *&List, Eint CopyDirection);
  Eint CollectActiveParticles(Eint GridNum, Eint *&NumberToMove, Eint &StartIndex, Eint &EndIndex,
                              ActiveParticleList<ActiveParticleType> &List, Eint CopyDirection);
  Eint CollectStars(Eint GridNum, Eint *&NumberToMove, Eint &StartIndex, Eint &EndIndex,
                    star_data *&List, Eint CopyDirection);

  // Only used for static hierarchies
  Eint MoveSubgridStars(Eint NumberOfSubgrids, grid *ToGrids[], Eint AllLocal);
  Eint MoveSubgridActiveParticles(Eint NumberOfSubgrids, grid *ToGrids[], Eint AllLocal);
  Eint TransferSubgridParticles(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                                Eint StartIndex, Eint EndIndex, particle_data *&List,
                                bool KeepLocal, bool ParticlesAreLocal, Eint CopyDirection,
                                Eint IncludeGhostZones = FALSE, Eint CountOnly = FALSE);
  Eint TransferSubgridParticles(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                                Eint &ParticleCounter, Eint StartIndex, Eint EndIndex,
                                particle_data *&List, bool KeepLocal, bool ParticlesAreLocal,
                                Eint CopyDirection, Eint IncludeGhostZones = FALSE,
                                Eint CountOnly = FALSE);

  Eint TransferSubgridStars(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                            Eint StartIndex, Eint EndIndex, star_data *&List, bool KeepLocal,
                            bool ParticlesAreLocal, Eint CopyDirection,
                            Eint IncludeGhostZones = FALSE, Eint CountOnly = FALSE);
  Eint TransferSubgridStars(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                            Eint &StarCounter, Eint StartIndex, Eint EndIndex, star_data *&List,
                            bool KeepLocal, bool ParticlesAreLocal, Eint CopyDirection,
                            Eint IncludeGhostZones = FALSE, Eint CountOnly = FALSE);

  Eint TransferSubgridActiveParticles(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                                      Eint StartIndex, Eint EndIndex,
                                      ActiveParticleList<ActiveParticleType> &List, bool KeepLocal,
                                      bool ParticlesAreLocal, Eint CopyDirection,
                                      Eint IncludeGhostZones = FALSE, Eint CountOnly = FALSE);
  Eint TransferSubgridActiveParticles(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                                      Eint &APCounter, Eint StartIndex, Eint EndIndex,
                                      ActiveParticleList<ActiveParticleType> &List, bool KeepLocal,
                                      bool ParticlesAreLocal, Eint CopyDirection,
                                      Eint IncludeGhostZones = FALSE, Eint CountOnly = FALSE);
  // -------------------------------------------------------------------------
  // Helper functions (should be made private)
  //

  /* This is a simple helper function which determines if the method
     should return immediately because of communication-mode reasons.
     Assumes that info is being sent from the "other-grid" processor to
     the "this-grid" processor (i.e. the one that holds this object). */

  Eint CommunicationMethodShouldExit(grid *OtherGrid) {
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

  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum);

  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum, Eint &CRNum);

  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum, Eint &B1Num, Eint &B2Num,
                                  Eint &B3Num);

  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum, Eint &B1Num, Eint &B2Num, Eint &B3Num,
                                  Eint &PhiNum);

  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum, Eint &B1Num, Eint &B2Num, Eint &B3Num,
                                  Eint &PhiNum, Eint &CRNum);

  /* Identify magnetic field indices */

  Eint IdentifyMHDQuantities(Eint &B1Num, Eint &B2Num, Eint &B3Num);
  Eint IdentifyMHDQuantities(Eint &B1Num, Eint &B2Num, Eint &B3Num, Eint &PhiNum);

  /* Pre-loop grid physics context & shared cooling/scratch helpers */

  Eint GetGridSize() const;
  enzo::ctx::CosmoUnitContext BuildUnitContext(
      enzo::ctx::TimeEvalPolicy unit_policy = enzo::ctx::TimeEvalPolicy::AtGridTime,
      enzo::ctx::TimeEvalPolicy expansion_policy = enzo::ctx::TimeEvalPolicy::AtGridTime,
      Real dt_override = Real(-1), FLOAT custom_time = FLOAT(0)) const;
  enzo::ctx::GridPhysicsContext BuildPhysicsContext(const enzo::ctx::PhysicsContextOptions &opts);
  Real *ResolveTotalMetalField(Eint size, const enzo::ctx::ColourFieldIndices &colours,
                               enzo::ScratchScope &scratch, Eint &MetalFieldPresent) const;
  Real *PrepareMHDStrippedTotalEnergy(Eint size, const enzo::ctx::HydroFieldIndices &h,
                                      const enzo::ctx::MHDFieldIndices &m,
                                      enzo::ScratchScope &scratch) const;
  void RestoreMHDTotalEnergyAfterCooling(Eint size, const enzo::ctx::HydroFieldIndices &h,
                                         const enzo::ctx::MHDFieldIndices &m,
                                         const Real *stripped_te);

  /* Identify driving fields */

  Eint IdentifyDrivingFields(Eint &Drive1Num, Eint &Drive2Num, Eint &Drive3Num);

  /* Identify potential field */
  Eint IdentifyPotentialField(Eint &PotenNum);
  Eint IdentifyPotentialField(Eint &PotenNum, Eint &Acce1Num, Eint &Acce2Num, Eint &Acce3Num);

  /* Identify colour field */

  Eint IdentifyColourFields(Eint &SNColourNum, Eint &MetalNum, Eint &MetalIaNum, Eint &MetalIINum,
                            Eint &MBHColourNum, Eint &Galaxy1ColourNum, Eint &Galaxy2ColourNum);

  /* Identify Multi-species fields. */

  Eint IdentifySpeciesFields(Eint &DeNum, Eint &HINum, Eint &HIINum, Eint &HeINum, Eint &HeIINum,
                             Eint &HeIIINum, Eint &HMNum, Eint &H2INum, Eint &H2IINum, Eint &DINum,
                             Eint &DIINum, Eint &HDINum);

  /* Identify shock fields. */
  Eint IdentifyShockSpeciesFields(Eint &MachNum, Eint &PSTempNum, Eint &PSDenNum);

  // Identify Simon Glover Species Fields
  Eint IdentifyGloverSpeciesFields(Eint &HIINum, Eint &HINum, Eint &H2INum, Eint &DINum,
                                   Eint &DIINum, Eint &HDINum, Eint &HeINum, Eint &HeIINum,
                                   Eint &HeIIINum, Eint &CINum, Eint &CIINum, Eint &OINum,
                                   Eint &OIINum, Eint &SiINum, Eint &SiIINum, Eint &SiIIINum,
                                   Eint &CHINum, Eint &CH2INum, Eint &CH3IINum, Eint &C2INum,
                                   Eint &COINum, Eint &HCOIINum, Eint &OHINum, Eint &H2OINum,
                                   Eint &O2INum);

  /* Zeus Solver. */

  Eint ZeusSolver(Real *gamma, Eint igamfield, Eint nhy, Real dx[], Real dy[], Real dz[],
                  Eint gravity, Eint NumberOfSubgrids, std::int64_t GridGlobalStart[],
                  fluxes *SubgridFluxes[], Eint NumberOfColours, Eint colnum[], Eint bottom,
                  Real minsupecoef);

  /* PPM Direct Euler Solver. */

  Eint PreparePPM_DE_Context(Eint NumberOfSubgrids, fluxes *SubgridFluxes[], Eint level,
                             std::int64_t GridGlobalStart[MAX_DIMENSION],
                             Real *CellWidthTemp[MAX_DIMENSION], Eint &GravityOn,
                             Eint &NumberOfColours, Eint colnum[],
                             Real &MinimumSupportEnergyCoefficient);

  Eint SolvePPM_DE(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                   Real *CellWidthTemp[], std::int64_t GridGlobalStart[], Eint GravityOn,
                   Eint NumberOfColours, Eint colnum[], Real MinimumSupportEnergyCoefficient);

  Eint SolvePPM_DE_SingleSource(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                                Real *CellWidthTemp[], std::int64_t GridGlobalStart[],
                                Eint GravityOn, Eint NumberOfColours, Eint colnum[],
                                Real MinimumSupportEnergyCoefficient);

  static Eint SolvePPM_DE_Batch(grid *const *Grids, Eint NumberOfGrids, Eint CycleNumber,
                                const Eint *NumberOfSubgridsPerGrid,
                                fluxes *const *const *SubgridFluxesPerGrid,
                                const std::int64_t *const *GridGlobalStartPerGrid,
                                const Real *const *const *CellWidthTempPerGrid,
                                const Eint *GravityOnPerGrid, const Eint *NumberOfColoursPerGrid,
                                const Eint *const *ColnumPerGrid,
                                const Real *MinSupportCoeffPerGrid);

  Eint xEulerSweep(Eint k, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                   std::int64_t GridGlobalStart[], Real *CellWidthTemp[], Eint GravityOn,
                   Eint NumberOfColours, Eint colnum[], Real *pressure);

  Eint yEulerSweep(Eint i, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                   std::int64_t GridGlobalStart[], Real *CellWidthTemp[], Eint GravityOn,
                   Eint NumberOfColours, Eint colnum[], Real *pressure);

  Eint zEulerSweep(Eint j, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                   std::int64_t GridGlobalStart[], Real *CellWidthTemp[], Eint GravityOn,
                   Eint NumberOfColours, Eint colnum[], Real *pressure);

  Eint inteuler(Eint idim, Real *dslice, Real *pslice, Eint gravity, Real *grslice, Real *geslice,
                Real *uslice, Real *vslice, Real *wslice, Real *dxi, Real *flatten, Real *dls,
                Real *drs, Real *pls, Real *prs, Real *gels, Real *gers, Real *uls, Real *urs,
                Real *vls, Real *vrs, Real *wls, Real *wrs, Eint ncolors, Real *colslice,
                Real *colls, Real *colrs);

  // AccelerationHack

  Eint AccelerationHack;

#ifdef SAB
  //These should be moved later.
  //Used for boundary condition set of AccelerationField.
  Eint ActualNumberOfBaryonFields;
  Eint AttachAcceleration();
  Eint DetachAcceleration();

  Eint ActualFieldType[MAX_NUMBER_OF_BARYON_FIELDS];
  Real *ActualBaryonField[MAX_NUMBER_OF_BARYON_FIELDS];
  Real *ActualOldBaryonField[MAX_NUMBER_OF_BARYON_FIELDS];
  Real *OldAccelerationField[3];
#endif

  // -------------------------------------------------------------------------
  // Functions for Specific problems (usually problem generator functions).
  //

  /* Apply a unified FieldSchema to FieldType[] and NumberOfBaryonFields */
  void ApplyFieldSchema(const enzo::init::FieldSchema &schema);

  /* Protostellar Collapse problem: initialize grid (returns SUCCESS or FAIL) */
  Eint ProtostellarCollapseInitializeGrid(Real CoreDensity, Real CoreEnergy, Real CoreRadius,
                                          Real AngularVelocity);

  /* HydroShockTubes problems: initialize grid (returns SUCCESS or FAIL) */

  Eint HydroShockTubesInitializeGrid(Real InitialDiscontinuity, Real LeftDensity, Real RightDensity,
                                     Real LeftVelocityX, Real RightVelocityX, Real LeftVelocityY,
                                     Real RightVelocityY, Real LeftVelocityZ, Real RightVelocityZ,
                                     Real LeftPressure, Real RightPressure);
  Eint HydroShockTubesInitializeGrid(Real InitialDiscontinuity, Real SecondDiscontinuity,
                                     Real LeftDensity, Real RightDensity, Real CenterDensity,
                                     Real LeftVelocityX, Real RightVelocityX, Real CenterVelocityX,
                                     Real LeftVelocityY, Real RightVelocityY, Real CenterVelocityY,
                                     Real LeftVelocityZ, Real RightVelocityZ, Real CenterVelocityZ,
                                     Real LeftPressure, Real RightPressure, Real CenterPressure);

  /* Cosmic Ray Shock Tube Problems: Initialize grid (returns SUCCESS or FAIL) */

  Eint CRShockTubesInitializeGrid(Real InitialDiscontinuity, Real LeftDensity, Real RightDensity,
                                  Real LeftVelocityX, Real RightVelocityX, Real LeftVelocityY,
                                  Real RightVelocityY, Real LeftVelocityZ, Real RightVelocityZ,
                                  Real LeftPressure, Real RightPressure, Real LeftCRDensity,
                                  Real RightCRDensity, Real LeftBx, Real RightBx, Real LeftBy,
                                  Real RightBy, Real LeftBz, Real RightBz);
  Eint CRShockTubesInitializeGrid(Real InitialDiscontinuity, Real SecondDiscontinuity,
                                  Real LeftDensity, Real RightDensity, Real CenterDensity,
                                  Real LeftVelocityX, Real RightVelocityX, Real CenterVelocityX,
                                  Real LeftVelocityY, Real RightVelocityY, Real CenterVelocityY,
                                  Real LeftVelocityZ, Real RightVelocityZ, Real CenterVelocityZ,
                                  Real LeftPressure, Real RightPressure, Real CenterPressure,
                                  Real LeftCRDensity, Real RightCRDensity, Real CenterCRDensity,
                                  Real LeftBx, Real RightBx, Real CenterBx, Real LeftBy,
                                  Real RightBy, Real CenterBy, Real LeftBz, Real RightBz,
                                  Real CenterBz);

  Eint CRTransportTestInitializeGrid(Eint test_type, Real center, Real rho, Real vx, Real vy,
                                     Real vz, Real pg, Real ecr, Real bx, Real by, Real bz);

  /* Initialize for a uniform grid (returns SUCCESS or FAIL) */

  Eint InitializeUniformGrid(Real UniformDensity, Real UniformTotalEnergy, Real UniformGasEnergy,
                             Real UniformVelocity[], Real UniformBField[], Real UniformCR = 0.0);

  /* Initialize a grid for the Double Mach reflection problem. */

  Eint DoubleMachInitializeGrid(Real d0, Real e0, Real u0, Real v0, Real w0);

  /* Initialize a grid for Implosion test problem */

  Eint ImplosionInitializeGrid(Real ImplosionDiamondDensity, Real ImplosionDiamondTotalEnergy);

  /* Initialize a grid for Sedov Explosion */

  Eint SedovBlastInitializeGrid(Real SedovBlastInitialRadius, Real SedovBlastInnerTotalEnergy);

  Eint SedovBlastInitializeGrid3D(const char *fname);

  Eint SedovBlastInitializeGrid3DFixedR(Real dr);

  /* Initialize a grid for RadiatingShock (Sedov+Cooling) Explosion */

  Eint RadiatingShockInitializeGrid(
      FLOAT RadiatingShockInitialRadius, Real RadiatingShockInnerDensity,
      Real RadiatingShockInnerTotalEnergy, Eint RadiatingShockUseDensityFluctuations,
      Eint RadiatingShockRandomSeed, Real RadiatingShockDensityFluctuationLevel,
      Eint RadiatingShockInitializeWithKE, Eint RadiatingShockUseSedovProfile,
      FLOAT RadiatingShockSedovBlastRadius, Real RadiatingShockEnergy, Real RadiatingShockPressure,
      Real RadiatingShockKineticEnergyFraction, Real RadiatingShockRhoZero,
      Real RadiatingShockVelocityZero, Eint RadiatingShockRandomSeedInitialize,
      FLOAT RadiatingShockCenterPosition[MAX_DIMENSION]);

  /* Initialize a grid for a rotating cylinder collapse */
  Eint RotatingCylinderInitializeGrid(FLOAT RotatingCylinderRadius,
                                      FLOAT RotatingCylinderCenterPosition[MAX_DIMENSION],
                                      Real RotatingCylinderLambda,
                                      Real RotatingCylinderOverdensity);

  Eint RotatingDiskInitializeGrid(Real RDScaleRadius, Real RDScaleHeight, Real RDTemperature,
                                  Real RDDMConcentration, Real RDTotalDMMass, Real RDCentralDensity,
                                  Real RDOuterEdge);

  Eint RotatingSphereInitializeGrid(
      Real RotatingSphereNFWMass, Real RotatingSphereNFWConcentration,
      Real RotatingSphereCoreRadius, Real RotatingSphereCentralDensity,
      Real RotatingSphereCoreDensityExponent, Real RotatingSphereOuterDensityExponent,
      Real RotatingSphereExternalTemperature, Real RotatingSphereSpinParameter,
      Real RotatingSphereAngularMomentumExponent, Eint RotatingSphereUseTurbulence,
      Real RotatingSphereTurbulenceRMS, Real RotatingSphereRedshift);

  /* Initialize a grid for the KH instability problem. */

  Eint KHInitializeGrid(Real KHInnerDensity, Real KHInnerInternalEnergy, Real KHOuterInternalEnergy,
                        Real KHPerturbationAmplitude, Real KHInnerVx, Real KHOuterVx,
                        Real KHInnerPressure, Real KHOuterPressure, Eint KHRandomSeed);

  /* Initialize a grid for the KH instability problem including a ramp. */

  Eint KHInitializeGridRamp(Real KHInnerDensity, Real KHOuterDensity, Real KHInnerInternalEnergy,
                            Real KHOuterInternalEnergy, Real KHPerturbationAmplitude,
                            Real KHInnerVx, Real KHOuterVx, Real KHInnerPressure,
                            Real KHOuterPressure, Real KHRampWidth);

  /* Initialize a grid and set boundary for the 2D/3D Noh problem. */

  Eint NohInitializeGrid(Real d0, Real p0, Real u0);
  Eint ComputeExternalNohBoundary();

  /* Zeldovich Pancake: initial grid (returns SUCCESS or FAIL). */

  Eint ZeldovichPancakeInitializeGrid(
      Eint ZeldovichPancakeDirection, Real ZeldovichPancakeCentralOffset,
      Real ZeldovichPancakeOmegaBaryonNow, Real ZeldovichPancakeOmegaCDMNow,
      Real ZeldovichPancakeCollapseRedshift, Real ZeldovichPancakeInitialTemperature,
      Real ZeldovichPancakeInitialGasVelocity, Real ZeldovichPancakeInitialUniformBField[]);

  /* 1D Pressureless Collapse: initialize grid. */

  Eint PressurelessCollapseInitializeGrid(Eint PressurelessCollapseDirection,
                                          Real PressurelessCollapseInitialDensity,
                                          Eint PressurelessCollapseNumberOfCells);

  /* Gravity Test: particles in isolated boundaries */
  Eint TestOrbitInitializeGrid(Eint NumberOfTestParticles, FLOAT TestRadius, Real CentralMass,
                               Real TestMass, Eint UseBaryons);

  /* Star Particle test: initialize particle */
  Eint TestStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                      FLOAT TestStarParticleStarVelocity[],
                                      FLOAT TestStarParticleStarPosition[],
                                      Eint TestStarParticleIsothermalSphere = 0,
                                      Eint TestStarParticleUseSmartStar = 0,
                                      Real TestStarParticleSmartStarAge = 0.0);

  /* Gravity Test: initialize grid. */

  Eint TestGravityInitializeGrid(Real CentralDensity, Eint NumberOfNewParticles, Eint UseBaryons);

  /* Gravity Test: check results. */

  Eint TestGravityCheckResults(FILE *fptr, grid *TopGrid);

  /* Gravity Test Motion: initialize grid. */

  Eint TestGravityMotionInitializeGrid(Real InitialVelocity);

  /* Gravity Test (Sphere): initialize grid. */

  Eint TestGravitySphereInitializeGrid(Real InteriorDensity, Real ExteriorDensity,
                                       Real SphereRadius, Eint SphereType, Eint UseBaryons,
                                       FLOAT SphereCenter[]);

  /* Gravity Test (Sphere): check results. */

  Eint TestGravitySphereCheckResults(FILE *fptr);

  /* Conduction Test: initialize grid. */

  Eint ConductionTestInitialize(Real PulseHeight, FLOAT PulseWidth, Eint PulseType,
                                FLOAT PulseCenter[MAX_DIMENSION], Eint FieldGeometry, Real Bfield);

  /* Conduction Cloud: initialize grid. */

  Eint ConductionCloudInitialize(Real CloudOverdensity, FLOAT CloudWidth, Eint CloudType);

  /* Conducting Bubble Test: initialize grid. */

  Eint ConductionBubbleInitialize(FLOAT BubbleRadius, Eint PulseType, Real DeltaEntropy,
                                  Real MidpointEntropy, Real EntropyGradient,
                                  Real MidpointTemperature, FLOAT BubbleCenter[MAX_DIMENSION]);

  /* Exploding Stratified Medium Test: initialize grid. */

  Eint StratifiedMediumExplosionInitialize(FLOAT BubbleRadius, Eint PulseType, Real ExplosionEnergy,
                                           FLOAT BubbleCenter[MAX_DIMENSION]);

  /* Spherical Infall Test: initialize grid. */

  Eint SphericalInfallInitializeGrid(Real InitialPerturbation, Eint UseBaryons,
                                     Real SphericalInfallOmegaBaryonNow,
                                     Real SphericalInfallOmegaCDMNow, Eint SubgridIsStatic);

  /* Spherical Infall Test: get the profile from the center. */

  Eint SphericalInfallGetProfile(Eint level, Eint ReportLevel);

  /* GravityEquilibriumTest: initialize grid. */

  Eint GravityEquilibriumTestInitializeGrid(Real ScaleHeight);

  /* CollapseTest: initialize grid. */

#define MAX_SPHERES 10

  Eint CollapseTestInitializeGrid(
      Eint NumberOfSpheres, FLOAT SphereRadius[MAX_SPHERES], FLOAT SphereCoreRadius[MAX_SPHERES],
      Real SphereDensity[MAX_SPHERES], Real SphereTemperature[MAX_SPHERES],
      Real SphereMetallicity[MAX_SPHERES], FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
      Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION], Real SphereFracKeplarianRot[MAX_SPHERES],
      Eint SphereTurbulenceType, Real SphereTurbulence[MAX_SPHERES],
      Real SphereDispersion[MAX_SPHERES], Real SphereCutOff[MAX_SPHERES],
      Real SphereAng1[MAX_SPHERES], Real SphereAng2[MAX_SPHERES], Eint SphereNumShells[MAX_SPHERES],
      Eint SphereType[MAX_SPHERES], Eint SphereConstantPressure[MAX_SPHERES],
      Eint SphereSmoothSurface[MAX_SPHERES], Real SphereSmoothRadius[MAX_SPHERES],
      Real SphereHII[MAX_SPHERES], Real SphereHeII[MAX_SPHERES], Real SphereHeIII[MAX_SPHERES],
      Real SphereH2I[MAX_SPHERES], Eint SphereUseParticles, Real ParticleMeanDensity,
      Real UniformVelocity[MAX_DIMENSION], Eint SphereUseColour, Eint SphereUseMetals,
      Real InitialTemperature, Real InitialDensity, Eint level, Real CollapseTestInitialFractionHII,
      Real CollapseTestInitialFractionHeII, Real CollapseTestInitialFractionHeIII,
      Real CollapseTestInitialFractionHM, Real CollapseTestInitialFractionH2I,
      Real CollapseTestInitialFractionH2II);

  /* Cluster: initialize grid. */

  Eint ClusterInitializeGrid(Eint NumberOfSpheres, FLOAT SphereRadius[MAX_SPHERES],
                             FLOAT SphereCoreRadius[MAX_SPHERES], Real SphereDensity[MAX_SPHERES],
                             Real SphereTemperature[MAX_SPHERES],
                             FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
                             Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION],
                             Eint SphereType[MAX_SPHERES], Eint SphereUseParticles,
                             Real UniformVelocity[MAX_DIMENSION], Eint SphereUseColour,
                             Real InitialTemperature, Real ClusterInitialSpinParameter, Eint level);

  /* CosmologySimulation: initialize grid. */
  Eint CosmologySimulationInitializeGrid(
      Eint InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
      Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
      char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
      char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
      char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
      char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[],
      Eint CosmologySimulationSubgridsAreStatic, Eint TotalRefinement,
      Real CosmologySimulationInitialFractionHII, Real CosmologySimulationInitialFractionHeII,
      Real CosmologySimulationInitialFractionHeIII, Real CosmologySimulationInitialFractionHM,
      Real CosmologySimulationInitialFractionH2I, Real CosmologySimulationInitialFractionH2II,
      Real CosmologySimulationInitialFractionMetal, Real CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
      Real RadHydroInitialRadiationEnergy,
#endif
      Eint CosmologySimulationUseMetallicityField, PINT &CurrentNumberOfParticles,
      Eint CosmologySimulationManuallySetParticleMassRatio,
      Real CosmologySimulationManualParticleMassRatio, Eint CosmologySimulationCalculatePositions,
      Real CosmologySimulationInitialUniformBField[]);

  Eint CosmologyReadParticles3D(char *CosmologySimulationParticleVelocityName,
                                char *CosmologySimulationParticleMassName,
                                char *CosmologySimulationParticleTypeName,
                                char *CosmologySimulationParticleParticleNames[],
                                char *CosmologySimulationParticleVelocityNames[],
                                Real CosmologySimulationOmegaBaryonNow, Eint *Offset, Eint level);

  Eint CosmologyInitializeParticles(char *CosmologySimulationParticleVelocityName,
                                    char *CosmologySimulationParticleDisplacementName,
                                    char *CosmologySimulationParticleMassName,
                                    char *CosmologySimulationParticleTypeName,
                                    char *CosmologySimulationParticleVelocityNames[],
                                    char *CosmologySimulationParticleDisplacementNames[],
                                    Real CosmologySimulationOmegaBaryonNow, Eint *Offset,
                                    Eint level);

  /* Shared implementation for CosmologyInitializeParticles and CosmologyReadParticles3D. */
  Eint CosmologyReadGridParticlesImpl(
      bool calculate_positions, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
      char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[], Real CosmologySimulationOmegaBaryonNow,
      Eint *Offset, Eint level);

  /* CosmologySimulation: initialize partitioned nested grids. */
  Eint NestedCosmologySimulationInitializeGrid(
      Eint InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
      Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
      char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
      char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
      char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[],
      Eint CosmologySimulationSubgridsAreStatic, Eint TotalRefinement,
      Real CosmologySimulationInitialFractionHII, Real CosmologySimulationInitialFractionHeII,
      Real CosmologySimulationInitialFractionHeIII, Real CosmologySimulationInitialFractionHM,
      Real CosmologySimulationInitialFractionH2I, Real CosmologySimulationInitialFractionH2II,
      Real CosmologySimulationInitialFractionMetal, Real CosmologySimulationInitialFractionMetalIa,
      Eint CosmologySimulationUseMetallicityField, PINT &CurrentNumberOfParticles,
      Eint CosmologySimulationManuallySetParticleMassRatio,
      Real CosmologySimulationManualParticleMassRatio, Eint CosmologySimulationCalculatePositions,
      FLOAT SubDomainLeftEdge[], FLOAT SubDomainRightEdge[],
      Real CosmologySimulationInitialUniformBField[]);

  /* Shared implementation for CosmologySimulationInitializeGrid and
     NestedCosmologySimulationInitializeGrid. */
  Eint CosmologySimulationInitializeGridImpl(
      bool is_nested, Eint InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
      Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
      char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
      char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
      char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
      char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
      char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
      char *CosmologySimulationParticleVelocityNames[],
      char *CosmologySimulationParticleDisplacementNames[],
      Eint CosmologySimulationSubgridsAreStatic, Eint TotalRefinement,
      Real CosmologySimulationInitialFractionHII, Real CosmologySimulationInitialFractionHeII,
      Real CosmologySimulationInitialFractionHeIII, Real CosmologySimulationInitialFractionHM,
      Real CosmologySimulationInitialFractionH2I, Real CosmologySimulationInitialFractionH2II,
      Real CosmologySimulationInitialFractionMetal, Real CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
      Real RadHydroInitialRadiationEnergy,
#endif
      Eint CosmologySimulationUseMetallicityField, PINT &CurrentNumberOfParticles,
      Eint CosmologySimulationManuallySetParticleMassRatio,
      Real CosmologySimulationManualParticleMassRatio, Eint CosmologySimulationCalculatePositions,
      FLOAT SubDomainLeftEdge[], FLOAT SubDomainRightEdge[],
      Real CosmologySimulationInitialUniformBField[]);

  /* Initialization for isolated galaxy sims */
  Eint _GalaxySimulationInitialization = 0;
  Eint GalaxySimulationInitializeGrid(
      double DiskRadius, double GalaxyMass, double GasMass, FLOAT DiskPosition[MAX_DIMENSION],
      double ScaleHeightz, double ScaleHeightR, double GalaxyTruncationRadius,
      double DiskDensityCap, double DMConcentration, double DiskTemperature,
      Eint DiskPressureBalance, double InitialTemperature, double UniformDensity,
      Eint EquilibrateChem, Eint GasHalo, double GasHaloScaleRadius, double GasHaloDensity,
      double GasHaloDensity2, double GasTemperature, double GasAlpha, double GasZeta,
      double GasZeta2, double GasCoreEntropy, double GasHaloRatio, double GasMetallicity,
      Eint UseHaloRotation, double RotationScaleVelocity, double RotationScaleRadius,
      double RotationPowerLawIndex, double DiskMetallicityEnhancementFactor,
      double AngularMomentum[MAX_DIMENSION], double UniformVelocity[MAX_DIMENSION],
      Eint UseMetallicityField, FLOAT GalaxySimulationInflowTime,
      double GalaxySimulationInflowDensity, Eint level, double GalaxySimulationCR = 0.0);

  /* Free expansion test */
  Eint FreeExpansionInitializeGrid(Eint FreeExpansionFullBox, Real FreeExpansionDensity,
                                   double FreeExpansionEnergy, Real FreeExpansionMaxVelocity,
                                   Real FreeExpansionMass, Real FreeExpansionRadius,
                                   Real DensityUnits, Real VelocityUnits, Real LengthUnits,
                                   Real TimeUnits);

  /* Supernova restart initialize grid. */
  Eint SupernovaRestartInitialize(Real EjectaDensity, Real EjectaRadius, Real EjectaThermalEnergy,
                                  FLOAT EjectaCenter[3], Eint ColourField, Eint *NumberOfCellsSet);

  /* Put Sink restart initialize grid. */
  Eint PutSinkRestartInitialize(Eint level, Eint *NumberOfCellsSet);

  /* PhotonTest restart initialize grid. */
  Eint PhotonTestRestartInitialize(Eint level, Eint *NumberOfCellsSet);

  /* Free-streaming radiation test problem: initialize grid (SUCCESS or FAIL) */
  Eint FSMultiSourceInitializeGrid(Real DensityConst, Real V0Const, Real V1Const, Real V2Const,
                                   Real TEConst, Real RadConst, Eint local);

  /* FLD Radiation test problem: initialize grid (SUCCESS or FAIL) */
  Eint RadHydroConstTestInitializeGrid(Eint NumChem, Real DensityConst, Real V0Const, Real V1Const,
                                       Real V2Const, Real IEConst, Real EgConst, Real HMassFrac,
                                       Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                       Eint local);

  /* FLD Radiation ionization test problem: initialize grid (SUCCESS or FAIL) */
  Eint RHIonizationTestInitializeGrid(Eint NumChem, Real DensityConst, Real V0Const, Real V1Const,
                                      Real V2Const, Real IEConst, Real EgConst, Real HMassFrac,
                                      Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                      Eint local);

  /* FLD Radiation clump ionization problem: initialize grid (SUCCESS or FAIL) */
  Eint RHIonizationClumpInitializeGrid(Eint NumChem, Real NumDensityIn, Real NumDensityOut,
                                       Real V0Const, Real V1Const, Real V2Const, Real IEConstIn,
                                       Real IEConstOut, Real EgConst, Real HMassFrac,
                                       Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                       Real ClumpCenterX0, Real ClumpCenterX1, Real ClumpCenterX2,
                                       Real ClumpRadius, Eint local);

  /* FLD Rad r^{-2} density ionization problem: initialize grid (SUCCESS or FAIL) */
  Eint RHIonizationSteepInitializeGrid(Eint NumChem, Real NumDensity, Real DensityRadius,
                                       Real DensityCenter0, Real DensityCenter1,
                                       Real DensityCenter2, Real V0Const, Real V1Const,
                                       Real V2Const, Real IEConst, Real EgConst, Real HMassFrac,
                                       Real InitFracHII, Real InitFracHeII, Real InitFracHeIII,
                                       Eint local);

  /* FLD Radiation test problem: cosmological HII ioniztion (SUCCESS or FAIL) */
  Eint CosmoIonizationInitializeGrid(Eint NumChem, Real VxConst, Real VyConst, Real VzConst,
                                     Real IEConst, Real EgConst, Real HMassFrac, Real InitFracHII,
                                     Real InitFracHeII, Real InitFracHeIII, Real OmegaBaryonNow,
                                     Eint local);

  /* FLD Radiation test problem: stream test (SUCCESS or FAIL) */
  Eint RadHydroStreamTestInitializeGrid(Real DensityConst, Real EgConst, Eint RadStreamDim,
                                        Eint RadStreamDir, Eint local);

  /* FLD Radiation test problem: pulse test (SUCCESS or FAIL) */
  Eint RadHydroPulseTestInitializeGrid(Real DensityConst, Real EgConst, Eint RadPulseDim,
                                       Eint local);

  /* FLD Radiation test problem: grey Marshak wave test (SUCCESS or FAIL) */
  Eint RadHydroGreyMarshakWaveInitializeGrid(Real DensityConst, Real IEConst, Real EgConst,
                                             Eint GreyMarshDir, Eint local);

  /* FLD Radiation test problem: radiating shock test (SUCCESS or FAIL) */
  Eint RadHydroRadShockInitializeGrid(Real DensityConst, Real TEConst, Real REConst,
                                      Real VelocityConst, Eint ShockDir, Eint local);

  /* Cooling test initialization */
  Eint CoolingTestInitializeGrid();

  /* Reset internal energy to initial values for cooling test. */
  Eint CoolingTestResetEnergies();

  /* One-zone free-fall test initialization */
  Eint OneZoneFreefallTestInitializeGrid(Real InitialDensity, Real MinimumTemperature,
                                         Real MaximumTemperature, Real MinimumMetallicity,
                                         Real MaximumMetallicity);

  /* Solve free-fall analytical solution. */
  Eint SolveOneZoneFreefall();

  /* Tricks for Random Forcing. */

  Eint ReturnNumberOfBaryonFields() { return NumberOfBaryonFields; };
  Eint SetNumberOfBaryonFields(Eint &number) {
    NumberOfBaryonFields = number;
    return 0;
  };
  Eint AppendForcingToBaryonFields();
  Eint DetachForcingFromBaryonFields();
  Eint RemoveForcingFromBaryonFields();
  Eint AllocateAndZeroBaryonField() {
    if (MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

    if (BaryonField[0] != NULL)
      return FAIL;

    Eint size = this->GetGridSize();
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);

    return SUCCESS;
  };

  /* Contiguous 128-byte-padded slab allocation, safe slot frees, and device residency API. */
  static Eint ComputePaddedFieldStride(Eint grid_size) noexcept;
  void AllocateBaryonSlab(Eint num_fields, Eint grid_size, bool zero_init = true);
  void AllocateOldBaryonSlab(Eint num_fields, Eint grid_size, bool zero_init = false);
  void EnsureOldBaryonSlab(Eint num_fields, Eint grid_size);
  void EnsureBaryonSlabCapacity(Eint required_fields, Eint grid_size,
                                Eint active_fields_to_preserve = -1);
  void RepackBaryonSlab(Eint active_fields, Eint grid_size);
  void AllocateMHDSlab(bool zero_init = true);
  void EnsureOldMHDSlab();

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
  bool IsRandomForcingAlias(const Real *ptr) const noexcept {
    if (ptr == NULL)
      return false;
    for (Eint d = 0; d < MAX_DIMENSION; ++d) {
      if (RandomForcingField[d] == ptr)
        return true;
    }
    return false;
  }

  void FreeBaryonFieldSlot(Eint slot) noexcept;
  void FreeOldBaryonFieldSlot(Eint slot) noexcept;
  void FreeMagneticFieldSlot(Eint slot) noexcept;
  void FreeOldMagneticFieldSlot(Eint slot) noexcept;
  void FreeElectricFieldSlot(Eint slot) noexcept;
  void FreeAvgElectricFieldSlot(Eint slot) noexcept;
  void ReleaseBaryonSlab() noexcept;
  void ReleaseOldBaryonSlab() noexcept;
  void ReleaseMHDSlab() noexcept;
  void ReleaseOldMHDSlab() noexcept;

  /* Gravity, Acceleration, Particle, & Flagging 128B-padded slab API. */
  void AllocatePotentialSlab(Eint size, bool zero_init = false);
  void EnsurePotentialSlab(Eint size, bool zero_init = false);
  void ReleasePotentialSlab() noexcept;
  bool IsSlabOwnedPotentialPtr(const Real *ptr) const noexcept {
    return ptr != NULL && PotentialSlab_ != NULL && ptr >= PotentialSlab_ &&
           ptr < PotentialSlabEnd_;
  }

  void AllocateGravMassSlab(Eint size, bool zero_init = false);
  void EnsureGravMassSlab(Eint size, bool zero_init = false);
  void ReleaseGravMassSlab() noexcept;
  bool IsSlabOwnedGravMassPtr(const Real *ptr) const noexcept {
    return ptr != NULL && GravMassSlab_ != NULL && ptr >= GravMassSlab_ && ptr < GravMassSlabEnd_;
  }

  void AllocateGravMassParticlesSlab(Eint size, bool zero_init = false);
  void EnsureGravMassParticlesSlab(Eint size, bool zero_init = false);
  void ReleaseGravMassParticlesSlab() noexcept;
  bool IsSlabOwnedGravMassParticlesPtr(const Real *ptr) const noexcept {
    return ptr != NULL && GravMassParticlesSlab_ != NULL && ptr >= GravMassParticlesSlab_ &&
           ptr < GravMassParticlesSlabEnd_;
  }

  void AllocateAccelSlab(Eint grid_size, bool zero_init = false);
  void EnsureAccelSlab(Eint grid_size, bool zero_init = false);
  void FreeAccelerationFieldSlot(Eint dim) noexcept;
  void ReleaseAccelSlab() noexcept;
  bool IsSlabOwnedAccelPtr(const Real *ptr) const noexcept {
    return ptr != NULL && AccelSlab_ != NULL && ptr >= AccelSlab_ && ptr < AccelSlabEnd_;
  }

  void AllocateOldAccelSlab(Eint grid_size, bool zero_init = false);
  void EnsureOldAccelSlab(Eint grid_size, bool zero_init = false);
  void FreeOldAccelerationFieldSlot(Eint dim) noexcept;
  void ReleaseOldAccelSlab() noexcept;
  bool IsSlabOwnedOldAccelPtr(const Real *ptr) const noexcept {
    return ptr != NULL && OldAccelSlab_ != NULL && ptr >= OldAccelSlab_ && ptr < OldAccelSlabEnd_;
  }

  void AllocateParticleSlab(Eint capacity);
  void EnsureParticleSlab();
  void EnsureParticleSlabCapacity(Eint min_capacity, bool keep_on_device);
  void ReleaseParticleSlab() noexcept;
  static void ComputeParticleSlabLayout(Eint capacity, Eint rank, Eint nattr,
                                        std::size_t pos_off[MAX_DIMENSION],
                                        std::size_t vel_off[MAX_DIMENSION], std::size_t &mass_off,
                                        std::size_t &num_off, std::size_t &type_off,
                                        std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES],
                                        std::size_t &total_bytes) noexcept;
  void AdoptNewDeviceParticleSlab(Eint count, void *d_slab, std::size_t bytes);
  bool IsSlabOwnedParticlePtr(const void *ptr) const noexcept {
    if (ptr == NULL || ParticleSlab_ == NULL)
      return false;
    const auto *bptr = static_cast<const std::uint8_t *>(ptr);
    return bptr >= ParticleSlab_ && bptr < ParticleSlabEnd_;
  }

  void AllocateParticleAccelSlab(Eint count, bool include_pot = false, bool zero_init = false);
  void ReleaseParticleAccelSlab() noexcept;
  bool IsSlabOwnedParticleAccelPtr(const Real *ptr) const noexcept {
    return ptr != NULL && ParticleAccelSlab_ != NULL && ptr >= ParticleAccelSlab_ &&
           ptr < ParticleAccelSlabEnd_;
  }

  void AllocateFlaggingSlab(Eint size, bool zero_init = true);
  void ReleaseFlaggingSlab() noexcept;
  bool IsSlabOwnedFlaggingPtr(const Eint *ptr) const noexcept {
    return ptr != NULL && FlaggingSlab_ != NULL && ptr >= FlaggingSlab_ && ptr < FlaggingSlabEnd_;
  }

  void RequireOnDevice(std::uint32_t group_mask, enzo::target::AccessMode mode);
  void RequireOnHost(std::uint32_t group_mask,
                     enzo::target::AccessMode mode = enzo::target::AccessMode::kReadOnly);
  std::size_t EvictFromDevice(std::uint32_t group_mask, bool discard_device = false);
  void StageBaryonSubsetToHost(const Eint *field_indices, Eint count);
  void CommitBaryonSubsetFromHost(const Eint *field_indices, Eint count);
  void MarkHostDirty(enzo::target::FieldGroupIndex idx) noexcept {
    DeviceState_.mark_host_dirty(idx);
  }
  void MarkDeviceDirty(enzo::target::FieldGroupIndex idx) noexcept {
    DeviceState_.mark_device_dirty(idx);
  }

  Eint GetBaryonFieldStride() const noexcept { return BaryonFieldStride_; }
  Eint GetOldBaryonFieldStride() const noexcept { return OldBaryonFieldStride_; }
  Eint GetAccelFieldStride() const noexcept { return AccelFieldStride_; }
  Eint GetOldAccelFieldStride() const noexcept { return OldAccelFieldStride_; }
  Eint GetParticleSlabCapacity() const noexcept { return ParticleSlabCapacity_; }
  Eint GetParticleAccelStride() const noexcept { return ParticleAccelStride_; }
  Real *GetBaryonSlabHost() const noexcept { return BaryonSlab_; }
  Real *GetOldBaryonSlabHost() const noexcept { return OldBaryonSlab_; }
  Real *GetMHDSlabHost() const noexcept { return MHDFieldSlab_; }
  Real *GetPotentialFieldHost() const noexcept { return PotentialField; }
  Real *GetGravitatingMassFieldHost() const noexcept { return GravitatingMassField; }
  Real *GetGravitatingMassFieldParticlesHost() const noexcept {
    return GravitatingMassFieldParticles;
  }
  Real *GetAccelSlabHost() const noexcept { return AccelSlab_; }
  Real *GetOldAccelSlabHost() const noexcept { return OldAccelSlab_; }
  Eint *GetFlaggingFieldHost() const noexcept { return FlaggingField; }
  FLOAT *GetParticlePositionHost(Eint dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION) ? ParticlePosition[dim] : NULL;
  }
  Real *GetParticleVelocityHost(Eint dim) const noexcept {
    return (dim >= 0 && dim < MAX_DIMENSION) ? ParticleVelocity[dim] : NULL;
  }
  Real *GetParticleMassHost() const noexcept { return ParticleMass; }
  PINT *GetParticleNumberHost() const noexcept { return ParticleNumber; }
  Eint *GetParticleTypeHost() const noexcept { return ParticleType; }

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
  Real *GetDeviceAccelerationField(Eint dim) const noexcept {
    Real *base = GetDeviceAccelSlab();
    if (base == NULL || dim < 0 || dim >= GridRank || AccelFieldStride_ <= 0)
      return NULL;
    return base + static_cast<std::size_t>(dim) * static_cast<std::size_t>(AccelFieldStride_);
  }
  Real *GetDeviceOldAccelSlab() const noexcept {
    return static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kOldAccel));
  }
  Real *GetDeviceOldAccelerationField(Eint dim) const noexcept {
    Real *base = GetDeviceOldAccelSlab();
    if (base == NULL || dim < 0 || dim >= GridRank || OldAccelFieldStride_ <= 0)
      return NULL;
    return base + static_cast<std::size_t>(dim) * static_cast<std::size_t>(OldAccelFieldStride_);
  }
  std::uint8_t *GetDeviceParticleSlab() const noexcept {
    return static_cast<std::uint8_t *>(
        DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kParticles));
  }
  FLOAT *GetDeviceParticlePosition(Eint dim) const noexcept {
    std::uint8_t *base = GetDeviceParticleSlab();
    if (base == NULL || dim < 0 || dim >= GridRank)
      return NULL;
    return reinterpret_cast<FLOAT *>(base + ParticlePosOffsetBytes_[dim]);
  }
  Real *GetDeviceParticleVelocity(Eint dim) const noexcept {
    std::uint8_t *base = GetDeviceParticleSlab();
    if (base == NULL || dim < 0 || dim >= GridRank)
      return NULL;
    return reinterpret_cast<Real *>(base + ParticleVelOffsetBytes_[dim]);
  }
  Real *GetDeviceParticleMass() const noexcept {
    std::uint8_t *base = GetDeviceParticleSlab();
    return (base != NULL) ? reinterpret_cast<Real *>(base + ParticleMassOffsetBytes_) : NULL;
  }
  PINT *GetDeviceParticleNumber() const noexcept {
    std::uint8_t *base = GetDeviceParticleSlab();
    return (base != NULL) ? reinterpret_cast<PINT *>(base + ParticleNumberOffsetBytes_) : NULL;
  }
  Eint *GetDeviceParticleType() const noexcept {
    std::uint8_t *base = GetDeviceParticleSlab();
    return (base != NULL) ? reinterpret_cast<Eint *>(base + ParticleTypeOffsetBytes_) : NULL;
  }
  Real *GetDeviceParticleAttribute(Eint attr) const noexcept {
    std::uint8_t *base = GetDeviceParticleSlab();
    if (base == NULL || attr < 0 || attr >= ParticleSlabNumAttributes_)
      return NULL;
    return reinterpret_cast<Real *>(base + ParticleAttrOffsetBytes_[attr]);
  }
  Real *GetDeviceParticleAccelSlab() const noexcept {
    return static_cast<Real *>(
        DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kParticleAccel));
  }
  Real *GetDeviceParticleAcceleration(Eint dim) const noexcept {
    Real *base = GetDeviceParticleAccelSlab();
    if (base == NULL || dim < 0 || dim >= ParticleAccelNumComponents_ || ParticleAccelStride_ <= 0)
      return NULL;
    return base + static_cast<std::size_t>(dim) * static_cast<std::size_t>(ParticleAccelStride_);
  }
  Eint *GetDeviceFlaggingField() const noexcept {
    return static_cast<Eint *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kFlagging));
  }
  const enzo::GridDeviceState &GetDeviceState() const noexcept { return DeviceState_; }

  /* Batched level timestep reduction & device migrating-particle compaction. */
  static Real ComputeTimeStepBatched(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level);
  Eint CompactAndExtractMigratingParticles(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                           Eint TopGridDims[], Eint *&NumberToMove,
                                           particle_data *&List, Eint *Layout, Eint *GStartIndex[],
                                           Eint *GridMap);
  Eint AddRandomForcing(Real *norm, Real dtTopGrid);
  Eint PrepareRandomForcingNormalization(Real *GlobVal, Eint GlobNum);
  Eint ReadRandomForcingFields(FILE *main_file_pointer, char DataFilename[]);

  Eint AddFields(Eint TypesToAdd[], Eint NumberOfFields);
  Eint DeleteObsoleteFields(Eint *ObsoleteFields, Eint NumberOfObsoleteFields);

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
      Eint TurbulenceSimulationSubgridsAreStatic, Eint TotalRefinement

#define TURBULENCE_INIT_PARAMETERS                                                             \
  TurbulenceSimulationInitialDensity, TurbulenceSimulationInitialDensityPerturbationAmplitude, \
      TurbulenceSimulationInitialTemperature, TurbulenceSimulationInitialPressure,             \
      TurbulenceSimulationInitialMagneticField, TurbulenceSimulationMagneticNames,             \
      TurbulenceSimulationDensityName, TurbulenceSimulationTotalEnergyName,                    \
      TurbulenceSimulationGasPressureName, TurbulenceSimulationGasEnergyName,                  \
      TurbulenceSimulationVelocityNames, TurbulenceSimulationRandomForcingNames,               \
      TurbulenceSimulationSubgridsAreStatic, TotalRefinement

  Eint TurbulenceSimulationInitializeGrid(TURBULENCE_INIT_PARAMETERS_DECL);
  Eint ComputeRandomForcingFields(Eint mode);
  Eint ExtraFunction(char *message);  //for debugging.

  // The following are private since they should only be called by
  // TurbulenceSimulationInitializeGrid()

 private:
  //  int TurbulenceSimulationInitializeGrid(TURBULENCE_INIT_PARAMETERS_DECL);
 public:
  /* Stochastic forcing: initialization. */

  Eint DrivenFlowInitializeGrid(Real StochasticFlowDensity, Real StochasticFlowPressure,
                                Real InitialBField, Eint SetBaryonFields);  // WS

  /* Stochastic forcing: Calculate initial phase factors and phase multiplicators
    for the inverse FT of the forcing spectrum onto a particular grid domain */

  void Phases();  // WS

  /* Stochastic forcing: Compute physical force field via inverse FT of the forcing pectrum */

  Eint FTStochasticForcing(Eint FieldDim);  // WS

  /* START Subgrid-scale modeling framework by P. Grete */

  // Jacobians to be used in SGS model
  Real *JacVel[MAX_DIMENSION][MAX_DIMENSION];
  Real *JacB[MAX_DIMENSION][MAX_DIMENSION];

  Real *FilteredFields[7];  // filtered fields: rho, xyz-vel, Bxyz

  // the scale-similarity model needs mixed filtered quantities
  Real *FltrhoUU[6];
  Real *FltBB[6];
  Real *FltUB[3];

  Eint SGSUtil_ComputeJacobian(Real *Jac[][MAX_DIMENSION], Real *field1, Real *field2,
                               Real *field3);
  Eint SGSUtil_ComputeMixedFilteredQuantities();
  Eint SGSUtil_FilterFields();

  // the general functions that add the SGS terms to the dynamic eqns.
  Eint SGS_AddEMFTerms(Real **dU);
  Eint SGS_AddMomentumTerms(Real **dU);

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

  Eint ComovingExpansionTerms();

  /* Adjust the gravity source terms for comoving coordinates. */

  Eint ComovingGravitySourceTerm();

  /* Star Particle handler routine. */

  Eint StarParticleHandler(HierarchyEntry *SubgridPointer, Eint level, Real dtLevelAbove,
                           Real TopGridTimeStep);

  Eint ActiveParticleHandler(HierarchyEntry *SubgridPointer, Eint level, Real dtLevelAbove,
                             Eint &NumberOfNewActiveParticles);

  Eint ActiveParticleHandler_Convert(HierarchyEntry *SubgridPointer, Eint level, Eint gridnum,
                                     Eint &NumberOfNewActiveParticles);

  Eint DetermineActiveParticleTypes(char **ActiveParticleType);
  /* Append and detach active particles data to 'normal' particle
     arrays */

  Eint AddActiveParticles(ActiveParticleList<ActiveParticleType> &NewParticles, Eint start,
                          Eint end);
  Eint AddActiveParticle(ActiveParticleType *ThisParticle);
  Eint AppendActiveParticlesToList(ActiveParticleList<ActiveParticleType> &APArray, Eint search_id);
  Eint DebugActiveParticles(Eint level);

  /* Create flat arrays of active particle data */

  void GetActiveParticlePosition(FLOAT *ActiveParticlePosition[]);

  /* Get the active particle mass as a flat array (1D) */

  void GetActiveParticleMass(Real *ActiveParticleMass);
  void GetActiveParticleFixedInSpace(Eint *ActiveParticleFixedInSpace);

  /* Calculate the potential across the grid. */
  void CalculatePotentialField(Real *PotentialField, Eint DensNum, Real DensityUnits,
                               Real TimeUnits, Real LengthUnits);

  /* Find the minumum of the potential in a given region */
  Real FindMinimumPotential(FLOAT *cellpos, FLOAT radius, Real *PotentialField);

  /* Find the Jeans mass for the grid */
  Real CalculateJeansMass(Eint DensNum, Real *T, Real DensityUnits);
  /* Find the total thermal energy in a given region */
  Real FindTotalThermalEnergy(FLOAT *cellpos, FLOAT radius, Eint GENum);

  /* Find the total  energy in a given region */
  Real FindTotalEnergy(FLOAT *cellpos, FLOAT radius, Eint TENum);

  /* Find the total mass in the control region */
  Real FindMassinRegion(FLOAT *cellpos, FLOAT radius, Eint DensNum);
  Real FindMassinGrid(Eint DensNum);

  /* Find the average temperature in the control region */
  Real FindAverageTemperatureinRegion(Real *temperature, FLOAT *cellpos, FLOAT radius);

  /* Find the total gravitational energy in a given region */
  Real FindTotalGravitationalEnergy(FLOAT *cellpos, FLOAT radius, Eint gpotNum, Eint densNum,
                                    Real DensityUnits, Real LengthUnits, Real VelocityUnits);

  /* Find the total kinetic energy in a given region */
  Real FindTotalKineticEnergy(FLOAT *cellpos, FLOAT radius, Eint densNum, Eint vel1Num,
                              Eint vel2Num, Eint vel3Num);

  /* Returns averaged velocity from the 6 neighbor cells and itself */

  std::array<Real, MAX_DIMENSION> AveragedVelocityAtCell(Eint index, Eint DensNum, Eint Vel1Num);
  std::array<Real, MAX_DIMENSION> AveragedVelocityAtCell3D(Eint index, Eint DensNum, Eint Vel1Num);

  /* Find the minumum of the angular momentum in a given region */
  Real FindAngularMomentumMinimum(FLOAT *cellpos, FLOAT radius, Eint DensNum, Eint Vel1Num,
                                  Eint Vel2Num, Eint Vel3Num);

  /* Particle splitter routine. */

  Eint ParticleSplitter(Eint level, Eint iter, Eint NumberOfIDs, long *MustRefineIDs);

  Eint CreateChildParticles(Real dx, Eint NumberOfParticles, Real *ParticleMass, Eint *ParticleType,
                            FLOAT *ParticlePosition[], Real *ParticleVelocity[],
                            Real *ParticleAttribute[], FLOAT *CellLeftEdge[], Eint *GridDimension,
                            Eint MaximumNumberOfNewParticles, Eint iter,
                            Eint *NumberOfNewParticles);

  /* Magnetic field resetting routine. */

  Eint MagneticFieldResetter(Eint level);

  /* Apply a time-action to a grid. */

  Eint ApplyTimeAction(Eint Type, Real Parameter);

  /* Routine to set the tracer particle velocities from the grid velocity. */

  Eint TracerParticleSetVelocity();

  /* Creates tracer particles in this grid. */

  Eint TracerParticleCreateParticles(FLOAT LeftEdge[], FLOAT RightEdge[], FLOAT Spacing,
                                     PINT &TotalParticleCount);

  /* ShearingBox: initialize grid. */

  Eint ShearingBoxInitializeGrid(Real ThermalMagneticRatio, Real fraction, Real ShearingGeometry,
                                 Eint InitialMagneticFieldConfiguration);

  Eint ShearingBox2DInitializeGrid(Real ThermalMagneticRatio, Real fraction, Real ShearingGeometry,
                                   Eint InitialMagneticFieldConfiguration);

  Eint ShearingBoxStratifiedInitializeGrid(Real ThermalMagneticRatio, Real fraction,
                                           Real ShearingGeometry,
                                           Eint InitialMagneticFieldConfiguration);

  /* FDM: Test Problem Initialize Grid for Fuzzy Dark Matter */
  Eint LightBosonInitializeGrid(Real CenterPosition, Eint LightBosonProblemType);
  /* FDM: Test Problem Initialize Grid for Fuzzy Dark Matter */
  Eint FDMCollapseInitializeGrid(Eint UseParticles, Real ParticleMeanDensity);
  /* FDM: ParallelIO version of the problem */
  Eint ParallelFDMCollapseInitializeGrid(char *FDMCollapseRePsiName, char *FDMCollapseImPsiName,
                                         char *FDMCollapseAbsBdName, Eint FDMUseParticles,
                                         Real FDMParticleMeanDensity,
                                         Eint FDMCollapseSubgridsAreStatic, Eint TotalRefinement);
  // -------------------------------------------------------------------------
  // Analysis functions for AnalysisBaseClass and it's derivatives.
  //

  // Flag cells that overlap a subgrid (used for analysis).
  Eint FlagRefinedCells(grid *Subgrid);

  inline Eint IsInVolume(float *LeftEdge, float *RightEdge) {
    for (Eint i = 0; i < GridRank; i++) {
      if ((GridLeftEdge[i] >= RightEdge[i]) || (GridRightEdge[i] <= LeftEdge[i])) {
        return FALSE;
      }
    }
    return TRUE;
  }
  inline Eint IsInVolume(double *LeftEdge, double *RightEdge) {
    for (Eint i = 0; i < GridRank; i++) {
      if ((GridLeftEdge[i] >= RightEdge[i]) || (GridRightEdge[i] <= LeftEdge[i])) {
        return FALSE;
      }
    }
    return TRUE;
  }
  inline Eint IsInVolume(long double *LeftEdge, long double *RightEdge) {
    for (Eint i = 0; i < GridRank; i++) {
      if ((GridLeftEdge[i] >= RightEdge[i]) || (GridRightEdge[i] <= LeftEdge[i])) {
        return FALSE;
      }
    }
    return TRUE;
  }

  // Check to see if a FLOAT point is in the grid.
  inline Eint PointInGrid(float *point) {
    for (Eint i = 0; i < GridRank; i++) {
      if (((point[i] >= GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline Eint PointInGrid(double *point) {
    for (Eint i = 0; i < GridRank; i++) {
      if (((point[i] >= GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline Eint PointInGrid(long double *point) {
    for (Eint i = 0; i < GridRank; i++) {
      if (((point[i] >= GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }

  // Check to see if a FLOAT point is in the grid (excluding boundaries)
  inline Eint PointInGridNB(float *point) {
    for (Eint i = 0; i < GridRank; i++) {
      if (((point[i] > GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline Eint PointInGridNB(double *point) {
    for (Eint i = 0; i < GridRank; i++) {
      if (((point[i] > GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }
  inline Eint PointInGridNB(long double *point) {
    for (Eint i = 0; i < GridRank; i++) {
      if (((point[i] > GridLeftEdge[i]) && (point[i] < GridRightEdge[i])) == FALSE)
        return FALSE;
    }
    return TRUE;
  }

  // Flags a 3D array where the grid overlaps.
  // Very similar to the FastSib stuff. (I think.)
  void FlagGridArray(HierarchyEntry ***GridArray, Eint *dx, Real *cell_width,
                     HierarchyEntry *my_HE);

  /* Includes for analysis tools */

//#ifdef ANALYSIS_TOOLS
#include "../anyl/Grid_AnalyzeClusters.h"
  //#endif

#ifdef USE_PYTHON
  void ConvertToNumpy(Eint GridID, PyArrayObject *container[], Eint ParentID, Eint level,
                      FLOAT WriteTime);
#endif
#ifdef USE_LIBYT
  void ConvertToLibyt(Eint LocalGridID, Eint GlobalGridID, Eint ParentID, Eint level,
                      yt_grid &GridInfo);
#endif
  //------------------------------------------------------------------------
  // Methods for star formation
  //------------------------------------------------------------------------

  Star *ReturnStarPointer(void) { return Stars; };
  Eint ReturnNumberOfStars(void) { return NumberOfStars; };
  void SetNumberOfStars(Eint value) { NumberOfStars = value; };

  // For once-per-rootgrid-timestep star formation.
  void SetMakeStars(void) { MakeStars = 1; };

  /* Calculate enclosed mass within a radius */

  Eint GetEnclosedMass(Star *star, Real radius, Real &mass, Real &metallicity, Real &coldgas_mass,
                       Real AvgVelocity[]);
  Eint GetEnclosedMass(FLOAT star_pos[], Real radius, Real &mass, Real &metallicity,
                       Real &coldgas_mass, Real AvgVelocity[], Real &OneOverRSquaredSum);
  Eint GetEnclosedMassInShell(Star *star, Real radius0, Real radius1, Real &mass,
                              Real &metallicity2, Real &metallicity3, Real &coldgas_mass,
                              Real AvgVelocity[]);
  Eint GetEnclosedMassInShell(FLOAT *pos, Real radius0, Real radius1, Real &mass,
                              Real &metallicity2, Real &metallicity3, Real &coldgas_mass,
                              Real AvgVelocity[], Eint feedback_flag);

  Eint RemoveParticle(Eint ID, bool disable = false);

  Eint RemoveActiveParticle(PINT ID, Eint NewProcessorNumber);

  Eint AddFeedbackSphere(Star *cstar, Eint level, Real radius, Real DensityUnits, Real LengthUnits,
                         Real VelocityUnits, Real TemperatureUnits, Real TimeUnits,
                         double EjectaDensity, double EjectaMetalDensity,
                         double EjectaThermalEnergy, double Q_HI, double sigma_HI, Real deltaE,
                         Eint &CellsModified);

  Eint SubtractAccretedMassFromSphere(Star *cstar, Eint level, Real radius, Real DensityUnits,
                                      Real LengthUnits, Real VelocityUnits, Real TemperatureUnits,
                                      Real TimeUnits, double EjectaDensity, Eint &CellsModified);

  Eint MoveAllStars(Eint NumberOfGrids, grid *FromGrid[], Eint TopGridDimension);

  Eint MoveAllStarsOld(Eint NumberOfGrids, grid *FromGrid[], Eint TopGridDimension);

  Eint CommunicationSendStars(grid *ToGrid, Eint ToProcessor);
  Eint CommunicationSendActiveParticles(grid *ToGrid, Eint ToProcessor,
                                        bool DeleteParticles = true);
  Eint TransferSubgridStars(Eint NumberOfSubgrids, grid *ToGrids[], Eint AllLocal);

  Eint FindNewStarParticles(Eint level);

  Eint FindAllStarParticles(Eint level);

  Eint MirrorStarParticles(void);

  Eint UpdateStarParticles(Eint level);

  Eint AddH2Dissociation(Star *AllStars, Eint NumberOfSources);
  static Eint AddH2DissociationBatch(grid **Grids, Eint NumberOfGrids, Star *AllStars,
                                     Eint NumberOfSources);

  Eint AddH2DissociationFromTree(void);
  Eint AddH2DissociationFromSources(Star *AllStars);

  Eint ReturnStarStatistics(Eint &Number, Real &minLife);

  Eint AccreteOntoAccretingParticle(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                    Real *AccretionRate);

  Eint AccreteOntoSmartStarParticle(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                    Real *AccretionRate);

  Real CalculateSmartStarAccretionRate(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                       FLOAT *KernelRadius, FLOAT *KernelNormalization);
  Eint CalculateSpecificQuantities(FLOAT *SinkParticlePos, FLOAT *CLEdge, Real *vgas, Real msink,
                                   Real *vsink, Eint *numpoints);
  Eint RemoveMassFromGrid(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                          Real AccretionRate, Real *AccretedMass, Real *DeltaV, FLOAT KernelRadius,
                          FLOAT KernelNormalization, Real MaxAccretionRate);

  Eint GetVorticityComponent(FLOAT *pos, FLOAT *vorticity);
  Real CenAccretionRate(Real density, FLOAT AccretionRadius, FLOAT *pos, Real *vel, Real mparticle);
  Real ConvergentMassFlowSurface(Eint DensNum, Eint Vel1Num, FLOAT AccretionRadius, FLOAT *pos,
                                 Real *vel, Real SSmass, Real Gcode, Eint GENum);
  Real ConvergentMassFlowGauss(Eint DensNum, Eint Vel1Num, FLOAT AccretionRadius, FLOAT *pos,
                               Real *vel, Real SSmass, Real Gcode, Eint GENum);
  Real CalculateCirculisationSpeed(Eint Vel1Num, FLOAT AccretionRadius, FLOAT *pos, Real *vel);
  FLOAT CalculateBondiHoyleRadius(Real mparticle, Real *vparticle, Real CellTemperature);
  Eint AddMassAndMomentumToAccretingParticle(Real GlobalSubtractedMass,
                                             Real GlobalSubtractedMomentum[],
                                             ActiveParticleType *ThisParticle,
                                             LevelHierarchyEntry *LevelArray[]);

  Eint ApplyGalaxyParticleFeedback(ActiveParticleType **ThisParticle);

  Eint ApplyGalaxyParticleGravity(ActiveParticleType **ThisParticle);

  Eint ApplySmartStarParticleFeedback(ActiveParticleType **ThisParticle);

  Eint ApplySphericalFeedbackToGrid(ActiveParticleType **ThisParticle, Real EjectaDensity,
                                    Real EjectaThermalEnergy, Real EjectaMetalDensity,
                                    FLOAT FeedbackRadius = -1.0);

  //------------------------------------------------------------------------
  // Radiative transfer methods that don't fit in the TRANSFER define
  //------------------------------------------------------------------------

  Eint IdentifyRadiativeTransferFields(Eint &kphHINum, Eint &gammaNum, Eint &kphHeINum,
                                       Eint &kphHeIINum, Eint &kdissH2INum, Eint &kphHMNum,
                                       Eint &kdissH2IINum);

#ifdef TRANSFER
#include "PhotonGrid_Methods.h"
#endif /* TRANSFER */

  //------------------------------------------------------------------------
  // Vertex interpolation (for radiative transfer and streaming data)
  //------------------------------------------------------------------------

  Eint ComputeVertexCenteredField(Eint Num);
  Eint ComputeCellCenteredField(Eint Num);

  Real ComputeInterpolatedValue(Eint Num, Eint vci, Eint vcj, Eint vck, Real mx, Real my, Real mz);

  Eint NeighborIndices(Eint index, Eint vi[]);
  Eint NeighborVertexIndices(Eint index, Eint vi[]);

  void DeleteInterpolatedFields() {
    Eint i;
    for (i = 0; i < NumberOfBaryonFields; i++)
      if (InterpolatedField[i] != NULL) {
        delete[] InterpolatedField[i];
        InterpolatedField[i] = NULL;
      }
  }

  void ConvertColorFieldsToFractions();
  void ConvertColorFieldsFromFractions();
  void CopyDarkMatterFieldForSubgrid(Eint level, Real *dmfield);

  //-----------------------------------------------------------------------
  //  Returns radiative cooling by component
  //-----------------------------------------------------------------------

  Eint ComputeLuminosity(Real *luminosity, Eint NumberOfLuminosityFields);
  Eint ComputeMetalLineLuminosity(Real *total_luminosity, Real *all_emis, Real *temperature);

  //------------------------------------------------------------------------
  //  Shearing Boundary Conditions
  //------------------------------------------------------------------------

  bool isTopGrid() {
    for (Eint i = 0; i < GridRank; i++) {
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

  Eint FindMinimumParticleMass(Real &min_mass, Eint level);

  Eint FindMassiveParticles(Real min_mass, Eint level, FLOAT *pos[], Eint &npart, Eint CountOnly);

  //------------------------------------------------------------------------
  //  Inline FOF halo finder and particle interpolation using a tree
  //------------------------------------------------------------------------

  Eint MoveParticlesFOF(Eint level, FOF_particle_data *&P, Eint &Index, FOFData AllVars,
                        Real VelocityUnits, double MassUnits, Eint CopyDirection);

  Eint InterpolateParticlesToGrid(FOFData *D);

  //------------------------------------------------------------------------
  //  Grid star particles onto the AMR mesh
  //------------------------------------------------------------------------

  Eint InterpolateStarParticlesToGrid(Eint NumberOfSPFields);

  //------------------------------------------------------------------------
  // new hydro & MHD routines
  //------------------------------------------------------------------------

  Eint ClusterSMBHFeedback(Eint level);
  Eint ClusterSMBHEachGridGasMass(Eint level);
  Eint OldStarFeedback();
  Eint AddStellarWind();
  Eint SetNumberOfColours(void);
  Eint SaveSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[], Eint flux,
                         Real fluxcoef, Real dt);
  void ZeroFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids);
  Eint RungeKutta2_1stStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                           ExternalBoundary *Exterior);
  Eint RungeKutta2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                           ExternalBoundary *Exterior);
  Eint ReturnHydroRKPointers(Real **Prim, bool ReturnMassFractions = true);
  Eint ReturnOldHydroRKPointers(Real **Prim, bool ReturnMassFractions = true);
  Eint UpdateElectronDensity(void);
  Eint UpdatePrim(Real **dU, Real c1, Real c2);
  Eint Hydro3D(Real **Prim, Real **dU, Real dt, fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
               Real fluxcoef, Real min_coeff, Eint fallback);
  Eint TurbulenceInitializeGrid(Real CloudDensity, Real CloudSoundSpeed, FLOAT CloudRadius,
                                Real CloudMachNumber, Real CloudAngularVelocity, Real InitialBField,
                                Eint SetTurbulence, Eint CloudType, Eint TurbulenceSeed,
                                Eint PutSink, Eint level, Eint SetBaryonFields);
  Eint Collapse3DInitializeGrid(Eint n_sphere, FLOAT r_sphere[MAX_SPHERES],
                                FLOAT rc_sphere[MAX_SPHERES], Real rho_sphere[MAX_SPHERES],
                                Real p_sphere[MAX_SPHERES], Real cs_sphere[MAX_SPHERES],
                                FLOAT sphere_position[MAX_SPHERES][MAX_DIMENSION],
                                Real omega_sphere[MAX_SPHERES], Eint sphere_type[MAX_SPHERES],
                                Real rho_medium, Real p_medium, Eint level);
  Eint Collapse1DInitializeGrid(FLOAT r_sphere, FLOAT rc_sphere, Real rho_sphere, Real p_sphere,
                                Real cs_sphere, Real omega_sphere, Eint sphere_type,
                                Real rho_medium, Real p_medium);
  Eint AddSelfGravity(Real coef);
  Eint SourceTerms(Real **dU, Real min_coeff);
  Eint MHD1DTestInitializeGrid(Real rhol, Real rhor, Real vxl, Real vxr, Real vyl, Real vyr,
                               Real vzl, Real vzr, Real pl, Real pr, Real Bxl, Real Bxr, Real Byl,
                               Real Byr, Real Bzl, Real Bzr);
  Eint MHD1DTestWavesInitializeGrid(Real rhol, Real vxl, Real vyl, Real vzl, Real etotl, Real Bxl,
                                    Real Byl, Real Bzl);
  Eint MHD2DTestInitializeGrid(Eint MHD2DProblemType, Eint UseColour, Real RampWidth, Real rhol,
                               Real rhou, Real vxl, Real vxu, Real vyl, Real vyu, Real pl, Real pu,
                               Real Bxl, Real Bxu, Real Byl, Real Byu, Eint SetBaryonFields);
  Eint MHD3DTestInitializeGrid(Eint MHD3DProblemType, Real rhol, Real rhou, Real vxl, Real vxu,
                               Real vyl, Real vyu, Real pl, Real pu, Real Bxl, Real Bxu, Real Byl,
                               Real Byu);
  Eint CollapseMHD3DInitializeGrid(Eint n_sphere, FLOAT r_sphere[MAX_SPHERES],
                                   FLOAT rc_sphere[MAX_SPHERES], Real rho_sphere[MAX_SPHERES],
                                   Real p_sphere[MAX_SPHERES], Real cs_sphere[MAX_SPHERES],
                                   FLOAT sphere_position[MAX_SPHERES][MAX_DIMENSION],
                                   Real omega_sphere[MAX_SPHERES], Real turb_sphere[MAX_SPHERES],
                                   Real Bnaught, Real theta_B, Eint Bdirection,
                                   Eint sphere_type[MAX_SPHERES], Real rho_medium, Real p_medium,
                                   Eint level, Eint SetBaryonFields);
  Eint MHDTurbulenceInitializeGrid(Real rho_medium, Real cs_medium, Real mach, Real Bnaught,
                                   Eint seed, Eint level, Eint SetBaryonFields);
  Eint MHDDecayingRandomFieldInitializeGrid(Real rho_medium, Real cs_medium, Real mach,
                                            Real Bnaught, Eint seed, Real Sindex, Real Skmin,
                                            Real Skmax, Eint level, Eint SetBaryonFields);

  Eint PrepareVelocityNormalization(double *v_rms, double *Volume);
  Eint NormalizeVelocities(Real factor);

  Eint PrepareAlfvenVelocityNormalization(double *v_rms, double *Volume);
  Eint NormalizeMagneticFields(Real factor);

  Eint GalaxyDiskInitializeGrid(
      Eint NumberOfHalos, FLOAT HaloRadius[MAX_SPHERES], FLOAT HaloCoreRadius[MAX_SPHERES],
      Real HaloDensity[MAX_SPHERES], Real HaloTemperature[MAX_SPHERES],
      FLOAT HaloPosition[MAX_SPHERES][MAX_DIMENSION], Real HaloSpin[MAX_SPHERES],
      Real HaloVelocity[MAX_SPHERES][MAX_DIMENSION], Real HaloAngVel[MAX_SPHERES],
      Real HaloMagneticField, FLOAT DiskRadius[MAX_SPHERES], FLOAT DiskHeight[MAX_SPHERES],
      Real DiskDensity[MAX_SPHERES], Real DiskTemperature[MAX_SPHERES],
      Real DiskMassFraction[MAX_SPHERES], Real DiskFlaringParameter[MAX_SPHERES],
      Eint GalaxyType[MAX_SPHERES], Eint UseParticles, Eint UseGas,
      Real UniformVelocity[MAX_DIMENSION], Real MediumTemperature, Real MediumDensity, Eint level);
  Eint AGNDiskInitializeGrid(Real BlackHoleMass, Eint BlackHoleType, Eint DiskType,
                             Real DiskDensity, Real DiskTemperature, FLOAT DiskRadius,
                             FLOAT DiskHeight, Eint UseGas, Eint level);
  Eint MHDRK2_1stStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                      ExternalBoundary *Exterior);
  Eint MHDRK2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                      ExternalBoundary *Exterior);
  Eint MHD3D(Real **Prim, Real **dU, Real dt, fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
             Real fluxcoef, Real min_coeff, Eint fallback);
  Eint MHDSourceTerms(Real **dU, Real min_coeff);
  Eint UpdateMHDPrim(Real **dU, Real c1, Real c2);
  Eint SaveMHDSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[],
                            Eint flux, Real fluxcoef, Real dt);
  Eint SetFloor();

  /* Poisson clean routines */

  Eint PoissonSolver(Eint level, bool *cleaned_out = NULL);

  Eint PoissonSolverSOR();
  Eint PoissonSolverSOR2();
  Eint PoissonSolverFFT();
  Eint PoissonSolverMultigrid();

  Eint PoissonSolverCGA(Eint difftype, double *divB_p);
  template <typename T>
  Eint multA(T *input, T *output, Eint *MatrixStartIndex, Eint *MatrixEndIndex);
  template <typename T>
  Eint multA2(T *input, T *output, Eint *MatrixStartIndex, Eint *MatrixEndIndex);
  template <typename T>
  T dot(T *a, T *b, Eint size);
  template <typename T>
  Eint setNeumannBC(T *x, Eint *MatrixStartIndex, Eint *MatrixEndIndex, Eint type);
  template <typename T>
  Eint setDirichletBC(T *x, Eint *MatrixStartIndex, Eint *MatrixEndIndex);

  Eint PoissonCleanStep(Eint level);

  Eint GetIndex(Eint i, Eint j, Eint k) {
    return i + j * (GridDimension[0]) + k * (GridDimension[0]) * (GridDimension[1]);
  }

  Eint PoissonSolverTestInitializeGrid(Eint TestType, Real GeometryControl);

  Eint PrintToScreenBoundaries(Real *field, const char *display, Eint direction, Eint slice,
                               Eint check, Real diffvalue);
  Eint PrintToScreenBoundaries(Real *field, const char *display, Eint direction, Eint slice);
  Eint PrintToScreenBoundaries(Real *field, const char *display);
  Eint PrintToScreenBoundaries();
  Eint PrintToScreenBoundaries(Eint field);

  Eint getField(Eint i) { return FieldType[i]; };

  Eint ReduceWindBoundary();

  /* New particle routines */
  Eint CheckParticle();

  Eint ReturnMaximumParticleNumber();

  Eint ReturnNumberOfNewParticles() {
    Eint np = 0;
    for (Eint n = 0; n < NumberOfParticles; n++)
      if (ParticleNumber[n] < 0)
        np++;
    return np;
  };

  /* Non-ideal effects */

  Eint AddViscosity();
  Eint ComputeViscosity(Real *viscosity, Eint DensNum);

  Eint AddAmbipolarDiffusion();

  Eint AddResistivity();
  Eint ComputeResistivity(Real *resistivity, Eint DensNum);
  /* END OF NEW STANFORD HYDRO/MHD ROUTINES */

//------------------------------------------------------------------------
// CUDA MHD routines
//------------------------------------------------------------------------
#ifdef ECUDA
  void CudaMHDMalloc(void **p, size_t size);
  void CudaMHDMallocGPUData();
  void CudaMHDFreeGPUData();
  void CudaSolveMHDEquations(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint renorm);
  void CudaMHDSweep(Eint dir);
  void CudaMHDSaveSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint dir);
  void CudaMHDSourceTerm();
  void CudaMHDUpdatePrim(Eint renorm);
  Eint CudaMHDRK2_1stStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                          ExternalBoundary *Exterior);
  Eint CudaMHDRK2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                          ExternalBoundary *Exterior);
#endif

  Eint SolveMHD_Li(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                   Real *CellWidthTemp[], std::int64_t GridGlobalStart[], Eint GravityOn,
                   Eint NumberOfColours, Eint colnum[], Real **Fluxes);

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
  Eint MagneticDims[3][3], ElectricDims[3][3];
  Eint MHDStartIndex[3][3], MHDEndIndex[3][3];    //For the MagneticField
  Eint MHDeStartIndex[3][3], MHDeEndIndex[3][3];  //Electric Field
  Eint MHDAdd[3][3];  //How much to add to Barryon Dimensions.  MHDAdd[i][j]=KronikerDelta(i,j)
  Eint MagneticSize[3];
  Eint ElectricSize[3];

  Real dtParent;  //used for the Electric Field update.

  //MHDParentTemp is used for the interpolation.
  //It's a member of the grid class because it's also used in CopyZonesFromGrid,
  //for the prolongation (see Balsara's AMR MHD paper), which has no knowledge of the parent.

  Real *MHDParentTemp[3];
  Eint MHDParentTempPermanent[3];
  Eint MHDRefinementFactors[3];
  FLOAT ParentDx, ParentDy, ParentDz;

  Real *DyBx, *DzBx, *DyzBx;
  Real *DxBy, *DzBy, *DxzBy;
  Real *DxBz, *DyBz, *DxyBz;
  Eint *DBxFlag, *DByFlag, *DBzFlag;

  Eint MHD_Diagnose(const char *message, Real *&DivB);
  inline Eint indexb1(Eint i, Eint j, Eint k) {
    return i + MagneticDims[0][0] * (j + MagneticDims[0][1] * k);
  }
  inline Eint indexb2(Eint i, Eint j, Eint k) {
    return i + MagneticDims[1][0] * (j + MagneticDims[1][1] * k);
  }
  inline Eint indexb3(Eint i, Eint j, Eint k) {
    return i + MagneticDims[2][0] * (j + MagneticDims[2][1] * k);
  }
  Eint MHD_CID(LevelHierarchyEntry *OldFineLevel, TopGridData *MetaData, Eint Offset[],
               Eint TempDim[], Eint Refinement[]);
  Eint MHD_CIDWorker(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]);
  Eint MHD_SendOldFineGrids(LevelHierarchyEntry *OldFineLevel, grid *ParentGrid,
                            TopGridData *MetaData);
  Eint MHD_ProlongAllocate(Eint *ChildDim);
  Eint MHD_DCheck(Eint *ChildDim, const char *mess);
  Eint MHD_ProlongFree();
  void MHD_SetupDims(void);
  //Evolution/AMR routines
  Eint SolveMHDEquations(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                         Eint level, Eint grid);
  Eint ComputeElectricField(Real dT, Real **Fluxes);
  Eint MHD_Curl(Eint *Start, Eint *End, Eint Method);
  Eint CenterMagneticField(Eint *Start = NULL, Eint *End = NULL);

  Eint ClearAvgElectricField();
  Eint MHD_UpdateMagneticField(Eint level, LevelHierarchyEntry *Level,
                               Eint TimeIsBeforeSetLevelTimestep);
  Eint MHD_ProjectFace(grid &ParentGrid, boundary_type LeftFaceBoundaryCondition[],
                       boundary_type RightFaceBoundaryCondition[]);

  //Test Problems
  Eint MHDBlastInitializeGrid(Real Density0, Real Density1, Real Energy0, Real Energy1,
                              Real Velocity0[], Real Velocity1[], Real B0[], Real B1[],
                              Real MetalDensity0, Real MetalDensity1, Eint UseMetal,
                              Real MetalOffsetInX, Real Radius, Real MHDBlastCenter[],
                              Eint LongDimension, Real PerturbAmplitude, Eint PerturbMethod,
                              Real PerturbWavelength[], Eint InitStyle);
  Eint MHDOrszagTangInitGrid(Real Density, Real Pressure, Real V0, Real B0);
  Eint MHDLoopInitGrid(Real LoopDensity, Real Pressure, Real Vx, Real Vy, Real Vz, Real B0,
                       FLOAT R0, FLOAT Center[], Eint CurrentAxis);

  //See Grid_MHDCTEnergyToggle.C for details on these functions.
  Real *MHDCT_temp_conserved_energy;
  Eint MHDCT_ConvertEnergyToConservedC();
  Eint MHDCT_ConvertEnergyToSpecificC();
  Eint MHDCT_ConvertEnergyToConservedS();
  Eint MHDCT_ConvertEnergyToSpecificS();

  // used if UseMagneticSupernovaFeedback is turned on
  Eint AddMagneticSupernovaeToList();
  //List of SuperNova objects that each grid needs to keep track of
  std::vector<SuperNova> MagneticSupernovaList;
};

Eint InitializeMBHInsertLocationTable();
Eint InitializeXrayEmissivityTable(const char *XrayTableFileName);
Eint InitializeElementalDensityTable();

// inline int grid::ReadRandomForcingFields (FILE *main_file_pointer);

// inline int grid::TurbulenceSimulationInitializeGrid (TURBULENCE_INIT_PARAMETERS_DECL);

#endif
