#ifndef __macros_and_parameters_h_
#define __macros_and_parameters_h_
#include "string.h"

#include <cassert>
#include <cstdint>

/***********************************************************************
/  
/ MACRO DEFINITIONS AND PARAMETERS
/
************************************************************************/
#ifdef USE_PYTHON
#ifndef ENZO_PYTHON_IMPORTED
#define PY_ARRAY_UNIQUE_SYMBOL enzo_ARRAY_API
#define NO_IMPORT_ARRAY
#include <Python.h>
#include "numpy/arrayobject.h"
#endif
#endif

#ifdef USE_MPI
#include "mpi.h"
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include "EnzoTypes.h"
#include "EnzoTraits.h"
#include "EnzoFormat.h"

using enzo::Coord;
using enzo::Real;
using PINT = enzo::ParticleID;
using FLOAT = enzo::Coord;

/* Modifiable Parameters */

#define MAX_NUMBER_OF_TASKS 16384

#define MAX_NUMBER_OF_NODES 1024

#define MAX_TASKS_PER_NODE __max_cpu_per_node

#define MAX_NUMBER_OF_BARYON_FIELDS __max_baryons /* must be at least 6 */

#define MAX_NUMBER_OF_SUBGRIDS __max_subgrids

#define MAX_DEPTH_OF_HIERARCHY 50

#define MAX_LINE_LENGTH 512

#define MAX_NAME_LENGTH 512

#define MAX_GRID_TAG_SIZE 16
#define MAX_TASK_TAG_SIZE 16
#define MAX_GROUP_TAG_SIZE 16
#define MAX_CYCLE_TAG_SIZE 16
#define GRID_TAG_FORMAT "4.4"
#define TASK_TAG_FORMAT "4.4"
#define GROUP_TAG_FORMAT "8.8"
#define CYCLE_TAG_FORMAT "4.4"
#define MAX_COUNTERS 40

#define MEMORY_POOL_SIZE __memory_pool_size

#define MAX_NUMBER_OF_OUTPUT_REDSHIFTS 500

#define GRAVITY_BUFFER_SIZE 3

#define MAX_FLAGGING_METHODS 9

#define MAX_STATIC_REGIONS 1000

#define MAX_REFINE_REGIONS 8000

#ifdef WINDS
#define MAX_NUMBER_OF_PARTICLE_ATTRIBUTES 7
#else
#define MAX_NUMBER_OF_PARTICLE_ATTRIBUTES 4
#endif

#define MAX_TIME_ACTIONS 10

#define MAX_CUBE_DUMPS 50

#define MAX_MOVIE_FIELDS 6

#define MAX_POTENTIAL_ITERATIONS 80

#define MAX_ENERGY_BINS 10

#define MAX_ACTIVE_PARTICLE_TYPES 30

#define MAX_CROSS_SECTIONS 4

#define MAX_COMPUTE_TIMERS 5

#define ROOT_PROCESSOR 0

#define VERSION 4.0 /* current version number (3.0 skipped for abandoned 2013 branch) */

#define NUMBER_ENZO_PARTICLE_TYPES 3 /* Dark Matter, Stars, Active Particles */

/* Unmodifiable Parameters */

#define MAX_DIMENSION 3 /* must be 3! */

#include "message.h"

/* We have two possibilities for throwing an exception.
   You can throw ENZO_FAIL (plain string literal) or ENZO_VFAIL (std::format /
   {fmt} format string and arguments); both expand to a throw statement ending
   in a semicolon (or raise(SIGABRT) under CONFIG_THROW_ABORT). */
#ifdef CONFIG_THROW_ABORT
#define ENZO_FAIL(A) raise(SIGABRT);
#define ENZO_VFAIL(A, ...) raise(SIGABRT);
#else
#define ENZO_FAIL(A) throw(EnzoFatalException(A, __FILE__, __LINE__));
#define ENZO_VFAIL(fmt, ...) \
  throw(EnzoFatalException(enzo::format_error_msg(fmt, ##__VA_ARGS__), __FILE__, __LINE__));
#endif

/* Fortran name generator (cpp blues) */

#if defined(SUN_OLD)
#define FORTRAN_NAME(NAME) NAME /**/ _
#endif

#if defined(IRIS4) || defined(CONVEX) || defined(COMPAQ) || defined(SUN) || defined(LINUX) || \
    defined(IA64) || defined(CRAYX1) || defined(XT3)
#define FORTRAN_NAME(NAME) NAME##_
#endif

#if defined(SPP) || defined(SP2) || defined(BGL)
#define FORTRAN_NAME(NAME) NAME
#endif

/* Standard definitions (well, fairly standard) */

#ifndef NULL
#define NULL 0
#endif

#ifdef FAIL
#undef FAIL
#endif
#define FAIL 0
#define SUCCESS 1

#ifndef FALSE
#define FALSE 0
#define TRUE 1
#endif

/* Not-so standard definitions */
#ifndef HDF_FAIL
#define HDF_FAIL -1
#endif

#define FLOAT_UNDEFINED -99999.0
#define INT_UNDEFINED -99999

/* Macro definitions (things C should have) */

#ifndef PI
#define PI 3.14159265358979323846
#endif

inline constexpr std::size_t enzo_ceil_pow2(std::size_t n) noexcept {
  std::size_t p = 1;
  while (p < n && (p << 1) > p) {
    p <<= 1;
  }
  return p;
}
static_assert(enzo_ceil_pow2(0) == 1);
static_assert(enzo_ceil_pow2(1) == 1);
static_assert(enzo_ceil_pow2(2) == 2);
static_assert(enzo_ceil_pow2(3) == 4);
static_assert(enzo_ceil_pow2(5) == 8);
static_assert(enzo_ceil_pow2(16) == 16);
static_assert(enzo_ceil_pow2(std::size_t{1} << (sizeof(std::size_t) * 8 - 1)) ==
              (std::size_t{1} << (sizeof(std::size_t) * 8 - 1)));
#define ceil_log2(size) enzo_ceil_pow2(static_cast<std::size_t>((size) > 1 ? (size) : 1))

/* Macros for grid indices (with and without ghost zones, and
   vertex-centered data) */

#define GRIDINDEX(A, B, C)                                                                         \
  ((((C) + GridStartIndex[2]) * GridDimension[1] + ((B) + GridStartIndex[1])) * GridDimension[0] + \
   GridStartIndex[0] + (A))
#define GRIDINDEX_NOGHOST(A, B, C) (((C) * GridDimension[1] + (B)) * GridDimension[0] + (A))
#define VCGRIDINDEX(A, B, C)                                 \
  (((C) * (GridEndIndex[1] - GridStartIndex[1] + 2) + (B)) * \
       (GridEndIndex[0] - GridStartIndex[0] + 2) +           \
   (A))

/* Definitions for FastFourierTransform and related routines */

#define FFT_FORWARD +1
#define FFT_INVERSE -1
#define REAL_TO_COMPLEX 0
#define COMPLEX_TO_COMPLEX 1

/* Definitions for grid::RestoreEnergyConsistency */

#define ENTIRE_REGION 0
#define ONLY_BOUNDARY 1

/* Definitions for grid::ZeroSolutionUnderSubgrid */

#define ZERO_ALL_FIELDS 0
#define ZERO_UNDER_SUBGRID_FIELD 1

/* Definitions for grid::CommunicationSend/ReceiveRegion and 
   grid::DepositPositions */
//If MAX_EXTRA_OUTPUTS neesd to be changed, change statements in ReadParameterFile and WriteParameterFile.
#define MAX_EXTRA_OUTPUTS 10

#define BARYONS_ELECTRIC -13
#define BARYONS_MAGNETIC -12
#define JUST_BARYONS -11
#define MAGNETIC_FIELD -10
#define ELECTRIC_FIELD -9
#define nBfields 3

#define INTERPOLATED_FIELDS -8
#define PARTICLE_MASS_FLAGGING_FIELD -7
#define MASS_FLAGGING_FIELD -6
#define ACCELERATION_FIELDS -5
#define POTENTIAL_FIELD -4
#define GRAVITATING_MASS_FIELD -3
#define GRAVITATING_MASS_FIELD_PARTICLES -2
#define ALL_FIELDS -1

#define NEW_AND_OLD 0
#define NEW_ONLY 1
#define OLD_ONLY 2

/* Definitions for grid::ComputeAccelerationField */

#define PARTICLES 0
#define GRIDS 1
#define ZEUS_GRIDS 2

#define DIFFERENCE_TYPE_STAGGERED 0
#define DIFFERENCE_TYPE_NORMAL 1

/* Definitions for CommunicationTranspose */

#define NORMAL_ORDER 0
#define TRANSPOSE_FORWARD 1
#define TRANSPOSE_REVERSE 2

/* Definitions for CommunicationTransferParticles */

#define COPY_IN 0
#define COPY_OUT 1

/* Definitions for CommunicationCollectParticles */

#define SUBGRIDS_LOCAL 0
#define SUBGRIDS_GLOBAL 1
#define SIBLINGS_ONLY 2
#define ALLGRIDS 3

/* Definitions for CommunicationDirection */

#define COMMUNICATION_SEND_RECEIVE 0
#define COMMUNICATION_POST_RECEIVE 1
#define COMMUNICATION_SEND 2
#define COMMUNICATION_RECEIVE 3

/* MPI Tags (sequential, single source of truth; implicit int conversion) */

namespace enzo::mpi::Tag {
enum : int {
  kTranspose = 10,
  kSendRegion,
  kFlux,
  kPhoton,
  kPhotonGroup,
  kSendStar,
  kSendPmFlag,
  kSendPart,
  kSendMarker,
  kSendActiveParticle,
  kCoalescedHalo,
  kPotentialFace,
  kDepositParticleMass,
  kPrepareGmf1,
  kPrepareGmf2aBaryon,
  kPrepareGmf2aSibling,
  kPrepareGmf2b,
  kCopyOverlappingMass,
  kCopyZonesFromOldGrids,
  kParticleRebinNbx,
  kParticleLoadBalanceNbx,
  kShareStarsNbx,
  kStarAccrOverflowNbx,
  kShareActiveParticlesNbx,
  kDepositPmFlagNbx,
  kSphereRadialQueryNbx,
  kSphereRadialReplyNbx,
  kSphereSinkClaimNbx,
  kSphereSinkReplyNbx,
  kSphereSourceNbx,
  kStarMergeHaloNbx,
  kStarMergeChainNbx,
  kLwLetRequestNbx,
  kLwLetReplyNbx,
  kFldEmissivityNbx,
  kActiveParticleMergeHaloNbx,
  kActiveParticleMergeMigrateNbx,
  kActiveParticleAccrQueryNbx,
  kActiveParticleAccrReplyNbx,
  kEnzoVectorAll,
  kEnzoVectorComponent,
  // Multi-field base tag (kSendPartFieldBase + field); must remain last.
  kSendPartFieldBase,
};
}  // namespace enzo::mpi::Tag

#define MPI_TRANSPOSE_TAG enzo::mpi::Tag::kTranspose
#define MPI_SENDREGION_TAG enzo::mpi::Tag::kSendRegion
#define MPI_FLUX_TAG enzo::mpi::Tag::kFlux
#define MPI_PHOTON_TAG enzo::mpi::Tag::kPhoton
#define MPI_PHOTONGROUP_TAG enzo::mpi::Tag::kPhotonGroup
#define MPI_SENDSTAR_TAG enzo::mpi::Tag::kSendStar
#define MPI_SENDPMFLAG_TAG enzo::mpi::Tag::kSendPmFlag
#define MPI_SENDPART_TAG enzo::mpi::Tag::kSendPart
#define MPI_SENDMARKER_TAG enzo::mpi::Tag::kSendMarker
#define MPI_SENDAP_TAG enzo::mpi::Tag::kSendActiveParticle
#define MPI_SENDPARTFIELD_TAG enzo::mpi::Tag::kSendPartFieldBase

/* Definitions for CommunicationBufferedSend. */

#define BUFFER_IN_PLACE -1

/* Particle types (note: gas is a conceptual type) */

#define NUM_PARTICLE_TYPES 11

#define PARTICLE_TYPE_RESET -1
#define PARTICLE_TYPE_GAS 0
#define PARTICLE_TYPE_DARK_MATTER 1
#define PARTICLE_TYPE_STAR 2
#define PARTICLE_TYPE_TRACER 3
#define PARTICLE_TYPE_MUST_REFINE 4
#define PARTICLE_TYPE_SINGLE_STAR 5
#define PARTICLE_TYPE_BLACK_HOLE 6
#define PARTICLE_TYPE_CLUSTER 7
#define PARTICLE_TYPE_MBH 8
#define PARTICLE_TYPE_COLOR_STAR 9
#define PARTICLE_TYPE_SIMPLE_SOURCE 10
#define PARTICLE_TYPE_RAD 11

#define CHILDRENPERPARENT 12

/* Splitting particles more than 4 times can induce numerical
   artifacts */

#define MAX_SPLIT_ITERATIONS 4

/* Ways to deposit particles from a subgrid. */

#define CIC_DEPOSIT 0
#define CIC_DEPOSIT_SMALL 1
#define NGP_DEPOSIT 2

/* Star particle handling */

#define NORMAL_STAR 0
#define UNIGRID_STAR 1
#define KRAVTSOV_STAR 2
#define POP3_STAR 3
#define SINK_PARTICLE 4
#define STAR_CLUSTER 5
#define INSTANT_STAR 7
#define SPRINGEL_HERNQUIST_STAR 8
#define MBH_PARTICLE 9
#define COLORED_POP3_STAR 10
#define H2REG_STAR 11
#define SINGLE_SUPERNOVA 12
#define DISTR_FEEDBACK 13
#define MOM_STAR 14

#define STARMAKE_METHOD(A) (StarParticleCreation >> (A) & 1)
#define STARFEED_METHOD(A) (StarParticleFeedback >> (A) & 1)

/* Feedback modes */

#define TO_DELETE -99999  // TO_DELETE is for "type", not for "FeedbackFlag"
#define NO_FEEDBACK 0
#define ACCRETION 1
#define SUPERNOVA 2
#define CONT_SUPERNOVA 3
#define FORMATION 4
#define STROEMGREN 5
#define DEATH 6
#define MBH_THERMAL 7
#define MBH_JETS 8
#define COLOR_FIELD 9

/* Sink particle accretion modes */

#define LOCAL_ACCRETION 0  // accrete a fraction of the mass in the cell
#define BONDI_ACCRETION 1
#define RADIAL_ACCRETION 2  // accrete based on a radial profile of dM/dt

/* Correcting Bondi accretion rate */

#define BONDI_ACCRETION_CORRECT_ANALYTIC -1   // by using R^-1.5 profile
#define BONDI_ACCRETION_CORRECT_NUMERICAL -2  // by stepping outwards

/* Type of metal cooling */

#define JHW_METAL_COOLING 1
#define CEN_METAL_COOLING 2
#define CLOUDY_METAL_COOLING 3

/* Definitions for grid::ComputeHeat, grid::ComputeConductionTimeStep, and grid::ConductHeat */

#define ELT(a, b, c) ((a) + GridDimension[0] * ((b) + GridDimension[1] * (c)))

/* Streaming format parameters */

#define ALL_PARTICLES 1
#define NON_DM_PARTICLES 2
#define NON_DM_PARTICLES_MERGED_LEVEL 3
#define NON_DM_PARTICLES_MERGED_ALL 4
#define TEMPERATURE_FIELD 1000

/* Maximum number of leafs per parent in radiation source tree. */

#define MAX_LEAF 2

/* Maximum number of stochastic foring modes. */
#define MAX_FORCING_MODES 255

/* Number of entries in the Pop III IMF lookup table */

#define IMF_TABLE_ENTRIES 1000

#ifdef USE_MPI
#else /* USE_MPI */
//#undef MEM_TRACE
#undef MPI_TRACE
#endif

//#ifndef OLD_HDF5 /* prior to HDF5-1.6.5 */
//#define hssize_t hsize_t
//#endif

#ifdef TIME_MESSAGING
#define PROCS_PER_NODE 8
#define TIME_MSG(A)                                                   \
  time(&rawtime);                                                     \
  timeinfo = localtime(&rawtime);                                     \
  if (MyProcessorNumber % (NumberOfProcessors / PROCS_PER_NODE) == 0) \
    enzo::print("{} :: P{} :: {}", A, MyProcessorNumber, asctime(timeinfo));
#else
#define TIME_MSG(A) ;
#endif

/* Timing macros for load balancing.
   Prefer omp_get_wtime() whenever OpenMP is enabled so worker threads never invoke
   MPI_Wtime() under MPI_THREAD_FUNNELED. */
#if defined(_OPENMP)
#include <omp.h>
#define START_GRID_TIMER [[maybe_unused]] double _omp_time = omp_get_wtime()
#define END_GRID_TIMER(A) this->ObservedCost[A] += omp_get_wtime() - _omp_time
#define START_LOAD_TIMER [[maybe_unused]] double _omp_time = omp_get_wtime()
#define END_LOAD_TIMER(A, B) (A)->AddToCost((B), omp_get_wtime() - _omp_time)
#elif defined(USE_MPI)
#define START_GRID_TIMER [[maybe_unused]] double _mpi_time = MPI_Wtime()
#define END_GRID_TIMER(A) this->ObservedCost[A] += MPI_Wtime() - _mpi_time
#define START_LOAD_TIMER [[maybe_unused]] double _mpi_time = MPI_Wtime()
#define END_LOAD_TIMER(A, B) (A)->AddToCost((B), MPI_Wtime() - _mpi_time)
#else
#define START_GRID_TIMER ((void)0)
#define END_GRID_TIMER(A) ((void)0)
#define START_LOAD_TIMER ((void)0)
#define END_LOAD_TIMER(A, B) ((void)0)
#endif

#ifdef __cplusplus
// Canonical shared prototypes for core Enzo unit/cosmology/field lookups.
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyGetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits,
                      Real *TimeUnits, Real *VelocityUnits, FLOAT Time);
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
int FindField(int field, int farray[], int numfields);
#endif

#endif
