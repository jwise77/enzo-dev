/***********************************************************************
/
/  READ ALL THE DATA (DATA & RESTART DUMP)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/              January, 2006
/  modified2:  Robert Harkness
/              April, 2006
/              I/O performance on input
/  modified3:  Robert Harkness
/              January, 2007
/              Read group file in-core
/  modified4:  Robert Harkness
/              April 2008
/  modified5:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

// This function reads in the data hierarchy (TopGrid), the External
//   Boundary (Exterior), the TopGridData, and the global_data.

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <algorithm>
#include <cstdint>
#include <vector>
#include "h5utilities.h"
#include "mpi/EnzoMpi.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "LevelAdjacencyCache.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "DumpPathHelpers.h"
#include "RepartitionRootGrids.h"
#include "CommunicationUtilities.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankParticleStore.h"
#include "star/IndividualStarParams.h"
void my_exit(int status);
#ifdef TRANSFER
int RadiativeTransferReadParameters(FILE *fptr);
#endif

// HDF5 function prototypes

/* function prototypes */

namespace enzo::io {
void BeginGroupReadH5Cache() noexcept;
void EndGroupReadH5Cache() noexcept;
}  // namespace enzo::io

int Group_ReadDataHierarchy(FILE *fptr, hid_t Hfile_id, HierarchyEntry *TopGrid,
                            TopGridData &MetaData, int GridID, HierarchyEntry *ParentGrid,
                            hid_t file_id, int NumberOfRootGrids, int *RootGridProcessors,
                            bool ReadParticlesOnly = false, FILE *log_fptr = NULL,
                            int InitialLBNumGrids = 0, const int *InitialLBProcessors = NULL);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int ReadStarParticleData(FILE *fptr, hid_t Hfile_id, FILE *log_fptr);
int ReadRadiationData(FILE *fptr);
int AssignGridToTaskMap(std::int64_t *GridIndex, std::int64_t *Mem, int Ngrids);
int InitialLoadBalanceHierarchy(FILE *fptr, hid_t Hfile_id, int &NumberOfGridsOut,
                                int *&GridProcessorsOut);
int InitialLoadBalanceRootGrids(FILE *fptr, hid_t Hfile_id, int &NumberOfRootGrids,
                                int *&RootProcessors);
int mt_read(char *fname);

extern char RadiationSuffix[];
extern char HierarchySuffix[];
extern char hdfsuffix[];
extern char TaskMapSuffix[];
extern char MemoryMapSuffix[];
extern char ForcingSuffix[];  // WS
extern char MTSuffix[];
extern char CPUSuffix[];

#define IO_LOG

// the following HDF5 helper routines are defined in
// Grid_ReadHierarchyInformationHDF5.C
int HDF5_ReadAttribute(hid_t group_id, const char *AttributeName, int &Attribute, FILE *log_fptr);
int HDF5_ReadDataset(hid_t group_id, const char *DatasetName, int Dataset[], FILE *log_fptr);

namespace {

// RAII owner for an optional in-memory .hierarchy buffer and its FILE* stream.
// Closes fptr before destroying mem_buf so early returns or throws never dangle.
struct HierarchyReadStream {
  std::vector<char> mem_buf;
  FILE *fptr = nullptr;

  HierarchyReadStream() = default;
  ~HierarchyReadStream() noexcept { close(); }
  HierarchyReadStream(const HierarchyReadStream &) = delete;
  HierarchyReadStream &operator=(const HierarchyReadStream &) = delete;

  void close() noexcept {
    if (fptr != nullptr) {
      fclose(fptr);
      fptr = nullptr;
    }
    mem_buf.clear();
  }
};

// Opens the ASCII .hierarchy file via rank-0 read, chunked MPI_Bcast, and POSIX
// fmemopen when multi-rank memory headroom allows (<= 2 GiB per node), avoiding
// P-rank parallel filesystem metadata storms. Open failures broadcast a negative
// sentinel so all ranks fail symmetrically rather than blocking in MPI_Bcast.
void OpenHierarchyReadStream(const char *hierarchyname, HierarchyReadStream &out) {
#if defined(USE_MPI) && \
    (defined(__linux__) || (defined(_POSIX_C_SOURCE) && _POSIX_C_SOURCE >= 200809L))
  if (NumberOfProcessors > 1) {
    constexpr std::uint64_t kMaxNodeHierBytes = 2ULL << 30;
    const int node_sz = std::max(1, enzo::mpi::Topology::ensure_initialized().node_size());
    std::int64_t wire_size = 0;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      FILE *raw_f = fopen(hierarchyname, "rb");
      if (raw_f == nullptr) {
        wire_size = -1;
      } else {
        struct stat st{};
        if (fstat(fileno(raw_f), &st) == 0 && st.st_size > 0) {
          const std::uint64_t fsz = static_cast<std::uint64_t>(st.st_size);
          if (fsz <= kMaxNodeHierBytes / static_cast<std::uint64_t>(node_sz)) {
            out.mem_buf.resize(static_cast<std::size_t>(fsz));
            const std::size_t nread = fread(out.mem_buf.data(), 1, out.mem_buf.size(), raw_f);
            if (nread == out.mem_buf.size()) {
              wire_size = static_cast<std::int64_t>(fsz);
            } else {
              out.mem_buf.clear();
            }
          }
        }
        fclose(raw_f);
      }
    }
    MPI_Bcast(&wire_size, 1, MPI_INT64_T, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (wire_size < 0) {
      ENZO_VFAIL("Error opening hierarchy file {}.\n", hierarchyname);
    }
    // Broadcast byte payload and verify fmemopen succeeded on every rank before returning.
    if (wire_size > 0) {
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        out.mem_buf.resize(static_cast<std::size_t>(wire_size));
      }
      if (enzo::mpi::bcast_large(out.mem_buf.data(), out.mem_buf.size(), MPI_BYTE, ROOT_PROCESSOR,
                                 MPI_COMM_WORLD) != MPI_SUCCESS) {
        ENZO_VFAIL("Error broadcasting hierarchy file {}.\n", hierarchyname);
      }
      out.fptr = fmemopen(out.mem_buf.data(), out.mem_buf.size(), "r");
      int local_ok = (out.fptr != nullptr) ? 1 : 0;
      int all_ok = local_ok;
      MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      if (all_ok != 0) {
        return;
      }
      out.close();
    }
  }
#endif
  out.fptr = fopen(hierarchyname, "r");
  if (out.fptr == nullptr) {
    ENZO_VFAIL("Error opening hierarchy file {}.\n", hierarchyname);
  }
}

}  // namespace

// Purpose: Read a simulation data dump or checkpoint restart, populating the
//   parameter metadata, external boundaries, grid hierarchy, field/particle
//   datasets, optional rank-local stores, star data, and radiation tables.
//
// Inputs/outputs:
//   name              - parameter-file path prefix (without .hierarchy/.cpu*).
//   TopGrid           - root HierarchyEntry populated with reconstructed grids.
//   MetaData          - TopGridData populated in code/simulation units.
//   Exterior          - ExternalBoundary populated from saved boundary file.
//   Initialdt         - optional output initial timestep (code time units).
//   ReadParticlesOnly - when true, skips loading baryon field arrays.
//   Returns SUCCESS or FAIL (calls my_exit on fatal boundary/HDF5 open errors).
//
// Algorithm steps:
//   Step 1: Parse parameter/RT files and optional driven-flow forcing/RNG state.
//   Step 2: Build .cpuXXXX path, read external boundaries, load optional TASKMAP.
//   Step 3: Open HDF5/ASCII hierarchy, read LevelLookupTable, load balance ranks.
//   Step 4: Read hierarchy with H5 cache/deferred reads; load rank stores & repartition.
//   Step 5: Restore checkpoint Metadata, close files, read star/radiation tables.
//
// Residency/MPI: Collective across MPI_COMM_WORLD with CommunicationBarrier
//   sync points; host-only I/O. One-shot restart flags (AddParticleAttributes,
//   ResetLoadBalancing) are cleared to FALSE after loading.
int Group_ReadAllData(char *name, HierarchyEntry *TopGrid, TopGridData &MetaData,
                      ExternalBoundary *Exterior, Real *Initialdt, bool ReadParticlesOnly)

{
  /* declarations */

  char hierarchyname[MAX_LINE_LENGTH], radiationname[MAX_LINE_LENGTH];
  char mtname[MAX_LINE_LENGTH], forcingname[MAX_LINE_LENGTH];
  char HDF5hierarchyname[MAX_LINE_LENGTH * 2];
  // Code shrapnel. See comments below. --Rick
  //  char taskmapname[MAX_LINE_LENGTH];
  char memorymapname[MAX_LINE_LENGTH];
  char groupfilename[MAX_LINE_LENGTH];

  FILE *log_fptr = NULL;
  FILE *fptr = NULL;

  hid_t file_id = -1, Hfile_id = -1;

  herr_t h5_status;
  herr_t h5_error = -1;

  int GridID = 1;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  // store the original parameter file name, in case we need it later
  enzo::copy_str(PrevParameterFileName, name);

  char pid[MAX_TASK_TAG_SIZE];

  CommunicationBarrier();
  InvalidateCachedSublingLists();

  // Step 1: Parse TopGrid/RT parameters and optional forcing spectrum/RNG state.

  if ((fptr = fopen(name, "r")) == NULL) {
    ENZO_VFAIL("Error opening input file {}.\n", name)
  }
  if (ReadParameterFile(fptr, MetaData, Initialdt) == FAIL) {
    ENZO_FAIL("Error in ReadParameterFile.");
  }
#ifdef TRANSFER
  rewind(fptr);
  if (RadiativeTransferReadParameters(fptr) == FAIL) {
    fclose(fptr);
    ENZO_FAIL("Error in RadiativeTransferReadParameters.");
  }
#endif

  /* Close main file. */

  fclose(fptr);

  /* WS: Read random forcing data */
  if (DrivenFlowProfile) {
    enzo::copy_str(forcingname, name);
    enzo::append_str(forcingname, ForcingSuffix);
    if (debug)
      enzo::print("Group_ReadAllData: reading file {}.\n", forcingname);
    if (Forcing.ReadSpectrum(forcingname) == FAIL) {
      enzo::print(stderr, "Error in ReadSpectrum.\n");
      return FAIL;
    }

    /* Load state of RNG */
    enzo::copy_str(mtname, name);
    enzo::append_str(mtname, MTSuffix);
    if (debug)
      enzo::print("Group_ReadAllData: reading file {}.\n", mtname);
    if (mt_read(mtname) == FAIL) {
      enzo::print(stderr, "Error in mt_read.\n");
      return FAIL;
    }
  }

  /* Set the number of particle attributes, if left unset. */
  enzo::star::EnsureParticleAttributeCountForStarMethods(/*set_default_when_unset=*/true,
                                                         &AddParticleAttributes);

  // name is something like /dsgpfs/harkness/NewL7/Dumps/DD0156/DD0156
  // open the hdf file on this processor /dsgpfs/harkness/NewL7/Dumps/DD0156/DD0156.cpu0000, etc.
  // the task map should respect this, otherwise the map is scrambled on input

  // get the task number

#ifdef USE_MPI
  int mpi_rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
#endif

  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  enzo::copy_str(groupfilename, name);
  enzo::append_str(groupfilename, CPUSuffix);
  enzo::append_str(groupfilename, pid);

  // Step 2: Build per-rank .cpuXXXX path and read external boundary conditions.
  if (!enzo::io::HasSavedDatasetBoundaryFile(MetaData)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Error reading dataset '{}': {}\n", name,
                  enzo::io::SavedDatasetRequiredMessage());
    }
    my_exit(EXIT_FAILURE);
  }
  int BRerr = 0;
  if ((fptr = fopen(MetaData.BoundaryConditionName, "r")) == NULL) {
    enzo::print(stderr, "Error opening boundary condition file: {}\n",
                MetaData.BoundaryConditionName);
    my_exit(EXIT_FAILURE);
  }

  /* Try to read external boundaries. If they don't fit grid data we'll set them later below.
     If this doesn't work, do a hard quit using my_exit() */
  if (LoadGridDataAtStart) {
    if (Exterior->ReadExternalBoundary(fptr) == FAIL) {
      enzo::print(stderr, "Error in ReadExternalBoundary ({}).\n", MetaData.BoundaryConditionName);
      my_exit(EXIT_FAILURE);
    }
  } else {
    if (Exterior->ReadExternalBoundary(fptr, TRUE, FALSE) == FAIL) {
      enzo::print(stderr, "Error in ReadExternalBoundary ({}).\n", MetaData.BoundaryConditionName);
      my_exit(EXIT_FAILURE);
    }
  }

  enzo::append_str(MetaData.BoundaryConditionName, MAX_LINE_LENGTH, hdfsuffix);
  if (fptr != NULL)
    fclose(fptr);

  /* Create the memory map name */

  enzo::copy_str(memorymapname, name);
  enzo::append_str(memorymapname, MemoryMapSuffix);
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  /* Read the memory map */

  CommunicationBarrier();

  // fprintf(stderr, "All at sync point - read MemoryMap and assign Grid->Task\n");

#ifdef TASKMAP
  if ((mptr = fopen(memorymapname, "r")) == NULL) {
    ENZO_VFAIL("Error opening MemoryMap file {}.\n", memorymapname)
  }

  std::int64_t GridIndex[MAX_NUMBER_OF_TASKS], OldPN, Mem[MAX_NUMBER_OF_TASKS];
  int i, ntask;
  i = 0;

  while (fscanf(mptr, "Grid %8lld  PN %8lld  Memory %16lld\n", &GridIndex[i], &OldPN, &Mem[i]) !=
         EOF) {
    i++;
  }
  ntask = i;

  if (AssignGridToTaskMap(GridIndex, Mem, ntask) == FAIL) {
    ENZO_FAIL("Error in AssignGridToTaskMap.");
  }

  fclose(mptr);
#endif

  // Step 3: Build hierarchy path, read LevelLookupTable, and load balance ranks.

  enzo::copy_str(hierarchyname, name);
  enzo::append_str(hierarchyname, HierarchySuffix);

  //  if (HierarchyFileInputFormat == 0) {
  if (HierarchyFileInputFormat % 2 == 0) {
    enzo::format_to_buf(HDF5hierarchyname, sizeof(HDF5hierarchyname), "{}.hdf5", hierarchyname);

    if (io_log) {
      char logname[MAX_LINE_LENGTH * 2 + 32];
      enzo::format_to_buf(logname, sizeof(logname), "{}.in_log", HDF5hierarchyname);

      log_fptr = fopen(logname, "w");
    }

    Hfile_id = H5Fopen(HDF5hierarchyname, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (Hfile_id == h5_error)
      ENZO_VFAIL("Error opening HDF5 hierarchy file: {}", HDF5hierarchyname)

    // read TotalNumberOfGrids attribute
    HDF5_ReadAttribute(Hfile_id, "TotalNumberOfGrids", TotalNumberOfGrids, log_fptr);

    // read LevelLookupTable
    LevelLookupTable = new int[TotalNumberOfGrids];
    HDF5_ReadDataset(Hfile_id, "LevelLookupTable", LevelLookupTable, log_fptr);
  }

  HierarchyReadStream hier_stream;
  if (HierarchyFileInputFormat == 1) {
    OpenHierarchyReadStream(hierarchyname, hier_stream);
    fptr = hier_stream.fptr;
  }

  if (ResetLoadBalancing && LoadBalancing == 0)
    LoadBalancing = 1;

  int InitialLBNumGrids = 0;
  int *InitialLBProcessors = NULL;
  InitialLoadBalanceHierarchy(fptr, Hfile_id, InitialLBNumGrids, InitialLBProcessors);

  int *RootGridProcessors = NULL, NumberOfRootGrids = 1;
  if (InitialLBProcessors == NULL) {
    InitialLoadBalanceRootGrids(fptr, Hfile_id, NumberOfRootGrids, RootGridProcessors);
  }

  // Step 4: Open optional single group file and read the data hierarchy.

  if (LoadGridDataAtStart) {
    // open of HDF5 file here with incore properties

    CommunicationBarrier();

#ifdef SINGLE_HDF5_OPEN_ON_INPUT

    enzo::print(stderr, "OPEN {} on processor {}\n", groupfilename, MyProcessorNumber);

#ifdef USE_HDF5_INPUT_BUFFERING
    memory_increment = 1024 * 1024;
    dump_flag = 0;

    file_acc_template = H5Pcreate(H5P_FILE_ACCESS);
    if (file_acc_template == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    h5_status = H5Pset_fapl_core(file_acc_template, memory_increment, dump_flag);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    file_id = H5Fopen(groupfilename, H5F_ACC_RDWR, file_acc_template);
    if (file_id == h5_error) {
      my_exit(EXIT_FAILURE);
    }
#else
    file_id = H5Fopen(groupfilename, H5F_ACC_RDWR, H5P_DEFAULT);
    if (file_id == h5_error) {
      my_exit(EXIT_FAILURE);
    }

#endif

#else

    if (debug && HierarchyFileInputFormat == 1)
      enzo::print(stdout, "OPEN data hierarchy {}\n", hierarchyname);
    if (debug && HierarchyFileInputFormat % 2 == 0)
      enzo::print(stdout, "OPEN data hierarchy {}\n", HDF5hierarchyname);
    file_id = h5_error;

#endif /* SINGLE OPEN */
  }

  GridID = 1;
  enzo::io::ClearDiskRootGridMetadata();
  enzo::particles::RankParticleStore::instance().clear_grid_input_sources();
  extern void BeginDeferredGroupReads() noexcept;
  extern int FlushDeferredGroupReads();
  struct ScopedH5CacheGuard {
    ScopedH5CacheGuard() noexcept {
      enzo::io::BeginGroupReadH5Cache();
      BeginDeferredGroupReads();
    }
    ~ScopedH5CacheGuard() noexcept { enzo::io::EndGroupReadH5Cache(); }
  } h5_cache_guard;
  // Keep HDF5 handles cached and batch deferred reads until FlushDeferredGroupReads.
  if (Group_ReadDataHierarchy(fptr, Hfile_id, TopGrid, MetaData, GridID, NULL, file_id,
                              NumberOfRootGrids, RootGridProcessors, ReadParticlesOnly, log_fptr,
                              InitialLBNumGrids, InitialLBProcessors) == FAIL) {
    FlushDeferredGroupReads();
    enzo::io::ClearDiskRootGridMetadata();
    delete[] InitialLBProcessors;
    delete[] RootGridProcessors;
    enzo::print(stderr, "Error in Group_ReadDataHierarchy ({}).\n", hierarchyname);
    return FAIL;
  }
  if (FlushDeferredGroupReads() == FAIL) {
    enzo::io::ClearDiskRootGridMetadata();
    delete[] InitialLBProcessors;
    delete[] RootGridProcessors;
    enzo::print(stderr, "Error in FlushDeferredGroupReads ({}).\n", hierarchyname);
    return FAIL;
  }
  enzo::io::EndGroupReadH5Cache();
  // Optionally redistribute 3D root grids using disk metadata collected above.
  if (RepartitionRootGridsOnRestart == TRUE && LoadGridDataAtStart && !RandomForcing &&
      !MCTracerParams.Enabled && !ReadParticlesOnly && MetaData.TopGridRank == 3) {
    if (enzo::io::RepartitionRootGridsFromDiskMetadata(TopGrid, MetaData, Exterior) == FAIL) {
      delete[] InitialLBProcessors;
      delete[] RootGridProcessors;
      ENZO_FAIL("Error in RepartitionRootGridsFromDiskMetadata.\n");
    }
  }
  // Load optional rank-local particle and Monte Carlo tracer HDF5 stores.
  if (LoadGridDataAtStart) {
    if (enzo::particles::RankParticleStore::instance().read_rank_particles_hdf5_if_present(
            TopGrid, MetaData, name) == FAIL) {
      delete[] InitialLBProcessors;
      delete[] RootGridProcessors;
      ENZO_FAIL("Error reading /RankParticles in Group_ReadAllData.\n");
    }
    if (MCTracerParams.Enabled) {
      if (enzo::mctp::RankMCTracerStore::instance().read_rank_mctp_hdf5_if_present(
              TopGrid, MetaData) == FAIL) {
        delete[] InitialLBProcessors;
        delete[] RootGridProcessors;
        ENZO_FAIL("Error reading /RankMCTracers in Group_ReadAllData.\n");
      }
    }
  }

  //   printf("P%" ISYM ": out of Group_RDH\n", MyProcessorNumber);
  //   CommunicationBarrier();

  // Step 5: Restore checkpoint Metadata attributes and close group HDF5 handles.
  if (LoadGridDataAtStart) {
    if (CheckpointRestart == TRUE) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT

      file_id = H5Fopen(groupfilename, H5F_ACC_RDONLY, H5P_DEFAULT);
      if (file_id == h5_error)
        ENZO_VFAIL("Could not open {}", groupfilename)

#endif
      // Now we load our metadata back in
      hid_t metadata_group;
      H5E_BEGIN_TRY {
        metadata_group = H5Gopen(file_id, "Metadata");
      }
      H5E_END_TRY
      if (metadata_group != h5_error) {
        readAttribute(metadata_group, enzo::hdf5_mem_type<int>(), "LevelCycleCount",
                      LevelCycleCount, TRUE);
        if (CheckpointRestart == TRUE) {  // We only need these in a checkpoint
          FLOAT dtThisLevelCopy[MAX_DEPTH_OF_HIERARCHY];
          FLOAT dtThisLevelSoFarCopy[MAX_DEPTH_OF_HIERARCHY];
          readAttribute(metadata_group, enzo::hdf5_mem_type<Coord>(), "dtThisLevel",
                        dtThisLevelCopy, TRUE);
          readAttribute(metadata_group, enzo::hdf5_mem_type<Coord>(), "dtThisLevelSoFar",
                        dtThisLevelSoFarCopy, TRUE);
          for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
            dtThisLevel[level] = dtThisLevelCopy[level];
            dtThisLevelSoFar[level] = dtThisLevelSoFarCopy[level];
          }
          if (H5Aexists(metadata_group, "StepsSinceRebuildHierarchy") > 0) {
            readAttribute(metadata_group, enzo::hdf5_mem_type<int>(), "StepsSinceRebuildHierarchy",
                          StepsSinceRebuildHierarchy, TRUE);
          }
          readAttribute(metadata_group, enzo::hdf5_mem_type<Coord>(), "Time", &MetaData.Time, TRUE);
        }
      } else if (CheckpointRestart == TRUE) {
        ENZO_FAIL("Couldn't open Metadata!");
      }
      H5Gclose(metadata_group);

#ifndef SINGLE_HDF5_OPEN_ON_INPUT
      H5Fclose(file_id);
#endif
    }
#ifdef SINGLE_HDF5_OPEN_ON_INPUT

    h5_status = H5Fclose(file_id);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

#ifdef USE_HDF5_INPUT_BUFFERING

    h5_status = H5Pclose(file_acc_template);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

#endif

#endif /* SINGLE OPEN */
  }

  /* If there was trouble reading the boundary file attempt to sanely set them now. */
  /* We do this after all the grids have been read in case the number of baryon fields
     etc. was modified in that stage.
     This allows you to add extra fields etc. and then restart. Proceed with caution.

     Note by BWO, April 2019: This code is NEVER USED based on the usage of BRerr above
     (where it is initialized to 0 and then never modified).  I'm not removing this code
     since somebody may find it useful one day, but it should be used with care!
  */
  if (BRerr) {
    enzo::print(stderr, "Setting External Boundaries.\n");
    Real Dummy[MAX_DIMENSION];
    int dim;
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      Dummy[dim] = 0.0;
    enzo::print(stderr, "Because of trouble in reading the boundary we reset it now.\n");
    Exterior->Prepare(TopGrid->GridData);
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      Exterior->InitializeExternalBoundaryFace(dim, MetaData.LeftFaceBoundaryCondition[dim],
                                               MetaData.RightFaceBoundaryCondition[dim], Dummy,
                                               Dummy);
    TopGrid->GridData->SetExternalBoundaryValues(Exterior);
  }

  /* If gravitational potential field is being kept and doesn't exist, add it */

  if (WritePotential || ComputePotential) {
    if (Exterior->ReturnFieldNum(GravPotential) < 0) {
      Exterior->AddField(GravPotential);
    }
  }

  /* Read StarParticle data. */

  if (ReadStarParticleData(fptr, Hfile_id, log_fptr) == FAIL) {
    ENZO_FAIL("Error in ReadStarParticleData.");
  }

  /* Create radiation name and read radiation data. */

  if ((RadiationFieldType >= 10 && RadiationFieldType <= 11) ||
      (RadiationData.RadiationShield == TRUE && RadiationFieldType != 12)) {
    FILE *Radfptr;
    enzo::copy_str(radiationname, name);
    enzo::append_str(radiationname, RadiationSuffix);
    if ((Radfptr = fopen(radiationname, "r")) == NULL) {
      ENZO_VFAIL("Error opening radiation file {}.\n", name)
    }
    if (ReadRadiationData(Radfptr) == FAIL) {
      ENZO_FAIL("Error in ReadRadiationData.");
    }
    fclose(Radfptr);
  }

  //  if (HierarchyFileInputFormat == 0) {
  if (HierarchyFileInputFormat % 2 == 0) {
    h5_status = H5Fclose(Hfile_id);
    if (h5_status == h5_error)
      ENZO_FAIL("Error closing HDF5 hierarchy file.");

    delete[] LevelLookupTable;
  }

  if (HierarchyFileInputFormat == 1) {
    hier_stream.close();
    fptr = NULL;
  }

  /* If we added new particle attributes, unset flag so we don't carry
     this parameter to later data. */

  AddParticleAttributes = FALSE;

  /* If we're reseting load balancing (i.e. the host processors), turn
     off the reset flag because we've already done this and don't want
     it to propagate to later datadumps. */

  if (ResetLoadBalancing)

    ResetLoadBalancing = FALSE;

  delete[] InitialLBProcessors;
  delete[] RootGridProcessors;

  if (HierarchyFileInputFormat % 2 == 0 && io_log)
    fclose(log_fptr);

  return SUCCESS;
}
