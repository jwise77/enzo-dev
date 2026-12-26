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
#include <cstdint>
#include <vector>
#include "h5utilities.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "RepartitionRootGrids.h"
#include "CommunicationUtilities.h"
#include "particles/RankParticleStore.h"
void my_exit(int status);

// HDF5 function prototypes

/* function prototypes */

#ifdef NEW_GRID_IO
namespace enzo::io {
void BeginGroupReadH5Cache() noexcept;
void EndGroupReadH5Cache() noexcept;
}  // namespace enzo::io
#endif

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

  /* Read TopGrid data. */

  if ((fptr = fopen(name, "r")) == NULL) {
    ENZO_VFAIL("Error opening input file {}.\n", name)
  }
  if (ReadParameterFile(fptr, MetaData, Initialdt) == FAIL) {
    ENZO_FAIL("Error in ReadParameterFile.");
  }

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

  if (NumberOfParticleAttributes == INT_UNDEFINED || NumberOfParticleAttributes == 0) {
    if (StarParticleCreation || StarParticleFeedback) {
      NumberOfParticleAttributes = 3;
      if (StarMakerTypeIaSNe)
        NumberOfParticleAttributes++;
      AddParticleAttributes = TRUE;
    } else {
      NumberOfParticleAttributes = 0;
    }
  }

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

  /* Read Boundary condition info. */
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

  /* Create hierarchy name and grid base name. */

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

  std::vector<char> hierarchy_mem_buf;
  if (HierarchyFileInputFormat == 1) {
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      std::uint64_t hier_size = 0;
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        FILE *raw_f = fopen(hierarchyname, "rb");
        if (raw_f == NULL) {
          ENZO_VFAIL("Error opening hierarchy file {}.\n", hierarchyname)
        }
        if (fseek(raw_f, 0, SEEK_END) == 0) {
          const long fsz = ftell(raw_f);
          if (fsz > 0) {
            rewind(raw_f);
            hierarchy_mem_buf.resize(static_cast<std::size_t>(fsz));
            const std::size_t nread = fread(hierarchy_mem_buf.data(), 1, hierarchy_mem_buf.size(), raw_f);
            if (nread == hierarchy_mem_buf.size()) {
              hier_size = static_cast<std::uint64_t>(nread);
            } else {
              hierarchy_mem_buf.clear();
            }
          }
        }
        fclose(raw_f);
      }
      MPI_Bcast(&hier_size, 1, MPI_UINT64_T, ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (hier_size > 0) {
        if (MyProcessorNumber != ROOT_PROCESSOR) {
          hierarchy_mem_buf.resize(static_cast<std::size_t>(hier_size));
        }
        std::size_t off = 0;
        const std::size_t total_b = static_cast<std::size_t>(hier_size);
        constexpr std::size_t kChunk = 256u * 1024u * 1024u;
        while (off < total_b) {
          const int cnt = static_cast<int>(std::min(kChunk, total_b - off));
          MPI_Bcast(hierarchy_mem_buf.data() + off, cnt, MPI_CHAR, ROOT_PROCESSOR, MPI_COMM_WORLD);
          off += static_cast<std::size_t>(cnt);
        }
        fptr = fmemopen(hierarchy_mem_buf.data(), hierarchy_mem_buf.size(), "r");
      }
    }
#endif
    if (fptr == NULL) {
      if ((fptr = fopen(hierarchyname, "r")) == NULL) {
        ENZO_VFAIL("Error opening hierarchy file {}.\n", hierarchyname)
      }
    }
  }

  if (ResetLoadBalancing && LoadBalancing == 0)
    LoadBalancing = 1;

  const bool rp_on = enzo_omp::profile_enabled();
  const double tr_ilb0 = rp_on ? enzo_omp::profile_wtime() : 0.0;
  int InitialLBNumGrids = 0;
  int *InitialLBProcessors = NULL;
  InitialLoadBalanceHierarchy(fptr, Hfile_id, InitialLBNumGrids, InitialLBProcessors);

  int *RootGridProcessors = NULL, NumberOfRootGrids = 1;
  if (InitialLBProcessors == NULL) {
    InitialLoadBalanceRootGrids(fptr, Hfile_id, NumberOfRootGrids, RootGridProcessors);
  }
  const double tr_ilb = rp_on ? (enzo_omp::profile_wtime() - tr_ilb0) : 0.0;

  /* Read Data Hierarchy. */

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
#ifdef NEW_GRID_IO
  extern void BeginDeferredGroupReads() noexcept;
  extern int FlushDeferredGroupReads();
  struct ScopedH5CacheGuard {
    ScopedH5CacheGuard() noexcept {
      enzo::io::BeginGroupReadH5Cache();
      BeginDeferredGroupReads();
    }
    ~ScopedH5CacheGuard() noexcept {
      enzo::io::EndGroupReadH5Cache();
    }
  } h5_cache_guard;
#endif
  const double tr_rdh0 = rp_on ? enzo_omp::profile_wtime() : 0.0;
  if (Group_ReadDataHierarchy(fptr, Hfile_id, TopGrid, MetaData, GridID, NULL, file_id,
                              NumberOfRootGrids, RootGridProcessors, ReadParticlesOnly, log_fptr,
                              InitialLBNumGrids, InitialLBProcessors) == FAIL) {
#ifdef NEW_GRID_IO
    FlushDeferredGroupReads();
#endif
    enzo::io::ClearDiskRootGridMetadata();
    delete[] InitialLBProcessors;
    delete[] RootGridProcessors;
    enzo::print(stderr, "Error in ReadDataHierarchy ({}).\n", hierarchyname);
    return FAIL;
  }
  const double tr_rdh1 = rp_on ? enzo_omp::profile_wtime() : 0.0;
#ifdef NEW_GRID_IO
  if (FlushDeferredGroupReads() == FAIL) {
    enzo::io::ClearDiskRootGridMetadata();
    delete[] InitialLBProcessors;
    delete[] RootGridProcessors;
    enzo::print(stderr, "Error in FlushDeferredGroupReads ({}).\n", hierarchyname);
    return FAIL;
  }
#endif
#ifdef NEW_GRID_IO
  enzo::io::EndGroupReadH5Cache();
#endif
  const double tr_fl1 = rp_on ? enzo_omp::profile_wtime() : 0.0;
  if (RepartitionRootGridsOnRestart == TRUE && LoadGridDataAtStart && !RandomForcing &&
      !ReadParticlesOnly && MetaData.TopGridRank == 3) {
    if (enzo::io::RepartitionRootGridsFromDiskMetadata(TopGrid, MetaData, Exterior) == FAIL) {
      delete[] InitialLBProcessors;
      delete[] RootGridProcessors;
      ENZO_FAIL("Error in RepartitionRootGridsFromDiskMetadata.\n");
    }
  }
  const double tr_rep1 = rp_on ? enzo_omp::profile_wtime() : 0.0;
  if (rp_on) {
    double loc_r[4] = {tr_ilb, tr_rdh1 - tr_rdh0, tr_fl1 - tr_rdh1, tr_rep1 - tr_fl1};
#ifdef USE_MPI
    double max_r[4] = {};
    MPI_Reduce(loc_r, max_r, 4, MPI_DOUBLE, MPI_MAX, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("[READ_PROF] max_rank: init_lb={:.3f}s read_hier={:.3f}s flush_def={:.3f}s "
                  "repart_l0={:.3f}s (r0: {:.3f}/{:.3f}/{:.3f}/{:.3f}s)\n",
                  max_r[0], max_r[1], max_r[2], max_r[3], loc_r[0], loc_r[1], loc_r[2], loc_r[3]);
    }
#else
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("[READ_PROF] init_lb={:.3f}s read_hier={:.3f}s flush_def={:.3f}s "
                  "repart_l0={:.3f}s\n",
                  loc_r[0], loc_r[1], loc_r[2], loc_r[3]);
    }
#endif
  }
  if (LoadGridDataAtStart) {
    if (enzo::particles::RankParticleStore::instance().read_rank_particles_hdf5_if_present(
            TopGrid, MetaData, name) == FAIL) {
      delete[] InitialLBProcessors;
      delete[] RootGridProcessors;
      ENZO_FAIL("Error reading /RankParticles in Group_ReadAllData.\n");
    }
  }

  //   printf("P%" ISYM ": out of Group_RDH\n", MyProcessorNumber);
  //   CommunicationBarrier();

  if (LoadGridDataAtStart) {
    // can close HDF5 file here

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

  if (HierarchyFileInputFormat == 1)
    fclose(fptr);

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
