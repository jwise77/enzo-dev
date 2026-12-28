/***********************************************************************
/
/  WRITE OUT ALL THE DATA (DATA & RESTART DUMP)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       February, 2004
/              October, 2004
/              Direct or indirect SRB driver
/              Local or Global file system, or cwd
/              July , 2006
/              Assemble group file in-core
/  modified2:  Robert Harkness
/  date:       April 2008
/  modified3:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/
#define SYSCALL

// This function writes out the data hierarchy (TopGrid), the External
//   Boundary (Exterior), the TopGridData, and the global_data.
#include "preincludes.h"
#include "EnzoTiming.h"

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <hdf5.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "h5utilities.h"

#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "LevelHierarchy.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "CommunicationUtilities.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "mctp/RankMCTracerStore.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "DumpPathHelpers.h"

void my_exit(int status);

// HDF5 function prototypes

// function prototypes

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

int SysMkdir(const char *startdir, const char *directory);

void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int WriteDataCubes(HierarchyEntry *TopGrid, int TDdims[], char *gridbasename, int &GridID,
                   FLOAT WriteTime);
int Group_WriteDataHierarchy(FILE *fptr, TopGridData &MetaData, HierarchyEntry *TopGrid,
                             char *gridbasename, int &GridID, FLOAT WriteTime, hid_t file_id,
                             int CheckpointDump = FALSE);
int WriteHDF5HierarchyFile(char *base_name, HierarchyEntry *TopGrid, TopGridData MetaData,
                           LevelHierarchyEntry *LevelArray[]);
int WriteMemoryMap(FILE *fptr, HierarchyEntry *TopGrid, char *gridbasename, int &GridID,
                   FLOAT WriteTime);
void WriteConfigure(FILE *optr);
int WriteTaskMap(FILE *fptr, HierarchyEntry *TopGrid, char *gridbasename, int &GridID,
                 FLOAT WriteTime);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *Filename);
int WriteStarParticleData(FILE *fptr, TopGridData &MetaData);
int WriteRadiationData(FILE *fptr);

int CommunicationCombineGrids(HierarchyEntry *OldHierarchy, HierarchyEntry **NewHierarchyPointer,
                              FLOAT WriteTime, int CheckpointDump);
void DeleteGridHierarchy(HierarchyEntry *GridEntry);
void ContinueExecution(void);
int CreateSmoothedDarkMatterFields(TopGridData &MetaData, HierarchyEntry *TopGrid);

int mt_save(char *fname);

#ifdef TRANSFER
char RTSuffix[] = ".rtmodule";
#endif
char BCSuffix[] = ".boundary";
char GridSuffix[] = ".grid";
char HierarchySuffix[] = ".hierarchy";
char hdfsuffix[] = ".hdf";
char RadiationSuffix[] = ".radiation";
char TaskMapSuffix[] = ".taskmap";
char MemoryMapSuffix[] = ".memorymap";
char ForcingSuffix[] = ".forcing";  // WS
char MTSuffix[] = ".mt";
char ConfigureSuffix[] = ".configure";

char CPUSuffix[] = ".cpu";
char BHierarchySuffix[] = ".harrays";

extern char LastFileNameWritten[MAX_LINE_LENGTH];

// Delegating overload that invokes Group_WriteAllData with dumpdir_override = NULL,
// using MetaData directory settings for output path resolution.
int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime, int CheckpointDump) {
  return Group_WriteAllData(basename, filenumber, TopGrid, MetaData, Exterior,
#ifdef TRANSFER
                            ImplicitSolver,
#endif
                            WriteTime, CheckpointDump, NULL);
}

// Purpose: Write a full simulation data dump or checkpoint across all ranks,
//   emitting per-rank .cpuXXXX HDF5 group files plus rank-0 metadata files.
//
// Inputs/outputs:
//   basename         - file prefix ("RRRR" expands to 100*z when comoving).
//   filenumber       - 4-digit output index appended when "RRRR" is absent.
//   TopGrid          - root HierarchyEntry of the simulation hierarchy.
//   MetaData         - TopGridData (Time temporarily set to WriteTime for non-
//                      checkpoint interpolated outputs, then restored).
//   Exterior         - ExternalBoundary serialized on ROOT_PROCESSOR.
//   ImplicitSolver   - optional RT solver parameter writer (if TRANSFER).
//   WriteTime        - target output time in code units (< 0 uses MetaData.Time).
//   CheckpointDump   - TRUE writes full restart Metadata and flags restart file.
//   dumpdir_override - optional directory override replacing MetaData dir fields.
//   Returns SUCCESS or FAIL.
//
// Algorithm steps:
//   Step 1: Save MetaData.Time, resolve paths/directories, open .cpuXXXX HDF5 file.
//   Step 2: Write forcing/RNG, RT params, parameter file, and boundaries on rank 0.
//   Step 3: Combine top grids, write hierarchy, group data, rank stores, Metadata.
//   Step 4: Close group file; write maps, cubes, archives, MBH/radiation outputs.
//   Step 5: Restore MetaData.Time, clear CheckpointRestart, sync, log write time.
//
// Residency/MPI: Collective across MPI_COMM_WORLD with CommunicationBarrier
//   sync points around directory creation and timing; host-only I/O.
//   CheckpointRestart mirrors CheckpointDump during writing and resets to FALSE.
int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime, int CheckpointDump, const char *dumpdir_override) {

  TIMER_START("Group_WriteAllData");

  // Flush any deferred GPU error checks before serializing simulation outputs.
  enzo::device_pool::flush_deferred_gpu_error_checks();

  char id[MAX_CYCLE_TAG_SIZE], *cptr, name[MAX_LINE_LENGTH] = "";
  char dumpdirname[MAX_LINE_LENGTH] = "";
  char dumpdirroot[MAX_LINE_LENGTH];
  char gridbasename[MAX_LINE_LENGTH];
  char hierarchyname[MAX_LINE_LENGTH];
  char radiationname[MAX_LINE_LENGTH];
  char taskmapname[MAX_LINE_LENGTH];
  char memorymapname[MAX_LINE_LENGTH];
  char configurename[MAX_LINE_LENGTH];
  char groupfilename[MAX_LINE_LENGTH];
  char forcingname[MAX_LINE_LENGTH];  // WS
  char mtname[MAX_LINE_LENGTH];

  int local, global;
  int ii, pe, nn;
  double twrite0 = 0.0, twrite1 = 0.0;

  char pid[MAX_TASK_TAG_SIZE];

  FILE *fptr = NULL;
  FILE *sptr = NULL;
  FILE *mptr = NULL;
  FILE *optr = NULL;

  hid_t file_id;

  herr_t h5_status;
  herr_t h5_error = -1;

  int GridID = 1;
  int GridJD = 1;
  int GridKD = 1;

  // Step 1: Temporarily substitute WriteTime for non-checkpoint interpolated
  // outputs (fixed 6 Feb 2006) and resolve output directory targets.

  FLOAT SavedTime = MetaData.Time;
  MetaData.Time = ((WriteTime < 0) || (CheckpointDump == TRUE)) ? MetaData.Time : WriteTime;

  // Global or local filesystem?

  local = 0;
  global = 0;

  if (MetaData.LocalDir != NULL) {
    local = 1;
    enzo::copy_str(dumpdirroot, MetaData.LocalDir);
    // fprintf(stdout, "XXXX local dir: %s\n", MetaData.LocalDir);
    // Create on node - locking?
  }

  if (MetaData.GlobalDir != NULL) {
    global = 1;
    enzo::copy_str(dumpdirroot, MetaData.GlobalDir);
    // fprintf(stdout, "XXXX global dir: %s\n", MetaData.GlobalDir);
    // Create on task 0 only
  }

  if ((local == 1) && (global == 1))
    enzo::print(stdout, "Local AND Global !!\n");

  // Create main name

  enzo::io::ResolvedDumpTarget dump_target{};
#ifdef USE_NODE_LOCAL
  constexpr bool kUseNodeLocal = true;
#else
  constexpr bool kUseNodeLocal = false;
#endif
#ifdef SYSCALL
  constexpr bool kUseSyscall = true;
#else
  constexpr bool kUseSyscall = false;
#endif

  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);
  if (ComovingCoordinates && basename != NULL && strstr(basename, "RRRR") != NULL) {
    enzo::copy_str(name, basename);
    cptr = strstr(name, "RRRR");
    FLOAT a, dadt;
    CosmologyComputeExpansionFactor(MetaData.Time, &a, &dadt);
    enzo::format_to_buf(cptr, 5, "{:04d}", enzo::nint(100 * ((1 + InitialRedshift) / a - 1)));
  } else {
    enzo::format_to_buf(id, "{:04d}", filenumber);
    dump_target =
        enzo::io::FormatDumpPaths(MetaData, basename, filenumber, id, pid, kUseNodeLocal,
                                  dumpdir_override, dumpdirname, name, stdout, debug != 0);
  }

  enzo::copy_str(LastFileNameWritten, name);

  enzo::copy_str(groupfilename, name);
  enzo::append_str(groupfilename, CPUSuffix);
  enzo::append_str(groupfilename, pid);

  if (debug)
    enzo::print(stdout, "WriteAllData: writing group file {}\n", groupfilename);

  //  Synchronization point for directory creation

  CommunicationBarrier();
#ifdef USE_MPI
  twrite0 = MPI_Wtime();
#endif

  //  Get cwd
  //  Generate command
  //  Execute system call

  if (local) {
    int mpi_size;
    int mpi_rank;

#ifdef USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
#else
    mpi_rank = 0;
    mpi_size = 1;
#endif

    pe = mpi_rank;
    nn = mpi_size;

    for (ii = 0; ii < nn; ii++) {
      CommunicationBarrier();
      if (pe == ii) {
        enzo::io::CreateDumpDirectory(dump_target, dumpdirname, kUseSyscall, stdout, debug != 0);
      }  // ENDIF pe == ii
    }  // ENDFOR ii
  }  // ENDIF local

  if (global) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::io::CreateDumpDirectory(dump_target, dumpdirname, kUseSyscall, stdout, debug != 0);
    }
  }

  //  fprintf(stdout, "Sync point ok\n");

  CommunicationBarrier();

  //  Start I/O timing

#ifdef USE_HDF5_OUTPUT_BUFFERING

  memory_increment = 1024 * 1024;
  dump_flag = 1;

  file_acc_template = H5Pcreate(H5P_FILE_ACCESS);
  if (file_acc_template == h5_error) {
    my_exit(EXIT_FAILURE);
  }

  h5_status = H5Pset_fapl_core(file_acc_template, memory_increment, dump_flag);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }

  file_id = H5Fcreate(groupfilename, H5F_ACC_TRUNC, H5P_DEFAULT, file_acc_template);
  if (file_id == h5_error) {
    my_exit(EXIT_FAILURE);
  }

#else

  file_id = H5Fcreate(groupfilename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  //  h5_status = H5Fclose(file_id);
  //    if( h5_status == h5_error ){my_exit(EXIT_FAILURE);}

#endif

  // Step 2: On ROOT_PROCESSOR, write optional driven-flow forcing spectrum/RNG.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (DrivenFlowProfile) {
      enzo::copy_str(forcingname, name);
      enzo::append_str(forcingname, ForcingSuffix);
      if (debug)
        enzo::print("Group_WriteAllData: writing file {}.\n", forcingname);
      if (Forcing.WriteSpectrum(forcingname) == FAIL) {
        enzo::print(stderr, "Error in WriteSpectrum.\n");
        return FAIL;
      }

      /* Save state of RNG */
      enzo::copy_str(mtname, name);
      enzo::append_str(mtname, MTSuffix);
      if (debug)
        enzo::print("Group_WriteAllData: writing file {}.\n", mtname);
      if (mt_save(mtname) == FAIL) {
        enzo::print(stderr, "Error in mt_save.\n");
        return FAIL;
      }
    }
  }

  // Set MetaData.BoundaryConditionName

  if (MetaData.BoundaryConditionName != NULL)
    delete[] MetaData.BoundaryConditionName;
  MetaData.BoundaryConditionName = new char[MAX_LINE_LENGTH];
  enzo::copy_str(MetaData.BoundaryConditionName, MAX_LINE_LENGTH, name);
  enzo::append_str(MetaData.BoundaryConditionName, MAX_LINE_LENGTH, BCSuffix);

  /* We set our global variable CheckpointRestart to TRUE here, so that it gets
     output in the parameter file. */

  CheckpointRestart = CheckpointDump;

#ifdef TRANSFER
  if (ImplicitProblem && MyProcessorNumber == ROOT_PROCESSOR) {
    // Output ImplicitSolver module parameter file

    //    Reset MetaData.RadHydroParameterFname
    if (MetaData.RadHydroParameterFname != NULL)
      delete[] MetaData.RadHydroParameterFname;
    MetaData.RadHydroParameterFname = new char[MAX_LINE_LENGTH];
    enzo::copy_str(MetaData.RadHydroParameterFname, MAX_LINE_LENGTH, name);
    enzo::append_str(MetaData.RadHydroParameterFname, MAX_LINE_LENGTH, RTSuffix);

    // Open RT module parameter file
    if ((fptr = fopen(MetaData.RadHydroParameterFname, "w")) == NULL) {
      enzo::print(stderr, "Error opening RT module parameter file: {}\n",
                  MetaData.RadHydroParameterFname);
      return FAIL;
    }

    // Write RT module parameters to file
    if (ImplicitSolver->WriteParameters(fptr) == FAIL) {
      enzo::print(stderr, "Error in ImplicitSolver::WriteParameters\n");
      return FAIL;
    }
    fclose(fptr);
    fptr = NULL;
  }
#endif

  // Output TopGrid data

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if ((fptr = fopen(name, "w")) == NULL)
      ENZO_VFAIL("Error opening output file {}\n", name)
    if (CheckpointDump == TRUE) {
      enzo::print(fptr, "# WARNING! This is a checkpoint dump! Lots of data!\n");
    } else if (WriteTime >= 0) {
      enzo::print(fptr, "# WARNING! Interpolated output: level = {}\n",
                  MetaData.OutputFirstTimeAtLevel - 1);
    }
    if (WriteParameterFile(fptr, MetaData, name) == FAIL)
      ENZO_FAIL("Error in WriteParameterFile");
    fclose(fptr);
    fptr = NULL;
  }

  // Output Boundary condition info

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if ((fptr = fopen(MetaData.BoundaryConditionName, "w")) == NULL)
      ENZO_VFAIL("Error opening boundary condition file: {}\n", MetaData.BoundaryConditionName)
    enzo::append_str(MetaData.BoundaryConditionName, MAX_LINE_LENGTH, hdfsuffix);
    if (Exterior->WriteExternalBoundary(fptr, MetaData.BoundaryConditionName) == FAIL)
      ENZO_FAIL("Error in WriteExternalBoundary");
    fclose(fptr);
    fptr = NULL;
  }

  // Create hierarchy name and grid base name

  enzo::copy_str(hierarchyname, name);
  enzo::append_str(hierarchyname, HierarchySuffix);

  enzo::copy_str(gridbasename, name);
  //  strcat(gridbasename, GridSuffix);

  enzo::copy_str(taskmapname, name);
  enzo::append_str(taskmapname, TaskMapSuffix);
  enzo::append_str(taskmapname, pid);

  enzo::copy_str(memorymapname, name);
  enzo::append_str(memorymapname, MemoryMapSuffix);

  enzo::copy_str(configurename, name);
  enzo::append_str(configurename, ConfigureSuffix);

  // Step 3: Optionally build smoothed DM fields and combine top-level grids
  // into TempTopGrid (an entirely new hierarchy for output).

  CreateSmoothedDarkMatterFields(MetaData, TopGrid);

  int level;
  HierarchyEntry *TempTopGrid;
  CommunicationCombineGrids(TopGrid, &TempTopGrid, WriteTime, CheckpointDump);

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    LevelArray[level] = NULL;

  // Output Data Hierarchy

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (HierarchyFileOutputFormat % 2 == 0) {
      AddLevel(LevelArray, TempTopGrid, 0);
      WriteHDF5HierarchyFile(name, TempTopGrid, MetaData, LevelArray);
    }

    if (HierarchyFileOutputFormat > 0)
      if ((fptr = fopen(hierarchyname, "w")) == NULL)
        ENZO_VFAIL("Error opening hierarchy file {}\n", hierarchyname);
  }

  /* Clean-up LevelArray */

  if (LevelArray[0] != NULL) {
    LevelHierarchyEntry *Temp;
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      while (LevelArray[level] != NULL) {
        Temp = LevelArray[level]->NextGridThisLevel;
        delete LevelArray[level];
        LevelArray[level] = Temp;
      }  // ENDWHILE
  }  // ENDIF

  if (Group_WriteDataHierarchy(fptr, MetaData, TempTopGrid, gridbasename, GridID, WriteTime,
                               file_id, CheckpointDump) == FAIL)
    ENZO_FAIL("Error in Group_WriteDataHierarchy");

  if (ParticleIOFormat == 1) {
    if (enzo::particles::RankParticleStore::instance().write_rank_particles_hdf5(
            static_cast<std::int64_t>(file_id), TempTopGrid) == FAIL) {
      ENZO_FAIL("Error writing /RankParticles in Group_WriteAllData");
    }
  }
  if (MCTracerParams.Enabled && MCTracerParams.IOFormat == 1) {
    if (enzo::mctp::RankMCTracerStore::instance().write_rank_mctp_hdf5(
            static_cast<std::int64_t>(file_id), TempTopGrid) == FAIL) {
      ENZO_FAIL("Error writing /RankMCTracers in Group_WriteAllData");
    }
  }

  hid_t metadata_group = H5Gcreate(file_id, "Metadata", 0);
  if (metadata_group == h5_error)
    ENZO_FAIL("Error writing metadata!");
  writeArrayAttribute(metadata_group, enzo::hdf5_mem_type<int>(), MAX_DEPTH_OF_HIERARCHY,
                      "LevelCycleCount", LevelCycleCount);
  if (CheckpointDump == TRUE) {
    // Write our supplemental (global) data
    FLOAT dtThisLevelCopy[MAX_DEPTH_OF_HIERARCHY];
    FLOAT dtThisLevelSoFarCopy[MAX_DEPTH_OF_HIERARCHY];
    for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
      dtThisLevelCopy[level] = dtThisLevel[level];
      dtThisLevelSoFarCopy[level] = dtThisLevelSoFar[level];
    }
    writeArrayAttribute(metadata_group, enzo::hdf5_mem_type<Coord>(), MAX_DEPTH_OF_HIERARCHY,
                        "dtThisLevel", dtThisLevelCopy);
    writeArrayAttribute(metadata_group, enzo::hdf5_mem_type<Coord>(), MAX_DEPTH_OF_HIERARCHY,
                        "dtThisLevelSoFar", dtThisLevelSoFarCopy);
    writeArrayAttribute(metadata_group, enzo::hdf5_mem_type<int>(), MAX_DEPTH_OF_HIERARCHY,
                        "StepsSinceRebuildHierarchy", StepsSinceRebuildHierarchy);
    writeScalarAttribute(metadata_group, enzo::hdf5_mem_type<Coord>(), "Time", &MetaData.Time);
  }
  H5Gclose(metadata_group);

  // Step 4: Close the group HDF5 file (all grid/rank data written) and emit maps.

  h5_status = H5Fclose(file_id);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }

#ifdef USE_HDF5_OUTPUT_BUFFERING

  h5_status = H5Pclose(file_acc_template);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }

#endif

  if (MyProcessorNumber == ROOT_PROCESSOR)
    if ((mptr = fopen(memorymapname, "w")) == NULL)
      ENZO_VFAIL("Error opening memory map file {}\n", memorymapname)

  if (WriteMemoryMap(mptr, TempTopGrid, gridbasename, GridKD, WriteTime) == FAIL)
    ENZO_FAIL("Error in WriteMemoryMap");

  // Output configure

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if ((optr = fopen(configurename, "w")) == NULL) {
      enzo::print(stdout, "Error opening configure file {}\n", configurename);
      enzo::print(stdout, "Not crucial but worrysome. Will continue.\n");
      //      ENZO_VFAIL("Error opening configure file %s\n", configurename)
    }

    WriteConfigure(optr);

    fclose(optr);
  }

  // Output task map

#ifdef TASKMAP
  if ((tptr = fopen(taskmapname, "w")) == NULL)
    ENZO_VFAIL("Error opening task map file {}\n", taskmapname)

  if (WriteTaskMap(tptr, TempTopGrid, gridbasename, GridLD, WriteTime) == FAIL)
    ENZO_FAIL("Error in WriteTaskMap");
#endif

  int TGdims[3];

  TGdims[0] = MetaData.TopGridDims[0];
  TGdims[1] = MetaData.TopGridDims[1];
  TGdims[2] = MetaData.TopGridDims[2];

  //  fprintf(stdout, "TGdims  %" ISYM"  %" ISYM"  %" ISYM"\n", TGdims[0], TGdims[1], TGdims[2]);

  if (CubeDumpEnabled == 1)
    if (WriteDataCubes(TempTopGrid, TGdims, name, GridJD, WriteTime) == FAIL)
      ENZO_FAIL("Error in WriteDataCubes");

  // Clean up combined top level grid, and first two levels of hierarchy

  if (TempTopGrid != TopGrid) {
    if (TempTopGrid->NextGridNextLevel != NULL)
      DeleteGridHierarchy(TempTopGrid->NextGridNextLevel);
    delete TempTopGrid->GridData;
    delete TempTopGrid;
  }

  // Output star particle data

  if (WriteStarParticleData(fptr, MetaData) == FAIL)
    ENZO_FAIL("Error in WriteStarParticleData");

  if (enzo::particles::RankParticleStore::instance().write_and_clear_deleted_particles(
          name, MetaData) == FAIL)
    ENZO_FAIL("Error writing deleted_particles HDF5 archive");
  if (enzo::particles::RankStarChemicalTable::instance().write_hdf5(name, MetaData) == FAIL)
    ENZO_FAIL("Error writing star_abundances HDF5 archive");

  // Output MBH particle data

  if (MBHParticleIO == TRUE) {
    std::vector<enzo::particles::MBHIORecordPOD> mbh_records;
    enzo::particles::RankStarTable::instance().gather_mbh_io_records_root(
        static_cast<double>(MetaData.Time), mbh_records);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      FILE *MBHfptr = fopen(MBHParticleIOFilename, "a");
      if (MBHfptr == NULL) {
        ENZO_VFAIL("Error opening file {}\n", MBHParticleIOFilename)
      }

      // printing order: time, regular star count, MBH id, MBH mass, MBH angular momentum, NotEjectedMass
      for (const auto &rec : mbh_records) {
        enzo::print(MBHfptr, " {:f}  {}  {}  {:f}  {:f}  {:f}  {:f}  {:f}\n", MetaData.Time,
                    NumberOfStarParticles, rec.id, rec.mass_msun, rec.angmom[0], rec.angmom[1],
                    rec.angmom[2], rec.not_ejected_mass_msun);
      }

      fclose(MBHfptr);
    }
  }

  // Create radiation name and write radiation data

  if (((RadiationFieldType >= 10 && RadiationFieldType <= 11) ||
       RadiationData.RadiationShield == TRUE) &&
      MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *Radfptr;

    enzo::copy_str(radiationname, name);
    enzo::append_str(radiationname, RadiationSuffix);

    if ((Radfptr = fopen(radiationname, "w")) == NULL) {
      ENZO_VFAIL("Error opening radiation file {}\n", radiationname)
    }
    if (WriteRadiationData(Radfptr) == FAIL)
      ENZO_FAIL("Error in WriteRadiationData");

    fclose(Radfptr);
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (HierarchyFileOutputFormat > 0)
      fclose(fptr);
    fclose(mptr);
  }

#ifdef TASKMAP
  fclose(tptr);
#endif

  // Step 5: Restore MetaData.Time and clear CheckpointRestart before returning.

  MetaData.Time = SavedTime;

  /* This should always be false outside of writing and the restart process */

  CheckpointRestart = FALSE;

  CommunicationBarrier();
  // if (debug)
  //  fprintf(stdout, "WriteAllData: finished writing data\n");

  //  Stop I/O timing

  //  Synchronization point for SRB

  CommunicationBarrier();

  ContinueExecution();

  CommunicationBarrier();
#ifdef USE_MPI
  twrite1 = MPI_Wtime();
#endif

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    sptr = fopen("OutputLog", "a");
    if (sptr != NULL) {
      enzo::print(sptr, "DATASET WRITTEN {} {:8d} {:18} {:18.8f} {:18.8f}\n", name,
                  MetaData.CycleNumber, enzo::full_prec(MetaData.Time), twrite0,
                  (twrite1 - twrite0));
      fclose(sptr);
    }
  }

  TIMER_STOP("Group_WriteAllData");
  return SUCCESS;
}

void DeleteGridHierarchy(HierarchyEntry *GridEntry) {
  if (GridEntry->NextGridThisLevel != NULL)
    DeleteGridHierarchy(GridEntry->NextGridThisLevel);

  delete GridEntry;
}
