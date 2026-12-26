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
/  modified2:  Robert HArkness
/  date:       April 2008
/  modified3:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

// This function writes out the data hierarchy (TopGrid), the External
//   Boundary (Exterior), the TopGridData, and the global_data.
#include "preincludes.h"

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#ifdef TRANSFER
#include "rt/RTLoadBalanceOverlay.h"
#endif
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
#include "particles/RankStarTable.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
void my_exit(int status);

// function prototypes

int SysMkdir(const char *startdir, const char *directory);

void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int WriteDataCubes(HierarchyEntry *TopGrid, int TDdims[], char *gridbasename, int &GridID,
                   FLOAT WriteTime);
int WriteDataHierarchy(FILE *fptr, TopGridData &MetaData, HierarchyEntry *TopGrid,
                       char *gridbasename, int &GridID, FLOAT WriteTime);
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
                              FLOAT WriteTime, int RestartDump = FALSE);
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
char ConfigureSuffix[] = ".configure";
char ForcingSuffix[] = ".forcing";
char MTSuffix[] = ".mt";

extern char LastFileNameWritten[MAX_LINE_LENGTH];

int WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid, TopGridData &MetaData,
                 ExternalBoundary *Exterior,
#ifdef TRANSFER
                 ImplicitProblemABC *ImplicitSolver,
#endif
                 FLOAT WriteTime = -1) {
  if (ParticleIOFormat != 0) {
    ENZO_VFAIL("ParticleIOFormat = {} requires packed HDF5 group I/O (Group_WriteAllData).\n",
               ParticleIOFormat);
  }
#ifdef TRANSFER
  if (enzo::rt::RTLoadBalanceOverlay::instance().FlushPersistentOverlayIfActive(0) == FAIL) {
    ENZO_FAIL("Error flushing persistent RTLoadBalanceOverlay in WriteAllData.\n");
  }
#endif

  char id[MAX_CYCLE_TAG_SIZE], *cptr, name[MAX_LINE_LENGTH] = "";
  char dumpdirname[MAX_LINE_LENGTH] = "";
  char dumpdirroot[MAX_LINE_LENGTH];
  char unixcommand[MAX_LINE_LENGTH];
  char gridbasename[MAX_LINE_LENGTH];
  char hierarchyname[MAX_LINE_LENGTH];
  char radiationname[MAX_LINE_LENGTH];
  char taskmapname[MAX_LINE_LENGTH];
  char memorymapname[MAX_LINE_LENGTH];
  char configurename[MAX_LINE_LENGTH];
  char forcingname[MAX_LINE_LENGTH];
  char mtname[MAX_LINE_LENGTH];

  int unixresult;
  int local, global;
  int ii, pe, nn;

  char pid[MAX_TASK_TAG_SIZE] = "";

  FILE *fptr = NULL;
  FILE *sptr = NULL;
  FILE *mptr = NULL;
  FILE *optr = NULL;

  int GridID = 1;
  int GridJD = 1;
  int GridKD = 1;

  /* If this is an interpolated time step, then temporary replace  the time
     in MetaData.  Note:  Modified 6 Feb 2006 to fix interpolated  data outputs. */

  FLOAT SavedTime = MetaData.Time;
  MetaData.Time = (WriteTime < 0) ? MetaData.Time : WriteTime;

  /* If we're writing interpolated dark matter fields, create them now. */

  CreateSmoothedDarkMatterFields(MetaData, TopGrid);

  /* Combine the top level grids into a single grid for output
     (TempTopGrid is the top of an entirely new hierarchy). */

  HierarchyEntry *TempTopGrid;
  CommunicationCombineGrids(TopGrid, &TempTopGrid, WriteTime);

  // Global or local filesystem?

  local = 0;
  global = 0;

  enzo::copy_str(dumpdirname, " ");

  if (MetaData.LocalDir != NULL) {
    local = 1;
    enzo::copy_str(dumpdirroot, MetaData.LocalDir);
    // fprintf(stderr, "XXXX local dir: %s\n", MetaData.LocalDir);
    // Create on node - locking?
  }

  if (MetaData.GlobalDir != NULL) {
    global = 1;
    enzo::copy_str(dumpdirroot, MetaData.GlobalDir);
    // fprintf(stderr, "XXXX global dir: %s\n", MetaData.GlobalDir);
    // Create on task 0 only
  }

  if ((local == 1) && (global == 1))
    enzo::print(stderr, "Local AND Global !!\n");

  // Create main name

#ifdef USE_MPI
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);
#endif /* USE_MPI */

  if (ComovingCoordinates && basename != NULL && strstr(basename, "RRRR") != NULL) {
    enzo::copy_str(name, basename);
    cptr = strstr(name, "RRRR");
    FLOAT a, dadt;
    CosmologyComputeExpansionFactor(MetaData.Time, &a, &dadt);
    enzo::format_to_buf(cptr, 5, "{:04d}", enzo::nint(100 * ((1 + InitialRedshift) / a - 1)));
  } else {
    enzo::format_to_buf(id, "{:04d}", filenumber);

    if ((cptr = strstr(basename, MetaData.DataDumpName))) {
      if (MetaData.DataDumpDir != NULL) {
        if (MetaData.LocalDir != NULL) {
          // Local fs
          enzo::copy_str(dumpdirname, MetaData.LocalDir);
          enzo::append_str(dumpdirname, "/");
          enzo::append_str(dumpdirname, MetaData.DataDumpDir);
          enzo::append_str(dumpdirname, id);

          // Create once per node...
#ifdef USE_NODE_LOCAL
          enzo::append_str(dumpdirname, "/mpi");
          enzo::append_str(dumpdirname, pid);
#endif /* USE_NODE_LOCAL */

          enzo::copy_str(name, dumpdirname);
          enzo::append_str(name, "/");
          enzo::append_str(name, basename);
        }  // if LocalDir

        else

        {
          if (MetaData.GlobalDir != NULL) {
            // Global fs
            enzo::copy_str(dumpdirname, MetaData.GlobalDir);
            enzo::append_str(dumpdirname, "/");
            enzo::append_str(dumpdirname, MetaData.DataDumpDir);
            enzo::append_str(dumpdirname, id);
            // Do mkdir on cpu 0 only
            enzo::copy_str(name, dumpdirname);
            enzo::append_str(name, "/");
            enzo::append_str(name, basename);
          }  // if GlobalDir

          else

          {
            // No local or global specified
            enzo::copy_str(name, basename);
          }  // else GlobalDir

        }  // else LocalDir

      }  // if DataDumpDir

      else

      {
        enzo::copy_str(name, basename);
      }  // else DataDumpDir

      if (debug)
        enzo::print(stderr, "DATA dump: {}\n", name);

    }  // if DataDumpName

    if ((cptr = strstr(basename, MetaData.RedshiftDumpName))) {
      if (MetaData.RedshiftDumpDir != NULL) {
        if (MetaData.LocalDir != NULL) {
          // Local fs
          enzo::copy_str(dumpdirname, MetaData.LocalDir);
          enzo::append_str(dumpdirname, "/");
          enzo::append_str(dumpdirname, MetaData.RedshiftDumpDir);
          enzo::append_str(dumpdirname, id);

          // Create once per node...
#ifdef USE_NODE_LOCAL
          enzo::append_str(dumpdirname, "/mpi");
          enzo::append_str(dumpdirname, pid);
#endif /* USE_NODE_LOCAL */

          enzo::copy_str(name, dumpdirname);
          enzo::append_str(name, "/");
          enzo::append_str(name, basename);
        }  // if LocalDir

        else

        {
          if (MetaData.GlobalDir != NULL) {
            // Global fs
            enzo::copy_str(dumpdirname, MetaData.GlobalDir);
            enzo::append_str(dumpdirname, "/");
            enzo::append_str(dumpdirname, MetaData.RedshiftDumpDir);
            enzo::append_str(dumpdirname, id);
            // Do mkdir on cpu 0 only
            enzo::copy_str(name, dumpdirname);
            enzo::append_str(name, "/");
            enzo::append_str(name, basename);
          }  // if GlobalDir

          else

          {
            // No local or global specified
            enzo::copy_str(name, basename);
          }  // else GlobalDir

        }  // else LocalDir

      }  // if RedshiftDumpDir

      else

      {
        enzo::copy_str(name, basename);
      }  // else RedshiftDumpDir

      enzo::print(stderr, "REDSHIFT dump: {}\n", name);

    }  // if RedshiftDumpName

    if (name[0] == '\0' && basename != NULL)
      enzo::copy_str(name, basename);

    if (filenumber >= 0)
      enzo::append_str(name, id);
  }

  enzo::copy_str(LastFileNameWritten, name);

  //  if (debug)
  enzo::print(stderr, "WriteAllData: writing file {}\n", name);

  //  Synchronization point for directory creation

  CommunicationBarrier();

  //  Get cwd
  //  Generate command
  //  Execute system call

  if (local) {
    int mpi_rank;
    int mpi_size;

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
        if ((cptr = strstr(basename, MetaData.DataDumpName))) {
          if (MetaData.DataDumpDir != NULL) {
#ifdef SYSCALL
            unixresult = SysMkdir("", dumpdirname);
            if (debug)
              enzo::print(stderr, "DATA dump: dumpdirname=({}) == unixresult={}\n", dumpdirname,
                          unixresult);
#else
            enzo::format_to_buf(unixcommand, "mkdir -p {}", dumpdirname);
            unixresult = system(unixcommand);
            if (debug)
              enzo::print(stderr, "DATA dump: {} == {}\n", unixcommand, unixresult);
#endif
          }
        }

        if ((cptr = strstr(basename, MetaData.RedshiftDumpName))) {
          if (MetaData.RedshiftDumpDir != NULL) {
#ifdef SYSCALL
            unixresult = SysMkdir("", dumpdirname);
            enzo::print(stderr, "REDSHIFT dump: dumpdirname=({}) == unixresult={}\n", dumpdirname,
                        unixresult);
#else
            enzo::format_to_buf(unixcommand, "mkdir -p {}", dumpdirname);
            unixresult = system(unixcommand);
            enzo::print(stderr, "REDSHIFT dump: {} == {}\n", unixcommand, unixresult);
#endif
          }
        }
      }
    }
  }

  if (global) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      if ((cptr = strstr(basename, MetaData.DataDumpName))) {
        if (MetaData.DataDumpDir != NULL) {
#ifdef SYSCALL
          unixresult = SysMkdir("", dumpdirname);
          if (debug)
            enzo::print(stderr, "DATA dump: dumpdirname=({}) == unixresult={}\n", dumpdirname,
                        unixresult);
#else
          enzo::format_to_buf(unixcommand, "mkdir -p {}", dumpdirname);
          unixresult = system(unixcommand);
          if (debug)
            enzo::print(stderr, "DATA dump: {} == {}\n", unixcommand, unixresult);
#endif
        }
      }

      if ((cptr = strstr(basename, MetaData.RedshiftDumpName))) {
        if (MetaData.RedshiftDumpDir != NULL) {
#ifdef SYSCALL
          unixresult = SysMkdir("", dumpdirname);
          enzo::print(stderr, "REDSHIFT dump: dumpdirname=({}) == unixresult={}\n", dumpdirname,
                      unixresult);
#else
          enzo::format_to_buf(unixcommand, "mkdir -p {}", dumpdirname);
          unixresult = system(unixcommand);
          enzo::print(stderr, "REDSHIFT dump: {} == {}\n", unixcommand, unixresult);
#endif
        }
      }
    }
  }

  //  fprintf(stderr, "Sync point ok\n");

  CommunicationBarrier();

  // WS: Output forcing spectrum
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (DrivenFlowProfile) {
      enzo::copy_str(forcingname, name);
      enzo::append_str(forcingname, ForcingSuffix);
      if (debug)
        enzo::print("WriteAllData: writing file {}.\n", forcingname);
      if (Forcing.WriteSpectrum(forcingname) == FAIL) {
        enzo::print(stderr, "Error in WriteSpectrum.\n");
        return FAIL;
      }

      /* Save state of RNG */
      enzo::copy_str(mtname, name);
      enzo::append_str(mtname, MTSuffix);
      if (debug)
        enzo::print("WriteAllData: writing file {}.\n", mtname);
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
    if ((fptr = fopen(name, "w")) == NULL) {
      ENZO_VFAIL("Error opening output file {}\n", name)
    }
    if (WriteTime >= 0)
      enzo::print(fptr, "# WARNING! Interpolated output: level = {}\n",
                  MetaData.OutputFirstTimeAtLevel - 1);
    if (WriteParameterFile(fptr, MetaData, name) == FAIL) {
      ENZO_FAIL("Error in WriteParameterFile\n");
    }
    fclose(fptr);
    fptr = NULL;
  }

  // Output Boundary condition info

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if ((fptr = fopen(MetaData.BoundaryConditionName, "w")) == NULL) {
      ENZO_VFAIL("Error opening boundary condition file: {}\n", MetaData.BoundaryConditionName)
    }
    enzo::append_str(MetaData.BoundaryConditionName, MAX_LINE_LENGTH, hdfsuffix);
    if (Exterior->WriteExternalBoundary(fptr, MetaData.BoundaryConditionName) == FAIL) {
      ENZO_FAIL("Error in WriteExternalBoundary\n");
    }
    fclose(fptr);
    fptr = NULL;
  }

  // Create hierarchy name and grid base name

  enzo::copy_str(hierarchyname, name);
  enzo::append_str(hierarchyname, HierarchySuffix);

  enzo::copy_str(gridbasename, name);
  enzo::append_str(gridbasename, GridSuffix);

  enzo::copy_str(taskmapname, name);
  enzo::append_str(taskmapname, TaskMapSuffix);
  enzo::append_str(taskmapname, pid);

  enzo::copy_str(memorymapname, name);
  enzo::append_str(memorymapname, MemoryMapSuffix);

  enzo::copy_str(configurename, name);
  enzo::append_str(configurename, ConfigureSuffix);

  // Output Data Hierarchy

  int level;
  LevelHierarchyEntry *Temp;
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (HierarchyFileOutputFormat % 2 == 0) {
      for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
        LevelArray[level] = NULL;
      AddLevel(LevelArray, TempTopGrid, 0);
      WriteHDF5HierarchyFile(name, TempTopGrid, MetaData, LevelArray);

      // Delete LevelArray linked list
      for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
        while (LevelArray[level] != NULL) {
          Temp = LevelArray[level]->NextGridThisLevel;
          delete LevelArray[level];
          LevelArray[level] = Temp;
        }  // ENDWHILE
    }  // ENDIF HierarchyFileOutputFormat

    if (HierarchyFileOutputFormat > 0)
      if ((fptr = fopen(hierarchyname, "w")) == NULL)
        ENZO_VFAIL("Error opening hierarchy file {}\n", hierarchyname);
  }

  if (WriteDataHierarchy(fptr, MetaData, TempTopGrid, gridbasename, GridID, WriteTime) == FAIL) {
    ENZO_FAIL("Error in WriteDataHierarchy\n");
  }

  // Output StarParticle data (actually just number of stars)

  if (WriteStarParticleData(fptr, MetaData) == FAIL) {
    ENZO_FAIL("Error in WriteStarParticleData\n");
  }

  if (enzo::particles::RankParticleStore::instance().write_and_clear_deleted_particles(
          name, MetaData) == FAIL) {
    ENZO_FAIL("Error writing deleted_particles HDF5 archive\n");
  }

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

  // Output memory map

  if (MyProcessorNumber == ROOT_PROCESSOR)
    if ((mptr = fopen(memorymapname, "w")) == NULL) {
      ENZO_VFAIL("Error opening memory map file {}\n", memorymapname)
    }

  if (WriteMemoryMap(mptr, TempTopGrid, gridbasename, GridKD, WriteTime) == FAIL) {
    ENZO_FAIL("Error in WriteMemoryMap\n");
  }

  // Output configure

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if ((optr = fopen(configurename, "w")) == NULL) {
      ENZO_VFAIL("Error opening configure file {}\n", configurename)
    }

    WriteConfigure(optr);

    fclose(optr);
  }

  // Output task map

#ifdef TASKMAP
  if ((tptr = fopen(taskmapname, "w")) == NULL) {
    ENZO_VFAIL("Error opening task map file {}\n", taskmapname)
  }

  if (WriteTaskMap(tptr, TempTopGrid, gridbasename, GridLD, WriteTime) == FAIL) {
    ENZO_FAIL("Error in WriteTaskMap\n");
  }
#endif

  int TGdims[3];

  TGdims[0] = MetaData.TopGridDims[0];
  TGdims[1] = MetaData.TopGridDims[1];
  TGdims[2] = MetaData.TopGridDims[2];

  //  fprintf(stderr, "TGdims  %" ISYM"  %" ISYM"  %" ISYM"\n", TGdims[0], TGdims[1], TGdims[2]);

  if (CubeDumpEnabled == 1) {
    if (WriteDataCubes(TempTopGrid, TGdims, name, GridJD, WriteTime) == FAIL) {
      ENZO_FAIL("Error in WriteDataCubes\n");
    }
  }

  // Clean up combined top level grid, and first two levels of hierarchy

  if (TempTopGrid != TopGrid) {
    if (TempTopGrid->NextGridNextLevel != NULL)
      DeleteGridHierarchy(TempTopGrid->NextGridNextLevel);
    delete TempTopGrid->GridData;
    delete TempTopGrid;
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
    if (WriteRadiationData(Radfptr) == FAIL) {
      ENZO_FAIL("Error in WriteRadiationData\n");
    }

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

  // Replace the time in metadata with the saved value (above)

  MetaData.Time = SavedTime;

  CommunicationBarrier();
  // if (debug)
  //  fprintf(stderr, "WriteAllData: finished writing data\n");

  //  Stop I/O timing

  CommunicationBarrier();

  ContinueExecution();

  CommunicationBarrier();

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    sptr = fopen("OutputLogA", "a");
    if (sptr != NULL) {
      enzo::print(sptr, "DATASET WRITTEN {} {:8d} {:18.16e}\n", name, MetaData.CycleNumber,
                  (double)MetaData.Time);
      fclose(sptr);
    }
  }

  return SUCCESS;
}

void DeleteGridHierarchy(HierarchyEntry *GridEntry) {
  if (GridEntry->NextGridThisLevel != NULL)

    DeleteGridHierarchy(GridEntry->NextGridThisLevel);

  delete GridEntry;

  return;
}
