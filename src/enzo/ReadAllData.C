/***********************************************************************
/
/  READ ALL THE DATA (DATA & RESTART DUMP)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/              January, 2006
/  modified2:  Robert harkness
/              April, 2006
/              I/O performance on input
/  modified3:  Robert Harkness
/              April 2008
/  modified4:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

// This function reads in the data hierarchy (TopGrid), the External
//   Boundary (Exterior), the TopGridData, and the global_data.

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "DumpPathHelpers.h"
#include "CommunicationUtilities.h"
void my_exit(int status);

/* function prototypes */

int ReadDataHierarchy(FILE *fptr, hid_t Hfile_id, HierarchyEntry *TopGrid, int GridID,
                      HierarchyEntry *ParentGrid, FILE *log_fptr, int InitialLBNumGrids = 0,
                      const int *InitialLBProcessors = NULL);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
#ifdef TRANSFER
int RadiativeTransferReadParameters(FILE *fptr);
#endif
int ReadStarParticleData(FILE *fptr, hid_t Hfile_id, FILE *log_fptr);
int ReadRadiationData(FILE *fptr);
int AssignGridToTaskMap(std::int64_t *GridIndex, std::int64_t *Mem, int Ngrids);
int InitialLoadBalanceHierarchy(FILE *fptr, hid_t Hfile_id, int &NumberOfGridsOut,
                                int *&GridProcessorsOut);
int mt_read(char *fname);

extern char RadiationSuffix[];
extern char HierarchySuffix[];
extern char hdfsuffix[];
extern char TaskMapSuffix[];
extern char MemoryMapSuffix[];
extern char ForcingSuffix[];
extern char MTSuffix[];

//#define IO_LOG
#ifdef IO_LOG
int io_log = 1;
#else
int io_log = 0;
#endif

// the following HDF5 helper routines are defined in
// Grid_ReadHierarchyInformationHDF5.C
int HDF5_ReadAttribute(hid_t group_id, const char *AttributeName, int &Attribute, FILE *log_fptr);
int HDF5_ReadDataset(hid_t group_id, const char *DatasetName, int Dataset[], FILE *log_fptr);

int ReadAllData(char *name, HierarchyEntry *TopGrid, TopGridData &MetaData,
                ExternalBoundary *Exterior, Real *Initialdt)

{
  /* declarations */

#ifdef USE_MPI
  char pid[MAX_TASK_TAG_SIZE];
#endif
  char hierarchyname[MAX_LINE_LENGTH], radiationname[MAX_LINE_LENGTH];
  char mtname[MAX_LINE_LENGTH], forcingname[MAX_LINE_LENGTH];
  char HDF5hierarchyname[MAX_LINE_LENGTH * 2];
  // Code shrapnel. See comments below. --Rick
  // char taskmapname[MAX_LINE_LENGTH];
  char memorymapname[MAX_LINE_LENGTH];

  FILE *log_fptr = NULL;
  FILE *fptr = NULL;

  hid_t Hfile_id = -1;
  herr_t h5_status;
  herr_t h5_error = -1;

  int GridID = 1;

  // store the original parameter file name, in case we need it later
  enzo::copy_str(PrevParameterFileName, name);

  CommunicationBarrier();

  /* Read TopGrid data. */

  if ((fptr = fopen(name, "r")) == NULL) {
    ENZO_VFAIL("Error opening input file {}.\n", name)
  }
  if (ReadParameterFile(fptr, MetaData, Initialdt) == FAIL) {
    ENZO_FAIL("Error in ReadParameterFile.");
  }
  if (ParticleIOFormat != 0) {
    fclose(fptr);
    ENZO_VFAIL("ParticleIOFormat = {} requires packed HDF5 group I/O (Group_ReadAllData).\n",
               ParticleIOFormat);
  }
#ifdef TRANSFER
  rewind(fptr);
  if (RadiativeTransferReadParameters(fptr) == FAIL) {
    fclose(fptr);
    ENZO_FAIL("Error in RadiativeTransferReadParameters.");
  }
#endif

  /* Close main file. */
  enzo::print(stderr, "fclose: opening boundary condition file: {}\n",
              MetaData.BoundaryConditionName);

  fclose(fptr);

  if (DrivenFlowProfile) {
    enzo::copy_str(forcingname, name);
    enzo::append_str(forcingname, ForcingSuffix);
    if (debug)
      enzo::print("ReadAllData: reading file {}.\n", forcingname);
    if (Forcing.ReadSpectrum(forcingname) == FAIL) {
      enzo::print(stderr, "Error in ReadSpectrum.\n");
      return FAIL;
    }

    /* Load state of RNG */
    enzo::copy_str(mtname, name);
    enzo::append_str(mtname, MTSuffix);
    if (debug)
      enzo::print("ReadAllData: reading file {}.\n", mtname);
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
      if (StarMakerTypeIISNeMetalField)
        NumberOfParticleAttributes++;
      AddParticleAttributes = TRUE;
    } else {
      NumberOfParticleAttributes = 0;
    }
  }

  /* Read Boundary condition info. */
  if (!enzo::io::HasSavedDatasetBoundaryFile(MetaData)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Error reading dataset '{}': {}\n", name,
                  enzo::io::SavedDatasetRequiredMessage());
    }
    my_exit(EXIT_FAILURE);
  }
  enzo::print(stderr, "fopen: opening boundary condition file: {}\n",
              MetaData.BoundaryConditionName);

  int BRerr = 0;
  if ((fptr = fopen(MetaData.BoundaryConditionName, "r")) == NULL) {
    enzo::print(stderr, "Error opening boundary condition file: {}\n",
                MetaData.BoundaryConditionName);
    //BRerr = 1;
    my_exit(EXIT_FAILURE);
  }

  // Try to read external boundaries. If they don't fit grid data we'll set them later below
  int ReadHDF4B = 0;
#ifdef USE_HDF4
  if (Exterior->ReadExternalBoundaryHDF4(fptr) == FAIL) {
    enzo::print(stderr, "Error in ReadExternalBoundary using HDF4  ({}).\n",
                MetaData.BoundaryConditionName);
    enzo::print(stderr, "Will try HDF5 instead.\n");
    //BRerr = 1;
    my_exit(EXIT_FAILURE);
  } else
    ReadHDF4B = 1;
#endif  // HDF4
  if (ReadHDF4B != 1) {
    if (LoadGridDataAtStart) {
      if (Exterior->ReadExternalBoundary(fptr) == FAIL) {
        enzo::print(stderr, "Error in ReadExternalBoundary ({}).\n",
                    MetaData.BoundaryConditionName);
        //BRerr = 1;
        my_exit(EXIT_FAILURE);
      }
    } else {
      if (Exterior->ReadExternalBoundary(fptr, TRUE, FALSE) == FAIL) {
        enzo::print(stderr, "Error in ReadExternalBoundary ({}).\n",
                    MetaData.BoundaryConditionName);
        //BRerr = 1;
        my_exit(EXIT_FAILURE);
      }
    }
  }

  if (BRerr == 0)
    enzo::append_str(MetaData.BoundaryConditionName, MAX_LINE_LENGTH, hdfsuffix);
  if ((fptr != NULL) && (BRerr == 0))
    fclose(fptr);

  /* Create the memory map name */

  enzo::copy_str(memorymapname, name);
  enzo::append_str(memorymapname, MemoryMapSuffix);

#ifdef USE_MPI
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);
#endif

  /* Read the memory map */

  CommunicationBarrier();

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

    //     if(MyProcessorNumber == ROOT_PROCESSOR)
    //       for(int i=0;i<TotalNumberOfGrids;i++)
    // 	fprintf(stderr,"LevelLookupTable[%" ISYM "] = %" ISYM "\n",i,LevelLookupTable[i]);
  }

  if (HierarchyFileInputFormat == 1) {
    if ((fptr = fopen(hierarchyname, "r")) == NULL) {
      ENZO_VFAIL("Error opening hierarchy file {}.\n", hierarchyname)
    }
  }

  /* Pre-read hierarchy load balancing (memory-balanced + parent-local). */

  int InitialLBNumGrids = 0;
  int *InitialLBProcessors = NULL;
  InitialLoadBalanceHierarchy(fptr, Hfile_id, InitialLBNumGrids, InitialLBProcessors);

  /* Read Data Hierarchy. */

  GridID = 1;
  if (ReadDataHierarchy(fptr, Hfile_id, TopGrid, GridID, NULL, log_fptr, InitialLBNumGrids,
                        InitialLBProcessors) == FAIL) {
    delete[] InitialLBProcessors;
    ENZO_VFAIL("Error in ReadDataHierarchy ({}).\n", hierarchyname)
  }
  delete[] InitialLBProcessors;

  /* If there was trouble reading the boundary file attempt to sanely set them now. */
  /* We do this after all the grids have been read in case the number of baryon fields 
     etc. was modified in that stage. 
     This allows you to add extra fields etc. and then restart. Proceed with caution.

     Note by BWO, April 2019: This code is NEVER USED based on the usage of BRerr above,
     because I have replaced all incidences where BRerr is set to 1 and the code passes through
     to calls to my_exit().  I'm not removing this hunk of code since somebody may find it
     useful one day, but it should be used with care!
  */
  if (BRerr) {
    enzo::print(stderr, "Setting External Boundaries.\n");
    Real Dummy[MAX_DIMENSION];
    int dim;
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      Dummy[dim] = 0.0;
    enzo::print(stderr, "Because of trouble in reading the boundary we reset it now.\n");

    SimpleConstantBoundary = TRUE;

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      if (MetaData.LeftFaceBoundaryCondition[dim] != periodic ||
          MetaData.RightFaceBoundaryCondition[dim] != periodic) {
        SimpleConstantBoundary = FALSE;
      }
    }

    Exterior->Prepare(TopGrid->GridData);

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      Exterior->InitializeExternalBoundaryFace(dim, MetaData.LeftFaceBoundaryCondition[dim],
                                               MetaData.RightFaceBoundaryCondition[dim], Dummy,
                                               Dummy);
      enzo::print(stderr, " {}  {} \n", MetaData.LeftFaceBoundaryCondition[dim],
                  MetaData.RightFaceBoundaryCondition[dim]);
    }

    Exterior->InitializeExternalBoundaryParticles(MetaData.ParticleBoundaryType);

    /*
    HierarchyEntry *NextGrid;
    NextGrid = TopGrid->NextGridThisLevel;
    while (NextGrid != NULL) {
      Exterior->Prepare(NextGrid->GridData);
      NextGrid->GridData->SetExternalBoundaryValues(Exterior);
      NextGrid = NextGrid->NextGridThisLevel;
    }
    */

  } /* Setting External Boundary */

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

  if (io_log)
    fclose(log_fptr);

  return SUCCESS;
}
