/***********************************************************************
/
/  Convert star objects to actve particles
/
/  written by: John Regan
/  date:       May, 2018
/  modified1:  
/
/  PURPOSE:
/
************************************************************************/
#include "preincludes.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "CosmologyParameters.h"

#define DEBUG 0
void CollectParticleTypes(char **active_particle_types, Eint numparticles);

Eint ActiveParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                            LevelHierarchyEntry *LevelArray[], Eint level,
                            Eint NumberOfNewActiveParticles[]);
#ifdef TRANSFER
Eint RadiativeTransferInitialize(char *ParameterFile, HierarchyEntry &TopGrid,
                                 TopGridData &MetaData, ExternalBoundary &Exterior,
                                 ImplicitProblemABC *&ImplicitSolver,
                                 LevelHierarchyEntry *LevelArray[]);
#endif

Eint Group_WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid,
                        TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                        ImplicitProblemABC *ImplicitSolver,
#endif
                        FLOAT WriteTime = -1, Eint CheckpointDump = FALSE);
Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);

#ifdef TRANSFER
Eint RadiativeTransferReadParameters(FILE *fptr);
#endif
void my_exit(Eint status);
Eint ConvertParticles2ActiveParticles(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                                      HierarchyEntry *TopGrid, TopGridData &MetaData,
                                      ExternalBoundary &Exterior
#ifdef TRANSFER
                                      ,
                                      ImplicitProblemABC *ImplicitSolver
#endif
) {

  HierarchyEntry **Grids;
  Eint numtypes = 0;

  Eint maxlevel = 0;
  while (LevelArray[maxlevel] != NULL)
    maxlevel++;
  /* Determine the parameter name prefix */

  char *cptr;
  Eint DumpNumber;
  char DumpName[MAX_LINE_LENGTH];
  char NumberString[MAX_LINE_LENGTH];
  if ((cptr = strstr(ParameterFile, MetaData.DataDumpName))) {
    enzo::copy_str(DumpName, MetaData.DataDumpName);
  } else if ((cptr = strstr(ParameterFile, MetaData.RestartDumpName))) {
    enzo::copy_str(DumpName, MetaData.RestartDumpName);
  } else if ((cptr = strstr(ParameterFile, MetaData.RedshiftDumpName))) {
    enzo::copy_str(DumpName, MetaData.RedshiftDumpName);
  } else
    ENZO_FAIL("Cannot determine output type.");

  /* Extract output number */

  strncpy(NumberString, ParameterFile + 2, 4);
  NumberString[4] = '\0';
  DumpNumber = atoi(NumberString);

  enzo::append_str(MetaData.GlobalDir, MAX_LINE_LENGTH, "/ActiveParticles");
  Eint Masterarray[MAX_ACTIVE_PARTICLE_TYPES], RMasterarray[MAX_ACTIVE_PARTICLE_TYPES];

  char **active_particle_types;
  active_particle_types = new char *[MAX_ACTIVE_PARTICLE_TYPES];
  for (Eint i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    active_particle_types[i] = new char[MAX_LINE_LENGTH];
    enzo::copy_str(active_particle_types[i], MAX_LINE_LENGTH, "");
    Masterarray[i] = 0;
    RMasterarray[i] = 0;
  }
  Eint global_active_particles = 0;
  if (MyProcessorNumber == ROOT_PROCESSOR)
    printf(
        "%s: You have chosen to read in a file and convert all the particles "
        "found in the output to active particles.\n",
        __FUNCTION__);

  /* Initialize the radiative transfer */

#ifdef TRANSFER
  if (RadiativeTransferInitialize(ParameterFile, *TopGrid, MetaData, Exterior, ImplicitSolver,
                                  LevelArray) == FAIL) {
    enzo::print(stderr, "Error in RadiativeTransferInitialize.\n");
    my_exit(EXIT_FAILURE);
  }
#endif

  /* 
   * Determine what type of star objects exist and populate the 
   * ActiveParticleType array
   */
  for (Eint level = 0; level < maxlevel; level++) {
    Eint NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
    for (Eint grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      numtypes += Grids[grid1]->GridData->DetermineActiveParticleTypes(active_particle_types);
    }
  }
  for (Eint i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    if (strlen(active_particle_types[i]) > 0) {
      Masterarray[i] = 1;
    }
  }
#ifdef USE_MPI
  MPI_Allreduce(&numtypes, &global_active_particles, 1, enzo::mpi_type<Eint>(), MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(Masterarray, RMasterarray, MAX_ACTIVE_PARTICLE_TYPES, enzo::mpi_type<Eint>(),
                MPI_MAX, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);
#else
  global_active_particles = numtypes;
  for (Eint i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++)
    RMasterarray[i] = Masterarray[i];
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("{}: Number of particles found = {}\n", __FUNCTION__, global_active_particles);

#if DEBUG
  /* Now lets collect up the active particle types */
  //CollectParticleTypes(active_particle_types, global_active_particles);
  //if(MyProcessorNumber == ROOT_PROCESSOR)    {
  // for(int i = 0; i < global_active_particles; i++)
  //   fprintf(stdout, "P%" ISYM ": particle type[%" ISYM "] =  %s\n", MyProcessorNumber,
  //	      i, active_particle_types[i]);
  //}
#endif
  /* Copy the active particle names into the arrays mapped from the particle numbers */
  for (Eint i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    if (RMasterarray[i]) {
      if (i == PARTICLE_TYPE_SINGLE_STAR)
        enzo::copy_str(active_particle_types[i], MAX_LINE_LENGTH, "PopIII");
      if (i == PARTICLE_TYPE_CLUSTER)
        enzo::copy_str(active_particle_types[i], MAX_LINE_LENGTH, "CenOstriker");
    }
  }

  // Enable the active particles that were selected.
  for (Eint i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    if (strlen(active_particle_types[i]) > 0)
      EnableActiveParticleType(active_particle_types[i]);
  }

  Eint TotalNumberOfNewParticles = 0, GlobalTotalNumberOfNewParticles = 0;

  for (Eint level = 0; level < maxlevel; level++) {
    Eint NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
    Eint *NumberOfNewActiveParticles = new Eint[NumberOfGrids]();
    for (Eint grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      Grids[grid1]->GridData->ActiveParticleHandler_Convert(
          Grids[grid1]->NextGridThisLevel, level, grid1, NumberOfNewActiveParticles[grid1]);

      TotalNumberOfNewParticles += NumberOfNewActiveParticles[grid1];
    }
    ActiveParticleFinalize(Grids, &MetaData, NumberOfGrids, LevelArray, level,
                           NumberOfNewActiveParticles);
  }

#ifdef USE_MPI
  MPI_Allreduce(&TotalNumberOfNewParticles, &GlobalTotalNumberOfNewParticles, 1,
                enzo::mpi_type<Eint>(), MPI_SUM, MPI_COMM_WORLD);
#else
  GlobalTotalNumberOfNewParticles = TotalNumberOfNewParticles;
#endif
  if (GlobalTotalNumberOfNewParticles && MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("{}: TotalNumberOfNewParticles = {}\n", __FUNCTION__,
                GlobalTotalNumberOfNewParticles);
  /* 
   * The new active particle types have now been created and the star objects destroyed.
   * Write the particles and active particles back to disk
   */
  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior
#ifdef TRANSFER
                     ,
                     ImplicitSolver
#endif
  );

  return SUCCESS;
}

void CollectParticleTypes(char **active_particle_types, Eint global_active_particles) {
#ifdef USE_MPI
  std::int32_t my_gsize = 0;
  char **ap_types;
  char **ap_types2;
  MPI_Comm_size(MPI_COMM_WORLD, &my_gsize);
  ap_types = new char *[global_active_particles];
  ap_types2 = new char *[global_active_particles * my_gsize];
  Eint j = 0;
  for (Eint i = 0; i < global_active_particles; i++) {
    ap_types[j] = new char[MAX_LINE_LENGTH];
    enzo::copy_str(ap_types[j], MAX_LINE_LENGTH, "");
    j = j + 1;
  }

  j = 0;
  for (Eint i = 0; i < global_active_particles * my_gsize; i++) {
    ap_types2[j] = new char[MAX_LINE_LENGTH];
    enzo::copy_str(ap_types2[j], MAX_LINE_LENGTH, "");
    j = j + 1;
  }

  j = 0;
  for (Eint i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++)
    if (strlen(active_particle_types[i]) > 0) {
      enzo::copy_str(ap_types[j], MAX_LINE_LENGTH, active_particle_types[i]);
      j = j + 1;
    }

  for (Eint i = 0; i < global_active_particles * my_gsize; i++) {
    if (MyProcessorNumber == 75) {
      enzo::print("P{}: ap_types[{}] = {}\n", MyProcessorNumber, i, ap_types[i]);
    }
  }
  return;
  for (Eint i = 0; i < global_active_particles; i++) {
    MPI_Allgather(ap_types[i], MAX_LINE_LENGTH, MPI_CHAR, ap_types2[i], MAX_LINE_LENGTH, MPI_CHAR,
                  MPI_COMM_WORLD);
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    Eint k = 0;
    for (Eint i = 0; i < global_active_particles * my_gsize; i++) {
      for (Eint j = 0; j < i; j++) {
        if (strcmp(active_particle_types[j], ap_types2[i]) == 0)
          continue;
      }
      enzo::print("Populating array with {}\n", ap_types2[i]);
      enzo::copy_str(active_particle_types[k++], MAX_LINE_LENGTH, ap_types2[i]);
      // fprintf(stdout, "P%" ISYM ": Enabling particle type[%" ISYM "] =  %s\n", MyProcessorNumber, i, active_particle_types[i]); fflush(stdout);
      //MPI_Barrier(MPI_COMM_WORLD);
    }
  }

  return;
#endif
}
