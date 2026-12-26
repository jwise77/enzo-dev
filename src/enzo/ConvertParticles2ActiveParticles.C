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
void CollectParticleTypes(char **active_particle_types, int numparticles);

int ActiveParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int level,
                           int NumberOfNewActiveParticles[]);
#ifdef TRANSFER
int RadiativeTransferInitialize(char *ParameterFile, HierarchyEntry &TopGrid, TopGridData &MetaData,
                                ExternalBoundary &Exterior, ImplicitProblemABC *&ImplicitSolver,
                                LevelHierarchyEntry *LevelArray[]);
#endif

#include "DumpPathHelpers.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

#ifdef TRANSFER
int RadiativeTransferReadParameters(FILE *fptr);
#endif
void my_exit(int status);
/*
 * Purpose:
 *   Convert legacy Star/particle objects in an existing Enzo output into ActiveParticle
 *   objects and write the updated hierarchy to <MetaData.GlobalDir>/ActiveParticles.
 *
 * Conversion & I/O Rules:
 *   Parses the input dump prefix and index from ParameterFile, initializes radiative
 *   transfer when compiled with TRANSFER, discovers all convertible particle types globally
 *   so every MPI rank enables an identical EnabledActiveParticles table, converts particles
 *   level-by-level, and writes the converted dataset via Group_WriteAllData.
 *
 * Algorithm Steps:
 *   Step 1: Parse dump path/number, allocate type tables, and initialize radiative transfer.
 *   Step 2: Scan every AMR level to discover active-convertible particle types locally.
 *   Step 3: Reduce type presence across MPI ranks and enable all discovered particle types.
 *   Step 4: Convert particles per level via ActiveParticleHandler_Convert and finalize IDs.
 *   Step 5: Reduce total converted particle count globally and write converted output.
 *
 * MPI & Registration Invariants:
 *   Collective across MPI_COMM_WORLD; MPI_MAX on Masterarray guarantees identical active
 *   particle type registration on every rank prior to conversion and parallel HDF5 output.
 */
int ConvertParticles2ActiveParticles(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                                     HierarchyEntry *TopGrid, TopGridData &MetaData,
                                     ExternalBoundary &Exterior
#ifdef TRANSFER
                                     ,
                                     ImplicitProblemABC *ImplicitSolver
#endif
) {

  // Step 1: Parse dump path/number and initialize per-type discovery buffers.
  HierarchyEntry **Grids;
  int numtypes = 0;

  int maxlevel = 0;
  while (LevelArray[maxlevel] != NULL)
    maxlevel++;
  /* Determine the parameter name prefix and output number */

  int DumpNumber = 0;
  char DumpName[MAX_LINE_LENGTH];
  const char *DumpDir = NULL;
  if (!enzo::io::ParseExistingDumpParameterPath(ParameterFile, MetaData, DumpName, DumpNumber,
                                                DumpDir)) {
    ENZO_FAIL("Cannot determine output type.");
  }

  enzo::append_str(MetaData.GlobalDir, MAX_LINE_LENGTH, "/ActiveParticles");
  int Masterarray[MAX_ACTIVE_PARTICLE_TYPES], RMasterarray[MAX_ACTIVE_PARTICLE_TYPES];

  char **active_particle_types;
  active_particle_types = new char *[MAX_ACTIVE_PARTICLE_TYPES];
  for (int i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    active_particle_types[i] = new char[MAX_LINE_LENGTH];
    enzo::copy_str(active_particle_types[i], MAX_LINE_LENGTH, "");
    Masterarray[i] = 0;
    RMasterarray[i] = 0;
  }
  int global_active_particles = 0;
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
  // Step 2: Scan all AMR levels to discover active particle types on local grids.
  for (int level = 0; level < maxlevel; level++) {
    int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
    for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      numtypes += Grids[grid1]->GridData->DetermineActiveParticleTypes(active_particle_types);
    }
  }
  for (int i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    if (strlen(active_particle_types[i]) > 0) {
      Masterarray[i] = 1;
    }
  }
#ifdef USE_MPI
  // Step 3: Reduce type presence globally and register all discovered active types.
  MPI_Allreduce(&numtypes, &global_active_particles, 1, enzo::mpi_type<int>(), MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(Masterarray, RMasterarray, MAX_ACTIVE_PARTICLE_TYPES, enzo::mpi_type<int>(),
                MPI_MAX, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);
#else
  // Step 3 (serial): Copy local discovery counts and register all discovered active types.
  global_active_particles = numtypes;
  for (int i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++)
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
  for (int i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    if (RMasterarray[i]) {
      if (i == PARTICLE_TYPE_SINGLE_STAR)
        enzo::copy_str(active_particle_types[i], MAX_LINE_LENGTH, "PopIII");
      if (i == PARTICLE_TYPE_CLUSTER)
        enzo::copy_str(active_particle_types[i], MAX_LINE_LENGTH, "CenOstriker");
    }
  }

  // Enable the active particles that were selected.
  for (int i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++) {
    if (strlen(active_particle_types[i]) > 0)
      EnableActiveParticleType(active_particle_types[i]);
  }

  // Step 4: Convert legacy particles level-by-level and finalize active particle IDs.
  int TotalNumberOfNewParticles = 0, GlobalTotalNumberOfNewParticles = 0;

  for (int level = 0; level < maxlevel; level++) {
    int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
    int *NumberOfNewActiveParticles = new int[NumberOfGrids]();
    for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      Grids[grid1]->GridData->ActiveParticleHandler_Convert(
          Grids[grid1]->NextGridThisLevel, level, grid1, NumberOfNewActiveParticles[grid1]);

      TotalNumberOfNewParticles += NumberOfNewActiveParticles[grid1];
    }
    ActiveParticleFinalize(Grids, &MetaData, NumberOfGrids, LevelArray, level,
                           NumberOfNewActiveParticles);
  }

  // Step 5: Sum converted particle counts across ranks and write converted output.
#ifdef USE_MPI
  MPI_Allreduce(&TotalNumberOfNewParticles, &GlobalTotalNumberOfNewParticles, 1,
                enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);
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
  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior,
#ifdef TRANSFER
                     ImplicitSolver,
#endif
                     -1, FALSE, DumpDir);

  return SUCCESS;
}

/*
 * Legacy debug helper intended to gather non-empty active particle type names across MPI
 * ranks onto ROOT_PROCESSOR. Packs populated local type names into ap_types and currently
 * returns early before the MPI_Allgather/deduplication block.
 */
void CollectParticleTypes(char **active_particle_types, int global_active_particles) {
#ifdef USE_MPI
  // Allocate local and rank-gathered string tables sized by global_active_particles.
  std::int32_t my_gsize = 0;
  char **ap_types;
  char **ap_types2;
  MPI_Comm_size(MPI_COMM_WORLD, &my_gsize);
  ap_types = new char *[global_active_particles];
  ap_types2 = new char *[global_active_particles * my_gsize];
  int j = 0;
  // Gather packed type strings across ranks and deduplicate on ROOT_PROCESSOR.
  for (int i = 0; i < global_active_particles; i++) {
    ap_types[j] = new char[MAX_LINE_LENGTH];
    enzo::copy_str(ap_types[j], MAX_LINE_LENGTH, "");
    j = j + 1;
  }

  j = 0;
  for (int i = 0; i < global_active_particles * my_gsize; i++) {
    ap_types2[j] = new char[MAX_LINE_LENGTH];
    enzo::copy_str(ap_types2[j], MAX_LINE_LENGTH, "");
    j = j + 1;
  }

  // Pack populated local type names densely before the early debug return.
  j = 0;
  for (int i = 0; i < MAX_ACTIVE_PARTICLE_TYPES; i++)
    if (strlen(active_particle_types[i]) > 0) {
      enzo::copy_str(ap_types[j], MAX_LINE_LENGTH, active_particle_types[i]);
      j = j + 1;
    }

  for (int i = 0; i < global_active_particles * my_gsize; i++) {
    if (MyProcessorNumber == 75) {
      enzo::print("P{}: ap_types[{}] = {}\n", MyProcessorNumber, i, ap_types[i]);
    }
  }
  return;
  // Gather packed type strings across ranks and deduplicate on ROOT_PROCESSOR.
  for (int i = 0; i < global_active_particles; i++) {
    MPI_Allgather(ap_types[i], MAX_LINE_LENGTH, MPI_CHAR, ap_types2[i], MAX_LINE_LENGTH, MPI_CHAR,
                  MPI_COMM_WORLD);
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    int k = 0;
    for (int i = 0; i < global_active_particles * my_gsize; i++) {
      for (int j = 0; j < i; j++) {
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
