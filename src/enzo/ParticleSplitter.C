/***********************************************************************
/
/  PARTICLE SPLITTER
/
/  written by: Ji-hoon Kim
/  date:       October, 2009
/  modified1:
/
/  PURPOSE: Contains routines to split particles.  Ideal for setting up
/           an initial condition with a relatively low computational cost,
/           and then restarting for an extremely high-resolution
/           re-simulation. See Grid_ParticleSplitter.C for details.
/
/           Currently it implicitly assumes that only DM and conventional
/           star particles get split.  Other particles - which usually
/           become Star class particles - seem to have no reason to be
/           split.  (as of Oct.2009)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdlib.h>
#include <stdio.h>
#include <hdf5.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "CommunicationUtilities.h"
#include "EnzoTableBroadcast.h"
#include "particles/RankParticleStore.h"

#define NO_DEBUG_PS

int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                         int NumberOfGrids, int TotalStarParticleCountPrevious[]);
PINT FindTotalNumberOfParticles(LevelHierarchyEntry *LevelArray[]);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]);

/* Top-level particle-splitting driver: rebuilds the AMR hierarchy, broadcasts any
   HDF5 must-refine particle IDs from MPI root, iterates across all levels for
   ParticleSplitterIterations cycles (capped at MAX_SPLIT_ITERATIONS) updating
   star-particle IDs/counts after each level, and clears ParticleSplitterIterations
   so subsequent restarts do not re-split particles. */
int ParticleSplitter(LevelHierarchyEntry *LevelArray[], int ThisLevel, TopGridData *MetaData) {
  int level, i, grid1;
  HierarchyEntry **Grids;
  int NumberOfGrids;

  /* Rebuild hierarchy to move particles into their correct grids */

  RebuildHierarchy(MetaData, LevelArray, 0);

  /* Return if this does not concern us */

  if (ParticleSplitterIterations <= 0 || ParticleSplitterChildrenParticleSeparation <= 0) {
    return SUCCESS;
  }

  if (ParticleSplitterIterations > MAX_SPLIT_ITERATIONS) {
    enzo::print(stderr,
                "WARNING: Splitting iterations exceeds maximum allowed\n"
                "Resetting to {}\n",
                MAX_SPLIT_ITERATIONS);
    ParticleSplitterIterations = MAX_SPLIT_ITERATIONS;
  }

  /* Find total NumberOfParticles in all grids; this is needed in
     CommunicationUpdateStarParticleCount below */

  MetaData->NumberOfParticles = FindTotalNumberOfParticles(LevelArray);
  NumberOfOtherParticles = MetaData->NumberOfParticles - NumberOfStarParticles;

  /* Read must-refine particle positions if specified */

  long *MustRefineIDs = NULL;
  int NumberOfIDs = 0;

  if (ParticleSplitterMustRefine && ParticleSplitterMustRefineIDFile != NULL) {
    std::int32_t read_ok = 1;
    if (enzo::is_mpi_root()) {
      hid_t file_id = H5Fopen(ParticleSplitterMustRefineIDFile, H5F_ACC_RDONLY, H5P_DEFAULT);
      if (file_id < 0) {
        read_ok = 0;
      } else {
        hid_t dataset_id = H5Dopen2(file_id, "/particle_identifier", H5P_DEFAULT);
        if (dataset_id < 0) {
          read_ok = 0;
        } else {
          hid_t dataspace_id = H5Dget_space(dataset_id);
          hsize_t dims[1] = {0}, maxdims[1] = {0};
          H5Sget_simple_extent_dims(dataspace_id, dims, maxdims);
          H5Sclose(dataspace_id);
          NumberOfIDs = static_cast<int>(dims[0]);
          MustRefineIDs = (NumberOfIDs > 0) ? new long[NumberOfIDs] : NULL;
          if (NumberOfIDs > 0 && H5Dread(dataset_id, H5T_NATIVE_LLONG, H5S_ALL, H5S_ALL,
                                         H5P_DEFAULT, MustRefineIDs) < 0) {
            read_ok = 0;
          }
          H5Dclose(dataset_id);
        }
        H5Fclose(file_id);
      }
    }
    enzo::bcast_value(read_ok);
    if (read_ok == 0) {
      delete[] MustRefineIDs;
      ENZO_VFAIL("Error reading ParticleSplitterMustRefineIDFile {}\n",
                 ParticleSplitterMustRefineIDFile);
    }
    enzo::bcast_value(NumberOfIDs);
    enzo::bcast_alloc_array(MustRefineIDs, static_cast<std::size_t>(NumberOfIDs));
  }

  /* Initialize all star particles if this is a restart */

  for (i = 0; i < ParticleSplitterIterations; i++) {
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY - 1; level++) {
#ifdef DEBUG_PS
      enzo::print(stdout,
                  "MetaData->NumberOfParticles when ParticleSplitter [level={}] starts = {}\n",
                  level, MetaData->NumberOfParticles);
#endif

      NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
      int *TotalStarParticleCountPrevious = new int[NumberOfGrids];

      /* Record the star particle number on each grid,
   will be used in CommunicationUpdateStarParticleCount */

      RecordTotalStarParticleCount(Grids, NumberOfGrids, TotalStarParticleCountPrevious);
      //      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      //  fprintf(stdout, "TotalStarParticleCountPrevious[grid=%" ISYM "] = %" ISYM "\n", grid1,
      //    TotalStarParticleCountPrevious[grid1]);

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
#ifdef DEBUG_PS
        enzo::print(stdout, "ParticleSplitter [grid->NumberOfParticles={}] starts. \n",
                    Grids[grid1]->GridData->ReturnNumberOfParticles());
#endif

        if (Grids[grid1]->GridData->ParticleSplitter(level, i, NumberOfIDs, MustRefineIDs) ==
            FAIL) {
          ENZO_FAIL("Error in grid::ParticleSplitter.\n");
        }

      }  // loop for grid1

      /* Assign indices for star particles and update the star particle counters
   using the same routine in StarParticleFinalize */

      if (CommunicationUpdateStarParticleCount(Grids, MetaData, NumberOfGrids,
                                               TotalStarParticleCountPrevious) == FAIL) {
        delete[] TotalStarParticleCountPrevious;
        delete[] Grids;
        ENZO_FAIL("Error in CommunicationUpdateStarParticleCount.\n");
      }

      delete[] TotalStarParticleCountPrevious;
      delete[] Grids;

    }  // loop for level

    /* Redistribute the particles as the newly created particles
       might have crossed the grid boundaries */

    RebuildHierarchy(MetaData, LevelArray, 0);

    /* Set MetaData->NumberOfParticles again; might be needed somewhere */

    MetaData->NumberOfParticles = FindTotalNumberOfParticles(LevelArray);

#ifdef DEBUG_PS
    enzo::print(stdout, "ParticleSplitter 1 cycle done!\n");
    enzo::print(stdout, "MetaData->NumberOfParticles = {}\n", MetaData->NumberOfParticles);
    enzo::print(stdout, "NumberOfStarParticles now = {}\n", NumberOfStarParticles);
#endif

  }  // loop for i

  /* Set splitter parameter zero; otherwise it will split particles again at next restart */

  delete[] MustRefineIDs;
  ParticleSplitterIterations = 0;

  return SUCCESS;
}

/* Find the total number of particles in all grids
   to update MetaData->NumberOfParticles */

PINT FindTotalNumberOfParticles(LevelHierarchyEntry *LevelArray[]) {
  PINT TotalNumberOfParticles = 0;
  auto &store = enzo::particles::RankParticleStore::instance();
  bool used_store = false;
  if (store.is_initialized() && store.grid_layout_epoch() > 0u && !store.local_grids().empty()) {
    // Verify that the first locally owned grid in LevelArray belongs to RankParticleStore
    // (guards standalone unit-test hierarchies created without ingest_hierarchy).
    grid *first_owned = nullptr;
    for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY && first_owned == nullptr; level++) {
      for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
        if (Temp->GridData != NULL &&
            (NumberOfProcessors <= 1 ||
             Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)) {
          first_owned = Temp->GridData;
          break;
        }
      }
    }
    if (first_owned != nullptr && first_owned->GetParticleStoreLocalGridIdx() >= 0) {
      for (grid *g : store.local_grids()) {
        if (g != nullptr && (NumberOfProcessors <= 1 ||
                             g->ReturnProcessorNumber() == MyProcessorNumber)) {
          TotalNumberOfParticles += g->ReturnNumberOfParticles();
        }
      }
      used_store = true;
    }
  }
  if (!used_store) {
    for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
      for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
        if (Temp->GridData != NULL &&
            (NumberOfProcessors <= 1 ||
             Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)) {
          TotalNumberOfParticles += Temp->GridData->ReturnNumberOfParticles();
        }
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &TotalNumberOfParticles, 1, enzo::mpi_type<PINT>(), MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  return TotalNumberOfParticles;
}

/* Record the star particle number on each grid;
   mostly used in CommunicationUpdateStarParticleCount */

void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]) {
  /* Record owned-grid counts locally with zero MPI collectives.
     CommunicationUpdateStarParticleCount exchanges only sparse per-grid deltas. */
  for (int grid = 0; grid < NumberOfGrids; grid++) {
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      TotalStarParticleCountPrevious[grid] = Grids[grid]->GridData->ReturnNumberOfStarParticles();
      Grids[grid]->GridData->SetRecordedNumberOfParticles(
          Grids[grid]->GridData->ReturnNumberOfParticles());
    } else {
      TotalStarParticleCountPrevious[grid] = 0;
    }
  }
}
