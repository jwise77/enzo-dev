/***********************************************************************
/
/  COMMUNICATION ROUTINE: COMBINE GRIDS
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <string.h>
#include <vector>
#ifdef USE_MPI
#include "mpi.h"
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankActiveParticleTable.h"

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

/* function prototypes */

/*
 * CommunicationCombineGrids
 *
 * Purpose: Merge a distributed level-0 grid hierarchy across all MPI ranks
 * into a single root-domain Grid on NewHierarchyPointer for serial I/O dumps.
 * When running on a single rank or with ParallelRootGridIO enabled, aliases
 * NewHierarchyPointer directly to OldHierarchy.
 *
 * Algorithm Steps:
 *   Step 1: Compute unified root-grid dimensions, collect all level-0 grids,
 *           and globally reduce per-grid particle counts and old-field presence.
 *   Step 2: Build per-grid interior/interpolated tile descriptors and post
 *           non-blocking receives onto NewGrid (MPI Phase 1).
 *   Step 3: Post non-blocking sends and perform same-rank copies (MPI Phase 2).
 *   Step 4: Complete receives, gather ActiveParticles and MC tracers onto
 *           NewGrid (MPI Phase 3), and link level-1 children under NewHierarchy.
 *
 * MPI / Memory Residency: Collective across MPI_COMM_WORLD; particle counts
 * and old-field availability are synchronized via MPI_Allreduce before posting
 * receives so NewGrid particle offsets and NEW_AND_OLD flags match globally.
 */
int CommunicationCombineGrids(HierarchyEntry *OldHierarchy, HierarchyEntry **NewHierarchyPointer,
                              FLOAT WriteTime, int RestartDump = FALSE) {
  /* If there is only one proc, then just point the new one at the old one. */

  if (NumberOfProcessors == 1 || ParallelRootGridIO == TRUE) {
    *NewHierarchyPointer = OldHierarchy;
    return SUCCESS;
  }

  /* Otherwise generate a new hierarchy entry and proceed. */

  HierarchyEntry *NewHierarchy = new HierarchyEntry;
  *NewHierarchyPointer = NewHierarchy;

  int NumberOfInterpolatedFields = 0;
  int Rank, dim, Dims[MAX_DIMENSION], NewDims[MAX_DIMENSION], SendOffset[MAX_DIMENSION],
      TempDims[MAX_DIMENSION];
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION], CellSize[MAX_DIMENSION];

  /* Compute dims, etc. for new grid assuming it fills entire domain. */

  OldHierarchy->GridData->ReturnGridInfo(&Rank, Dims, Left, Right);
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    if (dim < Rank)
      Dims[dim] -= 2 * NumberOfGhostZones;
    CellSize[dim] = (Right[dim] - Left[dim]) / FLOAT(Dims[dim]);
    NewDims[dim] = enzo::nint((DomainRightEdge[dim] - DomainLeftEdge[dim]) / CellSize[dim]) +
                   ((dim < Rank) ? 2 * NumberOfGhostZones : 0);
  }
  if (debug)
    enzo::print("CombineGrids: NewDims = {} {} {}\n", NewDims[0], NewDims[1], NewDims[2]);

  switch (OutputSmoothedDarkMatter) {
    case 1:
      NumberOfInterpolatedFields = 1;
      break;  // density
    case 2:
      NumberOfInterpolatedFields = 5;
      break;  // + rms velocity + 3-velocity
  }

  /* Generate a new grid. */

  NewHierarchy->GridData = new grid;
  NewHierarchy->GridData->InheritProperties(OldHierarchy->GridData);
  NewHierarchy->GridData->SetGravityParameters(OldHierarchy->GridData->ReturnGravityBoundaryType());
  NewHierarchy->GridData->PrepareGrid(Rank, NewDims, DomainLeftEdge, DomainRightEdge, 0);

  /* Step 1: Collect level-0 grids and synchronize authoritative particle
     counts across all MPI ranks before computing offsets and posting Irecv. */

  std::vector<grid *> old_grids;
  for (HierarchyEntry *Cur = OldHierarchy; Cur != NULL; Cur = Cur->NextGridThisLevel) {
    if (Cur->GridData != NULL) {
      old_grids.push_back(Cur->GridData);
    }
  }
  const int n_old = static_cast<int>(old_grids.size());
  std::vector<int> part_counts(static_cast<std::size_t>(n_old), 0);
  for (int idx = 0; idx < n_old; ++idx) {
    grid *og = old_grids[static_cast<std::size_t>(idx)];
    if (og->ReturnProcessorNumber() == MyProcessorNumber) {
      part_counts[static_cast<std::size_t>(idx)] = og->ReturnNumberOfParticles();
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1 && n_old > 0) {
    MPI_Allreduce(MPI_IN_PLACE, part_counts.data(), n_old, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  std::vector<int> part_offsets(static_cast<std::size_t>(n_old), 0);
  int total_particles = 0;
  for (int idx = 0; idx < n_old; ++idx) {
    old_grids[static_cast<std::size_t>(idx)]->SetNumberOfParticles(
        part_counts[static_cast<std::size_t>(idx)]);
    part_offsets[static_cast<std::size_t>(idx)] = total_particles;
    total_particles += part_counts[static_cast<std::size_t>(idx)];
  }

  /* Verify globally that every subgrid holds old baryon and MHD-CT magnetic
     field arrays when WriteTime >= 0 before selecting NEW_AND_OLD transfer. */
  grid *NewGrid = NewHierarchy->GridData;
  const int NewProc = NewGrid->ReturnProcessorNumber();
  int all_have_old = (WriteTime >= 0) ? 1 : 0;
  if (all_have_old) {
    for (int idx = 0; idx < n_old; ++idx) {
      grid *og = old_grids[static_cast<std::size_t>(idx)];
      if (og->ReturnProcessorNumber() == MyProcessorNumber &&
          (og->GetBoundaryTargetOldFieldHost(enzo::amr::BoundaryFieldTarget::Baryons, 0) == NULL ||
           (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE &&
            (og->OldMagneticField[0] == NULL || og->OldMagneticField[1] == NULL ||
             og->OldMagneticField[2] == NULL)))) {
        all_have_old = 0;
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &all_have_old, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    }
#endif
  }
  const int baryon_new_or_old = (all_have_old != 0) ? NEW_AND_OLD : NEW_ONLY;

  if (MyProcessorNumber == NewProc && total_particles > 0) {
    NewGrid->AllocateNewParticles(total_particles);
  }
  NewGrid->SetNumberOfParticles(total_particles);

  /* Step 2: Build global index-space tile descriptors per old grid and ensure
     host MHD-CT electric-field slabs are allocated on each owning rank. */
  struct CombineTileDesc {
    grid *old_grid;
    int old_proc;
    int start_baryon[3];
    int dim_baryon[3];
    int start_interp[3];
    int dim_interp[3];
    int part_cnt;
    int part_to_start;
  };
  std::vector<CombineTileDesc> tiles(static_cast<std::size_t>(n_old));
  for (int idx = 0; idx < n_old; ++idx) {
    grid *OldGrid = old_grids[static_cast<std::size_t>(idx)];
    CombineTileDesc &td = tiles[static_cast<std::size_t>(idx)];
    td.old_grid = OldGrid;
    td.old_proc = OldGrid->ReturnProcessorNumber();
    td.part_cnt = part_counts[static_cast<std::size_t>(idx)];
    td.part_to_start = part_offsets[static_cast<std::size_t>(idx)];

    OldGrid->ReturnGridInfo(&Rank, TempDims, Left, Right);
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      SendOffset[dim] = (dim < Rank) ? NumberOfGhostZones : 0;
      td.dim_baryon[dim] = TempDims[dim] - 2 * SendOffset[dim];
      td.start_baryon[dim] =
          enzo::nint((Left[dim] - DomainLeftEdge[dim]) / CellSize[dim]) + SendOffset[dim];
      td.dim_interp[dim] = TempDims[dim] - 2 * NumberOfGhostZones;
      td.start_interp[dim] = enzo::nint((Left[dim] - DomainLeftEdge[dim]) / CellSize[dim]);
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE && MyProcessorNumber == td.old_proc) {
      if (OldGrid->ElectricField[0] == NULL || OldGrid->ElectricField[1] == NULL ||
          OldGrid->ElectricField[2] == NULL) {
        OldGrid->EnsureMHDSlabAdopted();
        if (OldGrid->GetMHDSlabHost() == NULL) {
          OldGrid->AllocateMHDSlab(true);
        }
      }
    }
  }

  /* Step 2 (MPI Phase 1): Post non-blocking receives onto NewGrid (on NewProc). */
  CommunicationDirection = COMMUNICATION_POST_RECEIVE;
  for (int idx = 0; idx < n_old; ++idx) {
    CombineTileDesc &td = tiles[static_cast<std::size_t>(idx)];
    if (td.old_proc == NewProc) {
      continue;
    }
    if (MyProcessorNumber == NewProc) {
#ifdef USE_MPI
      const int sb0 = td.start_baryon[0], sb1 = td.start_baryon[1], sb2 = td.start_baryon[2];
      const int db0 = td.dim_baryon[0], db1 = td.dim_baryon[1], db2 = td.dim_baryon[2];
      grid *og = td.old_grid;
      const int op = td.old_proc;
      enzo::mpi::stage_grid_receive(NewGrid, og, 27, /*parallel_safe=*/false, /*g2_readonly=*/true,
                                    [NewGrid, og, op, baryon_new_or_old, sb0, sb1, sb2, db0, db1,
                                     db2](fluxes **[], int[], TopGridData *) -> int {
                                      int st[3] = {sb0, sb1, sb2};
                                      int dm[3] = {db0, db1, db2};
                                      return NewGrid->CommunicationReceiveRegion(
                                          og, op, ALL_FIELDS, baryon_new_or_old, st, dm, FALSE);
                                    });
#endif
      if (NewGrid->CommunicationReceiveRegion(td.old_grid, td.old_proc, ALL_FIELDS,
                                              baryon_new_or_old, td.start_baryon, td.dim_baryon,
                                              FALSE) == FAIL) {
        ENZO_FAIL("Error in grid->CommunicationReceiveRegion (POST_RECEIVE).\n");
      }

      if (NumberOfInterpolatedFields > 0) {
#ifdef USE_MPI
        const int si0 = td.start_interp[0], si1 = td.start_interp[1], si2 = td.start_interp[2];
        const int di0 = td.dim_interp[0], di1 = td.dim_interp[1], di2 = td.dim_interp[2];
        enzo::mpi::stage_grid_receive(NewGrid, og, 28, /*parallel_safe=*/false,
                                      /*g2_readonly=*/true,
                                      [NewGrid, og, op, si0, si1, si2, di0, di1, di2](
                                          fluxes **[], int[], TopGridData *) -> int {
                                        int st[3] = {si0, si1, si2};
                                        int dm[3] = {di0, di1, di2};
                                        return NewGrid->CommunicationReceiveRegion(
                                            og, op, INTERPOLATED_FIELDS, NEW_ONLY, st, dm, FALSE);
                                      });
#endif
        if (NewGrid->CommunicationReceiveRegion(td.old_grid, td.old_proc, INTERPOLATED_FIELDS,
                                                NEW_ONLY, td.start_interp, td.dim_interp,
                                                FALSE) == FAIL) {
          ENZO_FAIL("Error in grid->CommunicationReceiveRegion (INTERPOLATED POST_RECEIVE).\n");
        }
      }
    }
    if (td.part_cnt > 0) {
      if (td.old_grid->CommunicationSendParticles(NewGrid, NewProc, 0, td.part_cnt,
                                                  td.part_to_start) == FAIL) {
        ENZO_FAIL("Error in grid->CommunicationSendParticles (POST_RECEIVE).\n");
      }
    }
  }

  /* Step 3 (MPI Phase 2): Post non-blocking sends and copy same-rank tiles. */
  CommunicationDirection = COMMUNICATION_SEND;
  for (int idx = 0; idx < n_old; ++idx) {
    CombineTileDesc &td = tiles[static_cast<std::size_t>(idx)];
    if (MyProcessorNumber == NewProc || MyProcessorNumber == td.old_proc) {
      if (NewGrid->CommunicationReceiveRegion(td.old_grid, td.old_proc, ALL_FIELDS,
                                              baryon_new_or_old, td.start_baryon, td.dim_baryon,
                                              FALSE) == FAIL) {
        ENZO_FAIL("Error in grid->CommunicationReceiveRegion (SEND).\n");
      }
      if (NumberOfInterpolatedFields > 0) {
        if (NewGrid->CommunicationReceiveRegion(td.old_grid, td.old_proc, INTERPOLATED_FIELDS,
                                                NEW_ONLY, td.start_interp, td.dim_interp,
                                                FALSE) == FAIL) {
          ENZO_FAIL("Error in grid->CommunicationReceiveRegion (INTERPOLATED SEND).\n");
        }
      }
    }
    if (td.part_cnt > 0) {
      if (td.old_grid->CommunicationSendParticles(NewGrid, NewProc, 0, td.part_cnt,
                                                  td.part_to_start) == FAIL) {
        ENZO_FAIL("Error in grid->CommunicationSendParticles (SEND).\n");
      }
    }
  }

  /* Step 4 (MPI Phase 3): Complete receives and gather ActiveParticles/MC tracers. */
  if (CommunicationReceiveHandler() == FAIL) {
    ENZO_FAIL("CommunicationReceiveHandler() error in CommunicationCombineGrids.\n");
  }
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  NewGrid->SetNumberOfParticles(total_particles);

  if (EnabledActiveParticlesCount > 0 && n_old > 0) {
    if (enzo::particles::RankActiveParticleTable::instance().gather_grids_to_target(
            old_grids.data(), n_old, NewGrid, NewProc) == FAIL) {
      ENZO_FAIL("Error in RankActiveParticleTable::gather_grids_to_target.\n");
    }
  }
  if (MCTracerParams.Enabled && n_old > 0) {
    if (enzo::mctp::RankMCTracerStore::instance().gather_grids_to_target(
            old_grids.data(), n_old, NewGrid, NewProc) == FAIL) {
      ENZO_FAIL("Error in RankMCTracerStore::gather_grids_to_target.\n");
    }
  }

  HierarchyEntry *Temp = OldHierarchy;

  /* Create a new first level of hierarchy entries that are all below the
     new one.  Below that, just point back into the old hierarchy. */

  NewHierarchy->ParentGrid = OldHierarchy->ParentGrid;
  NewHierarchy->NextGridNextLevel = NULL;
  NewHierarchy->NextGridThisLevel = NULL;
  Temp = OldHierarchy;
  HierarchyEntry *Previous = NULL;
  while (Temp != NULL) {
    HierarchyEntry *Temp2 = Temp->NextGridNextLevel;

    while (Temp2 != NULL) {
      HierarchyEntry *NewEntry = new HierarchyEntry;
      NewEntry->NextGridThisLevel = Previous;
      NewEntry->NextGridNextLevel = Temp2->NextGridNextLevel;
      NewEntry->ParentGrid = NewHierarchy;
      NewEntry->GridData = Temp2->GridData;
      NewHierarchy->NextGridNextLevel = NewEntry;
      Previous = NewEntry;

      Temp2 = Temp2->NextGridThisLevel;
    }

    Temp = Temp->NextGridThisLevel;
  }

  return SUCCESS;
}
