/***********************************************************************
/
/  COMMUNICATION ROUTINE: LOAD BALANCE ROOT GRIDS
/
/  written by: John Wise
/  date:       July, 2009
/  modified1: Michael Kuhlen
/             Rewrote ASCII input and added HDF5 input.
/  date:      October, 2010
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoTopology.h"

#define LOAD_BALANCE_RATIO 1.05

int LoadBalanceHilbertCurveRootGrids(FLOAT *GridCenters[], int *CellCount, int NumberOfGrids,
                                     int *&RootProcessors);

// ---------------------------------------------------------------------------
// InitialLoadBalanceRootGrids
//
// Purpose: Pre-scans Level-0 root grids from an ASCII or HDF5 hierarchy dump
//   before loading grid payloads and assigns owning MPI ranks across
//   `NumberOfProcessors`.
//
// Assignment & Topology Mapping:
//   Always populates `NumberOfRootGrids` (collective across MPI_COMM_WORLD).
//   When `LoadBalancing == 4` or `5`, reads root-grid dimensions and bounds,
//   normalizes cell centers to [0, 1]^d, and partitions cell-count workloads
//   via `LoadBalanceHilbertCurveRootGrids`. For `LoadBalancing == 5`, logical
//   partition IDs are remapped through `hw_topo->topo_to_mpi_rank` for
//   NUMA/node/switch locality.
//
// Algorithm Steps:
//   Step 1: Count Level-0 grids on ROOT_PROCESSOR and exit early if LB != 4/5.
//   Step 2: Discover hardware topology collectively (when LoadBalancing == 5).
//   Step 3: Read root-grid bounds/cell counts on rank 0 and run Hilbert LB.
//   Step 4: Broadcast `NumberOfRootGrids` and `RootProcessors` across MPI.
//
// MPI / Ownership Invariants:
//   `DiscoverHardwareTopology` and `MPI_Bcast` are collective across
//   `MPI_COMM_WORLD`. Allocates `RootProcessors[NumberOfRootGrids]` on all
//   ranks when `NumberOfRootGrids > 1` (nullified otherwise; caller owns).
// ---------------------------------------------------------------------------
int InitialLoadBalanceRootGrids(FILE *fptr, hid_t Hfile_id, int &NumberOfRootGrids,
                                int *&RootProcessors) {
  if (NumberOfProcessors == 1 || LoadBalancing == 0)
    return SUCCESS;

  /* Declarations */

  char line[MAX_LINE_LENGTH];
  char group_name[MAX_LINE_LENGTH];
  int i, dim, GridID = 1, Rank = 1, dummy, GridDims[MAX_DIMENSION];
  int ThisTask = 0;
  int *Workload = NULL;
  int size;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT *GridCenters[MAX_DIMENSION] = {NULL};

  hid_t group_id, dset_id, attr_id;

  // Step 1: Count Level-0 root grids on rank 0 and synchronize early if LB != 4/5.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    // Assume all Level-0 grids appear at the start of the hierarchy file.

    if (HierarchyFileInputFormat % 2 == 0) {
      group_id = H5Gopen(Hfile_id, "/Level0");
      attr_id = H5Aopen_name(group_id, "NumberOfGrids");
      H5Aread(attr_id, enzo::hdf5_mem_type<int>(), &NumberOfRootGrids);
      H5Aclose(attr_id);
      H5Gclose(group_id);
    }  // ENDIF HDF5 input

    if (HierarchyFileInputFormat == 1) {
      NumberOfRootGrids = 0;
      while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
        if (enzo::read_param(line, "Grid", dummy) > 0)
          NumberOfRootGrids++;

        // Reached the last root grid
        if (strstr(line, "NextGridNextLevel") != NULL)
          break;

      }  // ENDWHILE lines
      rewind(fptr);
    }  // ENDIF ASCII input

  }  // ENDIF root processor

  // If we're doing normal load balancing, synchronize and exit.
  if (LoadBalancing != 4 && LoadBalancing != 5) {
#ifdef USE_MPI
    MPI_Bcast(&NumberOfRootGrids, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif /* USE_MPI */
    return SUCCESS;
  }  // ENDIF LoadBalancing != 4 && != 5

  // Step 2: Collectively discover hardware topology when topology-aware LB == 5.
  const enzo::topo::TopologyInfo *hw_topo = nullptr;
  if (LoadBalancing == 5) {
    const auto &lb_cfg = enzo::lb::GlobalLoadBalanceConfig();
    hw_topo = &enzo::topo::DiscoverHardwareTopology(lb_cfg.ranks_per_numa, lb_cfg.nodes_per_switch,
                                                    lb_cfg.switches_per_group, false);
  }

  // Step 3: Read root-grid geometry on rank 0 and compute Hilbert rank map.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    RootProcessors = new int[NumberOfRootGrids];

    Workload = new int[NumberOfRootGrids];
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      GridCenters[dim] = new FLOAT[NumberOfRootGrids]();
    }

    for (i = 0; i < NumberOfRootGrids; i++)
      Workload[i] = 0;

    // Read the root grids from the hierarchy file
    if (HierarchyFileInputFormat == 1 && fgets(line, MAX_LINE_LENGTH, fptr) == NULL) {
      ENZO_FAIL("Unexpected EOF in hierarchy file.");
    }
    for (i = 0; i < NumberOfRootGrids; i++) {
      if (HierarchyFileInputFormat % 2 == 0) {
        GridID = i + 1;

        enzo::format_to_buf(group_name, "/Level0/Grid{:08d}", GridID);
        group_id = H5Gopen(Hfile_id, group_name);

        attr_id = H5Aopen_name(group_id, "Task");
        H5Aread(attr_id, enzo::hdf5_mem_type<int>(), &ThisTask);
        H5Aclose(attr_id);

        attr_id = H5Aopen_name(group_id, "GridRank");
        H5Aread(attr_id, enzo::hdf5_mem_type<int>(), &Rank);
        H5Aclose(attr_id);

        dset_id = H5Dopen(group_id, "GridDimension");
        H5Dread(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                (void *)GridDims);
        H5Dclose(dset_id);

        dset_id = H5Dopen(group_id, "GridLeftEdge");
        H5Dread(dset_id, enzo::hdf5_mem_type<FLOAT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                (void *)LeftEdge);
        H5Dclose(dset_id);

        dset_id = H5Dopen(group_id, "GridRightEdge");
        H5Dread(dset_id, enzo::hdf5_mem_type<FLOAT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                (void *)RightEdge);
        H5Dclose(dset_id);

        H5Gclose(group_id);

      }  // ENDIF HDF5 input

      if (HierarchyFileInputFormat == 1) {
        Rank = 1;
        line[0] = 0;
        while (line[0] != '\n') {
          if (fgets(line, MAX_LINE_LENGTH, fptr) == NULL)
            break;

          enzo::read_param(line, "Grid", GridID);
          enzo::read_param(line, "Task", ThisTask);
          enzo::read_param(line, "GridRank", Rank);
          switch (Rank) {
            case 1:
              enzo::read_param(line, "GridDimension", *(GridDims));
              enzo::read_param(line, "GridLeftEdge", *(LeftEdge));
              enzo::read_param(line, "GridRightEdge", *(RightEdge));
              break;
            case 2:
              enzo::read_param_array(line, "GridDimension", GridDims, 2);
              enzo::read_param_array(line, "GridLeftEdge", LeftEdge, 2);
              enzo::read_param_array(line, "GridRightEdge", RightEdge, 2);
              break;
            case 3:
              enzo::read_param_array(line, "GridDimension", GridDims, 3);
              enzo::read_param_array(line, "GridLeftEdge", LeftEdge, 3);
              enzo::read_param_array(line, "GridRightEdge", RightEdge, 3);
              break;
            default:
              ENZO_FAIL("Bad grid rank!");
          }  // ENDSWITCH Rank

        }  // ENDWHILE line[0] != '\n' (i.e. end of this grid's hierarchy information)
      }  // ENDIF ASCII input

      // Compute normalized grid center and cell count for Hilbert-curve balancing
      for (dim = 0, size = 1; dim < Rank; dim++) {
        const FLOAT center = FLOAT(0.5) * (LeftEdge[dim] + RightEdge[dim]);
        GridCenters[dim][GridID - 1] =
            (center - DomainLeftEdge[dim]) / (DomainRightEdge[dim] - DomainLeftEdge[dim]);
        size *= GridDims[dim];
      }

      RootProcessors[GridID - 1] = ThisTask;
      Workload[GridID - 1] = size;

      if (GridID == NumberOfRootGrids)
        break;

    }  // loop over root grids

    // reset file pointer for ASCII input
    if (HierarchyFileInputFormat == 1)
      rewind(fptr);

    LoadBalanceHilbertCurveRootGrids(GridCenters, Workload, NumberOfRootGrids, RootProcessors);
    if (LoadBalancing == 5 && hw_topo != nullptr &&
        static_cast<int>(hw_topo->topo_to_mpi_rank.size()) == NumberOfProcessors) {
      for (i = 0; i < NumberOfRootGrids; i++) {
        const int blk = RootProcessors[i];
        if (blk >= 0 && blk < NumberOfProcessors) {
          RootProcessors[i] = hw_topo->topo_to_mpi_rank[static_cast<std::size_t>(blk)];
        }
      }
    }

    delete[] Workload;
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      delete[] GridCenters[dim];

  }  // ENDIF ROOT_PROCESSOR

  // Step 4: Broadcast root grid count and rank map across all MPI ranks.
#ifdef USE_MPI
  MPI_Bcast(&NumberOfRootGrids, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
  if (NumberOfRootGrids > 1) {
    if (MyProcessorNumber != ROOT_PROCESSOR)
      RootProcessors = new int[NumberOfRootGrids];
    MPI_Bcast(RootProcessors, NumberOfRootGrids, enzo::mpi_type<int>(), ROOT_PROCESSOR,
              MPI_COMM_WORLD);
  } else {
    delete[] RootProcessors;
    RootProcessors = NULL;
  }
#endif

  return SUCCESS;
}
