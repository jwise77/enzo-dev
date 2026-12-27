/***********************************************************************
/
/  COMMUNICATION ROUTINE: PARTITION GRID
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:  Robert Harkness
/  date:       March, 2006
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoTopology.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankActiveParticleTable.h"

// Function prototypes

int Enzo_Dims_create(int nnodes, int ndims, int *dims);
int LoadBalanceHilbertCurve(grid *GridPointers[], int NumberOfGrids, int *&NewProcessorNumber);
int CommunicationSyncNumberOfParticles(grid *GridPointer[], int NumberOfGrids);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

#define USE_OLD_CPU_DISTRIBUTION

/* This option code ensures that in nested grid sims, the children grids are not split between two grids at level-1.
   It is off by default. */
#define CONTAINED_WITHIN_PARENT_OFF

#ifdef CONTAINED_WITHIN_PARENT
int *AllStartIndex[MAX_STATIC_REGIONS][MAX_DIMENSION];
int AllDims[MAX_STATIC_REGIONS][MAX_DIMENSION];
FLOAT AllLeftEdge[MAX_STATIC_REGIONS][MAX_DIMENSION];
bool FirstTimeCalled = true;
#endif

// Partitions a root or static hierarchy `Grid` across `NumberOfCores` MPI ranks
// (times `NumberOfRootGridTilesPerDimensionPerProcessor`) and distributes the new
// tiles across processors.
//
// Decomposition honors `UserDefinedRootGridLayout` when specified, otherwise
// factors `NumberOfCores` via `Enzo_Dims_create` with the smallest factor along
// dim 0. Interior tile widths along dim 0 are rounded to even counts for real-to-
// complex FFT compatibility; optional `CONTAINED_WITHIN_PARENT` aligns splits with
// parent tile boundaries. On a single rank with auto layout, grids whose minimum
// tile edge would fall below 32 cells are left unsplit to avoid ghost inflation.
//
// Algorithm steps:
//   Step 1: Synchronize ranks, attach RandomForcing slots, and pick layout.
//   Step 2: Compute tile dimensions and start indices (optionally nested).
//   Step 3: Allocate child grids and record 1-based IDs in under-subgrid field.
//   Step 4: Scatter particles, active particles, and MC tracers onto local tiles,
//           optionally computing Hilbert-curve (LB4/LB5) target ranks.
//   Step 5: Move grid data and rank-local particle/tracer tables via 3-phase
//           non-blocking CommunicationMoveGrid and assign processor ownership.
//   Step 6: Free OldGrid/temporaries, invalidate MPI neighborhood plans, barrier.
//
// MPI & conservation invariants: particle masses scale by `prod(ref_factors)`
// (unity for same-level tiles), RandomForcing slots are detached on exit, and
// collectives/barriers assume every rank enters with matching `Grid` metadata.
int CommunicationPartitionGrid(HierarchyEntry *Grid, int gridnum) {
  if (NumberOfCores * NumberOfRootGridTilesPerDimensionPerProcessor == 1)
    return SUCCESS;

  // Declarations

  int Rank, dim, i, j, k, ijk, Dims[MAX_DIMENSION], Layout[] = {0, 0, 0};
  int TempDims[MAX_DIMENSION] /* , TempStart[MAX_DIMENSION] */;
  int *GridDims[MAX_DIMENSION], *StartIndex[MAX_DIMENSION];
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  if (debug)
    enzo::print("Enter CommunicationPartitionGrid.\n");

  // Step 1: Synchronize ranks, temporarily attach RandomForcing slots to
  // BaryonFields for partitioning, and determine the processor tile layout.

  CommunicationBarrier();

  if (RandomForcing == 1 && ParallelRootGridIO != 1)
    Grid->GridData->AppendForcingToBaryonFields();  //AK

  /* Compute side length of root grid. */

  Grid->GridData->ReturnGridInfo(&Rank, Dims, Left, Right);

  for (dim = 0; dim < Rank; dim++)
    Dims[dim] -= 2 * NumberOfGhostZones;

  Real Edge = enzo::pow(Real(Dims[0] * Dims[1] * Dims[2]) / Real(NumberOfCores), 1 / Real(Rank));

  /* Calculate grid layout across cores. */

  int LayoutTemp[] = {0, 0, 0};

  /* If defined, use user defined Processor Topology. */
  if (UserDefinedRootGridLayout[0] != INT_UNDEFINED &&
      UserDefinedRootGridLayout[1] != INT_UNDEFINED &&
      UserDefinedRootGridLayout[2] != INT_UNDEFINED) {
    for (dim = 0; dim < Rank; dim++) {
      Layout[dim] = UserDefinedRootGridLayout[dim];
    }
  } else {
    int Nnodes = NumberOfCores;
    int Ndims = Rank;
    int LayoutDims[] = {0, 0, 0};

    if (Enzo_Dims_create(Nnodes, Ndims, LayoutDims) != SUCCESS) {
      ENZO_FAIL("Error in Enzo_Dims_create.");
    }

    for (dim = 0; dim < Rank; dim++) {
      LayoutTemp[dim] = LayoutDims[dim];
    }

    /* Swap layout because we want smallest value to be at Layout[0]. */
    for (dim = 0; dim < Rank; dim++) {
      Layout[dim] = LayoutTemp[Rank - 1 - dim] * NumberOfRootGridTilesPerDimensionPerProcessor;
    }
  }

  /* On a single MPI rank, avoid splitting a small root grid into ghost-zone-dominated
     tiles (min active dimension < 32 inflates 32^3 cells+ghosts by +55% in PPM hydro);
     single-grid Level_00 kernels scale across OpenMP threads directly. */
  if (NumberOfProcessors == 1 && UserDefinedRootGridLayout[0] == INT_UNDEFINED &&
      NumberOfRootGridTilesPerDimensionPerProcessor == 1) {
    int min_tile_dim = Dims[0];
    for (dim = 0; dim < Rank; dim++) {
      if (Layout[dim] > 0) {
        int td = Dims[dim] / Layout[dim];
        if (td < min_tile_dim)
          min_tile_dim = td;
      }
    }
    if (min_tile_dim < 32) {
      if (RandomForcing == 1 && ParallelRootGridIO != 1)
        Grid->GridData->RemoveForcingFromBaryonFields();
      return SUCCESS;
    }
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(stderr, "ENZO_layout {} x {} x {}\n", Layout[0], Layout[1], Layout[2]);
  }

  // Step 2: Compute per-axis tile widths and start indices; keep interior dim-0
  // widths even for FFT compatibility and optionally align with parent slabs.

  int NumberOfNewGrids = 1;
  int DisplacementCount;
  Real ExactDims, ExactCount;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    /* Compute number of new grids along this dimension. */

    if (Layout[dim] == 0)
      Layout[dim] = enzo::max(enzo::nint((Real)(Dims[dim]) / Edge), 1);

    GridDims[dim] = new int[Layout[dim]];
    StartIndex[dim] = new int[Layout[dim]];

    /* Compute dims and start indexes of the grids along this dim. */

    ExactDims = Real(Dims[dim]) / Real(Layout[dim]);
    ExactCount = 0;
    DisplacementCount = 0;

    for (i = 0; i < Layout[dim]; i++) {
      ExactCount += ExactDims;

      /* Compute the integer number of cells along this dimension
	 (if dim == 0 then make sure it is even as well since the FFT
	 requires this). */

      if (i < Layout[dim] - 1)
        GridDims[dim][i] = enzo::nint(ExactCount * 0.5) * 2 - DisplacementCount;
      else
        GridDims[dim][i] = enzo::nint(ExactCount) - DisplacementCount;

      StartIndex[dim][i] = DisplacementCount;
      DisplacementCount += GridDims[dim][i];
    }

    NumberOfNewGrids *= Layout[dim];
  }

  /* If specified, ensure that the new grids are contained within the
     partitions of the parent grid */

#ifdef CONTAINED_WITHIN_PARENT

  int ParentGridNum, NumberOfCoarseSlabs, CoarseSlab, ThisSlab, FirstCoarseSlab;
  int ThisStartIndex, ThisEndIndex, ThisWidth, NumberOfSlabs, CoarseLimit;
  int NumberOfCoarseSlabsLeft, ThisLevel;
  int ParentDims[MAX_DIMENSION];
  int *CoarseEdges;
  Real ExactDimsLeft, ThisExactDims;
  FLOAT ParentLeftEdge[MAX_DIMENSION], ParentRightEdge[MAX_DIMENSION];
  bool FoundIt;
  HierarchyEntry *TempGrid;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (FirstTimeCalled) {
      for (i = 0; i < MAX_STATIC_REGIONS; i++) {
        for (j = 0; j < MAX_DIMENSION; j++) {
          AllStartIndex[i][j] = NULL;
          AllLeftEdge[i][j] = FLOAT_UNDEFINED;
          AllDims[i][j] = INT_UNDEFINED;
        }
      }
      FirstTimeCalled = false;
    }

    // Determine this level by going up the AMR tree
    ThisLevel = 0;
    TempGrid = Grid;
    while (TempGrid->ParentGrid != NULL) {
      TempGrid = TempGrid->ParentGrid;
      ThisLevel++;
    }

    if (Grid->ParentGrid != NULL) {
      // Find parent in static regions.  If level==1, then it has to be
      // the root grid.
      ParentGridNum = INT_UNDEFINED;

      if (ThisLevel == 1) {
        ParentGridNum = 0;
      } else {
        Grid->ParentGrid->GridData->ReturnGridInfo(&Rank, ParentDims, ParentLeftEdge,
                                                   ParentRightEdge);
        for (i = 0; i < MAX_STATIC_REGIONS; i++) {
          // If we're at the end of the list, stop
          if (StaticRefineRegionLevel[i] == INT_UNDEFINED)
            break;
          FoundIt = true;
          for (dim = 0; dim < MAX_DIMENSION; dim++)
            FoundIt &= (ParentLeftEdge[dim] >= StaticRefineRegionLeftEdge[i][dim]) &&
                       (ParentRightEdge[dim] <= StaticRefineRegionRightEdge[i][dim]) &&
                       (ThisLevel - 1 == StaticRefineRegionLevel[i] + 1);
          if (FoundIt) {
            ParentGridNum = i + 1;
            break;
          }
        }  // ENDFOR static regions

      }  // ENDELSE ThisLevel == 1

      if (ParentGridNum == INT_UNDEFINED) {
        ENZO_VFAIL("CommunicationPartitionGrid: grid {} ({}), Parent not found?\n", gridnum,
                   ThisLevel)
      }

      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        // If there's only one slab, it's easy
        if (Layout[dim] == 1) {
          GridDims[dim][0] = Dims[dim];
          StartIndex[dim][0] = 0;
          continue;
        }

        CoarseEdges = new int[Layout[dim]];

        // Calculate partitioned parent edges in units of this grid's
        // cell width.  Assume that gridnum = 0 is the root partitioned
        // grid.
        for (i = 0; i < Layout[dim]; i++)
          CoarseEdges[i] = 2 * AllStartIndex[ParentGridNum][dim][i] -
                           enzo::nint((Left[dim] - AllLeftEdge[ParentGridNum][dim]) *
                                      AllDims[0][dim] * enzo::pow(RefineBy, ThisLevel));

        // Count the number of coarse slabs that overlap with this grid
        NumberOfCoarseSlabs = 0;
        for (i = 0; i < Layout[dim] - 1; i++)
          if ((CoarseEdges[i] >= 0 && CoarseEdges[i] < Dims[dim]) ||
              (CoarseEdges[i + 1] >= 0 && CoarseEdges[i + 1] < Dims[dim]))
            NumberOfCoarseSlabs++;
        if (CoarseEdges[Layout[dim] - 1] >= 0 && CoarseEdges[Layout[dim] - 1] < Dims[dim])
          NumberOfCoarseSlabs++;

        // Determine the first coarse slab that overlaps
        CoarseSlab = 0;
        ThisSlab = 0;
        while (CoarseEdges[CoarseSlab] <= 0 && CoarseSlab + 1 < Layout[dim])
          CoarseSlab++;
        FirstCoarseSlab = CoarseSlab;

        /* Loop over all contained coarse slabs and split them
	 accordingly.  There must exist some buffer between grids,
	 i.e. original child and parent grids cannot have the same
	 edges. */

        while (ThisSlab < Layout[dim]) {
          // Get left and right edge of coarse slab, making sure that
          // they don't go outside of the original grid.
          if (CoarseSlab < NumberOfCoarseSlabs + FirstCoarseSlab && CoarseSlab < Layout[dim])
            ThisEndIndex = enzo::min(CoarseEdges[CoarseSlab], Dims[dim]);
          else
            ThisEndIndex = Dims[dim];
          ThisStartIndex = enzo::max(CoarseEdges[CoarseSlab - 1], 0);
          ThisWidth = ThisEndIndex - ThisStartIndex;

          // How many coarse slabs are left
          NumberOfCoarseSlabsLeft = NumberOfCoarseSlabs - (CoarseSlab - FirstCoarseSlab);

          // Optimal splitting size and number of blocks within this coarse slab
          ExactDimsLeft = Real(Dims[dim] - ThisStartIndex) / (Layout[dim] - ThisSlab);
          NumberOfSlabs = enzo::max(enzo::nint(Real(ThisWidth) / ExactDimsLeft), 1);

          // Ensure that we don't over-split the current coarse slab so
          // we have enough slabs left for the remaining coarse slabs.
          CoarseLimit = NumberOfCoarseSlabsLeft - (Layout[dim] - ThisSlab) + 1;
          if (CoarseLimit > 0 && ThisEndIndex != Dims[dim])
            NumberOfSlabs = enzo::min(NumberOfSlabs, CoarseLimit);

          // Now we can split the coarse slab
          ThisExactDims = Real(ThisWidth) / NumberOfSlabs;
          ExactCount = 0.0;
          DisplacementCount = 0;

          for (i = 0; i < NumberOfSlabs; i++) {
            ExactCount += ThisExactDims;
            GridDims[dim][ThisSlab + i] = enzo::nint(0.5 * ExactCount) * 2 - DisplacementCount;
            StartIndex[dim][ThisSlab + i] = ThisStartIndex + DisplacementCount;
            DisplacementCount += GridDims[dim][ThisSlab + i];
          }  // ENDFOR split coarse slab

          CoarseSlab++;
          ThisSlab += NumberOfSlabs;

        }  // ENDWHILE slabs

        delete[] CoarseEdges;

      }  // ENDFOR dims

    }  // ENDIF parent exists

    /* Store this level's new partitions for use later */

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      AllStartIndex[gridnum][dim] = new int[Layout[dim]];
      AllLeftEdge[gridnum][dim] = Left[dim];
      AllDims[gridnum][dim] = Dims[dim];
      for (i = 0; i < Layout[dim]; i++)
        AllStartIndex[gridnum][dim][i] = StartIndex[dim][i];
    }

  }  // ENDIF ROOT_PROCESSOR

  // Broadcast values to all processors
#ifdef USE_MPI
  MPI_Datatype DataTypeInt = enzo::mpi_type<int>();
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    MPI_Bcast(GridDims[dim], Layout[dim], DataTypeInt, ROOT_PROCESSOR, MPI_COMM_WORLD);
    MPI_Bcast(StartIndex[dim], Layout[dim], DataTypeInt, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif

#endif /* CONTAINED_WITHIN_PARENT */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("PartitionGrid (on all processors): Layout = {} {} {}\n", Layout[0], Layout[1],
                Layout[2]);
    enzo::print("NumberOfNewGrids = {}\n", NumberOfNewGrids);

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      enzo::print("GridDims[{}]: ", dim);
      for (i = 0; i < Layout[dim]; i++) {
        enzo::print(" {}", GridDims[dim][i]);
      }
      enzo::print("\n");
    }
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      enzo::print("StartIndex[{}]: ", dim);
      for (i = 0; i < Layout[dim]; i++) {
        enzo::print(" {}", StartIndex[dim][i]);
      }
      enzo::print("\n");
    }
  }

  /*
  if ((ProblemType == 30) && (ParallelRootGridIO == 1) && (ParallelParticleIO == 1))
  {
    printf("Unigrid: %" ISYM"\n", Unigrid);
    printf("Set Unigrid = 1\n");
    Unigrid = 1;
  }
*/

  // Step 3: Zero OldGrid's under-subgrid field, instantiate the new child grid
  // linked list, and stamp 1-based tile indices for subsequent particle routing.

  if (!ParallelRootGridIO) {
    if (debug)
      enzo::print("Call ZeroSUS on TopGrid\n");
    Grid->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
  }

  /* Generate this many grids (on this processor). */

  /*
  Unigrid = 0;
  if (debug) printf("Re-set Unigrid = 0\n");
*/

  if (debug)
    enzo::print("Grid structure: {}\n", (int)(sizeof(grid)));
  if (debug)
    enzo::print("SubGrids structure: {}\n",
                (int)((Layout[0] * Layout[1] * Layout[2]) * sizeof(grid)));

  grid *NewGrid, *OldGrid = Grid->GridData;
  grid **SubGrids = new grid *[Layout[0] * Layout[1] * Layout[2]];
  HierarchyEntry *ThisGrid;

  int gridcounter = 0;

  for (k = 0; k < Layout[2]; k++)
    for (j = 0; j < Layout[1]; j++)
      for (i = 0; i < Layout[0]; i++) {
        /* Allocate a new grid hierarchy entry and insert into linked list. */

        if (gridcounter == 0)
          ThisGrid = Grid;
        else {
          ThisGrid = new HierarchyEntry;
          ThisGrid->NextGridThisLevel = Grid->NextGridThisLevel;
          ThisGrid->NextGridNextLevel = NULL;
          ThisGrid->ParentGrid = Grid->ParentGrid;
          Grid->NextGridThisLevel = ThisGrid;
        }

        /* Allocate a new grid and prepare it. */

        NewGrid = new grid;
        ThisGrid->GridData = NewGrid;
        NewGrid->InheritProperties(OldGrid);
        NewGrid->SetGravityParameters(OldGrid->ReturnGravityBoundaryType());

        /* Compute grid region. */

        //      printf("GC K J I: %" ISYM" %" ISYM" %" ISYM" %" ISYM"\n",gridcounter,k,j,i);

        for (dim = 0; dim < MAX_DIMENSION; dim++) {
          ijk = (dim == 0) ? i : ((dim == 1) ? j : k);
          TempDims[dim] = GridDims[dim][ijk];
          LeftEdge[dim] =
              Left[dim] + (Right[dim] - Left[dim]) * FLOAT(StartIndex[dim][ijk]) / FLOAT(Dims[dim]);
          RightEdge[dim] = Left[dim] + (Right[dim] - Left[dim]) *
                                           FLOAT(StartIndex[dim][ijk] + TempDims[dim]) /
                                           FLOAT(Dims[dim]);
          if (dim < Rank)
            TempDims[dim] += 2 * NumberOfGhostZones;

          //        printf("  LeftEdge[%" ISYM"] = %8.4" FSYM"  RightEdge[%" ISYM"] = %8.4" FSYM"\n",
          //               dim, LeftEdge[dim], dim, RightEdge[dim]);
        }

        NewGrid->PrepareGrid(Rank, TempDims, LeftEdge, RightEdge, 0);

        /* Record this subgrid number in the oldgrid's undersubgrid field. */

        //      printf("Call ZeroSUS on OldGrid with Value = %10.4e\n", float(gridcounter+1));
        if (!ParallelRootGridIO)
          if (OldGrid->ZeroSolutionUnderSubgrid(NewGrid, ZERO_UNDER_SUBGRID_FIELD,
                                                Real(gridcounter + 1)) == FAIL) {
            ENZO_FAIL("Error in grid->ZeroSolutionUnderSubgrid.");
          }
        SubGrids[gridcounter] = NewGrid;

        gridcounter++;
      }

  Unigrid = 0;
  if (debug)
    enzo::print("Re-set Unigrid = 0\n");

  // Step 4: Scatter particles, active particles, and MC tracers to local tiles
  // (while still owned by OldGrid's rank) and synchronize particle counts.

  if (!ParallelRootGridIO) {
    const int old_np = OldGrid->ReturnNumberOfParticles();
    Real ref_factors[MAX_DIMENSION] = {Real(1), Real(1), Real(1)};
    Real mass_inc = Real(1);
    if (gridcounter > 0 && MyProcessorNumber == OldGrid->ReturnProcessorNumber()) {
      OldGrid->ComputeRefinementFactorsFloat(SubGrids[0], ref_factors);
      for (int d = 0; d < Rank; ++d) {
        mass_inc *= ref_factors[d];
      }
    }
    // Route regular particles on the owning rank via OldGrid's 1-based
    // under-subgrid field (`sub_field`), then pre-count per-tile allocations.
    if (old_np > 0 && gridcounter > 0) {
      if (MyProcessorNumber == OldGrid->ReturnProcessorNumber()) {
        OldGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
        const Real *sub_field = OldGrid->AccessBaryonField(OldGrid->ReturnNumberOfBaryonFields());
        if (sub_field == NULL) {
          ENZO_FAIL("CommunicationPartitionGrid: subgrid field not present.\n");
        }
        std::vector<int> p_to_sub(static_cast<std::size_t>(old_np), -1);
        std::vector<int> sub_cnt(static_cast<std::size_t>(gridcounter), 0);
        const int clamped_rank = enzo::min(enzo::max(Rank, 0), MAX_DIMENSION);
        const int gd0 = OldGrid->GetGridDimension(0);
        const int gd1 = OldGrid->GetGridDimension(1);
        for (int pi = 0; pi < old_np; ++pi) {
          int ci[MAX_DIMENSION] = {0, 0, 0};
          for (int d = 0; d < clamped_rank; ++d) {
            const FLOAT cw = OldGrid->GetCellWidthSafe(d);
            const FLOAT cle = OldGrid->GetGridLeftEdge(d) -
                              cw * static_cast<FLOAT>(OldGrid->GetGridStartIndex(d));
            const int raw = static_cast<int>((OldGrid->GetParticlePositionHost(d)[pi] - cle) / cw);
            ci[d] = enzo::max(enzo::min(OldGrid->GetGridEndIndex(d), raw),
                              OldGrid->GetGridStartIndex(d));
          }
          const int idx = (ci[2] * gd1 + ci[1]) * gd0 + ci[0];
          const int sg = enzo::nint(sub_field[idx]) - 1;
          if (sg < -1 || sg >= gridcounter) {
            ENZO_VFAIL("CommunicationPartitionGrid: subgrid ({}/{}) out of range.\n", sg,
                       gridcounter);
          }
          p_to_sub[static_cast<std::size_t>(pi)] = sg;
          if (sg >= 0) {
            ++sub_cnt[static_cast<std::size_t>(sg)];
          }
        }
        // Allocate exact per-tile particle arrays and scatter particle state,
        // multiplying masses by `mass_inc`, before discarding OldGrid's arrays.
        for (int sg = 0; sg < gridcounter; ++sg) {
          if (sub_cnt[static_cast<std::size_t>(sg)] > 0) {
            SubGrids[sg]->AllocateNewParticles(sub_cnt[static_cast<std::size_t>(sg)]);
            SubGrids[sg]->SetNumberOfParticles(0);
          }
        }
        for (int pi = 0; pi < old_np; ++pi) {
          const int sg = p_to_sub[static_cast<std::size_t>(pi)];
          if (sg < 0) {
            continue;
          }
          grid *dst_g = SubGrids[sg];
          const int n = dst_g->ReturnNumberOfParticles();
          dst_g->GetParticleMassHost()[n] = OldGrid->GetParticleMassHost()[pi] * mass_inc;
          dst_g->GetParticleNumberHost()[n] = OldGrid->GetParticleNumberHost()[pi];
          dst_g->GetParticleTypeHost()[n] = OldGrid->GetParticleTypeHost()[pi];
          for (int d = 0; d < clamped_rank; ++d) {
            dst_g->GetParticlePositionHost(d)[n] = OldGrid->GetParticlePositionHost(d)[pi];
            dst_g->GetParticleVelocityHost(d)[n] = OldGrid->GetParticleVelocityHost(d)[pi];
          }
          for (int a = 0; a < NumberOfParticleAttributes; ++a) {
            dst_g->GetParticleAttributeHost(a)[n] = OldGrid->GetParticleAttributeHost(a)[pi];
          }
          dst_g->SetNumberOfParticles(n + 1);
        }
        OldGrid->DeleteParticles();
        OldGrid->SetNumberOfParticles(0);
      }
    }
    // Clone each active particle into its containing tile with mass scaled by
    // `mass_inc`, then clear OldGrid's active-particle list.
    if (EnabledActiveParticlesCount > 0 && gridcounter > 0 &&
        MyProcessorNumber == OldGrid->ReturnProcessorNumber() &&
        OldGrid->ReturnNumberOfActiveParticles() > 0) {
      auto &ap_list = OldGrid->ReturnActiveParticles();
      for (int ai = 0; ai < ap_list.size(); ++ai) {
        ActiveParticleType *ap = ap_list[ai];
        if (ap == nullptr) {
          continue;
        }
        for (int sg = 0; sg < gridcounter; ++sg) {
          if (SubGrids[sg]->PointInGrid(ap->ReturnPosition())) {
            ActiveParticleType *cl = ap->clone();
            cl->AdjustMassByFactor(static_cast<double>(mass_inc));
            cl->AssignCurrentGrid(SubGrids[sg]);
            cl->SetGridID(SubGrids[sg]->GetGridID());
            ActiveParticleList<ActiveParticleType> one(1);
            one.copy_and_insert(*cl);
            SubGrids[sg]->AddActiveParticles(one, 0, 1);
            SubGrids[sg]->CorrectActiveParticleCounts();
            SubGrids[sg]->ReallocateActiveParticleAcceleration();
            delete cl;
            break;
          }
        }
      }
      OldGrid->DeleteActiveParticles();
    }
    // Partition Monte Carlo tracers across the new tiles, release the temporary
    // under-subgrid baryon slot, and sync global tile particle counts.
    if (MCTracerParams.Enabled && gridcounter > 0) {
      if (enzo::mctp::RankMCTracerStore::instance().partition_grid_to_subgrids(
              OldGrid, SubGrids, gridcounter) == FAIL) {
        ENZO_FAIL("Error in RankMCTracerStore::partition_grid_to_subgrids.\n");
      }
    }
    if (MyProcessorNumber == OldGrid->ReturnProcessorNumber() && gridcounter > 0) {
      OldGrid->FreeBaryonFieldSlot(OldGrid->ReturnNumberOfBaryonFields());
    }
    CommunicationSyncNumberOfParticles(SubGrids, gridcounter);
  }

  // Optional Hilbert-curve rank assignment (LB4/LB5); LB5 remaps logical curve
  // partitions onto physical topology order via `hw_topo.topo_to_mpi_rank`.
  int *PartitionProcessorNumbers = NULL;
  if (LoadBalancing == 4 || LoadBalancing == 5) {
    LoadBalanceHilbertCurve(SubGrids, gridcounter, PartitionProcessorNumbers);
    if (LoadBalancing == 5 && PartitionProcessorNumbers != NULL && NumberOfProcessors > 1) {
      const auto &lb_cfg = enzo::lb::GlobalLoadBalanceConfig();
      const auto &hw_topo = enzo::topo::DiscoverHardwareTopology(
          lb_cfg.ranks_per_numa, lb_cfg.nodes_per_switch, lb_cfg.switches_per_group, false);
      if (static_cast<int>(hw_topo.topo_to_mpi_rank.size()) == NumberOfProcessors) {
        for (int m = 0; m < gridcounter; ++m) {
          const int blk = PartitionProcessorNumbers[m];
          if (blk >= 0 && blk < NumberOfProcessors) {
            PartitionProcessorNumbers[m] = hw_topo.topo_to_mpi_rank[static_cast<std::size_t>(blk)];
          }
        }
      }
    }
  }

  // Step 5: Distribute tiles across ranks via 3-phase non-blocking
  // CommunicationMoveGrid. `SubGrids[m]` stays aligned with
  // `PartitionProcessorNumbers[m]`; fallback cyclic order follows `ThisGrid`.

  CommunicationBarrier();

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Grid distribution\n");

  // Build target rank table from Hilbert assignment or cyclic linked-list order.
  std::vector<int> TargetProcs(static_cast<std::size_t>(gridcounter), ROOT_PROCESSOR);
  if (PartitionProcessorNumbers != NULL) {
    for (int m = 0; m < gridcounter; ++m) {
      TargetProcs[static_cast<std::size_t>(m)] = PartitionProcessorNumbers[m];
    }
  } else {
    int walk_ord = 0;
    for (ThisGrid = Grid; ThisGrid != NULL && walk_ord < gridcounter;
         ThisGrid = ThisGrid->NextGridThisLevel, ++walk_ord) {
      for (int m = 0; m < gridcounter; ++m) {
        if (SubGrids[m] == ThisGrid->GridData) {
          TargetProcs[static_cast<std::size_t>(m)] = walk_ord % NumberOfProcessors;
          break;
        }
      }
    }
  }

  // In-core path: copy OldGrid zones into each tile on the root rank and post
  // all receives before sends so CommunicationMoveGrid executes non-blockingly.
  if (ParallelRootGridIO == FALSE) {
    FLOAT Zero[] = {0, 0, 0};
    for (int m = 0; m < gridcounter; ++m) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        SubGrids[m]->AllocateGrids();
      }
      if (SubGrids[m]->CopyZonesFromGrid(OldGrid, Zero) == FAIL) {
        ENZO_FAIL("Error in grid->CopyZonesFromGrid.");
      }
      if (SubGrids[m]->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge) == FAIL) {
        ENZO_FAIL("Error in grid->ReturnGridInfo.");
      }
    }

    // Post all MPI receives before issuing matching sends for tile migration.
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    for (int m = 0; m < gridcounter; ++m) {
      SubGrids[m]->CommunicationMoveGrid(TargetProcs[static_cast<std::size_t>(m)]);
    }

    CommunicationDirection = COMMUNICATION_SEND;
    for (int m = 0; m < gridcounter; ++m) {
      SubGrids[m]->CommunicationMoveGrid(TargetProcs[static_cast<std::size_t>(m)]);
    }

    if (NumberOfProcessors > 1) {
      if (CommunicationReceiveHandler() == FAIL) {
        ENZO_FAIL("CommunicationReceiveHandler() error in CommunicationPartitionGrid.\n");
      }
    }
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

    // Migrate rank-local active-particle and MC tracer table entries for the
    // relocated tiles, then commit new processor IDs and drop forcing slots.
    if (EnabledActiveParticlesCount > 0 && NumberOfProcessors > 1) {
      if (enzo::particles::RankActiveParticleTable::instance().migrate_standalone_grids(
              SubGrids, TargetProcs.data(), gridcounter) == FAIL) {
        ENZO_FAIL("Error in RankActiveParticleTable::migrate_standalone_grids.\n");
      }
    }
    if (MCTracerParams.Enabled && NumberOfProcessors > 1) {
      if (enzo::mctp::RankMCTracerStore::instance().migrate_standalone_grids(
              SubGrids, TargetProcs.data(), gridcounter) == FAIL) {
        ENZO_FAIL("Error in RankMCTracerStore::migrate_standalone_grids.\n");
      }
    }

    for (int m = 0; m < gridcounter; ++m) {
      SubGrids[m]->SetProcessorNumber(TargetProcs[static_cast<std::size_t>(m)]);
      if (RandomForcing == 1) {
        SubGrids[m]->RemoveForcingFromBaryonFields();
      }
    }
  } else {
    // ParallelRootGridIO path: refresh tile extents before optional migration.
    for (int m = 0; m < gridcounter; ++m) {
      if (SubGrids[m]->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge) == FAIL) {
        ENZO_FAIL("Error in grid->ReturnGridInfo.");
      }
    }
#ifdef USE_NEW_CPU_DISTRIBUTION
    // Post all MPI receives before sends for 3-phase non-blocking tile migration.
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    for (int m = 0; m < gridcounter; ++m) {
      SubGrids[m]->CommunicationMoveGrid(TargetProcs[static_cast<std::size_t>(m)]);
    }
    CommunicationDirection = COMMUNICATION_SEND;
    for (int m = 0; m < gridcounter; ++m) {
      SubGrids[m]->CommunicationMoveGrid(TargetProcs[static_cast<std::size_t>(m)]);
    }
    if (NumberOfProcessors > 1) {
      if (CommunicationReceiveHandler() == FAIL) {
        ENZO_FAIL("CommunicationReceiveHandler() error in CommunicationPartitionGrid.\n");
      }
    }
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
    // Migrate rank-local active-particle and MC tracer table entries for moved tiles.
    if (EnabledActiveParticlesCount > 0 && NumberOfProcessors > 1) {
      if (enzo::particles::RankActiveParticleTable::instance().migrate_standalone_grids(
              SubGrids, TargetProcs.data(), gridcounter) == FAIL) {
        ENZO_FAIL("Error in RankActiveParticleTable::migrate_standalone_grids.\n");
      }
    }
    if (MCTracerParams.Enabled && NumberOfProcessors > 1) {
      if (enzo::mctp::RankMCTracerStore::instance().migrate_standalone_grids(
              SubGrids, TargetProcs.data(), gridcounter) == FAIL) {
        ENZO_FAIL("Error in RankMCTracerStore::migrate_standalone_grids.\n");
      }
    }
#endif
    // Commit final processor ownership for each tile after optional migration.
    for (int m = 0; m < gridcounter; ++m) {
      SubGrids[m]->SetProcessorNumber(TargetProcs[static_cast<std::size_t>(m)]);
    }
  }

  // Optional debug1 root dump of tile geometry and assigned MPI ranks.
  if (MyProcessorNumber == ROOT_PROCESSOR && debug1) {
    int gc = 0;
    for (k = 0; k < Layout[2]; k++) {
      for (j = 0; j < Layout[1]; j++) {
        for (i = 0; i < Layout[0]; i++, ++gc) {
          SubGrids[gc]->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge);
          const int NewProc = TargetProcs[static_cast<std::size_t>(gc)];
          enzo::print("Grid = {}, K J I: [{},{},{}] Proc = {}\n", gc, k, j, i, NewProc);
          for (dim = 0; dim < Rank; dim++) {
            enzo::print("  {} ::  LeftEdge[{}] = {:8.4f}  RightEdge[{}] = {:8.4f}\n", NewProc, dim,
                        LeftEdge[dim], dim, RightEdge[dim]);
          }
        }
      }
    }
  }

  delete[] SubGrids;

  CommunicationBarrier();

  // Step 6: Detach RandomForcing from OldGrid, release OldGrid and temporary
  // decomposition buffers, invalidate cached MPI neighborhood plans, and sync.

  if (RandomForcing == 1 && ParallelRootGridIO != 1)
    OldGrid->RemoveForcingFromBaryonFields();

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Delete OldGrid\n");

  delete OldGrid;

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("OldGrid deleted\n");

  delete[] PartitionProcessorNumbers;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    delete[] GridDims[dim];
    delete[] StartIndex[dim];
  }

  if (debug)
    enzo::print("Exit CommunicationPartitionGrid.\n");

  enzo::mpi::invalidate_level_neighborhood_plans();
  CommunicationBarrier();

  return SUCCESS;
}
