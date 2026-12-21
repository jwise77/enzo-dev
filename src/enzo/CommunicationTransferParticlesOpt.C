/***********************************************************************
/
/  COMMUNICATION ROUTINE: TRANSFER PARTICLES
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified:   May, 2009 by John Wise: optimized version to transfer
/                particles in one sweep with collective calls.
/
/  PURPOSE:
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDebugFlag.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "SortCompareFunctions.h"
void my_exit(int status);

// function prototypes

std::int32_t compare_grid(const void *a, const void *b);
int Enzo_Dims_create(int nnodes, int ndims, int *dims);
int CommunicationShareParticles(int *NumberToMove, particle_data *&SendList, int &NumberOfReceives,
                                particle_data *&SharedList);
int search_lower_bound(int *arr, int value, int low, int high, int total);

#define NO_DEBUG_CTP
#define KEEP_PARTICLES_LOCAL

int CommunicationTransferParticles(grid *GridPointer[], int NumberOfGrids, int TopGridDims[]) {
  if (NumberOfGrids == 1)
    return SUCCESS;

  int i, j, jstart, jend, dim, grid, proc, DisplacementCount, ThisCount;
  Real ExactDims, ExactCount;

  /* Assume that the grid was split by Enzo_Dims_create, and create a
     map from grid number to an index that is determined from (i,j,k)
     of the grid partitions. */

  int *GridMap = new int[NumberOfGrids];
  int *StartIndex[MAX_DIMENSION];
  int Layout[MAX_DIMENSION], LayoutTemp[MAX_DIMENSION];
  int Rank;
  int Dims[MAX_DIMENSION];
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Layout[dim] = 0;
  }

  GridPointer[0]->ReturnGridInfo(&Rank, Dims, Left, Right);  // need rank
  if (Enzo_Dims_create(NumberOfGrids, Rank, LayoutTemp) == FAIL) {
    ENZO_FAIL("Error in Enzo_Dims_create.\n");
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Layout[dim] = 0;
  for (dim = 0; dim < Rank; dim++)
    Layout[Rank - 1 - dim] = LayoutTemp[dim];

  /* For unequal splits of the topgrid, we need the start indices of
     the partitions.  It's easier to recalculate than to search for
     them. */

  for (dim = 0; dim < Rank; dim++) {
    StartIndex[dim] = new int[Layout[dim] + 1];
    ExactDims = Real(TopGridDims[dim]) / Real(Layout[dim]);
    ExactCount = 0.0;
    DisplacementCount = 0;

    for (i = 0; i < Layout[dim]; i++) {
      ExactCount += ExactDims;
      if (i < Layout[dim] - 1)
        ThisCount = enzo::nint(0.5 * ExactCount) * 2 - DisplacementCount;
      else
        ThisCount = enzo::nint(ExactCount) - DisplacementCount;
      StartIndex[dim][i] = DisplacementCount;
      DisplacementCount += ThisCount;
    }  // ENDFOR i

    StartIndex[dim][Layout[dim]] = TopGridDims[dim];

  }  // ENDFOR dim

  const int max_t = enzo_omp::max_threads();
  const bool use_gpu_ctp = enzo::target::gpu_active();
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 64 && max_t > 1) schedule(static)
#endif
  for (int g = 0; g < NumberOfGrids; g++) {
    int lRank = 0, lDims[MAX_DIMENSION] = {1, 1, 1}, lPos[MAX_DIMENSION] = {0, 0, 0};
    FLOAT lLeft[MAX_DIMENSION] = {0, 0, 0}, lRight[MAX_DIMENSION] = {0, 0, 0};
    GridPointer[g]->ReturnGridInfo(&lRank, lDims, lLeft, lRight);
    for (int d = 0; d < lRank; d++) {
      if (Layout[d] == 1) {
        lPos[d] = 0;
      } else {
        const int cidx = int(TopGridDims[d] * (0.5 * (lRight[d] + lLeft[d]) - DomainLeftEdge[d]) /
                             (DomainRightEdge[d] - DomainLeftEdge[d]));
        lPos[d] = search_lower_bound(StartIndex[d], cidx, 0, Layout[d], Layout[d]);
      }
    }
    const int gnum = lPos[0] + Layout[0] * (lPos[1] + Layout[1] * lPos[2]);
    GridMap[gnum] = g;
  }  // ENDFOR grids

  int *NumberToMove = new int[NumberOfProcessors];
  particle_data *SendList = NULL;
  particle_data *SharedList = NULL;

  for (i = 0; i < NumberOfProcessors; i++)
    NumberToMove[i] = 0;

#ifdef DEBUG_CTP
  if (MyProcessorNumber == ROOT_PROCESSOR)
    for (j = 0; j < NumberOfGrids; j++)
      enzo::print(stderr, "Pa({}) CTP grid[{}] = {}\n", MyProcessorNumber, j,
                  GridPointer[j]->ReturnNumberOfParticles());
#endif

  /* Generate the list of particle moves. */

  int Zero = 0;
  int TotalNumberToMove = 0;
  if (!use_gpu_ctp && NumberOfGrids > 1 && max_t > 1) {
    // 2-pass OpenMP COPY_OUT: count migrating particles per local grid in parallel,
    // prefix-sum, allocate SendList ONCE, then scatter into disjoint grid slices.
    std::vector<int> grid_move_cnt(static_cast<std::size_t>(NumberOfGrids), 0);
    std::vector<std::vector<int>> per_grid_to(static_cast<std::size_t>(NumberOfGrids));
    std::vector<std::vector<int>> per_grid_proc_cnt(
        static_cast<std::size_t>(NumberOfGrids),
        std::vector<int>(static_cast<std::size_t>(NumberOfProcessors), 0));
    Real DomainWidth[MAX_DIMENSION] = {1, 1, 1};
    Real DomainWidthInv[MAX_DIMENSION] = {1, 1, 1};
    for (dim = 0; dim < Rank; dim++) {
      DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
      DomainWidthInv[dim] = Real(1.0) / DomainWidth[dim];
    }
    enzo_omp::ParallelExceptionGuard ctp_out_exc;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int g = 0; g < NumberOfGrids; g++) {
      if (ctp_out_exc.failed())
        continue;
      ctp_out_exc.run([&]() -> int {
        class grid *gd = GridPointer[g];
        const int np = gd->ReturnNumberOfParticles();
        if (np <= 0)
          return SUCCESS;
        auto &to_vec = per_grid_to[static_cast<std::size_t>(g)];
        to_vec.resize(static_cast<std::size_t>(np));
        auto &pcnt = per_grid_proc_cnt[static_cast<std::size_t>(g)];
        FLOAT *px[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
        for (int d = 0; d < Rank; d++) {
          px[d] = gd->GetParticlePositionHost(d);
          for (int pi = 0; pi < np; pi++) {
            if (px[d][pi] > DomainRightEdge[d])
              px[d][pi] -= DomainWidth[d];
            else if (px[d][pi] < DomainLeftEdge[d])
              px[d][pi] += DomainWidth[d];
          }
        }
        int mc = 0;
        for (int pi = 0; pi < np; pi++) {
          int gp[MAX_DIMENSION] = {0, 0, 0};
          for (int d = 0; d < Rank; d++) {
            if (Layout[d] == 1) {
              gp[d] = 0;
            } else {
              const int cidx =
                  int(TopGridDims[d] * (px[d][pi] - DomainLeftEdge[d]) * DomainWidthInv[d]);
              gp[d] = enzo::min(search_lower_bound(StartIndex[d], cidx, 0, Layout[d], Layout[d]),
                                Layout[d] - 1);
            }
          }
          const int gnum = gp[0] + Layout[0] * (gp[1] + Layout[1] * gp[2]);
          const int dst_g = GridMap[gnum];
          to_vec[static_cast<std::size_t>(pi)] = dst_g;
          if (dst_g != g) {
            pcnt[static_cast<std::size_t>(GridPointer[dst_g]->ReturnProcessorNumber())]++;
            mc++;
          }
        }
        grid_move_cnt[static_cast<std::size_t>(g)] = mc;
        return SUCCESS;
      });
    }
    if (ctp_out_exc.check_or_rethrow() == FAIL) {
      ENZO_FAIL("Error in parallel CommunicationTransferParticles(count).\n");
    }
    std::vector<int> grid_move_off(static_cast<std::size_t>(NumberOfGrids), 0);
    for (int g = 0; g < NumberOfGrids; g++) {
      grid_move_off[static_cast<std::size_t>(g)] = TotalNumberToMove;
      TotalNumberToMove += grid_move_cnt[static_cast<std::size_t>(g)];
      for (proc = 0; proc < NumberOfProcessors; proc++) {
        NumberToMove[proc] +=
            per_grid_proc_cnt[static_cast<std::size_t>(g)][static_cast<std::size_t>(proc)];
      }
    }
    if (TotalNumberToMove > 0) {
      SendList = new particle_data[TotalNumberToMove];
      const int nattr = NumberOfParticleAttributes;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
      for (int g = 0; g < NumberOfGrids; g++) {
        const int mc = grid_move_cnt[static_cast<std::size_t>(g)];
        if (mc <= 0)
          continue;
        class grid *gd = GridPointer[g];
        const int np = gd->ReturnNumberOfParticles();
        const auto &to_vec = per_grid_to[static_cast<std::size_t>(g)];
        FLOAT *px[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
        Real *pv[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
        for (int d = 0; d < Rank && d < MAX_DIMENSION; d++) {
          px[d] = gd->GetParticlePositionHost(d);
          pv[d] = gd->GetParticleVelocityHost(d);
        }
        Real *pm = gd->GetParticleMassHost();
        PINT *pn = gd->GetParticleNumberHost();
        int *pt = gd->GetParticleTypeHost();
        Real *pa[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
        for (int a = 0; a < nattr && a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; a++) {
          pa[a] = gd->GetParticleAttributeHost(a);
        }
        int dst_idx = grid_move_off[static_cast<std::size_t>(g)];
        for (int pi = 0; pi < np; pi++) {
          const int dst_g = to_vec[static_cast<std::size_t>(pi)];
          if (dst_g != g) {
            particle_data &out = SendList[dst_idx++];
            for (int d = 0; d < Rank; d++) {
              out.pos[d] = px[d][pi];
              out.vel[d] = pv[d][pi];
            }
            out.mass = pm[pi];
            out.id = pn[pi];
            out.type = pt[pi];
            for (int a = 0; a < nattr; a++) {
              out.attribute[a] = pa[a][pi];
            }
            out.grid = dst_g;
            out.proc = MyProcessorNumber;
            pm[pi] = FLOAT_UNDEFINED;
          }
        }
      }
    }
  } else {
    for (grid = 0; grid < NumberOfGrids; grid++)
      if (GridPointer[grid]->CommunicationTransferParticles(
              GridPointer, NumberOfGrids, grid, TopGridDims, NumberToMove, Zero, Zero, SendList,
              Layout, StartIndex, GridMap, COPY_OUT) == FAIL) {
        ENZO_FAIL("Error in grid->CommunicationTransferParticles(OUT).\n");
      }
    for (proc = 0; proc < NumberOfProcessors; proc++)
      TotalNumberToMove += NumberToMove[proc];
  }

  int NumberOfReceives = 0;
#ifdef KEEP_PARTICLES_LOCAL

  /* Sort by grid number.  We no longer share with other processors
     because the particles are stored locally until
     CommunicationCollectParticles(ALLGRIDS). */

  NumberOfReceives = TotalNumberToMove;
  if (TotalNumberToMove >= 16384 && NumberOfGrids > 1 && max_t > 1) {
    SharedList = new particle_data[TotalNumberToMove];
    std::vector<int> t_hist(static_cast<std::size_t>(max_t) * NumberOfGrids, 0);
    std::vector<int> t_off(static_cast<std::size_t>(max_t) * NumberOfGrids, 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(max_t)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
#else
      const int tid = 0;
      const int nt = 1;
#endif
      const int istart =
          static_cast<int>((static_cast<std::int64_t>(TotalNumberToMove) * tid) / nt);
      const int iend =
          static_cast<int>((static_cast<std::int64_t>(TotalNumberToMove) * (tid + 1)) / nt);
      int *my_h = t_hist.data() + static_cast<std::size_t>(tid) * NumberOfGrids;
      for (int pi = istart; pi < iend; pi++) {
        my_h[SendList[pi].grid]++;
      }
#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
      {
        int running = 0;
        for (int g = 0; g < NumberOfGrids; g++) {
          for (int t = 0; t < nt; t++) {
            t_off[static_cast<std::size_t>(t) * NumberOfGrids + g] = running;
            running += t_hist[static_cast<std::size_t>(t) * NumberOfGrids + g];
          }
        }
      }
      int *my_o = t_off.data() + static_cast<std::size_t>(tid) * NumberOfGrids;
      for (int pi = istart; pi < iend; pi++) {
        const int g = SendList[pi].grid;
        SharedList[my_o[g]++] = SendList[pi];
      }
    }
  } else {
    SharedList = SendList;
    std::sort(SharedList, SharedList + TotalNumberToMove, cmp_grid());
  }

#else

  /* Share the Particle moves. */

  if (CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList) == FAIL) {
    ENZO_FAIL("Error in CommunicationShareParticles.\n");
  }

#endif

  /* Copy particles back to grids */

  jstart = 0;
  jend = 0;

  // Copy shared particles to grids, if any
  if (NumberOfReceives > 0) {
    std::vector<int> js(static_cast<std::size_t>(NumberOfGrids), 0);
    std::vector<int> je(static_cast<std::size_t>(NumberOfGrids), 0);
    int last_g = 0;
    for (j = 0; j < NumberOfGrids && jend < NumberOfReceives; j++) {
      while (SharedList[jend].grid <= j) {
        jend++;
        if (jend == NumberOfReceives)
          break;
      }
      js[static_cast<std::size_t>(j)] = jstart;
      je[static_cast<std::size_t>(j)] = jend;
      jstart = jend;
      last_g = j + 1;
    }
    enzo_omp::ParallelExceptionGuard ctp_in_exc;
#ifdef _OPENMP
#pragma omp parallel for if (!use_gpu_ctp && last_g > 1 && max_t > 1) schedule(dynamic, 1)
#endif
    for (j = 0; j < last_g; j++) {
      if (ctp_in_exc.failed())
        continue;
      ctp_in_exc.run([&]() -> int {
        return GridPointer[j]->CommunicationTransferParticles(
            GridPointer, NumberOfGrids, j, TopGridDims, NumberToMove,
            js[static_cast<std::size_t>(j)], je[static_cast<std::size_t>(j)], SharedList, Layout,
            StartIndex, GridMap, COPY_IN);
      });
    }
    if (ctp_in_exc.check_or_rethrow() == FAIL) {
      ENZO_FAIL("Error in grid->CommunicationTransferParticles(IN).\n");
    }
  }  // ENDIF NumberOfRecieves > 0
  /* Even if we have no receives, we still have to remove the sent
     particles. */

#ifndef KEEP_PARTICLES_LOCAL
  else {
    enzo_omp::ParallelExceptionGuard ctp_cln_exc;
#ifdef _OPENMP
#pragma omp parallel for if (!use_gpu_ctp && NumberOfGrids > 1 && max_t > 1) schedule(dynamic, 1)
#endif
    for (j = 0; j < NumberOfGrids; j++) {
      if (GridPointer[j]->ReturnProcessorNumber() == MyProcessorNumber) {
        ctp_cln_exc.run([&]() -> int { return GridPointer[j]->CleanUpMovedParticles(); });
      }
    }
    if (ctp_cln_exc.check_or_rethrow() == FAIL) {
      ENZO_FAIL("Error in grid->CleanUpMovedParticles.\n");
    }
  }  // ENDELSE NumberOfReceives > 0
#else

  /* If the loop with grid::CTP stopped before we covered all of the
     grids, be sure to remove the particles on the remaining grids on
     all processors. If NumberOfReceives == 0, then no particles were
     moved. */

  if (NumberOfReceives > 0) {
    const int rem_start = SharedList[NumberOfReceives - 1].grid;
    enzo_omp::ParallelExceptionGuard ctp_cln_exc;
#ifdef _OPENMP
#pragma omp parallel for if (!use_gpu_ctp && (NumberOfGrids - rem_start) > 1 && max_t > 1) \
    schedule(dynamic, 1)
#endif
    for (j = rem_start; j < NumberOfGrids; j++) {
      if (ctp_cln_exc.failed())
        continue;
      ctp_cln_exc.run([&]() -> int { return GridPointer[j]->CleanUpMovedParticles(); });
    }
    if (ctp_cln_exc.check_or_rethrow() == FAIL) {
      ENZO_FAIL("Error in grid->CleanUpMovedParticles.\n");
    }
  }

#endif /* KEEP_PARTICLES_LOCAL */

  /* Set number of particles so everybody agrees. */

#ifdef UNUSED
  if (NumberOfProcessors > 1) {
    int *AllNumberOfParticles = new int[NumberOfGrids];
    for (j = 0; j < NumberOfGrids; j++)
      if (GridPointer[j]->ReturnProcessorNumber() == MyProcessorNumber)
        AllNumberOfParticles[j] = GridPointer[j]->ReturnNumberOfParticles();
      else
        AllNumberOfParticles[j] = 0;

    CommunicationAllSumValues(AllNumberOfParticles, NumberOfGrids);
    for (j = 0; j < NumberOfGrids; j++)
      GridPointer[j]->SetNumberOfParticles(AllNumberOfParticles[j]);

    delete[] AllNumberOfParticles;
  }
#endif /* UNUSED */

  /* Cleanup. */

  if (SendList != SharedList)
    delete[] SendList;
  delete[] SharedList;
  delete[] NumberToMove;
  delete[] GridMap;
  for (dim = 0; dim < Rank; dim++)
    delete[] StartIndex[dim];

  if (enzo::debug_all_ranks()) {
    CommunicationSumValues(&TotalNumberToMove, 1);
    if (debug) {
      enzo::print("CommunicationTransferParticles: moved = {}\n", TotalNumberToMove);
    }
  }

  return SUCCESS;
}
