/***********************************************************************
/
/  COMMUNICATION ROUTINE: LOAD BALANCE BY A HILBERT CURVE
/
/  written by: John Wise
/  date:       April, 2010
/  modified1:
/
/  NOTES: For a given level, sort the grids on a 3D Hilbert curve, and
/         then partition the list with equal amounts of work.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <time.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <algorithm>
#include <cstdint>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "HilbertCurve3D.h"
#include "SortCompareFunctions.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankParticleRebin.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"

std::int32_t compare_hkey(const void *a, const void *b);
int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
double ReturnWallTime(void);
void fpcol(Real *x, int n, int m, FILE *fptr);

#define ALPHA_FADE 0.1
#define FUZZY_BOUNDARY 0.1
#define FUZZY_ITERATIONS 10
#define NO_SYNC_TIMING

// ---------------------------------------------------------------------------
// LoadBalanceHilbertCurve (HierarchyEntry* overload)
//
// Purpose: Rebalances grids on AMR `level` across MPI ranks along a 3D
//   space-filling Hilbert curve and migrates grid fields and particles.
//
// Cost Model & Partitioning:
//   Each grid centroid is mapped to a 63-bit domain-normalized key via
//   `HilbertKey3D_U64` and sorted globally. Owning ranks update per-grid work
//   using an exponential moving average (`ALPHA_FADE = 0.1`) blending
//   `ObservedCost` and `EstimatedCost` (falling back to `GetGridSize()`,
//   scaled by `ComputeHPGridWorkFactor()` when `HPParams.enabled`). Rank 0
//   greedily partitions sorted work across `NumberOfProcessors` and runs up to
//   `FUZZY_ITERATIONS` pairwise boundary shifts within `FUZZY_BOUNDARY`
//   until relative imbalance falls below `0.1 / NumberOfProcessors`.
//
// Algorithm Steps:
//   Step 1: Compute level bounding box and 63-bit Hilbert keys per grid.
//   Step 2: Sort along curve, update EMA costs, and reduce `GridWork`.
//   Step 3: Greedily partition sorted workloads on `ROOT_PROCESSOR`.
//   Step 4: Refine processor divisions via fuzzy Hilbert-boundary moves.
//   Step 5: Broadcast assignments and migrate fields then particles (if moved).
//   Step 6: Invalidate cached MPI neighborhood plans on `level` if moved.
//
// MPI / OpenMP Invariants:
//   All ranks hold identical `GridHierarchyPointer` geometry and perform the
//   same deterministic sort; `CommunicationSumValues` and
//   `CommunicationBroadcastValues` are collective. Field migration temporarily
//   appends `RandomForcing` slabs when enabled; particle migration runs
//   `MigrateLoadBalancedGridSlices` when `MoveParticles == TRUE`.
// ---------------------------------------------------------------------------
int LoadBalanceHilbertCurve(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids,
                            int MoveParticles, int level) {
  if (NumberOfProcessors == 1 || NumberOfGrids <= 1)
    return SUCCESS;

  /* Initialize */

  Real *GridWork = new Real[NumberOfGrids];
  int *NewProcessorNumber = new int[NumberOfGrids];
  hilbert_data *HilbertData = new hilbert_data[NumberOfGrids];

  Real TotalWork, WorkThisProcessor, WorkPerProcessor, WorkLeft;
  int i, dim, grid_num, Rank, block_num, Dims[MAX_DIMENSION];
  FLOAT GridCenter[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT BoundingBox[2][MAX_DIMENSION];
  Real ObservedCost, EstimatedCost, NewEstimatedCost;
  int iter;

  double tt0, tt1;
#ifdef SYNC_TIMING
  CommunicationBarrier();
#endif
  tt0 = ReturnWallTime();

  // Step 1: Compute level bounding box and 63-bit Hilbert key per grid.

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    BoundingBox[0][dim] = +huge_number;
    BoundingBox[1][dim] = -huge_number;
  }

  for (i = 0; i < NumberOfGrids; i++) {
    GridHierarchyPointer[i]->GridData->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge);
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      BoundingBox[0][dim] = enzo::min(BoundingBox[0][dim], LeftEdge[dim]);
      BoundingBox[1][dim] = enzo::max(BoundingBox[1][dim], RightEdge[dim]);
    }
  }  // ENDFOR grids

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    ;

  /* Compute the position of each grid on a Hilbert curve */

#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 64) \
    schedule(static) private(dim, Rank, Dims, LeftEdge, RightEdge, GridCenter)
#endif
  for (i = 0; i < NumberOfGrids; i++) {
    GridHierarchyPointer[i]->GridData->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge);

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      GridCenter[dim] = (dim < Rank) ? (0.5 * (LeftEdge[dim] + RightEdge[dim])) : FLOAT(0);
    }

    HilbertData[i].grid_num = i;
    HilbertData[i].hkey_u64 = HilbertKey3D_U64(GridCenter, Rank);
    HilbertData[i].hkey = HilbertKeyU64ToUnitDouble(HilbertData[i].hkey_u64);

  }  // ENDFOR grids

  // Step 2: Sort grids along the curve, evaluate EMA work on owning rank,
  // and sum across all ranks so ROOT_PROCESSOR sees every grid's cost.

  std::sort(HilbertData, HilbertData + NumberOfGrids, cmp_hkey());
  for (i = 0; i < NumberOfGrids; i++) {
    grid_num = HilbertData[i].grid_num;
    if (MyProcessorNumber == GridHierarchyPointer[grid_num]->GridData->ReturnProcessorNumber()) {
      ObservedCost = GridHierarchyPointer[grid_num]->GridData->ReturnCost(0);
      EstimatedCost = GridHierarchyPointer[grid_num]->GridData->ReturnEstimatedCost(0);

      // First timestep / no timing data yet (use # of cells if no estimate, else keep estimate)
      if (ObservedCost <= 0 && EstimatedCost <= 0) {
        NewEstimatedCost =
            static_cast<Real>(GridHierarchyPointer[grid_num]->GridData->GetGridSize()) *
            (HPParams.enabled ? GridHierarchyPointer[grid_num]->GridData->ComputeHPGridWorkFactor()
                              : Real(1.0));
        GridHierarchyPointer[grid_num]->GridData->SetEstimatedCost(FLOAT_UNDEFINED, 0);
      } else if (ObservedCost <= 0 && EstimatedCost > 0) {
        NewEstimatedCost = EstimatedCost;
      }
      // Second timestep (first with timing data)
      else if (ObservedCost > 0 && EstimatedCost <= 0) {
        NewEstimatedCost = ObservedCost;
        GridHierarchyPointer[grid_num]->GridData->SetEstimatedCost(NewEstimatedCost, 0);
      }
      // All later timesteps (fading memory filter)
      else {
        NewEstimatedCost = ALPHA_FADE * (ObservedCost - EstimatedCost) + EstimatedCost;
        GridHierarchyPointer[grid_num]->GridData->SetEstimatedCost(NewEstimatedCost, 0);
      }

      GridWork[i] = NewEstimatedCost;
    } else {
      GridWork[i] = 0.0;
    }
  }
  CommunicationSumValues(GridWork, NumberOfGrids);

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    bool consolidated_small_gpu_level = false;
    if (enzo::target::gpu_active() && level >= 2) {
      std::int64_t consolidate_thresh = 262144;
      if (const char *env = std::getenv("ENZO_LB_GPU_CONSOLIDATE_CELLS");
          env != nullptr && env[0] != '\0') {
        consolidate_thresh = std::max<std::int64_t>(0, std::strtoll(env, nullptr, 10));
      }
      if (consolidate_thresh > 0) {
        std::int64_t total_active_cells = 0;
        for (i = 0; i < NumberOfGrids; ++i) {
          total_active_cells +=
              static_cast<std::int64_t>(GridHierarchyPointer[i]->GridData->GetActiveSize());
        }
        if (total_active_cells < consolidate_thresh) {
          std::vector<std::int64_t> par_weight(static_cast<std::size_t>(NumberOfProcessors), 0);
          std::vector<std::int64_t> cur_weight(static_cast<std::size_t>(NumberOfProcessors), 0);
          for (i = 0; i < NumberOfGrids; ++i) {
            const std::int64_t w =
                static_cast<std::int64_t>(GridHierarchyPointer[i]->GridData->GetActiveSize());
            const int cp = GridHierarchyPointer[i]->GridData->ReturnProcessorNumber();
            if (cp >= 0 && cp < NumberOfProcessors) {
              cur_weight[static_cast<std::size_t>(cp)] += w;
            }
            if (GridHierarchyPointer[i]->ParentGrid != nullptr &&
                GridHierarchyPointer[i]->ParentGrid->GridData != nullptr) {
              const int pp = GridHierarchyPointer[i]->ParentGrid->GridData->ReturnProcessorNumber();
              if (pp >= 0 && pp < NumberOfProcessors) {
                par_weight[static_cast<std::size_t>(pp)] += w;
              }
            }
          }
          int owner = 0;
          for (int p = 1; p < NumberOfProcessors; ++p) {
            const std::size_t pu = static_cast<std::size_t>(p);
            const std::size_t ou = static_cast<std::size_t>(owner);
            if (par_weight[pu] > par_weight[ou] ||
                (par_weight[pu] == par_weight[ou] && cur_weight[pu] > cur_weight[ou])) {
              owner = p;
            }
          }
          for (i = 0; i < NumberOfGrids; ++i) {
            NewProcessorNumber[i] = owner;
          }
          consolidated_small_gpu_level = true;
        }
      }
    }

    if (!consolidated_small_gpu_level) {
      int *BlockDivisions = new int[NumberOfProcessors];
      Real *ProcessorWork = new Real[NumberOfProcessors];

      TotalWork = 0;
      for (i = 0; i < NumberOfGrids; i++)
        TotalWork += GridWork[i];

      // Step 3: Greedily partition sorted grids into equal-work rank spans.

      grid_num = 0;
      WorkLeft = TotalWork;
      for (i = 0; i < NumberOfProcessors - 1; i++) {
        WorkThisProcessor = 0;
        WorkPerProcessor = WorkLeft / (NumberOfProcessors - i);
        int start_grid_num = grid_num;
        while (WorkThisProcessor < WorkPerProcessor && grid_num < NumberOfGrids - 1) {
          WorkThisProcessor += GridWork[grid_num];
          grid_num++;
        }  // ENDWHILE

        // Determine if removing the last grid results in a closer match
        if (grid_num > start_grid_num + 1)
          if (enzo::abs(WorkThisProcessor - GridWork[grid_num - 1] - WorkPerProcessor) <
              enzo::abs(WorkThisProcessor - WorkPerProcessor)) {
            WorkThisProcessor -= GridWork[grid_num - 1];
            grid_num--;
          }

        // -1 because we advanced grid_num before checking the workload
        BlockDivisions[i] = grid_num - 1;
        ProcessorWork[i] = WorkThisProcessor;
        WorkLeft -= WorkThisProcessor;

      }  // ENDFOR processors

      /* Fill in the last entry */

      BlockDivisions[i] = NumberOfGrids - 1;
      ProcessorWork[i] = WorkLeft;

      /* Mark the new processor numbers with the above divisions. */

      block_num = 0;
      for (i = 0; i < NumberOfGrids; i++) {
        while (block_num < NumberOfProcessors - 1 && i > BlockDivisions[block_num])
          block_num++;
        NewProcessorNumber[HilbertData[i].grid_num] = block_num;
      }

      // Step 4: Refine boundaries by moving grids within FUZZY_BOUNDARY on the
      // Hilbert curve to smooth imbalances from large grids straddling cuts.

      const double CriticalBalance = 0.1 / NumberOfProcessors;
      double div_hkey, min_hkey, max_hkey;
      double hkey_boundary;
      char direction;
      int LoadedBlock, UnloadedBlock;
      Real WorkDifference, MinWork, MaxWork, WorkImbalance;

      for (iter = 0; iter < FUZZY_ITERATIONS; iter++) {
        MinWork = 1e20;
        MaxWork = -1;
        for (i = 0; i < NumberOfProcessors - 1; i++) {
          MinWork = enzo::min(MinWork, ProcessorWork[i]);
          MaxWork = enzo::max(MaxWork, ProcessorWork[i]);
          if (BlockDivisions[i] <= 0 || BlockDivisions[i] >= NumberOfGrids - 1)
            continue;

          /* Hilbert key for the division and boundaries of the curve
           segment that we will move grids */
          div_hkey = HilbertData[BlockDivisions[i]].hkey;
          int prev_div = (i == 0 || BlockDivisions[i - 1] < 0) ? 0 : BlockDivisions[i - 1];
          int next_div = enzo::min(enzo::max<int>(BlockDivisions[i + 1], 0), NumberOfGrids - 1);
          min_hkey = div_hkey - FUZZY_BOUNDARY * (div_hkey - HilbertData[prev_div].hkey);
          max_hkey = div_hkey + FUZZY_BOUNDARY * (HilbertData[next_div].hkey - div_hkey);

          // Which processor has more work?
          if (ProcessorWork[i] > ProcessorWork[i + 1]) {
            LoadedBlock = i;
            UnloadedBlock = i + 1;
            hkey_boundary = min_hkey;
            direction = -1;
          } else {
            LoadedBlock = i + 1;
            UnloadedBlock = i;
            hkey_boundary = max_hkey;
            direction = +1;
          }

          /* Move grids from the loaded to unloaded processor until we
           reach the Hilbert key boundary */

          grid_num = BlockDivisions[i] + direction;
          while (grid_num >= 0 && grid_num < NumberOfGrids &&
                 direction * (hkey_boundary - HilbertData[grid_num].hkey) > 0) {
            WorkDifference = ProcessorWork[LoadedBlock] - ProcessorWork[UnloadedBlock];
            if (2 * GridWork[grid_num] < WorkDifference &&
                NewProcessorNumber[HilbertData[grid_num].grid_num] == LoadedBlock) {
              ProcessorWork[LoadedBlock] -= GridWork[grid_num];
              ProcessorWork[UnloadedBlock] += GridWork[grid_num];
              NewProcessorNumber[HilbertData[grid_num].grid_num] = UnloadedBlock;
            }
            grid_num += direction;
          }  // ENDWHILE move grids
          MinWork = enzo::min(MinWork, ProcessorWork[i]);
          MaxWork = enzo::max(MaxWork, ProcessorWork[i]);
        }  // ENDFOR processors

        MinWork = enzo::min(MinWork, ProcessorWork[NumberOfProcessors - 1]);
        MaxWork = enzo::max(MaxWork, ProcessorWork[NumberOfProcessors - 1]);
        if (MinWork <= 0)
          break;
        WorkImbalance = Real(MaxWork - MinWork) / Real(MinWork);
        if (WorkImbalance < CriticalBalance)
          break;

      }  // ENDFOR iterations

      // Step 4b: Permute Hilbert partition rank labels to maximize overlap with current
      // grid ownership (weighted by cell count), preserving identical balanced partitions
      // while avoiding arbitrary rank-flip migrations (e.g., 0 <-> 1) and preserving
      // parent-child locality across AMR levels.
      if (NumberOfProcessors > 1 && NumberOfProcessors <= 64) {
        const int P = NumberOfProcessors;
        std::vector<double> affinity(static_cast<std::size_t>(P) * static_cast<std::size_t>(P),
                                     0.0);
        for (i = 0; i < NumberOfGrids; ++i) {
          const int blk = NewProcessorNumber[i];
          const int cur_p = GridHierarchyPointer[i]->GridData->ReturnProcessorNumber();
          if (blk >= 0 && blk < P && cur_p >= 0 && cur_p < P) {
            const double w =
                static_cast<double>(std::max(1, GridHierarchyPointer[i]->GridData->GetGridSize()));
            affinity[static_cast<std::size_t>(blk) * static_cast<std::size_t>(P) +
                     static_cast<std::size_t>(cur_p)] += w;
          }
        }
        std::vector<int> perm(static_cast<std::size_t>(P));
        for (int p = 0; p < P; ++p) {
          perm[static_cast<std::size_t>(p)] = p;
        }
        for (int pass = 0; pass < 16; ++pass) {
          bool improved = false;
          for (int a = 0; a < P; ++a) {
            for (int b = a + 1; b < P; ++b) {
              const int pa = perm[static_cast<std::size_t>(a)];
              const int pb = perm[static_cast<std::size_t>(b)];
              const double cur_score =
                  affinity[static_cast<std::size_t>(a) * static_cast<std::size_t>(P) +
                           static_cast<std::size_t>(pa)] +
                  affinity[static_cast<std::size_t>(b) * static_cast<std::size_t>(P) +
                           static_cast<std::size_t>(pb)];
              const double swap_score =
                  affinity[static_cast<std::size_t>(a) * static_cast<std::size_t>(P) +
                           static_cast<std::size_t>(pb)] +
                  affinity[static_cast<std::size_t>(b) * static_cast<std::size_t>(P) +
                           static_cast<std::size_t>(pa)];
              if (swap_score > cur_score) {
                perm[static_cast<std::size_t>(a)] = pb;
                perm[static_cast<std::size_t>(b)] = pa;
                improved = true;
              }
            }
          }
          if (!improved) {
            break;
          }
        }
        for (i = 0; i < NumberOfGrids; ++i) {
          const int blk = NewProcessorNumber[i];
          if (blk >= 0 && blk < P) {
            NewProcessorNumber[i] = perm[static_cast<std::size_t>(blk)];
          }
        }
      }

      /* Intermediate cleanup */

      delete[] ProcessorWork;
      delete[] BlockDivisions;
    }  // ENDIF !consolidated_small_gpu_level
  }  // ENDIF ROOT processor

  delete[] HilbertData;
  delete[] GridWork;

  // Step 5: Broadcast rank assignments and migrate moved grids (fields, then particles).

  CommunicationBroadcastValues(NewProcessorNumber, NumberOfGrids, ROOT_PROCESSOR);

  /* Now we know where the grids are going, move them in one pass! */

  int GridsMoved = 0;
  for (i = 0; i < NumberOfGrids; i++) {
    if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
      GridsMoved++;
    }
  }

  if (GridsMoved > 0) {
    /* Split into two stages: fields then particles+ */

    /************************************************/
    /******************** FIELDS ********************/
    /************************************************/

    std::vector<std::uint8_t> appended_forcing(static_cast<std::size_t>(NumberOfGrids), 0);
    bool moved_fields_via_gpu_ipc = false;
#if defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() && !RandomForcing &&
        HydroMethod != MHD_Li) {
      auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
      if (gipc.ensure_initialized()) {
        struct MoveGridItem {
          grid *g = nullptr;
          int nbf = 0;
          int gsize = 0;
          int stride = 0;
          std::size_t elems = 0;
          std::size_t buf_off = 0;
        };
        struct PeerSpan {
          int peer = 0;
          std::size_t offset = 0;
          std::size_t count = 0;
        };
        std::vector<std::vector<MoveGridItem>> send_by_peer(
            static_cast<std::size_t>(NumberOfProcessors));
        std::vector<std::vector<MoveGridItem>> recv_by_peer(
            static_cast<std::size_t>(NumberOfProcessors));
        bool all_intra = true;
        for (i = 0; i < NumberOfGrids; ++i) {
          grid *g = GridHierarchyPointer[i]->GridData;
          const int old_p = g->ReturnProcessorNumber();
          const int new_p = NewProcessorNumber[i];
          if (old_p == new_p) {
            continue;
          }
          const int nbf = g->ReturnNumberOfBaryonFields();
          if (nbf <= 0) {
            continue;
          }
          const int gsize = g->GetGridSize();
          const int stride = grid::ComputePaddedFieldStride(gsize);
          const std::size_t elems =
              static_cast<std::size_t>(nbf) * static_cast<std::size_t>(stride);
          if (old_p == MyProcessorNumber) {
            if (!gipc.is_intra_node_peer(new_p)) {
              all_intra = false;
            }
            send_by_peer[static_cast<std::size_t>(new_p)].push_back(
                {g, nbf, gsize, stride, elems, 0});
          } else if (new_p == MyProcessorNumber) {
            if (!gipc.is_intra_node_peer(old_p)) {
              all_intra = false;
            }
            recv_by_peer[static_cast<std::size_t>(old_p)].push_back(
                {g, nbf, gsize, stride, elems, 0});
          }
        }
        int loc_ok = all_intra ? 1 : 0;
        int all_ok = 0;
        MPI_Allreduce(&loc_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (all_ok != 0) {
          std::vector<PeerSpan> send_spans;
          std::vector<PeerSpan> recv_spans;
          std::vector<MoveGridItem> flat_sends;
          std::vector<MoveGridItem> flat_recvs;
          std::size_t total_send = 0;
          std::size_t total_recv = 0;
          for (int p = 0; p < NumberOfProcessors; ++p) {
            auto &sv = send_by_peer[static_cast<std::size_t>(p)];
            if (!sv.empty()) {
              const std::size_t p_off = total_send;
              for (auto &it : sv) {
                it.buf_off = total_send;
                total_send += it.elems;
                flat_sends.push_back(it);
              }
              send_spans.push_back({p, p_off, total_send - p_off});
            }
            auto &rv = recv_by_peer[static_cast<std::size_t>(p)];
            if (!rv.empty()) {
              const std::size_t p_off = total_recv;
              for (auto &it : rv) {
                it.buf_off = total_recv;
                total_recv += it.elems;
                flat_recvs.push_back(it);
              }
              recv_spans.push_back({p, p_off, total_recv - p_off});
            }
          }

          enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send, /*on_dev=*/true,
                                                      /*device_only=*/true);
          enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv, /*on_dev=*/true,
                                                      /*device_only=*/true);
          enzo::mpi::GpuPeerSpanExchange<Real> xfer(enzo::mpi::GpuIpcChannelId::kDefault);
          const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
          xfer.prepare(send_spans, recv_spans, recv_slab, mpi_real, enzo::mpi::Tag::kCoalescedHalo,
                       MPI_COMM_WORLD);

          // Pack outbound grids' device baryon slabs and cost timers.
          constexpr int kCostPerGrid = 2 * MAX_COMPUTE_TIMERS;
          std::vector<Real> h_send_costs(flat_sends.size() * kCostPerGrid, Real(0.0));
          std::vector<Real> h_recv_costs(flat_recvs.size() * kCostPerGrid, Real(0.0));
          std::vector<MPI_Request> cost_reqs;
          {
            std::size_t r_off = 0;
            for (int p = 0; p < NumberOfProcessors; ++p) {
              const std::size_t cnt = recv_by_peer[static_cast<std::size_t>(p)].size();
              if (cnt > 0) {
                enzo::mpi::irecv_large(
                    h_recv_costs.data() + r_off * kCostPerGrid, cnt * kCostPerGrid, mpi_real, p,
                    enzo::mpi::Tag::kCoalescedHalo + 1, MPI_COMM_WORLD, cost_reqs);
                r_off += cnt;
              }
            }
          }

          Real *d_send_base = send_slab.device_ptr();
          for (std::size_t idx = 0; idx < flat_sends.size(); ++idx) {
            const MoveGridItem &it = flat_sends[idx];
            it.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            const Real *d_src = it.g->GetDeviceBaryonSlab();
            const int src_stride = it.g->GetBaryonFieldStride();
            if (d_src != nullptr) {
              if (src_stride == it.stride) {
                enzo::device_pool::memcpy_d2d(d_send_base + it.buf_off, d_src,
                                              it.elems * sizeof(Real));
              } else {
                for (int f = 0; f < it.nbf; ++f) {
                  enzo::device_pool::memcpy_d2d(
                      d_send_base + it.buf_off +
                          static_cast<std::size_t>(f) * static_cast<std::size_t>(it.stride),
                      d_src + static_cast<std::size_t>(f) * static_cast<std::size_t>(src_stride),
                      static_cast<std::size_t>(it.gsize) * sizeof(Real));
                }
              }
            }
            for (int t = 0; t < MAX_COMPUTE_TIMERS; ++t) {
              h_send_costs[idx * kCostPerGrid + 2 * t] = it.g->ReturnCost(t);
              h_send_costs[idx * kCostPerGrid + 2 * t + 1] = it.g->ReturnEstimatedCost(t);
            }
            it.g->DeleteAllButParticles();
          }

          {
            std::size_t s_off = 0;
            for (int p = 0; p < NumberOfProcessors; ++p) {
              const std::size_t cnt = send_by_peer[static_cast<std::size_t>(p)].size();
              if (cnt > 0) {
                enzo::mpi::isend_large(
                    h_send_costs.data() + s_off * kCostPerGrid, cnt * kCostPerGrid, mpi_real, p,
                    enzo::mpi::Tag::kCoalescedHalo + 1, MPI_COMM_WORLD, cost_reqs);
                s_off += cnt;
              }
            }
          }

          // Transfer all baryon slabs directly GPU-to-GPU over NVLink IPC!
          xfer.send(send_slab, level, enzo::target::FieldGroupIndex::kBaryons);
          xfer.finish_recv(send_slab, recv_slab, level, enzo::target::FieldGroupIndex::kBaryons);
          if (!cost_reqs.empty()) {
            MPI_Waitall(static_cast<int>(cost_reqs.size()), cost_reqs.data(), MPI_STATUSES_IGNORE);
          }

          // Unpack inbound device baryon slabs directly into destination grids' VRAM.
          // Temporarily switch ProcessorNumber to MyProcessorNumber so RequireOnDevice()
          // allocates and registers the device baryon slab, then restore old_p for MoveGrid2.
          const Real *d_recv_base = recv_slab.device_ptr();
          for (std::size_t idx = 0; idx < flat_recvs.size(); ++idx) {
            const MoveGridItem &it = flat_recvs[idx];
            const int saved_old_p = it.g->ReturnProcessorNumber();
            it.g->SetProcessorNumber(MyProcessorNumber);
            it.g->AllocateBaryonSlab(it.nbf, it.gsize, /*zero_init=*/false);
            it.g->RequireOnDevice(enzo::target::kBaryons,
                                  enzo::target::AccessMode::kWriteOverwrite);
            Real *d_dst = it.g->GetDeviceBaryonSlab();
            if (d_dst == nullptr) {
              ENZO_FAIL("LoadBalanceHilbertCurve: null device baryon slab on GPU IPC receive.\n");
            }
            const int dst_stride = it.g->GetBaryonFieldStride();
            if (dst_stride == it.stride) {
              enzo::device_pool::memcpy_d2d(d_dst, d_recv_base + it.buf_off,
                                            it.elems * sizeof(Real));
            } else {
              for (int f = 0; f < it.nbf; ++f) {
                enzo::device_pool::memcpy_d2d(
                    d_dst + static_cast<std::size_t>(f) * static_cast<std::size_t>(dst_stride),
                    d_recv_base + it.buf_off +
                        static_cast<std::size_t>(f) * static_cast<std::size_t>(it.stride),
                    static_cast<std::size_t>(it.gsize) * sizeof(Real));
              }
            }
            it.g->MarkDeviceDirty(enzo::target::FieldGroupIndex::kBaryons);
            it.g->SetProcessorNumber(saved_old_p);
            for (int t = 0; t < MAX_COMPUTE_TIMERS; ++t) {
              it.g->SetCost(h_recv_costs[idx * kCostPerGrid + 2 * t], t);
              it.g->SetEstimatedCost(h_recv_costs[idx * kCostPerGrid + 2 * t + 1], t);
            }
          }
          xfer.finish_send();
          moved_fields_via_gpu_ipc = true;
        }
      }
    }
#endif

    if (!moved_fields_via_gpu_ipc) {
      /* Post receives */

      CommunicationReceiveIndex = 0;
      if (RandomForcing) {  //AK
        for (i = 0; i < NumberOfGrids; i++) {
          if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
            GridHierarchyPointer[i]->GridData->AppendForcingToBaryonFields();
            appended_forcing[static_cast<std::size_t>(i)] = 1;
          }
        }
      }

      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      for (i = 0; i < NumberOfGrids; i++)
        if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
          GridHierarchyPointer[i]->GridData->CommunicationMoveGrid1(NewProcessorNumber[i]);
        }

      /* Send grids */

      CommunicationDirection = COMMUNICATION_SEND;

      for (i = 0; i < NumberOfGrids; i++)
        if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
          GridHierarchyPointer[i]->GridData->CommunicationMoveGrid1(NewProcessorNumber[i]);
        }

      /* Receive grids */

      if (CommunicationReceiveHandler() == FAIL)
        ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
      CommunicationBufferPurge();
    }

    if (debug) {
      tt1 = ReturnWallTime();
      enzo::print(
          "LoadBalance[fields]: Number of grids moved = {} out of {} ({:g} seconds elapsed)\n",
          GridsMoved, NumberOfGrids, tt1 - tt0);
    }

    /****************************************************/
    /******************** PARTICLES+ ********************/
    /****************************************************/

    /* Post receives */

    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;

    for (i = 0; i < NumberOfGrids; i++)
      if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
        GridHierarchyPointer[i]->GridData->CommunicationMoveGrid2(NewProcessorNumber[i],
                                                                  MoveParticles);
      }

    /* Send grids */

    CommunicationDirection = COMMUNICATION_SEND;

    for (i = 0; i < NumberOfGrids; i++)
      if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
        GridHierarchyPointer[i]->GridData->CommunicationMoveGrid2(NewProcessorNumber[i],
                                                                  MoveParticles);
      }

    /* Receive grids */

    if (CommunicationReceiveHandler() == FAIL)
      ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
    CommunicationBufferPurge();

    if (MoveParticles == TRUE) {
      if (enzo::particles::MigrateLoadBalancedGridSlices(GridHierarchyPointer, NewProcessorNumber,
                                                         NumberOfGrids) == FAIL) {
        ENZO_FAIL("Error in MigrateLoadBalancedGridSlices.\n");
      }
    }

    /* Update processor numbers */

    for (i = 0; i < NumberOfGrids; i++) {
      GridHierarchyPointer[i]->GridData->SetProcessorNumber(NewProcessorNumber[i]);
      if (appended_forcing[static_cast<std::size_t>(i)])  //AK
        GridHierarchyPointer[i]->GridData->RemoveForcingFromBaryonFields();
    }
  }

#ifdef SYNC_TIMING
  CommunicationBarrier();
#endif
  if (debug && GridsMoved > 0) {
    tt1 = ReturnWallTime();
    enzo::print("LoadBalance: Number of grids moved = {} out of {} ({:g} seconds elapsed)\n",
                GridsMoved, NumberOfGrids, tt1 - tt0);
  }

  // Step 6: Free temporary processor map and invalidate stale level MPI plans.

  delete[] NewProcessorNumber;
  if (GridsMoved > 0) {
    enzo::mpi::invalidate_level_neighborhood_plans(level);
  }

  return SUCCESS;
}

// Overload for CommunicationPartitionGrid: computes a Hilbert-curve rank
// assignment for `GridPointers[0..NumberOfGrids-1]` weighted by `CellsTotal`,
// returning a newly allocated `NewProcessorNumber[NumberOfGrids]` array (caller
// owns `delete[]`) without migrating grid data. Collective `CommunicationBarrier`
// assumes all ranks hold identical `GridPointers` metadata.
int LoadBalanceHilbertCurve(grid *GridPointers[], int NumberOfGrids, int *&NewProcessorNumber) {
  if (NumberOfProcessors == 1 || NumberOfGrids <= 1)
    return SUCCESS;

  /* Initialize */

  NewProcessorNumber = new int[NumberOfGrids];
  int *GridWork = new int[NumberOfGrids];
  hilbert_data *HilbertData = new hilbert_data[NumberOfGrids];
  int *BlockDivisions = new int[NumberOfProcessors];
  int *ProcessorWork = new int[NumberOfProcessors];

  int TotalWork, WorkThisProcessor, WorkPerProcessor, WorkLeft;
  int i, dim, grid_num, Rank, block_num, Dims[MAX_DIMENSION];
  FLOAT GridCenter[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT BoundingBox[2][MAX_DIMENSION];
  Real GridVolume, AxialRatio;
  int GridMemory, NumberOfCells, CellsTotal, NumberOfParticles;
  int iter;

  CommunicationBarrier();

  // Step 1: Compute level bounding box and 63-bit Hilbert key per grid.

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    BoundingBox[0][dim] = +huge_number;
    BoundingBox[1][dim] = -huge_number;
  }

  for (i = 0; i < NumberOfGrids; i++) {
    GridPointers[i]->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge);
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      BoundingBox[0][dim] = enzo::min(BoundingBox[0][dim], LeftEdge[dim]);
      BoundingBox[1][dim] = enzo::max(BoundingBox[1][dim], RightEdge[dim]);
    }
  }  // ENDFOR grids

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    ;

  /* Compute the position of each grid on a Hilbert curve */
  // TODO: PARALLELIZE

  for (i = 0; i < NumberOfGrids; i++) {
    GridPointers[i]->ReturnGridInfo(&Rank, Dims, LeftEdge, RightEdge);

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      GridCenter[dim] = (dim < Rank) ? (0.5 * (LeftEdge[dim] + RightEdge[dim])) : FLOAT(0);
    }

    HilbertData[i].grid_num = i;
    HilbertData[i].hkey_u64 = HilbertKey3D_U64(GridCenter, Rank);
    HilbertData[i].hkey = HilbertKeyU64ToUnitDouble(HilbertData[i].hkey_u64);

  }  // ENDFOR grids

  /* Sort the grids along the curve and partition it into pieces with
     equal amounts of work. */

  //qsort(HilbertData, NumberOfGrids, sizeof(hilbert_data), compare_hkey);
  std::sort(HilbertData, HilbertData + NumberOfGrids, cmp_hkey());
  TotalWork = 0;
  for (i = 0; i < NumberOfGrids; i++) {
    GridPointers[HilbertData[i].grid_num]->CollectGridInformation(
        GridMemory, GridVolume, NumberOfCells, AxialRatio, CellsTotal, NumberOfParticles);
    GridWork[i] = CellsTotal;
    TotalWork += CellsTotal;
  }

  /* Partition into nearly equal workloads */

  grid_num = 0;
  WorkLeft = TotalWork;
  for (i = 0; i < NumberOfProcessors - 1; i++) {
    const int start_grid_num = grid_num;
    WorkThisProcessor = 0;
    WorkPerProcessor = WorkLeft / (NumberOfProcessors - i);
    while (WorkThisProcessor < WorkPerProcessor && grid_num < NumberOfGrids - 1) {
      WorkThisProcessor += GridWork[grid_num];
      grid_num++;
    }  // ENDWHILE

    // Determine if removing the last grid results in a closer match
    if (grid_num > start_grid_num + 1)
      if (enzo::abs(WorkThisProcessor - GridWork[grid_num - 1] - WorkPerProcessor) <
          enzo::abs(WorkThisProcessor - WorkPerProcessor)) {
        WorkThisProcessor -= GridWork[grid_num - 1];
        grid_num--;
      }

    // -1 because we advanced grid_num before checking the workload
    BlockDivisions[i] = grid_num - 1;
    ProcessorWork[i] = WorkThisProcessor;
    WorkLeft -= WorkThisProcessor;

  }  // ENDFOR processors

  /* Fill in the last entry */

  BlockDivisions[i] = NumberOfGrids - 1;
  ProcessorWork[i] = WorkLeft;

  //  if (debug) {
  //    printf("BlockDivisions = ");
  //    for (i = 0; i < NumberOfProcessors; i++)
  //      printf("%" ISYM " ", BlockDivisions[i]);
  //    printf("\n");
  //  }

  /* Mark the new processor numbers with the above divisions. */

  block_num = 0;
  for (i = 0; i < NumberOfGrids; i++) {
    if (i > BlockDivisions[block_num])
      block_num++;
    NewProcessorNumber[HilbertData[i].grid_num] = block_num;
  }

  /* Fuzzy boundaries: There will be some work imbalance if we split
     the grids along the Hilbert curve because the grids where the
     work is split are too large.  So we further refine the balancing
     by moving grids to adjacent processors within some epsilon on the
     Hilbert curve. */

  const double CriticalBalance = 0.1 / NumberOfProcessors;
  double div_hkey, min_hkey, max_hkey;
  double hkey_boundary;
  char direction;
  int LoadedBlock, UnloadedBlock, WorkDifference;
  int MinWork, MaxWork;
  Real WorkImbalance;

  for (iter = 0; iter < FUZZY_ITERATIONS; iter++) {
    MinWork = 0x7FFFFFFF;
    MaxWork = -1;
    for (i = 0; i < NumberOfProcessors - 1; i++) {
      MinWork = enzo::min(MinWork, ProcessorWork[i]);
      MaxWork = enzo::max(MaxWork, ProcessorWork[i]);
      if (BlockDivisions[i] <= 0 || BlockDivisions[i] >= NumberOfGrids - 1)
        continue;

      /* Hilbert key for the division and boundaries of the curve
	 segment that we will move grids */
      div_hkey = HilbertData[BlockDivisions[i]].hkey;
      const int prev_div = (i == 0) ? 0 : enzo::max<int>(BlockDivisions[i - 1], 0);
      const int next_div = enzo::min<int>(BlockDivisions[i + 1], NumberOfGrids - 1);
      min_hkey = div_hkey - FUZZY_BOUNDARY * (div_hkey - HilbertData[prev_div].hkey);
      max_hkey = div_hkey + FUZZY_BOUNDARY * (HilbertData[next_div].hkey - div_hkey);

      // Which processor has more work?
      if (ProcessorWork[i] > ProcessorWork[i + 1]) {
        LoadedBlock = i;
        UnloadedBlock = i + 1;
        hkey_boundary = min_hkey;
        direction = -1;
      } else {
        LoadedBlock = i + 1;
        UnloadedBlock = i;
        hkey_boundary = max_hkey;
        direction = +1;
      }

      /* Move grids from the loaded to unloaded processor until we
	 reach the Hilbert key boundary */

      grid_num = BlockDivisions[i] + direction;
      while (grid_num >= 0 && grid_num < NumberOfGrids &&
             direction * (hkey_boundary - HilbertData[grid_num].hkey) > 0) {
        WorkDifference = ProcessorWork[LoadedBlock] - ProcessorWork[UnloadedBlock];
        if (2 * GridWork[grid_num] < WorkDifference &&
            NewProcessorNumber[HilbertData[grid_num].grid_num] == LoadedBlock) {
          ProcessorWork[LoadedBlock] -= GridWork[grid_num];
          ProcessorWork[UnloadedBlock] += GridWork[grid_num];
          NewProcessorNumber[HilbertData[grid_num].grid_num] = UnloadedBlock;
        }
        grid_num += direction;
      }  // ENDWHILE move grids
    }  // ENDFOR processors

    MinWork = enzo::min(MinWork, ProcessorWork[NumberOfProcessors - 1]);
    MaxWork = enzo::max(MaxWork, ProcessorWork[NumberOfProcessors - 1]);
    if (MinWork <= 0)
      break;
    WorkImbalance = Real(MaxWork - MinWork) / Real(MinWork);
    if (WorkImbalance < CriticalBalance)
      break;

  }  // ENDFOR iterations

  /* Intermediate cleanup */

  delete[] GridWork;
  delete[] HilbertData;
  delete[] ProcessorWork;
  delete[] BlockDivisions;

  return SUCCESS;
}
