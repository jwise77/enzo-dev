/***********************************************************************
/
/  REBUILD HIERARCHY & STARTUP/RESTART TOPOLOGY LOAD BALANCING ORCHESTRATOR
/  (LoadBalancing = 5)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#include "lb/EnzoRebuildLoadBalance.h"
#include "lb/EnzoLBTimer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "EnzoFormat.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "EnzoTiming.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "HilbertCurve3D.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"
#include "EnzoOpenMP.h"
#include "lb/EnzoCostModel.h"
#include "lb/EnzoKalmanWarmStart.h"
#include "lb/EnzoLB5Diag.h"
#include "lb/LoadBalanceTopologySFC.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

namespace enzo::lb {

namespace {

struct BroadcastDecisionPOD {
  int proc = 0;
  float eta = kDefaultStiffnessEta;
  float var = kDefaultStiffnessVar;
};

// Resolves the Scale-1 Kalman model for `fine_level`, warm-starting dynamically created
// uncalibrated levels from the warm-start database before falling back to the nearest
// already-calibrated level.
const LevelCostKalman &ResolveLevelKalmanForPlacement(int fine_level, int eff_cm, int num_grids,
                                                      int num_baryon_fields, double sum_pad,
                                                      double sum_act, double sum_part,
                                                      int num_ranks, bool gpu_on) noexcept {
  LevelCostKalman &lvl_kf = GetLevelCostKalman(fine_level);
  if (eff_cm != 1 || lvl_kf.update_count() > 0 || lvl_kf.warm_started()) {
    return lvl_kf;
  }
  if (num_grids > 0 && KalmanWarmStartEnabled()) {
    const double inv_ng = 1.0 / static_cast<double>(num_grids);
    const KalmanWarmStartQuery q = BuildWarmStartQueryFromGlobals(
        num_ranks, enzo_omp::max_threads(), gpu_on, num_baryon_fields,
        static_cast<double>(num_grids), sum_pad * inv_ng, sum_act * inv_ng, sum_part * inv_ng);
    const KalmanWarmStartPrediction pred = KalmanWarmStartDatabase::instance().Interpolate(q);
    if (pred.matched) {
      lvl_kf.WarmStart(pred.theta_0_sec, pred.theta_cell_sec, pred.theta_part_sec,
                       pred.theta_ap_sec, pred.f_cool, pred.mean_pad_cells);
      return lvl_kf;
    }
  }
  for (int dist = 1; dist < MAX_DEPTH_OF_HIERARCHY; ++dist) {
    if (fine_level - dist >= 0) {
      const LevelCostKalman &cand = GetLevelCostKalman(fine_level - dist);
      if (cand.update_count() > 0) {
        return cand;
      }
    }
    if (fine_level + dist < MAX_DEPTH_OF_HIERARCHY) {
      const LevelCostKalman &cand = GetLevelCostKalman(fine_level + dist);
      if (cand.update_count() > 0) {
        return cand;
      }
    }
  }
  return lvl_kf;
}

std::size_t PerParticleStoreBytes() noexcept {
  const std::size_t n_attr = static_cast<std::size_t>(std::max<int>(0, NumberOfParticleAttributes));
  // pos[3] + vel[3] + mass + acc[4] + attr[n_attr] + id(PINT) + type(int) + grid_idx(int) + lvl
  return 3u * sizeof(FLOAT) + (8u + n_attr) * sizeof(Real) + sizeof(PINT) + 2u * sizeof(int) + 1u;
}

// Estimates resident mesh memory in bytes for live grid `g`, counting two time-level baryon copies
// (plus 2 RT fields when TRANSFER/RadiativeTransfer is active, 6 MHD-CT face/edge fields, and 6
// SelfGravity fields), floored at 1024 B. Callers on any rank may invoke this read-only helper.
double EstimateLiveGridMeshBytes(grid *g) noexcept {
  if (g == nullptr) {
    return 1024.0;
  }
  const int rank = std::clamp(g->GetGridRank(), 1, MAX_DIMENSION);
  double padded_cells = 1.0;
  for (int d = 0; d < rank; ++d) {
    padded_cells *= static_cast<double>(std::max<int>(1, g->GetGridDimension(d)));
  }
  int nbf = std::max<int>(1, g->ReturnNumberOfBaryonFields());
#ifdef TRANSFER
  if (RadiativeTransfer) {
    nbf += 2;
  }
#endif
  double n_fields = 2.0 * static_cast<double>(nbf);
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    n_fields += 6.0;
  }
  if (SelfGravity) {
    n_fields += 6.0;
  }
  return std::max(1024.0, n_fields * padded_cells * static_cast<double>(sizeof(Real)));
}

// Computes this rank's locally owned mesh + particle bytes on levels [0, max_coarse_level],
// using a persistent per-level cache so repeated fine-level rebuilds resolve immutable coarse
// levels in O(1).
double ComputeLocalCoarseMemoryBytes(LevelHierarchyEntry *LevelArray[], int max_coarse_level,
                                     CoarseMemoryCache *mem_cache = nullptr) {
  if (max_coarse_level < 0 || LevelArray == nullptr) {
    return 0.0;
  }
  struct LevelLocalMemCacheEntry {
    bool valid = false;
    std::uint64_t topo_ep = 0u;
    std::uint64_t store_ep = 0u;
    LevelHierarchyEntry *head = nullptr;
    grid *head_grid = nullptr;
    std::uint64_t head_inst_id = 0u;
    grid *witness_grid = nullptr;
    std::uint64_t witness_inst_id = 0u;
    bool has_no_local_grids = false;
    int level_part_cnt = -1;
    double part_bytes = 0.0;
    double local_mem = 0.0;
  };
  static LevelLocalMemCacheEntry s_lvl_mem_cache[MAX_DEPTH_OF_HIERARCHY];
  auto &pstore = enzo::particles::RankParticleStore::instance();
  const bool pstore_ok = pstore.is_initialized();
  const auto pstore_hv =
      pstore_ok ? pstore.host_view() : enzo::particles::RankParticleSoAView{};
  const double part_bytes = static_cast<double>(PerParticleStoreBytes());

  auto sum_one_level = [&](int l) -> double {
    if (l < 0 || l >= MAX_DEPTH_OF_HIERARCHY) {
      return 0.0;
    }
    LevelHierarchyEntry *head = LevelArray[l];
    auto &ce = s_lvl_mem_cache[l];
    if (head == nullptr || head->GridData == nullptr) {
      ce.valid = false;
      return 0.0;
    }
    const std::uint64_t topo_ep = enzo::mpi::level_topology_epoch(l);
    const std::uint64_t store_ep = pstore_ok ? (pstore.level_layout_epoch(l) + 1u) : 0u;
    const std::uint64_t head_inst_id = head->GridData->GetGridInstanceID();
    const int l_pcnt = (pstore_ok && pstore_hv.level_offsets != nullptr)
                           ? (pstore_hv.level_offsets[l + 1] - pstore_hv.level_offsets[l])
                           : -1;
    bool witness_ok = false;
    if (pstore_ok && store_ep > 0u && ce.valid && ce.topo_ep == topo_ep &&
        ce.store_ep == store_ep && ce.head == head && ce.head_grid == head->GridData &&
        ce.head_inst_id == head_inst_id && ce.level_part_cnt == l_pcnt &&
        ce.part_bytes == part_bytes) {
      if (ce.witness_grid != nullptr) {
        witness_ok = (ce.witness_grid->GetParticleStoreLocalGridIdx() >= 0 &&
                      ce.witness_grid->GetGridInstanceID() == ce.witness_inst_id);
      } else if (ce.has_no_local_grids) {
        const auto &c0 = s_lvl_mem_cache[0];
        witness_ok = (!pstore.local_grids().empty() && c0.valid && c0.witness_grid != nullptr &&
                      c0.witness_grid->GetParticleStoreLocalGridIdx() >= 0 &&
                      c0.witness_grid->GetGridInstanceID() == c0.witness_inst_id);
      }
    }
    if (witness_ok) {
      return ce.local_mem;
    }
    double acc = 0.0;
    grid *first_loc = nullptr;
    for (LevelHierarchyEntry *tmp = head; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      if (first_loc == nullptr) {
        first_loc = g;
      }
      acc += EstimateLiveGridMeshBytes(g);
      const int np = std::max<int>(0, g->ReturnNumberOfParticles());
      acc += static_cast<double>(np) * part_bytes;
    }
    ce.topo_ep = topo_ep;
    ce.store_ep = store_ep;
    ce.head = head;
    ce.head_grid = head->GridData;
    ce.head_inst_id = head_inst_id;
    ce.witness_grid = first_loc;
    ce.witness_inst_id = (first_loc != nullptr) ? first_loc->GetGridInstanceID() : 0u;
    ce.has_no_local_grids = (first_loc == nullptr);
    ce.level_part_cnt = l_pcnt;
    ce.part_bytes = part_bytes;
    ce.local_mem = acc;
    ce.valid = (pstore_ok && store_ep > 0u &&
                ((first_loc != nullptr && first_loc->GetParticleStoreLocalGridIdx() >= 0) ||
                 (first_loc == nullptr && !pstore.local_grids().empty())));
    return acc;
  };

  auto sum_level_range = [&](int l_beg, int l_end) -> double {
    double acc = 0.0;
    for (int l = l_beg; l <= l_end && l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      acc += sum_one_level(l);
    }
    return acc;
  };
  if (mem_cache != nullptr && mem_cache->base_level > 0 &&
      max_coarse_level >= mem_cache->base_level) {
    if (!mem_cache->base_valid) {
      mem_cache->base_my_mem = sum_level_range(0, mem_cache->base_level - 1);
      mem_cache->base_valid = true;
    }
    return mem_cache->base_my_mem + sum_level_range(mem_cache->base_level, max_coarse_level);
  }
  return sum_level_range(0, max_coarse_level);
}

void PopulateCoarseMemoryFromRanks(int max_coarse_level, const enzo::topo::TopologyInfo &topo,
                                   const std::vector<double> &rank_mem,
                                   std::vector<double> &out_rank_mem,
                                   std::vector<double> &out_node_mem,
                                   CoarseMemoryCache *mem_cache = nullptr) {
  const int P = std::max<int>(1, topo.num_ranks);
  const int N_nodes = std::max<int>(1, topo.num_nodes);
  out_rank_mem = rank_mem;
  out_node_mem.assign(static_cast<std::size_t>(N_nodes), 0.0);
  for (int p = 0; p < P && p < static_cast<int>(out_rank_mem.size()); ++p) {
    const int nid = topo.ranks[static_cast<std::size_t>(p)].node_id;
    if (nid >= 0 && nid < N_nodes) {
      out_node_mem[static_cast<std::size_t>(nid)] += out_rank_mem[static_cast<std::size_t>(p)];
    }
  }
  if (mem_cache != nullptr) {
    mem_cache->last_parent_level = max_coarse_level;
    mem_cache->rank_mem = out_rank_mem;
    mem_cache->node_mem = out_node_mem;
  }
}

// Tallies resident mesh and store-backed particle memory (bytes) on levels [0, max_coarse_level]
// into `out_rank_mem` (length `topo.num_ranks`) and `out_node_mem` (length `topo.num_nodes`).
// RebuildHierarchy zeros NumberOfParticles on remote non-owner grids until the final count sync,
// so each rank counts only its own grids locally and exchanges the P totals via MPI_Allgather.
void AccumulateCoarseMemoryBytes(LevelHierarchyEntry *LevelArray[], int max_coarse_level,
                                 const enzo::topo::TopologyInfo &topo,
                                 std::vector<double> &out_rank_mem,
                                 std::vector<double> &out_node_mem,
                                 CoarseMemoryCache *mem_cache = nullptr) {
  const int P = std::max<int>(1, topo.num_ranks);
  const int N_nodes = std::max<int>(1, topo.num_nodes);
  if (mem_cache != nullptr && mem_cache->last_parent_level == max_coarse_level &&
      static_cast<int>(mem_cache->rank_mem.size()) == P &&
      static_cast<int>(mem_cache->node_mem.size()) == N_nodes) {
    out_rank_mem = mem_cache->rank_mem;
    out_node_mem = mem_cache->node_mem;
    return;
  }
  out_rank_mem.assign(static_cast<std::size_t>(P), 0.0);
  out_node_mem.assign(static_cast<std::size_t>(N_nodes), 0.0);
  if (max_coarse_level < 0 || LevelArray == nullptr) {
    return;
  }

  const double my_mem = ComputeLocalCoarseMemoryBytes(LevelArray, max_coarse_level, mem_cache);
  // Symmetrically exchange rank byte totals and sum them into node-level totals.
#ifdef USE_MPI
  if (NumberOfProcessors > 1 && P == NumberOfProcessors) {
    MPI_Allgather(&my_mem, 1, MPI_DOUBLE, out_rank_mem.data(), 1, MPI_DOUBLE, MPI_COMM_WORLD);
  } else
#endif
  {
    if (MyProcessorNumber >= 0 && MyProcessorNumber < P) {
      out_rank_mem[static_cast<std::size_t>(MyProcessorNumber)] = my_mem;
    }
  }
  PopulateCoarseMemoryFromRanks(max_coarse_level, topo, out_rank_mem, out_rank_mem, out_node_mem,
                                mem_cache);
}

// Counts locally resident active Star records (`RankStarTable`) and non-store
// ActiveParticleType records (`RankActiveParticleTable`) inside each half-open subgrid box
// `[box_le, box_re)` on `fine_level` (code coordinates).
//
// Records are filtered to pre-rebuild leaf level <= `fine_level` (unless `fine_level` reaches
// `MaximumRefinementLevel`) so deep fine-level star/sink clusters are billed once to their leaf
// level rather than repeatedly to coarser ancestor subgrids.
//
// Algorithm steps:
//   Step 1: Define half-open box containment and the subgrid lookup lambda (linear scan for
//           `num_subgrids <= 32`, otherwise chaining-mesh acceleration).
//   Step 2: Probe the CSR or linked-list chaining-mesh cell plus outside-mesh overflow lists.
//   Step 3: Count store-backed active `Star` records from `RankStarTable`.
//   Step 4: Count non-store `ActiveParticleType` records from `RankActiveParticleTable`.
//
// Preconditions: rank-local, read-only, no MPI collectives; callers reduce `out_leaf_stars` and
// `out_leaf_aps` across MPI ranks. Uses `ptr_to_sg` only when `chaining_mesh` is non-null.
void CountLocalActiveRecordsInBoxes(int rank_ndim, const std::vector<FLOAT> &box_le,
                                    const std::vector<FLOAT> &box_re, int num_subgrids,
                                    int fine_level, ChainingMeshStructure *chaining_mesh,
                                    const std::unordered_map<const grid *, int> *ptr_to_sg,
                                    std::vector<std::int64_t> &out_leaf_stars,
                                    std::vector<std::int64_t> &out_leaf_aps) {
  out_leaf_stars.assign(static_cast<std::size_t>(std::max(0, num_subgrids)), 0);
  out_leaf_aps.assign(static_cast<std::size_t>(std::max(0, num_subgrids)), 0);
  if (num_subgrids <= 0) {
    return;
  }
  const bool is_finest_possible = (fine_level >= MaximumRefinementLevel);

  // Step 1: Half-open `[box_le, box_re)` test prevents double-counting particles on shared faces.
  auto point_in_sg = [&](int sg, const Coord pos[3]) -> bool {
    const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
    for (int d = 0; d < rank_ndim; ++d) {
      if (pos[d] < box_le[base + static_cast<std::size_t>(d)] ||
          pos[d] >= box_re[base + static_cast<std::size_t>(d)]) {
        return false;
      }
    }
    return true;
  };

  // Build a lightweight sorted-X interval index when `chaining_mesh == nullptr` and
  // `num_subgrids > 32` (BisectOversizedProxySubgrids) to avoid O(N_stars * N_subgrids) scans.
  struct XBoxEntry {
    FLOAT le_x;
    FLOAT re_x;
    int sg;
  };
  std::vector<XBoxEntry> x_sorted;
  FLOAT max_x_width = static_cast<FLOAT>(0);
  if (num_subgrids > 32 && (chaining_mesh == nullptr || ptr_to_sg == nullptr)) {
    x_sorted.resize(static_cast<std::size_t>(num_subgrids));
    for (int sg = 0; sg < num_subgrids; ++sg) {
      const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
      const FLOAT lx = box_le[base];
      const FLOAT rx = box_re[base];
      x_sorted[static_cast<std::size_t>(sg)] = {lx, rx, sg};
      if (rx - lx > max_x_width) {
        max_x_width = rx - lx;
      }
    }
    std::sort(x_sorted.begin(), x_sorted.end(), [](const XBoxEntry &a, const XBoxEntry &b) {
      return (a.le_x != b.le_x) ? (a.le_x < b.le_x) : (a.sg < b.sg);
    });
  }

  // Locate covering subgrid via sorted-X interval binary search when no chaining mesh exists.
  auto locate_covering_sg = [&](const Coord pos[3]) -> int {
    if (num_subgrids <= 32 || chaining_mesh == nullptr || ptr_to_sg == nullptr) {
      if (!x_sorted.empty()) {
        const FLOAT px = static_cast<FLOAT>(pos[0]);
        const FLOAT lo_x = px - max_x_width;
        auto it_end = std::upper_bound(x_sorted.begin(), x_sorted.end(), px,
                                       [](FLOAT val, const XBoxEntry &e) { return val < e.le_x; });
        auto it_beg = std::lower_bound(x_sorted.begin(), it_end, lo_x,
                                       [](const XBoxEntry &e, FLOAT val) { return e.le_x < val; });
        int best_sg = -1;
        for (auto it = it_beg; it != it_end; ++it) {
          if (px < it->re_x && point_in_sg(it->sg, pos)) {
            if (best_sg < 0 || it->sg < best_sg) {
              best_sg = it->sg;
            }
          }
        }
        return best_sg;
      }
      for (int sg = 0; sg < num_subgrids; ++sg) {
        if (point_in_sg(sg, pos)) {
          return sg;
        }
      }
      return -1;
    }
    // Step 2: Query CSR (`ChainOffsets`/`ChainGrids`) or legacy `HeadOfChain` cell bucket, then
    // scan outside-mesh overflow grids for boxes that extend past chaining-mesh bounds.
    const bool use_csr =
        (chaining_mesh->ChainOffsets != nullptr && chaining_mesh->ChainGrids != nullptr);
    if (chaining_mesh->Rank > 0 && (use_csr || chaining_mesh->HeadOfChain != nullptr)) {
      int cell[MAX_DIMENSION] = {0, 0, 0};
      bool inside_mesh = true;
      for (int d = 0; d < rank_ndim; ++d) {
        if (pos[d] < chaining_mesh->LeftEdge[d] || pos[d] >= chaining_mesh->RightEdge[d] ||
            chaining_mesh->CellSize[d] <= static_cast<FLOAT>(0)) {
          inside_mesh = false;
          break;
        }
        const int idx =
            static_cast<int>((pos[d] - chaining_mesh->LeftEdge[d]) / chaining_mesh->CellSize[d]);
        cell[d] = std::clamp(idx, 0, chaining_mesh->Dimension[d] - 1);
      }
      if (inside_mesh) {
        const int flat =
            (cell[2] * chaining_mesh->Dimension[1] + cell[1]) * chaining_mesh->Dimension[0] +
            cell[0];
        if (use_csr) {
          for (int ci = chaining_mesh->ChainOffsets[flat];
               ci < chaining_mesh->ChainOffsets[flat + 1]; ++ci) {
            auto it = ptr_to_sg->find(chaining_mesh->ChainGrids[ci]);
            if (it != ptr_to_sg->end() && point_in_sg(it->second, pos)) {
              return it->second;
            }
          }
        } else {
          for (ChainingMeshLink *lnk = chaining_mesh->HeadOfChain[flat]; lnk != nullptr;
               lnk = lnk->NextLink) {
            auto it = ptr_to_sg->find(lnk->GridData);
            if (it != ptr_to_sg->end() && point_in_sg(it->second, pos)) {
              return it->second;
            }
          }
        }
      }
      // Fall back to outside-mesh overflow grids when `pos` misses all interior cells.
      if (use_csr && chaining_mesh->OutsideGrids != nullptr) {
        for (int oi = 0; oi < chaining_mesh->OutsideCount; ++oi) {
          auto it = ptr_to_sg->find(chaining_mesh->OutsideGrids[oi]);
          if (it != ptr_to_sg->end() && point_in_sg(it->second, pos)) {
            return it->second;
          }
        }
      } else {
        for (ChainingMeshLink *lnk = chaining_mesh->OutsideMesh; lnk != nullptr;
             lnk = lnk->NextLink) {
          auto it = ptr_to_sg->find(lnk->GridData);
          if (it != ptr_to_sg->end() && point_in_sg(it->second, pos)) {
            return it->second;
          }
        }
      }
    }
    return -1;
  };

  // Step 3: Live store-backed active Star records in RankStarTable, attributed to `fine_level`
  // only when pre-rebuild leaf level <= fine_level (or at MaximumRefinementLevel).
  // When chaining_mesh == nullptr and num_subgrids > 32, build a lightweight 16^3
  // spatial bucket index lazily only if this rank owns >= 1 eligible star or AP.
  bool fallback_buckets_built = false;
  constexpr int kFbGrid = 16;
  FLOAT fb_min[MAX_DIMENSION] = {};
  FLOAT fb_max[MAX_DIMENSION] = {};
  FLOAT fb_inv_w[MAX_DIMENSION] = {};
  std::vector<int> fb_head;
  std::vector<int> fb_next;
  std::vector<int> fb_sg;
  auto ensure_fallback_buckets = [&]() {
    if (fallback_buckets_built || num_subgrids <= 32 ||
        (chaining_mesh != nullptr && ptr_to_sg != nullptr)) {
      return;
    }
    fallback_buckets_built = true;
    for (int d = 0; d < rank_ndim; ++d) {
      fb_min[d] = box_le[static_cast<std::size_t>(d)];
      fb_max[d] = box_re[static_cast<std::size_t>(d)];
    }
    for (int sg = 1; sg < num_subgrids; ++sg) {
      const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
      for (int d = 0; d < rank_ndim; ++d) {
        fb_min[d] = std::min(fb_min[d], box_le[base + static_cast<std::size_t>(d)]);
        fb_max[d] = std::max(fb_max[d], box_re[base + static_cast<std::size_t>(d)]);
      }
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      const FLOAT span = (d < rank_ndim) ? (fb_max[d] - fb_min[d]) : static_cast<FLOAT>(1);
      fb_inv_w[d] = (span > static_cast<FLOAT>(0)) ? (static_cast<FLOAT>(kFbGrid) / span)
                                                   : static_cast<FLOAT>(0);
    }
    // Insert every subgrid into all overlapping 16^3 spatial fallback cells.
    const int n_buckets =
        (rank_ndim == 1) ? kFbGrid
                         : ((rank_ndim == 2) ? kFbGrid * kFbGrid : kFbGrid * kFbGrid * kFbGrid);
    fb_head.assign(static_cast<std::size_t>(n_buckets), -1);
    fb_next.reserve(static_cast<std::size_t>(num_subgrids) * 2u);
    fb_sg.reserve(static_cast<std::size_t>(num_subgrids) * 2u);
    for (int sg = 0; sg < num_subgrids; ++sg) {
      const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
      int lo[3] = {0, 0, 0};
      int hi[3] = {0, 0, 0};
      for (int d = 0; d < rank_ndim; ++d) {
        lo[d] =
            std::clamp(static_cast<int>((box_le[base + static_cast<std::size_t>(d)] - fb_min[d]) *
                                        fb_inv_w[d]),
                       0, kFbGrid - 1);
        hi[d] =
            std::clamp(static_cast<int>((box_re[base + static_cast<std::size_t>(d)] - fb_min[d]) *
                                        fb_inv_w[d]),
                       0, kFbGrid - 1);
      }
      for (int iz = lo[2]; iz <= hi[2]; ++iz) {
        for (int iy = lo[1]; iy <= hi[1]; ++iy) {
          for (int ix = lo[0]; ix <= hi[0]; ++ix) {
            const int b = (iz * kFbGrid + iy) * kFbGrid + ix;
            const int node = static_cast<int>(fb_sg.size());
            fb_sg.push_back(sg);
            fb_next.push_back(fb_head[static_cast<std::size_t>(b)]);
            fb_head[static_cast<std::size_t>(b)] = node;
          }
        }
      }
    }
  };

  // Map query position into its fallback bucket and test candidate boxes.
  auto locate_covering_sg_fast = [&](const Coord pos[3]) -> int {
    if ((chaining_mesh != nullptr && ptr_to_sg != nullptr) || num_subgrids <= 32) {
      return locate_covering_sg(pos);
    }
    ensure_fallback_buckets();
    int c[3] = {0, 0, 0};
    for (int d = 0; d < rank_ndim; ++d) {
      if (pos[d] < fb_min[d] || pos[d] >= fb_max[d]) {
        return -1;
      }
      const int idx = static_cast<int>((pos[d] - fb_min[d]) * fb_inv_w[d]);
      c[d] = std::clamp(idx, 0, kFbGrid - 1);
    }
    const int b = (c[2] * kFbGrid + c[1]) * kFbGrid + c[0];
    for (int node = fb_head[static_cast<std::size_t>(b)]; node >= 0;
         node = fb_next[static_cast<std::size_t>(node)]) {
      const int sg = fb_sg[static_cast<std::size_t>(node)];
      if (point_in_sg(sg, pos)) {
        return sg;
      }
    }
    return -1;
  };

  const auto &store = enzo::particles::RankParticleStore::instance();
  const auto &star_tbl = enzo::particles::RankStarTable::instance();
  for (const auto &rec : star_tbl.records()) {
    int pre_lvl = rec.level;
    const int snap_lvl = store.pre_rebuild_level_for_id(rec.id);
    if (snap_lvl >= 0) {
      pre_lvl = snap_lvl;
    }
    if (!is_finest_possible && pre_lvl > fine_level) {
      continue;
    }
    const int sg = locate_covering_sg_fast(rec.pos);
    if (sg >= 0) {
      out_leaf_stars[static_cast<std::size_t>(sg)] += 1;
    }
  }

  // Step 4: Live non-store ActiveParticleType records in RankActiveParticleTable, similarly
  // filtered to pre-rebuild leaf level <= fine_level.
  if (EnabledActiveParticlesCount > 0) {
    const auto &ap_tbl = enzo::particles::RankActiveParticleTable::instance();
    for (int t = 0; t < EnabledActiveParticlesCount && t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
      for (ActiveParticleType *ap : ap_tbl.entries(t)) {
        if (ap == nullptr) {
          continue;
        }
        const int snap_lvl = ap_tbl.pre_rebuild_level_for_id(ap->ReturnID());
        const int pre_lvl = (snap_lvl >= 0) ? snap_lvl : ap->ReturnLevel();
        if (!is_finest_possible && pre_lvl > fine_level) {
          continue;
        }
        const FLOAT *p = ap->ReturnPosition();
        if (p == nullptr) {
          continue;
        }
        const Coord pos[3] = {p[0], (rank_ndim > 1) ? p[1] : static_cast<Coord>(0),
                              (rank_ndim > 2) ? p[2] : static_cast<Coord>(0)};
        const int sg = locate_covering_sg_fast(pos);
        if (sg >= 0) {
          out_leaf_aps[static_cast<std::size_t>(sg)] += 1;
        }
      }
    }
  }
}

// Returns the intersection volume of axis-aligned boxes `[a_le, a_re]` and `[b_le, b_re]` (code
// coordinates) normalized by cell widths `fine_cw` into fine-cell units. Returns 0 when disjoint
// or if any active axis has non-positive `fine_cw`.
double ComputeBoxOverlapFineCells(int rank_ndim, const FLOAT a_le[MAX_DIMENSION],
                                  const FLOAT a_re[MAX_DIMENSION], const FLOAT b_le[MAX_DIMENSION],
                                  const FLOAT b_re[MAX_DIMENSION],
                                  const FLOAT fine_cw[MAX_DIMENSION]) noexcept {
  double cells = 1.0;
  for (int d = 0; d < rank_ndim; ++d) {
    const FLOAT lo = std::max(a_le[d], b_le[d]);
    const FLOAT hi = std::min(a_re[d], b_re[d]);
    if (hi <= lo || fine_cw[d] <= static_cast<FLOAT>(0)) {
      return 0.0;
    }
    cells *= static_cast<double>((hi - lo) / fine_cw[d]);
  }
  return cells;
}

// Estimates sibling ghost-zone exchange payload (bytes) from `g_u`'s effective-ghost-expanded
// box onto `g_v`'s active box across `n_hydro_stages` hydro stages, `nbf` baryon fields, and
// `grav_iters` gravity iterations (plus MHD-CT face fields and SelfGravity potential exchanges).
// Tests periodic minimum-image shifts only along axes where `btype[d] == periodic`. Rank-local,
// read-only, no MPI calls.
double ComputeSiblingGhostOverlapBytes(int rank_ndim, const grid *g_u, const grid *g_v,
                                       const boundary_type btype[MAX_DIMENSION], int n_hydro_stages,
                                       int nbf, int grav_iters) noexcept {
  if (g_u == nullptr || g_v == nullptr) {
    return 0.0;
  }
  int rank_u = rank_ndim;
  int dims_u[MAX_DIMENSION] = {1, 1, 1};
  FLOAT le_u[MAX_DIMENSION] = {};
  FLOAT re_u[MAX_DIMENSION] = {};
  int rank_v = rank_ndim;
  int dims_v[MAX_DIMENSION] = {1, 1, 1};
  FLOAT le_v[MAX_DIMENSION] = {};
  FLOAT re_v[MAX_DIMENSION] = {};
  const_cast<grid *>(g_u)->ReturnGridInfo(&rank_u, dims_u, le_u, re_u);
  const_cast<grid *>(g_v)->ReturnGridInfo(&rank_v, dims_v, le_v, re_v);

  const int ng_eff = std::max<int>(1, g_u->GetEffectiveGhostZones());
  double ovlp_cells = 1.0;
  for (int d = 0; d < rank_ndim; ++d) {
    const int act_u = std::max<int>(1, dims_u[d] - 2 * NumberOfGhostZones);
    const FLOAT cw = (re_u[d] - le_u[d]) / static_cast<FLOAT>(act_u);
    if (cw <= static_cast<FLOAT>(0)) {
      return 0.0;
    }
    const FLOAT ext_le_u = le_u[d] - static_cast<FLOAT>(ng_eff) * cw;
    const FLOAT ext_re_u = re_u[d] + static_cast<FLOAT>(ng_eff) * cw;

    // Check periodic minimum-image shifts {-L, 0, +L} ONLY when BoundaryType[d] == periodic!
    const FLOAT dom_w = DomainRightEdge[d] - DomainLeftEdge[d];
    const bool axis_periodic = (btype != nullptr && btype[d] == periodic);
    double best_1d = 0.0;
    for (int s = -1; s <= 1; ++s) {
      if (s != 0 && (!axis_periodic || dom_w <= static_cast<FLOAT>(0))) {
        continue;
      }
      const FLOAT shift = static_cast<FLOAT>(s) * dom_w;
      const FLOAT lo = std::max(ext_le_u, le_v[d] + shift);
      const FLOAT hi = std::min(ext_re_u, re_v[d] + shift);
      if (hi > lo) {
        best_1d = std::max(best_1d, static_cast<double>((hi - lo) / cw));
      }
    }
    if (best_1d <= 1.0e-3) {
      return 0.0;
    }
    ovlp_cells *= best_1d;
  }

  double field_mult = static_cast<double>(n_hydro_stages * std::max<int>(1, nbf));
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    field_mult += 3.0 * static_cast<double>(n_hydro_stages);
  }
  if (SelfGravity) {
    // GravitatingMassField boundary exchange + (1 + grav_iters) Potential ghost exchanges.
    field_mult += static_cast<double>(2 + std::max<int>(0, grav_iters));
  }
  return ovlp_cells * field_mult * static_cast<double>(sizeof(Real));
}

// Queries `mesh` for all subgrid indices in `ptr_to_sg` (excluding `g_u`) whose chaining-mesh
// buckets intersect `g_u`'s effective-ghost-expanded box `[le_u, re_u]` (code coordinates, cell
// widths `cw_u`). Does not filter by `MyProcessorNumber`, allowing ROOT_PROCESSOR to extract the
// full global sibling graph. Uses generation-stamped deduplication via `seen_stamp`/`cur_stamp`
// and appends matching subgrid indices to `out_neighbors` (cleared on entry). Rank-local only.
void QueryChainingMeshCandidatesGlobal(
    int rank_ndim, const grid *g_u, const FLOAT le_u[MAX_DIMENSION],
    const FLOAT re_u[MAX_DIMENSION], const FLOAT cw_u[MAX_DIMENSION],
    const ChainingMeshStructure &mesh, const std::unordered_map<const grid *, int> &ptr_to_sg,
    std::vector<int> &seen_stamp, int cur_stamp, std::vector<int> &out_neighbors) {
  out_neighbors.clear();
  if (g_u == nullptr || mesh.Rank <= 0 ||
      (mesh.HeadOfChain == nullptr && mesh.ChainOffsets == nullptr)) {
    return;
  }
  const int ng_eff = std::max<int>(1, const_cast<grid *>(g_u)->GetEffectiveGhostZones());
  int istart[MAX_DIMENSION] = {0, 0, 0};
  int iend[MAX_DIMENSION] = {0, 0, 0};
  bool inside_mesh = true;
  bool outside_mesh = false;

  // Clamp non-periodic overhangs (flagging outside-mesh scan) and shift indices by +Dimension[d]
  // so negative periodic coordinates stay non-negative before modulo wrap; cap full-axis spans.
  for (int d = 0; d < rank_ndim; ++d) {
    FLOAT left = le_u[d] - static_cast<FLOAT>(ng_eff) * cw_u[d];
    FLOAT right = re_u[d] + static_cast<FLOAT>(ng_eff) * cw_u[d];
    if (left < mesh.LeftEdge[d] && mesh.BoundaryType[d] != periodic) {
      left = mesh.LeftEdge[d];
      outside_mesh = true;
    }
    if (right > mesh.RightEdge[d] && mesh.BoundaryType[d] != periodic) {
      right = mesh.RightEdge[d];
      outside_mesh = true;
    }
    if (right < mesh.LeftEdge[d] || left > mesh.RightEdge[d] ||
        mesh.CellSize[d] <= static_cast<FLOAT>(0)) {
      inside_mesh = false;
      break;
    }
    const FLOAT fl =
        (left - mesh.LeftEdge[d]) / mesh.CellSize[d] + static_cast<FLOAT>(mesh.Dimension[d]);
    const FLOAT fr =
        (right - mesh.LeftEdge[d]) / mesh.CellSize[d] + static_cast<FLOAT>(mesh.Dimension[d]);
    istart[d] = enzo::nint<int>(static_cast<double>(fl));
    iend[d] = enzo::nint<int>(static_cast<double>(fr));
    if (iend[d] - istart[d] >= mesh.Dimension[d]) {
      istart[d] = mesh.Dimension[d];
      iend[d] = 2 * mesh.Dimension[d] - 1;
    }
  }

  // O(1) generation-stamped deduplication avoids clearing `seen_stamp` between query grids.
  auto consider = [&](const grid *cand) {
    if (cand == nullptr || cand == g_u) {
      return;
    }
    auto it = ptr_to_sg.find(cand);
    if (it == ptr_to_sg.end()) {
      return;
    }
    const int v = it->second;
    if (seen_stamp[static_cast<std::size_t>(v)] != cur_stamp) {
      seen_stamp[static_cast<std::size_t>(v)] = cur_stamp;
      out_neighbors.push_back(v);
    }
  };

  // Wrap periodic cell indices modulo `mesh.Dimension[d]` and walk CSR or linked-list buckets.
  if (inside_mesh) {
    const bool use_csr = (mesh.ChainOffsets != nullptr && mesh.ChainGrids != nullptr);
    for (int k = istart[2]; k <= iend[2]; ++k) {
      const int k1 = (rank_ndim > 2) ? (k % mesh.Dimension[2]) : 0;
      for (int j = istart[1]; j <= iend[1]; ++j) {
        const int j1 = (rank_ndim > 1) ? (j % mesh.Dimension[1]) : 0;
        const int plane = (k1 * mesh.Dimension[1] + j1) * mesh.Dimension[0];
        for (int i = istart[0]; i <= iend[0]; ++i) {
          const int i1 = i % mesh.Dimension[0];
          const int cell = plane + i1;
          if (use_csr) {
            for (int ci = mesh.ChainOffsets[cell]; ci < mesh.ChainOffsets[cell + 1]; ++ci) {
              consider(mesh.ChainGrids[ci]);
            }
          } else if (mesh.HeadOfChain != nullptr) {
            for (ChainingMeshLink *lnk = mesh.HeadOfChain[cell]; lnk != nullptr;
                 lnk = lnk->NextLink) {
              consider(lnk->GridData);
            }
          }
        }
      }
    }
  }

  // Scan overflow lists when the ghost halo extends beyond non-periodic chaining-mesh bounds.
  if (outside_mesh || !inside_mesh) {
    if (mesh.ChainOffsets != nullptr && mesh.OutsideGrids != nullptr) {
      for (int oi = 0; oi < mesh.OutsideCount; ++oi) {
        consider(mesh.OutsideGrids[oi]);
      }
    } else {
      for (ChainingMeshLink *lnk = mesh.OutsideMesh; lnk != nullptr; lnk = lnk->NextLink) {
        consider(lnk->GridData);
      }
    }
  }
}

// Walks `ParentGrid` pointers upward from `sub_he` (at `sub_level`) until `max_static_level`
// (clamped >= 0) or the root grid, returning that ancestor's processor number or -1 if absent.
int FindRootSubtreeAncestorProc(const HierarchyEntry *sub_he, int max_static_level,
                                int sub_level) noexcept {
  if (sub_he == nullptr) {
    return -1;
  }
  const HierarchyEntry *cur = sub_he;
  int cur_lvl = sub_level;
  const int stop_lvl = std::max<int>(0, max_static_level);
  while (cur->ParentGrid != nullptr && cur_lvl > stop_lvl) {
    cur = cur->ParentGrid;
    --cur_lvl;
  }
  return (cur->GridData != nullptr) ? cur->GridData->ReturnProcessorNumber() : -1;
}

}  // namespace

// Associative pairwise reducer for `SubgridDynamicReducePOD`: sums particle/star/AP counts, total
// old-grid overlap volume, and stiffness moments, and retains the rank with strictly largest
// positive `max_rank_overlap_cells` (lowest `best_old_proc` wins ties). Host-only, noexcept.
SubgridDynamicReducePOD ReduceSubgridDynamicPair(const SubgridDynamicReducePOD &a,
                                                 const SubgridDynamicReducePOD &b) noexcept {
  SubgridDynamicReducePOD out{};
  out.leaf_particles = a.leaf_particles + b.leaf_particles;
  out.cic_particles = a.cic_particles + b.cic_particles;
  out.leaf_stars = a.leaf_stars + b.leaf_stars;
  out.leaf_aps = a.leaf_aps + b.leaf_aps;
  out.total_old_overlap_cells = a.total_old_overlap_cells + b.total_old_overlap_cells;
  out.sum_vol_eta = a.sum_vol_eta + b.sum_vol_eta;
  out.sum_vol_inv_var = a.sum_vol_inv_var + b.sum_vol_inv_var;

  const bool a_valid = (a.best_old_proc >= 0 && a.max_rank_overlap_cells > 0.0);
  const bool b_valid = (b.best_old_proc >= 0 && b.max_rank_overlap_cells > 0.0);
  if (a_valid && !b_valid) {
    out.max_rank_overlap_cells = a.max_rank_overlap_cells;
    out.best_old_proc = a.best_old_proc;
  } else if (!a_valid && b_valid) {
    out.max_rank_overlap_cells = b.max_rank_overlap_cells;
    out.best_old_proc = b.best_old_proc;
  } else if (a_valid && b_valid) {
    if (a.max_rank_overlap_cells > b.max_rank_overlap_cells ||
        (a.max_rank_overlap_cells == b.max_rank_overlap_cells &&
         a.best_old_proc < b.best_old_proc)) {
      out.max_rank_overlap_cells = a.max_rank_overlap_cells;
      out.best_old_proc = a.best_old_proc;
    } else {
      out.max_rank_overlap_cells = b.max_rank_overlap_cells;
      out.best_old_proc = b.best_old_proc;
    }
  } else {
    out.max_rank_overlap_cells = 0.0;
    out.best_old_proc = -1;
  }
  return out;
}

// Globally reduces `count` `SubgridDynamicReducePOD` entries across MPI_COMM_WORLD onto all
// ranks (`all_ranks == true`) or onto ROOT_PROCESSOR (`all_ranks == false`). Single-rank and
// non-MPI builds copy `local_in` to `out_buf` directly. Collective across all MPI ranks.
void ReduceSubgridDynamicMetadata(const SubgridDynamicReducePOD *local_in,
                                  SubgridDynamicReducePOD *out_buf, int count,
                                  [[maybe_unused]] bool all_ranks) {
  if (count <= 0 || local_in == nullptr ||
      (out_buf == nullptr && MyProcessorNumber == ROOT_PROCESSOR)) {
    return;
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    // Pack into predefined MPI_DOUBLE (MPI_SUM) and MPI_DOUBLE_INT (MPI_MAXLOC) buffers so
    // hardware-offloaded collectives (Cray MPICH / OpenMPI HAN) execute natively without custom
    // MPI_Op + derived-type limitations, while preserving exact associative max-overlap semantics.
    struct DoubleIntPair {
      double val;
      int loc;
    };
    const std::size_t n = static_cast<std::size_t>(count);
    std::vector<double> sum_in(7u * n, 0.0);
    std::vector<DoubleIntPair> max_in(n);
    for (std::size_t i = 0; i < n; ++i) {
      const SubgridDynamicReducePOD &src = local_in[i];
      sum_in[7u * i + 0u] = static_cast<double>(src.leaf_particles);
      sum_in[7u * i + 1u] = static_cast<double>(src.cic_particles);
      sum_in[7u * i + 2u] = static_cast<double>(src.leaf_stars);
      sum_in[7u * i + 3u] = static_cast<double>(src.leaf_aps);
      sum_in[7u * i + 4u] = src.total_old_overlap_cells;
      sum_in[7u * i + 5u] = src.sum_vol_eta;
      sum_in[7u * i + 6u] = src.sum_vol_inv_var;
      constexpr int kInvalidProcLoc = std::numeric_limits<int>::max();
      if (src.best_old_proc >= 0 && src.max_rank_overlap_cells > 0.0) {
        max_in[i] = DoubleIntPair{src.max_rank_overlap_cells, src.best_old_proc};
      } else {
        max_in[i] = DoubleIntPair{-1.0, kInvalidProcLoc};
      }
    }

    const bool has_out = all_ranks || (MyProcessorNumber == ROOT_PROCESSOR);
    std::vector<double> sum_out(has_out ? (7u * n) : 0u, 0.0);
    std::vector<DoubleIntPair> max_out(has_out ? n : 0u);

    // Use two-tier intra-node then node-leader MPI_Reduce when reducing to root on multi-node
    // jobs to minimize off-node collective traffic.
    if (all_ranks) {
      MPI_Allreduce(sum_in.data(), sum_out.data(), 7 * count, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(max_in.data(), max_out.data(), count, MPI_DOUBLE_INT, MPI_MAXLOC,
                    MPI_COMM_WORLD);
    } else {
      auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
      if (mpi_topo.num_nodes() > 1 && mpi_topo.num_nodes() < mpi_topo.world_size()) {
        std::vector<double> node_sum(mpi_topo.node_rank() == 0 ? (7u * n) : 0u, 0.0);
        std::vector<DoubleIntPair> node_max(mpi_topo.node_rank() == 0 ? n : 0u);
        if (mpi_topo.node_size() > 1) {
          MPI_Reduce(sum_in.data(), (mpi_topo.node_rank() == 0) ? node_sum.data() : nullptr,
                     7 * count, MPI_DOUBLE, MPI_SUM, 0, mpi_topo.node_comm());
          MPI_Reduce(max_in.data(), (mpi_topo.node_rank() == 0) ? node_max.data() : nullptr, count,
                     MPI_DOUBLE_INT, MPI_MAXLOC, 0, mpi_topo.node_comm());
        } else {
          node_sum = sum_in;
          node_max = max_in;
        }
        if (mpi_topo.node_rank() == 0) {
          MPI_Reduce(node_sum.data(), has_out ? sum_out.data() : nullptr, 7 * count, MPI_DOUBLE,
                     MPI_SUM, 0, mpi_topo.node_leader_comm());
          MPI_Reduce(node_max.data(), has_out ? max_out.data() : nullptr, count, MPI_DOUBLE_INT,
                     MPI_MAXLOC, 0, mpi_topo.node_leader_comm());
        }
      } else {
        MPI_Reduce(sum_in.data(), has_out ? sum_out.data() : nullptr, 7 * count, MPI_DOUBLE,
                   MPI_SUM, ROOT_PROCESSOR, MPI_COMM_WORLD);
        MPI_Reduce(max_in.data(), has_out ? max_out.data() : nullptr, count, MPI_DOUBLE_INT,
                   MPI_MAXLOC, ROOT_PROCESSOR, MPI_COMM_WORLD);
      }
    }

    // Restore 64-bit integer counts with `std::llround` and decode invalid MAXLOC sentinels to -1.
    if (has_out && out_buf != nullptr) {
      for (std::size_t i = 0; i < n; ++i) {
        SubgridDynamicReducePOD &dst = out_buf[i];
        dst.leaf_particles = std::llround(sum_out[7u * i + 0u]);
        dst.cic_particles = std::llround(sum_out[7u * i + 1u]);
        dst.leaf_stars = std::llround(sum_out[7u * i + 2u]);
        dst.leaf_aps = std::llround(sum_out[7u * i + 3u]);
        dst.total_old_overlap_cells = sum_out[7u * i + 4u];
        dst.sum_vol_eta = sum_out[7u * i + 5u];
        dst.sum_vol_inv_var = sum_out[7u * i + 6u];
        constexpr int kInvalidProcLoc = std::numeric_limits<int>::max();
        if (max_out[i].val > 0.0 && max_out[i].loc >= 0 && max_out[i].loc < kInvalidProcLoc) {
          dst.max_rank_overlap_cells = max_out[i].val;
          dst.best_old_proc = max_out[i].loc;
        } else {
          dst.max_rank_overlap_cells = 0.0;
          dst.best_old_proc = -1;
        }
      }
    }
    return;
  }
#endif
  if (out_buf != nullptr) {
    std::memcpy(out_buf, local_in,
                static_cast<std::size_t>(count) * sizeof(SubgridDynamicReducePOD));
  }
}

namespace {
// Slimmed 3-double + MAXLOC reduction used by SolveTopologyLoadBalanceLevel when
// BisectOversizedProxySubgrids already reduced global [leaf, cic, leaf_star, leaf_ap] counts
// into CoarseMemoryCache (cuts MPI_Reduce payload by 57%).
void ReduceSubgridOverlapOnlyToRoot(const SubgridDynamicReducePOD *local_in,
                                    SubgridDynamicReducePOD *root_out, int count,
                                    const std::int64_t *global_counts_4x) {
  if (count <= 0) {
    return;
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    struct DoubleIntPair {
      double val;
      int loc;
    };
    const std::size_t n = static_cast<std::size_t>(count);
    std::vector<double> sum_in(3u * n, 0.0);
    std::vector<DoubleIntPair> max_in(n);
    constexpr int kInvalidProcLoc = std::numeric_limits<int>::max();
    for (std::size_t i = 0; i < n; ++i) {
      const SubgridDynamicReducePOD &src = local_in[i];
      sum_in[3u * i + 0u] = src.total_old_overlap_cells;
      sum_in[3u * i + 1u] = src.sum_vol_eta;
      sum_in[3u * i + 2u] = src.sum_vol_inv_var;
      if (src.best_old_proc >= 0 && src.max_rank_overlap_cells > 0.0) {
        max_in[i] = DoubleIntPair{src.max_rank_overlap_cells, src.best_old_proc};
      } else {
        max_in[i] = DoubleIntPair{-1.0, kInvalidProcLoc};
      }
    }
    const bool has_out = (MyProcessorNumber == ROOT_PROCESSOR);
    std::vector<double> sum_out(has_out ? (3u * n) : 0u, 0.0);
    std::vector<DoubleIntPair> max_out(has_out ? n : 0u);
    auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
    if (mpi_topo.num_nodes() > 1 && mpi_topo.num_nodes() < mpi_topo.world_size()) {
      std::vector<double> node_sum(mpi_topo.node_rank() == 0 ? (3u * n) : 0u, 0.0);
      std::vector<DoubleIntPair> node_max(mpi_topo.node_rank() == 0 ? n : 0u);
      if (mpi_topo.node_size() > 1) {
        MPI_Reduce(sum_in.data(), (mpi_topo.node_rank() == 0) ? node_sum.data() : nullptr,
                   3 * count, MPI_DOUBLE, MPI_SUM, 0, mpi_topo.node_comm());
        MPI_Reduce(max_in.data(), (mpi_topo.node_rank() == 0) ? node_max.data() : nullptr, count,
                   MPI_DOUBLE_INT, MPI_MAXLOC, 0, mpi_topo.node_comm());
      } else {
        node_sum = sum_in;
        node_max = max_in;
      }
      if (mpi_topo.node_rank() == 0) {
        MPI_Reduce(node_sum.data(), has_out ? sum_out.data() : nullptr, 3 * count, MPI_DOUBLE,
                   MPI_SUM, 0, mpi_topo.node_leader_comm());
        MPI_Reduce(node_max.data(), has_out ? max_out.data() : nullptr, count, MPI_DOUBLE_INT,
                   MPI_MAXLOC, 0, mpi_topo.node_leader_comm());
      }
    } else {
      MPI_Reduce(sum_in.data(), has_out ? sum_out.data() : nullptr, 3 * count, MPI_DOUBLE, MPI_SUM,
                 ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Reduce(max_in.data(), has_out ? max_out.data() : nullptr, count, MPI_DOUBLE_INT,
                 MPI_MAXLOC, ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
    if (has_out && root_out != nullptr) {
      for (std::size_t i = 0; i < n; ++i) {
        SubgridDynamicReducePOD &dst = root_out[i];
        dst.leaf_particles = global_counts_4x[4u * i + 0u];
        dst.cic_particles = global_counts_4x[4u * i + 1u];
        dst.leaf_stars = global_counts_4x[4u * i + 2u];
        dst.leaf_aps = global_counts_4x[4u * i + 3u];
        dst.total_old_overlap_cells = sum_out[3u * i + 0u];
        dst.sum_vol_eta = sum_out[3u * i + 1u];
        dst.sum_vol_inv_var = sum_out[3u * i + 2u];
        if (max_out[i].val > 0.0 && max_out[i].loc >= 0 && max_out[i].loc < kInvalidProcLoc) {
          dst.max_rank_overlap_cells = max_out[i].val;
          dst.best_old_proc = max_out[i].loc;
        } else {
          dst.max_rank_overlap_cells = 0.0;
          dst.best_old_proc = -1;
        }
      }
    }
    return;
  }
#endif
  if (root_out != nullptr) {
    std::memcpy(root_out, local_in,
                static_cast<std::size_t>(count) * sizeof(SubgridDynamicReducePOD));
  }
}
}  // namespace

// Iteratively bisects oversized proxy subgrids at `fine_level = parent_level + 1` before baryon
// and particle allocation so single heavy AMR patches do not bottleneck one MPI rank.
//
// Each pass runs up to `kMaxBisectPasses` (3) times using work/memory limits derived from
// `kProxySplitMaxWorkFrac` over `m_est = min(P, max(n_sub, 2))` ranks and `kProxySplitMaxMemFrac`
// times the rank memory headroom (capped by usable GPU VRAM when active). Cuts occur along the
// longest refinement-aligned axis at the weighted particle+cell work median while honoring
// `min_fine_edge` (16 cells on GPU, 8 on CPU) on both halves.
//
// Algorithm steps (per pass):
//   Step 1: Globally reduce leaf, CIC, active-star, and active-AP counts per proxy subgrid.
//   Step 2: Predict per-subgrid work/memory and select refinement-aligned split axes for proxies
//           exceeding either threshold.
//   Step 3: Accumulate one globally reduced 1D parent-cell work histogram across pending splits.
//   Step 4: Split each pending proxy at its parent-cell-aligned work median, splice the new
//           sibling into `HierarchyEntry`/`LevelHierarchyEntry`, and re-run particle binning when
//           `need_subgrid_rebin` is true.
//
// Preconditions: collective across all MPI ranks (`MPI_Allreduce` guarantees 100% rank-identical
// split decisions). Returns total bisections performed; may throw via ENZO_FAIL if re-binning
// fails.
std::int64_t GpuConsolidateCellThreshold() noexcept {
  static const std::int64_t thresh = []() noexcept -> std::int64_t {
    if (const char *env = std::getenv("ENZO_LB5_GPU_CONSOLIDATE_CELLS");
        env != nullptr && env[0] != '\0') {
      return std::max<std::int64_t>(0, std::strtoll(env, nullptr, 10));
    }
    if (const char *env = std::getenv("ENZO_LB_GPU_CONSOLIDATE_CELLS");
        env != nullptr && env[0] != '\0') {
      return std::max<std::int64_t>(0, std::strtoll(env, nullptr, 10));
    }
    return 65536;
  }();
  return thresh;
}

bool GpuPullDeepParentsEnabled() noexcept {
  static const bool enabled = enzo::mpi::env_flag_enabled("ENZO_LB5_GPU_PULL_DEEP_PARENTS", true);
  return enabled;
}

int GpuSibIslandMinLevel() noexcept {
  static const int min_lvl = []() noexcept -> int {
    if (!enzo::mpi::env_flag_enabled("ENZO_LB5_GPU_SIB_ISLAND_SNAP", true)) {
      return 999;
    }
    if (const char *env = std::getenv("ENZO_LB5_GPU_SIB_ISLAND_MIN_LVL");
        env != nullptr && env[0] != '\0') {
      return static_cast<int>(std::strtol(env, nullptr, 10));
    }
    return 6;
  }();
  return min_lvl;
}

int SnapSmallCutSiblingIslands(std::vector<SiblingIslandGrid> &grids, int num_ranks,
                               const double dom_le[3], const double dom_re[3],
                               double max_comp_frac, int *out_islands) {
  if (out_islands != nullptr) {
    *out_islands = 0;
  }
  const std::size_t ng = grids.size();
  if (ng < 2u || num_ranks <= 1) {
    return 0;
  }
  double dom_w[3] = {dom_re[0] - dom_le[0], dom_re[1] - dom_le[1], dom_re[2] - dom_le[2]};
  for (int d = 0; d < 3; ++d) {
    if (dom_w[d] <= 0.0) {
      dom_w[d] = 1.0;
    }
  }
  std::int64_t lv_tot_act = 0;
  std::vector<std::int64_t> rank_lv_act(static_cast<std::size_t>(num_ranks), 0);
  for (const auto &g : grids) {
    lv_tot_act += g.act;
    if (g.proc >= 0 && g.proc < num_ranks) {
      rank_lv_act[static_cast<std::size_t>(g.proc)] += g.act;
    }
  }
  if (lv_tot_act <= 0) {
    return 0;
  }

  // O(N) periodic 32^3 spatial hash + union-find for gravity-padded sibling overlaps.
  constexpr int kHashN = 32;
  constexpr int kHashCells = kHashN * kHashN * kHashN;
  std::vector<std::vector<int>> buckets(static_cast<std::size_t>(kHashCells));
  for (std::size_t i = 0; i < ng; ++i) {
    const auto &g = grids[i];
    int lo[3], hi[3];
    for (int d = 0; d < 3; ++d) {
      const double u0 = (g.le[d] - g.pad[d] - dom_le[d]) / dom_w[d];
      const double u1 = (g.re[d] + g.pad[d] - dom_le[d]) / dom_w[d];
      lo[d] = static_cast<int>(std::floor(u0 * kHashN));
      hi[d] = static_cast<int>(std::floor(u1 * kHashN));
      if (hi[d] - lo[d] >= kHashN) {
        lo[d] = 0;
        hi[d] = kHashN - 1;
      }
    }
    for (int ix = lo[0]; ix <= hi[0]; ++ix) {
      const int bx = ((ix % kHashN) + kHashN) % kHashN;
      for (int iy = lo[1]; iy <= hi[1]; ++iy) {
        const int by = ((iy % kHashN) + kHashN) % kHashN;
        for (int iz = lo[2]; iz <= hi[2]; ++iz) {
          const int bz = ((iz % kHashN) + kHashN) % kHashN;
          buckets[static_cast<std::size_t>((bx * kHashN + by) * kHashN + bz)].push_back(
              static_cast<int>(i));
        }
      }
    }
  }

  std::vector<int> uf(ng);
  for (std::size_t i = 0; i < ng; ++i) {
    uf[i] = static_cast<int>(i);
  }
  auto uf_find = [&](int x) noexcept -> int {
    while (uf[static_cast<std::size_t>(x)] != x) {
      uf[static_cast<std::size_t>(x)] =
          uf[static_cast<std::size_t>(uf[static_cast<std::size_t>(x)])];
      x = uf[static_cast<std::size_t>(x)];
    }
    return x;
  };
  auto periodic_overlap = [&](const SiblingIslandGrid &a, const SiblingIslandGrid &b) noexcept {
    for (int d = 0; d < 3; ++d) {
      const double pd = std::max(a.pad[d], b.pad[d]);
      const double w = dom_w[d];
      const bool ov0 = (a.re[d] + pd > b.le[d] && b.re[d] + pd > a.le[d]);
      if (ov0) {
        continue;
      }
      const bool ovp = (a.re[d] + pd > b.le[d] + w && b.re[d] + w + pd > a.le[d]);
      if (ovp) {
        continue;
      }
      const bool ovm = (a.re[d] + pd > b.le[d] - w && b.re[d] - w + pd > a.le[d]);
      if (!ovm) {
        return false;
      }
    }
    return true;
  };

  for (const auto &cell : buckets) {
    const std::size_t m = cell.size();
    for (std::size_t a = 0; a < m; ++a) {
      const int ia = cell[a];
      for (std::size_t b = a + 1u; b < m; ++b) {
        const int ib = cell[b];
        const int ra = uf_find(ia);
        const int rb = uf_find(ib);
        if (ra != rb && periodic_overlap(grids[static_cast<std::size_t>(ia)],
                                         grids[static_cast<std::size_t>(ib)])) {
          uf[static_cast<std::size_t>(ra)] = rb;
        }
      }
    }
  }

  std::unordered_map<int, std::vector<int>> comps;
  comps.reserve(ng);
  for (std::size_t i = 0; i < ng; ++i) {
    comps[uf_find(static_cast<int>(i))].push_back(static_cast<int>(i));
  }

  int snapped_grids = 0;
  int snapped_islands = 0;
  std::vector<std::int64_t> comp_ract(static_cast<std::size_t>(num_ranks), 0);
  for (const auto &kv : comps) {
    const auto &comp = kv.second;
    if (comp.size() < 2u) {
      continue;
    }
    std::fill(comp_ract.begin(), comp_ract.end(), 0);
    std::int64_t comp_act = 0;
    for (int ci : comp) {
      const auto &g = grids[static_cast<std::size_t>(ci)];
      comp_act += g.act;
      if (g.proc >= 0 && g.proc < num_ranks) {
        comp_ract[static_cast<std::size_t>(g.proc)] += g.act;
      }
    }
    int n_parts = 0;
    for (int p = 0; p < num_ranks; ++p) {
      if (comp_ract[static_cast<std::size_t>(p)] > 0) {
        ++n_parts;
      }
    }
    if (n_parts >= 2 &&
        static_cast<double>(comp_act) <= max_comp_frac * static_cast<double>(lv_tot_act)) {
      int target_p = -1;
      for (int p = 0; p < num_ranks; ++p) {
        const std::size_t pu = static_cast<std::size_t>(p);
        if (comp_ract[pu] <= 0) {
          continue;
        }
        if (target_p < 0 ||
            rank_lv_act[pu] < rank_lv_act[static_cast<std::size_t>(target_p)] ||
            (rank_lv_act[pu] == rank_lv_act[static_cast<std::size_t>(target_p)] &&
             comp_ract[pu] > comp_ract[static_cast<std::size_t>(target_p)])) {
          target_p = p;
        }
      }
      if (target_p >= 0) {
        bool moved_any = false;
        for (int ci : comp) {
          auto &g = grids[static_cast<std::size_t>(ci)];
          if (g.proc != target_p) {
            if (g.proc >= 0 && g.proc < num_ranks) {
              rank_lv_act[static_cast<std::size_t>(g.proc)] -= g.act;
            }
            rank_lv_act[static_cast<std::size_t>(target_p)] += g.act;
            g.proc = target_p;
            ++snapped_grids;
            moved_any = true;
          }
        }
        if (moved_any) {
          ++snapped_islands;
        }
      }
    }
  }
  if (out_islands != nullptr) {
    *out_islands = snapped_islands;
  }
  return snapped_grids;
}

int BisectOversizedProxySubgrids(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                 int parent_level, int static_flush_min_level,
                                 bool need_subgrid_rebin,
                                 enzo::particles::SubgridClassifyState &classify_state,
                                 CoarseMemoryCache *mem_cache) {
  const int fine_level = parent_level + 1;
  if (NumberOfProcessors <= 1 || LevelArray == nullptr || LevelArray[fine_level] == nullptr) {
    return 0;
  }

  const LoadBalanceConfig &cfg = GlobalLoadBalanceConfig();
  const auto &topo = enzo::topo::DiscoverHardwareTopology(cfg.ranks_per_numa, cfg.nodes_per_switch,
                                                          cfg.switches_per_group, false);
  const bool gpu_on = enzo::target::gpu_active();
  if (gpu_on && !enzo::target::unified_memory_compiled() && fine_level >= 2) {
    const std::int64_t cons_thresh = GpuConsolidateCellThreshold();
    if (cons_thresh > 0) {
      std::int64_t tot_act = 0;
      for (LevelHierarchyEntry *t = LevelArray[fine_level]; t != nullptr;
           t = t->NextGridThisLevel) {
        if (t->GridData != nullptr) {
          tot_act += static_cast<std::int64_t>(t->GridData->GetActiveSize());
        }
      }
      if (tot_act < cons_thresh) {
        return 0;
      }
    }
  }
  const int min_fine_edge = std::max<int>(MinimumSubgridEdge, gpu_on ? 16 : 8);

  // Zero-MPI rank-symmetric splittability check: if no subgrid on fine_level has any axis wide
  // enough to split into two halves >= min_fine_edge, no bisection is possible regardless of
  // particle/star counts — skip AccumulateCoarseMemoryBytes, active-record scans, and MPI_Allreduce.
  bool any_splittable_grid = false;
  for (LevelHierarchyEntry *t = LevelArray[fine_level]; t != nullptr; t = t->NextGridThisLevel) {
    HierarchyEntry *he = t->GridHierarchyEntry;
    grid *g = t->GridData;
    if (he == nullptr || he->ParentGrid == nullptr || he->ParentGrid->GridData == nullptr ||
        g == nullptr) {
      continue;
    }
    const int grank = std::clamp(g->GetGridRank(), 1, MAX_DIMENSION);
    for (int d = 0; d < grank; ++d) {
      const int act = g->GetGridDimension(d) - 2 * NumberOfGhostZones;
      if (act >= 2 * min_fine_edge) {
        any_splittable_grid = true;
        break;
      }
    }
    if (any_splittable_grid) {
      break;
    }
  }
  if (!any_splittable_grid) {
    return 0;
  }

  std::vector<double> base_rank_mem;
  std::vector<double> base_node_mem;
  AccumulateCoarseMemoryBytes(LevelArray, parent_level, topo, base_rank_mem, base_node_mem,
                              mem_cache);
  const double sum_base_mem = std::accumulate(base_rank_mem.begin(), base_rank_mem.end(), 0.0);

  int total_splits = 0;
  constexpr int kMaxBisectPasses = 3;

  // Cache 64-bit global [leaf, cic, leaf_star, leaf_ap] counts across passes keyed
  // by (grid*, GetGridInstanceID()) so follow-up passes reduce only newly split halves.
  std::unordered_map<std::uint64_t, std::array<std::int64_t, 4>> known_counts;
  bool classify_dirty = false;

  for (int pass = 0; pass < kMaxBisectPasses; ++pass) {
    std::vector<LevelHierarchyEntry *> lhes;
    for (LevelHierarchyEntry *t = LevelArray[fine_level]; t != nullptr; t = t->NextGridThisLevel) {
      lhes.push_back(t);
    }
    const int n_sub = static_cast<int>(lhes.size());
    if (n_sub <= 0) {
      break;
    }

    // Step 1: Gather global 64-bit leaf, CIC, leaf-star, and leaf-AP counts only for
    // uncached (newly proposed or newly split) subgrids across all ranks.
    const int rank_ndim_bisect =
        std::clamp((MetaData != nullptr) ? MetaData->TopGridRank : 3, 1, MAX_DIMENSION);
    std::vector<FLOAT> bis_le(static_cast<std::size_t>(n_sub) * MAX_DIMENSION,
                              static_cast<FLOAT>(0));
    std::vector<FLOAT> bis_re(static_cast<std::size_t>(n_sub) * MAX_DIMENSION,
                              static_cast<FLOAT>(0));
    std::vector<int> dirty_sgs;
    dirty_sgs.reserve(static_cast<std::size_t>(n_sub));
    for (int sg = 0; sg < n_sub; ++sg) {
      grid *g = lhes[static_cast<std::size_t>(sg)]->GridData;
      int r = rank_ndim_bisect;
      int dims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT le[MAX_DIMENSION] = {};
      FLOAT re[MAX_DIMENSION] = {};
      g->ReturnGridInfo(&r, dims, le, re);
      const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
      for (int d = 0; d < rank_ndim_bisect; ++d) {
        bis_le[base + static_cast<std::size_t>(d)] = le[d];
        bis_re[base + static_cast<std::size_t>(d)] = re[d];
      }
      if (known_counts.find(g->GetGridInstanceID()) == known_counts.end()) {
        dirty_sgs.push_back(sg);
      }
    }

    // Count local active stars/APs only for dirty (uncached) subgrids.
    const int n_dirty = static_cast<int>(dirty_sgs.size());
    std::vector<std::int64_t> pass0_loc_stars;
    std::vector<std::int64_t> pass0_loc_aps;
    if (n_dirty > 0) {
      std::vector<std::int64_t> loc_stars, loc_aps;
      if (n_dirty == n_sub) {
        CountLocalActiveRecordsInBoxes(rank_ndim_bisect, bis_le, bis_re, n_sub, fine_level, nullptr,
                                       nullptr, loc_stars, loc_aps);
        if (pass == 0) {
          pass0_loc_stars = loc_stars;
          pass0_loc_aps = loc_aps;
        }
      } else {
        std::vector<FLOAT> dirty_le(static_cast<std::size_t>(n_dirty) * MAX_DIMENSION,
                                    static_cast<FLOAT>(0));
        std::vector<FLOAT> dirty_re(static_cast<std::size_t>(n_dirty) * MAX_DIMENSION,
                                    static_cast<FLOAT>(0));
        for (int di = 0; di < n_dirty; ++di) {
          const std::size_t sbase =
              static_cast<std::size_t>(dirty_sgs[static_cast<std::size_t>(di)]) * MAX_DIMENSION;
          const std::size_t dbase = static_cast<std::size_t>(di) * MAX_DIMENSION;
          for (int d = 0; d < rank_ndim_bisect; ++d) {
            dirty_le[dbase + static_cast<std::size_t>(d)] =
                bis_le[sbase + static_cast<std::size_t>(d)];
            dirty_re[dbase + static_cast<std::size_t>(d)] =
                bis_re[sbase + static_cast<std::size_t>(d)];
          }
        }
        CountLocalActiveRecordsInBoxes(rank_ndim_bisect, dirty_le, dirty_re, n_dirty, fine_level,
                                       nullptr, nullptr, loc_stars, loc_aps);
      }
      // Reduce dirty subgrid counts globally and cache by monotonic GridInstanceID.
      std::vector<std::int64_t> dirty_counts(4u * static_cast<std::size_t>(n_dirty), 0);
      const bool have_leaf =
          need_subgrid_rebin &&
          static_cast<int>(classify_state.subgrid_local_particle_counts.size()) == n_sub;
      const bool have_cic =
          have_leaf &&
          static_cast<int>(classify_state.subgrid_local_cic_particle_counts.size()) == n_sub;
      for (int di = 0; di < n_dirty; ++di) {
        const std::size_t diu = static_cast<std::size_t>(di);
        const std::size_t sgu = static_cast<std::size_t>(dirty_sgs[diu]);
        if (have_leaf) {
          dirty_counts[4u * diu] = classify_state.subgrid_local_particle_counts[sgu];
          dirty_counts[4u * diu + 1u] =
              have_cic ? classify_state.subgrid_local_cic_particle_counts[sgu] : 0;
        }
        dirty_counts[4u * diu + 2u] = loc_stars[diu];
        dirty_counts[4u * diu + 3u] = loc_aps[diu];
      }
#ifdef USE_MPI
      MPI_Allreduce(MPI_IN_PLACE, dirty_counts.data(), 4 * n_dirty, MPI_INT64_T, MPI_SUM,
                    MPI_COMM_WORLD);
#endif
      for (int di = 0; di < n_dirty; ++di) {
        const std::size_t diu = static_cast<std::size_t>(di);
        const std::uint64_t gid =
            lhes[static_cast<std::size_t>(dirty_sgs[diu])]->GridData->GetGridInstanceID();
        known_counts[gid] = {dirty_counts[4u * diu], dirty_counts[4u * diu + 1u],
                             dirty_counts[4u * diu + 2u], dirty_counts[4u * diu + 3u]};
      }
    }

    std::vector<std::int64_t> part_counts(4u * static_cast<std::size_t>(n_sub), 0);
    for (int sg = 0; sg < n_sub; ++sg) {
      const std::size_t sgu = static_cast<std::size_t>(sg);
      const auto it = known_counts.find(lhes[sgu]->GridData->GetGridInstanceID());
      if (it != known_counts.end()) {
        part_counts[4u * sgu] = it->second[0];
        part_counts[4u * sgu + 1u] = it->second[1];
        part_counts[4u * sgu + 2u] = it->second[2];
        part_counts[4u * sgu + 3u] = it->second[3];
      }
    }

    // Step 2: Aggregate warm-start stats if `fine_level` is uncalibrated, matching the Kalman
    // query used by SolveTopologyLoadBalanceLevel.
    const int eff_cm = EffectiveLoadBalanceCostModel(cfg);
    int ws_nbf = 0;
    double ws_sum_pad = 0.0;
    double ws_sum_act = 0.0;
    double ws_sum_part = 0.0;
    if (eff_cm == 1 && GetLevelCostKalman(fine_level).update_count() == 0 &&
        !GetLevelCostKalman(fine_level).warm_started()) {
      for (int sg = 0; sg < n_sub; ++sg) {
        grid *g = lhes[static_cast<std::size_t>(sg)]->GridData;
        if (ws_nbf <= 0) {
          ws_nbf = std::max<int>(0, g->ReturnNumberOfBaryonFields());
        }
        ws_sum_pad += ComputeGridPaddedCells(g);
        ws_sum_act += std::max(1.0, static_cast<double>(g->GetActiveSize()));
        ws_sum_part += static_cast<double>(
            std::max<std::int64_t>(0, part_counts[4u * static_cast<std::size_t>(sg)]));
      }
    }
    const LevelCostKalman &kalman =
        ResolveLevelKalmanForPlacement(fine_level, eff_cm, n_sub, ws_nbf, ws_sum_pad, ws_sum_act,
                                       ws_sum_part, NumberOfProcessors, gpu_on);
    const double per_part_bytes = static_cast<double>(PerParticleStoreBytes());

    std::vector<double> sg_work(static_cast<std::size_t>(n_sub), 0.0);
    std::vector<double> sg_mem(static_cast<std::size_t>(n_sub), 0.0);
    double total_work = 0.0;
    double total_fine_mem = 0.0;

    // Subtract store-backed `n_stars` from `raw_leaf` to avoid double-billing stars in both
    // `theta_part` and `theta_ap`, while retaining `raw_leaf` for particle store memory bytes.
    for (int sg = 0; sg < n_sub; ++sg) {
      grid *g = lhes[static_cast<std::size_t>(sg)]->GridData;
      const double n_cells = ComputeGridPaddedCells(g);
      const double hp_fac =
          (HPParams.enabled != 0) ? static_cast<double>(g->ComputeHPGridWorkFactor()) : 1.0;
      const std::size_t sgu = static_cast<std::size_t>(sg);
      const std::int64_t raw_leaf = std::max<std::int64_t>(0, part_counts[4u * sgu]);
      const std::int64_t n_stars = std::max<std::int64_t>(0, part_counts[4u * sgu + 2u]);
      const std::int64_t n_aps_only = std::max<std::int64_t>(0, part_counts[4u * sgu + 3u]);
      const PINT n_leaf_passive = static_cast<PINT>(std::max<std::int64_t>(0, raw_leaf - n_stars));
      const PINT n_cic = static_cast<PINT>(std::max<std::int64_t>(0, part_counts[4u * sgu + 1u]));
      const int n_ap = static_cast<int>(
          std::clamp<std::int64_t>(n_stars + n_aps_only, 0, std::numeric_limits<int>::max()));
      if (eff_cm == 1) {
        sg_work[static_cast<std::size_t>(sg)] =
            kalman.PredictGridComputeSec(1.0, n_cells * hp_fac, n_leaf_passive, n_ap, n_cic);
      } else {
        sg_work[static_cast<std::size_t>(sg)] = PredictDeterministicStructuralSec(
            n_cells * hp_fac, n_leaf_passive, n_ap, n_cic, gpu_on, cfg);
      }
      sg_mem[static_cast<std::size_t>(sg)] =
          EstimateLiveGridMeshBytes(g) + static_cast<double>(raw_leaf) * per_part_bytes;
      total_work += sg_work[static_cast<std::size_t>(sg)];
      total_fine_mem += sg_mem[static_cast<std::size_t>(sg)];
    }

    // Cap allowed work relative to `m_est` active ranks and cap memory against headroom-scaled
    // mean cumulative rank usage (clamped to usable GPU VRAM when below 95% saturation).
    const int m_est = std::max<int>(1, std::min<int>(NumberOfProcessors, std::max<int>(n_sub, 2)));
    const double max_allowed_work =
        kProxySplitMaxWorkFrac * (total_work / static_cast<double>(m_est));
    const double mean_cum_rank_mem =
        (sum_base_mem + total_fine_mem) / static_cast<double>(NumberOfProcessors);
    double rank_cap = cfg.rank_memory_headroom * mean_cum_rank_mem;
    for (int p = 0; p < topo.num_ranks; ++p) {
      const double vram = topo.per_rank_vram_usable_bytes[static_cast<std::size_t>(p)];
      if (vram > 0.0 && mean_cum_rank_mem < 0.95 * vram) {
        rank_cap = std::min(rank_cap, vram);
      }
    }
    const double max_allowed_mem = kProxySplitMaxMemFrac * std::max(rank_cap, 1024.0);

    struct PendingSplit {
      int sg = -1;
      int best_dim = -1;
      int ref_d = 2;
      int n_parent_cells = 0;
      int min_parent_cells = 1;
    };
    std::vector<PendingSplit> to_split;

    // Pick each oversized subgrid's longest active axis whose parent-aligned split keeps both
    // halves >= `min_fine_edge`.
    for (int sg = 0; sg < n_sub; ++sg) {
      if (sg_work[static_cast<std::size_t>(sg)] <= max_allowed_work &&
          sg_mem[static_cast<std::size_t>(sg)] <= max_allowed_mem) {
        continue;
      }
      HierarchyEntry *he = lhes[static_cast<std::size_t>(sg)]->GridHierarchyEntry;
      grid *g = lhes[static_cast<std::size_t>(sg)]->GridData;
      if (he == nullptr || he->ParentGrid == nullptr || he->ParentGrid->GridData == nullptr ||
          g == nullptr) {
        continue;
      }
      grid *pg = he->ParentGrid->GridData;
      int grank = 3;
      int gdims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT gle[MAX_DIMENSION] = {};
      FLOAT gre[MAX_DIMENSION] = {};
      g->ReturnGridInfo(&grank, gdims, gle, gre);

      int prank = 3;
      int pdims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT ple[MAX_DIMENSION] = {};
      FLOAT pre[MAX_DIMENSION] = {};
      pg->ReturnGridInfo(&prank, pdims, ple, pre);

      // Compute integer parent-to-child refinement ratio `ref_d` per axis to keep cuts aligned.
      int best_d = -1;
      int best_act = -1;
      int best_ref = 2;
      int best_npcells = 0;
      int best_min_pcells = 1;
      for (int d = 0; d < grank; ++d) {
        const int act = gdims[d] - 2 * NumberOfGhostZones;
        const int pact = std::max<int>(1, pdims[d] - 2 * NumberOfGhostZones);
        const FLOAT pcw = (pre[d] - ple[d]) / static_cast<FLOAT>(pact);
        const FLOAT ccw = (act > 0) ? ((gre[d] - gle[d]) / static_cast<FLOAT>(act)) : pcw;
        const int ref_d = (ccw > static_cast<FLOAT>(0))
                              ? std::max<int>(1, enzo::nint<int>(static_cast<double>(pcw / ccw)))
                              : std::max<int>(1, RefineBy);
        const int min_pcells = (min_fine_edge + ref_d - 1) / ref_d;
        const int npcells = act / ref_d;
        if (npcells >= 2 * min_pcells && act > best_act) {
          best_act = act;
          best_d = d;
          best_ref = ref_d;
          best_npcells = npcells;
          best_min_pcells = min_pcells;
        }
      }
      if (best_d >= 0) {
        to_split.push_back(PendingSplit{sg, best_d, best_ref, best_npcells, best_min_pcells});
      }
    }

    if (to_split.empty()) {
      if (pass == 0 && mem_cache != nullptr &&
          static_cast<int>(pass0_loc_stars.size()) == n_sub &&
          static_cast<int>(pass0_loc_aps.size()) == n_sub) {
        mem_cache->cached_active_fine_level = fine_level;
        mem_cache->cached_active_num_subgrids = n_sub;
        mem_cache->cached_local_stars = std::move(pass0_loc_stars);
        mem_cache->cached_local_aps = std::move(pass0_loc_aps);
        mem_cache->cached_global_counts = std::move(part_counts);
      }
      break;
    }

    // Step 3: Build 1D parent-cell particle histograms across all pending splits in one
    // collective so off-center particle clusters split at their exact RefineBy-aligned work median.
    std::vector<int> hist_offsets(to_split.size() + 1u, 0);
    for (std::size_t k = 0; k < to_split.size(); ++k) {
      hist_offsets[k + 1u] = hist_offsets[k] + to_split[k].n_parent_cells;
    }
    std::vector<double> hist_bins(static_cast<std::size_t>(hist_offsets.back()), 0.0);
    std::vector<int> sg_to_split(static_cast<std::size_t>(n_sub), -1);
    std::vector<int> split_sgs_with_stars;
    std::vector<int> split_sgs_with_aps;
    for (std::size_t k = 0; k < to_split.size(); ++k) {
      const int sg = to_split[k].sg;
      sg_to_split[static_cast<std::size_t>(sg)] = static_cast<int>(k);
      if (part_counts[4u * static_cast<std::size_t>(sg) + 2u] > 0) {
        split_sgs_with_stars.push_back(static_cast<int>(k));
      }
      if (part_counts[4u * static_cast<std::size_t>(sg) + 3u] > 0) {
        split_sgs_with_aps.push_back(static_cast<int>(k));
      }
    }

    // Map particle coordinate `x` along `ps.best_dim` into a clamped parent-cell histogram bin.
    auto bin_coord_into_split = [&](std::size_t k, Coord x, double weight) {
      const PendingSplit &ps = to_split[k];
      const int d = ps.best_dim;
      const std::size_t base = static_cast<std::size_t>(ps.sg) * MAX_DIMENSION;
      const FLOAT gle = bis_le[base + static_cast<std::size_t>(d)];
      const FLOAT gre = bis_re[base + static_cast<std::size_t>(d)];
      const FLOAT width = gre - gle;
      if (width <= static_cast<FLOAT>(0)) {
        return;
      }
      const double frac = static_cast<double>((x - gle) / width);
      const int bin = std::clamp(static_cast<int>(frac * static_cast<double>(ps.n_parent_cells)), 0,
                                 ps.n_parent_cells - 1);
      hist_bins[static_cast<std::size_t>(hist_offsets[k]) + static_cast<std::size_t>(bin)] +=
          weight;
    };

    // Histogram suffix particles into parent-cell bins (OpenMP-parallel when large).
    if (need_subgrid_rebin && classify_state.valid && classify_state.suffix_count > 0) {
      auto &store = enzo::particles::RankParticleStore::instance();
      store.require_on_host(classify_state.min_level, enzo::target::AccessMode::kReadOnly);
      const auto h_view = store.host_view();
      const int sub_loc_base = classify_state.level_grid_begin[fine_level];
      const int n_suf = classify_state.suffix_count;
      std::vector<int> dst_fallback;
      const int *dst_idx_ptr = nullptr;
      if (static_cast<int>(classify_state.dst_loc_idx.size()) >= n_suf) {
        dst_idx_ptr = classify_state.dst_loc_idx.data();
      } else if (classify_state.d_dst_owned != nullptr) {
        dst_fallback.resize(static_cast<std::size_t>(n_suf));
        enzo::device_pool::memcpy_d2h(dst_fallback.data(), classify_state.d_dst_owned,
                                      static_cast<std::size_t>(n_suf) * sizeof(int),
                                      classify_state.min_level,
                                      enzo::target::FieldGroupIndex::kParticles);
        dst_idx_ptr = dst_fallback.data();
      }
      const int n_hbins = static_cast<int>(hist_bins.size());
      const int max_t = enzo_omp::max_threads();
      if (dst_idx_ptr != nullptr && max_t > 1 && n_suf >= 16384 && n_hbins > 0 &&
          n_hbins <= 65536) {
        enzo::ScratchScope hist_scratch;
        double *thr_hists = hist_scratch.alloc_zeroed<double>(static_cast<std::size_t>(max_t) *
                                                              static_cast<std::size_t>(n_hbins));
#ifdef _OPENMP
#pragma omp parallel num_threads(max_t)
#endif
        {
          int tid = 0;
#ifdef _OPENMP
          tid = omp_get_thread_num();
#endif
          double *my_hist =
              thr_hists + static_cast<std::size_t>(tid) * static_cast<std::size_t>(n_hbins);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          // Map each suffix particle inside a pending split box into its thread-local bin.
          for (int rel = 0; rel < n_suf; ++rel) {
            const int sg = dst_idx_ptr[rel] - sub_loc_base;
            if (sg < 0 || sg >= n_sub) {
              continue;
            }
            const int ki = sg_to_split[static_cast<std::size_t>(sg)];
            if (ki < 0) {
              continue;
            }
            const std::size_t k = static_cast<std::size_t>(ki);
            const PendingSplit &ps = to_split[k];
            const int d = ps.best_dim;
            const std::size_t base = static_cast<std::size_t>(ps.sg) * MAX_DIMENSION;
            const FLOAT gle = bis_le[base + static_cast<std::size_t>(d)];
            const FLOAT gre = bis_re[base + static_cast<std::size_t>(d)];
            const FLOAT width = gre - gle;
            if (width <= static_cast<FLOAT>(0)) {
              continue;
            }
            const Coord x = h_view.pos[d][classify_state.suffix_begin + rel];
            const double frac = static_cast<double>((x - gle) / width);
            const int bin =
                std::clamp(static_cast<int>(frac * static_cast<double>(ps.n_parent_cells)), 0,
                           ps.n_parent_cells - 1);
            my_hist[static_cast<std::size_t>(hist_offsets[k]) + static_cast<std::size_t>(bin)] +=
                cfg.particle_weight;
          }
        }
        // Deterministically reduce thread-local double histograms in ascending tid order.
        for (int t = 0; t < max_t; ++t) {
          const double *my_hist =
              thr_hists + static_cast<std::size_t>(t) * static_cast<std::size_t>(n_hbins);
          for (int b = 0; b < n_hbins; ++b) {
            hist_bins[static_cast<std::size_t>(b)] += my_hist[b];
          }
        }
      } else if (dst_idx_ptr != nullptr) {
        for (int rel = 0; rel < n_suf; ++rel) {
          const int sg = dst_idx_ptr[rel] - sub_loc_base;
          if (sg < 0 || sg >= n_sub) {
            continue;
          }
          const int ki = sg_to_split[static_cast<std::size_t>(sg)];
          if (ki < 0) {
            continue;
          }
          const std::size_t k = static_cast<std::size_t>(ki);
          const int slot = classify_state.suffix_begin + rel;
          const Coord x = h_view.pos[to_split[k].best_dim][slot];
          bin_coord_into_split(k, x, cfg.particle_weight);
        }
      }
    }

    // Add extra active-star weight (`active_particle_weight - particle_weight`) for store-backed
    // RankStarTable stars and full `active_particle_weight` for non-store ActiveParticles on
    // `fine_level` so dense active-source clusters bisect at their true work median!
    const bool is_finest_lvl = (fine_level >= MaximumRefinementLevel);
    const double extra_star_w = std::max(0.0, cfg.active_particle_weight - cfg.particle_weight);
    if (extra_star_w > 0.0 && !split_sgs_with_stars.empty()) {
      const auto &store = enzo::particles::RankParticleStore::instance();
      for (const auto &rec : enzo::particles::RankStarTable::instance().records()) {
        int pre_lvl = rec.level;
        const int snap_lvl = store.pre_rebuild_level_for_id(rec.id);
        if (snap_lvl >= 0) {
          pre_lvl = snap_lvl;
        }
        if (!is_finest_lvl && pre_lvl > fine_level) {
          continue;
        }
        for (int ki : split_sgs_with_stars) {
          const std::size_t k = static_cast<std::size_t>(ki);
          const std::size_t base = static_cast<std::size_t>(to_split[k].sg) * MAX_DIMENSION;
          bool in_box = true;
          for (int d = 0; d < rank_ndim_bisect; ++d) {
            if (rec.pos[d] < bis_le[base + static_cast<std::size_t>(d)] ||
                rec.pos[d] >= bis_re[base + static_cast<std::size_t>(d)]) {
              in_box = false;
              break;
            }
          }
          if (in_box) {
            bin_coord_into_split(k, rec.pos[to_split[k].best_dim], extra_star_w);
            break;
          }
        }
      }
    }
    // Add full `active_particle_weight` for non-store ActiveParticles filtered to pre-rebuild
    // leaf level <= `fine_level`.
    if (EnabledActiveParticlesCount > 0 && cfg.active_particle_weight > 0.0 &&
        !split_sgs_with_aps.empty()) {
      const auto &ap_tbl = enzo::particles::RankActiveParticleTable::instance();
      for (int t = 0; t < EnabledActiveParticlesCount && t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
        for (ActiveParticleType *ap : ap_tbl.entries(t)) {
          if (ap == nullptr) {
            continue;
          }
          const int snap_lvl = ap_tbl.pre_rebuild_level_for_id(ap->ReturnID());
          const int pre_lvl = (snap_lvl >= 0) ? snap_lvl : ap->ReturnLevel();
          if (!is_finest_lvl && pre_lvl > fine_level) {
            continue;
          }
          const FLOAT *p = ap->ReturnPosition();
          if (p == nullptr) {
            continue;
          }
          for (int ki : split_sgs_with_aps) {
            const std::size_t k = static_cast<std::size_t>(ki);
            const std::size_t base = static_cast<std::size_t>(to_split[k].sg) * MAX_DIMENSION;
            bool in_box = true;
            for (int d = 0; d < rank_ndim_bisect; ++d) {
              if (p[d] < bis_le[base + static_cast<std::size_t>(d)] ||
                  p[d] >= bis_re[base + static_cast<std::size_t>(d)]) {
                in_box = false;
                break;
              }
            }
            if (in_box) {
              bin_coord_into_split(k, p[to_split[k].best_dim], cfg.active_particle_weight);
              break;
            }
          }
        }
      }
    }
    // Sum 1D work histograms across MPI ranks so every rank chooses identical cut planes.
#ifdef USE_MPI
    if (!hist_bins.empty()) {
      MPI_Allreduce(MPI_IN_PLACE, hist_bins.data(), static_cast<int>(hist_bins.size()), MPI_DOUBLE,
                    MPI_SUM, MPI_COMM_WORLD);
    }
#endif

    // Step 4: Bisect each pending proxy at the work-median parent-cell boundary (`slice_cells`
    // mesh cost plus histogram particle weight) constrained to honor `min_parent_cells`.
    for (std::size_t k = 0; k < to_split.size(); ++k) {
      const PendingSplit &ps = to_split[k];
      LevelHierarchyEntry *lhe_a = lhes[static_cast<std::size_t>(ps.sg)];
      HierarchyEntry *he_a = lhe_a->GridHierarchyEntry;
      grid *old_g = lhe_a->GridData;
      grid *pg = he_a->ParentGrid->GridData;

      int grank = 3;
      int gdims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT gle[MAX_DIMENSION] = {};
      FLOAT gre[MAX_DIMENSION] = {};
      old_g->ReturnGridInfo(&grank, gdims, gle, gre);

      double slice_cells = static_cast<double>(ps.ref_d);
      for (int d = 0; d < grank; ++d) {
        if (d != ps.best_dim) {
          slice_cells *= static_cast<double>(std::max<int>(1, gdims[d] - 2 * NumberOfGhostZones));
        }
      }

      const std::size_t h_base = static_cast<std::size_t>(hist_offsets[k]);
      double tot_w = 0.0;
      for (int b = 0; b < ps.n_parent_cells; ++b) {
        tot_w += slice_cells + hist_bins[h_base + static_cast<std::size_t>(b)];
      }

      int best_cut = ps.n_parent_cells / 2;
      double best_diff = std::numeric_limits<double>::infinity();
      double cum_w = 0.0;
      for (int b = 0; b < ps.n_parent_cells - 1; ++b) {
        cum_w += slice_cells + hist_bins[h_base + static_cast<std::size_t>(b)];
        const int left_pcells = b + 1;
        if (left_pcells < ps.min_parent_cells ||
            left_pcells > ps.n_parent_cells - ps.min_parent_cells) {
          continue;
        }
        const double diff = std::abs(cum_w - 0.5 * tot_w);
        if (diff < best_diff) {
          best_diff = diff;
          best_cut = left_pcells;
        }
      }

      // Snap `mid_coord` to the parent grid's exact cell left edge to avoid round-off seams.
      const int d = ps.best_dim;
      const int act_total = gdims[d] - 2 * NumberOfGhostZones;
      const int left_fine = best_cut * ps.ref_d;
      const int right_fine = act_total - left_fine;

      int pdims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT ple[MAX_DIMENSION] = {};
      FLOAT pre[MAX_DIMENSION] = {};
      int prank = grank;
      pg->ReturnGridInfo(&prank, pdims, ple, pre);
      const int pact = std::max<int>(1, pdims[d] - 2 * NumberOfGhostZones);
      const FLOAT pcw = (pre[d] - ple[d]) / static_cast<FLOAT>(pact);
      FLOAT mid_coord = gle[d] + pcw * static_cast<FLOAT>(best_cut);
      if (pcw > static_cast<FLOAT>(0) && pg->GetCellWidthSafe(d) > static_cast<FLOAT>(0)) {
        const int p_off = enzo::nint<int>(static_cast<double>((gle[d] - ple[d]) / pcw));
        const int p_idx = pg->GetGridStartIndex(d) + p_off + best_cut;
        if (p_idx >= 0 && p_idx < pdims[d]) {
          mid_coord = pg->GetCellLeftEdge(d, p_idx);
        }
      }

      int dims_a[MAX_DIMENSION] = {gdims[0], gdims[1], gdims[2]};
      int dims_b[MAX_DIMENSION] = {gdims[0], gdims[1], gdims[2]};
      FLOAT le_a[MAX_DIMENSION] = {gle[0], gle[1], gle[2]};
      FLOAT re_a[MAX_DIMENSION] = {gre[0], gre[1], gre[2]};
      FLOAT le_b[MAX_DIMENSION] = {gle[0], gle[1], gle[2]};
      FLOAT re_b[MAX_DIMENSION] = {gre[0], gre[1], gre[2]};

      dims_a[d] = left_fine + 2 * NumberOfGhostZones;
      re_a[d] = mid_coord;
      dims_b[d] = right_fine + 2 * NumberOfGhostZones;
      le_b[d] = mid_coord;

      // Preserve original owner, reconstruction order, and ghost widths on both child proxies.
      const int proc_owner = old_g->ReturnProcessorNumber();
      const int rec_ord = old_g->GetLocalReconstructionOrder();
      const int act_gz = old_g->GetActiveGhostZones();
      const int eff_gz = old_g->GetEffectiveGhostZones();

      auto make_proxy_grid = [&](int new_dims[MAX_DIMENSION], FLOAT new_le[MAX_DIMENSION],
                                 FLOAT new_re[MAX_DIMENSION]) -> grid * {
        grid *ng = new grid;
        ng->InheritProperties(pg);
        ng->SetLocalReconstructionOrder(rec_ord);
        ng->SetActiveGhostZones(act_gz);
        ng->SetEffectiveGhostZones(eff_gz);
        ng->PrepareGrid(grank, new_dims, new_le, new_re, 0);
        ng->SetProcessorNumber(proc_owner);
        ng->SetLevel(fine_level);
        return ng;
      };

      // Replace `old_g` with `grid_a` in place and splice `grid_b` immediately after it in both
      // `HierarchyEntry` and `LevelHierarchyEntry` lists.
      known_counts.erase(old_g->GetGridInstanceID());
      grid *grid_a = make_proxy_grid(dims_a, le_a, re_a);
      grid *grid_b = make_proxy_grid(dims_b, le_b, re_b);
      delete old_g;

      he_a->GridData = grid_a;
      lhe_a->GridData = grid_a;

      HierarchyEntry *he_b = new HierarchyEntry;
      he_b->NextGridNextLevel = nullptr;
      he_b->NextGridThisLevel = he_a->NextGridThisLevel;
      he_b->ParentGrid = he_a->ParentGrid;
      he_b->GridData = grid_b;
      he_a->NextGridThisLevel = he_b;

      LevelHierarchyEntry *lhe_b = new LevelHierarchyEntry;
      lhe_b->GridData = grid_b;
      lhe_b->GridHierarchyEntry = he_b;
      lhe_b->NextGridThisLevel = lhe_a->NextGridThisLevel;
      lhe_a->NextGridThisLevel = lhe_b;

      ++total_splits;
    }

    classify_dirty = true;
    // Re-classify particles against the updated proxy list only when another pass follows.
    if (pass + 1 < kMaxBisectPasses && need_subgrid_rebin) {
      if (enzo::particles::ClassifySubgridParticles(LevelArray, MetaData, parent_level,
                                                    classify_state, -1,
                                                    static_flush_min_level) == FAIL) {
        ENZO_FAIL("BisectOversizedProxySubgrids: error re-running ClassifySubgridParticles.\n");
      }
      classify_dirty = false;
    }
  }
  if (classify_dirty && need_subgrid_rebin) {
    if (enzo::particles::ClassifySubgridParticles(LevelArray, MetaData, parent_level,
                                                  classify_state, -1,
                                                  static_flush_min_level) == FAIL) {
      ENZO_FAIL("BisectOversizedProxySubgrids: error re-running ClassifySubgridParticles.\n");
    }
  }

  return total_splits;
}

// Solves topology-aware LoadBalancing = 5 placement for newly proposed subgrids on
// `fine_level = parent_level + 1` and optionally applies processor pre-placement.
//
// Models each subgrid via either the Scale-1 centered `LevelCostKalman` filter (`eff_cm == 1`) or
// the deterministic structural model (`eff_cm == 0`), pairing predicted compute seconds and
// inherited stiffness (`eta`, `var`) with memory footprints, parent/root-subtree/old-owner
// anchors, and CSR sibling ghost-overlap edge weights derived from `chaining_mesh`.
// `ComputeTopologyAwareAssignment` balances critical-path work and memory across hardware tiers
// (rank, NUMA, node) without cross-level straggler debt on synchronous AMR rebuilds.
//
// Algorithm steps:
//   Step 1: Symmetrically update `LevelCostKalman` via `MPI_Allgather` of `RankPhaseSample`
//           (plus optional `lb5diag` trace and `TierCommModel` sync) and tally coarse memory.
//   Step 2: Collect local leaf/CIC particle counts, active star/AP counts, and `OldFineLevel`
//           overlap/stiffness moments, then reduce to ROOT_PROCESSOR.
//   Step 3: On ROOT_PROCESSOR, extract the global CSR sibling graph, populate `GridBalanceItem`
//           entries, solve placement, emit optional diagnostics, and update `StragglerDebtTracker`.
//   Step 4: Two-tier `MPI_Bcast` `{proc, eta, var}` to all ranks, commit stiffness (and owner
//           ranks when `apply_pre_placement`), and invalidate stale MPI neighborhood plans.
//
// Preconditions: collective across MPI_COMM_WORLD; `LevelArray[0..parent_level]` and
// `chaining_mesh` must reflect the current hierarchy. Writes `out_proc` (length `num_subgrids`)
// and sets `out_any_grid_moved`. Returns SUCCESS.
int SolveTopologyLoadBalanceLevel(LevelHierarchyEntry *LevelArray[],
                                  LevelHierarchyEntry *OldFineLevel, const TopGridData *MetaData,
                                  HierarchyEntry *const SubgridHierarchyPointer[], int num_subgrids,
                                  int parent_level, ChainingMeshStructure &chaining_mesh,
                                  const enzo::particles::SubgridClassifyState &classify_state,
                                  bool apply_pre_placement, std::vector<int> &out_proc,
                                  bool &out_any_grid_moved, CoarseMemoryCache *mem_cache,
                                  LevelHierarchyEntry *OldChildLevel) {
  const int fine_level = parent_level + 1;
  out_any_grid_moved = false;
  out_proc.resize(static_cast<std::size_t>(std::max<int>(0, num_subgrids)));
  for (int sg = 0; sg < num_subgrids; ++sg) {
    out_proc[static_cast<std::size_t>(sg)] =
        SubgridHierarchyPointer[sg]->GridData->ReturnProcessorNumber();
  }
  if (NumberOfProcessors <= 1 || num_subgrids <= 0) {
    return SUCCESS;
  }

  const LoadBalanceConfig &cfg = GlobalLoadBalanceConfig();
  const int eff_cm = EffectiveLoadBalanceCostModel(cfg);
  const auto &topo = enzo::topo::DiscoverHardwareTopology(cfg.ranks_per_numa, cfg.nodes_per_switch,
                                                          cfg.switches_per_group, false);
  const bool gpu_on = enzo::target::gpu_active();
  const int rank_ndim = std::clamp(MetaData->TopGridRank, 1, MAX_DIMENSION);

  // Fast single-owner GPU consolidation for small deep AMR levels (< 262,144 active cells by
  // default): avoids cross-GPU barriers, unlocks Host-Free W-cycles and single-owner particle
  // rebin fast paths, and skips O(all_coarse_grids) memory walks and MPI collectives because
  // parent processor numbers and active-cell counts are globally identical across ranks.
  if (gpu_on && !enzo::target::unified_memory_compiled() && fine_level >= 2) {
    const std::int64_t cons_thresh = GpuConsolidateCellThreshold();
    if (cons_thresh > 0) {
      std::int64_t total_active_cells = 0;
      double est_lvl_mem = 0.0;
      for (int sg = 0; sg < num_subgrids; ++sg) {
        grid *g = SubgridHierarchyPointer[sg]->GridData;
        total_active_cells += static_cast<std::int64_t>(g->GetActiveSize());
        est_lvl_mem += EstimateLiveGridMeshBytes(g);
      }
      double min_vram = std::numeric_limits<double>::infinity();
      for (int p = 0; p < topo.num_ranks; ++p) {
        const double vp = topo.per_rank_vram_usable_bytes[static_cast<std::size_t>(p)];
        if (vp > 0.0 && vp < min_vram) {
          min_vram = vp;
        }
      }
      if (total_active_cells < cons_thresh &&
          (!std::isfinite(min_vram) || est_lvl_mem <= 0.10 * min_vram)) {
        if (eff_cm == 1) {
          (void)ConsumeLocalRankPhaseSample(fine_level);
        }
        const bool force_single_owner =
            enzo::mpi::env_flag_enabled("ENZO_LB5_GPU_SINGLE_OWNER_DEEP", true);
        int single_owner = 0;
        if (force_single_owner) {
          std::vector<std::int64_t> par_w(static_cast<std::size_t>(NumberOfProcessors), 0);
          std::vector<std::int64_t> cur_w(static_cast<std::size_t>(NumberOfProcessors), 0);
          for (int sg = 0; sg < num_subgrids; ++sg) {
            grid *g = SubgridHierarchyPointer[sg]->GridData;
            const std::int64_t w = static_cast<std::int64_t>(g->GetActiveSize());
            const int cp = g->ReturnProcessorNumber();
            if (cp >= 0 && cp < NumberOfProcessors) {
              cur_w[static_cast<std::size_t>(cp)] += w;
            }
            if (SubgridHierarchyPointer[sg]->ParentGrid != nullptr &&
                SubgridHierarchyPointer[sg]->ParentGrid->GridData != nullptr) {
              const int pp =
                  SubgridHierarchyPointer[sg]->ParentGrid->GridData->ReturnProcessorNumber();
              if (pp >= 0 && pp < NumberOfProcessors) {
                par_w[static_cast<std::size_t>(pp)] += w;
              }
            }
          }
          for (int p = 1; p < NumberOfProcessors; ++p) {
            const std::size_t pu = static_cast<std::size_t>(p);
            const std::size_t ou = static_cast<std::size_t>(single_owner);
            if (par_w[pu] > par_w[ou] || (par_w[pu] == par_w[ou] && cur_w[pu] > cur_w[ou])) {
              single_owner = p;
            }
          }
        }
        bool any_moved = false;
        int moved_cnt = 0;
        int same_par = 0;
        std::vector<std::uint8_t> used_rank(static_cast<std::size_t>(NumberOfProcessors), 0);
        for (int sg = 0; sg < num_subgrids; ++sg) {
          grid *g = SubgridHierarchyPointer[sg]->GridData;
          int owner = g->ReturnProcessorNumber();
          if (force_single_owner) {
            owner = single_owner;
          } else if (SubgridHierarchyPointer[sg]->ParentGrid != nullptr &&
                     SubgridHierarchyPointer[sg]->ParentGrid->GridData != nullptr) {
            const int pp =
                SubgridHierarchyPointer[sg]->ParentGrid->GridData->ReturnProcessorNumber();
            if (pp >= 0 && pp < NumberOfProcessors) {
              owner = pp;
            }
          }
          out_proc[static_cast<std::size_t>(sg)] = owner;
          if (owner >= 0 && owner < NumberOfProcessors) {
            used_rank[static_cast<std::size_t>(owner)] = 1;
          }
          if (SubgridHierarchyPointer[sg]->ParentGrid != nullptr &&
              SubgridHierarchyPointer[sg]->ParentGrid->GridData != nullptr &&
              SubgridHierarchyPointer[sg]->ParentGrid->GridData->ReturnProcessorNumber() == owner) {
            ++same_par;
          }
          if (g->ReturnProcessorNumber() != owner) {
            any_moved = true;
            ++moved_cnt;
          }
          if (apply_pre_placement) {
            g->SetProcessorNumber(owner);
          }
        }
        out_any_grid_moved = any_moved;
        if (apply_pre_placement && any_moved) {
          enzo::mpi::invalidate_level_neighborhood_plans(fine_level);
        }
        if (cfg.verbosity >= 1 && MyProcessorNumber == ROOT_PROCESSOR) {
          int n_used = 0;
          for (std::uint8_t u : used_rank) {
            n_used += (u != 0) ? 1 : 0;
          }
          const double par_pct =
              100.0 * static_cast<double>(same_par) / static_cast<double>(std::max(1, num_subgrids));
          enzo::print(
              "LoadBalanceTopologySFC[L{}]: grids={}, M_active={}/{}, moved={}, "
              "parent_coloc={:.1f}% rank, pre_place={}, solve=0.00ms [gpu-{}]\n",
              fine_level, num_subgrids, n_used, topo.num_ranks, moved_cnt, par_pct,
              apply_pre_placement ? 1 : 0,
              force_single_owner ? "consolidated" : "parent-fast");
        }
        return SUCCESS;
      }
    }
  }

  // Step 1: Update Scale-1 centered LevelCostKalman symmetrically across all ranks, fusing the
  // GPU staging-rate median sync and coarse-memory byte exchange into one MPI_Allgather so
  // SolveTopologyLoadBalanceLevel executes a single collective instead of three back-to-back.
  std::vector<double> base_rank_mem;
  std::vector<double> base_node_mem;
  bool have_coarse_mem = false;
  if (eff_cm == 1) {
    struct FusedRankLBHeader {
      RankPhaseSample sample{};
      double staging_gamma = 0.0;
      double coarse_mem_bytes = 0.0;
    };
    FusedRankLBHeader local_hdr{};
    local_hdr.sample = ConsumeLocalRankPhaseSample(fine_level);
    local_hdr.staging_gamma = gpu_on ? enzo::topo::GetLocalStagingGammaSecPerByte() : 0.0;
    const bool need_mem_gather =
        !(mem_cache != nullptr && mem_cache->last_parent_level == parent_level &&
          static_cast<int>(mem_cache->rank_mem.size()) == topo.num_ranks &&
          static_cast<int>(mem_cache->node_mem.size()) == topo.num_nodes) &&
        (topo.num_ranks == NumberOfProcessors);
    if (need_mem_gather) {
      local_hdr.coarse_mem_bytes =
          ComputeLocalCoarseMemoryBytes(LevelArray, parent_level, mem_cache);
    }
    std::vector<FusedRankLBHeader> all_hdrs(static_cast<std::size_t>(NumberOfProcessors));
#ifdef USE_MPI
    {
      enzo::lb5diag::ScopedCommTimer diag_timer(
          enzo::lb5diag::COMM_MPI_ALLGATHER, fine_level,
          static_cast<std::uint64_t>(NumberOfProcessors) * sizeof(FusedRankLBHeader));
      MPI_Allgather(&local_hdr, static_cast<int>(sizeof(FusedRankLBHeader)), MPI_BYTE,
                    all_hdrs.data(), static_cast<int>(sizeof(FusedRankLBHeader)), MPI_BYTE,
                    MPI_COMM_WORLD);
    }
#else
    all_hdrs[0] = local_hdr;
#endif
    std::vector<RankPhaseSample> all_samples(static_cast<std::size_t>(NumberOfProcessors));
    std::vector<double> all_gamma(static_cast<std::size_t>(NumberOfProcessors), 0.0);
    std::vector<double> gathered_mem(static_cast<std::size_t>(NumberOfProcessors), 0.0);
    for (int p = 0; p < NumberOfProcessors; ++p) {
      const std::size_t pu = static_cast<std::size_t>(p);
      all_samples[pu] = all_hdrs[pu].sample;
      all_gamma[pu] = all_hdrs[pu].staging_gamma;
      gathered_mem[pu] = all_hdrs[pu].coarse_mem_bytes;
    }
    KalmanUpdateTrace ktrace{};
    const bool log_kalman = enzo::lb5diag::enabled() && (MyProcessorNumber == ROOT_PROCESSOR);
    GetLevelCostKalman(fine_level)
        .UpdateFromRankSamples(all_samples.data(), NumberOfProcessors, gpu_on, cfg.particle_weight,
                               cfg.active_particle_weight, log_kalman ? &ktrace : nullptr);
    // Record root-only pre-update Kalman parameters and covariances when lb5diag is enabled.
    if (log_kalman) {
      enzo::lb5diag::KalmanTraceRow krow{};
      krow.cycle = (MetaData != nullptr) ? MetaData->CycleNumber : 0;
      krow.level = fine_level;
      krow.sim_time = (SubgridHierarchyPointer[0]->GridData != nullptr)
                          ? static_cast<double>(SubgridHierarchyPointer[0]->GridData->ReturnTime())
                          : 0.0;
      krow.update_idx = enzo::lb5diag::next_kalman_update_idx(fine_level);
      krow.num_samples = ktrace.num_samples;
      krow.calibrated = enzo::topo::GlobalTierCommModel().calibrated ? 1 : 0;
      krow.cold_started = ktrace.cold_started;
      krow.n_bar = ktrace.n_bar;
      krow.tot_grids = ktrace.tot_grids;
      krow.tot_eff_cells = ktrace.tot_eff_cells;
      krow.theta_0_before = ktrace.theta_0_before;
      krow.theta_cell_before = ktrace.theta_cell_before;
      krow.theta_part_before = ktrace.theta_part_before;
      krow.theta_ap_before = ktrace.theta_ap_before;
      krow.last_mean_cells_before = ktrace.last_mean_cells_before;
      krow.p00_before = ktrace.p00_before;
      krow.p01_before = ktrace.p01_before;
      krow.p11_before = ktrace.p11_before;
      krow.p_part_before = ktrace.p_part_before;
      krow.p_ap_before = ktrace.p_ap_before;
      // Copy post-update state estimates, covariances, and Kalman innovations.
      krow.theta_0_after = ktrace.theta_0_after;
      krow.theta_cell_after = ktrace.theta_cell_after;
      krow.theta_part_after = ktrace.theta_part_after;
      krow.theta_ap_after = ktrace.theta_ap_after;
      krow.last_mean_cells_after = ktrace.last_mean_cells_after;
      krow.p00_after = ktrace.p00_after;
      krow.p01_after = ktrace.p01_after;
      krow.p11_after = ktrace.p11_after;
      krow.p_part_after = ktrace.p_part_after;
      krow.p_ap_after = ktrace.p_ap_after;
      krow.pred_mesh_sec = ktrace.pred_mesh_sec;
      krow.meas_mesh_sec = ktrace.meas_mesh_sec;
      krow.innov_mesh_sec = ktrace.innov_mesh_sec;
      krow.last_k0_mesh = ktrace.last_k0_mesh;
      krow.last_k1_mesh = ktrace.last_k1_mesh;
      krow.pred_part_sec = ktrace.pred_part_sec;
      krow.meas_part_sec = ktrace.meas_part_sec;
      krow.innov_part_sec = ktrace.innov_part_sec;
      krow.last_k_part = ktrace.last_k_part;
      krow.pred_ap_sec = ktrace.pred_ap_sec;
      krow.meas_ap_sec = ktrace.meas_ap_sec;
      krow.innov_ap_sec = ktrace.innov_ap_sec;
      krow.last_k_ap = ktrace.last_k_ap;
      krow.num_part_leaf = ktrace.num_part_leaf;
      krow.num_ap_leaf = ktrace.num_ap_leaf;
      enzo::lb5diag::record_kalman_trace(krow);
    }
    UpdateLevelGlobalStiffnessBaseline(fine_level, all_samples.data(), NumberOfProcessors);
    if (gpu_on) {
      enzo::topo::ApplyTierCommStagingRates(enzo::topo::GlobalTierCommModel(), all_gamma.data(),
                                            NumberOfProcessors);
    }
    if (need_mem_gather) {
      PopulateCoarseMemoryFromRanks(parent_level, topo, gathered_mem, base_rank_mem, base_node_mem,
                                    mem_cache);
      have_coarse_mem = true;
    }
  }

  if (!have_coarse_mem) {
    AccumulateCoarseMemoryBytes(LevelArray, parent_level, topo, base_rank_mem, base_node_mem,
                                mem_cache);
  }

  // Step 2: Build local SubgridDynamicReducePOD array combining leaf/deep-transit CIC counts from
  // ClassifySubgridParticles, live star/AP counts, and OldFineLevel overlap/stiffness moments.
  std::vector<FLOAT> sg_le(static_cast<std::size_t>(num_subgrids) * MAX_DIMENSION,
                           static_cast<FLOAT>(0));
  std::vector<FLOAT> sg_re(static_cast<std::size_t>(num_subgrids) * MAX_DIMENSION,
                           static_cast<FLOAT>(0));
  std::vector<FLOAT> sg_cw(static_cast<std::size_t>(num_subgrids) * MAX_DIMENSION,
                           static_cast<FLOAT>(1));
  std::unordered_map<const grid *, int> ptr_to_sg;
  ptr_to_sg.reserve(static_cast<std::size_t>(num_subgrids));

  for (int sg = 0; sg < num_subgrids; ++sg) {
    grid *g = SubgridHierarchyPointer[sg]->GridData;
    ptr_to_sg.emplace(g, sg);
    int r = rank_ndim;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT le[MAX_DIMENSION] = {};
    FLOAT re[MAX_DIMENSION] = {};
    g->ReturnGridInfo(&r, dims, le, re);
    const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
    for (int d = 0; d < rank_ndim; ++d) {
      sg_le[base + static_cast<std::size_t>(d)] = le[d];
      sg_re[base + static_cast<std::size_t>(d)] = re[d];
      const int act = std::max<int>(1, dims[d] - 2 * NumberOfGhostZones);
      sg_cw[base + static_cast<std::size_t>(d)] = (re[d] - le[d]) / static_cast<FLOAT>(act);
    }
  }

  // Tally local active star/AP records via `chaining_mesh` (or reuse exact counts already
  // collected on the identical proxy subgrids in `BisectOversizedProxySubgrids`).
  std::vector<std::int64_t> local_leaf_stars, local_leaf_aps;
  std::vector<std::int64_t> reused_global_counts;
  const bool have_cached_bisect =
      (mem_cache != nullptr && mem_cache->cached_active_fine_level == fine_level &&
       mem_cache->cached_active_num_subgrids == num_subgrids &&
       static_cast<int>(mem_cache->cached_local_stars.size()) == num_subgrids &&
       static_cast<int>(mem_cache->cached_local_aps.size()) == num_subgrids);
  if (have_cached_bisect) {
    local_leaf_stars = std::move(mem_cache->cached_local_stars);
    local_leaf_aps = std::move(mem_cache->cached_local_aps);
    if (static_cast<int>(mem_cache->cached_global_counts.size()) == 4 * num_subgrids) {
      reused_global_counts = std::move(mem_cache->cached_global_counts);
    }
    mem_cache->cached_active_fine_level = -1;
    mem_cache->cached_active_num_subgrids = 0;
  } else {
    CountLocalActiveRecordsInBoxes(rank_ndim, sg_le, sg_re, num_subgrids, fine_level,
                                   &chaining_mesh, &ptr_to_sg, local_leaf_stars, local_leaf_aps);
  }

  std::vector<SubgridDynamicReducePOD> local_dyn(static_cast<std::size_t>(num_subgrids));
  const bool has_leaf_counts =
      (static_cast<int>(classify_state.subgrid_local_particle_counts.size()) == num_subgrids);
  const bool has_cic_counts =
      (static_cast<int>(classify_state.subgrid_local_cic_particle_counts.size()) == num_subgrids);

  for (int sg = 0; sg < num_subgrids; ++sg) {
    SubgridDynamicReducePOD &pod = local_dyn[static_cast<std::size_t>(sg)];
    pod.leaf_particles =
        has_leaf_counts ? classify_state.subgrid_local_particle_counts[static_cast<std::size_t>(sg)]
                        : 0;
    pod.cic_particles =
        has_cic_counts
            ? classify_state.subgrid_local_cic_particle_counts[static_cast<std::size_t>(sg)]
            : 0;
    pod.leaf_stars = local_leaf_stars[static_cast<std::size_t>(sg)];
    pod.leaf_aps = local_leaf_aps[static_cast<std::size_t>(sg)];
  }

  boundary_type left_bc[MAX_DIMENSION] = {periodic, periodic, periodic};
  boundary_type right_bc[MAX_DIMENSION] = {periodic, periodic, periodic};
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    left_bc[d] = MetaData->LeftFaceBoundaryCondition[d];
    right_bc[d] = MetaData->RightFaceBoundaryCondition[d];
  }

  // Accumulate fine-cell overlap volume and inverse-variance-weighted stiffness from locally owned
  // `OldFineLevel` grids via `FastSiblingLocatorFindSiblings` (OpenMP parallel for large levels).
  std::vector<grid *> local_old_grids;
  for (LevelHierarchyEntry *old_lhe = OldFineLevel; old_lhe != nullptr;
       old_lhe = old_lhe->NextGridThisLevel) {
    grid *og = old_lhe->GridData;
    if (og != nullptr && og->ReturnProcessorNumber() == MyProcessorNumber) {
      local_old_grids.push_back(og);
    }
  }
  const int n_loc_old = static_cast<int>(local_old_grids.size());
  if (n_loc_old > 0) {
    struct OldOverlapHit {
      int sg;
      double ovlp;
      double ovlp_eta;
      double ovlp_inv_var;
    };
    const int nthr_old =
        (n_loc_old >= 8 && enzo_omp::max_threads() > 1) ? enzo_omp::max_threads() : 1;
    if (nthr_old == 1) {
      // Serial path for small old-grid counts: accumulate directly into local_dyn.
      for (int oi = 0; oi < n_loc_old; ++oi) {
        grid *og = local_old_grids[static_cast<std::size_t>(oi)];
        int orank = rank_ndim;
        int odims[MAX_DIMENSION] = {1, 1, 1};
        FLOAT ole[MAX_DIMENSION] = {};
        FLOAT ore[MAX_DIMENSION] = {};
        og->ReturnGridInfo(&orank, odims, ole, ore);

        SiblingGridList sib_list{};
        og->FastSiblingLocatorFindSiblings(&chaining_mesh, &sib_list, left_bc, right_bc);
        const double eta_old = static_cast<double>(og->GetLoadBalanceStiffnessEta());
        const double inv_var_old =
            1.0 / std::max(1.0e-4, static_cast<double>(og->GetLoadBalanceStiffnessVar()));

        for (int s = 0; s < sib_list.NumberOfSiblings; ++s) {
          auto it = ptr_to_sg.find(sib_list.GridList[s]);
          if (it == ptr_to_sg.end()) {
            continue;
          }
          const int sg = it->second;
          const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
          const double ovlp = ComputeBoxOverlapFineCells(rank_ndim, ole, ore, &sg_le[base],
                                                         &sg_re[base], &sg_cw[base]);
          if (ovlp > 0.0) {
            SubgridDynamicReducePOD &pod = local_dyn[static_cast<std::size_t>(sg)];
            pod.max_rank_overlap_cells += ovlp;
            pod.best_old_proc = MyProcessorNumber;
            pod.total_old_overlap_cells += ovlp;
            pod.sum_vol_eta += ovlp * eta_old;
            pod.sum_vol_inv_var += ovlp * inv_var_old;
          }
        }
        delete[] sib_list.GridList;
      }
    } else {
      // Parallel OpenMP overlap collection into per-old-grid hit lists, merged deterministically.
      std::vector<std::vector<OldOverlapHit>> per_old_hits(static_cast<std::size_t>(n_loc_old));
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthr_old) schedule(dynamic, 4)
#endif
      for (int oi = 0; oi < n_loc_old; ++oi) {
        grid *og = local_old_grids[static_cast<std::size_t>(oi)];
        int orank = rank_ndim;
        int odims[MAX_DIMENSION] = {1, 1, 1};
        FLOAT ole[MAX_DIMENSION] = {};
        FLOAT ore[MAX_DIMENSION] = {};
        og->ReturnGridInfo(&orank, odims, ole, ore);

        SiblingGridList sib_list{};
        og->FastSiblingLocatorFindSiblings(&chaining_mesh, &sib_list, left_bc, right_bc);
        const double eta_old = static_cast<double>(og->GetLoadBalanceStiffnessEta());
        const double inv_var_old =
            1.0 / std::max(1.0e-4, static_cast<double>(og->GetLoadBalanceStiffnessVar()));
        auto &hits = per_old_hits[static_cast<std::size_t>(oi)];
        hits.reserve(static_cast<std::size_t>(sib_list.NumberOfSiblings));
        for (int s = 0; s < sib_list.NumberOfSiblings; ++s) {
          auto it = ptr_to_sg.find(sib_list.GridList[s]);
          if (it == ptr_to_sg.end()) {
            continue;
          }
          const int sg = it->second;
          const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
          const double ovlp = ComputeBoxOverlapFineCells(rank_ndim, ole, ore, &sg_le[base],
                                                         &sg_re[base], &sg_cw[base]);
          if (ovlp > 0.0) {
            hits.push_back({sg, ovlp, ovlp * eta_old, ovlp * inv_var_old});
          }
        }
        delete[] sib_list.GridList;
      }
      for (const auto &hits : per_old_hits) {
        for (const auto &h : hits) {
          SubgridDynamicReducePOD &pod = local_dyn[static_cast<std::size_t>(h.sg)];
          pod.max_rank_overlap_cells += h.ovlp;
          pod.best_old_proc = MyProcessorNumber;
          pod.total_old_overlap_cells += h.ovlp;
          pod.sum_vol_eta += h.ovlp_eta;
          pod.sum_vol_inv_var += h.ovlp_inv_var;
        }
      }
    }
  }

  // Reduce per-subgrid overlap volumes and stiffness moments to root (reusing Bisect's already-
  // reduced global particle/star/AP counts when available to cut MPI_Reduce payload by 57%).
  std::vector<SubgridDynamicReducePOD> root_dyn;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    root_dyn.resize(static_cast<std::size_t>(num_subgrids));
  }
  if (static_cast<int>(reused_global_counts.size()) == 4 * num_subgrids) {
    ReduceSubgridOverlapOnlyToRoot(local_dyn.data(),
                                   (MyProcessorNumber == ROOT_PROCESSOR) ? root_dyn.data() : nullptr,
                                   num_subgrids, reused_global_counts.data());
  } else {
    ReduceSubgridDynamicMetadata(local_dyn.data(),
                                 (MyProcessorNumber == ROOT_PROCESSOR) ? root_dyn.data() : nullptr,
                                 num_subgrids, /*all_ranks=*/false);
  }

  // Step 3: Authoritative ROOT_PROCESSOR graph extraction and topology-aware assignment solve.
  std::vector<BroadcastDecisionPOD> decisions(static_cast<std::size_t>(num_subgrids));
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    int max_static_level = -1;
    for (int r = 0; r < MAX_STATIC_REGIONS; ++r) {
      max_static_level = std::max(max_static_level, StaticRefineRegionLevel[r]);
    }

    const int n_hydro_stages =
        (enzo::hydro::is_rk(HydroMethod) || enzo::hydro::is_mhd_ct(HydroMethod))
            ? ((TimeStepping == 4) ? 5 : std::clamp(TimeStepping, 1, 3))
            : 1;
    const int grav_iters = SelfGravity ? std::max<int>(0, PotentialIterations) : 0;
    const int sib_msg_phases = n_hydro_stages + (SelfGravity ? (2 + grav_iters) : 0);
    const int expected_subcycles =
        std::max<int>(1, RefineBy * std::max<int>(1, RebuildHierarchyCycleSkip[fine_level]));

    // Extract CSR SiblingCommEdge graph from the single ChainingMesh (without filtering by
    // MyProcessorNumber so ROOT_PROCESSOR sees 100% of sibling seams across all parent owners).
    std::vector<SiblingCommEdge> sib_edges;
    sib_edges.reserve(static_cast<std::size_t>(num_subgrids) * 6u);
    std::vector<int> edge_begin(static_cast<std::size_t>(num_subgrids), 0);
    std::vector<int> edge_end(static_cast<std::size_t>(num_subgrids), 0);

    // Flatten per-thread OpenMP edge buffers into deterministic CSR order (O(nthr) heap allocs
    // instead of O(num_subgrids) per-subgrid vector allocations).
    if (num_subgrids >= 64) {
      const int nthr = (num_subgrids >= 128) ? std::max(1, enzo_omp::max_threads()) : 1;
      std::vector<std::vector<SiblingCommEdge>> thr_edges(static_cast<std::size_t>(nthr));
      std::vector<int> sg_owner_thr(static_cast<std::size_t>(num_subgrids), 0);
      std::vector<int> sg_thr_off(static_cast<std::size_t>(num_subgrids), 0);
      std::vector<int> sg_thr_cnt(static_cast<std::size_t>(num_subgrids), 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthr) if (nthr > 1)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        auto &local_e = thr_edges[static_cast<std::size_t>(tid)];
        local_e.reserve(static_cast<std::size_t>((num_subgrids / nthr + 16) * 6));
        std::vector<int> seen_stamp(static_cast<std::size_t>(num_subgrids), 0);
        std::vector<int> cand_neighbors;
        cand_neighbors.reserve(64);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (int sg = 0; sg < num_subgrids; ++sg) {
          grid *g_u = SubgridHierarchyPointer[sg]->GridData;
          const std::size_t base_u = static_cast<std::size_t>(sg) * MAX_DIMENSION;
          QueryChainingMeshCandidatesGlobal(rank_ndim, g_u, &sg_le[base_u], &sg_re[base_u],
                                            &sg_cw[base_u], chaining_mesh, ptr_to_sg, seen_stamp,
                                            sg + 1, cand_neighbors);
          const int nbf = std::max<int>(1, g_u->ReturnNumberOfBaryonFields());
          const int off = static_cast<int>(local_e.size());
          for (int v : cand_neighbors) {
            grid *g_v = SubgridHierarchyPointer[v]->GridData;
            const double b = ComputeSiblingGhostOverlapBytes(
                rank_ndim, g_u, g_v, chaining_mesh.BoundaryType, n_hydro_stages, nbf, grav_iters);
            if (b > 0.0) {
              local_e.push_back(SiblingCommEdge{v, b});
            }
          }
          sg_owner_thr[static_cast<std::size_t>(sg)] = tid;
          sg_thr_off[static_cast<std::size_t>(sg)] = off;
          sg_thr_cnt[static_cast<std::size_t>(sg)] = static_cast<int>(local_e.size()) - off;
        }
      }
      std::size_t tot_edges = 0;
      for (const auto &te : thr_edges) {
        tot_edges += te.size();
      }
      sib_edges.reserve(tot_edges);
      for (int sg = 0; sg < num_subgrids; ++sg) {
        edge_begin[static_cast<std::size_t>(sg)] = static_cast<int>(sib_edges.size());
        const int cnt = sg_thr_cnt[static_cast<std::size_t>(sg)];
        if (cnt > 0) {
          const auto &te = thr_edges[static_cast<std::size_t>(sg_owner_thr[static_cast<std::size_t>(sg)])];
          const int off = sg_thr_off[static_cast<std::size_t>(sg)];
          sib_edges.insert(sib_edges.end(), te.begin() + off, te.begin() + off + cnt);
        }
        edge_end[static_cast<std::size_t>(sg)] = static_cast<int>(sib_edges.size());
      }
    } else {
      // Serial CSR sibling-edge extraction for small subgrid counts (< 64).
      std::vector<int> seen_stamp(static_cast<std::size_t>(num_subgrids), 0);
      std::vector<int> cand_neighbors;
      cand_neighbors.reserve(64);
      for (int sg = 0; sg < num_subgrids; ++sg) {
        grid *g_u = SubgridHierarchyPointer[sg]->GridData;
        edge_begin[static_cast<std::size_t>(sg)] = static_cast<int>(sib_edges.size());
        const std::size_t base_u = static_cast<std::size_t>(sg) * MAX_DIMENSION;
        QueryChainingMeshCandidatesGlobal(rank_ndim, g_u, &sg_le[base_u], &sg_re[base_u],
                                          &sg_cw[base_u], chaining_mesh, ptr_to_sg, seen_stamp,
                                          sg + 1, cand_neighbors);
        const int nbf = std::max<int>(1, g_u->ReturnNumberOfBaryonFields());
        for (int v : cand_neighbors) {
          grid *g_v = SubgridHierarchyPointer[v]->GridData;
          const double b = ComputeSiblingGhostOverlapBytes(
              rank_ndim, g_u, g_v, chaining_mesh.BoundaryType, n_hydro_stages, nbf, grav_iters);
          if (b > 0.0) {
            sib_edges.push_back(SiblingCommEdge{v, b});
          }
        }
        edge_end[static_cast<std::size_t>(sg)] = static_cast<int>(sib_edges.size());
      }
    }

    // Aggregate warm-start stats from globally reduced `root_dyn` leaf counts if uncalibrated.
    int ws_nbf = 0;
    double ws_sum_pad = 0.0;
    double ws_sum_act = 0.0;
    double ws_sum_part = 0.0;
    if (eff_cm == 1 && GetLevelCostKalman(fine_level).update_count() == 0 &&
        !GetLevelCostKalman(fine_level).warm_started()) {
      for (int sg = 0; sg < num_subgrids; ++sg) {
        grid *g = SubgridHierarchyPointer[sg]->GridData;
        if (ws_nbf <= 0) {
          ws_nbf = std::max<int>(0, g->ReturnNumberOfBaryonFields());
        }
        ws_sum_pad += ComputeGridPaddedCells(g);
        ws_sum_act += std::max(1.0, static_cast<double>(g->GetActiveSize()));
        ws_sum_part += static_cast<double>(
            std::max<std::int64_t>(0, root_dyn[static_cast<std::size_t>(sg)].leaf_particles));
      }
    }
    const LevelCostKalman &kalman =
        ResolveLevelKalmanForPlacement(fine_level, eff_cm, num_subgrids, ws_nbf, ws_sum_pad,
                                       ws_sum_act, ws_sum_part, NumberOfProcessors, gpu_on);
    const double per_part_bytes = static_cast<double>(PerParticleStoreBytes());
    std::vector<GridBalanceItem> items(static_cast<std::size_t>(num_subgrids));

    // Populate each `GridBalanceItem` with inherited stiffness (parent fallback) and 63-bit
    // Hilbert curve key computed from the subgrid's bounding-box center.
    for (int sg = 0; sg < num_subgrids; ++sg) {
      HierarchyEntry *he = SubgridHierarchyPointer[sg];
      grid *g = he->GridData;
      grid *pg = (he->ParentGrid != nullptr) ? he->ParentGrid->GridData : nullptr;
      const SubgridDynamicReducePOD &dyn = root_dyn[static_cast<std::size_t>(sg)];

      float eta_inh = kDefaultStiffnessEta;
      float var_inh = kDefaultStiffnessVar;
      if (eff_cm == 1) {
        const float p_eta =
            (pg != nullptr) ? pg->GetLoadBalanceStiffnessEta() : kDefaultStiffnessEta;
        const float p_var =
            (pg != nullptr) ? pg->GetLoadBalanceStiffnessVar() : kDefaultStiffnessVar;
        ComputeInheritedStiffness(dyn.total_old_overlap_cells, dyn.sum_vol_eta, dyn.sum_vol_inv_var,
                                  p_eta, p_var, eta_inh, var_inh, gpu_on);
      }
      decisions[static_cast<std::size_t>(sg)].eta = eta_inh;
      decisions[static_cast<std::size_t>(sg)].var = var_inh;

      const std::size_t base = static_cast<std::size_t>(sg) * MAX_DIMENSION;
      FLOAT center[MAX_DIMENSION] = {};
      for (int d = 0; d < rank_ndim; ++d) {
        center[d] = static_cast<FLOAT>(0.5) * (sg_le[base + static_cast<std::size_t>(d)] +
                                               sg_re[base + static_cast<std::size_t>(d)]);
      }

      // Compute active, padded, and effective-ghost face halo cell counts for comm/work models.
      int r = rank_ndim;
      int dims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT le[MAX_DIMENSION] = {};
      FLOAT re[MAX_DIMENSION] = {};
      g->ReturnGridInfo(&r, dims, le, re);
      const int nbf = std::max<int>(1, g->ReturnNumberOfBaryonFields());
      const int ng_eff = std::max<int>(1, g->GetEffectiveGhostZones());

      double active_cells = 1.0;
      double padded_cells = 1.0;
      double face_ghost_cells = 0.0;
      int act_d[MAX_DIMENSION] = {1, 1, 1};
      for (int d = 0; d < rank_ndim; ++d) {
        act_d[d] = std::max<int>(1, dims[d] - 2 * NumberOfGhostZones);
        active_cells *= static_cast<double>(act_d[d]);
        padded_cells *= static_cast<double>(std::max<int>(1, dims[d]));
      }
      for (int d = 0; d < rank_ndim; ++d) {
        double face_area = 1.0;
        for (int od = 0; od < rank_ndim; ++od) {
          if (od != d) {
            face_area *= static_cast<double>(act_d[od] + 2 * ng_eff);
          }
        }
        face_ghost_cells += 2.0 * static_cast<double>(ng_eff) * face_area;
      }

      const double hp_fac =
          (HPParams.enabled != 0) ? static_cast<double>(g->ComputeHPGridWorkFactor()) : 1.0;
      const double eff_cells = padded_cells * hp_fac;
      const std::int64_t raw_leaf = std::max<std::int64_t>(0, dyn.leaf_particles);
      const std::int64_t n_stars = std::max<std::int64_t>(0, dyn.leaf_stars);
      const std::int64_t n_aps_only = std::max<std::int64_t>(0, dyn.leaf_aps);
      // Subtract ONLY store-backed active stars from `raw_leaf` for compute prediction so active
      // stars are not double-billed in both `theta_part` and `theta_ap`, while keeping full
      // `raw_leaf` for RankParticleStore memory and root CIC particle mass deposition bytes.
      const PINT n_leaf_passive = static_cast<PINT>(std::max<std::int64_t>(0, raw_leaf - n_stars));
      const PINT n_leaf_store = static_cast<PINT>(raw_leaf);
      const PINT n_cic = static_cast<PINT>(std::max<std::int64_t>(0, dyn.cic_particles));
      const int n_ap = static_cast<int>(
          std::clamp<std::int64_t>(n_stars + n_aps_only, 0, std::numeric_limits<int>::max()));

      GridBalanceItem &it = items[static_cast<std::size_t>(sg)];
      it.hkey = HilbertKey3D_U64(center, rank_ndim);
      if (eff_cm == 1) {
        it.work_sec = kalman.PredictGridComputeSec(static_cast<double>(eta_inh), eff_cells,
                                                   n_leaf_passive, n_ap, n_cic);
      } else {
        it.work_sec =
            PredictDeterministicStructuralSec(eff_cells, n_leaf_passive, n_ap, n_cic, gpu_on, cfg);
      }
      it.mem_bytes =
          EstimateLiveGridMeshBytes(g) + static_cast<double>(n_leaf_store) * per_part_bytes;
      it.num_particles = n_leaf_store;
      it.current_proc = g->ReturnProcessorNumber();
      it.parent_proc = (pg != nullptr) ? pg->ReturnProcessorNumber() : -1;
      it.root_subtree_proc = FindRootSubtreeAncestorProc(he, max_static_level, fine_level);
      it.old_proc = (dyn.max_rank_overlap_cells > 0.0) ? dyn.best_old_proc : -1;

      const double inv_ref_vol =
          1.0 / std::pow(static_cast<double>(std::max<int>(1, RefineBy)), rank_ndim);
      double par_fields =
          static_cast<double>(n_hydro_stages * nbf) * face_ghost_cells +
          static_cast<double>(nbf) * active_cells * inv_ref_vol;  // prolongation + projection
      if (FluxCorrection) {
        par_fields += static_cast<double>(nbf) * 0.5 * face_ghost_cells;
      }
      if (SelfGravity) {
        par_fields += 2.0 * face_ghost_cells + active_cells * inv_ref_vol;
      }
      double rt_parent_cut_bytes = 0.0;
      int rt_parent_phases = 0;
#ifdef TRANSFER
      if (RadiativeTransfer) {
        // Cross-rank parent-child cuts force Moray ray wavefronts to pack, synchronize across
        // MPI/IPC, and relaunch on every RT subcycle; price vertical photon-surface cuts so
        // CRUX/churn-guard preserves parent-child GPU locality unless compute imbalance is large.
        static const double kRtParentCutBytesPerFaceCell = []() {
          const char *env = std::getenv("ENZO_LB5_RT_PARENT_CUT_BYTES");
          if (env != nullptr && env[0] != '\0') {
            char *endp = nullptr;
            const double v = std::strtod(env, &endp);
            if (endp != env && v >= 0.0) {
              return v;
            }
          }
          return 4096.0;
        }();
        rt_parent_cut_bytes = face_ghost_cells * kRtParentCutBytesPerFaceCell;
        rt_parent_phases = 4;
      }
#endif
      it.parent_comm_bytes =
          par_fields * static_cast<double>(sizeof(Real)) + rt_parent_cut_bytes;
      it.parent_msg_phases =
          n_hydro_stages + 1 + (FluxCorrection ? 1 : 0) + (SelfGravity ? 2 : 0) + rt_parent_phases;
      it.root_cic_bytes = SelfGravity ? (static_cast<double>(n_leaf_store + n_cic) *
                                         static_cast<double>(3u * sizeof(FLOAT) + sizeof(Real)))
                                      : 0.0;

      const double per_cell_baryon_bytes =
          static_cast<double>(nbf) * static_cast<double>(sizeof(Real));
      it.full_baryon_bytes = padded_cells * per_cell_baryon_bytes;
      it.saved_old_bytes =
          std::min(it.full_baryon_bytes, dyn.max_rank_overlap_cells * per_cell_baryon_bytes);
      it.sib_edge_begin = edge_begin[static_cast<std::size_t>(sg)];
      it.sib_edge_end = edge_end[static_cast<std::size_t>(sg)];
    }

    const int subcycle_weight = static_cast<int>(std::min<double>(
        1024.0, std::pow(static_cast<double>(std::max(1, RefineBy)), std::min(10, fine_level))));
    std::vector<double> straggler_debt;
    StragglerDebtTracker::instance().ComputeCumulativeDebtBelow(parent_level, topo.num_ranks,
                                                                straggler_debt, subcycle_weight);

    const enzo::topo::TierCommModel comm_model = (eff_cm == 0)
                                                     ? enzo::topo::MakeAnalyticalTierCommModel()
                                                     : enzo::topo::GlobalTierCommModel();

    // Synchronous AMR executes global MPI barriers (EL_StarIF, EL_Dt, PDF_Pot) at every level,
    // so cross-level straggler debt cannot cancel between levels and instead creates double
    // straggler barriers and churn on fine levels. Pass nullptr on synchronous CPU/AMR rebuilds.
    const double *debt_ptr = nullptr;
    AssignmentTelemetry telemetry{};
    std::vector<int> solved_proc(static_cast<std::size_t>(num_subgrids), 0);
    const enzo::lb::WallTimer solve_timer(cfg.verbosity >= 1 || enzo::lb5diag::enabled());
    ComputeTopologyAwareAssignment(items.data(), num_subgrids, sib_edges.data(),
                                   static_cast<int>(sib_edges.size()), sib_msg_phases, topo,
                                   comm_model, base_rank_mem.data(), base_node_mem.data(), debt_ptr,
                                   expected_subcycles, cfg, solved_proc.data(), &telemetry);

    // Selective parent-island co-location for GPU-consolidated deep child levels:
    // if `OldChildLevel` (`fine_level + 1`) is consolidated onto a single owner rank
    // (`child_tot_act < cons_thresh`), pull any `fine_level` subgrid overlapping those child
    // boxes—together with its CSR sibling-overlap connected component so `fine_level` incurs
    // zero new cross-rank sibling seams—onto that owner rank. This gives 100% parent co-location
    // on `fine_level + 1`, eliminates all cross-rank `SBC_Parent` IPC on deep subcycles, and
    // unlocks single-owner Host-Free W-cycles starting at `fine_level + 1`.
    if (gpu_on && !enzo::target::unified_memory_compiled() && GpuPullDeepParentsEnabled() &&
        OldChildLevel != nullptr && fine_level >= 1) {
      const std::int64_t cons_thresh = GpuConsolidateCellThreshold();
      if (cons_thresh > 0) {
        struct ChildBox {
          FLOAT le[MAX_DIMENSION];
          FLOAT re[MAX_DIMENSION];
        };
        std::vector<ChildBox> child_boxes;
        std::vector<std::int64_t> child_owner_w(static_cast<std::size_t>(topo.num_ranks), 0);
        std::int64_t child_tot_act = 0;
        for (LevelHierarchyEntry *ch = OldChildLevel; ch != nullptr; ch = ch->NextGridThisLevel) {
          if (ch->GridData == nullptr) {
            continue;
          }
          const std::int64_t act = static_cast<std::int64_t>(ch->GridData->GetActiveSize());
          child_tot_act += act;
          const int cp = ch->GridData->ReturnProcessorNumber();
          if (cp >= 0 && cp < topo.num_ranks) {
            child_owner_w[static_cast<std::size_t>(cp)] += act;
          }
          int r = rank_ndim;
          int dims[MAX_DIMENSION] = {1, 1, 1};
          ChildBox cb{};
          ch->GridData->ReturnGridInfo(&r, dims, cb.le, cb.re);
          child_boxes.push_back(cb);
        }
        if (child_tot_act > 0 && child_tot_act < cons_thresh && !child_boxes.empty()) {
          int cons_owner = 0;
          for (int p = 1; p < topo.num_ranks; ++p) {
            if (child_owner_w[static_cast<std::size_t>(p)] >
                child_owner_w[static_cast<std::size_t>(cons_owner)]) {
              cons_owner = p;
            }
          }
          std::vector<std::uint8_t> pull(static_cast<std::size_t>(num_subgrids), 0);
          std::vector<int> bfs;
          bfs.reserve(static_cast<std::size_t>(num_subgrids));
          std::int64_t tot_fine_act = 0;
          std::vector<std::int64_t> sg_act(static_cast<std::size_t>(num_subgrids), 0);
          std::vector<std::array<FLOAT, MAX_DIMENSION>> sg_le(
              static_cast<std::size_t>(num_subgrids));
          std::vector<std::array<FLOAT, MAX_DIMENSION>> sg_re(
              static_cast<std::size_t>(num_subgrids));
          std::vector<std::array<double, MAX_DIMENSION>> sg_pad(
              static_cast<std::size_t>(num_subgrids));
          const int ng_grav_pad =
              2 * (std::max<int>(RefineBy * GRAVITY_BUFFER_SIZE, NumberOfGhostZones) +
                   NumberOfGhostZones);
          for (int sg = 0; sg < num_subgrids; ++sg) {
            grid *g = SubgridHierarchyPointer[sg]->GridData;
            const std::int64_t act = static_cast<std::int64_t>(g->GetActiveSize());
            sg_act[static_cast<std::size_t>(sg)] = act;
            tot_fine_act += act;
            int r = rank_ndim;
            int dims[MAX_DIMENSION] = {1, 1, 1};
            FLOAT le[MAX_DIMENSION] = {};
            FLOAT re[MAX_DIMENSION] = {};
            g->ReturnGridInfo(&r, dims, le, re);
            for (int d = 0; d < MAX_DIMENSION; ++d) {
              sg_le[static_cast<std::size_t>(sg)][static_cast<std::size_t>(d)] = le[d];
              sg_re[static_cast<std::size_t>(sg)][static_cast<std::size_t>(d)] = re[d];
              const int nact = std::max<int>(1, dims[d] - 2 * NumberOfGhostZones);
              sg_pad[static_cast<std::size_t>(sg)][static_cast<std::size_t>(d)] =
                  static_cast<double>(ng_grav_pad) *
                  (static_cast<double>(re[d] - le[d]) / static_cast<double>(nact));
            }
            for (const ChildBox &cb : child_boxes) {
              bool ov = true;
              for (int d = 0; d < rank_ndim; ++d) {
                if (re[d] <= cb.le[d] || cb.re[d] <= le[d]) {
                  ov = false;
                  break;
                }
              }
              if (ov) {
                pull[static_cast<std::size_t>(sg)] = 1;
                bfs.push_back(sg);
                break;
              }
            }
            // Also seed any grid previously pulled onto `cons_owner` (anchored via old_proc
            // despite a remote parent) so newly created gravity-halo neighbors stay closed.
            if (pull[static_cast<std::size_t>(sg)] == 0 &&
                solved_proc[static_cast<std::size_t>(sg)] == cons_owner &&
                items[static_cast<std::size_t>(sg)].parent_proc >= 0 &&
                items[static_cast<std::size_t>(sg)].parent_proc != cons_owner) {
              pull[static_cast<std::size_t>(sg)] = 1;
              bfs.push_back(sg);
            }
          }
          for (std::size_t qi = 0; qi < bfs.size(); ++qi) {
            const int u = bfs[qi];
            const GridBalanceItem &it = items[static_cast<std::size_t>(u)];
            for (int ei = it.sib_edge_begin; ei < it.sib_edge_end; ++ei) {
              const int v = sib_edges[static_cast<std::size_t>(ei)].neighbor_grid;
              if (v >= 0 && v < num_subgrids && pull[static_cast<std::size_t>(v)] == 0) {
                pull[static_cast<std::size_t>(v)] = 1;
                bfs.push_back(v);
              }
            }
            // Also close over two-sided gravity PotentialField overlap reach so `fine_level`
            // keeps `global_xrank_overlaps == 0` (preserving single-graph Schwarz MG).
            if (num_subgrids <= 4096) {
              const auto &ule = sg_le[static_cast<std::size_t>(u)];
              const auto &ure = sg_re[static_cast<std::size_t>(u)];
              const auto &upad = sg_pad[static_cast<std::size_t>(u)];
              for (int v = 0; v < num_subgrids; ++v) {
                if (pull[static_cast<std::size_t>(v)] != 0) {
                  continue;
                }
                const auto &vle = sg_le[static_cast<std::size_t>(v)];
                const auto &vre = sg_re[static_cast<std::size_t>(v)];
                bool ov = true;
                for (int d = 0; d < rank_ndim; ++d) {
                  const std::size_t du = static_cast<std::size_t>(d);
                  if (static_cast<double>(ure[du]) + upad[du] <= static_cast<double>(vle[du]) ||
                      static_cast<double>(vre[du]) + upad[du] <= static_cast<double>(ule[du])) {
                    ov = false;
                    break;
                  }
                }
                if (ov) {
                  pull[static_cast<std::size_t>(v)] = 1;
                  bfs.push_back(v);
                }
              }
            }
          }
          std::int64_t pulled_act = 0;
          double pulled_mem = 0.0;
          int pulled_cnt = 0;
          for (int sg = 0; sg < num_subgrids; ++sg) {
            if (pull[static_cast<std::size_t>(sg)] != 0 &&
                solved_proc[static_cast<std::size_t>(sg)] != cons_owner) {
              pulled_act += sg_act[static_cast<std::size_t>(sg)];
              pulled_mem += items[static_cast<std::size_t>(sg)].mem_bytes;
              ++pulled_cnt;
            }
          }
          const double usable_vram =
              (cons_owner >= 0 &&
               static_cast<std::size_t>(cons_owner) < topo.per_rank_vram_usable_bytes.size())
                  ? topo.per_rank_vram_usable_bytes[static_cast<std::size_t>(cons_owner)]
                  : 0.0;
          const bool mem_ok =
              (usable_vram <= 0.0) ||
              (base_rank_mem[static_cast<std::size_t>(cons_owner)] + pulled_mem <= usable_vram);
          static const double env_pull_frac = []() noexcept -> double {
            if (const char *env = std::getenv("ENZO_LB5_GPU_PULL_MAX_FRAC");
                env != nullptr && env[0] != '\0') {
              char *end = nullptr;
              const double v = std::strtod(env, &end);
              if (end != env && v > 0.0 && v <= 1.0) {
                return v;
              }
            }
            return -1.0;
          }();
          const double max_pull_frac =
              (env_pull_frac > 0.0) ? env_pull_frac
                                    : ((tot_fine_act <= 4 * cons_thresh) ? 0.70 : 0.35);
          if (pulled_cnt > 0 && tot_fine_act > 0 &&
              static_cast<double>(pulled_act) <= max_pull_frac * static_cast<double>(tot_fine_act) &&
              mem_ok) {
            for (int sg = 0; sg < num_subgrids; ++sg) {
              if (pull[static_cast<std::size_t>(sg)] != 0) {
                solved_proc[static_cast<std::size_t>(sg)] = cons_owner;
              }
            }
            // Refresh summary telemetry so LoadBalancingVerbosity reports exact post-pull state.
            std::vector<double> rload(static_cast<std::size_t>(topo.num_ranks), 0.0);
            std::vector<int> rcnt(static_cast<std::size_t>(topo.num_ranks), 0);
            int moved = 0, same_r = 0, same_n = 0, same_nd = 0;
            for (int sg = 0; sg < num_subgrids; ++sg) {
              const GridBalanceItem &it = items[static_cast<std::size_t>(sg)];
              const int p = solved_proc[static_cast<std::size_t>(sg)];
              if (p >= 0 && p < topo.num_ranks) {
                rload[static_cast<std::size_t>(p)] += it.work_sec;
                ++rcnt[static_cast<std::size_t>(p)];
              }
              const int anchor = (it.old_proc >= 0)
                                     ? it.old_proc
                                     : ((it.parent_proc >= 0) ? it.parent_proc : it.current_proc);
              if (p != anchor) {
                ++moved;
              }
              if (it.parent_proc >= 0 && p >= 0 && p < topo.num_ranks &&
                  it.parent_proc < topo.num_ranks) {
                const int d = enzo::topo::RankPairTierDistance(topo, p, it.parent_proc);
                if (d == 0) {
                  ++same_r;
                }
                if (d <= 1) {
                  ++same_n;
                }
                if (d <= 2) {
                  ++same_nd;
                }
              }
            }
            int active_r = 0;
            double max_l = 0.0, sum_l = 0.0;
            for (int p = 0; p < topo.num_ranks; ++p) {
              if (rcnt[static_cast<std::size_t>(p)] > 0) {
                ++active_r;
                max_l = std::max(max_l, rload[static_cast<std::size_t>(p)]);
                sum_l += rload[static_cast<std::size_t>(p)];
              }
            }
            const double mean_l = (active_r > 0) ? (sum_l / static_cast<double>(active_r)) : 0.0;
            telemetry.active_target_ranks = active_r;
            telemetry.max_rank_load_sec = max_l;
            telemetry.mean_active_load_sec = mean_l;
            telemetry.critical_path_imbalance = (mean_l > 0.0) ? (max_l / mean_l) : 1.0;
            telemetry.grids_moved_vs_old_or_parent = moved;
            telemetry.same_rank_parents = same_r;
            telemetry.same_numa_parents = same_n;
            telemetry.same_node_parents = same_nd;
          }
        }
      }
    }

    // Small-cut periodic gravity/sibling island co-location on GPU fine levels (`fine_level >= 4`,
    // `lv_tot_act <= 12M`, e.g., L4..L7): snap any small (`<= 25%` of level cells) rank-straddling
    // sibling connected component onto its least-loaded participating rank so fine levels stay in
    // single-rank CUDA WHILE graphs without overloading the deep-core rank.
    if (gpu_on && !enzo::target::unified_memory_compiled() &&
        fine_level >= GpuSibIslandMinLevel() && num_subgrids >= 2) {
      std::vector<SiblingIslandGrid> island_grids(static_cast<std::size_t>(num_subgrids));
      std::int64_t lv_tot_act = 0;
      const int ng_pad =
          2 * (std::max<int>(RefineBy * GRAVITY_BUFFER_SIZE, NumberOfGhostZones) +
               NumberOfGhostZones);
      for (int sg = 0; sg < num_subgrids; ++sg) {
        grid *g = SubgridHierarchyPointer[sg]->GridData;
        auto &ig = island_grids[static_cast<std::size_t>(sg)];
        ig.act = static_cast<std::int64_t>(g->GetActiveSize());
        ig.proc = solved_proc[static_cast<std::size_t>(sg)];
        lv_tot_act += ig.act;
        for (int d = 0; d < 3; ++d) {
          ig.le[d] = static_cast<double>(g->GetGridLeftEdge(d));
          ig.re[d] = static_cast<double>(g->GetGridRightEdge(d));
          ig.pad[d] = static_cast<double>(ng_pad) * static_cast<double>(g->GetCellWidth(d, 0));
        }
      }
      if (lv_tot_act > 0 && lv_tot_act <= 12000000) {
        const double dom_le[3] = {static_cast<double>(DomainLeftEdge[0]),
                                  static_cast<double>(DomainLeftEdge[1]),
                                  static_cast<double>(DomainLeftEdge[2])};
        const double dom_re[3] = {static_cast<double>(DomainRightEdge[0]),
                                  static_cast<double>(DomainRightEdge[1]),
                                  static_cast<double>(DomainRightEdge[2])};
        if (SnapSmallCutSiblingIslands(island_grids, topo.num_ranks, dom_le, dom_re, 0.25) > 0) {
          for (int sg = 0; sg < num_subgrids; ++sg) {
            solved_proc[static_cast<std::size_t>(sg)] =
                island_grids[static_cast<std::size_t>(sg)].proc;
          }
        }
      }
    }
    const double solve_ms = solve_timer.elapsed() * 1.0e3;

    // Record post-solve rebalance summary and per-grid placement telemetry on ROOT_PROCESSOR.
    if (enzo::lb5diag::enabled()) {
      const int call_idx = enzo::lb5diag::next_rebalance_call_idx(fine_level);
      const int cyc = (MetaData != nullptr) ? MetaData->CycleNumber : 0;
      const double sim_t =
          (SubgridHierarchyPointer[0]->GridData != nullptr)
              ? static_cast<double>(SubgridHierarchyPointer[0]->GridData->ReturnTime())
              : 0.0;

      // Evaluate cut-edge counts and tier-weighted comm time before vs after assignment
      // (`d = 1` cross-rank, `d = 2` cross-NUMA, `d = 3` cross-node).
      auto eval_comm = [&](bool use_after, int &pc_r, int &pc_n, int &pc_nd, int &sc_r, int &sc_n,
                           int &sc_nd, double &cb_r, double &cb_n, double &cb_nd, double &est_sec) {
        pc_r = pc_n = pc_nd = sc_r = sc_n = sc_nd = 0;
        cb_r = cb_n = cb_nd = est_sec = 0.0;
        auto rank_of = [&](int sg) -> int {
          if (use_after) {
            return solved_proc[static_cast<std::size_t>(sg)];
          }
          const GridBalanceItem &it = items[static_cast<std::size_t>(sg)];
          return (it.old_proc >= 0) ? it.old_proc
                                    : ((it.parent_proc >= 0) ? it.parent_proc : it.current_proc);
        };
        for (int sg = 0; sg < num_subgrids; ++sg) {
          const GridBalanceItem &it = items[static_cast<std::size_t>(sg)];
          const int pu = rank_of(sg);
          if (it.parent_proc >= 0 && pu >= 0 && pu < topo.num_ranks &&
              it.parent_proc < topo.num_ranks) {
            const int d = enzo::topo::RankPairTierDistance(topo, pu, it.parent_proc);
            if (d >= 1) {
              ++pc_r;
              cb_r += it.parent_comm_bytes;
              est_sec += static_cast<double>(it.parent_msg_phases) * comm_model.alpha(d) +
                         it.parent_comm_bytes * comm_model.gamma(d);
            }
            if (d >= 2) {
              ++pc_n;
              cb_n += it.parent_comm_bytes;
            }
            if (d >= 3) {
              ++pc_nd;
              cb_nd += it.parent_comm_bytes;
            }
          }
          // Count each undirected sibling seam once (`v > sg`) so bytes are not double-tallied.
          for (int ei = it.sib_edge_begin; ei < it.sib_edge_end; ++ei) {
            const int v = sib_edges[static_cast<std::size_t>(ei)].neighbor_grid;
            if (v <= sg || v >= num_subgrids) {
              continue;
            }
            const int pv = rank_of(v);
            const double eb = sib_edges[static_cast<std::size_t>(ei)].comm_bytes;
            if (pu >= 0 && pu < topo.num_ranks && pv >= 0 && pv < topo.num_ranks) {
              const int d = enzo::topo::RankPairTierDistance(topo, pu, pv);
              if (d >= 1) {
                ++sc_r;
                cb_r += eb;
                est_sec += static_cast<double>(sib_msg_phases) * comm_model.alpha(d) +
                           eb * comm_model.gamma(d);
              }
              if (d >= 2) {
                ++sc_n;
                cb_n += eb;
              }
              if (d >= 3) {
                ++sc_nd;
                cb_nd += eb;
              }
            }
          }
        }
      };

      // Populate aggregate rebalance diagnostics (`RebalanceEventRow`) and fallback label.
      enzo::lb5diag::RebalanceEventRow ev{};
      ev.cycle = cyc;
      ev.level = fine_level;
      ev.sim_time = sim_t;
      ev.call_idx = call_idx;
      ev.num_grids = num_subgrids;
      ev.m_active = telemetry.active_target_ranks;
      ev.total_ranks = topo.num_ranks;
      ev.imb_est = telemetry.critical_path_imbalance;
      ev.max_load = telemetry.max_rank_load_sec;
      ev.mean_load = telemetry.mean_active_load_sec;
      ev.moved = telemetry.grids_moved_vs_old_or_parent;
      ev.parent_coloc_rank = (telemetry.total_with_parent > 0)
                                 ? (100.0 * static_cast<double>(telemetry.same_rank_parents) /
                                    static_cast<double>(telemetry.total_with_parent))
                                 : 100.0;
      ev.parent_coloc_numa = (telemetry.total_with_parent > 0)
                                 ? (100.0 * static_cast<double>(telemetry.same_numa_parents) /
                                    static_cast<double>(telemetry.total_with_parent))
                                 : 100.0;
      ev.parent_coloc_node = (telemetry.total_with_parent > 0)
                                 ? (100.0 * static_cast<double>(telemetry.same_node_parents) /
                                    static_cast<double>(telemetry.total_with_parent))
                                 : 100.0;
      ev.pre_place = apply_pre_placement ? 1 : 0;
      ev.solve_ms = solve_ms;
      ev.move_ms = 0.0;
      if (telemetry.hysteresis_kept_anchored) {
        ev.fallback_reason = "hysteresis_anchored";
      } else if (!apply_pre_placement) {
        ev.fallback_reason = "post_copy_fallback";
      } else {
        ev.fallback_reason = "none";
      }
      // Compare pre-assignment anchor placement against solved owners across all tier distances.
      eval_comm(false, ev.parent_cut_rank_before, ev.parent_cut_numa_before,
                ev.parent_cut_node_before, ev.sib_cut_rank_before, ev.sib_cut_numa_before,
                ev.sib_cut_node_before, ev.comm_bytes_rank_before, ev.comm_bytes_numa_before,
                ev.comm_bytes_node_before, ev.est_comm_sec_before);
      eval_comm(true, ev.parent_cut_rank_after, ev.parent_cut_numa_after, ev.parent_cut_node_after,
                ev.sib_cut_rank_after, ev.sib_cut_numa_after, ev.sib_cut_node_after,
                ev.comm_bytes_rank_after, ev.comm_bytes_numa_after, ev.comm_bytes_node_after,
                ev.est_comm_sec_after);
      enzo::lb5diag::record_rebalance_event(ev);

      // Emit one `GridPlacementRow` per subgrid with NUMA/node IDs, stiffness, and move flag.
      for (int sg = 0; sg < num_subgrids; ++sg) {
        HierarchyEntry *he = SubgridHierarchyPointer[sg];
        grid *g = he->GridData;
        grid *pg = (he->ParentGrid != nullptr) ? he->ParentGrid->GridData : nullptr;
        const GridBalanceItem &it = items[static_cast<std::size_t>(sg)];
        const BroadcastDecisionPOD &dec = decisions[static_cast<std::size_t>(sg)];
        const int owner = solved_proc[static_cast<std::size_t>(sg)];
        const int owner_numa = (owner >= 0 && owner < static_cast<int>(topo.ranks.size()))
                                   ? topo.ranks[static_cast<std::size_t>(owner)].numa_id
                                   : -1;
        const int owner_node = (owner >= 0 && owner < static_cast<int>(topo.ranks.size()))
                                   ? topo.ranks[static_cast<std::size_t>(owner)].node_id
                                   : -1;
        const int anchor_prev = (it.old_proc >= 0) ? it.old_proc : it.current_proc;
        enzo::lb5diag::GridPlacementRow pr{};
        pr.cycle = cyc;
        pr.level = fine_level;
        pr.call_idx = call_idx;
        pr.grid_id = (g != nullptr && g->GetGridID() > 0) ? g->GetGridID() : sg;
        pr.owner_rank = owner;
        pr.numa_id = owner_numa;
        pr.node_id = owner_node;
        pr.old_proc = it.old_proc;
        pr.parent_id = (pg != nullptr) ? pg->GetGridID() : -1;
        pr.parent_rank = it.parent_proc;
        pr.root_subtree_proc = it.root_subtree_proc;
        pr.active_cells = (g != nullptr) ? static_cast<std::int64_t>(g->GetActiveSize()) : 0;
        pr.num_particles = static_cast<std::int64_t>(it.num_particles);
        pr.num_stars = static_cast<std::int64_t>(
            std::max<std::int64_t>(0, root_dyn[static_cast<std::size_t>(sg)].leaf_stars));
        pr.eta_inh = static_cast<double>(dec.eta);
        pr.var_inh = static_cast<double>(dec.var);
        pr.predicted_work_sec = it.work_sec;
        pr.mem_bytes = it.mem_bytes;
        pr.moved = (owner != anchor_prev) ? 1 : 0;
        enzo::lb5diag::record_grid_placement(pr);
      }
    }

    // Record subcycle-weighted compute+comm load excess on `fine_level` into StragglerDebtTracker.
    std::vector<double> level_rank_load(static_cast<std::size_t>(topo.num_ranks), 0.0);
    for (int sg = 0; sg < num_subgrids; ++sg) {
      const int p = solved_proc[static_cast<std::size_t>(sg)];
      if (p >= 0 && p < topo.num_ranks) {
        level_rank_load[static_cast<std::size_t>(p)] +=
            items[static_cast<std::size_t>(sg)].work_sec;
      }
    }
    StragglerDebtTracker::instance().SetLevelExcessLoad(fine_level, level_rank_load.data(),
                                                        topo.num_ranks, subcycle_weight);

    for (int sg = 0; sg < num_subgrids; ++sg) {
      decisions[static_cast<std::size_t>(sg)].proc = solved_proc[static_cast<std::size_t>(sg)];
    }

    // Log level-wide balance, parent colocation, latency, and optional Kalman parameter summary.
    if (cfg.verbosity >= 1) {
      const double par_pct = (telemetry.total_with_parent > 0)
                                 ? (100.0 * static_cast<double>(telemetry.same_rank_parents) /
                                    static_cast<double>(telemetry.total_with_parent))
                                 : 100.0;
      const double numa_pct = (telemetry.total_with_parent > 0)
                                  ? (100.0 * static_cast<double>(telemetry.same_numa_parents) /
                                     static_cast<double>(telemetry.total_with_parent))
                                  : 100.0;
      const double node_pct = (telemetry.total_with_parent > 0)
                                  ? (100.0 * static_cast<double>(telemetry.same_node_parents) /
                                     static_cast<double>(telemetry.total_with_parent))
                                  : 100.0;
      enzo::print(
          "LoadBalanceTopologySFC[L{}]: grids={}, M_active={}/{}, imb={:.3f} "
          "(max/mean={:.3f}/{:.3f}s), moved={}, parent_coloc={:.1f}% rank / {:.1f}% numa / "
          "{:.1f}% node, pre_place={}, solve={:.2f}ms{}\n",
          fine_level, num_subgrids, telemetry.active_target_ranks, topo.num_ranks,
          telemetry.critical_path_imbalance, telemetry.max_rank_load_sec,
          telemetry.mean_active_load_sec, telemetry.grids_moved_vs_old_or_parent, par_pct, numa_pct,
          node_pct, apply_pre_placement ? 1 : 0, solve_ms,
          telemetry.hysteresis_kept_anchored ? " [anchored]" : "");
      if (cfg.verbosity >= 2 && eff_cm == 1) {
        enzo::print(
            "  Kalman[L{}]: theta0={:.3e}s, theta_cell={:.3e}s, theta_part={:.3e}s, "
            "theta_ap={:.3e}s (updates={})\n",
            fine_level, kalman.theta_0(), kalman.theta_cell(), kalman.theta_part(),
            kalman.theta_ap(), kalman.update_count());
      }
    }
  }

  // Step 4: Two-tier broadcast of `{out_proc, eta, var}` from ROOT_PROCESSOR to all ranks.
#ifdef USE_MPI
  {
    const int nbytes =
        static_cast<int>(static_cast<std::size_t>(num_subgrids) * sizeof(BroadcastDecisionPOD));
    enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_MPI_BCAST, fine_level,
                                              static_cast<std::uint64_t>(std::max(0, nbytes)));
    auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
    if (mpi_topo.num_nodes() > 1 && mpi_topo.num_nodes() < mpi_topo.world_size()) {
      if (mpi_topo.node_rank() == 0) {
        MPI_Bcast(decisions.data(), nbytes, MPI_BYTE, 0, mpi_topo.node_leader_comm());
      }
      if (mpi_topo.node_size() > 1) {
        MPI_Bcast(decisions.data(), nbytes, MPI_BYTE, 0, mpi_topo.node_comm());
      }
    } else {
      MPI_Bcast(decisions.data(), nbytes, MPI_BYTE, ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
  }
#endif

  // Refresh per-rank `lb5diag` metadata, commit stiffness (and owner ranks when pre-placing),
  // and invalidate stale MPI neighborhood plans if any grid migrated.
  if (enzo::lb5diag::enabled()) {
    if (fine_level <= 1) {
      enzo::lb5diag::clear_grid_lb_meta();
    }
    const LevelCostKalman &kalman_loc = GetLevelCostKalman(fine_level);
    for (int sg = 0; sg < num_subgrids; ++sg) {
      const BroadcastDecisionPOD &dec = decisions[static_cast<std::size_t>(sg)];
      grid *g = SubgridHierarchyPointer[sg]->GridData;
      const int moved = (g->ReturnProcessorNumber() != dec.proc) ? 1 : 0;
      const double pred = kalman_loc.PredictGridComputeSec(
          static_cast<double>(dec.eta), ComputeGridPaddedCells(g),
          static_cast<PINT>(std::max<int>(0, g->ReturnNumberOfParticles())),
          std::max<int>(0, g->ReturnNumberOfStars()), static_cast<PINT>(0));
      enzo::lb5diag::set_grid_lb_meta(g, pred, moved);
    }
  }

  bool any_moved = false;
  for (int sg = 0; sg < num_subgrids; ++sg) {
    const BroadcastDecisionPOD &dec = decisions[static_cast<std::size_t>(sg)];
    out_proc[static_cast<std::size_t>(sg)] = dec.proc;
    grid *g = SubgridHierarchyPointer[sg]->GridData;
    g->SetLoadBalanceStiffness(dec.eta, dec.var);
    if (g->ReturnProcessorNumber() != dec.proc) {
      any_moved = true;
    }
    if (apply_pre_placement) {
      g->SetProcessorNumber(dec.proc);
    }
  }
  out_any_grid_moved = any_moved;

  if (apply_pre_placement && any_moved) {
    enzo::mpi::invalidate_level_neighborhood_plans(fine_level);
  }

  return SUCCESS;
}

// Executes post-copy MPI migration of subgrids on `fine_level` when pre-placement was disabled
// and any grid's processor number differs from `target_procs[i]`. Temporarily appends
// `RandomForcing` to baryon fields when active, performs two-pass non-blocking receive-before-send
// migration, migrates store-backed particle slices if `move_particles == TRUE`, commits updated
// processor numbers, and invalidates stale MPI neighborhood plans. Collective across MPI ranks.
int MigratePostCopyLoadBalancedSubgrids(HierarchyEntry *SubgridHierarchyPointer[], int num_subgrids,
                                        const int *target_procs, int move_particles,
                                        int fine_level) {
  if (NumberOfProcessors <= 1 || num_subgrids <= 0 || target_procs == nullptr) {
    return SUCCESS;
  }

  bool any_grid_moved = false;
  for (int i = 0; i < num_subgrids; ++i) {
    if (SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != target_procs[i]) {
      any_grid_moved = true;
      break;
    }
  }
  if (!any_grid_moved) {
    return SUCCESS;
  }

  std::vector<std::uint8_t> appended_forcing(static_cast<std::size_t>(num_subgrids), 0);
  if (RandomForcing) {
    for (int i = 0; i < num_subgrids; ++i) {
      if (SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != target_procs[i]) {
        SubgridHierarchyPointer[i]->GridData->AppendForcingToBaryonFields();
        appended_forcing[static_cast<std::size_t>(i)] = 1;
      }
    }
  }

  // Two-pass migration: post all receives before sending to prevent MPI rendezvous deadlocks.
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  CommunicationDirection = COMMUNICATION_POST_RECEIVE;
  for (int i = 0; i < num_subgrids; ++i) {
    if (SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != target_procs[i]) {
      if (SubgridHierarchyPointer[i]->GridData->CommunicationMoveGrid(target_procs[i],
                                                                      move_particles) == FAIL) {
        return FAIL;
      }
    }
  }

  CommunicationDirection = COMMUNICATION_SEND;
  for (int i = 0; i < num_subgrids; ++i) {
    if (SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != target_procs[i]) {
      if (SubgridHierarchyPointer[i]->GridData->CommunicationMoveGrid(target_procs[i],
                                                                      move_particles) == FAIL) {
        return FAIL;
      }
    }
  }

  if (CommunicationReceiveHandler() == FAIL) {
    ENZO_FAIL("CommunicationReceiveHandler() failed in MigratePostCopyLoadBalancedSubgrids!\n");
  }
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  // Migrate particle slices, commit target ranks, strip temporary forcing, and flush comm plans.
  if (move_particles == TRUE) {
    if (enzo::particles::MigrateLoadBalancedGridSlices(SubgridHierarchyPointer, target_procs,
                                                       num_subgrids) == FAIL) {
      ENZO_FAIL("Error in MigrateLoadBalancedGridSlices (LoadBalancing = 5 post-copy).\n");
    }
  }

  for (int i = 0; i < num_subgrids; ++i) {
    SubgridHierarchyPointer[i]->GridData->SetProcessorNumber(target_procs[i]);
    if (appended_forcing[static_cast<std::size_t>(i)] != 0) {
      SubgridHierarchyPointer[i]->GridData->RemoveForcingFromBaryonFields();
    }
  }

  enzo::mpi::invalidate_level_neighborhood_plans(fine_level);
  return SUCCESS;
}

// Computes a startup or restart topology-aware rank assignment for a complete AMR hierarchy read
// from metadata, returning `true` when it writes new 0-based MPI ranks into `out_proc_0based`
// (indexed by `gid - 1`). Pure host computation with no MPI calls.
//
// Algorithm steps:
//   Step 1: Traverse the hierarchy via an explicit-stack DFS from grid 1 (plus any disconnected
//           roots) to build `parent[]`, `level[]`, `roots[]`, and `dfs_order[]`.
//   Step 2: Floor grid memory at 1024 B, compute normalized 63-bit unit-cube Hilbert keys
//           (`HilbertKey3D_UnitU64`), and accumulate inclusive `sub_mem[]` bottom-up.
//   Step 3: Check `raw_task % P` imbalance against redistribution gates and set slack cap
//           `cap = 1.03 * target`.
//   Step 4: Place subtrees via Hilbert-ordered `Partition1DPainters` + topology-adjacent splitting
//           (LB=4/5) or descending `sub_mem` LPT packing (LB=0/1).
//   Step 5: Run up to `8 * P` 1-opt/2-opt polish iterations on maximal uncut subtrees while max
//           rank memory exceeds `1.035 * target`, preferring fewer added parent-child cuts.
//   Step 6: Emit `out_proc_0based` and populate optional `stats_out` balance and cut diagnostics.
bool ComputeInitialHierarchyAssignment(const std::vector<InitialHierarchyGridMeta> &grids,
                                       int max_gid, int max_raw_task, int load_balancing_mode,
                                       int initial_lb_env_mode, bool reset_load_balancing,
                                       const enzo::topo::TopologyInfo &topo,
                                       const FLOAT domain_left[MAX_DIMENSION],
                                       const FLOAT domain_right[MAX_DIMENSION],
                                       std::vector<int> &out_proc_0based,
                                       InitialHierarchyAssignmentStats *stats_out) {
  out_proc_0based.clear();
  const int P = std::max<int>(1, topo.num_ranks);
  if (initial_lb_env_mode == 0 || P <= 1 ||
      (load_balancing_mode == 0 && initial_lb_env_mode != 2) || max_gid <= 1 ||
      static_cast<int>(grids.size()) <= max_gid) {
    return false;
  }

  const std::size_t n_slots = static_cast<std::size_t>(max_gid) + 1u;
  std::vector<int> parent(n_slots, 0);
  std::vector<int> level(n_slots, -1);
  std::vector<int> roots;
  std::vector<int> dfs_order;
  dfs_order.reserve(n_slots);

  // Step 1: Iterative DFS tree walk (avoids recursion overflow on deep zoom hierarchies) to build
  // `parent[]`, `level[]`, `roots[]`, and `dfs_order[]`.
  struct Frame {
    int gid;
    int par;
    int lvl;
  };
  std::vector<Frame> stack;
  stack.reserve(1024);

  auto traverse_from = [&](int start_gid) {
    stack.push_back({start_gid, 0, 0});
    while (!stack.empty()) {
      const Frame fr = stack.back();
      stack.pop_back();
      if (fr.gid < 1 || fr.gid > max_gid) {
        continue;
      }
      const std::size_t idx = static_cast<std::size_t>(fr.gid);
      if (!grids[idx].present || level[idx] >= 0) {
        continue;
      }
      parent[idx] = fr.par;
      level[idx] = fr.lvl;
      if (fr.par == 0) {
        roots.push_back(fr.gid);
      }
      dfs_order.push_back(fr.gid);
      const int ns = grids[idx].next_sib;
      const int fc = grids[idx].first_child;
      if (ns >= 1 && ns <= max_gid) {
        stack.push_back({ns, fr.par, fr.lvl});
      }
      if (fc >= 1 && fc <= max_gid) {
        stack.push_back({fc, fr.gid, fr.lvl + 1});
      }
    }
  };

  // Seed from grid 1, then visit any disconnected root grids still unassigned.
  if (grids[1].present) {
    traverse_from(1);
  }
  for (int gid = 1; gid <= max_gid; ++gid) {
    if (grids[static_cast<std::size_t>(gid)].present && level[static_cast<std::size_t>(gid)] < 0) {
      traverse_from(gid);
    }
  }

  const int num_present = static_cast<int>(dfs_order.size());
  if (num_present <= 1) {
    return false;
  }

  // Step 2: Assign floored grid memory and normalized 63-bit unit-cube Hilbert keys.
  std::vector<double> mem(n_slots, 0.0);
  std::vector<double> sub_mem(n_slots, 0.0);
  std::vector<std::uint64_t> hkey(n_slots, 0);
  double total_mem = 0.0;

  for (int gid : dfs_order) {
    const std::size_t idx = static_cast<std::size_t>(gid);
    const InitialHierarchyGridMeta &gm = grids[idx];
    mem[idx] = std::max(1024.0, gm.mem_bytes);
    sub_mem[idx] = mem[idx];
    total_mem += mem[idx];

    if (gm.has_bounds) {
      const int grank = std::clamp(gm.rank, 1, MAX_DIMENSION);
      double unit_c[3] = {0.5, 0.5, 0.5};
      for (int d = 0; d < grank; ++d) {
        const double w = static_cast<double>(domain_right[d] - domain_left[d]);
        const double c = 0.5 * static_cast<double>(gm.left_edge[d] + gm.right_edge[d]);
        unit_c[d] =
            (w > 0.0) ? std::clamp((c - static_cast<double>(domain_left[d])) / w, 0.0, 1.0) : 0.5;
      }
      hkey[idx] = HilbertKey3D_UnitU64(unit_c);
    } else {
      hkey[idx] = static_cast<std::uint64_t>(gid);
    }
  }

  // Accumulate inclusive subtree memory `sub_mem[]` bottom-up by descending hierarchy level.
  std::vector<int> bottom_up = dfs_order;
  std::sort(bottom_up.begin(), bottom_up.end(), [&](int a, int b) {
    return level[static_cast<std::size_t>(a)] > level[static_cast<std::size_t>(b)];
  });
  for (int gid : bottom_up) {
    const int par = parent[static_cast<std::size_t>(gid)];
    if (par >= 1) {
      sub_mem[static_cast<std::size_t>(par)] += sub_mem[static_cast<std::size_t>(gid)];
    }
  }

  // Step 3: Evaluate existing `raw_task % P` memory imbalance and check redistribution gates.
  const double target = (total_mem > 0.0) ? (total_mem / static_cast<double>(P)) : 1.0;

  std::vector<double> cur_rank_mem(static_cast<std::size_t>(P), 0.0);
  for (int gid : dfs_order) {
    const std::size_t idx = static_cast<std::size_t>(gid);
    int t = grids[idx].raw_task % P;
    if (t < 0) {
      t += P;
    }
    cur_rank_mem[static_cast<std::size_t>(t)] += mem[idx];
  }
  const double cur_max_mem = *std::max_element(cur_rank_mem.begin(), cur_rank_mem.end());
  const double cur_imb = cur_max_mem / target;
  const bool proc_count_changed = (max_raw_task + 1 != P);
  const bool should_redistribute = (initial_lb_env_mode == 2) || reset_load_balancing ||
                                   (load_balancing_mode == 5 && proc_count_changed) ||
                                   (cur_imb > 1.05) || (proc_count_changed && cur_imb > 1.02);
  if (!should_redistribute) {
    return false;
  }

  // Allow 3% slack over ideal mean memory (`cap`) and define the lightest-rank tie-breaker.
  const double cap = 1.03 * target;
  std::vector<double> rank_mem(static_cast<std::size_t>(P), 0.0);
  std::vector<int> rank_l0(static_cast<std::size_t>(P), 0);
  std::vector<int> proc(n_slots, 0);
  std::vector<bool> node_uncut(n_slots, false);

  const bool use_hilbert_topo = (load_balancing_mode == 4 || load_balancing_mode == 5);

  auto pick_global_min_rank = [&]() -> int {
    int best = 0;
    for (int p = 1; p < P; ++p) {
      const std::size_t pi = static_cast<std::size_t>(p);
      const std::size_t bi = static_cast<std::size_t>(best);
      if (rank_mem[pi] < rank_mem[bi] ||
          (rank_mem[pi] == rank_mem[bi] && rank_l0[pi] < rank_l0[bi])) {
        best = p;
      }
    }
    return best;
  };

  // Topology-adjacent feasible rank selector: prefers same node -> same switch -> same group ->
  // lightest rank within `cap`.
  auto pick_topo_adjacent_rank = [&](int anchor_p, double add_bytes) -> int {
    if (anchor_p >= 0 && anchor_p < P &&
        rank_mem[static_cast<std::size_t>(anchor_p)] + add_bytes <= cap) {
      return anchor_p;
    }
    if (!use_hilbert_topo || anchor_p < 0 || anchor_p >= P) {
      return pick_global_min_rank();
    }
    const int anchor_tidx = (static_cast<int>(topo.mpi_to_topo_index.size()) == P)
                                ? topo.mpi_to_topo_index[static_cast<std::size_t>(anchor_p)]
                                : anchor_p;
    int best_p = -1;
    std::tuple<int, int, double> best_key{100, P + 1, std::numeric_limits<double>::infinity()};
    for (int p = 0; p < P; ++p) {
      const double m_after = rank_mem[static_cast<std::size_t>(p)] + add_bytes;
      if (m_after > cap) {
        continue;
      }
      const int tier =
          (load_balancing_mode == 5) ? enzo::topo::RankPairTierDistance(topo, anchor_p, p) : 1;
      const int tidx = (static_cast<int>(topo.mpi_to_topo_index.size()) == P)
                           ? topo.mpi_to_topo_index[static_cast<std::size_t>(p)]
                           : p;
      const std::tuple<int, int, double> key{tier, std::abs(tidx - anchor_tidx),
                                             rank_mem[static_cast<std::size_t>(p)]};
      if (key < best_key) {
        best_key = key;
        best_p = p;
      }
    }
    return (best_p >= 0) ? best_p : pick_global_min_rank();
  };

  // Iteratively assign subtree `u` to rank `p` and mark `u` uncut for Step 5 polish moves.
  std::vector<int> sub_stack;
  sub_stack.reserve(1024);
  auto assign_subtree = [&](int u, int p) {
    sub_stack.clear();
    sub_stack.push_back(u);
    while (!sub_stack.empty()) {
      const int x = sub_stack.back();
      sub_stack.pop_back();
      const std::size_t xi = static_cast<std::size_t>(x);
      proc[xi] = p;
      for (int c = grids[xi].first_child; c >= 1 && c <= max_gid;
           c = grids[static_cast<std::size_t>(c)].next_sib) {
        if (parent[static_cast<std::size_t>(c)] == x) {
          sub_stack.push_back(c);
        }
      }
    }
    rank_mem[static_cast<std::size_t>(p)] += sub_mem[static_cast<std::size_t>(u)];
    if (level[static_cast<std::size_t>(u)] == 0) {
      rank_l0[static_cast<std::size_t>(p)] += 1;
    }
    node_uncut[static_cast<std::size_t>(u)] = true;
  };

  if (use_hilbert_topo) {
    // Step 4: Order Level 0 root grids along the 63-bit 3D Hilbert curve and map contiguous
    // segments onto `topo_to_mpi_rank[]` (LB=5) or `[0..P-1]` (LB=4) via Partition1DPainters.
    std::sort(roots.begin(), roots.end(), [&](int a, int b) {
      const std::uint64_t ka = hkey[static_cast<std::size_t>(a)];
      const std::uint64_t kb = hkey[static_cast<std::size_t>(b)];
      return (ka != kb) ? (ka < kb) : (a < b);
    });

    const int n_roots = static_cast<int>(roots.size());
    std::vector<double> root_weights(static_cast<std::size_t>(n_roots), 0.0);
    for (int i = 0; i < n_roots; ++i) {
      // Oversized zoom-in roots (`sub_mem[ri] > cap`) will have their children split across
      // multiple ranks below, so weight them by their own Level-0 grid memory `mem[ri]` during
      // Level-0 Hilbert partitioning to keep Level-0 tiles evenly balanced across all ranks.
      const std::size_t ri = static_cast<std::size_t>(roots[static_cast<std::size_t>(i)]);
      root_weights[static_cast<std::size_t>(i)] = (sub_mem[ri] > cap) ? mem[ri] : sub_mem[ri];
    }

    std::vector<int> ordered_ranks(static_cast<std::size_t>(P), 0);
    for (int b = 0; b < P; ++b) {
      ordered_ranks[static_cast<std::size_t>(b)] =
          (load_balancing_mode == 5 && static_cast<int>(topo.topo_to_mpi_rank.size()) == P)
              ? topo.topo_to_mpi_rank[static_cast<std::size_t>(b)]
              : b;
    }

    std::vector<double> bucket_caps(static_cast<std::size_t>(P), 1.0);
    std::vector<int> bucket_ends(static_cast<std::size_t>(P), -1);
    Partition1DPainters(root_weights.data(), n_roots, bucket_caps.data(), P, bucket_ends.data());

    std::vector<int> root_anchor(static_cast<std::size_t>(n_roots), ordered_ranks[0]);
    int cur_b = 0;
    for (int i = 0; i < n_roots; ++i) {
      while (cur_b < P - 1 && i > bucket_ends[static_cast<std::size_t>(cur_b)]) {
        ++cur_b;
      }
      root_anchor[static_cast<std::size_t>(i)] = ordered_ranks[static_cast<std::size_t>(cur_b)];
    }

    // First place all non-oversized root subtrees (`sub_mem[r] <= cap`) on their exact Hilbert
    // anchor rank whenever feasible so Level 0 spatial Hilbert locality is preserved cleanly.
    std::vector<std::size_t> oversized_root_indices;
    for (std::size_t i = 0; i < roots.size(); ++i) {
      const int r = roots[i];
      const std::size_t ri = static_cast<std::size_t>(r);
      const int anc_p = root_anchor[i];
      if (sub_mem[ri] <= cap && rank_mem[static_cast<std::size_t>(anc_p)] + sub_mem[ri] <= cap) {
        assign_subtree(r, anc_p);
      } else {
        oversized_root_indices.push_back(i);
      }
    }

    // Recursively split oversized zoom-in subtrees in 63-bit Hilbert child order across
    // topology-adjacent ranks (`same node -> same switch -> same group -> lightest`).
    auto place_hilbert_subtree = [&](auto &&self, int u, int pref_p) -> int {
      const std::size_t ui = static_cast<std::size_t>(u);
      const bool has_children = (grids[ui].first_child >= 1 && grids[ui].first_child <= max_gid);
      if (sub_mem[ui] <= cap || !has_children) {
        const int dst_p = pick_topo_adjacent_rank(pref_p, sub_mem[ui]);
        assign_subtree(u, dst_p);
        return dst_p;
      }

      const int pu = (pref_p >= 0 && pref_p < P && level[ui] == 0 &&
                      rank_mem[static_cast<std::size_t>(pref_p)] + mem[ui] <= cap)
                         ? pref_p
                         : pick_topo_adjacent_rank(pref_p, mem[ui]);
      proc[ui] = pu;
      rank_mem[static_cast<std::size_t>(pu)] += mem[ui];
      if (level[ui] == 0) {
        rank_l0[static_cast<std::size_t>(pu)] += 1;
      }

      std::vector<int> kids;
      for (int c = grids[ui].first_child; c >= 1 && c <= max_gid;
           c = grids[static_cast<std::size_t>(c)].next_sib) {
        if (parent[static_cast<std::size_t>(c)] == u) {
          kids.push_back(c);
        }
      }
      // Order children along the 63-bit Hilbert curve so sibling patches packed onto the same
      // rank/node remain spatially contiguous!
      std::sort(kids.begin(), kids.end(), [&](int a, int b) {
        const std::uint64_t ka = hkey[static_cast<std::size_t>(a)];
        const std::uint64_t kb = hkey[static_cast<std::size_t>(b)];
        return (ka != kb) ? (ka < kb) : (a < b);
      });

      int cur_stream_p = pu;
      for (int c : kids) {
        const std::size_t ci = static_cast<std::size_t>(c);
        if (sub_mem[ci] <= cap &&
            rank_mem[static_cast<std::size_t>(cur_stream_p)] + sub_mem[ci] <= cap) {
          assign_subtree(c, cur_stream_p);
        } else {
          cur_stream_p = self(self, c, pu);
        }
      }
      return cur_stream_p;
    };

    for (std::size_t idx_in_roots : oversized_root_indices) {
      place_hilbert_subtree(place_hilbert_subtree, roots[idx_in_roots], root_anchor[idx_in_roots]);
    }
  } else {
    // LoadBalancing == 1 (or forced LB == 0): LPT subtree packing.
    auto place_lpt_node = [&](auto &&self, int u, int pref_p) -> void {
      const std::size_t ui = static_cast<std::size_t>(u);
      const int p_min = pick_global_min_rank();
      const bool has_children = (grids[ui].first_child >= 1 && grids[ui].first_child <= max_gid);
      if (pref_p >= 0 && rank_mem[static_cast<std::size_t>(pref_p)] + sub_mem[ui] <= cap) {
        assign_subtree(u, pref_p);
        return;
      }
      if (rank_mem[static_cast<std::size_t>(p_min)] + sub_mem[ui] <= cap || !has_children) {
        assign_subtree(u, p_min);
        return;
      }
      const int pu = (pref_p >= 0 && rank_mem[static_cast<std::size_t>(pref_p)] + mem[ui] <= cap)
                         ? pref_p
                         : p_min;
      proc[ui] = pu;
      rank_mem[static_cast<std::size_t>(pu)] += mem[ui];
      if (level[ui] == 0) {
        rank_l0[static_cast<std::size_t>(pu)] += 1;
      }
      // Pack children in descending `sub_mem` (LPT) order to minimize tail imbalance.
      std::vector<int> kids;
      for (int c = grids[ui].first_child; c >= 1 && c <= max_gid;
           c = grids[static_cast<std::size_t>(c)].next_sib) {
        if (parent[static_cast<std::size_t>(c)] == u) {
          kids.push_back(c);
        }
      }
      std::sort(kids.begin(), kids.end(), [&](int a, int b) {
        return sub_mem[static_cast<std::size_t>(a)] > sub_mem[static_cast<std::size_t>(b)];
      });
      for (int c : kids) {
        self(self, c, pu);
      }
    };

    std::sort(roots.begin(), roots.end(), [&](int a, int b) {
      return sub_mem[static_cast<std::size_t>(a)] > sub_mem[static_cast<std::size_t>(b)];
    });
    for (int r : roots) {
      place_lpt_node(place_lpt_node, r, -1);
    }
  }

  // Step 5: Phase 2 polish; if max rank memory still exceeds `1.035 * target`, relocate or 2-opt
  // swap maximal uncut subtrees between `p_max` and `p_min` using O(log(N/P)) binary search.
  for (int iter = 0; iter < 8 * P; ++iter) {
    int p_max = 0;
    int p_min = 0;
    for (int p = 1; p < P; ++p) {
      if (rank_mem[static_cast<std::size_t>(p)] > rank_mem[static_cast<std::size_t>(p_max)]) {
        p_max = p;
      }
      if (rank_mem[static_cast<std::size_t>(p)] < rank_mem[static_cast<std::size_t>(p_min)]) {
        p_min = p;
      }
    }
    if (p_max == p_min || rank_mem[static_cast<std::size_t>(p_max)] <= 1.035 * target) {
      break;
    }
    const double cur_hi = rank_mem[static_cast<std::size_t>(p_max)];
    const double cur_lo = rank_mem[static_cast<std::size_t>(p_min)];

    std::vector<std::pair<double, int>> min_cands;
    for (int v : dfs_order) {
      const std::size_t vi = static_cast<std::size_t>(v);
      if (!node_uncut[vi] || proc[vi] != p_min) {
        continue;
      }
      const int vpar = parent[vi];
      if (vpar >= 1 && node_uncut[static_cast<std::size_t>(vpar)]) {
        continue;
      }
      min_cands.emplace_back(sub_mem[vi], v);
    }
    std::sort(min_cands.begin(), min_cands.end());

    int best_u = -1;
    int best_swap_v = -1;
    std::pair<int, double> best_score{10, cur_hi};
    for (int u : dfs_order) {
      const std::size_t ui = static_cast<std::size_t>(u);
      if (!node_uncut[ui] || proc[ui] != p_max) {
        continue;
      }
      const int par = parent[ui];
      // Only consider maximal uncut subtrees (either a root, or a child of an already-split node).
      if (par >= 1 && node_uncut[static_cast<std::size_t>(par)]) {
        continue;
      }
      const int adds_cut_u =
          (par == 0) ? 1 : ((proc[static_cast<std::size_t>(par)] == p_max) ? 1 : 0);

      // 1-opt move u: p_max -> p_min.
      const double new_hi_1opt = std::max(cur_hi - sub_mem[ui], cur_lo + sub_mem[ui]);
      if (new_hi_1opt < cur_hi - 1.0) {
        const std::pair<int, double> score{adds_cut_u, new_hi_1opt};
        if (score < best_score) {
          best_score = score;
          best_u = u;
          best_swap_v = -1;
        }
      }

      // 2-opt swap u (on p_max) <-> v (on p_min) via O(log(N/P)) std::lower_bound.
      if (!min_cands.empty()) {
        const double ideal_v = std::max(0.0, sub_mem[ui] - 0.5 * (cur_hi - cur_lo));
        auto it_lb =
            std::lower_bound(min_cands.begin(), min_cands.end(), std::make_pair(ideal_v, -1));
        const int center = static_cast<int>(it_lb - min_cands.begin());
        const int k_lo = std::max(0, center - 2);
        const int k_hi = std::min(static_cast<int>(min_cands.size()) - 1, center + 2);
        for (int k = k_lo; k <= k_hi; ++k) {
          const double mv = min_cands[static_cast<std::size_t>(k)].first;
          const int v = min_cands[static_cast<std::size_t>(k)].second;
          const double delta = sub_mem[ui] - mv;
          if (delta <= 1.0) {
            continue;
          }
          const double new_hi_2opt = std::max(cur_hi - delta, cur_lo + delta);
          if (new_hi_2opt < cur_hi - 1.0) {
            const int vpar = parent[static_cast<std::size_t>(v)];
            const int adds_cut_v =
                (vpar == 0) ? 1 : ((proc[static_cast<std::size_t>(vpar)] == p_min) ? 1 : 0);
            const std::pair<int, double> score{adds_cut_u + adds_cut_v, new_hi_2opt};
            if (score < best_score) {
              best_score = score;
              best_u = u;
              best_swap_v = v;
            }
          }
        }
      }
    }
    // Commit the winning 1-opt move (and optional 2-opt counterpart), updating rank counters.
    if (best_u < 0) {
      break;
    }
    const std::size_t bu = static_cast<std::size_t>(best_u);
    rank_mem[static_cast<std::size_t>(p_max)] -= sub_mem[bu];
    if (level[bu] == 0) {
      rank_l0[static_cast<std::size_t>(p_max)] -= 1;
    }
    assign_subtree(best_u, p_min);
    if (best_swap_v >= 0) {
      const std::size_t bv = static_cast<std::size_t>(best_swap_v);
      rank_mem[static_cast<std::size_t>(p_min)] -= sub_mem[bv];
      if (level[bv] == 0) {
        rank_l0[static_cast<std::size_t>(p_min)] -= 1;
      }
      assign_subtree(best_swap_v, p_max);
    }
  }

  // Step 6: Convert 1-based grid IDs to 0-based `out_proc_0based` and populate `stats_out`.
  out_proc_0based.assign(static_cast<std::size_t>(max_gid), 0);
  for (int gid = 1; gid <= max_gid; ++gid) {
    out_proc_0based[static_cast<std::size_t>(gid - 1)] = proc[static_cast<std::size_t>(gid)];
  }

  if (stats_out != nullptr) {
    double new_min_mem = rank_mem[0];
    double new_max_mem = rank_mem[0];
    int min_l0 = rank_l0[0];
    int max_l0 = rank_l0[0];
    for (int p = 1; p < P; ++p) {
      const std::size_t pi = static_cast<std::size_t>(p);
      new_min_mem = std::min(new_min_mem, rank_mem[pi]);
      new_max_mem = std::max(new_max_mem, rank_mem[pi]);
      min_l0 = std::min(min_l0, rank_l0[pi]);
      max_l0 = std::max(max_l0, rank_l0[pi]);
    }
    // Tally cross-rank parent-child edges across all present grids for cut-fraction reporting.
    int cuts = 0;
    int edges = 0;
    for (int gid : dfs_order) {
      const std::size_t idx = static_cast<std::size_t>(gid);
      const int par = parent[idx];
      if (par >= 1) {
        ++edges;
        if (proc[idx] != proc[static_cast<std::size_t>(par)]) {
          ++cuts;
        }
      }
    }
    stats_out->num_present_grids = num_present;
    stats_out->num_root_grids = static_cast<int>(roots.size());
    stats_out->parent_child_cuts = cuts;
    stats_out->parent_child_edges = edges;
    stats_out->total_mem_bytes = total_mem;
    stats_out->old_imbalance = cur_imb;
    stats_out->new_imbalance = new_max_mem / target;
    stats_out->min_rank_mem_bytes = new_min_mem;
    stats_out->max_rank_mem_bytes = new_max_mem;
    stats_out->min_rank_l0 = min_l0;
    stats_out->max_rank_l0 = max_l0;
  }

  return true;
}

}  // namespace enzo::lb
