/***********************************************************************
/
/  BATCHED GPU WAVE-BFS & 1-WARP SUBTREE BERGER-RIGOUTSOS SPLITTING
/
/  PURPOSE:
/    Computes ProtoSubgrid axis signatures and recursive Berger-Rigoutsos
/    subgrid partitions directly from device-resident active-cell masks
/    with zero flagging-mask D2H transfer, then constructs child
/    HierarchyEntry and grid objects in parallel on the host.
/
************************************************************************/

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <optional>
#include <vector>

#include "ErrorExceptions.h"
#include "fortran.def"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#include "graph/SbcGraphRuntime.h"
#endif
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "FindSubgridsDeviceInternal.h"
#include "ProperNesting.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

namespace enzo::amr::subgrid_detail {
namespace {

using enzo::rh_dev::compute_br_split_decision;
using enzo::rh_dev::gpu_subtree_warp_spmd_body;
using enzo::rh_dev::make_split_child;
using enzo::rh_dev::proto_box_sig_thread_accumulate;
using enzo::rh_dev::proto_box_sig_thread_flush;
using enzo::rh_dev::shrink_and_check_acceptable;

// Launches 1-warp-per-box GPU subtree completion for small ProtoSubgrid nodes
// so shallow Berger-Rigoutsos subtrees finish in a single kernel with zero
// intermediate host round-trips.
void complete_proto_subtrees_device(const std::uint8_t *d_act, const GpuSubtreeNode *d_roots,
                                    int num_boxes, GpuSubtreeParams prm, GpuSubtreeNode *d_q_all,
                                    int *d_sig_all, int *d_d2_all, int *d_out_cnt) {
  if (num_boxes <= 0) {
    return;
  }
  const int n_blocks = (num_boxes + 3) / 4;
  const int n_thr = n_blocks * 128;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for num_teams(n_blocks) thread_limit(128) device(dev) \
    is_device_ptr(d_act, d_roots, d_q_all, d_sig_all, d_d2_all, d_out_cnt)                         \
    firstprivate(n_thr, num_boxes, prm)
    for (int gtid = 0; gtid < n_thr; ++gtid) {
      gpu_subtree_warp_spmd_body(gtid, num_boxes, d_act, d_roots, prm, d_q_all, d_sig_all, d_d2_all,
                                 d_out_cnt);
    }
    return;
  }
#endif
  for (int gtid = 0; gtid < n_thr; ++gtid) {
    gpu_subtree_warp_spmd_body(gtid, num_boxes, d_act, d_roots, prm, d_q_all, d_sig_all, d_d2_all,
                               d_out_cnt);
  }
}

// Launches multi-team axis signature projection using shared-memory staging
// and `enzo::batch::upper_bound_segment` to map teams to boxes.
void compute_proto_box_signatures_device(const std::uint8_t *d_act, const GpuProtoBoxDesc *d_boxes,
                                         const std::int32_t *d_team_offs, int num_boxes,
                                         int total_teams, int *d_sigs) {
  if (num_boxes <= 0 || total_teams <= 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute num_teams(total_teams) thread_limit(256) device(dev) \
    is_device_ptr(d_act, d_boxes, d_team_offs, d_sigs) firstprivate(num_boxes, total_teams)
    for (int team_id = 0; team_id < total_teams; ++team_id) {
      // Map team_id to box index via upper_bound_segment; stage into team-local
      // s_sig when the combined 3-axis length fits within kMaxTeamSigInts (1536).
      int s_sig[kMaxTeamSigInts];
      const std::size_t bi = enzo::batch::upper_bound_segment(
          d_team_offs, static_cast<std::size_t>(num_boxes), static_cast<std::int32_t>(team_id));
      const GpuProtoBoxDesc bd = d_boxes[bi];
      const int local_team = team_id - d_team_offs[bi];
      const int sig_len = bd.dim0 + bd.dim1 + bd.dim2;
      const bool use_shared = (sig_len <= kMaxTeamSigInts);
      int *const sx = use_shared ? s_sig : (d_sigs + bd.sig_off0);
      int *const sy = use_shared ? (s_sig + bd.dim0) : (d_sigs + bd.sig_off1);
      int *const sz = use_shared ? (s_sig + bd.dim0 + bd.dim1) : (d_sigs + bd.sig_off2);
#pragma omp parallel num_threads(256)
      {
        // Zero team-local signature buffer, accumulate assigned Y-Z rows, and flush.
        const int tid = omp_get_thread_num();
        if (use_shared) {
          for (int t = tid; t < sig_len; t += 256) {
            s_sig[t] = 0;
          }
#pragma omp barrier
        }
        proto_box_sig_thread_accumulate(tid, 256, d_act, bd, local_team, sx, sy, sz);
        if (use_shared) {
#pragma omp barrier
          proto_box_sig_thread_flush(tid, 256, bd, sx, sy, sz, d_sigs);
        }
      }
    }
    return;
  }
#endif

  // Host/CPU fallback: compute exact 3-axis signatures serially per box.
  for (int bi = 0; bi < num_boxes; ++bi) {
    const GpuProtoBoxDesc &bd = d_boxes[bi];
    int *sx = d_sigs + bd.sig_off0;
    int *sy = d_sigs + bd.sig_off1;
    int *sz = d_sigs + bd.sig_off2;
    std::memset(sx, 0, static_cast<std::size_t>(bd.dim0) * sizeof(int));
    std::memset(sy, 0, static_cast<std::size_t>(bd.dim1) * sizeof(int));
    std::memset(sz, 0, static_cast<std::size_t>(bd.dim2) * sizeof(int));
    for (int dz = 0; dz < bd.dim2; ++dz) {
      int z_sum = 0;
      for (int dy = 0; dy < bd.dim1; ++dy) {
        const std::uint8_t *row_ptr =
            d_act + bd.act_off +
            static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
            static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx) +
            static_cast<std::size_t>(bd.lo0);
        int y_sum = 0;
        for (int dx = 0; dx < bd.dim0; ++dx) {
          const int v = (row_ptr[dx] != 0) ? 1 : 0;
          sx[dx] += v;
          y_sum += v;
        }
        sy[dy] += y_sum;
        z_sum += y_sum;
      }
      sz[dz] += z_sum;
    }
  }
}

// Emits leaf subgrids in exact serial ProtoSubgrid queue order, post-clips any
// leaf intersecting a non-convex proper-nesting forbidden notch, and constructs
// child HierarchyEntry + grid objects in parallel on the host.
void create_subgrids_from_tree(std::vector<HostSplitNode> &nodes, const std::vector<int> &child_ids,
                               const std::vector<int> &flagged_idx,
                               const std::vector<HierarchyEntry *> &local_entries,
                               const std::uint8_t *d_act, const std::vector<FlagGridDesc> &h_grids,
                               const enzo::amr::LevelFlaggingAndNestingPlan &plan, int level) {
  // Step 1: Linearize tree leaves in exact serial ProtoSubgrid in-place queue
  // order (child 0 replaces slot qi; children 1..n-1 append to tail).
  const int nflag = static_cast<int>(flagged_idx.size());
  static thread_local std::vector<int> flat_leaf_nodes;
  static thread_local std::vector<int> parent_leaf_offs;
  static thread_local std::vector<int> serial_q;
  flat_leaf_nodes.clear();
  flat_leaf_nodes.reserve(nodes.size());
  parent_leaf_offs.assign(static_cast<std::size_t>(nflag) + 1u, 0);
  if (serial_q.capacity() < 256u) {
    serial_q.reserve(256);
  }

  for (int k = 0; k < nflag; ++k) {
    serial_q.assign(1u, k);
    for (std::size_t qi = 0; qi < serial_q.size(); ++qi) {
      int cur = serial_q[qi];
      while (nodes[static_cast<std::size_t>(cur)].num_children > 0) {
        const HostSplitNode &cn = nodes[static_cast<std::size_t>(cur)];
        for (int j = 1; j < cn.num_children; ++j) {
          serial_q.push_back(child_ids[static_cast<std::size_t>(cn.first_child + j)]);
        }
        cur = child_ids[static_cast<std::size_t>(cn.first_child)];
        serial_q[qi] = cur;
      }
      flat_leaf_nodes.push_back(cur);
    }

    // Post-clip leaves against forbidden notches (downloads 1-byte mask only on hit).
    const int gi = flagged_idx[static_cast<std::size_t>(k)];
    const int k_beg = parent_leaf_offs[static_cast<std::size_t>(k)];
    const int k_end = static_cast<int>(flat_leaf_nodes.size());
    const auto &forb = plan.local_forbidden[static_cast<std::size_t>(gi)];
    if (!forb.empty() && k_end > k_beg) {
      bool any_hit = false;
      std::vector<enzo::amr::LocalBox3D> boxes;
      boxes.reserve(static_cast<std::size_t>(k_end - k_beg));
      for (int li = k_beg; li < k_end; ++li) {
        const HostSplitNode &ln =
            nodes[static_cast<std::size_t>(flat_leaf_nodes[static_cast<std::size_t>(li)])];
        enzo::amr::LocalBox3D bx;
        for (int d = 0; d < 3; ++d) {
          bx.lo[d] = ln.lo[d];
          bx.hi[d] = ln.lo[d] + ln.dim[d] - 1;
        }
        boxes.push_back(bx);
        if (!any_hit) {
          for (const auto &fb : forb) {
            if (bx.lo[0] <= fb.hi[0] && bx.hi[0] >= fb.lo[0] && bx.lo[1] <= fb.hi[1] &&
                bx.hi[1] >= fb.lo[1] && bx.lo[2] <= fb.hi[2] && bx.hi[2] >= fb.lo[2]) {
              any_hit = true;
              break;
            }
          }
        }
      }
      if (any_hit) {
        // Download 1-byte mask only when a leaf hits a forbidden notch, then clip.
        const FlagGridDesc &gd = h_grids[static_cast<std::size_t>(gi)];
        const int adims[3] = {gd.nx, gd.ny, gd.nz};
        std::vector<std::uint8_t> h_mask(static_cast<std::size_t>(gd.nact), 0);
        if (enzo::target::unified_memory_compiled()) {
          std::memcpy(h_mask.data(), d_act + gd.act_off, static_cast<std::size_t>(gd.nact));
        } else {
          enzo::device_pool::memcpy_d2h(h_mask.data(), d_act + gd.act_off,
                                        static_cast<std::size_t>(gd.nact), level,
                                        enzo::target::FieldGroupIndex::kCount);
        }
        enzo::amr::ClipSubgridBoxesAgainstForbiddenRegions(forb, h_mask.data(), adims, plan.rank,
                                                           boxes);
        // Replace parent's leaf range with the clipped/split active-relative boxes.
        grid *pg = local_entries[static_cast<std::size_t>(gi)]->GridData;
        flat_leaf_nodes.resize(static_cast<std::size_t>(k_beg));
        for (const auto &bx : boxes) {
          HostSplitNode nn{};
          nn.parent_k = k;
          for (int d = 0; d < 3; ++d) {
            nn.lo[d] = bx.lo[d];
            nn.dim[d] = bx.hi[d] - bx.lo[d] + 1;
            nn.start_idx[d] = pg->GetGridStartIndex(d) + bx.lo[d];
            nn.end_idx[d] = pg->GetGridStartIndex(d) + bx.hi[d];
            const FLOAT ple = pg->GetGridLeftEdge(d);
            const FLOAT pre = pg->GetGridRightEdge(d);
            const FLOAT cw = (pre - ple) / static_cast<FLOAT>(adims[d]);
            nn.left[d] = (bx.lo[d] == 0) ? ple : (ple + static_cast<FLOAT>(bx.lo[d]) * cw);
            nn.right[d] =
                (bx.hi[d] == adims[d] - 1) ? pre : (ple + static_cast<FLOAT>(bx.hi[d] + 1) * cw);
          }
          const int nid = static_cast<int>(nodes.size());
          nodes.push_back(nn);
          flat_leaf_nodes.push_back(nid);
        }
      }
    }
    parent_leaf_offs[static_cast<std::size_t>(k) + 1u] = static_cast<int>(flat_leaf_nodes.size());
  }

  // Step 2: Construct child HierarchyEntry and grid objects in parallel on host
  // (guarding C++ exceptions across the OpenMP region).
  const int total_subgrids = static_cast<int>(flat_leaf_nodes.size());
  if (total_subgrids <= 0) {
    return;
  }
  static thread_local std::vector<HierarchyEntry *> created_entries;
  created_entries.assign(static_cast<std::size_t>(total_subgrids), nullptr);
  HierarchyEntry **created_entries_ptr = created_entries.data();
  const int *flat_leaf_nodes_ptr = flat_leaf_nodes.data();
  const HostSplitNode *nodes_ptr = nodes.data();
  const int *flagged_idx_ptr = flagged_idx.data();
  HierarchyEntry *const *local_entries_ptr = local_entries.data();
  enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (total_subgrids >= 16) schedule(static)
#endif
  for (int si = 0; si < total_subgrids; ++si) {
    exc_guard.run([&]() -> int {
      const HostSplitNode &leaf =
          nodes_ptr[static_cast<std::size_t>(flat_leaf_nodes_ptr[static_cast<std::size_t>(si)])];
      const int gi = flagged_idx_ptr[static_cast<std::size_t>(leaf.parent_k)];
      HierarchyEntry *ParentHE = local_entries_ptr[static_cast<std::size_t>(gi)];
      grid *ParentGrid = ParentHE->GridData;
      const int rank = ParentGrid->GetGridRank();

      int refined_dims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT left_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      FLOAT right_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      for (int d = 0; d < 3; ++d) {
        refined_dims[d] = (d < rank) ? (leaf.dim[d] * RefineBy + 2 * NumberOfGhostZones) : 1;
        left_edge[d] = leaf.left[d];
        right_edge[d] = leaf.right[d];
      }

      // Allocate and prepare child grid inheriting parent hydro/solver parameters.
      HierarchyEntry *ThisGrid = new HierarchyEntry;
      ThisGrid->NextGridNextLevel = NULL;
      ThisGrid->NextGridThisLevel = NULL;
      ThisGrid->ParentGrid = ParentHE;
      ThisGrid->GridData = new grid;
      ThisGrid->GridData->InheritProperties(ParentGrid);
      ThisGrid->GridData->PrepareGrid(rank, refined_dims, left_edge, right_edge, 0);
      ThisGrid->GridData->SetProcessorNumber(MyProcessorNumber);
      created_entries_ptr[static_cast<std::size_t>(si)] = ThisGrid;
      return SUCCESS;
    });
  }
  exc_guard.check_or_rethrow();

  // Step 3: Wire NextGridNextLevel and sibling NextGridThisLevel chains per parent.
  for (int k = 0; k < nflag; ++k) {
    const int sbeg = parent_leaf_offs[static_cast<std::size_t>(k)];
    const int send = parent_leaf_offs[static_cast<std::size_t>(k) + 1u];
    if (send <= sbeg) {
      continue;
    }
    const int gi = flagged_idx[static_cast<std::size_t>(k)];
    HierarchyEntry *ParentHE = local_entries[static_cast<std::size_t>(gi)];
    ParentHE->NextGridNextLevel = created_entries[static_cast<std::size_t>(sbeg)];
    for (int si = sbeg; si + 1 < send; ++si) {
      created_entries[static_cast<std::size_t>(si)]->NextGridThisLevel =
          created_entries[static_cast<std::size_t>(si + 1)];
    }
  }
}

HostSplitNode to_host_leaf(const GpuSubtreeNode &gn) noexcept {
  HostSplitNode hn{};
  hn.parent_k = gn.parent_k;
  for (int d = 0; d < 3; ++d) {
    hn.lo[d] = gn.lo[d];
    hn.dim[d] = gn.dim[d];
    hn.start_idx[d] = gn.start_idx[d];
    hn.end_idx[d] = gn.end_idx[d];
    hn.left[d] = gn.left[d];
    hn.right[d] = gn.right[d];
  }
  return hn;
}

}  // namespace

// Purpose & pipeline role:
//   Drives device-resident Berger-Rigoutsos subgrid partitioning across all
//   flagged local grids on `level`, keeping 1-byte active masks in GPU memory
//   (zero mask D2H) and returning constructed child grids linked to each parent.
//
// Two-tier GPU dispatch & memory layout:
//   - 1-warp subtree fast path: when every frontier box is compact (nb <= 2048,
//     dim[d] <= 64, sum(dim) <= 128, vol <= 8192), `complete_proto_subtrees_device`
//     finishes full subtrees in one launch using 128B-aligned StagingBuffers.
//     Any box overflowing kMaxGpuSubtreeNodes (-1 count) re-enters the next wave
//     with the fast path paused for one wave to avoid infinite retry loops.
//   - Multi-team wave-BFS path: large/coarse boxes launch multi-team signature
//     projections (`ceil(vol / 16384)` teams capped at 256 per box), download
//     only 1D axis signatures, and apply shrink/accept/split on host.
//
// Algorithm steps (matching inline markers):
//   Step 1: Seed one root HostSplitNode per flagged parent grid.
//   Step 2: Iterate BFS waves (1-warp subtree fast path or multi-team wave-BFS)
//           until the frontier empties.
//   Step 3: Materialize child HierarchyEntry + grid objects in exact serial order.
//
// Residency & invariants:
//   Local rank only (no MPI collectives). `d_act` must remain valid on device
//   for the duration of Step 2; `wave_in_buf` and `wave_sig_buf` grow
//   geometrically via EnzoDevicePool to avoid per-wave allocations.
void run_wave_bfs_and_create_subgrids(const std::uint8_t *d_act,
                                      const std::vector<FlagGridDesc> &h_grids,
                                      const std::vector<int> &flagged_idx,
                                      const std::vector<HierarchyEntry *> &local_entries,
                                      const enzo::amr::LevelFlaggingAndNestingPlan &plan,
                                      int level) {
  const int nflag = static_cast<int>(flagged_idx.size());
  if (nflag <= 0) {
    return;
  }

  // Step 1: Seed one root HostSplitNode per flagged grid.
  static thread_local std::vector<HostSplitNode> nodes;
  static thread_local std::vector<int> child_ids;
  static thread_local std::vector<int> frontier;
  nodes.clear();
  nodes.reserve(static_cast<std::size_t>(nflag) * 8u);
  child_ids.clear();
  child_ids.reserve(static_cast<std::size_t>(nflag) * 8u);
  frontier.resize(static_cast<std::size_t>(nflag));

  for (int k = 0; k < nflag; ++k) {
    const int gi = flagged_idx[static_cast<std::size_t>(k)];
    grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
    HostSplitNode root{};
    root.parent_k = k;
    for (int d = 0; d < 3; ++d) {
      root.lo[d] = 0;
      root.start_idx[d] = g->GetGridStartIndex(d);
      root.end_idx[d] = g->GetGridEndIndex(d);
      root.dim[d] = root.end_idx[d] - root.start_idx[d] + 1;
      root.left[d] = g->GetGridLeftEdge(d);
      root.right[d] = g->GetGridRightEdge(d);
    }
    nodes.push_back(root);
    frontier[static_cast<std::size_t>(k)] = k;
  }

  // Pack Berger-Rigoutsos stopping parameters and preallocate reusable host
  // frontier vectors and persistent 128B-aligned device staging buffers.
  GpuSubtreeParams prm{};
  prm.min_edge_cubed = enzo::pow(Real(MinimumSubgridEdge), 3);
  prm.min_efficiency = MinimumEfficiency;
  prm.critical_grid_ratio = CriticalGridRatio;
  prm.half_max_dir = static_cast<int>(0.5 * MAX_ANY_SINGLE_DIRECTION);
  prm.max_subgrid_size = MaximumSubgridSize;
  prm.num_procs = NumberOfProcessors;
  prm.enforce_max_size = (NumberOfProcessors > 1 || enzo::target::gpu_active()) ? 1 : 0;
  prm.min_subgrid_edge = MinimumSubgridEdge;

  static thread_local std::vector<GpuProtoBoxDesc> h_boxes;
  static thread_local std::vector<std::int32_t> h_team_offs;
  static thread_local std::vector<GpuSubtreeNode> h_sub_roots;
  static thread_local std::vector<int> next_frontier;
  static thread_local std::vector<int> d2_buf;
  static thread_local std::vector<int> zr_s;
  static thread_local std::vector<int> zr_e;
  h_boxes.clear();
  h_team_offs.clear();
  h_sub_roots.clear();
  next_frontier.clear();
  if (d2_buf.size() < 512u) {
    d2_buf.assign(512u, 0);
  }
  if (zr_s.size() < 512u) {
    zr_s.assign(512u, 0);
    zr_e.assign(512u, 0);
  }

  std::optional<enzo::device_pool::ScopedStagingBuffer> wave_in_buf;
  std::size_t wave_in_cap = 0;
  std::optional<enzo::device_pool::ScopedStagingBuffer> wave_sig_buf;
  std::size_t wave_sig_cap = 0;
  bool allow_gpu_subtree = true;

  // Step 2: Advance BFS frontier via 1-warp subtree completion or multi-team wave signatures.
  while (!frontier.empty()) {
    const int nb = static_cast<int>(frontier.size());
    bool all_fit_gpu_subtree = allow_gpu_subtree && (nb <= 2048);
    for (int bi = 0; bi < nb && all_fit_gpu_subtree; ++bi) {
      const HostSplitNode &u =
          nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
      const int sig_sum = u.dim[0] + u.dim[1] + u.dim[2];
      const std::int64_t vol = static_cast<std::int64_t>(u.dim[0]) *
                               static_cast<std::int64_t>(u.dim[1]) *
                               static_cast<std::int64_t>(u.dim[2]);
      if (sig_sum > kMaxGpuSubtreeSigInts || u.dim[0] > kMaxGpuSubtreeAxisDim ||
          u.dim[1] > kMaxGpuSubtreeAxisDim || u.dim[2] > kMaxGpuSubtreeAxisDim || vol > 8192) {
        all_fit_gpu_subtree = false;
      }
    }

    if (all_fit_gpu_subtree) {
      // Fast path: pack all compact frontier boxes and upload via wave_in_buf.
      h_sub_roots.resize(static_cast<std::size_t>(nb));
      for (int bi = 0; bi < nb; ++bi) {
        const HostSplitNode &u =
            nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
        const FlagGridDesc &gd =
            h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(u.parent_k)])];
        GpuSubtreeNode &rn = h_sub_roots[static_cast<std::size_t>(bi)];
        rn.act_off = gd.act_off;
        rn.p_nx = gd.nx;
        rn.p_aplane = gd.aplane;
        rn.parent_k = u.parent_k;
        for (int d = 0; d < 3; ++d) {
          rn.lo[d] = u.lo[d];
          rn.dim[d] = u.dim[d];
          rn.start_idx[d] = u.start_idx[d];
          rn.end_idx[d] = u.end_idx[d];
          rn.left[d] = u.left[d];
          rn.right[d] = u.right[d];
        }
      }
      const std::size_t roots_bytes =
          enzo::staging::align128(static_cast<std::size_t>(nb) * sizeof(GpuSubtreeNode));
      if (roots_bytes > wave_in_cap) {
        wave_in_cap = std::max(roots_bytes, wave_in_cap * 2u);
        wave_in_buf.emplace(wave_in_cap);
      }
      std::memcpy(wave_in_buf->host(), h_sub_roots.data(),
                  static_cast<std::size_t>(nb) * sizeof(GpuSubtreeNode));

      // Lay out 128B-aligned output/scratch slices (out_cnt + q_all downloaded;
      // sig_all + d2_all device-only) and launch 1-warp subtree completion.
      const std::size_t off_q = enzo::staging::align128(static_cast<std::size_t>(nb) * sizeof(int));
      const std::size_t dl_bytes = off_q + static_cast<std::size_t>(nb) *
                                               static_cast<std::size_t>(kMaxGpuSubtreeNodes) *
                                               sizeof(GpuSubtreeNode);
      const std::size_t off_sig = enzo::staging::align128(dl_bytes);
      const std::size_t off_d2 = enzo::staging::align128(
          off_sig + static_cast<std::size_t>(nb) * static_cast<std::size_t>(kMaxGpuSubtreeSigInts) *
                        sizeof(int));
      const std::size_t tot_out_bytes = enzo::staging::align128(
          off_d2 + static_cast<std::size_t>(nb) * static_cast<std::size_t>(kMaxGpuSubtreeAxisDim) *
                       sizeof(int));
      if (tot_out_bytes > wave_sig_cap) {
        wave_sig_cap = std::max(tot_out_bytes, wave_sig_cap * 2u);
        wave_sig_buf.emplace(wave_sig_cap);
      }

      std::uint8_t *d_in_roots_base =
          enzo::target::unified_memory_compiled() ? wave_in_buf->host() : wave_in_buf->device();
      const auto *d_roots = reinterpret_cast<const GpuSubtreeNode *>(d_in_roots_base);
      std::uint8_t *d_out_base =
          enzo::target::unified_memory_compiled() ? wave_sig_buf->host() : wave_sig_buf->device();
      bool did_direct_sub = false;
#if defined(ENZO_GPU_GRAPHS)
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
        did_direct_sub = enzo::sbc::runtime::try_launch_rh_subtree_complete_direct(
            d_in_roots_base, wave_in_buf->host(), roots_bytes, d_act, d_roots, nb, prm,
            reinterpret_cast<GpuSubtreeNode *>(d_out_base + off_q),
            reinterpret_cast<int *>(d_out_base + off_sig),
            reinterpret_cast<int *>(d_out_base + off_d2), reinterpret_cast<int *>(d_out_base),
            wave_sig_buf->host(), d_out_base, dl_bytes);
      }
#endif
      if (!did_direct_sub) {
        wave_in_buf->upload(roots_bytes, level, enzo::target::FieldGroupIndex::kCount);
        complete_proto_subtrees_device(
            d_act, d_roots, nb, prm, reinterpret_cast<GpuSubtreeNode *>(d_out_base + off_q),
            reinterpret_cast<int *>(d_out_base + off_sig),
            reinterpret_cast<int *>(d_out_base + off_d2), reinterpret_cast<int *>(d_out_base));
        wave_sig_buf->download_slice(0, dl_bytes, level, enzo::target::FieldGroupIndex::kCount);
      }

      // Commit completed leaf sets into the split tree; requeue overflowed boxes
      // (lcnt < 0) and pause the subtree fast path for one wave so they split on host.
      const auto *h_out_cnt = reinterpret_cast<const int *>(wave_sig_buf->host());
      const auto *h_q_all = reinterpret_cast<const GpuSubtreeNode *>(wave_sig_buf->host() + off_q);
      next_frontier.clear();
      for (int bi = 0; bi < nb; ++bi) {
        const int nid = frontier[static_cast<std::size_t>(bi)];
        const int lcnt = h_out_cnt[bi];
        if (lcnt < 0) {
          next_frontier.push_back(nid);
          continue;
        }
        const GpuSubtreeNode *q_leaves =
            h_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
        if (lcnt == 1) {
          nodes[static_cast<std::size_t>(nid)] = to_host_leaf(q_leaves[0]);
        } else {
          HostSplitNode &un = nodes[static_cast<std::size_t>(nid)];
          un.first_child = static_cast<int>(child_ids.size());
          un.num_children = lcnt;
          for (int li = 0; li < lcnt; ++li) {
            const int cid = static_cast<int>(nodes.size());
            nodes.push_back(to_host_leaf(q_leaves[li]));
            child_ids.push_back(cid);
          }
        }
      }
      if (next_frontier.empty()) {
        break;
      }
      allow_gpu_subtree = false;
      frontier.swap(next_frontier);
      continue;
    }
    allow_gpu_subtree = true;

    // Multi-team wave-BFS path: build per-box descriptors, assign ~1 team per
    // 16,384 cells (capped at 256 teams), and track whether d_sigs needs zeroing.
    h_boxes.resize(static_cast<std::size_t>(nb));
    h_team_offs.resize(static_cast<std::size_t>(nb) + 1u);
    h_team_offs[0] = 0;

    int total_sig_ints = 0;
    bool need_zero_sigs = false;
    for (int bi = 0; bi < nb; ++bi) {
      const HostSplitNode &u =
          nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
      const FlagGridDesc &gd =
          h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(u.parent_k)])];
      GpuProtoBoxDesc &bd = h_boxes[static_cast<std::size_t>(bi)];
      bd.act_off = gd.act_off;
      bd.p_nx = gd.nx;
      bd.p_aplane = gd.aplane;
      bd.lo0 = u.lo[0];
      bd.lo1 = u.lo[1];
      bd.lo2 = u.lo[2];
      bd.dim0 = u.dim[0];
      bd.dim1 = u.dim[1];
      bd.dim2 = u.dim[2];
      bd.sig_off0 = total_sig_ints;
      total_sig_ints += bd.dim0;
      bd.sig_off1 = total_sig_ints;
      total_sig_ints += bd.dim1;
      bd.sig_off2 = total_sig_ints;
      total_sig_ints += bd.dim2;

      // Size team count (~1 per 16,384 cells, capped at 256) and track signature zeroing.
      const int n_rows = bd.dim1 * bd.dim2;
      const std::int64_t vol =
          static_cast<std::int64_t>(bd.dim0) * static_cast<std::int64_t>(n_rows);
      int nt = 1;
      if (vol > 16384 && n_rows > 1) {
        const int want = static_cast<int>((vol + 16383) / 16384);
        nt = std::min(n_rows, std::min(want, 256));
      }
      bd.num_teams = nt;
      if (nt > 1 || (bd.dim0 + bd.dim1 + bd.dim2) > kMaxTeamSigInts) {
        need_zero_sigs = true;
      }
      h_team_offs[static_cast<std::size_t>(bi) + 1u] =
          h_team_offs[static_cast<std::size_t>(bi)] + nt;
    }

    // Stage box descriptors + team prefix offsets in wave_in_buf, zero d_sigs
    // when multi-team/large boxes use atomic adds, project on GPU, and download 1D sigs.
    const int total_teams = h_team_offs.back();
    const std::size_t bytes_boxes = static_cast<std::size_t>(nb) * sizeof(GpuProtoBoxDesc);
    const std::size_t off_toffs = enzo::staging::align128(bytes_boxes);
    const std::size_t bytes_toffs = (static_cast<std::size_t>(nb) + 1u) * sizeof(std::int32_t);
    const std::size_t in_bytes = enzo::staging::align128(off_toffs + bytes_toffs);
    if (in_bytes > wave_in_cap) {
      wave_in_cap = std::max(in_bytes, wave_in_cap * 2u);
      wave_in_buf.emplace(wave_in_cap);
    }
    std::memcpy(wave_in_buf->host(), h_boxes.data(), bytes_boxes);
    std::memcpy(wave_in_buf->host() + off_toffs, h_team_offs.data(), bytes_toffs);

    const std::size_t sig_bytes =
        static_cast<std::size_t>(std::max(1, total_sig_ints)) * sizeof(int);
    const std::size_t aligned_sig_bytes = enzo::staging::align128(sig_bytes);
    if (aligned_sig_bytes > wave_sig_cap) {
      wave_sig_cap = std::max(aligned_sig_bytes, wave_sig_cap * 2u);
      wave_sig_buf.emplace(wave_sig_cap);
    }
    std::uint8_t *d_in_base =
        enzo::target::unified_memory_compiled() ? wave_in_buf->host() : wave_in_buf->device();
    int *d_sigs = reinterpret_cast<int *>(
        enzo::target::unified_memory_compiled() ? wave_sig_buf->host() : wave_sig_buf->device());
    bool did_direct_sig = false;
#if defined(ENZO_GPU_GRAPHS)
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      did_direct_sig = enzo::sbc::runtime::try_launch_rh_proto_box_sig_direct(
          d_in_base, wave_in_buf->host(), in_bytes, d_act,
          reinterpret_cast<const GpuProtoBoxDesc *>(d_in_base),
          reinterpret_cast<const std::int32_t *>(d_in_base + off_toffs), nb, total_teams, d_sigs,
          need_zero_sigs, wave_sig_buf->host(), sig_bytes);
    }
#endif
    if (!did_direct_sig) {
      wave_in_buf->upload(in_bytes, level, enzo::target::FieldGroupIndex::kCount);
      if (need_zero_sigs) {
        if (enzo::target::unified_memory_compiled()) {
          std::memset(d_sigs, 0, sig_bytes);
        } else {
          enzo::device_pool::zero_device_slab(d_sigs, sig_bytes);
        }
      }
      compute_proto_box_signatures_device(
          d_act, reinterpret_cast<const GpuProtoBoxDesc *>(d_in_base),
          reinterpret_cast<const std::int32_t *>(d_in_base + off_toffs), nb, total_teams, d_sigs);
      wave_sig_buf->download_slice(0, sig_bytes, level, enzo::target::FieldGroupIndex::kCount);
    }
    const int *h_sigs = reinterpret_cast<const int *>(wave_sig_buf->host());

    // Apply Berger-Rigoutsos shrink/accept/split on host from downloaded 1D
    // signatures and enqueue child boxes into next_frontier.
    next_frontier.clear();
    for (int bi = 0; bi < nb; ++bi) {
      const int nid = frontier[static_cast<std::size_t>(bi)];
      HostSplitNode u = nodes[static_cast<std::size_t>(nid)];
      const GpuProtoBoxDesc &bd = h_boxes[static_cast<std::size_t>(bi)];
      const int *sig_ptr[3] = {h_sigs + bd.sig_off0, h_sigs + bd.sig_off1, h_sigs + bd.sig_off2};
      const int status = shrink_and_check_acceptable(u, sig_ptr, prm);
      if (status < 0) {
        ENZO_FAIL("No flagged cells in ProtoSubgrid!");
      }
      if (status > 0) {
        nodes[static_cast<std::size_t>(nid)] = u;
        continue;
      }

      const int max_dim = std::max({u.dim[0], u.dim[1], u.dim[2]});
      if (static_cast<int>(d2_buf.size()) < max_dim) {
        d2_buf.resize(static_cast<std::size_t>(max_dim));
      }
      if (static_cast<int>(zr_s.size()) < max_dim) {
        zr_s.resize(static_cast<std::size_t>(max_dim));
        zr_e.resize(static_cast<std::size_t>(max_dim));
      }
      // Compute zero-crossing / inflection split and push resulting child nodes.
      int split_dim = -1;
      int n_zr = 0;
      if (!compute_br_split_decision(u, sig_ptr, prm, d2_buf.data(), max_dim, split_dim,
                                     zr_s.data(), zr_e.data(), max_dim, n_zr)) {
        ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
      }
      u.first_child = static_cast<int>(child_ids.size());
      u.num_children = n_zr;
      nodes[static_cast<std::size_t>(nid)] = u;
      for (int j = 0; j < n_zr; ++j) {
        HostSplitNode ch = make_split_child(u, split_dim, zr_s[j], zr_e[j]);
        ch.first_child = -1;
        ch.num_children = 0;
        const int cid = static_cast<int>(nodes.size());
        nodes.push_back(ch);
        child_ids.push_back(cid);
        next_frontier.push_back(cid);
      }
    }
    frontier.swap(next_frontier);
  }

  // Step 3: Materialize child HierarchyEntry + grid objects in parallel.
  create_subgrids_from_tree(nodes, child_ids, flagged_idx, local_entries, d_act, h_grids, plan,
                            level);
}

}  // namespace enzo::amr::subgrid_detail
