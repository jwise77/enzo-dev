/***********************************************************************
/
/  TIER-2 NEAR-FIELD REPLICA ENGINE FOR MORAY RT LOAD-BALANCING OVERLAY
/
************************************************************************/

#ifdef USE_GRACKLE
extern "C" {
#include <grackle.h>
}
#endif
#ifdef USE_MPI
#include <mpi.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#include "rt/RTLoadBalanceOverlay.h"
#include "rt/RTLoadBalanceOverlayInternal.h"
#include "EnzoOpenMP.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#if defined(__linux__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoHydroConfig.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "GroupPhotonList.h"
#include "Hierarchy.h"
#include "HilbertCurve3D.h"
#include "LevelAdjacencyCache.h"
#include "LevelHierarchy.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "TopGridData.h"
#include "lb/EnzoTopology.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "cooling/CoupledDust.h"
#include "rt/MorayDeviceKernels.h"

extern bool MorayCanComputeTempOnDevice() noexcept;
extern bool MorayCanEmitDirectOnGpu() noexcept;

namespace enzo::rt {

using detail::get_grid_3d_layout;
using detail::select_tier2_fields;
using detail::ShmReplicaRedMeta;

// ---------------------------------------------------------------------------
// RTLoadBalanceOverlay Tier-2 Replica Lifecycle & Reduction
// ---------------------------------------------------------------------------
void RTLoadBalanceOverlay::Tier2SecondaryState::ReleaseDevice() noexcept {
  d_slab.release();
  d_subgrid_marker.release();
  d_ifront_mask.release();
}

// Purpose:
//   Allocates node-shared CPU arenas or rank-private GPU device slabs for all Tier-2
//   secondary replicas defined in `plan_.replica_groups`.
//
// Memory Layout:
//   CPU shared arena (`cpu_node_arena_`): 128 B-aligned blocks per group with a 128 B meta
//   header, int32 `SubgridMarker` IDs, and `n_abs + 2` absorber slots (reserving trailing
//   slots for `temp_h2_shield` and `temp_compton`). GPU `d_slab`: padded field stride
//   covering `n_abs + 2 + n_acc` fields plus device marker and optional I-front mask.
//
// Algorithm Steps:
//   Step 1: Release stale Tier-2 state and resolve canonical absorber/accumulator schemas.
//   Step 2: Walk replica groups deterministically to size 128 B-aligned node arena offsets
//           and allocate per-secondary GPU or CPU rate-accumulator buffers.
//   Step 3: Collectively size and allocate `cpu_node_arena_` on CPU; if shared-window init
//           fails on any node, allocate private host fallback buffers across all ranks.
//
// Collective / Residency Invariants:
//   Collective over `mpi_topo.node_comm()` and `MPI_COMM_WORLD` on CPU. Every rank on a
//   node computes identical byte offsets for groups sharing that node.
int RTLoadBalanceOverlay::PrepareTier2Structures() {
#ifdef TRANSFER
  // Step 1: Release stale Tier-2 state and select canonical absorber/accumulator schemas.
  ReleaseTier2Structures();
  if (!plan_.has_tier2_replicas) {
    return SUCCESS;
  }

  std::array<int, kMaxTier2SlotCap> abs_ft{}, acc_ft{};
  int n_abs = 0, n_acc = 0;
  select_tier2_fields(canonical_ft_.data(), canonical_nbf_, abs_ft, n_abs, acc_ft, n_acc);

  const bool gpu_on = enzo::target::gpu_active();
  const bool track_ifront = (RadiativeTransferHIIRestrictedTimestep != FALSE);
  const auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const auto &hw_topo = enzo::topo::DiscoverHardwareTopology();
  const int my_node = (MyProcessorNumber < static_cast<int>(hw_topo.ranks.size()))
                          ? hw_topo.ranks[MyProcessorNumber].node_id
                          : mpi_topo.node_id();

  // Step 2: Compute deterministic node-wide shared-memory layout across ALL Tier-2 groups that
  // have at least one replica on `my_node` so every rank on `my_node` computes identical byte
  // offsets!
  tier2_shm_layouts_.assign(plan_.replica_groups.size(), Tier2ShmGroupLayout{});
  std::size_t node_shm_bytes = 0;
  for (std::size_t gi = 0; gi < plan_.replica_groups.size(); ++gi) {
    const RTReplicaGroupPlan &grp = plan_.replica_groups[gi];
    if (grp.num_replicas <= 1) {
      continue;
    }
    bool any_on_my_node = false;
    int my_slot = -1;
    int rep_on_my_node = -1;
    const int prim_r = grp.replica_ranks[0];
    const int prim_node =
        (prim_r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[prim_r].node_id : 0;
    for (int s = 0; s < grp.num_replicas; ++s) {
      const int r = grp.replica_ranks[static_cast<std::size_t>(s)];
      const int r_node =
          (r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[r].node_id : 0;
      if (r_node == my_node && s >= 1) {
        any_on_my_node = true;
        if (rep_on_my_node < 0) {
          rep_on_my_node = r;
        }
      }
      if (r == MyProcessorNumber) {
        my_slot = s;
      }
    }

    const int fid = grp.grid_flat_id;
    grid *g = flat_grids_[static_cast<std::size_t>(fid)];
    int dims[3], sidx[3], eidx[3], adims[3], gsz = 1, act = 1;
    get_grid_3d_layout(g, dims, sidx, eidx, adims, gsz, act);

    std::size_t meta_off = 0;
    std::size_t sm_off = 0;
    std::array<std::size_t, kMaxTier2SlotCap> abs_offs{};
    std::size_t my_red_meta_off = 0;
    std::size_t my_acc_off = 0;
    std::size_t my_ifront_off = 0;
    if (!gpu_on && any_on_my_node) {
      meta_off = enzo::staging::align128(node_shm_bytes);
      sm_off = enzo::staging::align128(meta_off + 128u);
      node_shm_bytes =
          enzo::staging::align128(sm_off + static_cast<std::size_t>(gsz) * sizeof(std::int32_t));
      // Reserve extra optional temp absorber slots (+2 for temp_h2_shield & temp_compton)
      const int tot_abs_slots = n_abs + 2;
      for (int a = 0; a < tot_abs_slots && a < static_cast<int>(kMaxTier2SlotCap); ++a) {
        abs_offs[static_cast<std::size_t>(a)] = node_shm_bytes;
        node_shm_bytes = enzo::staging::align128(node_shm_bytes + static_cast<std::size_t>(gsz) *
                                                                      sizeof(enzo::Real));
      }

      Tier2ShmGroupLayout &lay = tier2_shm_layouts_[gi];
      lay.group_idx = static_cast<int>(gi);
      lay.flat_id = fid;
      lay.primary_proc = prim_r;
      lay.prim_node = prim_node;
      lay.rep_rank_on_my_node = rep_on_my_node;
      lay.has_sec_on_my_node = true;
      lay.meta_off = meta_off;
      lay.sm_off = sm_off;
      lay.abs_offs = abs_offs;
      lay.n_acc_fields = n_acc;
      lay.grid_size = gsz;
      lay.active_cells = act;
      for (int d = 0; d < 3; ++d) {
        lay.dims[d] = dims[d];
        lay.start_idx[d] = sidx[d];
        lay.active_dims[d] = adims[d];
      }
      // Reserve per-secondary metadata, accumulator, and optional I-front offsets.
      const std::size_t acc_bytes = static_cast<std::size_t>(std::max(1, n_acc)) *
                                    static_cast<std::size_t>(gsz) * sizeof(enzo::Real);
      for (int s = 1; s < grp.num_replicas; ++s) {
        const int r = grp.replica_ranks[static_cast<std::size_t>(s)];
        const int r_node =
            (r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[r].node_id : 0;
        if (r_node != my_node) {
          continue;
        }
        Tier2ShmSecSlot ss{};
        ss.replica_slot = s;
        ss.rank = r;
        ss.red_meta_offset = enzo::staging::align128(node_shm_bytes);
        node_shm_bytes = enzo::staging::align128(ss.red_meta_offset + 128u);
        ss.acc_offset = node_shm_bytes;
        node_shm_bytes = enzo::staging::align128(ss.acc_offset + acc_bytes);
        if (track_ifront) {
          ss.ifront_offset = node_shm_bytes;
          node_shm_bytes =
              enzo::staging::align128(ss.ifront_offset + static_cast<std::size_t>(gsz));
        }
        if (s == my_slot) {
          my_red_meta_off = ss.red_meta_offset;
          my_acc_off = ss.acc_offset;
          my_ifront_off = ss.ifront_offset;
        }
        lay.local_sec_slots.push_back(ss);
      }
    }

    // Populate local secondary replica state and allocate GPU slabs or host marker storage.
    if (my_slot >= 1) {
      Tier2SecondaryState sec{};
      sec.flat_id = fid;
      sec.group_idx = static_cast<int>(gi);
      sec.replica_slot = my_slot;
      sec.primary_proc = grp.replica_ranks[0];
      sec.grid_size = gsz;
      for (int d = 0; d < 3; ++d) {
        sec.dims[d] = dims[d];
        sec.start_idx[d] = sidx[d];
        sec.end_idx[d] = eidx[d];
        sec.active_dims[d] = adims[d];
      }
      sec.active_cells = act;
      sec.shm_meta_offset = meta_off;
      sec.shm_sm_offset = sm_off;
      sec.shm_red_meta_offset = my_red_meta_off;
      sec.shm_acc_offset = my_acc_off;
      sec.shm_ifront_offset = my_ifront_off;
      sec.n_abs_fields = n_abs;
      sec.abs_field_types = abs_ft;
      sec.shm_abs_offsets = abs_offs;
      sec.n_acc_fields = n_acc;
      sec.acc_field_types = acc_ft;

      if (gpu_on) {
        sec.d_field_stride = grid::ComputePaddedFieldStride(gsz);
        const int tot_dev_fields = n_abs + 2 + n_acc;
        const std::size_t slab_bytes = static_cast<std::size_t>(tot_dev_fields) *
                                       static_cast<std::size_t>(sec.d_field_stride) *
                                       sizeof(enzo::Real);
        sec.d_slab.allocate(slab_bytes, /*zero_fill=*/true);
        sec.d_subgrid_marker.allocate(static_cast<std::size_t>(gsz) * sizeof(std::int32_t));
        if (track_ifront) {
          sec.d_ifront_mask.allocate(static_cast<std::size_t>(gsz) * sizeof(std::uint8_t),
                                     /*zero_fill=*/true);
        }
      } else {
        sec.host_subgrid_marker.assign(static_cast<std::size_t>(gsz), nullptr);
      }
      tier2_sec_states_.emplace(fid, std::move(sec));
    }
  }

  // Step 3: Collectively ensure the node-shared arena (MPI_Win_allocate_shared or POSIX /dev/shm)
  // across all ranks on `mpi_topo.node_comm()` when running on CPU.
  all_nodes_shared_win_ok_ = true;
  if (!gpu_on) {
    std::size_t max_node_bytes = node_shm_bytes;
#ifdef USE_MPI
    const bool single_node_world =
        (mpi_topo.node_comm() != MPI_COMM_NULL && mpi_topo.node_size() == NumberOfProcessors);
    // On single-node runs, deterministic `plan_` yields identical `node_shm_bytes` on every rank.
    if (!single_node_world && mpi_topo.node_comm() != MPI_COMM_NULL && mpi_topo.node_size() > 1) {
      unsigned long long loc_b = static_cast<unsigned long long>(node_shm_bytes);
      unsigned long long glb_b = loc_b;
      MPI_Allreduce(&loc_b, &glb_b, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, mpi_topo.node_comm());
      max_node_bytes = static_cast<std::size_t>(glb_b);
    }
    const bool already_shm_ready = (single_node_world && cpu_node_arena_.using_mpi_shared_win() &&
                                    max_node_bytes <= cpu_node_arena_.allocated_bytes());
    if (max_node_bytes > 0 && !already_shm_ready) {
      MPI_Comm shm_comm = (mpi_topo.node_size() > 1) ? mpi_topo.node_comm() : MPI_COMM_NULL;
      cpu_node_arena_.EnsureCollective(max_node_bytes, shm_comm, /*zero_fill=*/false);
    }
    if (NumberOfProcessors > 1 && !already_shm_ready) {
      int loc_shm_ok = (mpi_topo.node_size() > 1 && max_node_bytes > 0 &&
                        !cpu_node_arena_.using_mpi_shared_win())
                           ? 0
                           : 1;
      int glb_shm_ok = loc_shm_ok;
      MPI_Allreduce(&loc_shm_ok, &glb_shm_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      all_nodes_shared_win_ok_ = (glb_shm_ok != 0);
    }
#else
    if (max_node_bytes > 0) {
      cpu_node_arena_.EnsureCollective(max_node_bytes);
    }
#endif
    if (!all_nodes_shared_win_ok_) {
      for (auto &kv : tier2_sec_states_) {
        Tier2SecondaryState &sec = kv.second;
        sec.host_sm_ids_fallback.assign(static_cast<std::size_t>(sec.grid_size), -1);
        sec.host_abs_fallback.assign(static_cast<std::size_t>(sec.n_abs_fields + 2) *
                                         static_cast<std::size_t>(sec.grid_size),
                                     enzo::Real(0));
        sec.host_acc_slab.assign(static_cast<std::size_t>(std::max(1, sec.n_acc_fields)) *
                                     static_cast<std::size_t>(sec.grid_size),
                                 enzo::Real(0));
        if (track_ifront) {
          sec.host_ifront_mask.assign(static_cast<std::size_t>(sec.grid_size), 0);
        }
      }
    }
  }
#endif  // TRANSFER
  return SUCCESS;
}

// Clears any borrowed `SubgridMarker` pointers on secondary grid objects (preventing dangling
// references after arena/vector release), frees device slabs, and empties `tier2_sec_states_`.
void RTLoadBalanceOverlay::ReleaseTier2Structures() noexcept {
  for (auto &kv : tier2_sec_states_) {
    Tier2SecondaryState &sec = kv.second;
#ifdef TRANSFER
    if (sec.borrowed_grid_sm && sec.flat_id >= 0 &&
        sec.flat_id < static_cast<int>(flat_grids_.size()) &&
        flat_grids_[static_cast<std::size_t>(sec.flat_id)] != nullptr) {
      flat_grids_[static_cast<std::size_t>(sec.flat_id)]->SubgridMarker = nullptr;
      sec.borrowed_grid_sm = false;
    }
#endif
    sec.ReleaseDevice();
  }
  tier2_sec_states_.clear();
  tier2_shm_layouts_.clear();
}

// Coalesces `local_raw_sources` into `out_local_emitters`, maps host grids to flat IDs, and
// (when active) fans out each home-owned emitter to its Tier-2 replica group or Tier-1
// primary via `SparseExchangeNBX(kRtOverlayEmittersNbx)`. Output is sorted deterministically
// by `(host_flat_id, pos[0], pos[1], pos[2])` so replicas iterate emitters identically.
int RTLoadBalanceOverlay::RefreshSubstepEmitters(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids,
    [[maybe_unused]] const std::vector<RawEmitterInput> &local_raw_sources,
    [[maybe_unused]] bool sources_changed, std::vector<CoalescedEmitter> &out_local_emitters) {
#ifdef TRANSFER
  std::vector<CoalescedEmitter> home_emitters;
  CoalesceSubCellSources(local_raw_sources, Beamed,
                         RadiativeTransferSubCellSourceClustering != FALSE, home_emitters);
  for (CoalescedEmitter &em : home_emitters) {
    if (em.host_level >= 0 && em.host_level < MAX_DEPTH_OF_HIERARCHY && em.host_grid_id >= 0 &&
        em.host_grid_id < nGrids[em.host_level]) {
      em.host_flat_id = Grids[em.host_level][em.host_grid_id]->GridData->GetRTGridFlatID();
    }
  }

  if (!active_) {
    out_local_emitters = std::move(home_emitters);
    return SUCCESS;
  }

  out_local_emitters.clear();
#ifdef USE_MPI
  std::map<int, std::vector<CoalescedEmitter>> peer_sends;
  for (const CoalescedEmitter &em : home_emitters) {
    const int fid = em.host_flat_id;
    if (fid < 0 || fid >= total_grids_) {
      continue;
    }
    if (home_procs_[static_cast<std::size_t>(fid)] != MyProcessorNumber) {
      continue;
    }
    const int gidx = plan_.replica_group_index[static_cast<std::size_t>(fid)];
    // Fan out replicated-grid emitters to all replica ranks so each shards locally by cone.
    if (gidx >= 0) {
      const RTReplicaGroupPlan &grp = plan_.replica_groups[static_cast<std::size_t>(gidx)];
      for (int s = 0; s < grp.num_replicas; ++s) {
        const int dst = grp.replica_ranks[static_cast<std::size_t>(s)];
        CoalescedEmitter copy_em = em;
        copy_em.owner_rank = plan_.primary_proc[static_cast<std::size_t>(fid)];
        if (dst == MyProcessorNumber) {
          out_local_emitters.push_back(copy_em);
        } else {
          peer_sends[dst].push_back(copy_em);
        }
      }
    } else {
      const int pp = plan_.primary_proc[static_cast<std::size_t>(fid)];
      CoalescedEmitter copy_em = em;
      copy_em.owner_rank = pp;
      if (pp == MyProcessorNumber) {
        out_local_emitters.push_back(copy_em);
      } else {
        peer_sends[pp].push_back(copy_em);
      }
    }
  }

  enzo::mpi::SparseExchangeNBX<CoalescedEmitter>(
      peer_sends, enzo::mpi::Tag::kRtOverlayEmittersNbx, MPI_COMM_WORLD,
      [&](int /*src*/, const CoalescedEmitter *arr, std::size_t cnt) {
        out_local_emitters.insert(out_local_emitters.end(), arr, arr + cnt);
      });

  // Sort deterministically by `(host_flat_id, pos[0], pos[1], pos[2])` so all replicas of a
  // Tier-2 super-grid iterate emitters in the exact same order.
  std::sort(out_local_emitters.begin(), out_local_emitters.end(),
            [](const CoalescedEmitter &a, const CoalescedEmitter &b) {
              if (a.host_flat_id != b.host_flat_id)
                return a.host_flat_id < b.host_flat_id;
              if (a.pos[0] != b.pos[0])
                return a.pos[0] < b.pos[0];
              if (a.pos[1] != b.pos[1])
                return a.pos[1] < b.pos[1];
              return a.pos[2] < b.pos[2];
            });
#else
  out_local_emitters = std::move(home_emitters);
#endif
#else
  out_local_emitters.clear();
#endif
  return SUCCESS;
}

// Purpose:
//   Synchronizes read-only absorber fields (and once-per-setup `SubgridMarker` maps) from
//   each Tier-2 group's primary rank (slot 0) to all secondary replicas before transport.
//
// Transfer Strategy:
//   CPU shared-memory (`use_cpu_shm`): primary writes local node arena directly (zero
//   intra-node MPI) and sends 1 inter-node packet per remote node. GPU or CPU fallback:
//   primary sends directly to intra-node secondaries and 1 packet per remote node, whose
//   representative rank forwards over `mpi_topo.node_comm()`.
//
// Algorithm Steps:
//   Step 1: Zero secondary rate accumulators, touch flags, and I-front masks.
//   Step 2: Define node-local unpack closure targeting shared arena, fallback heap, or GPU.
//   Step 3: Precompute `world_to_node_rank` and deterministic per-group node layouts.
//   Step 4: On slot-0 primaries, stage absorbers, fetch/compute optional temperatures (avoids
//           `T = 0 K` under device temp mode), pack tight subboxes, and enqueue sends.
//   Step 5: Run inter-node NBX (`kRtOverlayTier2AbsorbersNbx`) and intra-node leader fan-out
//           (`kRtOverlayTier2AbsorbersNodeNbx`).
//   Step 6: Sync CPU shared-memory window, latch extra-temp flags, and resolve `SubgridMarker`.
//
// Collective / Residency Invariants:
//   Collective over `MPI_COMM_WORLD` (and `mpi_topo.node_comm()` when active). Absorber
//   fields are strictly read-only on secondary replicas during the transport substep.
int RTLoadBalanceOverlay::BroadcastTier2AbsorbersForSubstep(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids) {
#ifdef TRANSFER
  if (!active_ || !plan_.has_tier2_replicas) {
    return SUCCESS;
  }

  const bool gpu_on = enzo::target::gpu_active();

  // Step 1: Reset secondary replica rate accumulators & flags at the start of every substep.
  // Under shared memory, untouched slabs on substeps 2+ are already zeroed, so skip redundant
  // memset calls and parallelize touched resets with OpenMP.
  const bool track_ifront_bcast = (RadiativeTransferHIIRestrictedTimestep != FALSE);
  char *const shm_reset_base = (!gpu_on && all_nodes_shared_win_ok_)
                                   ? static_cast<char *>(cpu_node_arena_.base_ptr())
                                   : nullptr;
  if (shm_reset_base != nullptr && !tier2_sec_states_.empty()) {
    std::vector<Tier2SecondaryState *> reset_list;
    reset_list.reserve(tier2_sec_states_.size());
    for (auto &kv : tier2_sec_states_) {
      reset_list.push_back(&kv.second);
    }
    const int n_rst = static_cast<int>(reset_list.size());
    const bool first_substep = !sm_broadcast_done_;
#ifdef _OPENMP
#pragma omp parallel for if (n_rst >= 2) schedule(dynamic, 1)
#endif
    for (int ri = 0; ri < n_rst; ++ri) {
      Tier2SecondaryState &sec = *reset_list[static_cast<std::size_t>(ri)];
      const bool need_zero = first_substep || sec.ray_touched || sec.kdiss_touched;
      sec.ray_touched = false;
      sec.kdiss_touched = false;
      sec.has_temp_h2_shield = false;
      sec.has_temp_compton = false;
      sec.ray_segments = 0;
      if (need_zero) {
        const std::size_t acc_bytes = static_cast<std::size_t>(std::max(1, sec.n_acc_fields)) *
                                      static_cast<std::size_t>(sec.grid_size) * sizeof(enzo::Real);
        std::memset(shm_reset_base + sec.shm_acc_offset, 0, acc_bytes);
        if (track_ifront_bcast) {
          std::memset(shm_reset_base + sec.shm_ifront_offset, 0,
                      static_cast<std::size_t>(sec.grid_size));
        }
      }
      ShmReplicaRedMeta zero_m{};
      std::memcpy(shm_reset_base + sec.shm_red_meta_offset, &zero_m, sizeof(zero_m));
    }
  } else {
    // Non-shared CPU / GPU fallback: reset every local secondary accumulator slab.
    for (auto &kv : tier2_sec_states_) {
      Tier2SecondaryState &sec = kv.second;
      sec.ray_touched = false;
      sec.kdiss_touched = false;
      sec.has_temp_h2_shield = false;
      sec.has_temp_compton = false;
      sec.ray_segments = 0;
      if (gpu_on) {
        const std::size_t acc_off = static_cast<std::size_t>(sec.n_abs_fields + 2) *
                                    static_cast<std::size_t>(sec.d_field_stride) *
                                    sizeof(enzo::Real);
        const std::size_t acc_bytes = static_cast<std::size_t>(sec.n_acc_fields) *
                                      static_cast<std::size_t>(sec.d_field_stride) *
                                      sizeof(enzo::Real);
        if (acc_bytes > 0 && !sec.d_slab.empty()) {
          char *acc_ptr = sec.d_slab.as<char>() + acc_off;
          if (enzo::target::unified_memory_compiled()) {
            std::memset(acc_ptr, 0, acc_bytes);
          } else {
            enzo::device_pool::zero_device_slab(acc_ptr, acc_bytes);
          }
        }
        sec.d_ifront_mask.zero();
      } else {
        std::fill(sec.host_acc_slab.begin(), sec.host_acc_slab.end(), enzo::Real(0));
        std::fill(sec.host_ifront_mask.begin(), sec.host_ifront_mask.end(), std::uint8_t(0));
      }
    }
  }

#ifdef USE_MPI
  const auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const auto &hw_topo = enzo::topo::DiscoverHardwareTopology();
  const bool need_sm = !sm_broadcast_done_;
  const bool dev_temp = MorayCanComputeTempOnDevice();
  const bool want_temp_h2 = (RadiativeTransferH2ShieldType == 1);
  const bool want_temp_comp = (RadiationXRayComptonHeating != FALSE);
  const bool use_cpu_shm = (!gpu_on && all_nodes_shared_win_ok_);

  // Step 2: Helper writing packed absorber payload directly into `cpu_node_arena_` on CPU
  // shared memory, into `host_abs_fallback` when CPU shared memory fell back to private heap,
  // or into a local secondary replica's GPU `d_slab` on GPU.
  auto unpack_absorber_payload_on_node =
      [&](int fid, std::size_t shm_meta_off, std::size_t shm_sm_off,
          const std::array<std::size_t, kMaxTier2SlotCap> &shm_abs_offs, int n_abs_f,
          std::uint8_t extra_temp_mask, const std::uint8_t *sm_bytes,
          const std::uint8_t *tight_abs_bytes) {
        grid *g = flat_grids_[static_cast<std::size_t>(fid)];
        int dims[3], sidx[3], eidx[3], adims[3], gsz = 1, act = 1;
        get_grid_3d_layout(g, dims, sidx, eidx, adims, gsz, act);
        const std::size_t field_tight_bytes = static_cast<std::size_t>(act) * sizeof(enzo::Real);

        // Shared-memory CPU path: unpack directly into the node-wide arena slots.
        if (use_cpu_shm) {
          char *shm_base = static_cast<char *>(cpu_node_arena_.base_ptr());
          if (shm_base == nullptr) {
            return;
          }
          shm_base[shm_meta_off] = static_cast<char>(extra_temp_mask);
          if (need_sm && sm_bytes != nullptr) {
            std::memcpy(shm_base + shm_sm_off, sm_bytes,
                        static_cast<std::size_t>(gsz) * sizeof(std::int32_t));
          }
          std::size_t f_byte_cursor = 0;
          for (int a = 0; a < n_abs_f; ++a) {
            auto *dst = reinterpret_cast<enzo::Real *>(shm_base +
                                                       shm_abs_offs[static_cast<std::size_t>(a)]);
            std::memset(dst, 0, static_cast<std::size_t>(gsz) * sizeof(enzo::Real));
            enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(tight_abs_bytes + f_byte_cursor, dims,
                                                              sidx, adims, dst);
            f_byte_cursor += field_tight_bytes;
          }
          if ((extra_temp_mask & 1u) != 0u) {
            auto *dst = reinterpret_cast<enzo::Real *>(
                shm_base + shm_abs_offs[static_cast<std::size_t>(n_abs_f)]);
            std::memset(dst, 0, static_cast<std::size_t>(gsz) * sizeof(enzo::Real));
            enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(tight_abs_bytes + f_byte_cursor, dims,
                                                              sidx, adims, dst);
            f_byte_cursor += field_tight_bytes;
          }
          if ((extra_temp_mask & 2u) != 0u) {
            auto *dst = reinterpret_cast<enzo::Real *>(
                shm_base + shm_abs_offs[static_cast<std::size_t>(n_abs_f + 1)]);
            std::memset(dst, 0, static_cast<std::size_t>(gsz) * sizeof(enzo::Real));
            enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(tight_abs_bytes + f_byte_cursor, dims,
                                                              sidx, adims, dst);
          }
          // Non-shared CPU fallback path: unpack into rank-private `host_abs_fallback`.
        } else if (!gpu_on) {
          auto it = tier2_sec_states_.find(fid);
          if (it == tier2_sec_states_.end()) {
            return;
          }
          Tier2SecondaryState &sec = it->second;
          sec.has_temp_h2_shield = ((extra_temp_mask & 1u) != 0u);
          sec.has_temp_compton = ((extra_temp_mask & 2u) != 0u);
          if (need_sm && sm_bytes != nullptr &&
              sec.host_sm_ids_fallback.size() >= static_cast<std::size_t>(gsz)) {
            std::memcpy(sec.host_sm_ids_fallback.data(), sm_bytes,
                        static_cast<std::size_t>(gsz) * sizeof(std::int32_t));
          }
          std::size_t f_byte_cursor = 0;
          const std::size_t ugsz = static_cast<std::size_t>(gsz);
          for (int a = 0; a < n_abs_f; ++a) {
            enzo::Real *dst = sec.host_abs_fallback.data() + static_cast<std::size_t>(a) * ugsz;
            std::memset(dst, 0, ugsz * sizeof(enzo::Real));
            enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(tight_abs_bytes + f_byte_cursor, dims,
                                                              sidx, adims, dst);
            f_byte_cursor += field_tight_bytes;
          }
          if ((extra_temp_mask & 1u) != 0u) {
            enzo::Real *dst =
                sec.host_abs_fallback.data() + static_cast<std::size_t>(n_abs_f) * ugsz;
            std::memset(dst, 0, ugsz * sizeof(enzo::Real));
            enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(tight_abs_bytes + f_byte_cursor, dims,
                                                              sidx, adims, dst);
            f_byte_cursor += field_tight_bytes;
          }
          if ((extra_temp_mask & 2u) != 0u) {
            enzo::Real *dst =
                sec.host_abs_fallback.data() + static_cast<std::size_t>(n_abs_f + 1) * ugsz;
            std::memset(dst, 0, ugsz * sizeof(enzo::Real));
            enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(tight_abs_bytes + f_byte_cursor, dims,
                                                              sidx, adims, dst);
          }
          // GPU secondary path: upload tight subboxes once, then scatter into padded `d_slab`.
        } else {
          auto it = tier2_sec_states_.find(fid);
          if (it == tier2_sec_states_.end()) {
            return;
          }
          Tier2SecondaryState &sec = it->second;
          sec.has_temp_h2_shield = ((extra_temp_mask & 1u) != 0u);
          sec.has_temp_compton = ((extra_temp_mask & 2u) != 0u);
          if (need_sm && sm_bytes != nullptr) {
            sec.d_subgrid_marker.upload_from(sm_bytes,
                                             static_cast<std::size_t>(gsz) * sizeof(std::int32_t),
                                             0, enzo::target::FieldGroupIndex::kRtFields);
          }
          const int n_extra = ((extra_temp_mask & 1u) ? 1 : 0) + ((extra_temp_mask & 2u) ? 1 : 0);
          const std::size_t tot_tight_elems =
              static_cast<std::size_t>(n_abs_f + n_extra) * static_cast<std::size_t>(act);
          if (tot_tight_elems > 0) {
            const auto stg = enzo::staging::ScopedTypedStage<enzo::Real>::upload_from(
                tight_abs_bytes, tot_tight_elems, 0, enzo::target::FieldGroupIndex::kRtFields);
            const enzo::Real *d_tight = stg.device_ptr();
            enzo::Real *d_base = sec.d_slab.as<enzo::Real>();
            const std::size_t stride = static_cast<std::size_t>(sec.d_field_stride);
            std::size_t f_cursor = 0;
            // Scatter tight interior absorbers into padded field-major slots on device.
            for (int a = 0; a < n_abs_f; ++a) {
              enzo::staging::device_unpack_subbox_3d(
                  d_base + static_cast<std::size_t>(a) * stride, d_tight + f_cursor, dims[0],
                  dims[1], sidx[0], sidx[1], sidx[2], adims[0], adims[1], adims[2]);
              f_cursor += static_cast<std::size_t>(act);
            }
            if ((extra_temp_mask & 1u) != 0u) {
              enzo::staging::device_unpack_subbox_3d(
                  d_base + static_cast<std::size_t>(n_abs_f) * stride, d_tight + f_cursor, dims[0],
                  dims[1], sidx[0], sidx[1], sidx[2], adims[0], adims[1], adims[2]);
              f_cursor += static_cast<std::size_t>(act);
            }
            if ((extra_temp_mask & 2u) != 0u) {
              enzo::staging::device_unpack_subbox_3d(
                  d_base + static_cast<std::size_t>(n_abs_f + 1) * stride, d_tight + f_cursor,
                  dims[0], dims[1], sidx[0], sidx[1], sidx[2], adims[0], adims[1], adims[2]);
            }
          }
        }
      };

  // Step 3: Precompute deterministic node-shared offsets and node-representative secondary
  // ranks on every rank so hierarchical 1-message-per-remote-node broadcast works identically
  // on CPU and GPU!
  const int my_node = (MyProcessorNumber < static_cast<int>(hw_topo.ranks.size()))
                          ? hw_topo.ranks[MyProcessorNumber].node_id
                          : mpi_topo.node_id();
  struct LocalNodeGroupLayout {
    std::size_t meta_off = 0;
    std::size_t sm_off = 0;
    std::array<std::size_t, kMaxTier2SlotCap> abs_offs{};
    bool has_sec_on_my_node = false;
    int rep_rank_on_my_node = -1;
    std::vector<int> local_node_sec_comm_ranks;
  };
  std::vector<LocalNodeGroupLayout> my_node_layouts(plan_.replica_groups.size());
  const std::vector<int> kEmptyW2N;
  const bool need_w2n = (!use_cpu_shm && mpi_topo.num_nodes() > 1 && mpi_topo.node_size() > 1 &&
                         mpi_topo.node_comm() != MPI_COMM_NULL);
  const std::vector<int> &world_to_node_rank =
      need_w2n ? GetCachedWorldToNodeRank(mpi_topo) : kEmptyW2N;
  {
    // Assign one representative secondary per node for remote-node intra-node fan-out,
    // reusing the exact shared-memory offsets computed in PrepareTier2Structures().
    for (std::size_t gi = 0; gi < plan_.replica_groups.size(); ++gi) {
      const RTReplicaGroupPlan &grp = plan_.replica_groups[gi];
      LocalNodeGroupLayout &lay = my_node_layouts[gi];
      if (!gpu_on && gi < tier2_shm_layouts_.size() && tier2_shm_layouts_[gi].has_sec_on_my_node) {
        const Tier2ShmGroupLayout &shm_lay = tier2_shm_layouts_[gi];
        lay.meta_off = shm_lay.meta_off;
        lay.sm_off = shm_lay.sm_off;
        lay.abs_offs = shm_lay.abs_offs;
      }
      for (int s = 1; s < grp.num_replicas; ++s) {
        const int r = grp.replica_ranks[static_cast<std::size_t>(s)];
        const int r_node =
            (r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[r].node_id : 0;
        if (r_node == my_node) {
          lay.has_sec_on_my_node = true;
          if (lay.rep_rank_on_my_node < 0) {
            lay.rep_rank_on_my_node = r;
          } else if (!world_to_node_rank.empty() && r >= 0 && r < NumberOfProcessors &&
                     world_to_node_rank[static_cast<std::size_t>(r)] >= 0) {
            lay.local_node_sec_comm_ranks.push_back(
                world_to_node_rank[static_cast<std::size_t>(r)]);
          }
        }
      }
    }
  }

  // Step 4: Pack absorber subboxes on each group's primary rank (slot 0).
  std::map<int, std::vector<std::uint8_t>> peer_sends;
  std::vector<std::int32_t> sm_flat;
  std::vector<enzo::Real> tight_abs;
  std::vector<enzo::Real> temp_scratch;
  std::vector<int> abs_slots;

  for (std::size_t gi = 0; gi < plan_.replica_groups.size(); ++gi) {
    const RTReplicaGroupPlan &grp = plan_.replica_groups[gi];
    if (grp.num_replicas <= 1 || grp.replica_ranks[0] != MyProcessorNumber) {
      continue;
    }
    const int fid = grp.grid_flat_id;
    grid *g = flat_grids_[static_cast<std::size_t>(fid)];
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    const int nbf = g->ReturnNumberOfBaryonFields();
    g->ReturnFieldType(ft);

    std::array<int, kMaxTier2SlotCap> abs_ft{}, acc_ft{};
    int n_abs = 0, n_acc = 0;
    select_tier2_fields(ft, nbf, abs_ft, n_abs, acc_ft, n_acc);

    abs_slots.clear();
    abs_slots.reserve(static_cast<std::size_t>(n_abs + 2));
    for (int a = 0; a < n_abs; ++a) {
      abs_slots.push_back(FindField(abs_ft[static_cast<std::size_t>(a)], ft, nbf));
    }

    int dims[3], sidx[3], eidx[3], adims[3], gsz = 1, act = 1;
    get_grid_3d_layout(g, dims, sidx, eidx, adims, gsz, act);

    // Resolve field indices for required absorbers and optional temperature slots.
    std::uint8_t extra_temp_mask = 0;
    const enzo::Real *src_temp_h2 = nullptr;
    const enzo::Real *src_temp_comp = nullptr;
    if (!dev_temp) {
      if (want_temp_h2) {
        const int slot_h2sh = g->GetTemperatureFieldNumberForH2Shield();
        if (slot_h2sh >= 0 && g->BaryonField[slot_h2sh] != nullptr) {
          src_temp_h2 = g->BaryonField[slot_h2sh];
          extra_temp_mask |= 1u;
        }
      }
      if (want_temp_comp) {
        const int slot_comp = g->GetTemperatureFieldNumberForComptonHeating();
        if (slot_comp >= 0 && g->BaryonField[slot_comp] != nullptr) {
          src_temp_comp = g->BaryonField[slot_comp];
          extra_temp_mask |= 2u;
        }
      }
    } else if (want_temp_h2 || want_temp_comp) {
      // When `MorayCanComputeTempOnDevice() == true`, `EvolvePhotons` skipped bulk host temp-field
      // initialization; synthesize physical temperature once for this Tier-2 replicated super-grid
      // so GPU secondary replicas never read zero-filled (`T = 0 K`) temperature slots!
      temp_scratch.assign(static_cast<std::size_t>(gsz), enzo::Real(0));
      if (g->ComputeTemperatureField(temp_scratch.data()) == SUCCESS) {
        if (want_temp_h2) {
          src_temp_h2 = temp_scratch.data();
          extra_temp_mask |= 1u;
        }
        if (want_temp_comp) {
          src_temp_comp = temp_scratch.data();
          extra_temp_mask |= 2u;
        }
      }
    }

    if (!abs_slots.empty()) {
      g->StageBaryonSubsetToHost(abs_slots.data(), static_cast<int>(abs_slots.size()));
    }

    // Fast path for single-node CPU SHM groups (all replicas on `my_node`): copy absorbers
    // and SubgridMarker directly into `cpu_node_arena_` in parallel without intermediate
    // `tight_abs` pack + zero-fill + unpack traffic.
    bool all_replicas_on_my_node = use_cpu_shm && my_node_layouts[gi].has_sec_on_my_node;
    if (all_replicas_on_my_node) {
      for (int s = 1; s < grp.num_replicas; ++s) {
        const int dst = grp.replica_ranks[static_cast<std::size_t>(s)];
        const int dst_node =
            (dst < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[dst].node_id : dst;
        if (dst_node != my_node) {
          all_replicas_on_my_node = false;
          break;
        }
      }
    }
    if (all_replicas_on_my_node) {
      char *const shm_base = static_cast<char *>(cpu_node_arena_.base_ptr());
      if (shm_base != nullptr) {
        const auto &lay = my_node_layouts[gi];
        shm_base[lay.meta_off] = static_cast<char>(extra_temp_mask);
        if (need_sm) {
          auto *sm_dst = reinterpret_cast<std::int32_t *>(shm_base + lay.sm_off);
          if (g->SubgridMarker != nullptr) {
            grid *const *sm_ptr = g->SubgridMarker;
            for (int c = 0; c < gsz; ++c) {
              grid *mg = sm_ptr[c];
              sm_dst[c] = (mg != nullptr) ? static_cast<std::int32_t>(mg->GetRTGridFlatID()) : -1;
            }
          } else {
            std::fill_n(sm_dst, gsz, static_cast<std::int32_t>(-1));
          }
        }
        // Copy absorber slabs (and optional H2/Compton temp fields) directly into SHM arena.
        const std::size_t gsz_bytes = static_cast<std::size_t>(gsz) * sizeof(enzo::Real);
#ifdef _OPENMP
#pragma omp parallel for if (n_abs >= 2 && gsz >= 4096) schedule(static)
#endif
        for (int a = 0; a < n_abs; ++a) {
          auto *dst =
              reinterpret_cast<enzo::Real *>(shm_base + lay.abs_offs[static_cast<std::size_t>(a)]);
          const int sl = abs_slots[static_cast<std::size_t>(a)];
          if (sl >= 0 && g->BaryonField[sl] != nullptr) {
            std::memcpy(dst, g->BaryonField[sl], gsz_bytes);
          } else {
            std::memset(dst, 0, gsz_bytes);
          }
        }
        if ((extra_temp_mask & 1u) != 0u && src_temp_h2 != nullptr) {
          std::memcpy(shm_base + lay.abs_offs[static_cast<std::size_t>(n_abs)], src_temp_h2,
                      gsz_bytes);
        }
        if ((extra_temp_mask & 2u) != 0u && src_temp_comp != nullptr) {
          std::memcpy(shm_base + lay.abs_offs[static_cast<std::size_t>(n_abs + 1)], src_temp_comp,
                      gsz_bytes);
        }
      }
      continue;
    }

    // Pack flattened SubgridMarker IDs once (first substep) and tight interior absorber data.
    if (need_sm) {
      sm_flat.assign(static_cast<std::size_t>(gsz), -1);
      if (g->SubgridMarker != nullptr) {
        for (int c = 0; c < gsz; ++c) {
          if (g->SubgridMarker[c] != nullptr) {
            sm_flat[static_cast<std::size_t>(c)] =
                static_cast<std::int32_t>(g->SubgridMarker[c]->GetRTGridFlatID());
          }
        }
      }
    }

    const int n_extra = ((extra_temp_mask & 1u) ? 1 : 0) + ((extra_temp_mask & 2u) ? 1 : 0);
    tight_abs.assign(static_cast<std::size_t>(n_abs + n_extra) * static_cast<std::size_t>(act),
                     enzo::Real(0));
    std::size_t cursor = 0;
    for (int a = 0; a < n_abs; ++a) {
      const int sl = abs_slots[static_cast<std::size_t>(a)];
      if (sl >= 0 && g->BaryonField[sl] != nullptr) {
        enzo::staging::pack_subbox_3d(g->BaryonField[sl], dims, sidx, adims,
                                      tight_abs.data() + cursor);
      }
      cursor += static_cast<std::size_t>(act);
    }
    if ((extra_temp_mask & 1u) != 0u && src_temp_h2 != nullptr) {
      enzo::staging::pack_subbox_3d(src_temp_h2, dims, sidx, adims, tight_abs.data() + cursor);
      cursor += static_cast<std::size_t>(act);
    }
    if ((extra_temp_mask & 2u) != 0u && src_temp_comp != nullptr) {
      enzo::staging::pack_subbox_3d(src_temp_comp, dims, sidx, adims, tight_abs.data() + cursor);
    }

    // Two-level hierarchical broadcast:
    //   - CPU shared-memory (`use_cpu_shm`): `primary_proc` writes directly into `my_node`'s
    //     shared-memory window (0 intra-node MPI!) and sends 1 message per remote node.
    //   - GPU / CPU fallback (`!use_cpu_shm`): `primary_proc` sends directly to intra-node
    //     secondary replicas on `my_node`, and sends ONLY 1 inter-node message per remote node
    //     (which that remote node's representative fans out over intra-node `node_comm`!).
    std::unordered_set<int> sent_remote_nodes;
    if (use_cpu_shm && my_node_layouts[gi].has_sec_on_my_node) {
      unpack_absorber_payload_on_node(
          fid, my_node_layouts[gi].meta_off, my_node_layouts[gi].sm_off,
          my_node_layouts[gi].abs_offs, n_abs, extra_temp_mask,
          need_sm ? reinterpret_cast<const std::uint8_t *>(sm_flat.data()) : nullptr,
          reinterpret_cast<const std::uint8_t *>(tight_abs.data()));
      sent_remote_nodes.insert(my_node);
    }

    const bool use_remote_node_leaders =
        use_cpu_shm || (!world_to_node_rank.empty() && mpi_topo.num_nodes() > 1);
    for (int s = 1; s < grp.num_replicas; ++s) {
      const int dst = grp.replica_ranks[static_cast<std::size_t>(s)];
      const int dst_node =
          (dst < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[dst].node_id : dst;
      // Deduplicate remote nodes so each receives at most one inter-node message.
      if (use_cpu_shm) {
        if (!sent_remote_nodes.insert(dst_node).second) {
          continue;
        }
      } else if (use_remote_node_leaders && dst_node != my_node) {
        if (!sent_remote_nodes.insert(dst_node).second) {
          continue;
        }
      }
      std::vector<std::uint8_t> &buf = peer_sends[dst];
      enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(gi));
      enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(fid));
      enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(n_abs));
      enzo::staging::append_pod_bytes<std::uint8_t>(buf, extra_temp_mask);
      enzo::staging::append_pod_bytes<std::uint8_t>(buf,
                                                    static_cast<std::uint8_t>(need_sm ? 1 : 0));
      enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(gsz));
      enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(act));
      if (need_sm) {
        enzo::staging::append_array_bytes(buf, sm_flat.data(), sm_flat.size());
      }
      enzo::staging::append_array_bytes(buf, tight_abs.data(), tight_abs.size());
    }
  }

  // Step 5: Exchange inter-node packets and fan out raw slices to intra-node secondaries.
  std::map<int, std::vector<std::uint8_t>> intra_node_forwards;
  auto process_absorber_packet = [&](const std::uint8_t *data, std::size_t len,
                                     bool allow_intra_forward) {
    std::size_t cur = 0;
    while (cur + 5 * sizeof(std::int32_t) + 2 <= len) {
      const std::size_t pkt_begin = cur;
      const int gi = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      const int fid = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      const int n_abs =
          static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      const std::uint8_t extra_mask = enzo::staging::read_pod_bytes<std::uint8_t>(data, cur, len);
      const std::uint8_t has_sm = enzo::staging::read_pod_bytes<std::uint8_t>(data, cur, len);
      const int gsz = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      const int act = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));

      const std::uint8_t *sm_bytes = nullptr;
      if (has_sm != 0) {
        sm_bytes = data + cur;
        cur += static_cast<std::size_t>(gsz) * sizeof(std::int32_t);
      }
      const int n_extra = ((extra_mask & 1u) ? 1 : 0) + ((extra_mask & 2u) ? 1 : 0);
      const std::uint8_t *abs_bytes = data + cur;
      cur += static_cast<std::size_t>(n_abs + n_extra) * static_cast<std::size_t>(act) *
             sizeof(enzo::Real);
      const std::size_t pkt_end = cur;

      const LocalNodeGroupLayout &lay = my_node_layouts[static_cast<std::size_t>(gi)];
      unpack_absorber_payload_on_node(fid, lay.meta_off, lay.sm_off, lay.abs_offs, n_abs,
                                      extra_mask, sm_bytes, abs_bytes);

      // Only the node's chosen representative forwards inter-node packets to peer node ranks.
      if (allow_intra_forward && !use_cpu_shm && lay.rep_rank_on_my_node == MyProcessorNumber &&
          !lay.local_node_sec_comm_ranks.empty()) {
        const int prim_r = plan_.replica_groups[static_cast<std::size_t>(gi)].replica_ranks[0];
        const int prim_node =
            (prim_r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[prim_r].node_id : 0;
        if (prim_node != my_node) {
          for (int dst_nr : lay.local_node_sec_comm_ranks) {
            std::vector<std::uint8_t> &fbuf = intra_node_forwards[dst_nr];
            fbuf.insert(fbuf.end(), data + pkt_begin, data + pkt_end);
          }
        }
      }
    }
  };

  if (use_cpu_shm) {
    // Under shared memory, each node representative receives at most 1 inter-node packet
    // per distinct remote primary owning a replicated group on `my_node`.
    std::unordered_set<int> expected_bcast_srcs;
    for (std::size_t gi = 0; gi < plan_.replica_groups.size(); ++gi) {
      const LocalNodeGroupLayout &lay = my_node_layouts[gi];
      if (!lay.has_sec_on_my_node || lay.rep_rank_on_my_node != MyProcessorNumber) {
        continue;
      }
      const int prim_r = plan_.replica_groups[gi].replica_ranks[0];
      const int prim_node =
          (prim_r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[prim_r].node_id : 0;
      if (prim_node != my_node) {
        expected_bcast_srcs.insert(prim_r);
      }
    }
    enzo::mpi::known_peer_exchange_p2p<std::uint8_t>(
        peer_sends, static_cast<int>(expected_bcast_srcs.size()), enzo::mpi::Tag::kKnownPeerP2p,
        MPI_COMM_WORLD, [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
          process_absorber_packet(data, len, /*allow_intra_forward=*/false);
        });
  } else {
    enzo::mpi::SparseExchangeNBX<std::uint8_t>(
        peer_sends, enzo::mpi::Tag::kRtOverlayTier2AbsorbersNbx, MPI_COMM_WORLD,
        [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
          process_absorber_packet(data, len, /*allow_intra_forward=*/!world_to_node_rank.empty());
        });
  }

  if (!world_to_node_rank.empty()) {
    // Fan out inter-node slices to peer secondary ranks on this node via node_comm.
    enzo::mpi::SparseExchangeNBX<std::uint8_t>(
        intra_node_forwards, enzo::mpi::Tag::kRtOverlayTier2AbsorbersNodeNbx, mpi_topo.node_comm(),
        [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
          process_absorber_packet(data, len, /*allow_intra_forward=*/false);
        });
  }

  // Step 6: Publish shared-memory writes and materialize borrowed `SubgridMarker` pointers.
  if (use_cpu_shm) {
    cpu_node_arena_.SyncWriteToReaders(mpi_topo.node_comm());
    const char *shm_base = static_cast<const char *>(cpu_node_arena_.base_ptr());
    if (shm_base != nullptr) {
      for (auto &kv : tier2_sec_states_) {
        Tier2SecondaryState &sec = kv.second;
        const auto mask = static_cast<std::uint8_t>(shm_base[sec.shm_meta_offset]);
        sec.has_temp_h2_shield = ((mask & 1u) != 0u);
        sec.has_temp_compton = ((mask & 2u) != 0u);
      }
    }
    // Resolve flattened SubgridMarker IDs once into borrowed host grid* pointers.
    if (need_sm && shm_base != nullptr) {
      for (auto &kv : tier2_sec_states_) {
        Tier2SecondaryState &sec = kv.second;
        const auto *sm_ids = reinterpret_cast<const std::int32_t *>(shm_base + sec.shm_sm_offset);
        for (int c = 0; c < sec.grid_size; ++c) {
          const std::int32_t mfid = sm_ids[c];
          sec.host_subgrid_marker[static_cast<std::size_t>(c)] =
              (mfid >= 0 && mfid < total_grids_) ? flat_grids_[static_cast<std::size_t>(mfid)]
                                                 : nullptr;
        }
        grid *sec_g = flat_grids_[static_cast<std::size_t>(sec.flat_id)];
        if (sec_g != nullptr && sec_g->SubgridMarker == nullptr) {
          sec_g->SubgridMarker = sec.host_subgrid_marker.data();
          sec.borrowed_grid_sm = true;
        }
      }
    }
    // Non-shared CPU fallback: resolve borrowed SubgridMarker pointers from private IDs.
  } else if (!gpu_on && need_sm) {
    for (auto &kv : tier2_sec_states_) {
      Tier2SecondaryState &sec = kv.second;
      for (int c = 0; c < sec.grid_size; ++c) {
        const std::int32_t mfid = sec.host_sm_ids_fallback[static_cast<std::size_t>(c)];
        sec.host_subgrid_marker[static_cast<std::size_t>(c)] =
            (mfid >= 0 && mfid < total_grids_) ? flat_grids_[static_cast<std::size_t>(mfid)]
                                               : nullptr;
      }
      grid *sec_g = flat_grids_[static_cast<std::size_t>(sec.flat_id)];
      if (sec_g != nullptr && sec_g->SubgridMarker == nullptr) {
        sec_g->SubgridMarker = sec.host_subgrid_marker.data();
        sec.borrowed_grid_sm = true;
      }
    }
  }
#endif  // USE_MPI

  sm_broadcast_done_ = true;
#endif  // TRANSFER
  return SUCCESS;
}

// Emits photons for each coalesced emitter in `local_emitters` via ShineCoalescedEmitter.
// Resolves host grids through `flat_grids_` (falling back to `(host_level, host_grid_id)`).
// When active, shards emission across `ReplicaCount(fid)` replicas using `ConeToReplicaTable`
// and this rank's replica slot; otherwise emits only on the grid's owning rank.
int RTLoadBalanceOverlay::EmitSubstepPhotons(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids,
    [[maybe_unused]] const std::vector<CoalescedEmitter> &local_emitters,
    [[maybe_unused]] const enzo_rt::SuperSourceTable *ss_table) {
#ifdef TRANSFER
  ClearPendingGpuEmits();
  const bool try_gpu_direct_emit = !active_ && RadiativeTransferAdaptiveTimestep != FALSE &&
                                   RadiativeTransferSourceRadius == Real(0.0) &&
                                   RadiativeTransferTraceSpectrum == FALSE &&
#if USE_H2II_LOOKUP
                                   !enzo::rt::NeedsH2IIRadiationField() &&
#endif
                                   MorayCanEmitDirectOnGpu();
  if (local_emitters.empty()) {
    if (try_gpu_direct_emit) {
      pending_gpu_emit_active_ = true;
    }
    return SUCCESS;
  }
  struct EmitTask {
    grid *host_g = nullptr;
    int em_idx = -1;
    int fid = -1;
    int r_cnt = 1;
    int my_slot = 0;
    const std::uint8_t *cone_tbl = nullptr;
  };
  static thread_local std::vector<EmitTask> tasks;
  tasks.clear();
  tasks.reserve(local_emitters.size());

  for (int ei = 0; ei < static_cast<int>(local_emitters.size()); ++ei) {
    const CoalescedEmitter &em = local_emitters[static_cast<std::size_t>(ei)];
    grid *host_g = nullptr;
    int fid = em.host_flat_id;
    if (active_ && fid >= 0 && fid < total_grids_) {
      host_g = flat_grids_[static_cast<std::size_t>(fid)];
    } else if (em.host_level >= 0 && em.host_level < MAX_DEPTH_OF_HIERARCHY &&
               em.host_grid_id >= 0 && em.host_grid_id < nGrids[em.host_level]) {
      host_g = Grids[em.host_level][em.host_grid_id]->GridData;
      fid = host_g->GetRTGridFlatID();
    }
    if (host_g == nullptr) {
      continue;
    }
    if (!active_) {
      if (host_g->ReturnProcessorNumber() == MyProcessorNumber) {
        tasks.push_back(EmitTask{host_g, ei, fid, 1, 0, nullptr});
      }
      continue;
    }
    const int r_cnt = ReplicaCount(fid);
    const int my_slot = ReplicaSlotForRank(fid, MyProcessorNumber);
    if (my_slot < 0) {
      continue;
    }
    const std::uint8_t *cone_tbl = (r_cnt > 1) ? ConeToReplicaTable(fid) : nullptr;
    tasks.push_back(EmitTask{host_g, ei, fid, r_cnt, my_slot, cone_tbl});
  }
  if (tasks.empty()) {
    if (try_gpu_direct_emit) {
      pending_gpu_emit_active_ = true;
    }
    return SUCCESS;
  }

  // GPU-direct isotropic emission: build compact MorayGpuEmitBinPOD descriptors (~48 KiB)
  // instead of populating multi-MiB host PhotonPackageSoA arrays across local grids.
  if (try_gpu_direct_emit) {
    bool all_isotropic_valid = true;
    for (const EmitTask &t : tasks) {
      const CoalescedEmitter &em = local_emitters[static_cast<std::size_t>(t.em_idx)];
      if (t.fid < 0 || em.src_type == Beamed) {
        all_isotropic_valid = false;
        break;
      }
    }
    if (all_isotropic_valid) {
      if (tasks.size() > 1u) {
        std::sort(tasks.begin(), tasks.end(), [](const EmitTask &a, const EmitTask &b) {
          if (a.fid != b.fid) {
            return a.fid < b.fid;
          }
          return a.em_idx < b.em_idx;
        });
      }
      pending_gpu_emits_.reserve(tasks.size() * 3u);
      std::int64_t total_rays = 0;
      bool bins_ok = true;
      for (const EmitTask &t : tasks) {
        if (AppendCoalescedEmitterGpuBins(t.fid, local_emitters[static_cast<std::size_t>(t.em_idx)],
                                          ss_table, pending_gpu_emits_, total_rays) == FAIL) {
          ClearPendingGpuEmits();
          return FAIL;
        }
        if (total_rays > 2097152) {
          bins_ok = false;
          break;
        }
      }
      if (bins_ok) {
        pending_gpu_emit_rays_ = static_cast<std::int32_t>(total_rays);
        pending_gpu_emit_active_ = true;
        return SUCCESS;
      }
      ClearPendingGpuEmits();
    }
  }
  if (tasks.size() == 1u) {
    const EmitTask &t = tasks[0];
    return ShineCoalescedEmitter(t.host_g, local_emitters[static_cast<std::size_t>(t.em_idx)],
                                 ss_table, t.r_cnt, t.my_slot, t.cone_tbl);
  }

  // Group emitters by distinct host grid so parallel threads write disjoint grid SoAs with one
  // OpenMP fork/join instead of 200+ nested per-bin fork/joins per RT substep.
  std::sort(tasks.begin(), tasks.end(), [](const EmitTask &a, const EmitTask &b) {
    if (a.host_g != b.host_g) {
      return a.host_g < b.host_g;
    }
    return a.em_idx < b.em_idx;
  });
  static thread_local std::vector<int> grp_off;
  grp_off.clear();
  grp_off.push_back(0);
  for (int i = 1; i < static_cast<int>(tasks.size()); ++i) {
    if (tasks[static_cast<std::size_t>(i)].host_g !=
        tasks[static_cast<std::size_t>(i - 1)].host_g) {
      grp_off.push_back(i);
    }
  }
  grp_off.push_back(static_cast<int>(tasks.size()));
  const int ng = static_cast<int>(grp_off.size()) - 1;
  if (ng <= 1) {
    for (const EmitTask &t : tasks) {
      if (ShineCoalescedEmitter(t.host_g, local_emitters[static_cast<std::size_t>(t.em_idx)],
                                ss_table, t.r_cnt, t.my_slot, t.cone_tbl) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  // Pre-build shared HEALPix direction table once before entering the parallel emitter loop.
  enzo_rt::HealpixRayTable::Instance().EnsureBuilt(RadiativeTransferRaysPerCell);
  const EmitTask *const tasks_ptr = tasks.data();
  const int *const grp_off_ptr = grp_off.data();
  int emit_failed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) reduction(| : emit_failed)
#endif
  for (int gi = 0; gi < ng; ++gi) {
    const int beg = grp_off_ptr[gi];
    const int end = grp_off_ptr[gi + 1];
    for (int ti = beg; ti < end; ++ti) {
      const EmitTask &t = tasks_ptr[ti];
      if (ShineCoalescedEmitter(t.host_g, local_emitters[static_cast<std::size_t>(t.em_idx)],
                                ss_table, t.r_cnt, t.my_slot, t.cone_tbl) == FAIL) {
        emit_failed = 1;
        break;
      }
    }
  }
  if (emit_failed != 0) {
    return FAIL;
  }
#endif
  return SUCCESS;
}

// Populates `out_view` for a CPU Tier-2 secondary replica of `flat_id`. Read-only absorber
// pointers alias `cpu_node_arena_` (or `host_abs_fallback` when shared memory is unavailable);
// write-only rate accumulators alias rank-private zeroed `host_acc_slab`. Returns false if
// inactive or `flat_id` is not a local secondary replica.
bool RTLoadBalanceOverlay::BindSecondaryReplicaCPU([[maybe_unused]] int flat_id,
                                                   Tier2HostReplicaView &out_view) {
  out_view = Tier2HostReplicaView{};
#ifdef TRANSFER
  if (!active_) {
    return false;
  }
  auto it = tier2_sec_states_.find(flat_id);
  if (it == tier2_sec_states_.end()) {
    return false;
  }
  Tier2SecondaryState &sec = it->second;
  const bool use_shm = all_nodes_shared_win_ok_;
  const char *shm_base = use_shm ? static_cast<const char *>(cpu_node_arena_.base_ptr()) : nullptr;
  if (use_shm && shm_base == nullptr) {
    return false;
  }
  const std::size_t gsz = static_cast<std::size_t>(sec.grid_size);

  // Bind read-only absorber fields to the node's shared-memory window (`1x` RAM/node!) or to
  // rank-private fallback storage if `MPI_Win_allocate_shared` fell back on any node.
  auto resolve_abs_ptr = [&](int slot_idx) -> const enzo::Real * {
    if (use_shm) {
      return reinterpret_cast<const enzo::Real *>(
          shm_base + sec.shm_abs_offsets[static_cast<std::size_t>(slot_idx)]);
    }
    return sec.host_abs_fallback.data() + static_cast<std::size_t>(slot_idx) * gsz;
  };
  for (int a = 0; a < sec.n_abs_fields; ++a) {
    const enzo::Real *ptr = resolve_abs_ptr(a);
    const int ft = sec.abs_field_types[static_cast<std::size_t>(a)];
    // Map each active absorber slot index to its corresponding host view pointer.
    if (ft == HIDensity)
      out_view.fields[0] = ptr;
    else if (ft == HeIDensity)
      out_view.fields[1] = ptr;
    else if (ft == HeIIDensity)
      out_view.fields[2] = ptr;
    else if (ft == H2IDensity)
      out_view.fields[3] = ptr;
    else if (ft == HIIDensity)
      out_view.fields[4] = ptr;
    else if (ft == HMDensity)
      out_view.fields[5] = ptr;
    else if (ft == H2IIDensity)
      out_view.fields[6] = ptr;
    else if (ft == ElectronDensity)
      out_view.de_field = ptr;
    else if (ft == Density)
      out_view.density = ptr;
    else if (ft == Metallicity)
      out_view.metal = ptr;
    else if (ft == SNColour)
      out_view.sn_colour = ptr;
    else if (enzo::chem::is_coupled_dust_density(ft))
      out_view.dust[ft - CoupledDustBase] = ptr;
  }
  if (sec.has_temp_h2_shield) {
    out_view.temp_h2_shield = resolve_abs_ptr(sec.n_abs_fields);
  }
  if (sec.has_temp_compton) {
    out_view.temp_compton = resolve_abs_ptr(sec.n_abs_fields + 1);
  }

  // Bind write-only rate accumulators to the node shared-memory arena (zero-copy Tier-2
  // reduction) or rank-private fallback buffers when shared memory is unavailable.
  enzo::Real *const acc_base_ptr =
      use_shm ? reinterpret_cast<enzo::Real *>(const_cast<char *>(shm_base) + sec.shm_acc_offset)
              : sec.host_acc_slab.data();
  for (int k = 0; k < sec.n_acc_fields; ++k) {
    enzo::Real *ptr = acc_base_ptr + static_cast<std::size_t>(k) * gsz;
    const int ft = sec.acc_field_types[static_cast<std::size_t>(k)];
    // Map each accumulator slot index to its corresponding host view pointer.
    if (ft == kphHI)
      out_view.kph[0] = ptr;
    else if (ft == kphHeI)
      out_view.kph[1] = ptr;
    else if (ft == kphHeII)
      out_view.kph[2] = ptr;
    else if (ft == PhotoGamma)
      out_view.gamma = ptr;
    else if (ft == kdissH2I)
      out_view.kdissH2I = ptr;
    else if (ft == kphHM)
      out_view.kphHM = ptr;
    else if (ft == kdissH2II)
      out_view.kdissH2II = ptr;
    else if (ft == FUVRate)
      out_view.fuv_rate = ptr;
    else if (ft == RadPressure0)
      out_view.rpres[0] = ptr;
    else if (ft == RadPressure1)
      out_view.rpres[1] = ptr;
    else if (ft == RadPressure2)
      out_view.rpres[2] = ptr;
    else if (ft == RaySegments)
      out_view.ray_segments = ptr;
  }
  if (use_shm && RadiativeTransferHIIRestrictedTimestep != FALSE) {
    out_view.ifront_mask =
        reinterpret_cast<std::uint8_t *>(const_cast<char *>(shm_base) + sec.shm_ifront_offset);
  } else {
    out_view.ifront_mask = sec.host_ifront_mask.empty() ? nullptr : sec.host_ifront_mask.data();
  }
  out_view.subgrid_marker = sec.host_subgrid_marker.data();
  return true;
#else
  return false;
#endif
}

// Purpose:
//   Binds a GPU Tier-2 secondary replica's device slab, marker, and accumulator slot offsets
//   into `io_dctx` for device Moray ray transport.
//
// Slab Layout:
//   Read-only absorber slots occupy `[0, n_abs_fields)`. Optional trailing temperature fields
//   (`d_temp_h2_shield`, `d_temp_compton`) sit at `n_abs_fields` and `n_abs_fields + 1`.
//   Write-only rate accumulators start at `acc_base = n_abs_fields + 2`.
//
// Algorithm Steps:
//   Step 1: Verify overlay activity, secondary state entry, and non-empty device slab.
//   Step 2: Populate residency flags, padded `field_stride`, and marker/I-front pointers.
//   Step 3: Reset and bind absorber slot indices plus optional trailing temperature pointers.
//   Step 4: Reset and bind write-only accumulator slot indices starting at `acc_base`.
//
// Residency Invariant:
//   Sets `is_secondary_replica = 1` and `kSubgridMarkerHasSlab`; returns false if unbound.
bool RTLoadBalanceOverlay::BindSecondaryReplicaGPU(
    [[maybe_unused]] int flat_id, [[maybe_unused]] enzo_rt::RTDeviceGridCtx &io_dctx) {
#ifdef TRANSFER
  // Step 1: Verify overlay activity, secondary state entry, and allocated device slab.
  if (!active_) {
    return false;
  }
  auto it = tier2_sec_states_.find(flat_id);
  if (it == tier2_sec_states_.end()) {
    return false;
  }
  Tier2SecondaryState &sec = it->second;
  if (sec.d_slab.empty()) {
    return false;
  }

  // Step 2: Populate residency flags, padded stride, and device marker/I-front pointers.
  io_dctx.is_local = 1;
  io_dctx.is_secondary_replica = 1;
  io_dctx.valid = 1;
  io_dctx.field_stride = static_cast<std::int64_t>(sec.d_field_stride);
  io_dctx.d_baryon_slab = sec.d_slab.as<enzo::Real>();
  io_dctx.all_self_marker = enzo_rt::kSubgridMarkerHasSlab;
  io_dctx.d_subgrid_marker = sec.d_subgrid_marker.as<std::int32_t>();
  io_dctx.d_ifront_mask = sec.d_ifront_mask.as<std::uint8_t>();

  // Step 3: Reset and assign absorber slot indices in `[0, n_abs_fields)`.
  io_dctx.f_dens = -1;
  io_dctx.f_hi = -1;
  io_dctx.f_hei = -1;
  io_dctx.f_heii = -1;
  io_dctx.f_h2i = -1;
  io_dctx.f_hii = -1;
  io_dctx.f_hm = -1;
  io_dctx.f_h2ii = -1;
  io_dctx.f_de = -1;
  io_dctx.f_metal = -1;
  io_dctx.f_sn_colour = -1;
  for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
    io_dctx.f_dust[di] = -1;
  }
  for (int a = 0; a < sec.n_abs_fields; ++a) {
    const int ft = sec.abs_field_types[static_cast<std::size_t>(a)];
    const auto sl = static_cast<std::int16_t>(a);
    if (ft == HIDensity)
      io_dctx.f_hi = sl;
    else if (ft == HeIDensity)
      io_dctx.f_hei = sl;
    else if (ft == HeIIDensity)
      io_dctx.f_heii = sl;
    else if (ft == H2IDensity)
      io_dctx.f_h2i = sl;
    else if (ft == HIIDensity)
      io_dctx.f_hii = sl;
    else if (ft == HMDensity)
      io_dctx.f_hm = sl;
    else if (ft == H2IIDensity)
      io_dctx.f_h2ii = sl;
    else if (ft == ElectronDensity)
      io_dctx.f_de = sl;
    else if (ft == Density)
      io_dctx.f_dens = sl;
    else if (ft == Metallicity)
      io_dctx.f_metal = sl;
    else if (ft == SNColour)
      io_dctx.f_sn_colour = sl;
    else if (enzo::chem::is_coupled_dust_density(ft))
      io_dctx.f_dust[ft - CoupledDustBase] = sl;
  }

  // Bind trailing optional temperature slots immediately after read-only absorbers.
  const std::size_t stride = static_cast<std::size_t>(sec.d_field_stride);
  io_dctx.d_temp_h2_shield =
      sec.has_temp_h2_shield
          ? (io_dctx.d_baryon_slab + static_cast<std::size_t>(sec.n_abs_fields) * stride)
          : nullptr;
  io_dctx.d_temp_compton =
      sec.has_temp_compton
          ? (io_dctx.d_baryon_slab + static_cast<std::size_t>(sec.n_abs_fields + 1) * stride)
          : nullptr;

  // Step 4: Reset and assign write-only accumulator slots starting at `n_abs_fields + 2`.
  io_dctx.f_kph0 = -1;
  io_dctx.f_kph1 = -1;
  io_dctx.f_kph2 = -1;
  io_dctx.f_gamma = -1;
  io_dctx.f_kdissH2I = -1;
  io_dctx.f_kphHM = -1;
  io_dctx.f_kdissH2II = -1;
  io_dctx.f_rpres0 = -1;
  io_dctx.f_rpres1 = -1;
  io_dctx.f_rpres2 = -1;
  io_dctx.f_ray_seg = -1;
  io_dctx.f_fuv_rate = -1;
  const int acc_base = sec.n_abs_fields + 2;
  for (int k = 0; k < sec.n_acc_fields; ++k) {
    const int ft = sec.acc_field_types[static_cast<std::size_t>(k)];
    const auto sl = static_cast<std::int16_t>(acc_base + k);
    // Map each write-only accumulator slot index to its corresponding device context slot.
    if (ft == kphHI)
      io_dctx.f_kph0 = sl;
    else if (ft == kphHeI)
      io_dctx.f_kph1 = sl;
    else if (ft == kphHeII)
      io_dctx.f_kph2 = sl;
    else if (ft == PhotoGamma)
      io_dctx.f_gamma = sl;
    else if (ft == kdissH2I)
      io_dctx.f_kdissH2I = sl;
    else if (ft == kphHM)
      io_dctx.f_kphHM = sl;
    else if (ft == kdissH2II)
      io_dctx.f_kdissH2II = sl;
    else if (ft == FUVRate)
      io_dctx.f_fuv_rate = sl;
    else if (ft == RadPressure0)
      io_dctx.f_rpres0 = sl;
    else if (ft == RadPressure1)
      io_dctx.f_rpres1 = sl;
    else if (ft == RadPressure2)
      io_dctx.f_rpres2 = sl;
    else if (ft == RaySegments)
      io_dctx.f_ray_seg = sl;
  }
  return true;
#else
  return false;
#endif
}

// Accumulates touch flags (`ray_touched`, `kdiss_touched`) and `ray_segments` for a Tier-2
// secondary replica, and bitwise-ORs any CPU ionization-front mask bytes into
// `host_ifront_mask`.
void RTLoadBalanceOverlay::NoteSecondaryReplicaTouched(int flat_id, bool ray_touched,
                                                       bool kdiss_touched,
                                                       std::uint64_t ray_segments,
                                                       const std::uint8_t *cpu_ifront_or,
                                                       int grid_size) {
  auto it = tier2_sec_states_.find(flat_id);
  if (it == tier2_sec_states_.end()) {
    return;
  }
  Tier2SecondaryState &sec = it->second;
  if (ray_touched) {
    sec.ray_touched = true;
  }
  if (kdiss_touched) {
    sec.kdiss_touched = true;
  }
  sec.ray_segments += ray_segments;
  if (cpu_ifront_or != nullptr) {
    std::uint8_t *dst_if = nullptr;
    int cap_if = 0;
    if (all_nodes_shared_win_ok_ && cpu_node_arena_.base_ptr() != nullptr) {
      dst_if = reinterpret_cast<std::uint8_t *>(static_cast<char *>(cpu_node_arena_.base_ptr()) +
                                                sec.shm_ifront_offset);
      cap_if = sec.grid_size;
    } else if (!sec.host_ifront_mask.empty()) {
      dst_if = sec.host_ifront_mask.data();
      cap_if = static_cast<int>(sec.host_ifront_mask.size());
    }
    if (dst_if != nullptr) {
      const int n = std::min(grid_size, cap_if);
      for (int i = 0; i < n; ++i) {
        dst_if[i] |= cpu_ifront_or[i];
      }
    }
  }
}

// Purpose:
//   Reduces all Tier-2 secondary replica rate accumulators, ionization-front masks, touch
//   flags, and ray-segment counts back onto each group's primary rank (`slot 0`) after ray
//   transport completes for a substep.
//
// Determinism & Reduction Topology:
//   Uses a two-stage hierarchical NBX reduction on multi-node runs: remote-node secondaries
//   first pre-reduce onto one representative rank per node (`kRtOverlayTier2RatesNodeNbx`),
//   sending only one aggregated payload per super-grid over the inter-node fabric
//   (`kRtOverlayTier2RatesNbx`). Contributions are sorted by `(flat_id, replica_slot)` before
//   summation so floating-point accumulation order is independent of MPI arrival order.
//
// Algorithm Steps:
//   Step 1: Return early if inactive/unreplicated; build `world_to_node_rank` map on nodes.
//   Step 2: Define compact `IncomingReplicaContrib` wire pack/unpack closures (omitting array
//           payloads for untouched replicas).
//   Step 3: Collect GPU/CPU touch flags, pack tight interior accumulators and I-front masks,
//           and route each replica to its remote-node leader or directly to `primary_proc`.
//   Step 4: Stage A intra-node pre-reduction sorted by `(flat_id, replica_slot)`.
//   Step 5: Stage B inter-node NBX gather, deterministic sort, and accumulation into primary
//           grid buffers (calling `RequireOnDevice` on GPU even if slot 0 emitted 0 rays).
//
// Collective / Residency Invariants:
//   Collective over `MPI_COMM_WORLD` (and `mpi_topo.node_comm()` when enabled).
int RTLoadBalanceOverlay::ReduceTier2ReplicasAfterTransport(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids,
    [[maybe_unused]] bool gpu_transport_used, [[maybe_unused]] std::uint8_t *h_gpu_gt,
    [[maybe_unused]] std::uint8_t *h_gpu_kt, [[maybe_unused]] enzo_rt::RTDeviceGridCtx *h_dctx,
    [[maybe_unused]] std::vector<std::uint8_t> *cpu_primary_ifront_masks,
    [[maybe_unused]] const int *cpu_primary_ifront_offsets) {
#ifdef TRANSFER
  if (!active_ || !plan_.has_tier2_replicas) {
    return SUCCESS;
  }

#ifdef USE_MPI
  // Step 1: Detect multi-node layout and map world ranks to `node_comm` ranks for Stage A.
  const bool track_ifront = (RadiativeTransferHIIRestrictedTimestep != FALSE);
  const auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const auto &hw_topo = enzo::topo::DiscoverHardwareTopology();
  const int my_node = (MyProcessorNumber < static_cast<int>(hw_topo.ranks.size()))
                          ? hw_topo.ranks[MyProcessorNumber].node_id
                          : mpi_topo.node_id();
  const bool use_node_leader_reduce = (mpi_topo.num_nodes() > 1 && mpi_topo.node_size() > 1 &&
                                       mpi_topo.node_comm() != MPI_COMM_NULL);
  const std::vector<int> kEmptyWorldToNode;
  const std::vector<int> &world_to_node_rank =
      use_node_leader_reduce ? GetCachedWorldToNodeRank(mpi_topo) : kEmptyWorldToNode;

  // Step 2: Compact wire container and serialization helpers for replica rate reductions.
  struct IncomingReplicaContrib {
    int flat_id = -1;
    int replica_slot = 0;
    int primary_proc = 0;
    bool ray_touched = false;
    bool kdiss_touched = false;
    std::uint64_t ray_segments = 0;
    int n_acc = 0;
    int act = 0;
    std::vector<enzo::Real> tight_acc;
    std::vector<std::uint8_t> tight_ifront;
  };

  auto append_contrib_to_buf = [&](std::vector<std::uint8_t> &buf,
                                   const IncomingReplicaContrib &c) {
    enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(c.flat_id));
    enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(c.replica_slot));
    enzo::staging::append_pod_bytes<std::uint8_t>(buf,
                                                  static_cast<std::uint8_t>(c.ray_touched ? 1 : 0));
    enzo::staging::append_pod_bytes<std::uint8_t>(
        buf, static_cast<std::uint8_t>(c.kdiss_touched ? 1 : 0));
    enzo::staging::append_pod_bytes<std::uint64_t>(buf, c.ray_segments);
    enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(c.n_acc));
    enzo::staging::append_pod_bytes<std::int32_t>(buf, static_cast<std::int32_t>(c.act));
    if (c.ray_touched || c.kdiss_touched) {
      enzo::staging::append_array_bytes(buf, c.tight_acc.data(), c.tight_acc.size());
      if (track_ifront) {
        enzo::staging::append_array_bytes(buf, c.tight_ifront.data(), c.tight_ifront.size());
      }
    }
  };

  auto parse_contribs_from_buf = [&](const std::uint8_t *data, std::size_t len,
                                     std::vector<IncomingReplicaContrib> &out_list) {
    // Decode variable-length contribution records; untouched entries carry header bytes only.
    std::size_t cur = 0;
    while (cur + 4 * sizeof(std::int32_t) + 2 + sizeof(std::uint64_t) <= len) {
      IncomingReplicaContrib c{};
      c.flat_id = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      c.replica_slot =
          static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      c.ray_touched = (enzo::staging::read_pod_bytes<std::uint8_t>(data, cur, len) != 0);
      c.kdiss_touched = (enzo::staging::read_pod_bytes<std::uint8_t>(data, cur, len) != 0);
      c.ray_segments = enzo::staging::read_pod_bytes<std::uint64_t>(data, cur, len);
      c.n_acc = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      c.act = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
      if (c.ray_touched || c.kdiss_touched) {
        const std::size_t n_reals =
            static_cast<std::size_t>(c.n_acc) * static_cast<std::size_t>(c.act);
        c.tight_acc.resize(n_reals);
        std::memcpy(c.tight_acc.data(), data + cur, n_reals * sizeof(enzo::Real));
        cur += n_reals * sizeof(enzo::Real);
        if (track_ifront) {
          c.tight_ifront.resize(static_cast<std::size_t>(c.act));
          std::memcpy(c.tight_ifront.data(), data + cur, static_cast<std::size_t>(c.act));
          cur += static_cast<std::size_t>(c.act);
        }
      }
      out_list.push_back(std::move(c));
    }
  };

  // Step 3: Pack each local secondary replica's rate payload and select its reduction target.
  std::map<int, std::vector<std::uint8_t>> peer_sends;
  std::map<int, std::vector<std::uint8_t>> intra_node_sends;
  std::vector<IncomingReplicaContrib> node_leader_local;
  std::vector<std::uint8_t> h_full_if;

  const bool use_shm_zero_copy =
      (!gpu_transport_used && all_nodes_shared_win_ok_ && cpu_node_arena_.base_ptr() != nullptr);

  std::array<int, kMaxTier2SlotCap> abs_ft{}, acc_ft{};
  int n_abs = 0, n_acc_ref = 0;
  select_tier2_fields(canonical_ft_.data(), canonical_nbf_, abs_ft, n_abs, acc_ft, n_acc_ref);

  if (use_shm_zero_copy) {
    // Publish per-secondary touch metadata into shared memory before node barrier.
    char *const shm_base = static_cast<char *>(cpu_node_arena_.base_ptr());
    for (auto &kv : tier2_sec_states_) {
      const Tier2SecondaryState &sec = kv.second;
      ShmReplicaRedMeta m{};
      m.ray_touched = sec.ray_touched ? 1u : 0u;
      m.kdiss_touched = sec.kdiss_touched ? 1u : 0u;
      m.ray_segments = sec.ray_segments;
      std::memcpy(shm_base + sec.shm_red_meta_offset, &m, sizeof(m));
    }
    cpu_node_arena_.SyncWriteToReaders(mpi_topo.node_comm());

    // Zero-copy intra-node reduction directly from shared memory: same-node primaries sum
    // directly into BaryonField (0 MPI); remote-node leaders pack 1 aggregated payload/group.
    std::vector<std::size_t> my_shm_lays;
    my_shm_lays.reserve(tier2_shm_layouts_.size());
    for (std::size_t li = 0; li < tier2_shm_layouts_.size(); ++li) {
      const Tier2ShmGroupLayout &lay = tier2_shm_layouts_[li];
      if (lay.local_sec_slots.empty()) {
        continue;
      }
      if (lay.primary_proc == MyProcessorNumber ||
          (lay.prim_node != my_node && lay.rep_rank_on_my_node == MyProcessorNumber)) {
        my_shm_lays.push_back(li);
      }
    }
    const int n_my_lays = static_cast<int>(my_shm_lays.size());
    std::vector<IncomingReplicaContrib> my_aggs(static_cast<std::size_t>(n_my_lays));
    std::vector<std::uint8_t> has_agg(static_cast<std::size_t>(n_my_lays), 0);

#ifdef _OPENMP
#pragma omp parallel for if (n_my_lays > 1) schedule(dynamic, 1)
#endif
    for (int mi = 0; mi < n_my_lays; ++mi) {
      const Tier2ShmGroupLayout &lay =
          tier2_shm_layouts_[my_shm_lays[static_cast<std::size_t>(mi)]];
      const std::size_t gsz = static_cast<std::size_t>(lay.grid_size);
      const std::size_t act = static_cast<std::size_t>(lay.active_cells);
      // Collect active same-node secondary slots before summing into primary BaryonField.
      if (lay.primary_proc == MyProcessorNumber) {
        grid *g = flat_grids_[static_cast<std::size_t>(lay.flat_id)];
        int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        const int nbf = g->ReturnNumberOfBaryonFields();
        g->ReturnFieldType(ft);
        std::array<int, kMaxTier2SlotCap> acc_slots{};
        const int nk_eff = std::min(lay.n_acc_fields, n_acc_ref);
        for (int k = 0; k < nk_eff; ++k) {
          acc_slots[static_cast<std::size_t>(k)] =
              FindField(acc_ft[static_cast<std::size_t>(k)], ft, nbf);
        }
        const int if_off = (track_ifront && cpu_primary_ifront_masks != nullptr &&
                            cpu_primary_ifront_offsets != nullptr)
                               ? cpu_primary_ifront_offsets[lay.flat_id]
                               : -1;
        std::vector<std::size_t> active_slots;
        active_slots.reserve(lay.local_sec_slots.size());
        for (std::size_t si = 0; si < lay.local_sec_slots.size(); ++si) {
          const Tier2ShmSecSlot &ss = lay.local_sec_slots[si];
          ShmReplicaRedMeta m{};
          std::memcpy(&m, shm_base + ss.red_meta_offset, sizeof(m));
          g->AddRTRaySegmentsLastStep(m.ray_segments);
          if (m.ray_touched == 0 && m.kdiss_touched == 0) {
            continue;
          }
          if (m.ray_touched != 0) {
            g->SetRadiation(TRUE);
            g->RTFieldsDirty = TRUE;
          }
          if (m.kdiss_touched != 0) {
            g->MarkKdissH2IDirty();
          }
          active_slots.push_back(si);
        }
        // Sum active same-node secondary accumulator slabs directly into primary BaryonField.
        // Fuse all active_slots per active row so primary BaryonField is read/written once.
        if (!active_slots.empty()) {
          const int n_act_slots = static_cast<int>(active_slots.size());
          const int nx = lay.active_dims[0];
          const int ny = lay.active_dims[1];
          const int nz = lay.active_dims[2];
          const std::size_t d0 = static_cast<std::size_t>(lay.dims[0]);
          const std::size_t d1 = static_cast<std::size_t>(lay.dims[1]);
#ifdef _OPENMP
#pragma omp parallel for if (n_my_lays == 1 && nk_eff >= 2) schedule(static)
#endif
          for (int k = 0; k < nk_eff; ++k) {
            const int sl = acc_slots[static_cast<std::size_t>(k)];
            if (sl < 0 || g->BaryonField[sl] == nullptr) {
              continue;
            }
            if (n_act_slots == 1) {
              const Tier2ShmSecSlot &ss = lay.local_sec_slots[active_slots[0]];
              const auto *src_acc = reinterpret_cast<const enzo::Real *>(shm_base + ss.acc_offset);
              enzo::staging::add_padded_interior_3d(src_acc + static_cast<std::size_t>(k) * gsz,
                                                    lay.dims, lay.start_idx, lay.active_dims,
                                                    g->BaryonField[sl]);
            } else {
              const enzo::Real *src_ptrs[64];
              const int n_use = std::min(n_act_slots, 64);
              for (int s = 0; s < n_use; ++s) {
                const Tier2ShmSecSlot &ss =
                    lay.local_sec_slots[active_slots[static_cast<std::size_t>(s)]];
                src_ptrs[s] = reinterpret_cast<const enzo::Real *>(shm_base + ss.acc_offset) +
                              static_cast<std::size_t>(k) * gsz;
              }
              enzo::Real *const dst_f = g->BaryonField[sl];
              // Accumulate 4 replica pointers at a time per active x-row to minimize BaryonField traffic.
              for (int kz = 0; kz < nz; ++kz) {
                const std::size_t gk = static_cast<std::size_t>(lay.start_idx[2] + kz) * d1;
                for (int jy = 0; jy < ny; ++jy) {
                  const std::size_t off =
                      (gk + static_cast<std::size_t>(lay.start_idx[1] + jy)) * d0 +
                      static_cast<std::size_t>(lay.start_idx[0]);
                  enzo::RestrictPtr<enzo::Real> dst_row = dst_f + off;
                  int s = 0;
                  for (; s + 4 <= n_use; s += 4) {
                    enzo::RestrictPtr<const enzo::Real> p0 = src_ptrs[s] + off;
                    enzo::RestrictPtr<const enzo::Real> p1 = src_ptrs[s + 1] + off;
                    enzo::RestrictPtr<const enzo::Real> p2 = src_ptrs[s + 2] + off;
                    enzo::RestrictPtr<const enzo::Real> p3 = src_ptrs[s + 3] + off;
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int ix = 0; ix < nx; ++ix) {
                      dst_row[ix] += (p0[ix] + p1[ix]) + (p2[ix] + p3[ix]);
                    }
                  }
                  for (; s < n_use; ++s) {
                    enzo::RestrictPtr<const enzo::Real> ps = src_ptrs[s] + off;
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int ix = 0; ix < nx; ++ix) {
                      dst_row[ix] += ps[ix];
                    }
                  }
                }
              }
              for (int s = n_use; s < n_act_slots; ++s) {
                const Tier2ShmSecSlot &ss =
                    lay.local_sec_slots[active_slots[static_cast<std::size_t>(s)]];
                const auto *src_acc =
                    reinterpret_cast<const enzo::Real *>(shm_base + ss.acc_offset);
                enzo::staging::add_padded_interior_3d(src_acc + static_cast<std::size_t>(k) * gsz,
                                                      lay.dims, lay.start_idx, lay.active_dims,
                                                      dst_f);
              }
            }
          }
          // Merge per-replica ionization-front bitmasks into the primary grid mask.
          if (if_off >= 0 && static_cast<std::size_t>(if_off + lay.grid_size) <=
                                 cpu_primary_ifront_masks->size()) {
            for (std::size_t si : active_slots) {
              const Tier2ShmSecSlot &ss = lay.local_sec_slots[si];
              const auto *src_if =
                  reinterpret_cast<const std::uint8_t *>(shm_base + ss.ifront_offset);
              enzo::staging::or_padded_u8_interior_3d(src_if, lay.dims, lay.start_idx,
                                                      lay.active_dims,
                                                      cpu_primary_ifront_masks->data() + if_off);
            }
          }
        }
      } else {
        // Remote-node leader aggregates same-node secondaries into one tight payload.
        IncomingReplicaContrib &agg = my_aggs[static_cast<std::size_t>(mi)];
        agg.flat_id = lay.flat_id;
        agg.replica_slot = lay.local_sec_slots.front().replica_slot;
        agg.primary_proc = lay.primary_proc;
        agg.n_acc = lay.n_acc_fields;
        agg.act = lay.active_cells;
        bool any_payload = false;
        for (const Tier2ShmSecSlot &ss : lay.local_sec_slots) {
          ShmReplicaRedMeta m{};
          std::memcpy(&m, shm_base + ss.red_meta_offset, sizeof(m));
          agg.ray_segments += m.ray_segments;
          if (m.ray_touched == 0 && m.kdiss_touched == 0) {
            continue;
          }
          agg.ray_touched = agg.ray_touched || (m.ray_touched != 0);
          agg.kdiss_touched = agg.kdiss_touched || (m.kdiss_touched != 0);
          const auto *src_acc = reinterpret_cast<const enzo::Real *>(shm_base + ss.acc_offset);
          // Unpack first touched secondary via pack_subbox_3d; accumulate subsequent ones.
          if (!any_payload) {
            agg.tight_acc.resize(static_cast<std::size_t>(lay.n_acc_fields) * act);
            for (int k = 0; k < lay.n_acc_fields; ++k) {
              enzo::staging::pack_subbox_3d(
                  src_acc + static_cast<std::size_t>(k) * gsz, lay.dims, lay.start_idx,
                  lay.active_dims, agg.tight_acc.data() + static_cast<std::size_t>(k) * act);
            }
            if (track_ifront) {
              agg.tight_ifront.resize(act);
              const auto *src_if =
                  reinterpret_cast<const std::uint8_t *>(shm_base + ss.ifront_offset);
              enzo::staging::pack_subbox_3d(src_if, lay.dims, lay.start_idx, lay.active_dims,
                                            agg.tight_ifront.data());
            }
            any_payload = true;
          } else {
            for (int k = 0; k < lay.n_acc_fields; ++k) {
              enzo::staging::add_padded_to_tight_3d(
                  src_acc + static_cast<std::size_t>(k) * gsz, lay.dims, lay.start_idx,
                  lay.active_dims, agg.tight_acc.data() + static_cast<std::size_t>(k) * act);
            }
            if (track_ifront) {
              const auto *src_if =
                  reinterpret_cast<const std::uint8_t *>(shm_base + ss.ifront_offset);
              enzo::staging::or_padded_u8_to_tight_3d(src_if, lay.dims, lay.start_idx,
                                                      lay.active_dims, agg.tight_ifront.data());
            }
          }
        }
        has_agg[static_cast<std::size_t>(mi)] = 1;
      }
    }
    for (int mi = 0; mi < n_my_lays; ++mi) {
      if (has_agg[static_cast<std::size_t>(mi)] != 0) {
        const IncomingReplicaContrib &agg = my_aggs[static_cast<std::size_t>(mi)];
        append_contrib_to_buf(peer_sends[agg.primary_proc], agg);
      }
    }
    // Synchronize before any secondary rank can clear its shared-memory slab next substep.
    cpu_node_arena_.SyncWriteToReaders(mpi_topo.node_comm());
  } else {
    for (auto &kv : tier2_sec_states_) {
      Tier2SecondaryState &sec = kv.second;
      const int fid = sec.flat_id;
      if (gpu_transport_used) {
        if (h_gpu_gt != nullptr && h_gpu_gt[fid] != 0) {
          sec.ray_touched = true;
        }
        if (h_gpu_kt != nullptr && h_gpu_kt[fid] != 0) {
          sec.kdiss_touched = true;
        }
      }

      IncomingReplicaContrib my_c{};
      my_c.flat_id = fid;
      my_c.replica_slot = sec.replica_slot;
      my_c.primary_proc = sec.primary_proc;
      my_c.ray_touched = sec.ray_touched;
      my_c.kdiss_touched = sec.kdiss_touched;
      my_c.ray_segments = sec.ray_segments;
      my_c.n_acc = sec.n_acc_fields;
      my_c.act = sec.active_cells;

      const bool has_payload = (sec.ray_touched || sec.kdiss_touched);
      if (has_payload) {
        const std::size_t act = static_cast<std::size_t>(sec.active_cells);
        my_c.tight_acc.assign(static_cast<std::size_t>(sec.n_acc_fields) * act, enzo::Real(0));
        if (track_ifront) {
          my_c.tight_ifront.assign(act, 0);
        }

        if (gpu_transport_used && !sec.d_slab.empty()) {
          // Pack tight interior accumulators on device before downloading to host wire buffer.
          enzo::staging::ScopedTypedStage<enzo::Real> stg(my_c.tight_acc.size());
          enzo::Real *d_tight = stg.device_ptr();
          const enzo::Real *d_base = sec.d_slab.as<const enzo::Real>();
          const std::size_t stride = static_cast<std::size_t>(sec.d_field_stride);
          const int acc_base = sec.n_abs_fields + 2;
          for (int k = 0; k < sec.n_acc_fields; ++k) {
            enzo::staging::device_pack_subbox_3d(
                d_base + static_cast<std::size_t>(acc_base + k) * stride,
                d_tight + static_cast<std::size_t>(k) * act, sec.dims[0], sec.dims[1],
                sec.start_idx[0], sec.start_idx[1], sec.start_idx[2], sec.active_dims[0],
                sec.active_dims[1], sec.active_dims[2]);
          }
          stg.download_to(my_c.tight_acc.data(), my_c.tight_acc.size(), 0,
                          enzo::target::FieldGroupIndex::kRtFields);

          if (track_ifront && !sec.d_ifront_mask.empty()) {
            h_full_if.assign(static_cast<std::size_t>(sec.grid_size), 0);
            sec.d_ifront_mask.download_to(h_full_if.data(), static_cast<std::size_t>(sec.grid_size),
                                          0, enzo::target::FieldGroupIndex::kRtFields);
            enzo::staging::pack_subbox_3d(h_full_if.data(), sec.dims, sec.start_idx,
                                          sec.active_dims, my_c.tight_ifront.data());
          }
        } else {
          const std::size_t gsz = static_cast<std::size_t>(sec.grid_size);
          for (int k = 0; k < sec.n_acc_fields; ++k) {
            enzo::staging::pack_subbox_3d(
                sec.host_acc_slab.data() + static_cast<std::size_t>(k) * gsz, sec.dims,
                sec.start_idx, sec.active_dims,
                my_c.tight_acc.data() + static_cast<std::size_t>(k) * act);
          }
          if (track_ifront && !sec.host_ifront_mask.empty()) {
            enzo::staging::pack_subbox_3d(sec.host_ifront_mask.data(), sec.dims, sec.start_idx,
                                          sec.active_dims, my_c.tight_ifront.data());
          }
        }
      }

      // Pick the lowest secondary replica on this remote node as the Stage-A aggregator.
      int remote_node_rep = -1;
      if (use_node_leader_reduce && sec.group_idx >= 0 &&
          static_cast<std::size_t>(sec.group_idx) < plan_.replica_groups.size()) {
        const int prim_node = (sec.primary_proc < static_cast<int>(hw_topo.ranks.size()))
                                  ? hw_topo.ranks[sec.primary_proc].node_id
                                  : 0;
        if (my_node != prim_node) {
          const RTReplicaGroupPlan &grp =
              plan_.replica_groups[static_cast<std::size_t>(sec.group_idx)];
          for (int s = 1; s < grp.num_replicas; ++s) {
            const int r = grp.replica_ranks[static_cast<std::size_t>(s)];
            const int r_node =
                (r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[r].node_id : 0;
            if (r_node == my_node) {
              remote_node_rep = r;
              break;
            }
          }
        }
      }

      if (remote_node_rep >= 0 && remote_node_rep < NumberOfProcessors &&
          world_to_node_rank[static_cast<std::size_t>(remote_node_rep)] >= 0) {
        if (remote_node_rep == MyProcessorNumber) {
          node_leader_local.push_back(std::move(my_c));
        } else {
          const int dst_nr = world_to_node_rank[static_cast<std::size_t>(remote_node_rep)];
          append_contrib_to_buf(intra_node_sends[dst_nr], my_c);
        }
      } else {
        append_contrib_to_buf(peer_sends[sec.primary_proc], my_c);
      }
    }

    // Step 4 (Stage A): Intra-node reduction onto remote-node leaders so each remote node sends
    // ONLY 1 aggregated reduction message per super-grid over inter-node fabric!
    if (use_node_leader_reduce) {
      enzo::mpi::SparseExchangeNBX<std::uint8_t>(
          intra_node_sends, enzo::mpi::Tag::kRtOverlayTier2RatesNodeNbx, mpi_topo.node_comm(),
          [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
            parse_contribs_from_buf(data, len, node_leader_local);
          });
      if (!node_leader_local.empty()) {
        std::sort(node_leader_local.begin(), node_leader_local.end(),
                  [](const IncomingReplicaContrib &a, const IncomingReplicaContrib &b) {
                    if (a.flat_id != b.flat_id)
                      return a.flat_id < b.flat_id;
                    return a.replica_slot < b.replica_slot;
                  });
        std::size_t i = 0;
        while (i < node_leader_local.size()) {
          IncomingReplicaContrib agg = std::move(node_leader_local[i]);
          const int gidx = plan_.replica_group_index[static_cast<std::size_t>(agg.flat_id)];
          agg.primary_proc =
              (gidx >= 0) ? plan_.replica_groups[static_cast<std::size_t>(gidx)].replica_ranks[0]
                          : plan_.primary_proc[static_cast<std::size_t>(agg.flat_id)];
          const std::size_t n_reals =
              static_cast<std::size_t>(agg.n_acc) * static_cast<std::size_t>(agg.act);
          if ((agg.ray_touched || agg.kdiss_touched) && agg.tight_acc.empty()) {
            agg.tight_acc.assign(n_reals, enzo::Real(0));
            if (track_ifront) {
              agg.tight_ifront.assign(static_cast<std::size_t>(agg.act), 0);
            }
          }
          ++i;
          // Sum segment counts and rates, and OR I-front masks, across matching `flat_id`.
          while (i < node_leader_local.size() && node_leader_local[i].flat_id == agg.flat_id) {
            const IncomingReplicaContrib &nxt = node_leader_local[i];
            agg.ray_segments += nxt.ray_segments;
            if (nxt.ray_touched || nxt.kdiss_touched) {
              if (!agg.ray_touched && !agg.kdiss_touched) {
                agg.tight_acc = nxt.tight_acc;
                agg.tight_ifront = nxt.tight_ifront;
              } else {
                for (std::size_t u = 0; u < n_reals && u < nxt.tight_acc.size(); ++u) {
                  agg.tight_acc[u] += nxt.tight_acc[u];
                }
                if (track_ifront) {
                  for (std::size_t u = 0;
                       u < agg.tight_ifront.size() && u < nxt.tight_ifront.size(); ++u) {
                    agg.tight_ifront[u] |= nxt.tight_ifront[u];
                  }
                }
              }
              agg.ray_touched = agg.ray_touched || nxt.ray_touched;
              agg.kdiss_touched = agg.kdiss_touched || nxt.kdiss_touched;
            }
            ++i;
          }
          append_contrib_to_buf(peer_sends[agg.primary_proc], agg);
        }
      }
    }
  }  // end else (!use_shm_zero_copy)

  // Step 5 (Stage B): Gather reduced payloads onto each super-grid's `primary_proc`.
  std::vector<IncomingReplicaContrib> recvd;
  if (use_shm_zero_copy) {
    std::unordered_set<int> expected_remote_leaders;
    for (const RTReplicaGroupPlan &grp : plan_.replica_groups) {
      if (grp.num_replicas <= 1 || grp.replica_ranks[0] != MyProcessorNumber) {
        continue;
      }
      std::unordered_set<int> seen_nodes;
      seen_nodes.insert(my_node);
      for (int s = 1; s < grp.num_replicas; ++s) {
        const int r = grp.replica_ranks[static_cast<std::size_t>(s)];
        const int r_node =
            (r < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[r].node_id : 0;
        if (seen_nodes.insert(r_node).second) {
          expected_remote_leaders.insert(r);
        }
      }
    }
    enzo::mpi::known_peer_exchange_p2p<std::uint8_t>(
        peer_sends, static_cast<int>(expected_remote_leaders.size()), enzo::mpi::Tag::kKnownPeerP2p,
        MPI_COMM_WORLD, [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
          parse_contribs_from_buf(data, len, recvd);
        });
  } else {
    enzo::mpi::SparseExchangeNBX<std::uint8_t>(
        peer_sends, enzo::mpi::Tag::kRtOverlayTier2RatesNbx, MPI_COMM_WORLD,
        [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
          parse_contribs_from_buf(data, len, recvd);
        });
  }

  if (recvd.empty()) {
    return SUCCESS;
  }

  // Deterministic summation order `(flat_id, replica_slot = 1 .. R_g - 1)` across MPI arrivals!
  std::sort(recvd.begin(), recvd.end(),
            [](const IncomingReplicaContrib &a, const IncomingReplicaContrib &b) {
              if (a.flat_id != b.flat_id)
                return a.flat_id < b.flat_id;
              return a.replica_slot < b.replica_slot;
            });

  for (const IncomingReplicaContrib &c : recvd) {
    grid *g = flat_grids_[static_cast<std::size_t>(c.flat_id)];
    g->AddRTRaySegmentsLastStep(c.ray_segments);
    if (!c.ray_touched && !c.kdiss_touched) {
      continue;
    }

    if (c.ray_touched) {
      g->SetRadiation(TRUE);
      g->RTFieldsDirty = TRUE;
      if (h_gpu_gt != nullptr) {
        h_gpu_gt[c.flat_id] = 1;
      }
    }
    if (c.kdiss_touched) {
      g->MarkKdissH2IDirty();
      if (h_gpu_kt != nullptr) {
        h_gpu_kt[c.flat_id] = 1;
      }
    }

    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    const int nbf = g->ReturnNumberOfBaryonFields();
    g->ReturnFieldType(ft);
    int dims[3], sidx[3], eidx[3], adims[3], gsz = 1, act = 1;
    get_grid_3d_layout(g, dims, sidx, eidx, adims, gsz, act);

    if (gpu_transport_used && h_dctx != nullptr) {
      // Ensure `primary_proc[g]`'s baryon slab is active on device even if `slot 0`'s sky sector
      // emitted 0 rays into `g`!
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      enzo::Real *d_slab = g->GetDeviceBaryonSlab();
      const std::size_t stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      h_dctx[c.flat_id].d_baryon_slab = d_slab;
      h_dctx[c.flat_id].field_stride = static_cast<std::int64_t>(stride);

      const auto stg = enzo::staging::ScopedTypedStage<enzo::Real>::upload_from(
          c.tight_acc.data(), c.tight_acc.size(), 0, enzo::target::FieldGroupIndex::kRtFields);
      const enzo::Real *d_tight = stg.device_ptr();

      for (int k = 0; k < c.n_acc && k < n_acc_ref; ++k) {
        const int sl = FindField(acc_ft[static_cast<std::size_t>(k)], ft, nbf);
        if (sl >= 0) {
          enzo::staging::device_add_subbox_3d(
              d_slab + static_cast<std::size_t>(sl) * stride,
              d_tight + static_cast<std::size_t>(k) * static_cast<std::size_t>(act), dims[0],
              dims[1], sidx[0], sidx[1], sidx[2], adims[0], adims[1], adims[2]);
        }
      }
      g->MarkDeviceDirty(enzo::target::FieldGroupIndex::kBaryons);

      if (track_ifront && !c.tight_ifront.empty() && h_dctx[c.flat_id].d_ifront_mask != nullptr) {
        const auto if_stg = enzo::staging::ScopedTypedStage<std::uint8_t>::upload_from(
            c.tight_ifront.data(), c.tight_ifront.size(), 0,
            enzo::target::FieldGroupIndex::kRtFields);
        enzo::staging::device_or_subbox_3d(h_dctx[c.flat_id].d_ifront_mask, if_stg.device_ptr(),
                                           dims[0], dims[1], sidx[0], sidx[1], sidx[2], adims[0],
                                           adims[1], adims[2]);
      }
    } else {
      // Accumulate reduced interior subboxes directly into host primary rate fields.
      for (int k = 0; k < c.n_acc && k < n_acc_ref; ++k) {
        const int sl = FindField(acc_ft[static_cast<std::size_t>(k)], ft, nbf);
        if (sl >= 0 && g->BaryonField[sl] != nullptr) {
          enzo::staging::add_subbox_3d(
              c.tight_acc.data() + static_cast<std::size_t>(k) * static_cast<std::size_t>(act),
              dims, sidx, adims, g->BaryonField[sl]);
        }
      }
      if (track_ifront && !c.tight_ifront.empty() && cpu_primary_ifront_masks != nullptr &&
          cpu_primary_ifront_offsets != nullptr) {
        const int off = cpu_primary_ifront_offsets[c.flat_id];
        if (off >= 0 && static_cast<std::size_t>(off + gsz) <= cpu_primary_ifront_masks->size()) {
          enzo::staging::or_subbox_3d(c.tight_ifront.data(), dims, sidx, adims,
                                      cpu_primary_ifront_masks->data() + off);
        }
      }
    }
  }
#endif
#endif  // TRANSFER
  return SUCCESS;
}

}  // namespace enzo::rt
