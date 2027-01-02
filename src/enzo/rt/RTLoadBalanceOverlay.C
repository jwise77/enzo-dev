/***********************************************************************
/
/  NON-INVASIVE TWO-TIER ATPHR LOAD-BALANCING OVERLAY & NODE-SHARED
/  REPLICA ENGINE FOR MORAY RADIATIVE TRANSFER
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

namespace detail {
#ifdef TRANSFER
// Partitions a grid's baryon schema (`ft_arr`, length `nbf`) into read-only absorber slots
// (`out_abs_ft`, count `out_n_abs`) and write-only rate accumulator slots (`out_acc_ft`, count
// `out_n_acc`), both capped at `kMaxTier2SlotCap`. Enables species, electron, bulk-density,
// and metallicity fields according to active RT physics flags (hydrogen-only, H2/HM/H2II,
// X-ray secondary ionization, Compton heating, radiation pressure, ray-traced FUV).
void select_tier2_fields([[maybe_unused]] const int *ft_arr, [[maybe_unused]] int nbf,
                         [[maybe_unused]] std::array<int, kMaxTier2SlotCap> &out_abs_ft,
                         int &out_n_abs,
                         [[maybe_unused]] std::array<int, kMaxTier2SlotCap> &out_acc_ft,
                         int &out_n_acc) {
  out_n_abs = 0;
  out_n_acc = 0;
#ifdef TRANSFER
  auto has_ft = [&](int target) -> bool {
    for (int i = 0; i < nbf; ++i) {
      if (ft_arr[i] == target) {
        return true;
      }
    }
    return false;
  };
  auto push_abs = [&](int ft) {
    if (out_n_abs < static_cast<int>(kMaxTier2SlotCap) && has_ft(ft)) {
      for (int i = 0; i < out_n_abs; ++i) {
        if (out_abs_ft[static_cast<std::size_t>(i)] == ft) {
          return;
        }
      }
      out_abs_ft[static_cast<std::size_t>(out_n_abs++)] = ft;
    }
  };
  auto push_acc = [&](int ft) {
    if (out_n_acc < static_cast<int>(kMaxTier2SlotCap) && has_ft(ft)) {
      for (int i = 0; i < out_n_acc; ++i) {
        if (out_acc_ft[static_cast<std::size_t>(i)] == ft) {
          return;
        }
      }
      out_acc_ft[static_cast<std::size_t>(out_n_acc++)] = ft;
    }
  };

  const bool fuv_ray_active = enzo::rt::IsRayTracedFUVActive();

  // Read-only absorber fields:
  push_abs(HIDensity);
  if (!RadiativeTransferHydrogenOnly) {
    push_abs(HeIDensity);
    push_abs(HeIIDensity);
  }
  if (MultiSpecies > 1) {
    if (!RadiativeTransferOpticallyThinH2 || ProblemType == 50 || fuv_ray_active) {
      push_abs(H2IDensity);
    }
    if (enzo::rt::NeedsHMRadiationField() || fuv_ray_active) {
      push_abs(HMDensity);
    }
    if (enzo::rt::NeedsH2IIRadiationField() || fuv_ray_active) {
      push_abs(H2IIDensity);
    }
  }
  if (RadiationXRaySecondaryIon || fuv_ray_active) {
    push_abs(HIIDensity);
  }
  if (RadiationXRayComptonHeating) {
    push_abs(ElectronDensity);
  }
  if (RadiationPressure || fuv_ray_active) {
    push_abs(Density);
  }
  if (fuv_ray_active) {
    push_abs(Metallicity);
    push_abs(SNColour);
    if (enzo::dust::IsCoupledDustEnabled()) {
      for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
        push_abs(CoupledDustBase + di);
      }
    }
  }

  // Write-only rate accumulator fields:
  push_acc(kphHI);
  push_acc(PhotoGamma);
  if (!RadiativeTransferHydrogenOnly) {
    push_acc(kphHeI);
    push_acc(kphHeII);
  }
  if (MultiSpecies > 1) {
    if (!RadiativeTransferOpticallyThinH2 || ProblemType == 50) {
      push_acc(kdissH2I);
    }
    if (enzo::rt::NeedsHMRadiationField()) {
      push_acc(kphHM);
    }
    if (enzo::rt::NeedsH2IIRadiationField()) {
      push_acc(kdissH2II);
    }
  }
  if (fuv_ray_active) {
    push_acc(FUVRate);
  }
  if (RadiationPressure) {
    push_acc(RadPressure0);
    push_acc(RadPressure1);
    push_acc(RadPressure2);
  }
  if (RadiativeTransferOutputRaySegments) {
    push_acc(RaySegments);
  }
#endif
}

// Extracts 3D cell dimensions (`dims`, padded with ghost zones on active axes and 1 on
// inactive axes), inclusive active index bounds (`start_idx`, `end_idx`), interior extents
// (`act_dims`), total padded cell count (`grid_size`), and interior count (`act_cells`).
void get_grid_3d_layout(grid *g, int dims[3], int start_idx[3], int end_idx[3], int act_dims[3],
                        int &grid_size, int &act_cells) {
  int r = 3;
  int gd[MAX_DIMENSION] = {1, 1, 1};
  FLOAT le[MAX_DIMENSION] = {};
  FLOAT re[MAX_DIMENSION] = {};
  g->ReturnGridInfo(&r, gd, le, re);
  grid_size = 1;
  act_cells = 1;
  for (int d = 0; d < 3; ++d) {
    if (d < r && gd[d] > 1) {
      dims[d] = gd[d];
      start_idx[d] = NumberOfGhostZones;
      end_idx[d] = gd[d] - NumberOfGhostZones - 1;
      act_dims[d] = std::max(1, end_idx[d] - start_idx[d] + 1);
    } else {
      dims[d] = 1;
      start_idx[d] = 0;
      end_idx[d] = 0;
      act_dims[d] = 1;
    }
    grid_size *= dims[d];
    act_cells *= act_dims[d];
  }
}
#endif  // TRANSFER
}  // namespace detail

using detail::get_grid_3d_layout;
using detail::select_tier2_fields;
using detail::ShmReplicaRedMeta;

namespace {
#ifdef TRANSFER
// Registers a one-time MPI finalize callback so the node-shared arena window is unlocked and
// freed cleanly via TeardownIfActive(true) before MPI_Finalize runs.
void register_rt_overlay_mpi_cleanup_once() {
#ifdef USE_MPI
  static bool s_registered = false;
  if (!s_registered) {
    s_registered = true;
    enzo::mpi::register_finalize_callback([]() noexcept {
      RTLoadBalanceOverlay::instance().TeardownIfActive(/*release_shared_arena=*/true);
    });
  }
#endif
}

inline bool is_rt_rate_or_output_field(int ft) noexcept {
  return (ft == kphHI || ft == PhotoGamma || ft == kphHeI || ft == kphHeII || ft == kdissH2I ||
          ft == kphHM || ft == kdissH2II || ft == FUVRate || ft == PeHeatingRate ||
          ft == RadPressure0 || ft == RadPressure1 || ft == RadPressure2 || ft == RaySegments);
}

inline bool is_species_field(int ft) noexcept {
  return (ft == ElectronDensity || ft == HIDensity || ft == HIIDensity || ft == HeIDensity ||
          ft == HeIIDensity || ft == HeIIIDensity || ft == HMDensity || ft == H2IDensity ||
          ft == H2IIDensity || ft == DIDensity || ft == DIIDensity || ft == HDIDensity);
}

struct Tier1FieldSelection {
  int compact_nbf = 0;
  std::array<int, 128> compact_ft{};
  std::array<int, 128> compact_to_orig{};
  std::vector<int> wire_setup_compact_slots;
  std::vector<int> wire_setup_orig_slots;
};

// Selects the compact baryon field subset materialized on Tier-1 moved primary proxy grids.
// Inputs: home grid FieldType array `orig_ft` of length `orig_nbf`. Returns compact slot maps
// and separates fields sent during setup from zero-initialized placeholders (`PhiField`,
// `CRDensity`, RT rate/output slots, and optional `RaySegments`).
Tier1FieldSelection select_tier1_compact_fields(const int *orig_ft, int orig_nbf) {
  Tier1FieldSelection sel{};
  sel.compact_to_orig.fill(-1);

  const bool is_mhd = enzo::hydro::is_mhd(HydroMethod) || (HydroMethod == MHD_RK);
  const bool need_phi = (HydroMethod == MHD_RK);
  const bool need_cr = (CRModel != 0);

  for (int f = 0; f < orig_nbf && sel.compact_nbf < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
    const int ft = orig_ft[f];
    bool include_slot = false;
    bool send_at_setup = false;

    if (ft == Density || ft == TotalEnergy || ft == Velocity1 || ft == Velocity2 ||
        ft == Velocity3) {
      include_slot = true;
      send_at_setup = true;
    } else if (ft == InternalEnergy && DualEnergyFormalism) {
      include_slot = true;
      send_at_setup = true;
    } else if (is_mhd && (ft == Bfield1 || ft == Bfield2 || ft == Bfield3)) {
      include_slot = true;
      send_at_setup = true;
    } else if (need_phi && ft == PhiField) {
      // Zero-filled placeholder slot so IdentifyMHDQuantities succeeds with 0 setup wire bytes.
      include_slot = true;
      send_at_setup = false;
    } else if (need_cr && ft == CRDensity) {
      include_slot = true;
      send_at_setup = false;
    } else if (is_species_field(ft) || ft == Metallicity || ft == SNColour) {
      include_slot = true;
      send_at_setup = true;
    } else if (ft == RaySegments) {
#ifdef TRANSFER
      if (RadiativeTransferOutputRaySegments) {
        include_slot = true;
        send_at_setup = false;
      }
#endif
    } else if (is_rt_rate_or_output_field(ft)) {
      include_slot = true;
      send_at_setup = false;
    }

    if (include_slot) {
      const int cs = sel.compact_nbf++;
      sel.compact_ft[static_cast<std::size_t>(cs)] = ft;
      sel.compact_to_orig[static_cast<std::size_t>(cs)] = f;
      if (send_at_setup) {
        sel.wire_setup_compact_slots.push_back(cs);
        sel.wire_setup_orig_slots.push_back(f);
      }
    }
  }
  return sel;
}

#endif  // TRANSFER

}  // namespace

// ---------------------------------------------------------------------------
// NodeSharedArena (`MPI_Win_allocate_shared`)
// ---------------------------------------------------------------------------
// Collectively ensures a zeroed arena of at least max(256, `total_bytes`) bytes across
// `node_comm`, allocating the entire double-aligned region on node rank 0 so sibling ranks
// map the shared window directly. Falls back to per-rank `fallback_buf_` if MPI shared-memory
// allocation fails on any rank in `node_comm`.
void *NodeSharedArena::EnsureCollective(std::size_t total_bytes
#ifdef USE_MPI
                                        ,
                                        MPI_Comm node_comm
#endif
                                        ,
                                        bool zero_fill) {
  const std::size_t alloc_sz = std::max<std::size_t>(256, total_bytes);
#ifdef USE_MPI
  int mpi_init = 0;
  MPI_Initialized(&mpi_init);
  if (mpi_init && node_comm != MPI_COMM_NULL) {
    if (using_shared_win_ && (win_ != MPI_WIN_NULL || using_posix_shm_) &&
        bound_comm_ == node_comm && allocated_bytes_ >= alloc_sz && base_ptr_ != nullptr) {
      return base_ptr_;
    }
    Release();

    int nrank = 0;
    int nsize = 1;
    MPI_Comm_rank(node_comm, &nrank);
    MPI_Comm_size(node_comm, &nsize);
    // Add 25% growth headroom (4 KiB aligned) so minor substep size fluctuations
    // do not trigger repeated munmap/shm_open/mmap churn.
    const std::size_t grown_sz =
        ((alloc_sz + alloc_sz / 4u + 4095u) & ~static_cast<std::size_t>(4095u));

    static bool s_mpi_win_shared_unavailable = false;
    if (!s_mpi_win_shared_unavailable) {
      const MPI_Aint loc_bytes = (nrank == 0) ? static_cast<MPI_Aint>(grown_sz) : 0;
      void *loc_ptr = nullptr;
      // Temporarily switch node_comm to MPI_ERRORS_RETURN so MPI_ERR_RMA_SHARED (e.g., on
      // non-shared communicators or constrained /dev/shm) triggers the fallback cleanly
      // instead of invoking Enzo's fatal MPI error handler.
      MPI_Errhandler prev_eh = MPI_ERRHANDLER_NULL;
      const bool have_eh = (MPI_Comm_get_errhandler(node_comm, &prev_eh) == MPI_SUCCESS);
      if (have_eh) {
        MPI_Comm_set_errhandler(node_comm, MPI_ERRORS_RETURN);
      }
      const int win_rc = MPI_Win_allocate_shared(loc_bytes, static_cast<int>(alignof(double)),
                                                 MPI_INFO_NULL, node_comm, &loc_ptr, &win_);
      if (have_eh) {
        MPI_Comm_set_errhandler(node_comm, prev_eh);
        MPI_Errhandler_free(&prev_eh);
      }
      // Require unanimous allocation success across `node_comm` so all node ranks agree on
      // whether to read from the shared window or fall back to POSIX /dev/shm / private heap.
      int local_ok = (win_rc == MPI_SUCCESS && win_ != MPI_WIN_NULL) ? 1 : 0;
      int all_ok = local_ok;
      MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, node_comm);
      if (all_ok) {
        MPI_Aint q_sz = 0;
        int disp_unit = 1;
        void *shared_base = nullptr;
        MPI_Win_shared_query(win_, 0, &q_sz, &disp_unit, &shared_base);
        MPI_Win_lock_all(MPI_MODE_NOCHECK, win_);
        if (zero_fill && nrank == 0 && shared_base != nullptr) {
          std::memset(shared_base, 0, grown_sz);
        }
        // Publish zero-initialization from node rank 0 to all peer readers before returning.
        MPI_Win_sync(win_);
        MPI_Barrier(node_comm);
        base_ptr_ = shared_base;
        allocated_bytes_ = grown_sz;
        using_shared_win_ = true;
        using_posix_shm_ = false;
        bound_comm_ = node_comm;
        return base_ptr_;
      }
      if (win_ != MPI_WIN_NULL) {
        MPI_Win_free(&win_);
        win_ = MPI_WIN_NULL;
      }
      s_mpi_win_shared_unavailable = true;
    }

#if defined(__linux__)
    // Fallback to POSIX /dev/shm (shm_open + ftruncate + mmap(MAP_SHARED) + immediate
    // rank-0 shm_unlink after all node ranks map & barrier) when MPI_Win_allocate_shared
    // is unavailable, preventing leaked /dev/shm files on abnormal termination.
    if (nsize > 1) {
      static std::atomic<unsigned long long> s_shm_seq{0};
      char shm_name[128] = {};
      int fd = -1;
      int root_ok = 0;
      if (nrank == 0) {
        const unsigned long long seq = s_shm_seq.fetch_add(1, std::memory_order_relaxed);
        std::snprintf(shm_name, sizeof(shm_name), "/enzo_rt_shm_%ld_%llu",
                      static_cast<long>(getpid()), seq);
        fd = shm_open(shm_name, O_CREAT | O_RDWR | O_EXCL, 0600);
        if (fd >= 0) {
          if (ftruncate(fd, static_cast<off_t>(grown_sz)) == 0) {
            root_ok = 1;
          } else {
            close(fd);
            fd = -1;
            shm_unlink(shm_name);
          }
        }
      }
      // Broadcast created shm segment name, mmap on all node ranks, then unlink on rank 0.
      MPI_Bcast(&root_ok, 1, MPI_INT, 0, node_comm);
      if (root_ok) {
        MPI_Bcast(shm_name, static_cast<int>(sizeof(shm_name)), MPI_CHAR, 0, node_comm);
        void *mapped = MAP_FAILED;
        if (nrank != 0) {
          fd = shm_open(shm_name, O_RDWR, 0600);
        }
        if (fd >= 0) {
          mapped = mmap(nullptr, grown_sz, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
          close(fd);
          fd = -1;
        }
        // Require unanimous mmap success across node_comm before unlinking and publishing.
        int map_ok = (mapped != MAP_FAILED && mapped != nullptr) ? 1 : 0;
        int all_map_ok = map_ok;
        MPI_Allreduce(&map_ok, &all_map_ok, 1, MPI_INT, MPI_MIN, node_comm);
        MPI_Barrier(node_comm);
        if (nrank == 0) {
          shm_unlink(shm_name);
        }
        if (all_map_ok) {
          // Newly ftruncate'd POSIX /dev/shm objects are kernel zero-filled on Linux;
          // only touch pages on rank 0 when explicitly requested.
          if (zero_fill && nrank == 0) {
            std::memset(mapped, 0, grown_sz);
          }
          std::atomic_thread_fence(std::memory_order_seq_cst);
          MPI_Barrier(node_comm);
          base_ptr_ = mapped;
          allocated_bytes_ = grown_sz;
          posix_shm_bytes_ = grown_sz;
          using_shared_win_ = true;
          using_posix_shm_ = true;
          bound_comm_ = node_comm;
          return base_ptr_;
        }
        if (map_ok) {
          munmap(mapped, grown_sz);
        }
      }
    }
#endif
  }
#endif
  if (fallback_buf_.size() < alloc_sz) {
    fallback_buf_.assign(alloc_sz, 0);
  }
  base_ptr_ = fallback_buf_.data();
  allocated_bytes_ = fallback_buf_.size();
  using_shared_win_ = false;
  using_posix_shm_ = false;
  posix_shm_bytes_ = 0;
  return base_ptr_;
}

// Publishes local stores into the shared window or POSIX /dev/shm mapping and synchronizes
// reader ranks via a node-local barrier on `node_comm`. No-op when backed by `fallback_buf_`.
void NodeSharedArena::SyncWriteToReaders(
#ifdef USE_MPI
    MPI_Comm node_comm
#endif
) const {
#ifdef USE_MPI
  if (using_shared_win_ && node_comm != MPI_COMM_NULL) {
    if (using_posix_shm_) {
      std::atomic_thread_fence(std::memory_order_seq_cst);
      MPI_Barrier(node_comm);
    } else if (win_ != MPI_WIN_NULL) {
      MPI_Win_sync(win_);
      MPI_Barrier(node_comm);
    }
  }
#endif
}

// Unmaps any POSIX /dev/shm region or unlocks/frees the MPI shared window (when MPI has not
// finalized) and releases `fallback_buf_`, resetting arena pointers and capacity metadata.
void NodeSharedArena::Release() noexcept {
#if defined(__linux__)
  if (using_posix_shm_ && base_ptr_ != nullptr && posix_shm_bytes_ > 0) {
    munmap(base_ptr_, posix_shm_bytes_);
    using_posix_shm_ = false;
    posix_shm_bytes_ = 0;
  }
#endif
#ifdef USE_MPI
  if (using_shared_win_ && win_ != MPI_WIN_NULL) {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) {
      MPI_Win_unlock_all(win_);
      MPI_Win_free(&win_);
    }
    win_ = MPI_WIN_NULL;
  }
  bound_comm_ = MPI_COMM_NULL;
#endif
  using_shared_win_ = false;
  using_posix_shm_ = false;
  posix_shm_bytes_ = 0;
  base_ptr_ = nullptr;
  allocated_bytes_ = 0;
  fallback_buf_.clear();
}

// ---------------------------------------------------------------------------
// RTLoadBalanceOverlay
// ---------------------------------------------------------------------------

bool IsOverlayLocalTransportGridPtr(const grid *g, int my_proc) noexcept {
  return RTLoadBalanceOverlay::instance().IsLocalTransportGridPtr(g, my_proc);
}

RTLoadBalanceOverlay &RTLoadBalanceOverlay::instance() noexcept {
  static RTLoadBalanceOverlay s_overlay;
  return s_overlay;
}

// Returns true when the overlay is active and `my_proc` executes transport for `flat_id`
// either as its Tier-1 primary owner or as a Tier-2 secondary replica.
bool RTLoadBalanceOverlay::IsLocalTransportGrid(int flat_id, int my_proc) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return false;
  }
  if (plan_.primary_proc[static_cast<std::size_t>(flat_id)] == my_proc) {
    return true;
  }
  return tier2_sec_states_.find(flat_id) != tier2_sec_states_.end();
}

// Pointer-keyed wrapper over IsLocalTransportGrid using grid::GetRTGridFlatID().
bool RTLoadBalanceOverlay::IsLocalTransportGridPtr(const grid *g, int my_proc) const noexcept {
  if (!active_ || g == nullptr) {
    return false;
  }
#ifdef TRANSFER
  const int fid = g->GetRTGridFlatID();
  if (fid >= 0 && fid < total_grids_ && flat_grids_[static_cast<std::size_t>(fid)] == g) {
    return IsLocalTransportGrid(fid, my_proc);
  }
#endif
  return false;
}

// Returns true when the overlay is active and `my_proc` holds a Tier-2 secondary replica
// for `flat_id` without being its designated primary rank.
bool RTLoadBalanceOverlay::IsSecondaryReplica(int flat_id, int my_proc) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return false;
  }
  if (plan_.primary_proc[static_cast<std::size_t>(flat_id)] == my_proc) {
    return false;
  }
  return tier2_sec_states_.find(flat_id) != tier2_sec_states_.end();
}

// Returns the replica count assigned to `flat_id` (1 when inactive or unreplicated).
int RTLoadBalanceOverlay::ReplicaCount(int flat_id) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return 1;
  }
  const int gidx = plan_.replica_group_index[static_cast<std::size_t>(flat_id)];
  if (gidx < 0 || gidx >= static_cast<int>(plan_.replica_groups.size())) {
    return 1;
  }
  return plan_.replica_groups[static_cast<std::size_t>(gidx)].num_replicas;
}

// Maps `my_proc` to its replica slot in `[0, num_replicas - 1]` (slot 0 is primary), or -1
// if absent. Falls back to `home_procs_` when inactive and `primary_proc` if unreplicated.
int RTLoadBalanceOverlay::ReplicaSlotForRank(int flat_id, int my_proc) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return (flat_id >= 0 && flat_id < total_grids_ &&
            home_procs_[static_cast<std::size_t>(flat_id)] == my_proc)
               ? 0
               : -1;
  }
  const int gidx = plan_.replica_group_index[static_cast<std::size_t>(flat_id)];
  if (gidx < 0) {
    return (plan_.primary_proc[static_cast<std::size_t>(flat_id)] == my_proc) ? 0 : -1;
  }
  const RTReplicaGroupPlan &grp = plan_.replica_groups[static_cast<std::size_t>(gidx)];
  for (int s = 0; s < grp.num_replicas; ++s) {
    if (grp.replica_ranks[static_cast<std::size_t>(s)] == my_proc) {
      return s;
    }
  }
  return -1;
}

// Returns the 48-entry `base_cone48 -> replica_slot` lookup table for `flat_id`, or nullptr
// when the overlay is inactive or the grid is unreplicated.
const std::uint8_t *RTLoadBalanceOverlay::ConeToReplicaTable(int flat_id) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return nullptr;
  }
  const int gidx = plan_.replica_group_index[static_cast<std::size_t>(flat_id)];
  if (gidx < 0 || gidx >= static_cast<int>(plan_.replica_groups.size())) {
    return nullptr;
  }
  return plan_.replica_groups[static_cast<std::size_t>(gidx)].cone_to_replica.data();
}

// Selects the destination rank for an incoming cross-rank ray entering `flat_id`. Paused rays
// always route to `primary_proc` for single-rank merge coalescing; active rays shard via
// the clamped `base_cone48` entry in `[0, 47]`.
int RTLoadBalanceOverlay::ChooseIncomingReplicaRank(int flat_id, int base_cone48,
                                                    bool is_paused) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return 0;
  }
  // Cross-rank paused rays ALWAYS target `primary_proc[flat_id]` so matching merge keys coalesce
  // on one single canonical rank!
  const int prim = plan_.primary_proc[static_cast<std::size_t>(flat_id)];
  if (is_paused) {
    return prim;
  }
  const int gidx = plan_.replica_group_index[static_cast<std::size_t>(flat_id)];
  if (gidx < 0) {
    return prim;
  }
  const RTReplicaGroupPlan &grp = plan_.replica_groups[static_cast<std::size_t>(gidx)];
  const int c = std::clamp(base_cone48, 0, 47);
  const int slot =
      std::clamp<int>(grp.cone_to_replica[static_cast<std::size_t>(c)], 0, grp.num_replicas - 1);
  return grp.replica_ranks[static_cast<std::size_t>(slot)];
}

// Selects the destination rank for an incoming cross-rank ray entering `flat_id`. For split
// rays (`ray_level >= 2`), coarsens the HEALPix NESTED index to NSIDE=8 sub-cones and stripes
// deterministically across replicas so narrow outer grids balance evenly without breaking
// sibling-ray coalescing. Paused rays always route to `primary_proc`.
int RTLoadBalanceOverlay::ChooseIncomingReplicaRankByRay(int flat_id, int ray_level,
                                                         std::int64_t ray_ipix, int base_cone48,
                                                         bool is_paused) const noexcept {
  if (!active_ || flat_id < 0 || flat_id >= total_grids_) {
    return 0;
  }
  const int prim = plan_.primary_proc[static_cast<std::size_t>(flat_id)];
  if (is_paused) {
    return prim;
  }
  const int gidx = plan_.replica_group_index[static_cast<std::size_t>(flat_id)];
  if (gidx < 0) {
    return prim;
  }
  const RTReplicaGroupPlan &grp = plan_.replica_groups[static_cast<std::size_t>(gidx)];
  if (grp.num_replicas <= 1) {
    return prim;
  }
  if (ray_level >= 2) {
    const int target_lvl = std::min(ray_level, 3);
    const int shift = 2 * (ray_level - target_lvl);
    const std::uint64_t sub_cone = static_cast<std::uint64_t>(ray_ipix >> shift);
    const int idx = static_cast<int>((sub_cone + static_cast<std::uint64_t>(flat_id)) % 48u);
    const int slot = std::clamp<int>(grp.subcone_to_replica[static_cast<std::size_t>(idx)], 0,
                                     grp.num_replicas - 1);
    return grp.replica_ranks[static_cast<std::size_t>(slot)];
  }
  const int c = std::clamp(base_cone48, 0, 47);
  const int slot =
      std::clamp<int>(grp.cone_to_replica[static_cast<std::size_t>(c)], 0, grp.num_replicas - 1);
  return grp.replica_ranks[static_cast<std::size_t>(slot)];
}

// Returns the cached world-rank-to-node-rank lookup vector for `mpi_topo.node_comm()`,
// rebuilding only when process count or node size changes.
const std::vector<int> &RTLoadBalanceOverlay::GetCachedWorldToNodeRank(
    [[maybe_unused]] const enzo::mpi::Topology &mpi_topo) {
#ifdef USE_MPI
  if (cached_w2n_nprocs_ == NumberOfProcessors && cached_w2n_node_size_ == mpi_topo.node_size() &&
      static_cast<int>(cached_world_to_node_.size()) == NumberOfProcessors) {
    return cached_world_to_node_;
  }
  cached_world_to_node_.assign(static_cast<std::size_t>(NumberOfProcessors), -1);
  if (mpi_topo.node_size() > 1 && mpi_topo.node_comm() != MPI_COMM_NULL) {
    std::vector<int> node_world_ranks(static_cast<std::size_t>(mpi_topo.node_size()), -1);
    const int my_wr = MyProcessorNumber;
    MPI_Allgather(&my_wr, 1, MPI_INT, node_world_ranks.data(), 1, MPI_INT, mpi_topo.node_comm());
    for (int nr = 0; nr < mpi_topo.node_size(); ++nr) {
      const int wr = node_world_ranks[static_cast<std::size_t>(nr)];
      if (wr >= 0 && wr < NumberOfProcessors) {
        cached_world_to_node_[static_cast<std::size_t>(wr)] = nr;
      }
    }
  }
  cached_w2n_nprocs_ = NumberOfProcessors;
  cached_w2n_node_size_ = mpi_topo.node_size();
#else
  cached_world_to_node_.clear();
#endif
  return cached_world_to_node_;
}

// Assigns contiguous flat IDs `[0, total_grids_)` across all hierarchy levels and rebuilds
// flat grid, entry, level, and home-owner tables. Stamps `RTGridFlatID` and
// `OriginalProcessorNumber` on each grid when TRANSFER is enabled.
void RTLoadBalanceOverlay::FlattenHierarchy(HierarchyEntry **Grids[], const int *nGrids) {
  flat_grids_.clear();
  flat_entries_.clear();
  flat_levels_.clear();
  flat_grid_nums_.clear();
  home_procs_.clear();

  int tot = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    tot += nGrids[l];
  }
  total_grids_ = tot;
  if (tot <= 0) {
    return;
  }

  flat_grids_.reserve(static_cast<std::size_t>(tot));
  flat_entries_.reserve(static_cast<std::size_t>(tot));
  flat_levels_.reserve(static_cast<std::size_t>(tot));
  flat_grid_nums_.reserve(static_cast<std::size_t>(tot));
  home_procs_.reserve(static_cast<std::size_t>(tot));

  // Stamp flat IDs and original home ranks before Tier-1 mutates `ProcessorNumber`.
  int fid = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    for (int gi = 0; gi < nGrids[l]; ++gi, ++fid) {
      HierarchyEntry *he = Grids[l][gi];
      grid *g = he->GridData;
#ifdef TRANSFER
      g->SetRTGridFlatID(fid);
      g->SetOriginalProcessorNumber(g->ReturnProcessorNumber());
#endif
      flat_grids_.push_back(g);
      flat_entries_.push_back(he);
      flat_levels_.push_back(l);
      flat_grid_nums_.push_back(gi);
      home_procs_.push_back(g->ReturnProcessorNumber());
    }
  }
}

// Purpose:
//   Plans and activates the two-tier ATPHR radiative-transfer load-balance overlay before an
//   EvolvePhotons call, producing the coalesced emitter list owned by this rank.
//
// Model & Cost Inputs:
//   Uses code-unit grid edges and active cell counts, prior ray-segment counts (bit-packed
//   with `RadiationPresent` in bit 62), 32^3-clustered `RTSourcePriorPOD` records, 63-bit
//   Hilbert keys (`HilbertKey3D_U64`), Kalman-predicted transport/coupled wall times, and
//   analytical or observed tier communication costs (`gamma_stage_sec_per_byte`).
//
// Algorithm Steps:
//   Step 1: Register finalize cleanup, clear stale state, flatten hierarchy, and coalesce
//           sub-cell emitters (retained even when RT load balancing is disabled).
//   Step 2: Allreduce packed per-grid prior ray segments and radiation flags across ranks.
//   Step 3: Allgather compact source priors so every rank builds the same ATPHR plan.
//   Step 4: Gather grid geometries, predict ray segments, and synchronize the canonical
//           baryon `FieldType[]` schema (donor broadcast if any rank owns 0 baryon grids).
//   Step 5: Compute Hilbert keys, Kalman cost predictions, and Tier-1/Tier-2 byte estimates.
//   Step 6: Build rank-independent same-level sibling ray-flux edges via 32^3 per-level bins.
//   Step 7: Synchronize communication/overhead priors, compute parked home memory baselines,
//           and run ComputeATPHRLoadBalancePlan (slowly decaying overhead if gated off).
//   Step 8: Apply Tier-1 grid moves, prepare Tier-2 replicas, share replicated emitters,
//           invalidate the device `SubgridMarker` cache, and record setup wall time.
//
// Collective / Residency Invariants:
//   Collective over `MPI_COMM_WORLD`. Does not mutate host/device baryon slabs unless
//   `plan_.active` is true and ApplyTier1Setup/PrepareTier2Structures run.
int RTLoadBalanceOverlay::SetupForEvolvePhotons(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids,
    [[maybe_unused]] TopGridData *MetaData,
    [[maybe_unused]] const std::vector<RawEmitterInput> &local_raw_sources,
    [[maybe_unused]] enzo::Coord grid_time, [[maybe_unused]] int loop_time,
    std::vector<CoalescedEmitter> &out_local_emitters) {
#ifdef TRANSFER
  // Step 1: Register finalize cleanup, clear stale state, and compute total grid count.
  const double t_ov_setup0 = enzo_omp::profile_wtime();
  register_rt_overlay_mpi_cleanup_once();
  TeardownIfActive();

  int level_base[MAX_DEPTH_OF_HIERARCHY] = {};
  int tot_grids_fast = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    level_base[l] = tot_grids_fast;
    tot_grids_fast += nGrids[l];
  }

  // Always run ramped sub-cell birth coalescing even when RT load balancing is disabled (Model B)!
  std::vector<CoalescedEmitter> home_emitters;
  CoalesceSubCellSources(local_raw_sources, Beamed,
                         RadiativeTransferSubCellSourceClustering != FALSE, home_emitters);
  for (CoalescedEmitter &em : home_emitters) {
    if (em.host_level >= 0 && em.host_level < MAX_DEPTH_OF_HIERARCHY && em.host_grid_id >= 0 &&
        em.host_grid_id < nGrids[em.host_level]) {
      em.host_flat_id = level_base[em.host_level] + em.host_grid_id;
    }
  }

  if (RadiativeTransferLoadBalance <= 0 || NumberOfProcessors <= 1 || tot_grids_fast <= 0) {
    total_grids_ = tot_grids_fast;
    out_local_emitters = std::move(home_emitters);
    return SUCCESS;
  }

  FinishPendingKalmanAllgather();

  // Rank-symmetric cooldown when the ATPHR hysteresis gate recently rejected activation on a
  // stable AMR hierarchy (<5% grid-count change) and expected substep count (checked BEFORE
  // FlattenHierarchy to avoid O(total_grids) host vector churn on every L12 RT substep).
  int cur_exp_substeps = 1;
  if (loop_time && dtPhoton > Real(0.0) && grid_time > PhotonTime) {
    const double raw_k =
        std::ceil(static_cast<double>(grid_time - PhotonTime) / static_cast<double>(dtPhoton));
    cur_exp_substeps = std::clamp(static_cast<int>(raw_k), 1, 64);
  }
  const bool det_lb_early = (RadiativeTransferLoadBalanceCostModel == 0) || IsDeterministicRTLB();
  const bool grid_cnt_stable =
      (gated_off_total_grids_ > 0 &&
       std::abs(tot_grids_fast - gated_off_total_grids_) * 20 <= gated_off_total_grids_);
  if (!det_lb_early && gated_off_cooldown_ > 0 && grid_cnt_stable &&
      cur_exp_substeps <= gated_off_expected_substeps_) {
    --gated_off_cooldown_;
    total_grids_ = tot_grids_fast;
    canonical_schema_cached_ = false;
    canonical_nbf_ = 0;
    out_local_emitters = std::move(home_emitters);
    return SUCCESS;
  }

  FlattenHierarchy(Grids, nGrids);
  grid_replicated_flag_.assign(static_cast<std::size_t>(std::max(0, total_grids_)), 0);

  // Step 2: Gather per-grid observed scalar segment counts + HasRadiation flags across all
  // ranks using sparse `(fid, pack_val)` Allgatherv (only ~5-10% of grids carry nonzero RT
  // activity, cutting 168 KB x P dense Allreduce traffic by >10x on large AMR hierarchies).
  loc_sparse_seg_.clear();
  for (int fid = 0; fid < total_grids_; ++fid) {
    if (home_procs_[static_cast<std::size_t>(fid)] == MyProcessorNumber) {
      grid *g = flat_grids_[static_cast<std::size_t>(fid)];
      const std::uint64_t raw_seg = static_cast<std::uint64_t>(g->GetRTRaySegmentsLastStep());
      const std::uint32_t seg =
          static_cast<std::uint32_t>(std::min<std::uint64_t>(raw_seg, (1u << 31) - 1u));
      const std::uint32_t rad = (g->RadiationPresent() == TRUE) ? (1u << 31) : 0u;
      const std::uint32_t pv = seg | rad;
      if (pv != 0u) {
        loc_sparse_seg_.push_back({static_cast<std::int32_t>(fid), pv});
      }
    }
  }

  // Allgather sparse active segment counts across ranks and scatter into dense prior arrays.
  std::vector<std::uint64_t> prior_segs(static_cast<std::size_t>(total_grids_), 0);
  std::vector<std::uint8_t> prior_rad(static_cast<std::size_t>(total_grids_), 0);
#ifdef USE_MPI
  {
    const int loc_cnt = static_cast<int>(loc_sparse_seg_.size());
    seg_cnts_.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_cnt, 1, MPI_INT, seg_cnts_.data(), 1, MPI_INT, MPI_COMM_WORLD);
    seg_displs_.resize(static_cast<std::size_t>(NumberOfProcessors));
    int tot_seg = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      seg_displs_[static_cast<std::size_t>(r)] = tot_seg;
      tot_seg += seg_cnts_[static_cast<std::size_t>(r)];
    }
    if (tot_seg > 0) {
      glb_sparse_seg_.resize(static_cast<std::size_t>(tot_seg));
      const MPI_Datatype dt_seg = enzo::mpi::contiguous_type<SparseSegEntry>();
      MPI_Allgatherv(loc_cnt > 0 ? loc_sparse_seg_.data() : nullptr, loc_cnt, dt_seg,
                     glb_sparse_seg_.data(), seg_cnts_.data(), seg_displs_.data(), dt_seg,
                     MPI_COMM_WORLD);
      for (int k = 0; k < tot_seg; ++k) {
        const SparseSegEntry &e = glb_sparse_seg_[static_cast<std::size_t>(k)];
        if (e.fid >= 0 && e.fid < total_grids_) {
          const std::size_t ufid = static_cast<std::size_t>(e.fid);
          const std::uint64_t s = static_cast<std::uint64_t>(e.pack & ((1u << 31) - 1u));
          if (s > prior_segs[ufid]) {
            prior_segs[ufid] = s;
          }
          if ((e.pack >> 31) != 0u) {
            prior_rad[ufid] = 1;
          }
        }
      }
    }
  }
#else
  for (const SparseSegEntry &e : loc_sparse_seg_) {
    const std::size_t ufid = static_cast<std::size_t>(e.fid);
    prior_segs[ufid] = static_cast<std::uint64_t>(e.pack & ((1u << 31) - 1u));
    prior_rad[ufid] = ((e.pack >> 31) != 0u) ? 1 : 0;
  }
#endif

  // Step 3: Allgather compact source priors across ranks so every rank computes the identical
  // deterministic ATPHR plan without a Rank-0 broadcast bottleneck.
  std::vector<RTSourcePriorPOD> loc_priors;
  loc_priors.reserve(home_emitters.size());
  for (const CoalescedEmitter &em : home_emitters) {
    if (ProblemType == 50 && MyProcessorNumber != ROOT_PROCESSOR) {
      // Static ProblemType 50 sources are replicated in GlobalRadiationSources on all ranks, while
      // em.host_flat_id is resolved only on the host grid's owning rank.
      if (em.host_flat_id < 0) {
        continue;
      }
    }
    RTSourcePriorPOD sp{};
    for (int d = 0; d < 3; ++d) {
      sp.pos[d] = em.pos[d];
    }
    sp.lum_eff = em.eff_luminosity;
    sp.r_merge = (RadiativeTransferSourceClustering != FALSE)
                     ? std::max(Real(1.5) * em.host_dx, Real(0))
                     : Real(1.0e30);
    sp.host_grid = em.host_flat_id;
    if (RadiativeTransferSourceClustering != FALSE) {
      constexpr int kPriorClusterDim = 32;
      int mc[3] = {0, 0, 0};
      for (int d = 0; d < 3; ++d) {
        const double w = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
        const double u = (w > 0.0) ? (static_cast<double>(em.pos[d] - DomainLeftEdge[d]) / w) : 0.0;
        mc[d] = std::clamp(static_cast<int>(u * kPriorClusterDim), 0, kPriorClusterDim - 1);
      }
      sp.cluster_id = (mc[2] * kPriorClusterDim + mc[1]) * kPriorClusterDim + mc[0];
    } else {
      sp.cluster_id = -1;
    }
    loc_priors.push_back(sp);
  }

  // Map each source position into a 32^3 linear cluster ID inside the simulation box.
  std::vector<RTSourcePriorPOD> all_priors;
#ifdef USE_MPI
  {
    const int loc_n = static_cast<int>(loc_priors.size());
    std::vector<int> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_n, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot_p = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] = tot_p;
      tot_p += cnts[static_cast<std::size_t>(r)];
    }
    if (tot_p > 0) {
      all_priors.resize(static_cast<std::size_t>(tot_p));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<RTSourcePriorPOD>();
      MPI_Allgatherv(loc_n > 0 ? loc_priors.data() : nullptr, loc_n, dt, all_priors.data(),
                     cnts.data(), displs.data(), dt, MPI_COMM_WORLD);
    }
  }
#else
  all_priors = loc_priors;
#endif

  // Step 4: Validate/populate per-level ABA-safe geometry, Hilbert key, and layout cache
  // (keyed on HierarchyEntry*, grid*, and monotonic GridInstanceID), then predict segments.
  // Reuse flattened persistent caches with zero copies when every AMR level hits cache!
  auto &geoms = cached_geoms_;
  auto &cached_hkeys = cached_hkeys_;
  auto &cached_gsz = cached_gsz_;
  auto &cached_act = cached_act_;
  auto &cached_pad_real_b = cached_pad_real_b_;
  auto &cached_lin_cells = cached_lin_cells_;
  bool need_flatten_copy = (cached_flat_total_grids_ != total_grids_);
  if (need_flatten_copy) {
    const std::size_t tg = static_cast<std::size_t>(total_grids_);
    geoms.resize(tg);
    cached_hkeys.resize(tg);
    cached_gsz.resize(tg);
    cached_act.resize(tg);
    cached_pad_real_b.resize(tg);
    cached_lin_cells.resize(tg);
  }
  {
    int lvl_fid_cursor = 0;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      const int ng = nGrids[l];
      if (ng <= 0) {
        continue;
      }
      CachedLevelFluxAdj &cadj = cached_level_adj_[static_cast<std::size_t>(l)];
      int hit_int =
          (cadj.valid && cadj.num_grids == ng && static_cast<int>(cadj.stamps.size()) == ng) ? 1
                                                                                             : 0;
      if (hit_int) {
#ifdef _OPENMP
#pragma omp parallel for if (ng >= 512) schedule(static) reduction(& : hit_int)
#endif
        for (int k = 0; k < ng; ++k) {
          const int fid = lvl_fid_cursor + k;
          const CachedLevelAdjStamp &st = cadj.stamps[static_cast<std::size_t>(k)];
          grid *g = flat_grids_[static_cast<std::size_t>(fid)];
          if (st.entry != flat_entries_[static_cast<std::size_t>(fid)] || st.g != g ||
              st.instance_id != g->GetGridInstanceID()) {
            hit_int = 0;
          }
        }
      }
      // On per-level cache miss, rebuild grid geometry, Hilbert keys, and padded byte strides.
      if (!hit_int) {
        need_flatten_copy = true;
        cadj.valid = true;
        cadj.pairs_valid = false;
        cadj.num_grids = ng;
        cadj.stamps.resize(static_cast<std::size_t>(ng));
        cadj.touching_pairs.clear();
        cadj.pair_off.clear();
        cadj.pair_nbr.clear();
#ifdef _OPENMP
#pragma omp parallel for if (ng >= 256) schedule(static)
#endif
        for (int k = 0; k < ng; ++k) {
          const int fid = lvl_fid_cursor + k;
          grid *g = flat_grids_[static_cast<std::size_t>(fid)];
          CachedLevelAdjStamp &st = cadj.stamps[static_cast<std::size_t>(k)];
          st.entry = flat_entries_[static_cast<std::size_t>(fid)];
          st.g = g;
          st.instance_id = g->GetGridInstanceID();
          int r = 3;
          int gd[MAX_DIMENSION] = {1, 1, 1};
          FLOAT le[MAX_DIMENSION] = {};
          FLOAT re[MAX_DIMENSION] = {};
          g->ReturnGridInfo(&r, gd, le, re);
          st.geom.level = l;
          st.gsz = 1;
          st.act = 1;
          for (int d = 0; d < 3; ++d) {
            if (d < r && gd[d] > 1) {
              st.dims[d] = gd[d];
              st.sidx[d] = NumberOfGhostZones;
              st.adims[d] = std::max(1, gd[d] - 2 * NumberOfGhostZones);
            } else {
              st.dims[d] = 1;
              st.sidx[d] = 0;
              st.adims[d] = 1;
            }
            st.gsz *= st.dims[d];
            st.act *= st.adims[d];
            st.geom.active_dims[d] = st.adims[d];
            st.geom.left_edge[d] = (d < r) ? le[d] : static_cast<Coord>(0);
            st.geom.right_edge[d] = (d < r) ? re[d] : static_cast<Coord>(1);
          }
          // Compute 3D grid center Hilbert key and memory/linear-cell cost attributes.
          st.geom.dx = static_cast<Real>((st.geom.right_edge[0] - st.geom.left_edge[0]) /
                                         static_cast<Coord>(st.geom.active_dims[0]));
          FLOAT center[MAX_DIMENSION] = {};
          for (int d = 0; d < 3; ++d) {
            center[d] = FLOAT(0.5) * (st.geom.left_edge[d] + st.geom.right_edge[d]);
          }
          st.hkey = HilbertKey3D_U64(center, 3);
          st.pad_real_b =
              static_cast<double>(grid::ComputePaddedFieldStride(st.gsz)) * sizeof(Real);
          st.linear_cells = std::max(4.0, std::cbrt(static_cast<double>(st.act)));
        }
      }
      // Flatten per-level stamps into contiguous hierarchy-wide arrays when any level changed.
      if (need_flatten_copy) {
#ifdef _OPENMP
#pragma omp parallel for if (ng >= 512) schedule(static)
#endif
        for (int k = 0; k < ng; ++k) {
          const int fid = lvl_fid_cursor + k;
          const CachedLevelAdjStamp &st = cadj.stamps[static_cast<std::size_t>(k)];
          geoms[static_cast<std::size_t>(fid)] = st.geom;
          cached_hkeys[static_cast<std::size_t>(fid)] = st.hkey;
          cached_gsz[static_cast<std::size_t>(fid)] = st.gsz;
          cached_act[static_cast<std::size_t>(fid)] = st.act;
          cached_pad_real_b[static_cast<std::size_t>(fid)] = st.pad_real_b;
          cached_lin_cells[static_cast<std::size_t>(fid)] = st.linear_cells;
        }
      }
      lvl_fid_cursor += ng;
    }
    // Predict per-grid ray segments from prior observed counts and coalesced source priors.
    cached_flat_total_grids_ = total_grids_;
  }

  Real dom_w[3] = {Real(1), Real(1), Real(1)};
  Coord dom_w_coord[3] = {Coord(1), Coord(1), Coord(1)};
  for (int d = 0; d < 3; ++d) {
    dom_w_coord[d] = DomainRightEdge[d] - DomainLeftEdge[d];
    dom_w[d] = static_cast<Real>(dom_w_coord[d]);
  }
  const Coord max_ray_len_code =
      enzo_rt::ComputeMaxRayLengthCode(RadiativeTransferRayMaximumLength, dom_w_coord);
  std::vector<double> pred_segs;
  EstimatePredictedRaySegments(
      geoms.data(), total_grids_, prior_segs.data(), prior_rad.data(),
      all_priors.empty() ? nullptr : all_priors.data(), static_cast<int>(all_priors.size()),
      RadiativeTransferInitialHEALPixLevel, RadiativeTransferRaysPerCell, max_ray_len_code, dom_w,
      RadiativeTransferPeriodicBoundary != FALSE, pred_segs);

  const bool det_lb = (RadiativeTransferLoadBalanceCostModel == 0) || IsDeterministicRTLB();
  const bool gpu_on = enzo::target::gpu_active();
  const RTCostKalman &kalman = GlobalRTCostKalman();
  const bool coupled_on = (RadiativeTransferCoupledRateSolver != FALSE);

  // Resolve canonical baryon FieldType[] schema once and reuse across substeps.
  if (!canonical_schema_cached_) {
    canonical_nbf_ = 0;
    canonical_ft_.fill(FieldUndefined);
    for (int fid = 0; fid < total_grids_; ++fid) {
      if (home_procs_[static_cast<std::size_t>(fid)] == MyProcessorNumber &&
          flat_grids_[static_cast<std::size_t>(fid)]->ReturnNumberOfBaryonFields() > 0) {
        int tmp_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        canonical_nbf_ = flat_grids_[static_cast<std::size_t>(fid)]->ReturnNumberOfBaryonFields();
        flat_grids_[static_cast<std::size_t>(fid)]->ReturnFieldType(tmp_ft);
        for (int f = 0; f < canonical_nbf_ && f < 128; ++f) {
          canonical_ft_[static_cast<std::size_t>(f)] = tmp_ft[f];
        }
        break;
      }
    }
#ifdef USE_MPI
    // If any rank lacks baryon metadata (e.g., owns 0 grids), broadcast from the lowest donor.
    if (NumberOfProcessors > 1) {
      int min_nbf = canonical_nbf_;
      MPI_Allreduce(MPI_IN_PLACE, &min_nbf, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      if (min_nbf <= 0) {
        int donor = (canonical_nbf_ > 0) ? MyProcessorNumber : NumberOfProcessors;
        MPI_Allreduce(MPI_IN_PLACE, &donor, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (donor >= 0 && donor < NumberOfProcessors) {
          int pack[129] = {};
          if (MyProcessorNumber == donor) {
            pack[0] = canonical_nbf_;
            for (int f = 0; f < canonical_nbf_ && f < 128; ++f) {
              pack[1 + f] = canonical_ft_[static_cast<std::size_t>(f)];
            }
          }
          MPI_Bcast(pack, 129, MPI_INT, donor, MPI_COMM_WORLD);
          canonical_nbf_ = pack[0];
          for (int f = 0; f < canonical_nbf_ && f < 128; ++f) {
            canonical_ft_[static_cast<std::size_t>(f)] = pack[1 + f];
          }
        }
      }
    }
#endif
    if (canonical_nbf_ > 0) {
      canonical_schema_cached_ = true;
    }
  }

  const Tier1FieldSelection t1_sel =
      select_tier1_compact_fields(canonical_ft_.data(), canonical_nbf_);
  std::array<int, kMaxTier2SlotCap> t2_abs{}, t2_acc{};
  int n_t2_abs = 0, n_t2_acc = 0;
  select_tier2_fields(canonical_ft_.data(), canonical_nbf_, t2_abs, n_t2_abs, t2_acc, n_t2_acc);

  // Count mutable fields returned at teardown (energy + species if coupled, plus RT rates).
  const int n_mut_return =
      (coupled_on ? (1 + (DualEnergyFormalism ? 1 : 0) + (MultiSpecies >= 1 ? 6 : 0) +
                     (MultiSpecies >= 2 ? 3 : 0) + (MultiSpecies >= 3 ? 3 : 0))
                  : 0) +
      n_t2_acc;

  // Step 5: Populate per-grid plan inputs from cached geometry/Hilbert keys and Kalman costs.
  std::vector<RTGridPlanInput> plan_inputs(static_cast<std::size_t>(total_grids_));
  std::vector<std::uint8_t> grid_rt_active(static_cast<std::size_t>(total_grids_), 0u);
#ifdef _OPENMP
#pragma omp parallel for if (total_grids_ >= 256) schedule(static)
#endif
  for (int fid = 0; fid < total_grids_; ++fid) {
    RTGridPlanInput &pi = plan_inputs[static_cast<std::size_t>(fid)];
    pi.geom = geoms[static_cast<std::size_t>(fid)];
    pi.hkey = cached_hkeys[static_cast<std::size_t>(fid)];
    pi.home_proc = home_procs_[static_cast<std::size_t>(fid)];
    HierarchyEntry *he = flat_entries_[static_cast<std::size_t>(fid)];
    if (he->ParentGrid != nullptr && he->ParentGrid->GridData != nullptr) {
      const int pfid = he->ParentGrid->GridData->GetRTGridFlatID();
      if (pfid >= 0 && pfid < total_grids_ &&
          flat_grids_[static_cast<std::size_t>(pfid)] == he->ParentGrid->GridData) {
        pi.parent_flat_id = pfid;
      }
    }
    const double seg = pred_segs[static_cast<std::size_t>(fid)];
    const int gsz = cached_gsz[static_cast<std::size_t>(fid)];
    const int act = cached_act[static_cast<std::size_t>(fid)];
    const double n_act = static_cast<double>(act);
    const bool has_rad = (seg > 0.0 || prior_rad[static_cast<std::size_t>(fid)] != 0);
    // Estimate per-grid wire traffic (interior active cells) vs padded slab residency bytes.
    pi.t_transport_sec = kalman.PredictTransportSec(seg, det_lb, gpu_on);
    pi.t_coupled_sec = kalman.PredictCoupledSec(n_act, has_rad, coupled_on, det_lb, gpu_on);
    grid_rt_active[static_cast<std::size_t>(fid)] =
        (pi.t_transport_sec + pi.t_coupled_sec > 0.0) ? 1u : 0u;

    const double act_real_b = n_act * sizeof(Real);
    const double pad_real_b = cached_pad_real_b[static_cast<std::size_t>(fid)];

    pi.tier1_setup_bytes =
        static_cast<double>(t1_sel.wire_setup_compact_slots.size()) * act_real_b +
        static_cast<double>(gsz) * sizeof(std::int32_t);
    pi.tier1_return_bytes = static_cast<double>(n_mut_return) * act_real_b;
    pi.tier1_mem_bytes = static_cast<double>(t1_sel.compact_nbf + 3) * pad_real_b +
                         static_cast<double>(gsz) * sizeof(grid *);
    pi.tier2_absorber_bytes = static_cast<double>(std::max(1, n_t2_abs)) * act_real_b;
    pi.tier2_reduce_bytes = static_cast<double>(std::max(2, n_t2_acc)) * act_real_b;
    pi.tier2_mem_bytes = static_cast<double>(n_t2_abs + n_t2_acc) * pad_real_b;
  }

  // Step 6: Build 100% rank-independent multi-level sibling ray-flux edges across active grids!
  // NOTE: Do NOT call `grid::FastSiblingLocatorFindSiblings` here because it skips grid pairs
  // where neither grid is owned by `MyProcessorNumber`, which would produce rank-divergent graphs!
  std::vector<RTRayFluxEdge> flux_edges;
  if (MetaData != nullptr) {
    const bool allow_per = (RadiativeTransferPeriodicBoundary != FALSE);
    bool per_axis[3] = {false, false, false};
    for (int d = 0; d < 3; ++d) {
      per_axis[d] = allow_per && (MetaData->LeftFaceBoundaryCondition[d] == periodic ||
                                  MetaData->RightFaceBoundaryCondition[d] == periodic);
    }
    constexpr int kBinDim = 32;
    constexpr int kNumBins = kBinDim * kBinDim * kBinDim;
    std::vector<std::vector<int>> bins;

    int fid_cursor = 0;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      const int ng = nGrids[l];
      if (ng <= 1) {
        fid_cursor += ng;
        continue;
      }
      CachedLevelFluxAdj &cadj = cached_level_adj_[static_cast<std::size_t>(l)];
      // Cache miss: recompute 32^3 binned touching pairs in parallel and sort deterministically.
      if (!cadj.pairs_valid) {
        cadj.pairs_valid = true;
        cadj.touching_pairs.clear();
        if (bins.empty()) {
          bins.resize(kNumBins);
        }
        double lvl_lo[3], lvl_hi[3];
        const RTGridGeomPOD &g0 = plan_inputs[static_cast<std::size_t>(fid_cursor)].geom;
        for (int d = 0; d < 3; ++d) {
          lvl_lo[d] = static_cast<double>(g0.left_edge[d]);
          lvl_hi[d] = static_cast<double>(g0.right_edge[d]);
        }
        for (int k = 1; k < ng; ++k) {
          const RTGridGeomPOD &gm = plan_inputs[static_cast<std::size_t>(fid_cursor + k)].geom;
          for (int d = 0; d < 3; ++d) {
            lvl_lo[d] = std::min(lvl_lo[d], static_cast<double>(gm.left_edge[d]));
            lvl_hi[d] = std::max(lvl_hi[d], static_cast<double>(gm.right_edge[d]));
          }
        }
        double lvl_span[3];
        for (int d = 0; d < 3; ++d) {
          lvl_span[d] = lvl_hi[d] - lvl_lo[d];
        }
        for (auto &b : bins) {
          b.clear();
        }
        auto bin_range = [&](double lo, double hi, int dim, int &b0, int &b1) {
          const double org = lvl_lo[dim];
          const double w = lvl_span[dim];
          if (!(w > 0.0)) {
            b0 = b1 = 0;
            return;
          }
          b0 = std::clamp(static_cast<int>(std::floor(((lo - org) / w) * kBinDim)), 0, kBinDim - 1);
          b1 = std::clamp(static_cast<int>(std::floor(((hi - org) / w) * kBinDim)), 0, kBinDim - 1);
        };
        // Collect unique grid indices per 32^3 spatial bin before parallel pair testing.
        for (int k = 0; k < ng; ++k) {
          const RTGridGeomPOD &gm = plan_inputs[static_cast<std::size_t>(fid_cursor + k)].geom;
          int b0[3], b1[3];
          for (int d = 0; d < 3; ++d) {
            bin_range(static_cast<double>(gm.left_edge[d]), static_cast<double>(gm.right_edge[d]),
                      d, b0[d], b1[d]);
          }
          for (int bz = b0[2]; bz <= b1[2]; ++bz) {
            for (int by = b0[1]; by <= b1[1]; ++by) {
              for (int bx = b0[0]; bx <= b1[0]; ++bx) {
                bins[(bz * kBinDim + by) * kBinDim + bx].push_back(k);
              }
            }
          }
        }
        // Test padded AABB adjacency (with periodic wrap) per OpenMP thread.
        const int nthr = (ng >= 256) ? std::max(1, enzo_omp::max_threads()) : 1;
        std::vector<std::vector<std::pair<int, int>>> thr_pairs(static_cast<std::size_t>(nthr));
#ifdef _OPENMP
#pragma omp parallel num_threads(nthr)
#endif
        {
#ifdef _OPENMP
          const int tid = (nthr > 1) ? omp_get_thread_num() : 0;
#else
          const int tid = 0;
#endif
          auto &my_pairs = thr_pairs[static_cast<std::size_t>(tid)];
          std::vector<int> seen_stamp(static_cast<std::size_t>(ng), -1);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
          // Compute touching-pair AABBs against candidate neighbors in overlapping bins.
          for (int ia = 0; ia < ng; ++ia) {
            const RTGridGeomPOD &gu = plan_inputs[static_cast<std::size_t>(fid_cursor + ia)].geom;
            const double pad = 0.5 * static_cast<double>(gu.dx);
            int q0[3], q1[3];
            for (int d = 0; d < 3; ++d) {
              if (per_axis[d] && (static_cast<double>(gu.left_edge[d]) - pad <=
                                      static_cast<double>(DomainLeftEdge[d]) ||
                                  static_cast<double>(gu.right_edge[d]) + pad >=
                                      static_cast<double>(DomainRightEdge[d]))) {
                q0[d] = 0;
                q1[d] = kBinDim - 1;
              } else {
                bin_range(static_cast<double>(gu.left_edge[d]) - pad,
                          static_cast<double>(gu.right_edge[d]) + pad, d, q0[d], q1[d]);
              }
            }
            // Check 3D AABB overlap against padded neighbor box (with periodic wrap).
            for (int bz = q0[2]; bz <= q1[2]; ++bz) {
              for (int by = q0[1]; by <= q1[1]; ++by) {
                for (int bx = q0[0]; bx <= q1[0]; ++bx) {
                  for (int ib : bins[(bz * kBinDim + by) * kBinDim + bx]) {
                    if (ib <= ia || seen_stamp[static_cast<std::size_t>(ib)] == ia) {
                      continue;
                    }
                    seen_stamp[static_cast<std::size_t>(ib)] = ia;
                    const RTGridGeomPOD &gv =
                        plan_inputs[static_cast<std::size_t>(fid_cursor + ib)].geom;
                    bool touches = true;
                    for (int d = 0; d < 3; ++d) {
                      const double lu = static_cast<double>(gu.left_edge[d]) - pad;
                      const double ru = static_cast<double>(gu.right_edge[d]) + pad;
                      const double lv = static_cast<double>(gv.left_edge[d]);
                      const double rv = static_cast<double>(gv.right_edge[d]);
                      bool ok_d = (std::max(lu, lv) <= std::min(ru, rv));
                      if (!ok_d && per_axis[d]) {
                        const double w = static_cast<double>(dom_w[d]);
                        ok_d = (std::max(lu, lv + w) <= std::min(ru, rv + w)) ||
                               (std::max(lu, lv - w) <= std::min(ru, rv - w));
                      }
                      if (!ok_d) {
                        touches = false;
                        break;
                      }
                    }
                    if (touches) {
                      my_pairs.emplace_back(ia, ib);
                    }
                  }
                }
              }
            }
          }
        }
        for (int t = 0; t < nthr; ++t) {
          cadj.touching_pairs.insert(cadj.touching_pairs.end(),
                                     thr_pairs[static_cast<std::size_t>(t)].begin(),
                                     thr_pairs[static_cast<std::size_t>(t)].end());
        }
        std::sort(cadj.touching_pairs.begin(), cadj.touching_pairs.end());
        // Build CSR index keyed by first endpoint so active-only Step 6 skips ~94% idle grids.
        cadj.pair_off.assign(static_cast<std::size_t>(ng) + 1u, 0);
        for (const auto &pr : cadj.touching_pairs) {
          cadj.pair_off[static_cast<std::size_t>(pr.first) + 1u] += 1;
        }
        for (int k = 0; k < ng; ++k) {
          cadj.pair_off[static_cast<std::size_t>(k) + 1u] +=
              cadj.pair_off[static_cast<std::size_t>(k)];
        }
        cadj.pair_nbr.resize(cadj.touching_pairs.size());
        for (std::size_t ei = 0; ei < cadj.touching_pairs.size(); ++ei) {
          cadj.pair_nbr[ei] = cadj.touching_pairs[ei].second;
        }
      }
      // Emit ray-flux edges only for pairs where both endpoints carry active RT work,
      // skipping ~94% of idle grids in O(1) via the cached CSR adjacency.
      for (int ia = 0; ia < ng; ++ia) {
        const int fu = fid_cursor + ia;
        if (grid_rt_active[static_cast<std::size_t>(fu)] == 0u) {
          continue;
        }
        const int e_beg = cadj.pair_off[static_cast<std::size_t>(ia)];
        const int e_end = cadj.pair_off[static_cast<std::size_t>(ia) + 1u];
        if (e_beg >= e_end) {
          continue;
        }
        const double linear_cells = cached_lin_cells[static_cast<std::size_t>(fu)];
        const double face_b = 2.0 * linear_cells * linear_cells * sizeof(GroupPhotonList);
        const double seg_u = pred_segs[static_cast<std::size_t>(fu)];
        for (int ei = e_beg; ei < e_end; ++ei) {
          const int fv = fid_cursor + cadj.pair_nbr[static_cast<std::size_t>(ei)];
          if (grid_rt_active[static_cast<std::size_t>(fv)] == 0u) {
            continue;
          }
          const double seg_v = pred_segs[static_cast<std::size_t>(fv)];
          const double est_cross_b =
              0.25 * ((seg_u + seg_v) / linear_cells) * sizeof(GroupPhotonList);
          flux_edges.push_back({std::min(fu, fv), std::max(fu, fv), std::max(face_b, est_cross_b)});
        }
      }
      fid_cursor += ng;
    }
  }

  // Step 7: Synchronize comm bandwidth/overhead priors and solve the ATPHR plan.
  const enzo::topo::TopologyInfo &topo = enzo::topo::DiscoverHardwareTopology();
  enzo::topo::TierCommModel comm_model =
      det_lb ? enzo::topo::MakeAnalyticalTierCommModel() : enzo::topo::GlobalTierCommModel();
  double glb_ov_pair[2] = {comm_model.gamma_stage_sec_per_byte,
                           det_lb ? 0.0 : measured_overlay_overhead_sec_};
#ifdef USE_MPI
  if (!det_lb && NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, glb_ov_pair, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  comm_model.gamma_stage_sec_per_byte = glb_ov_pair[0];
  // On discrete GPUs, Tier-1/Tier-2 overlay staging requires D2H/H2D + SubgridMarker teardown
  // (~0.25-0.35 s). Seed a conservative cold-start floor before the first activation so a single
  // k_sub=1 restart call does not misfire and degrade coupled-chemistry residency.
  const double cold_gpu_ov_floor =
      (gpu_on && !enzo::target::unified_memory_compiled() && !det_lb &&
       RadiativeTransferLoadBalanceHysteresis > Real(0.0) && glb_ov_pair[1] <= 0.0)
          ? 0.25
          : 0.0;
  const double sync_overlay_overhead_sec = std::max(glb_ov_pair[1], cold_gpu_ov_floor);

  RTLoadBalanceConfig cfg{};
  cfg.mode = RadiativeTransferLoadBalance;
  cfg.max_replicas = RadiativeTransferLoadBalanceMaxReplicas;
  cfg.cost_model = det_lb ? 0 : RadiativeTransferLoadBalanceCostModel;
  cfg.hysteresis = static_cast<double>(RadiativeTransferLoadBalanceHysteresis);
  cfg.observed_overlay_overhead_sec = sync_overlay_overhead_sec;
  // Probe runtime node shared-memory availability once per process.
  {
#ifdef USE_MPI
    if (cached_shm_avail_ < 0) {
      int local_shm_avail = 0;
      if (!gpu_on && topo.num_ranks > topo.num_nodes) {
        const auto &mpi_topo_chk = enzo::mpi::Topology::ensure_initialized();
        if (cpu_node_arena_.using_mpi_shared_win() || mpi_topo_chk.node_comm_is_shared()) {
          local_shm_avail = 1;
        }
#if defined(__linux__)
        else if (access("/dev/shm", R_OK | W_OK | X_OK) == 0) {
          local_shm_avail = 1;
        }
#endif
      }
      int global_shm_avail = local_shm_avail;
      if (!gpu_on && NumberOfProcessors > 1) {
        MPI_Allreduce(&local_shm_avail, &global_shm_avail, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      }
      cached_shm_avail_ = (global_shm_avail != 0) ? 1 : 0;
    }
    cfg.node_shared_memory_available = (!gpu_on && cached_shm_avail_ != 0);
#else
    cfg.node_shared_memory_available = false;
#endif
  }
  if (cfg.hysteresis > 0.0 && 1.25 * sync_overlay_overhead_sec > cfg.min_benefit_sec) {
    cfg.min_benefit_sec = 1.25 * sync_overlay_overhead_sec;
  }
  if (loop_time && dtPhoton > Real(0.0) && grid_time > PhotonTime) {
    const double raw_k =
        std::ceil(static_cast<double>(grid_time - PhotonTime) / static_cast<double>(dtPhoton));
    cfg.expected_substeps = std::clamp(static_cast<int>(raw_k), 1, 64);
  } else {
    cfg.expected_substeps = 1;
  }

  // Compute deterministic parked home-rank and home-node memory baselines across all ranks
  // using cached grid footprints (eliminating 41k redundant get_grid_3d_layout calls).
  const int nranks_topo = std::max(1, topo.num_ranks);
  const int nnodes_topo = std::max(1, topo.num_nodes);
  std::vector<double> base_rank_mem(static_cast<std::size_t>(nranks_topo), 0.0);
  std::vector<double> base_node_mem(static_cast<std::size_t>(nnodes_topo), 0.0);
  const double cnbf_d = static_cast<double>(std::max(0, canonical_nbf_));
  for (int fid = 0; fid < total_grids_; ++fid) {
    const double home_bytes =
        cnbf_d * cached_pad_real_b[static_cast<std::size_t>(fid)] +
        static_cast<double>(cached_gsz[static_cast<std::size_t>(fid)]) * sizeof(grid *);
    const int hp = std::clamp(home_procs_[static_cast<std::size_t>(fid)], 0, nranks_topo - 1);
    base_rank_mem[static_cast<std::size_t>(hp)] += home_bytes;
    const int hn = (hp < static_cast<int>(topo.ranks.size()))
                       ? std::clamp(topo.ranks[hp].node_id, 0, nnodes_topo - 1)
                       : 0;
    base_node_mem[static_cast<std::size_t>(hn)] += home_bytes;
  }

  ComputeATPHRLoadBalancePlan(plan_inputs.data(), total_grids_,
                              flux_edges.empty() ? nullptr : flux_edges.data(),
                              static_cast<int>(flux_edges.size()), topo, comm_model,
                              base_rank_mem.data(), base_node_mem.data(), cfg, plan_);

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    static int s_ov_diag_cnt = 0;
    static const bool s_ov_diag = []() noexcept {
      const char *e = std::getenv("ENZO_RT_OV_DIAG");
      return (e != nullptr && e[0] != '\0' && e[0] != '0');
    }();
    if (s_ov_diag && s_ov_diag_cnt < 12) {
      ++s_ov_diag_cnt;
      const int g0 = (!topo.ranks.empty()) ? topo.ranks[0].gpu_domain_id : -1;
      const int g1 = (topo.ranks.size() > 1u) ? topo.ranks[1].gpu_domain_id : -1;
      enzo::print(
          "[RT_OV_DIAG #{}] active={} gated={} k_sub={} n_act={} t_home={:.5f}s "
          "t_plan={:.5f}s tau_t1={:.5f}s tau_t2={:.5f}s obs_ov={:.5f}s moved={} rep={} "
          "gpu_dom={},{}\n",
          s_ov_diag_cnt, plan_.active ? 1 : 0, plan_.hysteresis_gated_off ? 1 : 0,
          cfg.expected_substeps, plan_.active_rt_grids, plan_.t_home_per_step_sec,
          plan_.t_plan_compute_per_step_sec, plan_.t_tier1_comm_total_sec,
          plan_.t_tier2_comm_per_step_sec, sync_overlay_overhead_sec, plan_.tier1_moved_grids,
          plan_.total_secondary_replicas, g0, g1);
    }
  }

  if (!plan_.active) {
    // Very slowly decay measured overhead when gated off so thrashing stays suppressed
    // while genuinely larger future RT steps can still re-probe cleanly.
    if (measured_overlay_overhead_sec_ > kDefaultMinHysteresisBenefitSec) {
      measured_overlay_overhead_sec_ =
          std::max(kDefaultMinHysteresisBenefitSec, measured_overlay_overhead_sec_ * 0.99);
    }
    if (!det_lb_early && plan_.hysteresis_gated_off) {
      if (gpu_on && cur_exp_substeps <= 1 && gated_off_total_grids_ > 0 &&
          std::abs(total_grids_ - gated_off_total_grids_) * 20 <= gated_off_total_grids_) {
        gated_off_backoff_ = std::min(128, std::max(16, gated_off_backoff_ * 2));
      } else {
        gated_off_backoff_ = 16;
      }
      gated_off_cooldown_ = gated_off_backoff_;
      gated_off_total_grids_ = total_grids_;
      gated_off_expected_substeps_ = cur_exp_substeps;
    } else {
      gated_off_cooldown_ = 0;
      gated_off_backoff_ = 16;
    }
    canonical_schema_cached_ = false;
    canonical_nbf_ = 0;
    out_local_emitters = std::move(home_emitters);
    return SUCCESS;
  }
  gated_off_cooldown_ = 0;
  gated_off_backoff_ = 16;

  // Step 8: Activate the overlay, stage Tier-1 grids, and allocate Tier-2 replica buffers.
  active_ = true;
  sm_broadcast_done_ = false;
  for (const RTReplicaGroupPlan &grp : plan_.replica_groups) {
    if (grp.num_replicas > 1 && grp.grid_flat_id >= 0 && grp.grid_flat_id < total_grids_) {
      grid_replicated_flag_[static_cast<std::size_t>(grp.grid_flat_id)] = 1;
    }
  }

  if (ApplyTier1Setup(home_emitters, out_local_emitters) == FAIL) {
    canonical_schema_cached_ = false;
    canonical_nbf_ = 0;
    return FAIL;
  }
  if (PrepareTier2Structures() == FAIL) {
    canonical_schema_cached_ = false;
    canonical_nbf_ = 0;
    return FAIL;
  }

  // Also share any emitter hosted on a Tier-2 replicated grid with all secondary replicas of that
  // grid so `EmitSubstepPhotons` executes parallax-aware 48-cone sharding locally on each replica!
  if (plan_.has_tier2_replicas) {
    std::vector<CoalescedEmitter> rep_emitters;
    if (RefreshSubstepEmitters(Grids, nGrids, local_raw_sources, /*sources_changed=*/true,
                               rep_emitters) == FAIL) {
      canonical_schema_cached_ = false;
      canonical_nbf_ = 0;
      return FAIL;
    }
    out_local_emitters = std::move(rep_emitters);
  }

  // Drop cached device markers so next transport sees the newly installed overlay layout.
  enzo_rt::InvalidateSubgridMarkerDeviceCache();
  last_setup_wall_sec_ = std::max(0.0, enzo_omp::profile_wtime() - t_ov_setup0);
#else
  out_local_emitters.clear();
#endif
  return SUCCESS;
}

// Purpose:
//   Executes Tier-1 grid ownership transfers for the active ATPHR plan, populating compact
//   baryon proxy slabs on each moved grid's designated `primary_proc[fid]` and routing its
//   emitters and optional carried photon packages.
//
// Wire Payload & Layout:
//   Per moved grid: fixed header (`fid`, field counts, `gsz`, `act`, emitter/photon counts,
//   `Time`, `dtFixed`), home `FieldType[]`, int32-flattened `SubgridMarker` IDs, tightly packed
//   interior subboxes for `wire_setup_orig_slots`, moved `CoalescedEmitter` records, and
//   `PhotonBuffer` records when `RadiativeTransferAdaptiveTimestep == FALSE`.
//
// Algorithm Steps:
//   Step 1: Fast-path when `!plan_.has_tier1_moves` (retain local primary emitters only).
//   Step 2: Partition home emitters into stay-local vs outgoing buckets keyed by `flat_id`.
//   Step 3: Stage wire-input fields to host on GPU, compute per-peer byte offsets, and pack
//           outgoing grids in parallel (CPU-only OpenMP when `!gpu_on`).
//   Step 4: Exchange via `SparseExchangeNBX(kRtOverlayTier1SetupNbx)`, save proxy metadata,
//           allocate compact slabs (`compact_nbf + 3`), rebuild `SubgridMarker`, unpack
//           interior fields and carried photons in parallel on CPU.
//   Step 5: Apply `ProcessorNumber = primary_proc[fid]` uniformly across all ranks.
//
// Collective / Residency Invariants:
//   Collective over `MPI_COMM_WORLD`. Preserves persistent hydro/gravity MPI plans by leaving
//   home slabs parked on `home_proc` and rewriting only `ProcessorNumber` metadata.
int RTLoadBalanceOverlay::ApplyTier1Setup(
    [[maybe_unused]] const std::vector<CoalescedEmitter> &home_emitters,
    std::vector<CoalescedEmitter> &out_primary_emitters) {
#ifdef TRANSFER
  // Step 1: Fast-path when no Tier-1 moves are planned.
  tier1_primary_states_.clear();
  tier1_shm_slots_.clear();
  tier1_shm_slot_by_fid_.clear();
  tier1_shm_active_ = false;
  out_primary_emitters.clear();

  if (!plan_.has_tier1_moves) {
    for (const CoalescedEmitter &em : home_emitters) {
      if (em.host_flat_id >= 0 &&
          plan_.primary_proc[static_cast<std::size_t>(em.host_flat_id)] == MyProcessorNumber) {
        out_primary_emitters.push_back(em);
      }
    }
    return SUCCESS;
  }

  // Step 2: Index home emitters by host_flat_id so moved grids carry their emitters to
  // `primary_proc[g]`.
  std::unordered_map<int, std::vector<std::size_t>> emitters_by_fid;
  for (std::size_t k = 0; k < home_emitters.size(); ++k) {
    const int fid = home_emitters[k].host_flat_id;
    if (fid >= 0 && fid < total_grids_) {
      if (plan_.primary_proc[static_cast<std::size_t>(fid)] == MyProcessorNumber &&
          home_procs_[static_cast<std::size_t>(fid)] == MyProcessorNumber) {
        out_primary_emitters.push_back(home_emitters[k]);
      } else if (home_procs_[static_cast<std::size_t>(fid)] == MyProcessorNumber) {
        emitters_by_fid[fid].push_back(k);
      }
    }
  }

#ifdef USE_MPI
  // Step 3: Build deterministic same-node POSIX /dev/shm Tier-1 layout (zero MPI, zero
  // per-substep malloc/zero-fill/munmap) when running on CPU with adaptive RT, and route
  // any cross-node or photon-carrying moves through known_peer_exchange_p2p.
  const bool carry_photons = (RadiativeTransferAdaptiveTimestep == FALSE);
  const bool gpu_on = enzo::target::gpu_active();
  const auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const auto &hw_topo = enzo::topo::DiscoverHardwareTopology();
  const int my_node = (MyProcessorNumber < static_cast<int>(hw_topo.ranks.size()))
                          ? hw_topo.ranks[MyProcessorNumber].node_id
                          : mpi_topo.node_id();

  struct Tier1ShmSetupHdr {
    std::int32_t fid = -1;
    std::int32_t orig_nbf = 0;
    std::int32_t compact_nbf = 0;
    std::int32_t n_wire = 0;
    std::int32_t gsz = 1;
    std::int32_t act = 1;
    enzo::Coord home_time = static_cast<enzo::Coord>(0);
    enzo::Real home_dt = static_cast<enzo::Real>(0);
    int orig_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  };

  // Enumerate same-node Tier-1 moves and lay out 128-byte aligned SHM setup/teardown slots.
  const bool single_node_world =
      (mpi_topo.node_comm() != MPI_COMM_NULL && mpi_topo.node_size() == NumberOfProcessors);
  tier1_shm_slot_by_fid_.assign(static_cast<std::size_t>(std::max(0, total_grids_)), -1);
  if (!gpu_on && !carry_photons && mpi_topo.node_size() > 1 &&
      mpi_topo.node_comm() != MPI_COMM_NULL && canonical_nbf_ > 0) {
    const std::size_t max_fields_u = static_cast<std::size_t>(canonical_nbf_);
    const Tier1FieldSelection canon_sel =
        select_tier1_compact_fields(canonical_ft_.data(), canonical_nbf_);
    const std::size_t max_setup_fields =
        std::min(max_fields_u, std::max<std::size_t>(1u, canon_sel.wire_setup_orig_slots.size()));
    const std::size_t max_td_fields = std::min(
        max_fields_u, std::max<std::size_t>(1u, static_cast<std::size_t>(canon_sel.compact_nbf)));
    std::size_t setup_bytes = 0;
    std::size_t td_bytes = 0;
    for (int fid = 0; fid < total_grids_; ++fid) {
      const int hp = home_procs_[static_cast<std::size_t>(fid)];
      const int pp = plan_.primary_proc[static_cast<std::size_t>(fid)];
      if (hp == pp) {
        continue;
      }
      const int hp_node =
          (hp < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[hp].node_id : 0;
      const int pp_node =
          (pp < static_cast<int>(hw_topo.ranks.size())) ? hw_topo.ranks[pp].node_id : 0;
      if (hp_node != my_node || pp_node != my_node) {
        continue;
      }
      Tier1ShmSlotLayout sl{};
      sl.fid = fid;
      sl.home_proc = hp;
      sl.primary_proc = pp;
      int eidx[3] = {0, 0, 0};
      get_grid_3d_layout(flat_grids_[static_cast<std::size_t>(fid)], sl.dims, sl.sidx, eidx,
                         sl.adims, sl.gsz, sl.act);

      // Compute 128-byte aligned setup and teardown byte offsets for this same-node move.
      sl.setup_off = enzo::staging::align128(setup_bytes);
      const std::size_t sm_off_rel = enzo::staging::align128(sizeof(Tier1ShmSetupHdr));
      const std::size_t wire_off_rel = enzo::staging::align128(
          sm_off_rel + static_cast<std::size_t>(sl.gsz) * sizeof(std::int32_t));
      setup_bytes = enzo::staging::align128(sl.setup_off + wire_off_rel +
                                            max_setup_fields * static_cast<std::size_t>(sl.act) *
                                                sizeof(enzo::Real));

      sl.td_off = enzo::staging::align128(td_bytes);
      const std::size_t td_hdr_slots_rel =
          enzo::staging::align128(256u + max_fields_u * sizeof(int));
      td_bytes = enzo::staging::align128(sl.td_off + td_hdr_slots_rel +
                                         max_td_fields * static_cast<std::size_t>(sl.act) *
                                             sizeof(enzo::Real));

      tier1_shm_slots_.push_back(sl);
    }

    if (!tier1_shm_slots_.empty()) {
      const std::size_t req_shm = std::max(setup_bytes, td_bytes);
      const bool already_t1_shm_ready =
          (single_node_world && tier1_shm_arena_.using_mpi_shared_win() &&
           tier1_shm_arena_.base_ptr() != nullptr && req_shm <= tier1_shm_arena_.allocated_bytes());
      if (!already_t1_shm_ready) {
        tier1_shm_arena_.EnsureCollective(req_shm, mpi_topo.node_comm(), /*zero_fill=*/false);
      }
      if (tier1_shm_arena_.using_mpi_shared_win() && tier1_shm_arena_.base_ptr() != nullptr) {
        tier1_shm_active_ = true;
        tier1_shm_max_fields_ = max_fields_u;
        tier1_shm_max_setup_fields_ = max_setup_fields;
        tier1_shm_max_td_fields_ = max_td_fields;
        for (std::size_t si = 0; si < tier1_shm_slots_.size(); ++si) {
          tier1_shm_slot_by_fid_[static_cast<std::size_t>(tier1_shm_slots_[si].fid)] =
              static_cast<int>(si);
        }
      } else {
        tier1_shm_slots_.clear();
      }
    }
  }

  // Same-node POSIX /dev/shm Tier-1 pack + barrier + parallel unpack.
  if (tier1_shm_active_) {
    char *const shm_base = static_cast<char *>(tier1_shm_arena_.base_ptr());
    std::vector<int> local_shm_send_idxs;
    std::vector<int> local_shm_recv_idxs;
    for (int si = 0; si < static_cast<int>(tier1_shm_slots_.size()); ++si) {
      if (tier1_shm_slots_[static_cast<std::size_t>(si)].home_proc == MyProcessorNumber) {
        local_shm_send_idxs.push_back(si);
      } else if (tier1_shm_slots_[static_cast<std::size_t>(si)].primary_proc == MyProcessorNumber) {
        local_shm_recv_idxs.push_back(si);
      }
    }

    // Pack outgoing Tier-1 SubgridMarker IDs and active baryon fields into SHM slots in parallel.
    const int n_shm_send = static_cast<int>(local_shm_send_idxs.size());
    enzo_omp::ParallelExceptionGuard pack_exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (n_shm_send >= 2) schedule(dynamic, 1)
#endif
    for (int k = 0; k < n_shm_send; ++k) {
      pack_exc_guard.run([&]() -> int {
        const Tier1ShmSlotLayout &sl = tier1_shm_slots_[static_cast<std::size_t>(
            local_shm_send_idxs[static_cast<std::size_t>(k)])];
        grid *g = flat_grids_[static_cast<std::size_t>(sl.fid)];
        Tier1ShmSetupHdr hdr{};
        hdr.fid = static_cast<std::int32_t>(sl.fid);
        hdr.orig_nbf = static_cast<std::int32_t>(g->ReturnNumberOfBaryonFields());
        g->ReturnFieldType(hdr.orig_ft);
        const Tier1FieldSelection sel = select_tier1_compact_fields(hdr.orig_ft, hdr.orig_nbf);
        if (static_cast<std::size_t>(std::max(0, hdr.orig_nbf)) > tier1_shm_max_fields_ ||
            sel.wire_setup_orig_slots.size() > tier1_shm_max_setup_fields_) {
          ENZO_VFAIL(
              "RTLoadBalanceOverlay::ApplyTier1Setup: grid {} schema ({} fields, {} setup wire) "
              "exceeds Tier-1 SHM slot capacity ({}, {}).\n",
              sl.fid, hdr.orig_nbf, sel.wire_setup_orig_slots.size(), tier1_shm_max_fields_,
              tier1_shm_max_setup_fields_);
        }
        hdr.compact_nbf = static_cast<std::int32_t>(sel.compact_nbf);
        hdr.n_wire = static_cast<std::int32_t>(sel.wire_setup_compact_slots.size());
        hdr.gsz = static_cast<std::int32_t>(sl.gsz);
        hdr.act = static_cast<std::int32_t>(sl.act);
        hdr.home_time = g->ReturnTime();
        hdr.home_dt = g->ReturnTimeStep();

        std::uint8_t *slot_ptr = reinterpret_cast<std::uint8_t *>(shm_base + sl.setup_off);
        std::memcpy(slot_ptr, &hdr, sizeof(hdr));

        // Serialize SubgridMarker grid flat IDs after the 128-byte aligned setup header.
        const std::size_t sm_off_rel = enzo::staging::align128(sizeof(Tier1ShmSetupHdr));
        auto *sm_dst = reinterpret_cast<std::int32_t *>(slot_ptr + sm_off_rel);
        if (g->SubgridMarker != nullptr) {
          grid *const *sm_ptr = g->SubgridMarker;
          const std::int32_t self_fid = static_cast<std::int32_t>(sl.fid);
          for (int c = 0; c < sl.gsz; ++c) {
            grid *mg = sm_ptr[c];
            sm_dst[c] =
                (mg == g)
                    ? self_fid
                    : ((mg != nullptr) ? static_cast<std::int32_t>(mg->GetRTGridFlatID()) : -1);
          }
        } else {
          std::fill_n(sm_dst, sl.gsz, static_cast<std::int32_t>(-1));
        }

        // Pack active-interior baryon slices at 128-byte aligned offset after SubgridMarker IDs.
        const std::size_t wire_off_rel = enzo::staging::align128(
            sm_off_rel + static_cast<std::size_t>(sl.gsz) * sizeof(std::int32_t));
        std::uint8_t *wire_dst = slot_ptr + wire_off_rel;
        const std::size_t act_bytes = static_cast<std::size_t>(sl.act) * sizeof(enzo::Real);
        for (std::size_t w = 0; w < sel.wire_setup_orig_slots.size(); ++w) {
          const int orig_slot = sel.wire_setup_orig_slots[w];
          enzo::staging::pack_subbox_3d_bytes<enzo::Real>(
              g->BaryonField[orig_slot], sl.dims, sl.sidx, sl.adims, wire_dst + w * act_bytes);
        }
        return SUCCESS;
      });
    }
    pack_exc_guard.check_or_rethrow();

    tier1_shm_arena_.SyncWriteToReaders(mpi_topo.node_comm());

    // Snapshot proxy grids' original metadata serially before parallel SHM unpacking.
    struct ShmRecvPrep {
      int slot_idx = -1;
      Tier1ShmSetupHdr hdr{};
      Tier1FieldSelection sel{};
    };
    const int n_shm_recv = static_cast<int>(local_shm_recv_idxs.size());
    std::vector<ShmRecvPrep> shm_rpreps(static_cast<std::size_t>(n_shm_recv));
    for (int k = 0; k < n_shm_recv; ++k) {
      const int si = local_shm_recv_idxs[static_cast<std::size_t>(k)];
      const Tier1ShmSlotLayout &sl = tier1_shm_slots_[static_cast<std::size_t>(si)];
      const std::uint8_t *slot_ptr =
          reinterpret_cast<const std::uint8_t *>(shm_base + sl.setup_off);
      ShmRecvPrep &rp = shm_rpreps[static_cast<std::size_t>(k)];
      rp.slot_idx = si;
      std::memcpy(&rp.hdr, slot_ptr, sizeof(rp.hdr));
      rp.sel = select_tier1_compact_fields(rp.hdr.orig_ft, rp.hdr.orig_nbf);

      grid *g = flat_grids_[static_cast<std::size_t>(sl.fid)];
      Tier1PrimarySavedState st{};
      st.flat_id = sl.fid;
      st.home_proc = sl.home_proc;
      st.orig_nbf = g->ReturnNumberOfBaryonFields();
      st.orig_time = g->ReturnTime();
      st.orig_old_time = g->OldTime;
      st.orig_dt = g->ReturnTimeStep();
      int proxy_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      g->ReturnFieldType(proxy_ft);
      for (int f = 0; f < st.orig_nbf; ++f) {
        st.orig_field_types[static_cast<std::size_t>(f)] = proxy_ft[f];
      }
      st.compact_nbf = rp.sel.compact_nbf;
      st.compact_to_orig_slot = rp.sel.compact_to_orig;
      st.borrowed_sm = true;
      tier1_primary_states_.emplace(sl.fid, st);
    }

    // Ensure reusable SubgridMarker pointer pools are sized before parallel unpack.
    if (static_cast<int>(tier1_sm_pool_.size()) < n_shm_recv) {
      tier1_sm_pool_.resize(static_cast<std::size_t>(n_shm_recv));
    }
    for (int k = 0; k < n_shm_recv; ++k) {
      const Tier1ShmSlotLayout &sl = tier1_shm_slots_[static_cast<std::size_t>(
          shm_rpreps[static_cast<std::size_t>(k)].slot_idx)];
      auto &sm_vec = tier1_sm_pool_[static_cast<std::size_t>(k)];
      if (static_cast<int>(sm_vec.size()) < sl.gsz) {
        sm_vec.resize(static_cast<std::size_t>(sl.gsz));
      }
    }

    enzo_omp::ParallelExceptionGuard shm_exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (n_shm_recv >= 2) schedule(dynamic, 1)
#endif
    for (int k = 0; k < n_shm_recv; ++k) {
      shm_exc_guard.run([&]() -> int {
        const ShmRecvPrep &rp = shm_rpreps[static_cast<std::size_t>(k)];
        const Tier1ShmSlotLayout &sl = tier1_shm_slots_[static_cast<std::size_t>(rp.slot_idx)];
        const std::uint8_t *slot_ptr =
            reinterpret_cast<const std::uint8_t *>(shm_base + sl.setup_off);
        grid *g = flat_grids_[static_cast<std::size_t>(sl.fid)];

        g->SetProcessorNumber(MyProcessorNumber);
        g->SetTime(rp.hdr.home_time);
        g->OldTime = rp.hdr.home_time;
        g->SetTimeStep(rp.hdr.home_dt);

        const int cap_fields = std::min<int>(MAX_NUMBER_OF_BARYON_FIELDS, rp.hdr.compact_nbf + 3);
        g->EnsureBaryonSlabCapacity(cap_fields, sl.gsz, 0, /*zero_new_fields=*/false);
        int mut_nbf = rp.hdr.compact_nbf;
        g->SetNumberOfBaryonFields(mut_nbf);
        for (int f = 0; f < rp.hdr.compact_nbf; ++f) {
          g->FieldType[f] = rp.sel.compact_ft[static_cast<std::size_t>(f)];
        }
        for (int f = rp.hdr.compact_nbf; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
          g->FieldType[f] = FieldUndefined;
          g->BaryonField[f] = nullptr;
        }

        const std::size_t sm_off_rel = enzo::staging::align128(sizeof(Tier1ShmSetupHdr));
        const auto *sm_src = reinterpret_cast<const std::int32_t *>(slot_ptr + sm_off_rel);
        grid **sm_buf = tier1_sm_pool_[static_cast<std::size_t>(k)].data();
        g->DeleteSubgridMarker();
        g->SubgridMarker = sm_buf;
        const std::int32_t self_fid = static_cast<std::int32_t>(sl.fid);
        grid *const *const fg_ptr = flat_grids_.data();
        for (int c = 0; c < sl.gsz; ++c) {
          const std::int32_t mfid = sm_src[c];
          sm_buf[c] = (mfid == self_fid)
                          ? g
                          : ((mfid >= 0 && mfid < total_grids_) ? fg_ptr[mfid] : nullptr);
        }

        // Unpack active baryon slices from SHM and zero non-wired non-RT fields.
        const std::size_t wire_off_rel = enzo::staging::align128(
            sm_off_rel + static_cast<std::size_t>(sl.gsz) * sizeof(std::int32_t));
        const std::uint8_t *wire_src = slot_ptr + wire_off_rel;
        const std::size_t act_bytes = static_cast<std::size_t>(sl.act) * sizeof(enzo::Real);
        bool wired_slot[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        for (int w = 0; w < rp.hdr.n_wire; ++w) {
          const int cs = rp.sel.wire_setup_compact_slots[static_cast<std::size_t>(w)];
          wired_slot[cs] = true;
          if (g->FieldType[cs] == Density) {
            std::fill_n(g->BaryonField[cs], sl.gsz, static_cast<enzo::Real>(tiny_number));
          }
          enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(
              wire_src + static_cast<std::size_t>(w) * act_bytes, sl.dims, sl.sidx, sl.adims,
              g->BaryonField[cs]);
        }
        for (int f = 0; f < rp.hdr.compact_nbf; ++f) {
          if (!wired_slot[f] && g->BaryonField[f] != nullptr) {
            const int ft = g->FieldType[f];
            if (!is_rt_rate_or_output_field(ft) && ft != RaySegments) {
              std::memset(g->BaryonField[f], 0,
                          static_cast<std::size_t>(sl.gsz) * sizeof(enzo::Real));
            }
          }
        }
        g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);

        g->SetRadiation(FALSE);
        g->MarkRTFieldsDirty();
        g->MarkKdissH2IDirty();
        g->SetRTRaySegmentsLastStep(0);
        return SUCCESS;
      });
    }
    shm_exc_guard.check_or_rethrow();
  }

  // If Tier-2 is inactive, forward emitters hosted on same-node SHM-moved grids cleanly.
  // (When Tier-2 is active, SetupForEvolvePhotons immediately calls RefreshSubstepEmitters.)
  if (!plan_.has_tier2_replicas && !gpu_on && !carry_photons) {
    std::map<int, std::vector<CoalescedEmitter>> shm_emit_sends;
    if (tier1_shm_active_) {
      for (const auto &kv : emitters_by_fid) {
        const int fid = kv.first;
        if (fid >= 0 && fid < total_grids_ &&
            tier1_shm_slot_by_fid_[static_cast<std::size_t>(fid)] >= 0) {
          const int pp = plan_.primary_proc[static_cast<std::size_t>(fid)];
          auto &dst_vec = shm_emit_sends[pp];
          for (std::size_t idx : kv.second) {
            CoalescedEmitter moved_em = home_emitters[idx];
            moved_em.owner_rank = pp;
            dst_vec.push_back(moved_em);
          }
        }
      }
    }
    enzo::mpi::SparseExchangeNBX<CoalescedEmitter>(
        shm_emit_sends, enzo::mpi::Tag::kRtOverlayEmittersNbx, MPI_COMM_WORLD,
        [&](int /*src*/, const CoalescedEmitter *arr, std::size_t cnt) {
          out_primary_emitters.insert(out_primary_emitters.end(), arr, arr + cnt);
        });
  }

  // Step 3b & 4: Skip cross-node / fallback P2P completely when single-node SHM handled every move.
  const bool single_node_all_t1_shm = (tier1_shm_active_ && single_node_world);
  if (!single_node_all_t1_shm) {
    std::map<int, std::vector<std::uint8_t>> peer_sends;

    struct Tier1SendTask {
      int fid = -1;
      int pp = 0;
      int orig_nbf = 0;
      int dims[3] = {1, 1, 1};
      int sidx[3] = {0, 0, 0};
      int adims[3] = {1, 1, 1};
      int gsz = 1;
      int act = 1;
      std::int32_t n_emit = 0;
      std::int32_t n_pkg = 0;
      int orig_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      Tier1FieldSelection sel{};
      std::size_t peer_offset = 0;
      std::size_t pkt_bytes = 0;
    };
    std::vector<Tier1SendTask> send_tasks;
    std::map<int, std::size_t> peer_sizes;

    for (int fid = 0; fid < total_grids_; ++fid) {
      const int hp = home_procs_[static_cast<std::size_t>(fid)];
      const int pp = plan_.primary_proc[static_cast<std::size_t>(fid)];
      if (hp == pp || hp != MyProcessorNumber ||
          tier1_shm_slot_by_fid_[static_cast<std::size_t>(fid)] >= 0) {
        continue;
      }

      grid *g = flat_grids_[static_cast<std::size_t>(fid)];
      Tier1SendTask task{};
      task.fid = fid;
      task.pp = pp;
      task.orig_nbf = g->ReturnNumberOfBaryonFields();
      g->ReturnFieldType(task.orig_ft);
      task.sel = select_tier1_compact_fields(task.orig_ft, task.orig_nbf);

      // Stage only wire-transferred input fields to host if device-only resident (Rule #1 / #2).
      if (gpu_on && !task.sel.wire_setup_orig_slots.empty()) {
        g->StageBaryonSubsetToHost(task.sel.wire_setup_orig_slots.data(),
                                   static_cast<int>(task.sel.wire_setup_orig_slots.size()));
      }

      int eidx[3] = {0, 0, 0};
      get_grid_3d_layout(g, task.dims, task.sidx, eidx, task.adims, task.gsz, task.act);

      const auto emit_it = emitters_by_fid.find(fid);
      task.n_emit = (emit_it != emitters_by_fid.end())
                        ? static_cast<std::int32_t>(emit_it->second.size())
                        : 0;
      const PhotonPackageSoA &pkgs = g->ReturnPhotonPackages();
      task.n_pkg = carry_photons ? static_cast<std::int32_t>(pkgs.size()) : 0;

      // Reserve exact byte-aligned wire footprint per grid so OpenMP pack writes are disjoint.
      task.pkt_bytes =
          8 * sizeof(std::int32_t) + sizeof(enzo::Coord) + sizeof(enzo::Real) +
          static_cast<std::size_t>(std::max(0, task.orig_nbf)) * sizeof(int) +
          static_cast<std::size_t>(task.gsz) * sizeof(std::int32_t) +
          task.sel.wire_setup_orig_slots.size() * static_cast<std::size_t>(task.act) *
              sizeof(enzo::Real) +
          static_cast<std::size_t>(std::max(0, task.n_emit)) * sizeof(CoalescedEmitter) +
          static_cast<std::size_t>(std::max(0, task.n_pkg)) * sizeof(PhotonBuffer);
      std::size_t &ps = peer_sizes[pp];
      task.peer_offset = ps;
      ps += task.pkt_bytes;
      send_tasks.push_back(std::move(task));
    }

    for (const auto &kv : peer_sizes) {
      peer_sends[kv.first].resize(kv.second);
    }

    // Allocate each peer buffer once and pack disjoint per-grid slices in parallel on CPU.
    const int n_send_tasks = static_cast<int>(send_tasks.size());
#ifdef _OPENMP
#pragma omp parallel for if (!gpu_on && n_send_tasks >= 2) schedule(dynamic, 1)
#endif
    for (int ti = 0; ti < n_send_tasks; ++ti) {
      const Tier1SendTask &task = send_tasks[static_cast<std::size_t>(ti)];
      grid *g = flat_grids_[static_cast<std::size_t>(task.fid)];
      std::uint8_t *dst = peer_sends.at(task.pp).data() + task.peer_offset;
      std::size_t cur = 0;
      enzo::staging::write_pod_bytes(dst, cur, static_cast<std::int32_t>(task.fid));
      enzo::staging::write_pod_bytes(dst, cur, static_cast<std::int32_t>(task.orig_nbf));
      enzo::staging::write_pod_bytes(dst, cur, static_cast<std::int32_t>(task.sel.compact_nbf));
      enzo::staging::write_pod_bytes(
          dst, cur, static_cast<std::int32_t>(task.sel.wire_setup_compact_slots.size()));
      enzo::staging::write_pod_bytes(dst, cur, static_cast<std::int32_t>(task.gsz));
      enzo::staging::write_pod_bytes(dst, cur, static_cast<std::int32_t>(task.act));
      enzo::staging::write_pod_bytes(dst, cur, task.n_emit);
      enzo::staging::write_pod_bytes(dst, cur, task.n_pkg);
      enzo::staging::write_pod_bytes(dst, cur, g->ReturnTime());
      enzo::staging::write_pod_bytes(dst, cur, g->ReturnTimeStep());
      if (task.orig_nbf > 0) {
        const std::size_t ft_b = static_cast<std::size_t>(task.orig_nbf) * sizeof(int);
        std::memcpy(dst + cur, task.orig_ft, ft_b);
        cur += ft_b;
      }

      // SubgridMarker -> int32 FlatIDs packed byte-aligned into wire buffer
      if (g->SubgridMarker != nullptr) {
        grid *const *sm_ptr = g->SubgridMarker;
        const std::int32_t self_fid = static_cast<std::int32_t>(task.fid);
        for (int c = 0; c < task.gsz; ++c) {
          grid *mg = sm_ptr[c];
          const std::int32_t mfid =
              (mg == g) ? self_fid
                        : ((mg != nullptr) ? static_cast<std::int32_t>(mg->GetRTGridFlatID()) : -1);
          enzo::staging::write_pod_bytes(dst, cur, mfid);
        }
      } else {
        const std::int32_t minus_one = -1;
        for (int c = 0; c < task.gsz; ++c) {
          enzo::staging::write_pod_bytes(dst, cur, minus_one);
        }
      }

      // Interior `nx * ny * nz` cells packed directly into wire buffer
      for (std::size_t w = 0; w < task.sel.wire_setup_orig_slots.size(); ++w) {
        const int orig_slot = task.sel.wire_setup_orig_slots[w];
        enzo::staging::pack_subbox_3d_bytes<enzo::Real>(g->BaryonField[orig_slot], task.dims,
                                                        task.sidx, task.adims, dst + cur);
        cur += static_cast<std::size_t>(task.act) * sizeof(enzo::Real);
      }

      if (task.n_emit > 0) {
        const auto emit_it = emitters_by_fid.find(task.fid);
        for (std::size_t idx : emit_it->second) {
          CoalescedEmitter moved_em = home_emitters[idx];
          moved_em.owner_rank = task.pp;
          enzo::staging::write_pod_bytes(dst, cur, moved_em);
        }
      }

      if (task.n_pkg > 0) {
        const PhotonPackageSoA &pkgs = g->ReturnPhotonPackages();
        const PhotonSoAConstView pv = pkgs.const_view();
        for (std::int32_t pi = 0; pi < task.n_pkg; ++pi) {
          PhotonBuffer pb{};
          pb.pack_from(pv, static_cast<std::size_t>(pi));
          enzo::staging::write_pod_bytes(dst, cur, pb);
        }
        g->DeletePhotonPackages();
      }
    }

    // Step 4: Exchange remaining cross-node / fallback Tier-1 payloads via epoch-safe P2P.
    std::unordered_set<int> expected_t1_srcs;
    for (int fid = 0; fid < total_grids_; ++fid) {
      const int hp = home_procs_[static_cast<std::size_t>(fid)];
      const int pp = plan_.primary_proc[static_cast<std::size_t>(fid)];
      if (hp != pp && pp == MyProcessorNumber &&
          tier1_shm_slot_by_fid_[static_cast<std::size_t>(fid)] < 0) {
        expected_t1_srcs.insert(hp);
      }
    }
    enzo::mpi::known_peer_exchange_p2p<std::uint8_t>(
        peer_sends, static_cast<int>(expected_t1_srcs.size()), enzo::mpi::Tag::kKnownPeerP2p,
        MPI_COMM_WORLD, [&](int /*src_rank*/, const std::uint8_t *data, std::size_t len) {
          struct RecvTask {
            int fid = -1;
            int compact_nbf = 0;
            int n_wire = 0;
            int gsz = 1;
            int act = 1;
            int n_pkg = 0;
            int dims[3] = {1, 1, 1};
            int sidx[3] = {0, 0, 0};
            int adims[3] = {1, 1, 1};
            enzo::Coord home_time = 0;
            enzo::Real home_dt = 0;
            Tier1FieldSelection sel{};
            std::size_t sm_off = 0;
            std::size_t wire_off = 0;
            std::size_t pkg_off = 0;
          };
          std::vector<RecvTask> rtasks;
          std::size_t cur = 0;
          constexpr std::size_t kHdrBytes =
              8 * sizeof(std::int32_t) + sizeof(enzo::Coord) + sizeof(enzo::Real);
          while (cur + kHdrBytes <= len) {
            // Parse packet header and record payload slice offsets before parallel unpack.
            RecvTask rt{};
            rt.fid = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            const int home_orig_nbf =
                static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            rt.compact_nbf =
                static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            rt.n_wire =
                static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            rt.gsz = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            rt.act = static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            const int n_emit =
                static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            rt.n_pkg =
                static_cast<int>(enzo::staging::read_pod_bytes<std::int32_t>(data, cur, len));
            rt.home_time = enzo::staging::read_pod_bytes<enzo::Coord>(data, cur, len);
            rt.home_dt = enzo::staging::read_pod_bytes<enzo::Real>(data, cur, len);

            grid *g = flat_grids_[static_cast<std::size_t>(rt.fid)];
            Tier1PrimarySavedState st{};
            st.flat_id = rt.fid;
            st.home_proc = home_procs_[static_cast<std::size_t>(rt.fid)];
            st.orig_nbf = g->ReturnNumberOfBaryonFields();
            st.orig_time = g->ReturnTime();
            st.orig_old_time = g->OldTime;
            st.orig_dt = g->ReturnTimeStep();
            int proxy_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
            g->ReturnFieldType(proxy_ft);
            for (int f = 0; f < st.orig_nbf; ++f) {
              st.orig_field_types[static_cast<std::size_t>(f)] = proxy_ft[f];
            }

            int home_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
            if (home_orig_nbf > 0 &&
                cur + static_cast<std::size_t>(home_orig_nbf) * sizeof(int) <= len) {
              std::memcpy(home_ft, data + cur,
                          static_cast<std::size_t>(home_orig_nbf) * sizeof(int));
              cur += static_cast<std::size_t>(home_orig_nbf) * sizeof(int);
            }
            // Rebuild compact field map deterministically from the home rank's FieldType list.
            rt.sel = select_tier1_compact_fields(home_ft, home_orig_nbf);
            st.compact_nbf = rt.sel.compact_nbf;
            st.compact_to_orig_slot = rt.sel.compact_to_orig;

            int eidx[3] = {0, 0, 0}, check_gsz = 1, check_act = 1;
            get_grid_3d_layout(g, rt.dims, rt.sidx, eidx, rt.adims, check_gsz, check_act);

            rt.sm_off = cur;
            cur += static_cast<std::size_t>(rt.gsz) * sizeof(std::int32_t);
            rt.wire_off = cur;
            cur += static_cast<std::size_t>(rt.n_wire) * static_cast<std::size_t>(rt.act) *
                   sizeof(enzo::Real);
            for (int e = 0; e < n_emit; ++e) {
              out_primary_emitters.push_back(
                  enzo::staging::read_pod_bytes<CoalescedEmitter>(data, cur, len));
            }
            rt.pkg_off = cur;
            cur += static_cast<std::size_t>(rt.n_pkg) * sizeof(PhotonBuffer);

            tier1_primary_states_.emplace(rt.fid, st);
            rtasks.push_back(std::move(rt));
          }

          const int n_rt = static_cast<int>(rtasks.size());
          // Unpack received proxy slabs in parallel on CPU; capture exceptions via guard.
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (!gpu_on && n_rt >= 2) schedule(dynamic, 1)
#endif
          for (int ri = 0; ri < n_rt; ++ri) {
            exc_guard.run([&]() -> int {
              const RecvTask &rt = rtasks[static_cast<std::size_t>(ri)];
              grid *g = flat_grids_[static_cast<std::size_t>(rt.fid)];

              g->SetProcessorNumber(MyProcessorNumber);
              g->SetTime(rt.home_time);
              g->OldTime = rt.home_time;
              g->SetTimeStep(rt.home_dt);

              // Allocate compact baryon slab and rebuild SubgridMarker pointers from flat IDs.
              const int cap_fields = std::min<int>(MAX_NUMBER_OF_BARYON_FIELDS, rt.compact_nbf + 3);
              g->EnsureBaryonSlabCapacity(cap_fields, rt.gsz, 0);
              int mut_nbf = rt.compact_nbf;
              g->SetNumberOfBaryonFields(mut_nbf);
              for (int f = 0; f < rt.compact_nbf; ++f) {
                g->FieldType[f] = rt.sel.compact_ft[static_cast<std::size_t>(f)];
              }
              for (int f = rt.compact_nbf; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
                g->FieldType[f] = FieldUndefined;
                g->BaryonField[f] = nullptr;
              }

              delete[] g->SubgridMarker;
              g->SubgridMarker = new grid *[static_cast<std::size_t>(rt.gsz)];
              for (int c = 0; c < rt.gsz; ++c) {
                std::int32_t mfid = -1;
                std::memcpy(&mfid, data + rt.sm_off + static_cast<std::size_t>(c) * sizeof(mfid),
                            sizeof(mfid));
                g->SubgridMarker[c] = (mfid >= 0 && mfid < total_grids_)
                                          ? flat_grids_[static_cast<std::size_t>(mfid)]
                                          : nullptr;
              }

              std::size_t wcur = rt.wire_off;
              // Seed Density ghosts with `tiny_number` so boundary stencils remain strictly > 0.
              for (int w = 0; w < rt.n_wire; ++w) {
                const int cs = rt.sel.wire_setup_compact_slots[static_cast<std::size_t>(w)];
                if (g->FieldType[cs] == Density) {
                  std::fill_n(g->BaryonField[cs], rt.gsz, static_cast<enzo::Real>(tiny_number));
                }
                enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(data + wcur, rt.dims, rt.sidx,
                                                                  rt.adims, g->BaryonField[cs]);
                wcur += static_cast<std::size_t>(rt.act) * sizeof(enzo::Real);
              }
              g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);

              g->SetRadiation(FALSE);
              g->MarkRTFieldsDirty();
              g->MarkKdissH2IDirty();
              g->SetRTRaySegmentsLastStep(0);

              if (rt.n_pkg > 0) {
                std::size_t pcur = rt.pkg_off;
                PhotonPackageSoA &dst_soa = g->ReturnPhotonPackages();
                dst_soa.reserve(static_cast<std::size_t>(rt.n_pkg));
                for (int pi = 0; pi < rt.n_pkg; ++pi) {
                  const PhotonBuffer pb =
                      enzo::staging::read_pod_bytes<PhotonBuffer>(data, pcur, len);
                  PhotonRaySlot slot;
                  pb.unpack_to(slot, RadiativeTransferSourceClustering != FALSE, -1);
                  dst_soa.append(slot);
                }
                g->SetNumberOfPhotonPackages(rt.n_pkg);
              }
              return SUCCESS;
            });
          }
          exc_guard.check_or_rethrow();
        });
  }  // if (!single_node_all_t1_shm)
#endif  // USE_MPI

  // Step 5: Synchronize `ProcessorNumber = primary_proc[fid]` across ALL ranks (without
  // invalidating persistent hydro/gravity MPI neighborhood plans!).
  for (int fid = 0; fid < total_grids_; ++fid) {
    flat_grids_[static_cast<std::size_t>(fid)]->SetProcessorNumber(
        plan_.primary_proc[static_cast<std::size_t>(fid)]);
  }
#else
  out_primary_emitters.clear();
#endif
  return SUCCESS;
}

// Records `ever_had_radiation` on Tier-1 primary grids, allgathers per-rank transport and
// coupled timings (in seconds), segment counts (scaled by `1 / ReplicaCount` on primaries to
// avoid double-counting), and coupled cell counts to update `GlobalRTCostKalman` unless a
// deterministic cost model is active. When `allow_retier` is true and at least 3 substeps
// remain, triggers mid-loop teardown and re-tiering if ShouldTriggerBreakoutRetier fires.
// Collective over `MPI_COMM_WORLD`.
// Completes any in-flight non-blocking Kalman timing MPI_Iallgather and folds the
// gathered rank timing samples into GlobalRTCostKalman().
void RTLoadBalanceOverlay::FinishPendingKalmanAllgather() noexcept {
#ifdef USE_MPI
  if (pending_kalman_req_ == MPI_REQUEST_NULL) {
    return;
  }
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (finalized) {
    pending_kalman_req_ = MPI_REQUEST_NULL;
    return;
  }
  MPI_Wait(&pending_kalman_req_, MPI_STATUS_IGNORE);
  pending_kalman_req_ = MPI_REQUEST_NULL;
  const bool det_lb = (RadiativeTransferLoadBalanceCostModel == 0) || IsDeterministicRTLB();
  if (!det_lb && static_cast<int>(pending_kalman_samples_.size()) == NumberOfProcessors) {
    GlobalRTCostKalman().UpdateFromRankSamples(pending_kalman_samples_.data(), NumberOfProcessors,
                                               enzo::target::gpu_active());
  }
#endif
}

// Records rank-local transport/coupled timings, updates GlobalRTCostKalman() via
// blocking MPI_Allgather (when breakout check is needed) or overlapped MPI_Iallgather,
// and triggers mid-loop breakout re-tiering if K_rem >= 3 and skew spikes.
int RTLoadBalanceOverlay::RecordSubstepTimingsAndMaybeRetier(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids,
    [[maybe_unused]] TopGridData *MetaData,
    [[maybe_unused]] const std::vector<RawEmitterInput> &local_raw_sources,
    [[maybe_unused]] double t_transport_sec, [[maybe_unused]] double t_coupled_sec,
    [[maybe_unused]] enzo::Coord grid_time, [[maybe_unused]] int loop_time,
    [[maybe_unused]] std::vector<CoalescedEmitter> &io_local_emitters, bool &out_retiered,
    [[maybe_unused]] double t_transport_compute_sec, [[maybe_unused]] bool allow_retier) {
  out_retiered = false;
#ifdef TRANSFER
  if (RadiativeTransferLoadBalance <= 0) {
    return SUCCESS;
  }

  const bool need_breakout_check =
      (allow_retier && loop_time && NumberOfProcessors > 1 && dtPhoton > Real(0.0) &&
       grid_time > PhotonTime &&
       static_cast<int>(std::ceil(static_cast<double>(grid_time - PhotonTime) /
                                  static_cast<double>(dtPhoton))) >= 3);

  // During deep ATPHR cooldown on short substeps without breakout eligibility, skip
  // 37k-grid FlattenHierarchy + timing scan + Kalman MPI_Iallgather overhead.
  if (!active_ && gated_off_cooldown_ > 1 && !need_breakout_check) {
    return SUCCESS;
  }

  FinishPendingKalmanAllgather();

  // Record whether any offloaded primary grid had radiation on this substep so teardown knows
  // whether species/thermal energy were mutated by `RT_Coupled`.
  for (auto &kv : tier1_primary_states_) {
    grid *g = flat_grids_[static_cast<std::size_t>(kv.first)];
    if (g->RadiationPresent() == TRUE) {
      kv.second.ever_had_radiation = true;
    }
  }

  if (flat_grids_.empty()) {
    FlattenHierarchy(Grids, nGrids);
  }

  // Gather local transport/coupled seconds and work counters (de-duplicating primary segments).
  RTRankTimingSample loc_sample{};
  loc_sample.t_transport_sec = std::max(0.0, t_transport_sec);
  loc_sample.t_coupled_sec = std::max(0.0, t_coupled_sec);
  for (int fid = 0; fid < total_grids_; ++fid) {
    grid *g = flat_grids_[static_cast<std::size_t>(fid)];
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      const int r_cnt = active_ ? ReplicaCount(fid) : 1;
      loc_sample.sum_ray_segments += static_cast<double>(g->GetRTRaySegmentsLastStep()) /
                                     static_cast<double>(std::max(1, r_cnt));
      if (RadiativeTransferCoupledRateSolver && g->RadiationPresent() == TRUE) {
        loc_sample.sum_coupled_cells += static_cast<double>(g->GetActiveSize());
      }
    } else if (active_) {
      auto sit = tier2_sec_states_.find(fid);
      if (sit != tier2_sec_states_.end()) {
        loc_sample.sum_ray_segments += static_cast<double>(sit->second.ray_segments);
      }
    }
  }

  // Gather timing samples synchronously only when a breakout re-tier check is eligible.
  std::vector<RTRankTimingSample> all_samples(static_cast<std::size_t>(NumberOfProcessors));
  bool samples_ready = false;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const MPI_Datatype dt = enzo::mpi::contiguous_type<RTRankTimingSample>();
    if (need_breakout_check) {
      MPI_Allgather(&loc_sample, 1, dt, all_samples.data(), 1, dt, MPI_COMM_WORLD);
      samples_ready = true;
    } else {
      pending_kalman_send_sample_ = loc_sample;
      pending_kalman_samples_.resize(static_cast<std::size_t>(NumberOfProcessors));
      MPI_Iallgather(&pending_kalman_send_sample_, 1, dt, pending_kalman_samples_.data(), 1, dt,
                     MPI_COMM_WORLD, &pending_kalman_req_);
    }
  } else
#endif
  {
    all_samples[0] = loc_sample;
    samples_ready = true;
  }

  const bool det_lb = (RadiativeTransferLoadBalanceCostModel == 0) || IsDeterministicRTLB();
  if (samples_ready && !det_lb) {
    GlobalRTCostKalman().UpdateFromRankSamples(all_samples.data(), NumberOfProcessors,
                                               enzo::target::gpu_active());
  }

  // Check mid-loop I-front breakout re-tiering guard when K_rem >= 3 substeps remain!
  // Use pure local compute time (excluding MPI wait) when provided so cross-rank MPI wait
  // barriers do not mask 4x-40x walk-time skew on cold-start multi-substep calls.
  if (need_breakout_check) {
    const int k_rem = static_cast<int>(
        std::ceil(static_cast<double>(grid_time - PhotonTime) / static_cast<double>(dtPhoton)));
    if (k_rem >= 3) {
      std::vector<double> rank_tot(static_cast<std::size_t>(NumberOfProcessors), 0.0);
      if (t_transport_compute_sec > 0.0) {
        const double loc_comp =
            std::max(0.0, t_transport_compute_sec) + std::max(0.0, t_coupled_sec);
#ifdef USE_MPI
        MPI_Allgather(&loc_comp, 1, MPI_DOUBLE, rank_tot.data(), 1, MPI_DOUBLE, MPI_COMM_WORLD);
#else
        rank_tot[0] = loc_comp;
#endif
      } else {
        for (int r = 0; r < NumberOfProcessors; ++r) {
          rank_tot[static_cast<std::size_t>(r)] =
              all_samples[static_cast<std::size_t>(r)].t_transport_sec +
              all_samples[static_cast<std::size_t>(r)].t_coupled_sec;
        }
      }
      // Rebuild overlay mid-loop if skew exceeds the hysteresis threshold for `k_rem`.
      if (ShouldTriggerBreakoutRetier(
              rank_tot.data(), NumberOfProcessors, k_rem,
              static_cast<double>(RadiativeTransferLoadBalanceHysteresis))) {
        const bool was_active = active_;
        if (Teardown(Grids, nGrids) == FAIL) {
          return FAIL;
        }
        if (SetupForEvolvePhotons(Grids, nGrids, MetaData, local_raw_sources, grid_time, loop_time,
                                  io_local_emitters) == FAIL) {
          return FAIL;
        }
        out_retiered = (was_active || active_);
      }
    }
  }
#endif
  return SUCCESS;
}

// Purpose:
//   Deactivates the RT load-balance overlay after EvolvePhotons (or prior to mid-loop
//   re-tiering), returning mutated Tier-1 baryon fields, RT rates, radiation metadata, and
//   carried photon packages back to each grid's `home_proc`.
//
// Algorithm Steps:
//   Step 1: Guard inactive overlay, record start time, and release Tier-2 secondary state.
//   Step 2: For Tier-1 moved grids, finalize temporary temperature slots, select mutated
//           return fields, stage GPU subsets, pack return payloads in parallel on CPU, free
//           temporary primary slabs/markers, and restore proxy metadata.
//   Step 3: Restore `ProcessorNumber = home_procs_[fid]` across all ranks before unpacking.
//   Step 4: Exchange via `SparseExchangeNBX(kRtOverlayFinalizeNbx)` or same-node `/dev/shm`,
//           zero stale RT fields if radiation cleared, unpack updates on `home_proc`, sync
//           H2D (non-UM GPU) or mark host dirty, and restore carried photons and diagnostics.
//   Step 5: Invalidate device `SubgridMarker` cache, update EWMA overhead estimate, and reset.
//
// Collective / Residency Invariants:
//   Collective over `MPI_COMM_WORLD`. Guarantees home grids regain consistent host/device
//   dirty state and zero leaked proxy slabs or temporary temperature fields.
int RTLoadBalanceOverlay::Teardown([[maybe_unused]] HierarchyEntry **Grids[],
                                   [[maybe_unused]] const int *nGrids) {
#ifdef TRANSFER
  // Step 1: Guard inactive overlay, start teardown timer, and release Tier-2 allocations.
  // Keep any pending Kalman MPI_Iallgather in flight across teardown and subsequent hydro/gravity
  // (completed at the start of the next SetupForEvolvePhotons / TeardownIfActive) so fast ranks
  // overlap Tier-1 SHM packing with lagging RT_Coupled ranks instead of blocking pre-pack.
  if (!active_) {
    canonical_schema_cached_ = false;
    canonical_nbf_ = 0;
    return SUCCESS;
  }

  const double t_ov_td0 = enzo_omp::profile_wtime();
  ReleaseTier2Structures();

  // Step 2: Pack mutated fields and carried photons back to each moved grid's `home_proc`.
  if (plan_.has_tier1_moves) {
#ifdef USE_MPI
    struct ReturnHeaderPOD {
      std::int32_t flat_id = -1;
      std::int32_t has_radiation = 0;
      std::int32_t ever_had_radiation = 0;
      std::int32_t kdiss_dirty = 0;
      std::int32_t max_kph_idx = INT_UNDEFINED;
      std::int32_t n_returned_fields = 0;
      std::int32_t act_cells = 0;
      std::int32_t n_carry_photons = 0;
      enzo::Real max_kph_ifront = enzo::Real(0);
      std::uint64_t ray_segments = 0;
    };
    static_assert(sizeof(ReturnHeaderPOD) <= 256u,
                  "ReturnHeaderPOD exceeds Tier-1 SHM header reservation");

    const bool carry_photons = (RadiativeTransferAdaptiveTimestep == FALSE);
    const bool coupled_on = (RadiativeTransferCoupledRateSolver != FALSE);
    bool grackle_active = false;
#ifdef USE_GRACKLE
    if (grackle_data != nullptr && grackle_data->use_grackle == TRUE) {
      grackle_active = true;
    }
#endif

    const bool gpu_on = enzo::target::gpu_active();
    const auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
    const bool use_t1_shm =
        (tier1_shm_active_ && !gpu_on && !carry_photons && tier1_shm_arena_.base_ptr() != nullptr &&
         mpi_topo.node_comm() != MPI_COMM_NULL);
    const std::size_t td_hdr_slots_rel = enzo::staging::align128(
        256u + static_cast<std::size_t>(std::max(0, canonical_nbf_)) * sizeof(int));

    // Track per-peer return sizes so OpenMP pack tasks write disjoint slices without locks.
    std::map<int, std::vector<std::uint8_t>> peer_sends;
    struct TeardownSendTask {
      Tier1PrimarySavedState *st = nullptr;
      ReturnHeaderPOD hdr{};
      int dims[3] = {1, 1, 1};
      int sidx[3] = {0, 0, 0};
      int adims[3] = {1, 1, 1};
      std::vector<int> ret_compact_slots;
      std::vector<int> ret_orig_slots;
      std::size_t peer_offset = 0;
      int shm_slot_idx = -1;
    };
    std::vector<TeardownSendTask> td_shm_tasks;
    std::vector<TeardownSendTask> td_tasks;
    td_tasks.reserve(tier1_primary_states_.size());
    std::map<int, std::size_t> td_peer_sizes;

    for (auto &kv : tier1_primary_states_) {
      Tier1PrimarySavedState &st = kv.second;
      const int fid = st.flat_id;
      grid *g = flat_grids_[static_cast<std::size_t>(fid)];

      // Clean up any temporary temperature fields in `[compact_nbf .. MAX-1]` before slab release!
      for (int f = st.compact_nbf; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
        if (g->BaryonField[f] != nullptr) {
          g->FinalizeTemporaryTemperatureField(f);
        }
      }

      if (g->RadiationPresent() == TRUE) {
        st.ever_had_radiation = true;
      }

      // Build compact->original slot list for fields mutated by coupled chemistry or RT rates.
      TeardownSendTask task{};
      task.st = &st;
      for (int cs = 0; cs < st.compact_nbf; ++cs) {
        const int ft = g->FieldType[cs];
        const int orig_sl = st.compact_to_orig_slot[static_cast<std::size_t>(cs)];
        if (orig_sl < 0) {
          continue;
        }
        bool need_ret = false;
        if (coupled_on && st.ever_had_radiation) {
          if (ft == TotalEnergy || (ft == InternalEnergy && DualEnergyFormalism) ||
              is_species_field(ft) || (grackle_active && (ft == Metallicity || ft == SNColour))) {
            need_ret = true;
          }
        }
        if (ft == kdissH2I && (RadiativeTransferOpticallyThinH2 == TRUE ||
                               g->ReturnKdissH2IDirty() == TRUE || g->RadiationPresent() == TRUE)) {
          need_ret = true;
        } else if (is_rt_rate_or_output_field(ft) && g->RadiationPresent() == TRUE) {
          need_ret = true;
        }
        if (need_ret) {
          task.ret_compact_slots.push_back(cs);
          task.ret_orig_slots.push_back(orig_sl);
        }
      }

      // Stage returned fields on GPU before packing into peer wire buffers on host.
      if (gpu_on && !task.ret_compact_slots.empty()) {
        g->StageBaryonSubsetToHost(task.ret_compact_slots.data(),
                                   static_cast<int>(task.ret_compact_slots.size()));
      }

      int eidx[3] = {0, 0, 0}, gsz = 1, act = 1;
      get_grid_3d_layout(g, task.dims, task.sidx, eidx, task.adims, gsz, act);

      const PhotonPackageSoA &pkgs = g->ReturnPhotonPackages();
      ReturnHeaderPOD &hdr = task.hdr;
      hdr.flat_id = static_cast<std::int32_t>(fid);
      hdr.has_radiation = g->RadiationPresent();
      hdr.ever_had_radiation = st.ever_had_radiation ? 1 : 0;
      hdr.kdiss_dirty = g->ReturnKdissH2IDirty();
      hdr.max_kph_idx = (g->RadiationPresent() == TRUE) ? g->IndexOfMaximumkph : INT_UNDEFINED;
      hdr.n_returned_fields = static_cast<std::int32_t>(task.ret_compact_slots.size());
      hdr.act_cells = static_cast<std::int32_t>(act);
      hdr.n_carry_photons = carry_photons ? static_cast<std::int32_t>(pkgs.size()) : 0;
      hdr.max_kph_ifront = g->ReturnMaximumkphIfront();
      hdr.ray_segments = g->GetRTRaySegmentsLastStep();

      const int shm_si =
          (use_t1_shm && fid >= 0 && fid < static_cast<int>(tier1_shm_slot_by_fid_.size()))
              ? tier1_shm_slot_by_fid_[static_cast<std::size_t>(fid)]
              : -1;
      if (shm_si >= 0) {
        task.shm_slot_idx = shm_si;
        td_shm_tasks.push_back(std::move(task));
      } else {
        const std::size_t pkt_bytes =
            sizeof(ReturnHeaderPOD) +
            task.ret_orig_slots.size() *
                (sizeof(int) + static_cast<std::size_t>(act) * sizeof(enzo::Real)) +
            static_cast<std::size_t>(std::max(0, hdr.n_carry_photons)) * sizeof(PhotonBuffer);
        // Reserve contiguous peer buffer slices so parallel pack tasks remain lock-free.
        std::size_t &ps = td_peer_sizes[st.home_proc];
        task.peer_offset = ps;
        ps += pkt_bytes;
        td_tasks.push_back(std::move(task));
      }
    }

    auto restore_proxy_grid = [&](grid *g, const Tier1PrimarySavedState &st) {
      g->DeletePhotonPackages();
      g->ReleaseBaryonSlab();
      if (st.borrowed_sm) {
        g->SubgridMarker = nullptr;
      } else {
        g->DeleteSubgridMarker();
      }
      g->SetRadiation(FALSE);
      g->SetTime(st.orig_time);
      g->OldTime = st.orig_old_time;
      g->SetTimeStep(st.orig_dt);
      int orig_nbf_tmp = st.orig_nbf;
      g->SetNumberOfBaryonFields(orig_nbf_tmp);
      for (int f = 0; f < st.orig_nbf; ++f) {
        g->FieldType[f] = st.orig_field_types[static_cast<std::size_t>(f)];
      }
      for (int f = st.orig_nbf; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
        g->FieldType[f] = FieldUndefined;
      }
    };

    // Pack same-node returned grids directly into persistent POSIX /dev/shm arena in parallel.
    if (use_t1_shm && !td_shm_tasks.empty()) {
      char *const shm_base = static_cast<char *>(tier1_shm_arena_.base_ptr());
      const int n_shm_td = static_cast<int>(td_shm_tasks.size());
      enzo_omp::ParallelExceptionGuard td_exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (n_shm_td >= 2) schedule(dynamic, 1)
#endif
      for (int ti = 0; ti < n_shm_td; ++ti) {
        td_exc_guard.run([&]() -> int {
          const TeardownSendTask &task = td_shm_tasks[static_cast<std::size_t>(ti)];
          const Tier1PrimarySavedState &st = *task.st;
          if (task.ret_orig_slots.size() > tier1_shm_max_fields_ ||
              task.ret_compact_slots.size() > tier1_shm_max_td_fields_) {
            ENZO_VFAIL(
                "RTLoadBalanceOverlay::Teardown: grid {} return slots ({}, {}) exceed Tier-1 SHM "
                "slot capacity ({}, {}).\n",
                st.flat_id, task.ret_orig_slots.size(), task.ret_compact_slots.size(),
                tier1_shm_max_fields_, tier1_shm_max_td_fields_);
          }
          const Tier1ShmSlotLayout &sl =
              tier1_shm_slots_[static_cast<std::size_t>(task.shm_slot_idx)];
          grid *g = flat_grids_[static_cast<std::size_t>(st.flat_id)];
          std::uint8_t *slot_ptr = reinterpret_cast<std::uint8_t *>(shm_base + sl.td_off);
          std::memcpy(slot_ptr, &task.hdr, sizeof(task.hdr));
          if (!task.ret_orig_slots.empty()) {
            std::memcpy(slot_ptr + 256u, task.ret_orig_slots.data(),
                        task.ret_orig_slots.size() * sizeof(int));
            std::uint8_t *fdst = slot_ptr + td_hdr_slots_rel;
            const std::size_t act_bytes =
                static_cast<std::size_t>(task.hdr.act_cells) * sizeof(enzo::Real);
            for (std::size_t fi = 0; fi < task.ret_compact_slots.size(); ++fi) {
              const int cs = task.ret_compact_slots[fi];
              enzo::staging::pack_subbox_3d_bytes<enzo::Real>(
                  g->BaryonField[cs], task.dims, task.sidx, task.adims, fdst + fi * act_bytes);
            }
          }
          restore_proxy_grid(g, st);
          return SUCCESS;
        });
      }
      td_exc_guard.check_or_rethrow();
    }

    // Pack cross-node / photon-carrying return payloads into per-peer P2P send buffers.
    for (const auto &kv : td_peer_sizes) {
      peer_sends[kv.first].resize(kv.second);
    }

    const int n_td_tasks = static_cast<int>(td_tasks.size());
#ifdef _OPENMP
#pragma omp parallel for if (!gpu_on && n_td_tasks >= 2) schedule(dynamic, 1)
#endif
    for (int ti = 0; ti < n_td_tasks; ++ti) {
      const TeardownSendTask &task = td_tasks[static_cast<std::size_t>(ti)];
      const Tier1PrimarySavedState &st = *task.st;
      grid *g = flat_grids_[static_cast<std::size_t>(st.flat_id)];
      std::uint8_t *dst = peer_sends.at(st.home_proc).data() + task.peer_offset;
      std::size_t cur = 0;
      enzo::staging::write_pod_bytes(dst, cur, task.hdr);
      if (!task.ret_orig_slots.empty()) {
        const std::size_t sl_b = task.ret_orig_slots.size() * sizeof(int);
        std::memcpy(dst + cur, task.ret_orig_slots.data(), sl_b);
        cur += sl_b;
        for (int cs : task.ret_compact_slots) {
          enzo::staging::pack_subbox_3d_bytes<enzo::Real>(g->BaryonField[cs], task.dims, task.sidx,
                                                          task.adims, dst + cur);
          cur += static_cast<std::size_t>(task.hdr.act_cells) * sizeof(enzo::Real);
        }
      }
      if (task.hdr.n_carry_photons > 0) {
        const PhotonPackageSoA &pkgs = g->ReturnPhotonPackages();
        const PhotonSoAConstView pv = pkgs.const_view();
        for (std::int32_t pi = 0; pi < task.hdr.n_carry_photons; ++pi) {
          PhotonBuffer pb{};
          pb.pack_from(pv, static_cast<std::size_t>(pi));
          enzo::staging::write_pod_bytes(dst, cur, pb);
        }
      }
      restore_proxy_grid(g, st);
    }

    // Step 3: Restore `ProcessorNumber = home_procs_[fid]` across all ranks before unpacking
    // on `home_proc` so `StageBaryonSubsetToHost` / `SetNumberOfPhotonPackages` operate on
    // owned home grids!
    for (int fid = 0; fid < total_grids_; ++fid) {
      flat_grids_[static_cast<std::size_t>(fid)]->SetProcessorNumber(
          home_procs_[static_cast<std::size_t>(fid)]);
    }

    // Step 4a: Unpack ALL same-node returned grids in ONE flat OpenMP parallel loop directly
    // from POSIX /dev/shm (zero MPI, zero per-peer fragmentation, zero inner-loop heap allocs).
    if (use_t1_shm) {
      tier1_shm_arena_.SyncWriteToReaders(mpi_topo.node_comm());
      const char *const shm_base = static_cast<const char *>(tier1_shm_arena_.base_ptr());
      std::vector<int> shm_recv_idxs;
      for (int si = 0; si < static_cast<int>(tier1_shm_slots_.size()); ++si) {
        if (tier1_shm_slots_[static_cast<std::size_t>(si)].home_proc == MyProcessorNumber) {
          shm_recv_idxs.push_back(si);
        }
      }
      const int n_shm_recv = static_cast<int>(shm_recv_idxs.size());
#ifdef _OPENMP
#pragma omp parallel for if (n_shm_recv >= 2) schedule(dynamic, 1)
#endif
      for (int ri = 0; ri < n_shm_recv; ++ri) {
        const Tier1ShmSlotLayout &sl =
            tier1_shm_slots_[static_cast<std::size_t>(shm_recv_idxs[static_cast<std::size_t>(ri)])];
        const std::uint8_t *slot_ptr = reinterpret_cast<const std::uint8_t *>(shm_base + sl.td_off);
        ReturnHeaderPOD hdr{};
        std::memcpy(&hdr, slot_ptr, sizeof(hdr));
        grid *g = flat_grids_[static_cast<std::size_t>(hdr.flat_id)];

        int updated_slots[MAX_NUMBER_OF_BARYON_FIELDS];
        const int n_upd =
            std::clamp(static_cast<int>(hdr.n_returned_fields), 0, MAX_NUMBER_OF_BARYON_FIELDS);
        if (n_upd > 0) {
          std::memcpy(updated_slots, slot_ptr + 256u,
                      static_cast<std::size_t>(n_upd) * sizeof(int));
        }

        // Identify stale RT rate slots to zero if radiation cleared on the primary rank.
        int orig_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        const int orig_nbf = g->ReturnNumberOfBaryonFields();
        g->ReturnFieldType(orig_ft);
        int zero_rt_slots[MAX_NUMBER_OF_BARYON_FIELDS];
        int n_zero_rt = 0;
        if (hdr.has_radiation == FALSE &&
            (g->RadiationPresent() == TRUE || g->ReturnRTFieldsDirty() == TRUE)) {
          for (int f = 0; f < orig_nbf; ++f) {
            if (is_rt_rate_or_output_field(orig_ft[f])) {
              bool in_upd = false;
              for (int u = 0; u < n_upd; ++u) {
                if (updated_slots[u] == f) {
                  in_upd = true;
                  break;
                }
              }
              if (!in_upd && n_zero_rt < MAX_NUMBER_OF_BARYON_FIELDS) {
                zero_rt_slots[n_zero_rt++] = f;
              }
            }
          }
        }

        // Unpack mutated active sub-boxes into home BaryonField and restore RT metadata.
        const std::uint8_t *fsrc_base = slot_ptr + td_hdr_slots_rel;
        const std::size_t act_bytes = static_cast<std::size_t>(hdr.act_cells) * sizeof(enzo::Real);
        for (int u = 0; u < n_upd; ++u) {
          const int orig_sl = updated_slots[u];
          if (is_rt_rate_or_output_field(orig_ft[orig_sl])) {
            std::memset(g->BaryonField[orig_sl], 0,
                        static_cast<std::size_t>(sl.gsz) * sizeof(enzo::Real));
          }
          enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(
              fsrc_base + static_cast<std::size_t>(u) * act_bytes, sl.dims, sl.sidx, sl.adims,
              g->BaryonField[orig_sl]);
        }
        for (int z = 0; z < n_zero_rt; ++z) {
          std::memset(g->BaryonField[zero_rt_slots[z]], 0,
                      static_cast<std::size_t>(sl.gsz) * sizeof(enzo::Real));
        }

        if (n_upd > 0 || n_zero_rt > 0) {
          g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
        }
        g->SetRadiation(static_cast<char>(hdr.has_radiation));
        if (hdr.has_radiation != FALSE) {
          g->RTFieldsDirty = TRUE;
        }
        if (hdr.kdiss_dirty) {
          g->MarkKdissH2IDirty();
        }
        g->MaximumkphIfront = hdr.max_kph_ifront;
        g->IndexOfMaximumkph = hdr.max_kph_idx;
        g->SetRTRaySegmentsLastStep(hdr.ray_segments);
        g->SetNumberOfPhotonPackages(0);
      }
    }

    // Step 4b: Exchange remaining cross-node / fallback return packets via epoch-safe P2P
    // (skipped completely on single-node runs where every Tier-1 move used POSIX /dev/shm).
    const bool single_node_all_shm = (use_t1_shm && mpi_topo.node_size() == NumberOfProcessors);
    if (!single_node_all_shm) {
      std::unordered_set<int> expected_td_srcs;
      for (int fid = 0; fid < total_grids_; ++fid) {
        const int hp = home_procs_[static_cast<std::size_t>(fid)];
        const int pp = plan_.primary_proc[static_cast<std::size_t>(fid)];
        const bool is_shm = (use_t1_shm && fid < static_cast<int>(tier1_shm_slot_by_fid_.size()) &&
                             tier1_shm_slot_by_fid_[static_cast<std::size_t>(fid)] >= 0);
        if (hp != pp && hp == MyProcessorNumber && !is_shm) {
          expected_td_srcs.insert(pp);
        }
      }
      enzo::mpi::known_peer_exchange_p2p<std::uint8_t>(
          peer_sends, static_cast<int>(expected_td_srcs.size()), enzo::mpi::Tag::kKnownPeerP2p,
          MPI_COMM_WORLD, [&](int /*src*/, const std::uint8_t *data, std::size_t len) {
            struct TdRecvTask {
              ReturnHeaderPOD hdr{};
              std::size_t slots_off = 0;
              std::size_t fields_off = 0;
              std::size_t pkg_off = 0;
            };
            std::vector<TdRecvTask> rtasks;
            std::size_t cur = 0;
            while (cur + sizeof(ReturnHeaderPOD) <= len) {
              TdRecvTask rt{};
              rt.hdr = enzo::staging::read_pod_bytes<ReturnHeaderPOD>(data, cur, len);
              rt.slots_off = cur;
              cur += static_cast<std::size_t>(std::max(0, rt.hdr.n_returned_fields)) * sizeof(int);
              rt.fields_off = cur;
              cur += static_cast<std::size_t>(std::max(0, rt.hdr.n_returned_fields)) *
                     static_cast<std::size_t>(std::max(0, rt.hdr.act_cells)) * sizeof(enzo::Real);
              rt.pkg_off = cur;
              cur += static_cast<std::size_t>(std::max(0, rt.hdr.n_carry_photons)) *
                     sizeof(PhotonBuffer);
              rtasks.push_back(rt);
            }

            const int n_rt = static_cast<int>(rtasks.size());
        // Unpack each returned grid on its owning rank in parallel on CPU.
#ifdef _OPENMP
#pragma omp parallel for if (!gpu_on && n_rt >= 2) schedule(dynamic, 1)
#endif
            for (int ri = 0; ri < n_rt; ++ri) {
              const TdRecvTask &rt = rtasks[static_cast<std::size_t>(ri)];
              const ReturnHeaderPOD &hdr = rt.hdr;
              grid *g = flat_grids_[static_cast<std::size_t>(hdr.flat_id)];

              int dims[3], sidx[3], eidx[3], adims[3], gsz = 1, act = 1;
              get_grid_3d_layout(g, dims, sidx, eidx, adims, gsz, act);

              std::vector<int> updated_slots;
              if (hdr.n_returned_fields > 0) {
                updated_slots.resize(static_cast<std::size_t>(hdr.n_returned_fields));
                std::memcpy(updated_slots.data(), data + rt.slots_off,
                            static_cast<std::size_t>(hdr.n_returned_fields) * sizeof(int));
              }

              // Identify stale RT rate slots to zero if radiation cleared on the primary rank.
              int orig_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
              const int orig_nbf = g->ReturnNumberOfBaryonFields();
              g->ReturnFieldType(orig_ft);
              std::vector<int> zero_rt_slots;
              if (hdr.has_radiation == FALSE &&
                  (g->RadiationPresent() == TRUE || g->ReturnRTFieldsDirty() == TRUE)) {
                for (int f = 0; f < orig_nbf; ++f) {
                  if (is_rt_rate_or_output_field(orig_ft[f]) &&
                      std::find(updated_slots.begin(), updated_slots.end(), f) ==
                          updated_slots.end()) {
                    zero_rt_slots.push_back(f);
                  }
                }
              }

              std::vector<int> all_touch = updated_slots;
              all_touch.insert(all_touch.end(), zero_rt_slots.begin(), zero_rt_slots.end());
              if (gpu_on && !all_touch.empty()) {
                g->StageBaryonSubsetToHost(all_touch.data(), static_cast<int>(all_touch.size()));
              }

              std::size_t fcur = rt.fields_off;
              // Zero padded RT rate fields before unpacking interiors so ghosts stay 0.
              for (int orig_sl : updated_slots) {
                const std::uint8_t *fsrc = data + fcur;
                fcur += static_cast<std::size_t>(hdr.act_cells) * sizeof(enzo::Real);
                if (is_rt_rate_or_output_field(orig_ft[orig_sl])) {
                  std::memset(g->BaryonField[orig_sl], 0,
                              static_cast<std::size_t>(gsz) * sizeof(enzo::Real));
                }
                enzo::staging::unpack_subbox_3d_bytes<enzo::Real>(fsrc, dims, sidx, adims,
                                                                  g->BaryonField[orig_sl]);
              }
              for (int zsl : zero_rt_slots) {
                std::memset(g->BaryonField[zsl], 0,
                            static_cast<std::size_t>(gsz) * sizeof(enzo::Real));
              }

              if (!all_touch.empty()) {
                // Refresh live non-UM device slabs via H2D copy; otherwise mark host dirty.
                if (gpu_on &&
                    g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
                  if (!enzo::target::unified_memory_compiled()) {
                    enzo::Real *d_slab = g->GetDeviceBaryonSlab();
                    const std::size_t stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
                    for (int sl : all_touch) {
                      enzo::device_pool::memcpy_h2d(d_slab + static_cast<std::size_t>(sl) * stride,
                                                    g->BaryonField[sl], stride * sizeof(enzo::Real),
                                                    g->GetLevel(),
                                                    enzo::target::FieldGroupIndex::kBaryons);
                    }
                  }
                } else {
                  g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
                }
              }

              g->SetRadiation(static_cast<char>(hdr.has_radiation));
              if (hdr.has_radiation != FALSE) {
                g->RTFieldsDirty = TRUE;
              }
              if (hdr.kdiss_dirty) {
                g->MarkKdissH2IDirty();
              }
              g->MaximumkphIfront = hdr.max_kph_ifront;
              g->IndexOfMaximumkph = hdr.max_kph_idx;
              g->SetRTRaySegmentsLastStep(hdr.ray_segments);

              // Restore non-adaptive carried photon packages (or clear count when zero).
              if (hdr.n_carry_photons > 0) {
                std::size_t pcur = rt.pkg_off;
                PhotonPackageSoA &dst_soa = g->ReturnPhotonPackages();
                dst_soa.clear();
                dst_soa.reserve(static_cast<std::size_t>(hdr.n_carry_photons));
                for (int pi = 0; pi < hdr.n_carry_photons; ++pi) {
                  const PhotonBuffer pb =
                      enzo::staging::read_pod_bytes<PhotonBuffer>(data, pcur, len);
                  PhotonRaySlot slot;
                  pb.unpack_to(slot, RadiativeTransferSourceClustering != FALSE, -1);
                  dst_soa.append(slot);
                }
                g->SetNumberOfPhotonPackages(hdr.n_carry_photons);
              } else {
                g->SetNumberOfPhotonPackages(0);
              }
            }
          });
    }
#endif  // USE_MPI
    tier1_primary_states_.clear();
  }

  // Step 6: Invalidate cached device markers and blend measured setup+teardown EWMA.
  enzo_rt::InvalidateSubgridMarkerDeviceCache();
  const double obs_ov_sec =
      last_setup_wall_sec_ + std::max(0.0, enzo_omp::profile_wtime() - t_ov_td0);
  if (obs_ov_sec > 0.0) {
    measured_overlay_overhead_sec_ =
        (measured_overlay_overhead_sec_ <= 0.0)
            ? obs_ov_sec
            : (0.5 * measured_overlay_overhead_sec_ + 0.5 * obs_ov_sec);
  }
  active_ = false;
  sm_broadcast_done_ = false;
  canonical_schema_cached_ = false;
  canonical_nbf_ = 0;
  tier1_shm_active_ = false;
  tier1_shm_max_fields_ = 0;
  tier1_shm_max_setup_fields_ = 0;
  tier1_shm_max_td_fields_ = 0;
  tier1_shm_slots_.clear();
  tier1_shm_slot_by_fid_.clear();
  plan_ = RTLoadBalancePlan{};
  grid_replicated_flag_.clear();
  flat_grids_.clear();
  flat_entries_.clear();
  flat_levels_.clear();
  flat_grid_nums_.clear();
  home_procs_.clear();
  total_grids_ = 0;
#endif
  return SUCCESS;
}

// Best-effort cleanup invoked on teardown or MPI finalization. Releases Tier-2 structures,
// optionally frees `cpu_node_arena_`, restores saved `Time`/`OldTime`/`dtFixed` and
// `home_procs_` on Tier-1 proxy grids, and resets active overlay flags without MPI traffic.
void RTLoadBalanceOverlay::TeardownIfActive(bool release_shared_arena) noexcept {
  ClearPendingGpuEmits();
  FinishPendingKalmanAllgather();
  if (!active_) {
    if (release_shared_arena) {
      cpu_node_arena_.Release();
      tier1_shm_arena_.Release();
    }
    tier1_shm_active_ = false;
    tier1_shm_max_fields_ = 0;
    tier1_shm_max_setup_fields_ = 0;
    tier1_shm_max_td_fields_ = 0;
    canonical_schema_cached_ = false;
    canonical_nbf_ = 0;
    tier1_shm_slots_.clear();
    tier1_shm_slot_by_fid_.clear();
    flat_grids_.clear();
    flat_entries_.clear();
    flat_levels_.clear();
    flat_grid_nums_.clear();
    home_procs_.clear();
    total_grids_ = 0;
    return;
  }
  ReleaseTier2Structures();
  if (release_shared_arena) {
    cpu_node_arena_.Release();
    tier1_shm_arena_.Release();
  }
  // Restore saved proxy timestamps, clear temporary radiation flags, and restore home_procs_.
  for (auto &kv : tier1_primary_states_) {
    const Tier1PrimarySavedState &st = kv.second;
    if (st.flat_id >= 0 && st.flat_id < static_cast<int>(flat_grids_.size()) &&
        flat_grids_[static_cast<std::size_t>(st.flat_id)] != nullptr) {
      grid *g = flat_grids_[static_cast<std::size_t>(st.flat_id)];
      if (st.borrowed_sm) {
        g->SubgridMarker = nullptr;
      }
      g->SetRadiation(FALSE);
      g->SetTime(st.orig_time);
      g->OldTime = st.orig_old_time;
      g->SetTimeStep(st.orig_dt);
    }
  }
  for (int fid = 0; fid < total_grids_ && fid < static_cast<int>(flat_grids_.size()); ++fid) {
    if (flat_grids_[static_cast<std::size_t>(fid)] != nullptr) {
      flat_grids_[static_cast<std::size_t>(fid)]->SetProcessorNumber(
          home_procs_[static_cast<std::size_t>(fid)]);
    }
  }
  tier1_primary_states_.clear();
  tier1_shm_active_ = false;
  tier1_shm_max_fields_ = 0;
  tier1_shm_max_setup_fields_ = 0;
  tier1_shm_max_td_fields_ = 0;
  canonical_schema_cached_ = false;
  canonical_nbf_ = 0;
  tier1_shm_slots_.clear();
  tier1_shm_slot_by_fid_.clear();
  active_ = false;
  sm_broadcast_done_ = false;
  plan_ = RTLoadBalancePlan{};
  grid_replicated_flag_.clear();
  flat_grids_.clear();
  flat_entries_.clear();
  flat_levels_.clear();
  flat_grid_nums_.clear();
  home_procs_.clear();
  total_grids_ = 0;
}

}  // namespace enzo::rt
