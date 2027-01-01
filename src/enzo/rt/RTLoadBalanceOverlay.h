/***********************************************************************
/
/  NON-INVASIVE TWO-TIER ATPHR LOAD-BALANCING OVERLAY & NODE-SHARED
/  REPLICA ENGINE FOR MORAY RADIATIVE TRANSFER
/
/  PURPOSE:
/    1. Hoisted 1-shot Tier-1 primary thin-proxy overlay (set up once
/       before `while (GridTime > PhotonTime)` and torn down once at exit):
/       - Parks `home_proc[g]`'s full 28-field BaryonSlab_ in place (zero
/         level_neighborhood_plans invalidations!).
/       - Packs ONLY active interior `nx * ny * nz` cells over MPI and
/         unpacks on `primary_proc[g]` into standard ghost-padded
/         `GridDimension` stride across `K_active` compact RT+chemistry
/         slots + `+3` spare temporary temperature slots (Compton /
/         H2Shield / H2II).
/       - Balances coupled photo-chemistry (`RT_Coupled`) and optically
/         thin LW across all K_sub substeps (preserving `lw_retained`).
/    2. Hierarchical Tier-2 near-field super-grid secondary replicas:
/       - CPU nodes (`!gpu_active()`): one zero-copy `MPI_Win_allocate_shared`
/         read-only absorber + `SubgridMarkerFlatID` arena per physical
/         node (`1x` RAM per node, 1 inter-node broadcast + 1 inter-node
/         reduction per remote node via node representative).
/       - GPU nodes (`gpu_active()`): pooled compact `EnzoDevicePool`
/         VRAM slabs + ordered replica fan-in (`+=` rates, `|=` ifront_mask)
/         onto `primary_proc[g]` strictly before `IndexOfMaximumkph` and
/         `FinalizeRadiationFieldsBatch`.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_RT_LOAD_BALANCE_OVERLAY_H_
#define ENZO_RT_LOAD_BALANCE_OVERLAY_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "EnzoDeviceStaging.h"
#include "EnzoTypes.h"
#include "graph/DeviceMorayState.h"
#include "rt/EnzoRTLoadBalance.h"
#include "rt/SuperSourceBuilder.h"

class grid;
struct HierarchyEntry;
struct TopGridData;
namespace enzo_rt {
struct RTDeviceGridCtx;
}

namespace enzo::mpi {
class Topology;
}
namespace enzo::rt {

// Host-side pointer view bound into `Grid_WalkPhotonPackage.C`'s `RTGridCtx` for a Tier-2
// secondary replica on `MyProcessorNumber` (read-only absorbers point directly into the node's
// shared-memory `MPI_Win_allocate_shared` arena; write-only accumulators point to rank-private
// zeroed buffers reduced onto `primary_proc[g]` at the end of `EvolvePhotonsSoADDA`).
bool IsOverlayLocalTransportGridPtr(const grid *g, int my_proc) noexcept;

inline constexpr std::size_t kMaxTier2SlotCap = 24;

struct Tier2HostReplicaView {
  const enzo::Real *density = nullptr;
  const enzo::Real *fields[7] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
  const enzo::Real *de_field = nullptr;
  const enzo::Real *metal = nullptr;
  const enzo::Real *sn_colour = nullptr;
  const enzo::Real *dust[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
  const enzo::Real *temp_h2_shield = nullptr;
  const enzo::Real *temp_compton = nullptr;
  const enzo::Real *temp_h2ii = nullptr;

  enzo::Real *kph[3] = {nullptr, nullptr, nullptr};
  enzo::Real *gamma = nullptr;
  enzo::Real *kdissH2I = nullptr;
  enzo::Real *kphHM = nullptr;
  enzo::Real *kdissH2II = nullptr;
  enzo::Real *fuv_rate = nullptr;
  enzo::Real *rpres[3] = {nullptr, nullptr, nullptr};
  enzo::Real *ray_segments = nullptr;
  std::uint8_t *ifront_mask = nullptr;
  grid *const *subgrid_marker = nullptr;
};

// Zero-copy `MPI_Win_allocate_shared` node-arena helper (also directly exercisable by unit tests
// to verify pointer sharing and `1x` absorber memory footprint across intra-node MPI ranks).
class NodeSharedArena {
 public:
  NodeSharedArena() noexcept = default;
  ~NodeSharedArena() noexcept { Release(); }

  NodeSharedArena(const NodeSharedArena &) = delete;
  NodeSharedArena &operator=(const NodeSharedArena &) = delete;

  // Collectively allocates (or reuses if `total_bytes <= allocated_bytes_`) a single contiguous
  // shared-memory window on `node_comm` owned on rank 0 of `node_comm`, returning the direct
  // base pointer mapped into every rank on `node_comm`.
  void *EnsureCollective(std::size_t total_bytes
#ifdef USE_MPI
                         ,
                         MPI_Comm node_comm
#endif
                         ,
                         bool zero_fill = true);

  void SyncWriteToReaders(
#ifdef USE_MPI
      MPI_Comm node_comm
#endif
  ) const;

  void Release() noexcept;

  void *base_ptr() const noexcept { return base_ptr_; }
  std::size_t allocated_bytes() const noexcept { return allocated_bytes_; }
  bool using_mpi_shared_win() const noexcept { return using_shared_win_; }
  bool using_posix_shm() const noexcept { return using_posix_shm_; }

 private:
  void *base_ptr_ = nullptr;
  std::size_t allocated_bytes_ = 0;
  std::size_t posix_shm_bytes_ = 0;
  bool using_shared_win_ = false;
  bool using_posix_shm_ = false;
#ifdef USE_MPI
  MPI_Win win_ = MPI_WIN_NULL;
  MPI_Comm bound_comm_ = MPI_COMM_NULL;
#endif
  std::vector<std::uint8_t> fallback_buf_;
};

class RTLoadBalanceOverlay {
 public:
  static RTLoadBalanceOverlay &instance() noexcept;

  RTLoadBalanceOverlay() = default;
  ~RTLoadBalanceOverlay() noexcept { TeardownIfActive(/*release_shared_arena=*/true); }

  RTLoadBalanceOverlay(const RTLoadBalanceOverlay &) = delete;
  RTLoadBalanceOverlay &operator=(const RTLoadBalanceOverlay &) = delete;

  bool is_active() const noexcept { return active_; }
  bool is_in_deep_cooldown() const noexcept { return !active_ && gated_off_cooldown_ > 1; }
  bool has_tier1_moves() const noexcept { return active_ && plan_.has_tier1_moves; }
  bool has_tier2_replicas() const noexcept { return active_ && plan_.has_tier2_replicas; }
  const RTLoadBalancePlan &plan() const noexcept { return plan_; }

  // Returns true iff `my_proc` is either `primary_proc[flat_id]` or an active Tier-2 secondary
  // replica of `flat_id` during ray transport.
  bool IsLocalTransportGrid(int flat_id, int my_proc) const noexcept;
  bool IsLocalTransportGridPtr(const grid *g, int my_proc) const noexcept;
  bool IsSecondaryReplica(int flat_id, int my_proc) const noexcept;
  int ReplicaCount(int flat_id) const noexcept;
  int ReplicaSlotForRank(int flat_id, int my_proc) const noexcept;
  const std::uint8_t *ConeToReplicaTable(int flat_id) const noexcept;
  int ChooseIncomingReplicaRank(int flat_id, int base_cone48, bool is_paused) const noexcept;
  int ChooseIncomingReplicaRankByRay(int flat_id, int ray_level, std::int64_t ray_ipix,
                                     int base_cone48, bool is_paused) const noexcept;

  // Sets up the Two-Tier ATPHR overlay once before `EvolvePhotons`'s substep loop (or returns
  // coalesced local emitters in-place with `active_ == false` when
  // `RadiativeTransferLoadBalance == 0` or when the Stage-0 hysteresis gate selects the
  // zero-move Model B fast path).
  int SetupForEvolvePhotons(HierarchyEntry **Grids[], const int *nGrids, TopGridData *MetaData,
                            const std::vector<RawEmitterInput> &local_raw_sources,
                            enzo::Coord grid_time, int loop_time,
                            std::vector<CoalescedEmitter> &out_local_emitters);

  // Refreshes coalesced emitter luminosities/existence on substeps 2..K_sub (or when sources
  // expire mid-loop) across Tier-1 / Tier-2 ranks.
  int RefreshSubstepEmitters(HierarchyEntry **Grids[], const int *nGrids,
                             const std::vector<RawEmitterInput> &local_raw_sources,
                             bool sources_changed,
                             std::vector<CoalescedEmitter> &out_local_emitters);

  // Broadcasts read-only interior absorber fields from `primary_proc[g]` to Tier-2 secondary
  // replicas (hierarchical 1-message-per-node + zero-copy `MPI_Win_allocate_shared` on CPU;
  // pooled compact `EnzoDevicePool` VRAM slabs on GPU) and resets secondary rate accumulators.
  int BroadcastTier2AbsorbersForSubstep(HierarchyEntry **Grids[], const int *nGrids);

  // Emits initial HEALPix rays across all local primary + Tier-2 secondary-replica emitters using
  // parallax-precomputed 48-cone sector sharding.
  int EmitSubstepPhotons(HierarchyEntry **Grids[], const int *nGrids,
                         const std::vector<CoalescedEmitter> &local_emitters,
                         const enzo_rt::SuperSourceTable *ss_table);

  // Pending GPU-direct HEALPix emission bins queued by `EmitSubstepPhotons` for consumption by
  // `grid::EvolvePhotonsSoADDA` (avoids host SoA population, 37k-grid gather scan, and MiB H2D).
  bool has_pending_gpu_emit() const noexcept { return pending_gpu_emit_active_; }
  const std::vector<enzo::graph::MorayGpuEmitBinPOD> &pending_gpu_emits() const noexcept {
    return pending_gpu_emits_;
  }
  std::int32_t pending_gpu_emit_rays() const noexcept { return pending_gpu_emit_rays_; }
  void ClearPendingGpuEmits() noexcept {
    pending_gpu_emit_active_ = false;
    pending_gpu_emit_rays_ = 0;
    pending_gpu_emits_.clear();
  }

  // Binds CPU / GPU transport descriptors for a Tier-2 secondary replica on `MyProcessorNumber`.
  bool BindSecondaryReplicaCPU(int flat_id, Tier2HostReplicaView &out_view);
  bool BindSecondaryReplicaGPU(int flat_id, enzo_rt::RTDeviceGridCtx &io_dctx);
  void NoteSecondaryReplicaTouched(int flat_id, bool ray_touched, bool kdiss_touched,
                                   std::uint64_t ray_segments,
                                   const std::uint8_t *cpu_ifront_or = nullptr, int grid_size = 0);

  // Reduces all Tier-2 secondary replica partial rates (`+=`), I-front masks (`|=`), touched flags,
  // and scalar ray-segment counts onto `primary_proc[g]` in deterministic replica order `1..R_g-1`
  // strictly BEFORE `IndexOfMaximumkph` and `FinalizeRadiationFieldsBatch`!
  int ReduceTier2ReplicasAfterTransport(
      HierarchyEntry **Grids[], const int *nGrids, bool gpu_transport_used,
      std::uint8_t *h_gpu_gt = nullptr, std::uint8_t *h_gpu_kt = nullptr,
      enzo_rt::RTDeviceGridCtx *h_dctx = nullptr,
      std::vector<std::uint8_t> *cpu_primary_ifront_masks = nullptr,
      const int *cpu_primary_ifront_offsets = nullptr);

  // Records rank-local substep transport & coupled-chemistry wall-clock timings, updates
  // `GlobalRTCostKalman()`, and triggers breakout re-tiering when `K_rem >= 3` and rank skew
  // spikes.
  int RecordSubstepTimingsAndMaybeRetier(HierarchyEntry **Grids[], const int *nGrids,
                                         TopGridData *MetaData,
                                         const std::vector<RawEmitterInput> &local_raw_sources,
                                         double t_transport_sec, double t_coupled_sec,
                                         enzo::Coord grid_time, int loop_time,
                                         std::vector<CoalescedEmitter> &io_local_emitters,
                                         bool &out_retiered, double t_transport_compute_sec = -1.0,
                                         bool allow_retier = true);

  // Tears down the Tier-1 / Tier-2 overlay once at `EvolvePhotons` exit, scattering mutated
  // interior species + thermal energy + final RT rates back to `home_proc[g]` and restoring
  // `ProcessorNumber = home_proc[g]`.
  int Teardown(HierarchyEntry **Grids[], const int *nGrids);
  void TeardownIfActive(bool release_shared_arena = false) noexcept;

  const NodeSharedArena &cpu_shared_arena() const noexcept { return cpu_node_arena_; }

 private:
  struct Tier1PrimarySavedState {
    int flat_id = -1;
    int home_proc = 0;
    int orig_nbf = 0;
    std::array<int, 128> orig_field_types{};
    int compact_nbf = 0;
    std::array<int, 128> compact_to_orig_slot{};
    enzo::Coord orig_time = static_cast<enzo::Coord>(0);
    enzo::Coord orig_old_time = static_cast<enzo::Coord>(0);
    enzo::Real orig_dt = static_cast<enzo::Real>(0);
    bool ever_had_radiation = false;
    bool borrowed_sm = false;
  };

  struct Tier2SecondaryState {
    int flat_id = -1;
    int group_idx = -1;
    int replica_slot = 0;
    int primary_proc = 0;
    int grid_size = 0;
    int dims[3] = {1, 1, 1};
    int start_idx[3] = {0, 0, 0};
    int end_idx[3] = {0, 0, 0};
    int active_dims[3] = {1, 1, 1};
    int active_cells = 0;

    // Shared-memory offsets (bytes) in `cpu_node_arena_` for CPU mode:
    std::size_t shm_meta_offset = 0;
    std::size_t shm_sm_offset = 0;
    std::size_t shm_red_meta_offset = 0;
    std::size_t shm_acc_offset = 0;
    std::size_t shm_ifront_offset = 0;
    int n_abs_fields = 0;
    std::array<int, kMaxTier2SlotCap> abs_field_types{};
    std::array<std::size_t, kMaxTier2SlotCap> shm_abs_offsets{};
    std::vector<grid *> host_subgrid_marker;

    // Rank-private CPU absorber fallback when `MPI_Win_allocate_shared` is unavailable:
    std::vector<std::int32_t> host_sm_ids_fallback;
    std::vector<enzo::Real> host_abs_fallback;

    // Rank-private CPU rate accumulators (`n_acc_fields * grid_size`):
    int n_acc_fields = 0;
    std::array<int, kMaxTier2SlotCap> acc_field_types{};
    std::vector<enzo::Real> host_acc_slab;
    std::vector<std::uint8_t> host_ifront_mask;

    // GPU pooled slab (`(n_abs_fields + n_acc_fields) * padded_stride`):
    enzo::staging::ScopedDeviceSlab d_slab;
    int d_field_stride = 0;
    enzo::staging::ScopedDeviceSlab d_subgrid_marker;
    enzo::staging::ScopedDeviceSlab d_ifront_mask;

    bool ray_touched = false;
    bool kdiss_touched = false;
    bool borrowed_grid_sm = false;
    bool has_temp_h2_shield = false;
    bool has_temp_compton = false;
    std::uint64_t ray_segments = 0;

    void ReleaseDevice() noexcept;
  };

  struct Tier2ShmSecSlot {
    int replica_slot = 0;
    int rank = -1;
    std::size_t red_meta_offset = 0;
    std::size_t acc_offset = 0;
    std::size_t ifront_offset = 0;
  };

  struct Tier2ShmGroupLayout {
    int group_idx = -1;
    int flat_id = -1;
    int primary_proc = 0;
    int prim_node = 0;
    int rep_rank_on_my_node = -1;
    bool has_sec_on_my_node = false;
    std::size_t meta_off = 0;
    std::size_t sm_off = 0;
    std::array<std::size_t, kMaxTier2SlotCap> abs_offs{};
    int n_acc_fields = 0;
    int grid_size = 1;
    int active_cells = 1;
    int dims[3] = {1, 1, 1};
    int start_idx[3] = {0, 0, 0};
    int active_dims[3] = {1, 1, 1};
    std::vector<Tier2ShmSecSlot> local_sec_slots;
  };

  struct Tier1ShmSlotLayout {
    int fid = -1;
    int home_proc = 0;
    int primary_proc = 0;
    std::size_t setup_off = 0;
    std::size_t td_off = 0;
    int dims[3] = {1, 1, 1};
    int sidx[3] = {0, 0, 0};
    int adims[3] = {1, 1, 1};
    int gsz = 1;
    int act = 1;
  };

  struct CachedLevelAdjStamp {
    HierarchyEntry *entry = nullptr;
    grid *g = nullptr;
    std::uint64_t instance_id = 0;
    RTGridGeomPOD geom{};
    std::uint64_t hkey = 0;
    int dims[3] = {1, 1, 1};
    int sidx[3] = {0, 0, 0};
    int adims[3] = {1, 1, 1};
    int gsz = 1;
    int act = 1;
    double pad_real_b = 0.0;
    double linear_cells = 4.0;
  };

  struct CachedLevelFluxAdj {
    bool valid = false;
    bool pairs_valid = false;
    int num_grids = 0;
    std::vector<CachedLevelAdjStamp> stamps;
    std::vector<std::pair<int, int>> touching_pairs;
    // CSR view of `touching_pairs` (edges directed ia -> ib with ia < ib) so Step 6
    // iterates only active RT grids (~6% of hierarchy) instead of all ~400k pairs.
    std::vector<int> pair_off;
    std::vector<int> pair_nbr;
  };

  void FlattenHierarchy(HierarchyEntry **Grids[], const int *nGrids);
  int ApplyTier1Setup(const std::vector<CoalescedEmitter> &home_emitters,
                      std::vector<CoalescedEmitter> &out_primary_emitters);
  int PrepareTier2Structures();
  void ReleaseTier2Structures() noexcept;
  void FinishPendingKalmanAllgather() noexcept;
  const std::vector<int> &GetCachedWorldToNodeRank(const enzo::mpi::Topology &mpi_topo);

  bool active_ = false;
  bool sm_broadcast_done_ = false;
  bool all_nodes_shared_win_ok_ = true;
  int total_grids_ = 0;
  int canonical_nbf_ = 0;
  bool canonical_schema_cached_ = false;
  std::array<int, 128> canonical_ft_{};
  std::vector<grid *> flat_grids_;
  std::vector<HierarchyEntry *> flat_entries_;
  std::vector<int> flat_levels_;
  std::vector<int> flat_grid_nums_;
  std::vector<int> home_procs_;

  RTLoadBalancePlan plan_;
  std::unordered_map<int, Tier1PrimarySavedState> tier1_primary_states_;
  std::unordered_map<int, Tier2SecondaryState> tier2_sec_states_;
  std::vector<Tier2ShmGroupLayout> tier2_shm_layouts_;
  std::array<CachedLevelFluxAdj, 64> cached_level_adj_{};
  // Persistent flattened hierarchy caches reused across substeps when all levels hit.
  int cached_flat_total_grids_ = -1;
  std::vector<RTGridGeomPOD> cached_geoms_;
  std::vector<std::uint64_t> cached_hkeys_;
  std::vector<int> cached_gsz_;
  std::vector<int> cached_act_;
  std::vector<double> cached_pad_real_b_;
  std::vector<double> cached_lin_cells_;
  std::vector<int> cached_world_to_node_;
  int cached_w2n_nprocs_ = -1;
  int cached_w2n_node_size_ = -1;
  std::vector<std::uint8_t> grid_replicated_flag_;
  std::vector<Tier1ShmSlotLayout> tier1_shm_slots_;
  std::vector<int> tier1_shm_slot_by_fid_;
  std::vector<std::vector<grid *>> tier1_sm_pool_;
  bool tier1_shm_active_ = false;
  std::size_t tier1_shm_max_fields_ = 0;
  std::size_t tier1_shm_max_setup_fields_ = 0;
  std::size_t tier1_shm_max_td_fields_ = 0;
  int cached_shm_avail_ = -1;
  NodeSharedArena cpu_node_arena_;
  NodeSharedArena tier1_shm_arena_;
#ifdef USE_MPI
  MPI_Request pending_kalman_req_ = MPI_REQUEST_NULL;
  RTRankTimingSample pending_kalman_send_sample_{};
  std::vector<RTRankTimingSample> pending_kalman_samples_;
#endif
  struct SparseSegEntry {
    std::int32_t fid = 0;
    std::uint32_t pack = 0;
  };

  std::vector<SparseSegEntry> loc_sparse_seg_;
  std::vector<SparseSegEntry> glb_sparse_seg_;
  std::vector<int> seg_cnts_;
  std::vector<int> seg_displs_;
  double measured_overlay_overhead_sec_ = 0.0;
  double last_setup_wall_sec_ = 0.0;
  int gated_off_cooldown_ = 0;
  int gated_off_backoff_ = 16;
  int gated_off_total_grids_ = -1;
  int gated_off_expected_substeps_ = -1;
  bool pending_gpu_emit_active_ = false;
  std::int32_t pending_gpu_emit_rays_ = 0;
  std::vector<enzo::graph::MorayGpuEmitBinPOD> pending_gpu_emits_;
};

}  // namespace enzo::rt

#endif  // ENZO_RT_LOAD_BALANCE_OVERLAY_H_
