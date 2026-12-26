/***********************************************************************
/
/  NON-INVASIVE TWO-TIER ATPHR LOAD-BALANCING OVERLAY & NODE-SHARED
/  REPLICA ENGINE FOR MORAY RADIATIVE TRANSFER (PR 12)
/
/  PURPOSE:
/    1. Hoisted 1-shot Tier-1 primary thin-proxy overlay (set up once
/       before `while (GridTime > PhotonTime)` and torn down once at exit):
/       - Parks `home_proc[g]`'s full 28-field BaryonSlab_ in place (zero
/         PR 9 level_neighborhood_plans invalidations!).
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

#include "EnzoTypes.h"
#include "rt/EnzoRTLoadBalance.h"
#include "rt/SuperSourceBuilder.h"

class grid;
struct HierarchyEntry;
struct TopGridData;
namespace enzo_rt {
struct RTDeviceGridCtx;
}

namespace enzo::rt {

// Host-side pointer view bound into `Grid_WalkPhotonPackage.C`'s `RTGridCtx` for a Tier-2
// secondary replica on `MyProcessorNumber` (read-only absorbers point directly into the node's
// shared-memory `MPI_Win_allocate_shared` arena; write-only accumulators point to rank-private
// zeroed buffers reduced onto `primary_proc[g]` at the end of `EvolvePhotonsSoADDA`).
bool IsOverlayLocalTransportGridPtr(const grid *g, int my_proc) noexcept;

struct Tier2HostReplicaView {
  const enzo::Real *density = nullptr;
  const enzo::Real *fields[7] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
  const enzo::Real *de_field = nullptr;
  const enzo::Real *temp_h2_shield = nullptr;
  const enzo::Real *temp_compton = nullptr;
  const enzo::Real *temp_h2ii = nullptr;

  enzo::Real *kph[3] = {nullptr, nullptr, nullptr};
  enzo::Real *gamma = nullptr;
  enzo::Real *kdissH2I = nullptr;
  enzo::Real *kphHM = nullptr;
  enzo::Real *kdissH2II = nullptr;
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
  );

  void SyncWriteToReaders(
#ifdef USE_MPI
      MPI_Comm node_comm
#endif
  ) const;

  void Release() noexcept;

  void *base_ptr() const noexcept { return base_ptr_; }
  std::size_t allocated_bytes() const noexcept { return allocated_bytes_; }
  bool using_mpi_shared_win() const noexcept { return using_shared_win_; }

 private:
  void *base_ptr_ = nullptr;
  std::size_t allocated_bytes_ = 0;
  bool using_shared_win_ = false;
  bool using_posix_shm_ = false;
  std::size_t posix_shm_bytes_ = 0;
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
  bool has_tier1_moves() const noexcept { return active_ && plan_.has_tier1_moves; }
  bool has_tier2_replicas() const noexcept { return active_ && plan_.has_tier2_replicas; }
  int max_tier1_moved_level() const noexcept { return max_tier1_moved_level_; }
  bool needs_partial_tier1_restore() const noexcept {
    return active_ && plan_.has_tier1_moves && active_tier1_max_level_ < max_tier1_moved_level_;
  }
  const RTLoadBalancePlan &plan() const noexcept { return plan_; }
  bool MatchesHierarchy(HierarchyEntry **Grids[], const int *nGrids) const noexcept;
  int FlushPersistentOverlayIfActive(int dirty_level = 0, int reason = 0);
  int RestorePartialTier1();
  void NotePersistentReuse() noexcept { ++prof_persistent_reuses_; }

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
  // coalesced local emitters in-place with `active_ == false` when `RadiativeTransferLoadBalance == 0`
  // or when the Stage-0 hysteresis gate selects the zero-move Model B fast path).
  int SetupForEvolvePhotons(HierarchyEntry **Grids[], const int *nGrids, TopGridData *MetaData,
                            const std::vector<RawEmitterInput> &local_raw_sources,
                            enzo::Coord grid_time, int loop_time,
                            std::vector<CoalescedEmitter> &out_local_emitters,
                            int persist_max_tier1_level = -1);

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
  // `GlobalRTCostKalman()`, and triggers breakout re-tiering when `K_rem >= 3` and rank skew spikes.
  int RecordSubstepTimingsAndMaybeRetier(HierarchyEntry **Grids[], const int *nGrids,
                                         TopGridData *MetaData,
                                         const std::vector<RawEmitterInput> &local_raw_sources,
                                         double t_transport_sec, double t_coupled_sec,
                                         enzo::Coord grid_time, int loop_time,
                                         std::vector<CoalescedEmitter> &io_local_emitters,
                                         bool &out_retiered,
                                         double t_transport_compute_sec = -1.0,
                                         bool allow_retier = true);

  // Tears down the Tier-1 / Tier-2 overlay once at `EvolvePhotons` exit, scattering mutated
  // interior species + thermal energy + final RT rates back to `home_proc[g]` and restoring
  // `ProcessorNumber = home_proc[g]`.
  int Teardown(HierarchyEntry **Grids[], const int *nGrids);
  void TeardownIfActive(bool release_shared_arena = false) noexcept;
  void PrintProfileSummary() const;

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
    std::array<int, 12> abs_field_types{};
    std::array<std::size_t, 12> shm_abs_offsets{};
    std::vector<grid *> host_subgrid_marker;

    // Rank-private CPU absorber fallback when `MPI_Win_allocate_shared` is unavailable:
    std::vector<std::int32_t> host_sm_ids_fallback;
    std::vector<enzo::Real> host_abs_fallback;

    // Rank-private CPU rate accumulators (`n_acc_fields * grid_size`):
    int n_acc_fields = 0;
    std::array<int, 12> acc_field_types{};
    std::vector<enzo::Real> host_acc_slab;
    std::vector<std::uint8_t> host_ifront_mask;

    // GPU pooled slab (`(n_abs_fields + n_acc_fields) * padded_stride`):
    void *d_slab = nullptr;
    std::size_t d_slab_bytes = 0;
    int d_field_stride = 0;
    std::int32_t *d_subgrid_marker = nullptr;
    std::size_t d_sm_bytes = 0;
    std::uint8_t *d_ifront_mask = nullptr;
    std::size_t d_ifront_bytes = 0;

    bool ray_touched = false;
    bool kdiss_touched = false;
    bool borrowed_grid_sm = false;
    bool has_temp_h2_shield = false;
    bool has_temp_compton = false;
    std::uint64_t ray_segments = 0;

    void ReleaseDevice() noexcept;
  };

  void FlattenHierarchy(HierarchyEntry **Grids[], const int *nGrids);
  int ApplyTier1Setup(const std::vector<CoalescedEmitter> &home_emitters,
                      std::vector<CoalescedEmitter> &out_primary_emitters,
                      int min_level = 0);
  int TeardownTier1FromLevel(int min_level);
  int PrepareTier2Structures();
  void ReleaseTier2Structures() noexcept;

  bool active_ = false;
  bool sm_broadcast_done_ = false;
  bool all_nodes_shared_win_ok_ = true;
  int max_tier1_moved_level_ = -1;
  int active_tier1_max_level_ = -1;
  int total_grids_ = 0;
  int canonical_nbf_ = 0;
  std::array<int, 128> canonical_ft_{};
  std::array<int, 64> persisted_n_grids_{};
  std::array<const grid *, 64> persisted_head_grid_{};
  long long prof_persistent_reuses_ = 0;
  long long prof_partial_flushes_ = 0;
  long long prof_partial_restores_ = 0;
  std::array<long long, 5> prof_flush_reasons_{};
  std::vector<grid *> flat_grids_;
  std::vector<HierarchyEntry *> flat_entries_;
  std::vector<int> flat_levels_;
  std::vector<int> flat_grid_nums_;
  std::vector<int> home_procs_;

  struct CachedLevelAdjPair {
    int u_local = 0;
    int v_local = 0;
    double linear_cells = 4.0;
    double face_b = 0.0;
  };
  struct CachedLevelFluxAdj {
    std::uint64_t geom_hash = 0;
    int num_grids = 0;
    bool valid = false;
    std::vector<CachedLevelAdjPair> pairs;
  };
  std::array<CachedLevelFluxAdj, 64> cached_level_adj_{};

  std::uint64_t cached_plan_key_ = 0;
  bool cached_plan_valid_ = false;
  bool cached_plan_had_prior_segs_ = false;
  int plan_reuse_count_ = 0;
  RTLoadBalancePlan cached_plan_;

  long long prof_setup_calls_ = 0;
  long long prof_plan_reused_ = 0;
  long long prof_active_calls_ = 0;
  long long prof_sum_nact_ = 0;
  long long prof_sum_t1_moved_ = 0;
  long long prof_sum_t2_reps_ = 0;
  long long prof_edge_lvl_hits_ = 0;
  long long prof_edge_lvl_misses_ = 0;

  struct Tier2ShmSecSlot {
    int replica_slot = 0;
    int rank = 0;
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
    std::array<std::size_t, 12> abs_offs{};
    int n_acc_fields = 0;
    int grid_size = 0;
    int active_cells = 0;
    int dims[3] = {1, 1, 1};
    int start_idx[3] = {0, 0, 0};
    int active_dims[3] = {1, 1, 1};
    std::vector<Tier2ShmSecSlot> local_sec_slots;
  };

  void FinishPendingKalmanAllgather() noexcept;

  RTLoadBalancePlan plan_;
  std::unordered_map<int, Tier1PrimarySavedState> tier1_primary_states_;
  std::unordered_map<int, Tier2SecondaryState> tier2_sec_states_;
  std::vector<Tier2ShmGroupLayout> tier2_shm_layouts_;
  std::vector<std::uint8_t> grid_replicated_flag_;
  NodeSharedArena cpu_node_arena_;
#ifdef USE_MPI
  MPI_Comm kalman_comm_ = MPI_COMM_NULL;
  MPI_Request pending_kalman_req_ = MPI_REQUEST_NULL;
  RTRankTimingSample pending_kalman_loc_{};
  std::vector<RTRankTimingSample> pending_kalman_samples_;
#endif
  double measured_overlay_overhead_sec_ = 0.0;
  double last_setup_wall_sec_ = 0.0;
};

}  // namespace enzo::rt

#endif  // ENZO_RT_LOAD_BALANCE_OVERLAY_H_
