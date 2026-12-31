/***********************************************************************
/
/  OVERFLOW-PROOF GPU IN-VRAM 2-KERNEL & CPU O(M) THREAD-LOCAL HASH
/  PAUSED-RAY MERGER + PARALLAX-AWARE CONE SHARDING & SENDER PRE-COMBINING
/  (PR 12: perf/moray-rt-load-balancing)
/
/  PURPOSE:
/    1. Parallax-precomputed leaf-sphere cone assignment
/       (ComputeInitialRayReplicaCone48) guaranteeing 100% of rays targeting
/       the same post-parallax leaf `(sid, canon_lvl, new_ipix)` merge pixel
/       are emitted on the same Tier-2 replica with zero leaf-merge MPI hops.
/    2. O(M) open-addressed CPU FlatMergeHashTable (load factor <= 0.50,
/       sparse O(n_unique) clear, double accumulators, zero heap churn) +
/       sender-side paused-ray pre-combining before async MPI send.
/    3. Wait-free 2-kernel GPU in-VRAM MergePausedPhotonsDevice operating
/       directly on DevicePhotonQueue (zero D2H/H2D PCIe transfers, load
/       factor <= 0.50, single-word 32-bit head-index CAS safe on sm_61
/       lockstep SIMT and sm_70+ ITS, chunked <= 256k rays for <= 16 MiB
/       scratch VRAM) + exact bottom-up subtree active-ray readiness gating
/       for eager rank-local wavefront flushing.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_RT_PAUSED_RAY_MERGER_H_
#define ENZO_RT_PAUSED_RAY_MERGER_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTypes.h"
#include "GroupPhotonList.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"

namespace enzo_rt {
struct DevicePhotonQueue;
struct SuperSourceDeviceView;
}  // namespace enzo_rt

namespace enzo::rt {

// Precomputes the base-48 HEALPix cone [0..47] of a newly emitted ray:
//   - If `ss_id >= 0` and valid in `ss_tbl`, intersects `src_pos + t * dir_vec` with the leaf
//     `PauseRadius = merge_radius_factor * ClusteringRadius[ss_id]` sphere around `Pos[ss_id]`
//     and returns `HealpixBaseCone48(x_hit - Pos[ss_id])` (exact post-parallax merge cone!).
//   - Otherwise returns `HealpixBaseCone48(dir_vec)`.
int ComputeInitialRayReplicaCone48(const enzo::Coord src_pos[3], const double dir_vec[3],
                                   std::int32_t ss_id, const enzo_rt::SuperSourceTable *ss_tbl,
                                   enzo::Real merge_radius_factor) noexcept;

// Computes exact bottom-up subtree readiness mask `out_ready_sid[0..N_ss-1]` (`1` iff node `sid`
// has `IsRankLocal[sid] != 0`, `paused_at_sid[sid] > 0`, `active_at_sid[sid] == 0`, AND every
// descendant `d` in `sid`'s subtree has `active_at_sid[d] == 0 && paused_at_sid[d] == 0`).
// Returns true iff at least one `sid` is ready for eager zero-MPI wavefront flushing.
bool ComputeEagerReadySuperSources(const enzo_rt::SuperSourceTable &ss_tbl,
                                   const std::int32_t *active_at_sid,
                                   const std::int32_t *paused_at_sid,
                                   std::vector<std::uint8_t> &out_ready_sid);

// Computes global drain-stage readiness mask `out_ready_sid[0..N_ss-1]` when all in-flight active
// rays have drained: selects every node `sid` with `paused_at_sid[sid] > 0` whose descendants all
// have `paused_at_sid[d] == 0` (bottom-most occupied frontier across all independent clusters!).
bool ComputeFrontierReadySuperSources(const enzo_rt::SuperSourceTable &ss_tbl,
                                      const std::int32_t *paused_at_sid,
                                      std::vector<std::uint8_t> &out_ready_sid);

// Reusable O(M) open-addressed CPU hash table for paused-ray merging (load factor <= 0.50,
// O(n_unique) sparse slot clear, zero per-call heap allocations in steady state).
class FlatMergeHashTable {
 public:
  FlatMergeHashTable() = default;

  // Merges all rays in `paused_in` into `merged_out` (appending to `merged_out` and clearing
  // `paused_in`), advancing each merged ray's `SuperSourceID` to `ParentID[sid]`.
  // When `clear_grid_flat_id == true`, sets `GridFlatID = -1` on emitted rays (for per-grid
  // `Grid::MergePausedPhotonPackages`); otherwise preserves `GridFlatID = dst_fid`.
  // Returns number of unique merged rays emitted.
  int MergePausedSoA(PhotonPackageSoA &paused_in, PhotonPackageSoA &merged_out,
                     const enzo_rt::SuperSourceTable &ss_tbl, bool clear_grid_flat_id);

  // Selective rank-wide merge: merges only rays in `paused_io` whose `SuperSourceID` has
  // `ready_sid_mask[sid] != 0` (or all rays if `ready_sid_mask == nullptr`), appending merged
  // parent rays to `active_out` and compacting any unready rays in-place inside `paused_io`.
  int MergeReadyPausedSoA(PhotonPackageSoA &paused_io, PhotonPackageSoA &active_out,
                          const enzo_rt::SuperSourceTable &ss_tbl,
                          const std::uint8_t *ready_sid_mask);

 private:
  void EnsureCapacity(std::size_t num_rays);

  std::vector<std::int32_t> head_ray_;
  std::vector<std::int32_t> touched_slots_;
  std::vector<double> sum_photons_;
  std::vector<double> sum_w_edti_;
  std::vector<double> sum_w_col_;
  std::vector<double> sum_w_rad_;
  std::vector<double> sum_w_ct_;
  std::vector<double> sum_w_et_;
};

// Pre-combines outbound remote paused rays (`PausedPhoton != FALSE`) sharing
// `(ToProcessor, ToLevel, ToGrid, SuperSourceID, level, ipix, Type, Energy)` in O(M) on the sender
// rank before `PhotonAsyncSession::post_outgoing` / `CommunicationTransferPhotonsSoA`, leaving
// active (`PausedPhoton == FALSE`) packets untouched. Returns number of paused packets eliminated.
std::size_t PrecombineOutgoingPausedPackets(std::vector<RemotePhotonPacket> &outgoing);

// Wait-free 2-kernel GPU in-VRAM paused-ray merger (`HashAccumulatePausedKernel` +
// `CompactAndClearMergedKernel`, chunked at <= 256k rays so pooled scratch stays <= 16 MiB).
//   - Merges rays in `d_paused_q[0..n_paused-1]` whose `SuperSourceID` is ready
//     (`h_ready_sid_mask == nullptr` => all paused rays; otherwise `h_ready_sid_mask[sid] != 0`)
//     directly into `d_active_out_q` starting at `active_out_offset` (updating `n_active_out`!).
//   - Compacts any unready paused rays in-place at the front of `d_paused_q` and updates
//     `n_paused_io` to the remaining unmerged paused count (0 when `h_ready_sid_mask == nullptr`).
//   - Zero D2H / H2D ray payload transfers!
//   - Returns total number of merged parent rays appended to `d_active_out_q`.
int MergePausedPhotonsDevice(enzo_rt::DevicePhotonQueue &d_paused_q, std::int32_t &n_paused_io,
                             enzo_rt::DevicePhotonQueue &d_active_out_q,
                             std::int32_t active_out_offset, std::int32_t &n_active_out,
                             const enzo_rt::SuperSourceTable &h_ss_tbl,
                             const enzo_rt::SuperSourceDeviceView &d_ss_view,
                             const std::uint8_t *h_ready_sid_mask = nullptr);

// Single-rank on-device frontier merge: runs ss_hist -> compute_frontier_ready ->
// hash_accum_paused -> compact_merged_ind in a single stream-ordered launch with 1 sync.
// Returns true if handled on-device (writing merged count to `out_merged`), false to fall back.
bool TryMergeFrontierPausedPhotonsDevice(enzo_rt::DevicePhotonQueue &d_paused_q,
                                         std::int32_t &n_paused_io,
                                         enzo_rt::DevicePhotonQueue &d_active_out_q,
                                         std::int32_t active_out_offset, std::int32_t &n_active_out,
                                         const enzo_rt::SuperSourceDeviceView &d_ss_view,
                                         std::int32_t *d_ss_hist, int &out_merged);

// Device pointers & capacities exported from PersistentDeviceMergeWorkspace so
// MorayWavefrontGraph can execute SuperSource frontier merges completely inside
// the CUDA conditional WHILE graph without host round-trips.
struct InGraphMergeWorkspaceView {
  std::int32_t *d_head_ray = nullptr;
  std::int32_t *d_touched_slots = nullptr;
  double *d_sum_photons = nullptr;
  double *d_sum_w_edti = nullptr;
  double *d_sum_w_col = nullptr;
  double *d_sum_w_rad = nullptr;
  double *d_sum_w_ct = nullptr;
  double *d_sum_w_et = nullptr;
  std::int32_t *d_counts = nullptr;
  std::uint8_t *d_ready_mask = nullptr;
  PhotonSoAView unready_view{};
  std::int32_t unready_cap = 0;
  std::int32_t hash_cap = 0;
  std::int32_t chunk_cap = 0;
};

bool PrepareInGraphSuperSourceMergeWorkspace(std::int32_t min_paused_cap, std::int32_t ss_count,
                                             InGraphMergeWorkspaceView &out);
void SwapInGraphUnreadyPausedQueue(enzo_rt::DevicePhotonQueue &d_paused_q) noexcept;

void ReleasePausedRayMergerDeviceCache() noexcept;

}  // namespace enzo::rt

#endif  // ENZO_RT_PAUSED_RAY_MERGER_H_
