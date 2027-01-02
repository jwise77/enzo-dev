/***********************************************************************
/
/  DEVICE-RESIDENT MORAY RT WAVEFRONT CONTROL STATE (PHASE 4B)
/
/  PURPOSE:
/    Compact POD control block resident in device VRAM driving multi-hop
/    ping-pong Moray adaptive ray-tracing wavefront graphs without per-hop
/    CPU round-trips:
/      - Tier A (NVIDIA CUDA 12.4+): `CU_GRAPH_COND_TYPE_WHILE` looping
/        ping-pong wavefront hops until `n_active == 0` or an exact host
/        bailout triggers (need-grid, capacity headroom, error, paused).
/      - Tier B+ (Intel Level Zero): hardware `IndirectGroupCount` K-hop
/        burst graph sizing each hop's workgroups dynamically from VRAM
/        `n_active` and launching 0 EU workgroups after completion/bailout.
/
************************************************************************/

#ifndef ENZO_GRAPH_DEVICE_MORAY_STATE_H_
#define ENZO_GRAPH_DEVICE_MORAY_STATE_H_

#include "EnzoGraphDeviceStd.h"
#include "EnzoTypes.h"
#include "PhotonPackage.h"

namespace enzo::graph {

inline constexpr std::uint32_t kMorayBailoutNone = 0u;
inline constexpr std::uint32_t kMorayBailoutDone = 1u << 0;         // n_active == 0
inline constexpr std::uint32_t kMorayBailoutNeedGrid = 1u << 1;     // lazy slab/marker miss
inline constexpr std::uint32_t kMorayBailoutErr = 1u << 2;          // counter overflow / error
inline constexpr std::uint32_t kMorayBailoutCapacity = 1u << 3;     // queue headroom insufficient
inline constexpr std::uint32_t kMorayBailoutPausedFlush = 1u << 4;  // eager SuperSource merge
inline constexpr std::uint32_t kMorayBailoutMaxHops = 1u << 5;      // burst hop ceiling reached
inline constexpr std::uint32_t kMorayBailoutRemoteFlush = 1u << 6;  // early IPC remote feed

// Mirrors enzo_rt::kCnt* indices (`[0]=next, [1]=remote, [2]=finished, [3]=paused, [4]=err, [5]=need_grid`).
inline constexpr int kMorayNumCounters = 6;
inline constexpr int kMorayMaxInlinePeers = 16;

struct DeviceMorayState {
  // Ping-pong active queue parity: 0 => read q0, write q1; 1 => read q1, write q0.
  std::int32_t parity = 0;
  std::int32_t n_active = 0;
  std::int32_t hop_count = 0;
  std::int32_t max_hops = 32;

  std::int32_t q_cap = 0;
  std::int32_t remote_cap = 0;
  std::int32_t finished_cap = 0;
  std::int32_t paused_cap = 0;

  std::int32_t source_clustering = 0;
  std::int32_t started = 0;  // 0 before first hop of a launch, 1 after hop 0 ran
  std::uint32_t bailout_mask = kMorayBailoutNone;
  std::int32_t paused_flush_threshold = 1;  // Bail out for SuperSource merge once pau >= threshold
  std::int32_t eager_hop_limit = 0;         // Optional hop interval for multi-rank eager probes
  std::int32_t remote_flush_threshold = 0;  // Bail out to feed idle IPC peer once rem >= threshold
  std::int32_t ray_cursor = 0;              // Dynamic per-hop warp work-stealing ray cursor

  // In-graph single-rank SuperSource frontier merge state (eliminates host round-trips).
  std::int32_t paused_parity = 0;           // 0 => live paused=v[4], unready=v[5]; 1 => swapped
  std::int32_t paused_regridded = 0;        // Paused rays [0..paused_regridded) already regridded
  std::int32_t in_graph_merge_enabled = 0;  // 1 => run frontier merges inside CUDA WHILE graph
  std::int32_t merge_pending = 0;           // 1 => previous WHILE iteration ran IF(merge)
  std::int32_t merge_count = 0;             // Number of in-graph frontier merges executed
  std::int32_t unready_cap = 0;             // Capacity of ping-pong unready paused queue
  std::int32_t merge_chunk_cap = 0;         // Max paused rays per single-chunk hash merge
  std::int32_t hash_cap = 0;                // Allocated power-of-2 capacity of d_head_ray
  std::int32_t active_hash_mask = 4095;     // Dynamic pow2(2*n_paused)-1 mask for L2 locality
  std::int32_t ss_count = 0;                // SuperSource table size
  std::int32_t merge_n_paused = 0;          // Snapshot of paused count entering IF(merge)
  std::int32_t merge_regrid_begin = 0;      // Snapshot of paused_regridded entering IF(merge)
  std::int32_t merge_regrid_count = 0;      // Snapshot of new paused rays to regrid in IF(merge)
  std::int32_t merge_inplace = 0;  // 1 => leave unready rays in place, tombstone ready rays

  // Live atomic counters shared directly with the Moray wavefront kernel!
  std::int32_t counters[kMorayNumCounters] = {0, 0, 0, 0, 0, 0};

  // Inline per-peer outgoing remote ray histogram (P <= kMorayMaxInlinePeers),
  // accumulated in the cold remote-exit branch so multi-rank waves skip
  // `try_count_remote_peers` kernel launches and extra stream syncs.
  std::int32_t inline_peer_count = 0;
  std::int32_t peer_send_cnt[kMorayMaxInlinePeers] = {};
};

// Runtime device pointers refreshed into persistent StagingPack before each
// MorayWavefrontGraph launch so GraphExecHandle bakes zero ephemeral slab pointers.
struct DeviceMorayBindings {
  const void *d_prm = nullptr;
  const void *d_grid_ctx = nullptr;
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  unsigned long long *d_grid_ray_segments = nullptr;

  // Optional in-graph SuperSource frontier merge scratch pointers.
  std::int32_t *d_ss_hist = nullptr;
  std::uint8_t *d_ready_mask = nullptr;
  const std::int32_t *d_ss_parent = nullptr;
  const std::uint8_t *d_ss_valid = nullptr;
  std::int32_t *d_head_ray = nullptr;
  std::int32_t *d_touched_slots = nullptr;
  double *d_sum_photons = nullptr;
  double *d_sum_w_edti = nullptr;
  double *d_sum_w_col = nullptr;
  double *d_sum_w_rad = nullptr;
  double *d_sum_w_ct = nullptr;
  double *d_sum_w_et = nullptr;
  std::int32_t *d_merge_counts = nullptr;
};

// Pre-built const & mutable SoA views in device memory so wavefront kernels bind
// `cur_cv` by const reference into global memory (0-byte stack copy, REG<=128).
struct DeviceMorayViews {
  PhotonSoAConstView cur_cv[2];  // [0]=q0 const, [1]=q1 const
  PhotonSoAConstView pau_cv[2];  // [0]=p0 const, [1]=p1 const
  PhotonSoAView v[6];            // [0]=q0, [1]=q1, [2]=remote, [3]=finished, [4]=p0, [5]=p1
};

// Compact per-(emitter, energy-bin) descriptor uploaded once per RT substep (~48 KiB vs ~6 MiB)
// so `enzo_moray_emit_rays` populates initial isotropic HEALPix rays directly inside VRAM.
struct MorayGpuEmitBinPOD {
  enzo::Real photons_per_pkg = enzo::Real(0);
  enzo::Real energy = enzo::Real(0);
  ENZO_PHOTON_F64_T cross_section = ENZO_PHOTON_F64_ZERO;
  enzo::Coord src_x = enzo::Coord(0);
  enzo::Coord src_y = enzo::Coord(0);
  enzo::Coord src_z = enzo::Coord(0);
  enzo::Coord dt_photon = enzo::Coord(0);
  enzo::Coord photon_time = enzo::Coord(0);
  std::int32_t type = 0;
  std::int32_t min_level = 0;
  std::int32_t super_source_id = -1;
  std::int32_t grid_flat_id = -1;
  std::int32_t base_packages = 0;
  std::int32_t out_offset = 0;
};

// Action returned by unified wavefront + SuperSource frontier merge controller.
inline constexpr std::int32_t kMorayActionStop = 0;
inline constexpr std::int32_t kMorayActionHop = 1;
inline constexpr std::int32_t kMorayActionMerge = 2;

// Counter indices mirroring `enzo_rt::kCnt*`.
inline constexpr int kMorayCntNext = 0;
inline constexpr int kMorayCntRemote = 1;
inline constexpr int kMorayCntFinished = 2;
inline constexpr int kMorayCntPaused = 3;
inline constexpr int kMorayCntErr = 4;
inline constexpr int kMorayCntNeedGrid = 5;

// Single-source ping-pong Moray wavefront hop control transition shared between
// `EnzoGraphKernels_Moray_Impl.h` and `EnzoGraphKernels_Scheduler_Impl.h`.
// Returns `true` iff the next wavefront hop should execute with `st.n_active` rays.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline bool moray_hop_control_tick_shared(DeviceMorayState &st) noexcept {
  if (st.bailout_mask != kMorayBailoutNone) {
    return false;
  }
  if (st.started != 0) {
    const std::int32_t nxt = st.counters[kMorayCntNext];
    const std::int32_t rem = st.counters[kMorayCntRemote];
    const std::int32_t fin = st.counters[kMorayCntFinished];
    const std::int32_t pau = st.counters[kMorayCntPaused];
    const std::int32_t err = st.counters[kMorayCntErr];
    const std::int32_t need = st.counters[kMorayCntNeedGrid];

    st.hop_count += 1;

    if (err != 0) {
      st.bailout_mask |= kMorayBailoutErr;
      return false;
    }
    if (need > 0) {
      st.parity ^= 1;
      st.n_active = nxt;
      st.bailout_mask |= kMorayBailoutNeedGrid;
      return false;
    }

    st.parity ^= 1;
    st.n_active = nxt;

    if (nxt <= 0) {
      st.bailout_mask |= kMorayBailoutDone;
      return false;
    }
    if (st.source_clustering != 0 && pau > 0) {
      const bool thresh_hit = (st.paused_flush_threshold <= 0 || pau >= st.paused_flush_threshold);
      const bool hop_probe_hit =
          (st.eager_hop_limit > 0 && (st.hop_count % st.eager_hop_limit) == 0);
      if (thresh_hit || hop_probe_hit) {
        st.bailout_mask |= kMorayBailoutPausedFlush;
        return false;
      }
    }
    if (st.remote_flush_threshold > 0 && rem >= st.remote_flush_threshold) {
      st.bailout_mask |= kMorayBailoutRemoteFlush;
      return false;
    }
    if (st.hop_count >= st.max_hops) {
      st.bailout_mask |= kMorayBailoutMaxHops;
      return false;
    }

    const bool next_short = (4 * static_cast<std::int64_t>(nxt) > st.q_cap);
    const bool rem_short =
        (st.remote_cap > 0 && static_cast<std::int64_t>(rem) + nxt > st.remote_cap);
    const bool fin_short =
        (st.finished_cap > 0 && static_cast<std::int64_t>(fin) + nxt > st.finished_cap);
    const bool pau_short =
        (st.paused_cap > 0 && static_cast<std::int64_t>(pau) + nxt > st.paused_cap);
    if (next_short || rem_short || fin_short || pau_short) {
      st.bailout_mask |= kMorayBailoutCapacity;
      return false;
    }
  } else {
    if (st.n_active <= 0) {
      st.bailout_mask |= kMorayBailoutDone;
      return false;
    }
    if (st.hop_count >= st.max_hops) {
      st.bailout_mask |= kMorayBailoutMaxHops;
      return false;
    }
    const std::int32_t rem = st.counters[kMorayCntRemote];
    const std::int32_t fin = st.counters[kMorayCntFinished];
    const std::int32_t pau = st.counters[kMorayCntPaused];
    const bool next_short = (4 * static_cast<std::int64_t>(st.n_active) > st.q_cap);
    const bool rem_short =
        (st.remote_cap > 0 && static_cast<std::int64_t>(rem) + st.n_active > st.remote_cap);
    const bool fin_short =
        (st.finished_cap > 0 && static_cast<std::int64_t>(fin) + st.n_active > st.finished_cap);
    const bool pau_short =
        (st.paused_cap > 0 && static_cast<std::int64_t>(pau) + st.n_active > st.paused_cap);
    if (next_short || rem_short || fin_short || pau_short) {
      st.bailout_mask |= kMorayBailoutCapacity;
      return false;
    }
    st.started = 1;
  }

  st.counters[kMorayCntNext] = 0;
  st.counters[kMorayCntErr] = 0;
  st.counters[kMorayCntNeedGrid] = 0;
  st.ray_cursor = 0;
  return true;
}

// Unified single-source controller for CUDA conditional graphs combining ping-pong
// wavefront hops with in-graph single-rank SuperSource frontier merges.
// Returns `kMorayActionHop`, `kMorayActionMerge`, or `kMorayActionStop`.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline std::int32_t moray_super_control_tick_shared(
        DeviceMorayState &st, const std::int32_t *d_merge_counts) noexcept {
  if (st.bailout_mask != kMorayBailoutNone) {
    return kMorayActionStop;
  }

  // Case 1: Returning from IF(merge) — commit merged active rays & unready paused rays.
  if (st.merge_pending != 0) {
    st.merge_pending = 0;
    if (st.counters[kMorayCntErr] != 0) {
      st.bailout_mask |= kMorayBailoutErr;
      return kMorayActionStop;
    }
    const std::int32_t n_unique = (d_merge_counts != nullptr) ? d_merge_counts[0] : 0;
    const std::int32_t n_unready = (d_merge_counts != nullptr) ? d_merge_counts[1] : 0;
    st.merge_count += 1;
    if (n_unready > 0) {
      if (st.merge_inplace != 0) {
        st.counters[kMorayCntPaused] = st.merge_n_paused;
        st.paused_regridded = st.merge_n_paused;
      } else {
        st.paused_parity ^= 1;
        st.counters[kMorayCntPaused] = n_unready;
        st.paused_regridded = n_unready;
      }
    } else {
      st.counters[kMorayCntPaused] = 0;
      st.paused_regridded = 0;
    }
    st.merge_inplace = 0;
    st.n_active = n_unique;
    st.started = 0;
    if (st.remote_cap > 0 && st.counters[kMorayCntRemote] > 0) {
      st.bailout_mask |= kMorayBailoutRemoteFlush;
      return kMorayActionStop;
    }
    if (n_unique <= 0) {
      st.bailout_mask |= kMorayBailoutDone;
      return kMorayActionStop;
    }
  }

  // Case 2: Starting a fresh wavefront (initial launch or immediately after merge).
  if (st.started == 0) {
    if (st.n_active <= 0) {
      st.bailout_mask |= kMorayBailoutDone;
      return kMorayActionStop;
    }
    if (st.hop_count >= st.max_hops) {
      st.bailout_mask |= kMorayBailoutMaxHops;
      return kMorayActionStop;
    }
    const std::int32_t rem = st.counters[kMorayCntRemote];
    const std::int32_t fin = st.counters[kMorayCntFinished];
    const std::int32_t pau = st.counters[kMorayCntPaused];
    const bool next_short = (4 * static_cast<std::int64_t>(st.n_active) > st.q_cap);
    const bool rem_short =
        (st.remote_cap > 0 && static_cast<std::int64_t>(rem) + st.n_active > st.remote_cap);
    const bool fin_short =
        (st.finished_cap > 0 && static_cast<std::int64_t>(fin) + st.n_active > st.finished_cap);
    const bool pau_short =
        (st.paused_cap > 0 && static_cast<std::int64_t>(pau) + st.n_active > st.paused_cap);
    if (next_short || rem_short || fin_short || pau_short) {
      st.bailout_mask |= kMorayBailoutCapacity;
      return kMorayActionStop;
    }
    st.started = 1;
    st.counters[kMorayCntNext] = 0;
    st.counters[kMorayCntErr] = 0;
    st.counters[kMorayCntNeedGrid] = 0;
    st.ray_cursor = 0;
    return kMorayActionHop;
  }

  // Case 3: Returning from IF(hop) — commit hop counters, continue hopping, or enter IF(merge).
  const std::int32_t nxt = st.counters[kMorayCntNext];
  const std::int32_t rem = st.counters[kMorayCntRemote];
  const std::int32_t fin = st.counters[kMorayCntFinished];
  const std::int32_t pau = st.counters[kMorayCntPaused];
  const std::int32_t err = st.counters[kMorayCntErr];
  const std::int32_t need = st.counters[kMorayCntNeedGrid];

  st.hop_count += 1;

  if (err != 0) {
    st.bailout_mask |= kMorayBailoutErr;
    return kMorayActionStop;
  }
  if (need > 0) {
    st.parity ^= 1;
    st.n_active = nxt;
    st.bailout_mask |= kMorayBailoutNeedGrid;
    return kMorayActionStop;
  }

  st.parity ^= 1;
  st.n_active = nxt;

  if (nxt <= 0) {
    if (st.in_graph_merge_enabled != 0 && rem == 0 && pau > 0 && st.ss_count > 0 &&
        d_merge_counts != nullptr && pau <= st.merge_chunk_cap &&
        2 * static_cast<std::int64_t>(pau) <= static_cast<std::int64_t>(st.hash_cap) &&
        pau <= st.q_cap && pau <= st.unready_cap && st.hop_count < st.max_hops) {
      std::int32_t hcap = 4096;
      const std::int64_t need_h = 2 * static_cast<std::int64_t>(pau);
      while (static_cast<std::int64_t>(hcap) < need_h && hcap < st.hash_cap) {
        hcap <<= 1;
      }
      if (hcap > st.hash_cap) {
        hcap = st.hash_cap;
      }
      st.active_hash_mask = hcap - 1;
      st.merge_n_paused = pau;
      st.merge_regrid_begin = st.paused_regridded;
      st.merge_regrid_count = (pau > st.paused_regridded) ? (pau - st.paused_regridded) : 0;
      const std::int64_t pau_q_headroom =
          static_cast<std::int64_t>(pau) + static_cast<std::int64_t>(pau >> 1);
      const std::int64_t pau_h_headroom =
          static_cast<std::int64_t>(pau) + static_cast<std::int64_t>(pau >> 2);
      st.merge_inplace =
          (st.paused_cap > 0 && pau_q_headroom <= static_cast<std::int64_t>(st.paused_cap) &&
           pau_h_headroom <= static_cast<std::int64_t>(st.merge_chunk_cap) &&
           2 * pau_h_headroom <= static_cast<std::int64_t>(st.hash_cap))
              ? 1
              : 0;
      st.merge_pending = 1;
      st.counters[kMorayCntErr] = 0;
      return kMorayActionMerge;
    }
    st.bailout_mask |= kMorayBailoutDone;
    return kMorayActionStop;
  }

  if (st.source_clustering != 0 && pau > 0) {
    const bool thresh_hit = (st.paused_flush_threshold <= 0 || pau >= st.paused_flush_threshold);
    const bool hop_probe_hit = (st.eager_hop_limit > 0 && (st.hop_count % st.eager_hop_limit) == 0);
    if (thresh_hit || hop_probe_hit) {
      st.bailout_mask |= kMorayBailoutPausedFlush;
      return kMorayActionStop;
    }
  }
  if (st.remote_flush_threshold > 0 && rem >= st.remote_flush_threshold) {
    st.bailout_mask |= kMorayBailoutRemoteFlush;
    return kMorayActionStop;
  }
  if (st.hop_count >= st.max_hops) {
    st.bailout_mask |= kMorayBailoutMaxHops;
    return kMorayActionStop;
  }

  const bool next_short = (4 * static_cast<std::int64_t>(nxt) > st.q_cap);
  const bool rem_short =
      (st.remote_cap > 0 && static_cast<std::int64_t>(rem) + nxt > st.remote_cap);
  const bool fin_short =
      (st.finished_cap > 0 && static_cast<std::int64_t>(fin) + nxt > st.finished_cap);
  const bool pau_short =
      (st.paused_cap > 0 && static_cast<std::int64_t>(pau) + nxt > st.paused_cap);
  if (next_short || rem_short || fin_short || pau_short) {
    st.bailout_mask |= kMorayBailoutCapacity;
    return kMorayActionStop;
  }

  st.counters[kMorayCntNext] = 0;
  st.counters[kMorayCntErr] = 0;
  st.counters[kMorayCntNeedGrid] = 0;
  st.ray_cursor = 0;
  return kMorayActionHop;
}

// Nested-WHILE phase-split helpers (zero IF overhead on inner wavefront hops!):
// 1. `moray_super_init_tick_shared`: runs once before outer WHILE; validates hop 0
//    and returns true iff inner hop WHILE should execute.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline bool moray_super_init_tick_shared(DeviceMorayState &st) noexcept {
  st.merge_pending = 0;
  st.started = 0;
  return moray_super_control_tick_shared(st, nullptr) == kMorayActionHop;
}

// 2. `moray_super_hop_tick_shared`: runs at the end of each inner hop WHILE iteration;
//    returns `kMorayActionHop` (continue inner WHILE), `kMorayActionMerge` (exit inner WHILE,
//    enter IF(merge)), or `kMorayActionStop` (exit both WHILE loops).
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline std::int32_t moray_super_hop_tick_shared(DeviceMorayState &st,
                                                    const std::int32_t *d_merge_counts) noexcept {
  return moray_super_control_tick_shared(st, d_merge_counts);
}

// 3. `moray_super_post_merge_tick_shared`: runs at the end of IF(merge); commits merged
//    active rays + unready paused rays and returns true iff outer WHILE should continue
//    with a new inner hop WHILE.
#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    inline bool moray_super_post_merge_tick_shared(DeviceMorayState &st,
                                                   const std::int32_t *d_merge_counts) noexcept {
  return moray_super_control_tick_shared(st, d_merge_counts) == kMorayActionHop;
}

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_DEVICE_MORAY_STATE_H_
