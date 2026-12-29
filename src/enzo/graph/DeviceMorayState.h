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

// Mirrors enzo_rt::kCnt* indices (`[0]=next, [1]=remote, [2]=finished, [3]=paused, [4]=err, [5]=need_grid`).
inline constexpr int kMorayNumCounters = 6;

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
  std::int32_t ray_cursor = 0;              // Dynamic per-hop warp work-stealing ray cursor

  // Live atomic counters shared directly with the Moray wavefront kernel!
  std::int32_t counters[kMorayNumCounters] = {0, 0, 0, 0, 0, 0};
};

// Runtime device pointers refreshed into persistent StagingPack before each
// MorayWavefrontGraph launch so GraphExecHandle bakes zero ephemeral slab pointers.
struct DeviceMorayBindings {
  const void *d_prm = nullptr;
  const void *d_grid_ctx = nullptr;
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  unsigned long long *d_grid_ray_segments = nullptr;
};

// Pre-built const & mutable SoA views in device memory so wavefront kernels bind
// `cur_cv` by const reference into global memory (0-byte stack copy, REG<=128).
struct DeviceMorayViews {
  PhotonSoAConstView cur_cv[2];  // [0]=q0 const, [1]=q1 const
  PhotonSoAView v[5];            // [0]=q0, [1]=q1, [2]=remote, [3]=finished, [4]=paused
};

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
#if defined(ENZO_GPU_GRAPH_CUDA) || defined(ENZO_GPU_GRAPH_HIP)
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
      const bool thresh_hit =
          (st.paused_flush_threshold <= 0 || pau >= st.paused_flush_threshold);
      const bool hop_probe_hit =
          (st.eager_hop_limit > 0 && (st.hop_count % st.eager_hop_limit) == 0);
      if (thresh_hit || hop_probe_hit) {
        st.bailout_mask |= kMorayBailoutPausedFlush;
        return false;
      }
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

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_DEVICE_MORAY_STATE_H_
