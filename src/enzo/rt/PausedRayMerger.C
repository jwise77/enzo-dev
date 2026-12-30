/***********************************************************************
/
/  OVERFLOW-PROOF GPU IN-VRAM 2-KERNEL & CPU O(M) THREAD-LOCAL HASH
/  PAUSED-RAY MERGER + PARALLAX-AWARE CONE SHARDING & SENDER PRE-COMBINING
/  (PR 12: perf/moray-rt-load-balancing)
/
************************************************************************/

#include "rt/PausedRayMerger.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numeric>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "PhotonSort.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/MorayWavefrontGraph.h"
#endif
#include "rt/MorayDeviceKernels.h"
#include "rt/PausedRayDeviceKernels.h"
#include "rt/SuperSourceBuilder.h"

namespace enzo::rt {

namespace {

using detail::hash_paused_ray_key;
using detail::paused_ray_keys_match;
using detail::splitmix64_hash;

// Returns the smallest power of two >= max(256, min_val) for open-addressing hash tables
// so slot wraparound reduces to bitwise masking (& (cap - 1)). Host-only helper.
inline std::size_t next_pow2_at_least(std::size_t min_val) noexcept {
  std::size_t p = 256;
  while (p < min_val) {
    p <<= 1;
  }
  return p;
}

// Maximum paused rays hashed per GPU kernel launch, scaled by live free VRAM:
//   < 2 GiB:  256k rays (512k slots, ~15 MiB)
//   2-8 GiB:   1M  rays (2M slots,   ~58 MiB)
//   >= 8 GiB:  4M  rays (8M slots,  ~232 MiB) — eliminates multi-chunk splits & Step 4 dedup.
inline constexpr std::int32_t kMinGpuMergeChunkRays = 262144;
inline constexpr std::int32_t kMedGpuMergeChunkRays = 1048576;
inline constexpr std::int32_t kMaxGpuMergeChunkRaysCap = 4194304;
inline constexpr std::int32_t kMaxGpuHashSlotsCap = 8388608;

inline std::int32_t resolve_gpu_merge_chunk_rays() noexcept {
  std::size_t free_vram = 0, total_vram = 0;
  if (enzo::device_pool::query_vram_info_cached(0, &free_vram, &total_vram)) {
    if (free_vram >= 8ull * 1024ull * 1024ull * 1024ull) {
      return kMaxGpuMergeChunkRaysCap;
    }
    if (free_vram >= 2ull * 1024ull * 1024ull * 1024ull) {
      return kMedGpuMergeChunkRays;
    }
  }
  return kMinGpuMergeChunkRays;
}

struct PersistentDeviceMergeWorkspace {
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  std::int32_t hash_cap = 0;
  int dev_id = -1;
  bool host_backed_slab = false;

  std::int32_t *d_head_ray = nullptr;
  std::int32_t *d_touched_slots = nullptr;
  double *d_sum_photons = nullptr;
  double *d_sum_w_edti = nullptr;
  double *d_sum_w_col = nullptr;
  double *d_sum_w_rad = nullptr;
  double *d_sum_w_ct = nullptr;
  double *d_sum_w_et = nullptr;
  std::int32_t *d_counts = nullptr;  // [0] = n_unique, [1] = n_unready
  std::uint8_t *d_ready_mask = nullptr;
  std::size_t ready_mask_cap = 0;

  // Pinned host staging buffer for small control transfers (d_counts + d_ready_mask).
  void *h_ctrl_slab = nullptr;
  std::size_t h_ctrl_bytes = 0;
  std::int32_t *h_counts_pinned = nullptr;
  std::uint8_t *h_mask_pinned = nullptr;

  enzo_rt::DevicePhotonQueue unready_tmp_q;

  // Intentionally no static-destructor device_pool free at process exit (matches MorayDeviceKernels).
  ~PersistentDeviceMergeWorkspace() = default;

  // Frees the persistent pooled device or host-backed slab, resets view pointers and capacity
  // metadata to empty defaults, and releases unready_tmp_q. Invoked explicitly (not from the
  // static destructor) before device-pool teardown.
  void Release() noexcept {
    if (h_ctrl_slab != nullptr) {
      enzo::device_pool::free_host_slab(h_ctrl_slab, h_ctrl_bytes);
      h_ctrl_slab = nullptr;
      h_ctrl_bytes = 0;
      h_counts_pinned = nullptr;
      h_mask_pinned = nullptr;
    }
    if (d_slab != nullptr) {
      if (host_backed_slab) {
        enzo::device_pool::free_host_slab(d_slab, slab_bytes);
      } else {
        enzo::device_pool::free_device_slab(d_slab, slab_bytes);
      }
      d_slab = nullptr;
    }
    host_backed_slab = false;
    slab_bytes = 0;
    hash_cap = 0;
    dev_id = -1;
    d_head_ray = nullptr;
    d_touched_slots = nullptr;
    d_sum_photons = nullptr;
    d_sum_w_edti = nullptr;
    d_sum_w_col = nullptr;
    d_sum_w_rad = nullptr;
    d_sum_w_ct = nullptr;
    d_sum_w_et = nullptr;
    d_counts = nullptr;
    d_ready_mask = nullptr;
    ready_mask_cap = 0;
    unready_tmp_q.release();
  }

  // Ensures the pooled hash workspace holds at least max(4096, needed_hash_cap) slots and a
  // ready-mask of max(256, needed_ss_mask) bytes on the active backend (GPU or host slab).
  // Reallocates only on backend, device-ID, or capacity changes, aligning sub-arrays to 128 B
  // for coalesced GPU access and initializing d_head_ray to -1 once per allocation.
  void Ensure(std::int32_t needed_hash_cap, std::size_t needed_ss_mask) {
    const bool use_dev = enzo::target::gpu_active();
    const int dev = use_dev ? enzo::target::target_device() : -1;
    const std::int32_t hcap = std::max<std::int32_t>(4096, needed_hash_cap);
    const std::size_t mcap = std::max<std::size_t>(256, needed_ss_mask);
    if (d_slab != nullptr && host_backed_slab == !use_dev && dev_id == dev && hash_cap >= hcap &&
        ready_mask_cap >= mcap) {
      return;
    }
    Release();

    // Partition one contiguous 128 B-aligned slab across hash, accumulator, and mask arrays.
    const std::size_t hc = static_cast<std::size_t>(hcap);
    const std::size_t o_head = 0;
    const std::size_t o_touch = enzo::staging::align128(o_head + hc * sizeof(std::int32_t));
    const std::size_t o_phot = enzo::staging::align128(o_touch + hc * sizeof(std::int32_t));
    const std::size_t o_edti = enzo::staging::align128(o_phot + hc * sizeof(double));
    const std::size_t o_col = enzo::staging::align128(o_edti + hc * sizeof(double));
    const std::size_t o_rad = enzo::staging::align128(o_col + hc * sizeof(double));
    const std::size_t o_ct = enzo::staging::align128(o_rad + hc * sizeof(double));
    const std::size_t o_et = enzo::staging::align128(o_ct + hc * sizeof(double));
    const std::size_t o_cnt = enzo::staging::align128(o_et + hc * sizeof(double));
    const std::size_t o_mask = enzo::staging::align128(o_cnt + 4 * sizeof(std::int32_t));
    slab_bytes = enzo::staging::align128(o_mask + mcap * sizeof(std::uint8_t));

    // Zero-initialize accumulators and counters once; d_head_ray is set to -1 below.
    if (use_dev) {
      d_slab = enzo::device_pool::alloc_device_slab(slab_bytes);
      enzo::device_pool::zero_device_slab(d_slab, slab_bytes);
      host_backed_slab = false;
    } else {
      d_slab = enzo::device_pool::alloc_host_slab(slab_bytes);
      std::memset(d_slab, 0, slab_bytes);
      host_backed_slab = true;
    }

    char *base = static_cast<char *>(d_slab);
    d_head_ray = reinterpret_cast<std::int32_t *>(base + o_head);
    d_touched_slots = reinterpret_cast<std::int32_t *>(base + o_touch);
    d_sum_photons = reinterpret_cast<double *>(base + o_phot);
    d_sum_w_edti = reinterpret_cast<double *>(base + o_edti);
    d_sum_w_col = reinterpret_cast<double *>(base + o_col);
    d_sum_w_rad = reinterpret_cast<double *>(base + o_rad);
    d_sum_w_ct = reinterpret_cast<double *>(base + o_ct);
    d_sum_w_et = reinterpret_cast<double *>(base + o_et);
    d_counts = reinterpret_cast<std::int32_t *>(base + o_cnt);
    d_ready_mask = reinterpret_cast<std::uint8_t *>(base + o_mask);
    hash_cap = hcap;
    ready_mask_cap = mcap;
    dev_id = dev;

    const std::size_t ho_mask = enzo::staging::align128(4 * sizeof(std::int32_t));
    h_ctrl_bytes = enzo::staging::align128(ho_mask + mcap * sizeof(std::uint8_t));
    h_ctrl_slab = enzo::device_pool::alloc_host_slab(h_ctrl_bytes);
    if (use_dev && h_ctrl_slab != nullptr) {
      enzo::device_pool::pin_host_slab(h_ctrl_slab);
    }
    char *hbase = static_cast<char *>(h_ctrl_slab);
    h_counts_pinned = reinterpret_cast<std::int32_t *>(hbase);
    h_mask_pinned = reinterpret_cast<std::uint8_t *>(hbase + ho_mask);

    // Initialize `d_head_ray[0..hcap-1] = -1` once on allocation; subsequent calls clear ONLY the
    // `n_unique` touched slots in Kernel 2 (`O(n_unique)`, zero full-table memset!).
    std::int32_t *dh = d_head_ray;
    const std::int32_t n_slots = hcap;
    [[maybe_unused]] const std::int32_t n_teams = (n_slots + 255) / 256;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256) \
    is_device_ptr(dh)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t i = 0; i < n_slots; ++i) {
      dh[i] = -1;
    }
  }

  void CopyH2D(void *dst, const void *src, std::size_t bytes) const {
    if (host_backed_slab) {
      std::memcpy(dst, src, bytes);
    } else {
      enzo::device_pool::memcpy_h2d(dst, src, bytes, 0, enzo::target::FieldGroupIndex::kCount);
    }
  }

  void CopyD2H(void *dst, const void *src, std::size_t bytes) const {
    if (host_backed_slab) {
      std::memcpy(dst, src, bytes);
    } else {
      enzo::device_pool::memcpy_d2h(dst, src, bytes, 0, enzo::target::FieldGroupIndex::kCount);
    }
  }
};

PersistentDeviceMergeWorkspace &device_merge_ws() noexcept {
  static PersistentDeviceMergeWorkspace s_ws;
  return s_ws;
}

#ifndef BITWISE_IDENTICALITY
// Kernel 1: Wait-free 32-bit head-index CAS insertion and double-precision weighted
// accumulation over paused rays [chunk_beg, chunk_beg + chunk_len). Unready rays (when
// d_ready_mask is non-null) are copied into unready_v and skipped from hashing; d_counts[0]
// tracks unique slots touched and d_counts[1] tracks unready rays. Runs on GPU offload target
// when ENZO_OMP_OFFLOAD is enabled, or host OpenMP threads otherwise.
void LaunchHashAccumulatePausedKernel(PhotonSoAConstView paused_cv, std::int32_t chunk_beg,
                                      std::int32_t chunk_len, std::int32_t hash_mask,
                                      std::int32_t *d_head_ray, std::int32_t *d_touched_slots,
                                      double *d_sum_photons, double *d_sum_w_edti,
                                      double *d_sum_w_col, double *d_sum_w_rad, double *d_sum_w_ct,
                                      double *d_sum_w_et, std::int32_t *d_counts,
                                      const std::uint8_t *d_ready_mask, std::int32_t ss_count,
                                      PhotonSoAView unready_v, std::int32_t unready_cap) {
  if (chunk_len <= 0) {
    return;
  }
  [[maybe_unused]] const std::int32_t n_teams = (chunk_len + 255) / 256;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256)    \
    is_device_ptr(d_head_ray, d_touched_slots, d_sum_photons, d_sum_w_edti, d_sum_w_col, \
                      d_sum_w_rad, d_sum_w_ct, d_sum_w_et, d_counts, d_ready_mask)       \
    firstprivate(paused_cv, unready_v, chunk_beg, chunk_len, hash_mask, ss_count, unready_cap)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t k = 0; k < chunk_len; ++k) {
    const std::int32_t ri = chunk_beg + k;
    if (paused_cv.Photons[ri] <= enzo::Real(0.0)) {
      continue;
    }
    const std::int32_t sid = paused_cv.SuperSourceID[ri];
    // Route unready super-source rays into the carryover queue before touching the hash table.
    // Out-of-range sid defaults to ready; writes past unready_cap still increment d_counts[1].
    if (d_ready_mask != nullptr) {
      const bool is_ready = (sid >= 0 && sid < ss_count) ? (d_ready_mask[sid] != 0) : true;
      if (!is_ready) {
        std::int32_t upos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
        {
          upos = d_counts[1];
          d_counts[1] += 1;
        }
        if (upos < unready_cap) {
          enzo_rt::copy_photon_slot(unready_v, static_cast<std::size_t>(upos), paused_cv,
                                    static_cast<std::size_t>(ri));
        }
        continue;
      }
    }

    const std::int64_t ipix = paused_cv.ipix[ri];
    const std::int32_t lvl = paused_cv.level[ri];
    const std::int32_t typ = paused_cv.Type[ri];
    const std::int32_t fid = paused_cv.GridFlatID[ri];
    const enzo::Real energy = paused_cv.Energy[ri];

    std::int32_t slot =
        static_cast<std::int32_t>(hash_paused_ray_key(ipix, sid, lvl, typ, fid, energy) &
                                  static_cast<std::uint64_t>(hash_mask));

    // Linear-probe with relaxed CAS claiming the first ray index as the slot representative.
    // Only the winning thread appends slot to d_touched_slots so Kernel 2 clears it once.
    for (std::int32_t probe = 0; probe <= hash_mask; ++probe) {
      std::int32_t cur = __atomic_load_n(&d_head_ray[slot], __ATOMIC_RELAXED);
      if (cur == -1) {
        std::int32_t expected = -1;
        if (__atomic_compare_exchange_n(&d_head_ray[slot], &expected, ri, false, __ATOMIC_RELAXED,
                                        __ATOMIC_RELAXED)) {
          std::int32_t u_idx = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
          {
            u_idx = d_counts[0];
            d_counts[0] += 1;
          }
          d_touched_slots[u_idx] = slot;
          cur = ri;
        } else {
          cur = expected;
        }
      }

      // Accumulate photons and photon-weighted emission interval and column density in double
      // precision to limit rounding drift across many merged rays sharing the same key.
      if (cur == ri || paused_ray_keys_match(paused_cv, cur, ipix, sid, lvl, typ, fid, energy)) {
        const double w = static_cast<double>(paused_cv.Photons[ri]);
        const double wedti = w * static_cast<double>(paused_cv.EmissionTimeInterval[ri]);
        const double wcol = w * static_cast<double>(paused_cv.ColumnDensity[ri]);
        const double wrad = w * static_cast<double>(paused_cv.Radius[ri]);
        const double wct = w * static_cast<double>(paused_cv.CurrentTime[ri]);
        const double wet = w * static_cast<double>(paused_cv.EmissionTime[ri]);
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sum_photons[slot] += w;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sum_w_edti[slot] += wedti;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sum_w_col[slot] += wcol;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sum_w_rad[slot] += wrad;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sum_w_ct[slot] += wct;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sum_w_et[slot] += wet;
        break;
      }

      slot = (slot + 1) & hash_mask;
    }
  }
}

// Kernel 2: O(n_unique) compaction into `out_v[out_offset + u]` + sparse slot reset (zero memset!).
void LaunchCompactAndClearMergedKernel(
    PhotonSoAConstView paused_cv, PhotonSoAView out_v, std::int32_t out_offset,
    std::int32_t n_unique, const std::int32_t *d_touched_slots, std::int32_t *d_head_ray,
    double *d_sum_photons, double *d_sum_w_edti, double *d_sum_w_col, double *d_sum_w_rad,
    double *d_sum_w_ct, double *d_sum_w_et, const std::int32_t *d_ss_parent,
    const std::uint8_t *d_ss_valid, std::int32_t ss_count, bool advance_parent_sid) {
  if (n_unique <= 0) {
    return;
  }
  [[maybe_unused]] const std::int32_t n_teams = (n_unique + 255) / 256;
  const int adv_flag = advance_parent_sid ? 1 : 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256)    \
    is_device_ptr(d_touched_slots, d_head_ray, d_sum_photons, d_sum_w_edti, d_sum_w_col, \
                      d_sum_w_rad, d_sum_w_ct, d_sum_w_et, d_ss_parent, d_ss_valid)      \
    firstprivate(paused_cv, out_v, out_offset, n_unique, ss_count, adv_flag)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t u = 0; u < n_unique; ++u) {
    const std::int32_t slot = d_touched_slots[u];
    const std::int32_t rep = d_head_ray[slot];
    const double sum_p = d_sum_photons[slot];
    const double sum_dt = d_sum_w_edti[slot];
    const double sum_c = d_sum_w_col[slot];
    const double sum_r = d_sum_w_rad[slot];
    const double sum_ct = d_sum_w_ct[slot];
    const double sum_et = d_sum_w_et[slot];

    // Sparse clear of only touched slots!
    d_head_ray[slot] = -1;
    d_sum_photons[slot] = 0.0;
    d_sum_w_edti[slot] = 0.0;
    d_sum_w_col[slot] = 0.0;
    d_sum_w_rad[slot] = 0.0;
    d_sum_w_ct[slot] = 0.0;
    d_sum_w_et[slot] = 0.0;

    const double inv_p = (sum_p > 0.0) ? (1.0 / sum_p) : 0.0;
    const enzo::Coord merged_edti = (sum_p > 0.0) ? static_cast<enzo::Coord>(sum_dt * inv_p)
                                                  : paused_cv.EmissionTimeInterval[rep];
    const enzo::Real merged_col =
        (sum_p > 0.0) ? static_cast<enzo::Real>(sum_c * inv_p) : paused_cv.ColumnDensity[rep];
    const enzo::Coord merged_rad =
        (sum_p > 0.0) ? static_cast<enzo::Coord>(sum_r * inv_p) : paused_cv.Radius[rep];
    const enzo::Coord merged_ct =
        (sum_p > 0.0) ? static_cast<enzo::Coord>(sum_ct * inv_p) : paused_cv.CurrentTime[rep];
    const enzo::Coord merged_et =
        (sum_p > 0.0) ? static_cast<enzo::Coord>(sum_et * inv_p) : paused_cv.EmissionTime[rep];
    const std::int32_t sid = paused_cv.SuperSourceID[rep];
    const std::int32_t next_sid = (adv_flag == 0)
                                      ? sid
                                      : ((sid >= 0 && sid < ss_count && d_ss_valid != nullptr &&
                                          d_ss_valid[sid] != 0 && d_ss_parent != nullptr)
                                             ? d_ss_parent[sid]
                                             : -1);

    enzo_rt::write_photon_slot(
        out_v, static_cast<std::size_t>(out_offset + u), static_cast<enzo::Real>(sum_p), merged_rad,
        paused_cv.SourcePositionX[rep], paused_cv.SourcePositionY[rep],
        paused_cv.SourcePositionZ[rep], paused_cv.ipix[rep], paused_cv.level[rep],
        paused_cv.Type[rep], paused_cv.Energy[rep], paused_cv.CrossSection[rep], merged_col,
        enzo::Real(0.0), merged_edti, merged_et, merged_ct, next_sid, paused_cv.GridFlatID[rep]);
  }
}

// Copies count photon SoA slots element-wise from src_v into dst_v over [0, count), running
// on GPU offload teams when ENZO_OMP_OFFLOAD is active or host OpenMP threads otherwise.
// Caller must ensure non-overlapping views sized >= count.
void CopyDevicePhotonSlotsKernel(PhotonSoAView dst_v, PhotonSoAConstView src_v,
                                 std::int32_t count) {
  if (count <= 0) {
    return;
  }
#if defined(ENZO_GPU_GRAPHS)
  if (enzo::graph::graphs_enabled() &&
      enzo::graph::global_moray_wavefront_graph().try_copy_slots(dst_v, 0, src_v, count, true)) {
    return;
  }
#endif
  [[maybe_unused]] const std::int32_t n_teams = (count + 255) / 256;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256) \
    firstprivate(dst_v, src_v, count)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t i = 0; i < count; ++i) {
    enzo_rt::copy_photon_slot(dst_v, static_cast<std::size_t>(i), src_v,
                              static_cast<std::size_t>(i));
  }
}
#endif  // !BITWISE_IDENTICALITY

}  // namespace

// Maps a ray starting at src_pos along unit direction dir_vec to a base HEALPix cone id in
// [0, 47] for replica sharding. When ss_id is valid and merge_radius_factor > 0, intersects
// the ray with the sphere of radius merge_radius_factor * ClusteringRadius[ss_id] around the
// super-source center for parallax; falls back to dir_vec if it misses or has no positive hit.
// All positions and radii share code units.
int ComputeInitialRayReplicaCone48(const enzo::Coord src_pos[3], const double dir_vec[3],
                                   std::int32_t ss_id, const enzo_rt::SuperSourceTable *ss_tbl,
                                   enzo::Real merge_radius_factor) noexcept {
  if (ss_id >= 0 && ss_tbl != nullptr && ss_tbl->Valid(ss_id) &&
      merge_radius_factor > enzo::Real(0)) {
    const double r_merge = static_cast<double>(merge_radius_factor) *
                           static_cast<double>(ss_tbl->ClusteringRadius[ss_id]);
    if (r_merge > 0.0) {
      const double ss_x = static_cast<double>(ss_tbl->PosX[ss_id]);
      const double ss_y = static_cast<double>(ss_tbl->PosY[ss_id]);
      const double ss_z = static_cast<double>(ss_tbl->PosZ[ss_id]);
      const double d0 = static_cast<double>(src_pos[0]) - ss_x;
      const double d1 = static_cast<double>(src_pos[1]) - ss_y;
      const double d2 = static_cast<double>(src_pos[2]) - ss_z;
      const double d2_ss = d0 * d0 + d1 * d1 + d2 * d2;
      const double u_dot_d = dir_vec[0] * d0 + dir_vec[1] * d1 + dir_vec[2] * d2;
      const double disc = u_dot_d * u_dot_d - d2_ss + r_merge * r_merge;
      if (disc >= 0.0) {
        const double sq = std::sqrt(disc);
        const double t_hit = (sq > u_dot_d) ? (-u_dot_d + sq) : (-u_dot_d - sq);
        if (t_hit > 0.0) {
          const double vx = d0 + t_hit * dir_vec[0];
          const double vy = d1 + t_hit * dir_vec[1];
          const double vz = d2 + t_hit * dir_vec[2];
          return HealpixBaseCone48(vx, vy, vz);
        }
      }
    }
  }
  return HealpixBaseCone48(dir_vec[0], dir_vec[1], dir_vec[2]);
}

// Marks rank-local super-sources ready for eager merging: IsRankLocal[sid] != 0, at least one
// paused ray waiting (paused_at_sid[sid] > 0), zero active rays at sid, and zero active or
// paused rays in any descendant. Writes 0/1 flags to out_ready_sid (resized to ss_tbl.Count())
// and returns true if any node is ready. Host-only, O(N_ss) when ParentID[sid] < sid, with a
// bounded ancestor-walk fallback.
bool ComputeEagerReadySuperSources(const enzo_rt::SuperSourceTable &ss_tbl,
                                   const std::int32_t *active_at_sid,
                                   const std::int32_t *paused_at_sid,
                                   std::vector<std::uint8_t> &out_ready_sid) {
  const std::int32_t n_ss = ss_tbl.Count();
  out_ready_sid.assign(static_cast<std::size_t>(std::max(0, n_ss)), 0);
  if (n_ss <= 0 || active_at_sid == nullptr || paused_at_sid == nullptr ||
      ss_tbl.IsRankLocal.empty()) {
    return false;
  }

  // Verify topological order `ParentID[sid] < sid` so a 1-pass reverse sweep accumulates exact
  // descendant pending ray counts in O(N_ss) with zero recursion.
  std::vector<std::int64_t> desc_pending(static_cast<std::size_t>(n_ss), 0);
  bool topological = true;
  for (std::int32_t sid = 0; sid < n_ss; ++sid) {
    if (ss_tbl.Valid(sid) && ss_tbl.ParentID[sid] >= sid) {
      topological = false;
      break;
    }
  }

  // Fast path: reverse sweep accumulates self plus descendant pending counts in one pass.
  if (topological) {
    for (std::int32_t sid = n_ss - 1; sid >= 0; --sid) {
      if (!ss_tbl.Valid(sid)) {
        continue;
      }
      const std::int64_t self_plus_desc =
          desc_pending[static_cast<std::size_t>(sid)] +
          static_cast<std::int64_t>(std::max(0, active_at_sid[sid])) +
          static_cast<std::int64_t>(std::max(0, paused_at_sid[sid]));
      const std::int32_t pid = ss_tbl.ParentID[sid];
      if (pid >= 0 && pid < sid) {
        desc_pending[static_cast<std::size_t>(pid)] += self_plus_desc;
      }
    }
  } else {
    // Non-topological fallback: walk ancestor chains with step guard <= n_ss against cycles.
    for (std::int32_t sid = 0; sid < n_ss; ++sid) {
      if (!ss_tbl.Valid(sid)) {
        continue;
      }
      const std::int64_t own = static_cast<std::int64_t>(std::max(0, active_at_sid[sid])) +
                               static_cast<std::int64_t>(std::max(0, paused_at_sid[sid]));
      if (own == 0) {
        continue;
      }
      std::int32_t p = ss_tbl.ParentID[sid];
      int guard = 0;
      while (p >= 0 && p < n_ss && ++guard <= n_ss) {
        desc_pending[static_cast<std::size_t>(p)] += own;
        p = ss_tbl.ParentID[p];
      }
    }
  }

  // Flag only rank-local nodes whose own active count and full descendant subtree are empty.
  bool any_ready = false;
  for (std::int32_t sid = 0; sid < n_ss; ++sid) {
    if (!ss_tbl.Valid(sid)) {
      continue;
    }
    if (ss_tbl.IsRankLocal[static_cast<std::size_t>(sid)] != 0 && paused_at_sid[sid] > 0 &&
        active_at_sid[sid] == 0 && desc_pending[static_cast<std::size_t>(sid)] == 0) {
      out_ready_sid[static_cast<std::size_t>(sid)] = 1;
      any_ready = true;
    }
  }
  return any_ready;
}

// Marks valid super-sources on the paused-ray frontier: paused_at_sid[sid] > 0 and zero
// paused rays waiting in any descendant subtree (ignoring active rays and rank locality).
// Writes 0/1 flags to out_ready_sid (resized to ss_tbl.Count()) and returns true if any node
// is marked. Host-only; guards ancestor walks to n_ss steps against cyclic ParentID links.
bool ComputeFrontierReadySuperSources(const enzo_rt::SuperSourceTable &ss_tbl,
                                      const std::int32_t *paused_at_sid,
                                      std::vector<std::uint8_t> &out_ready_sid) {
  const std::int32_t n_ss = ss_tbl.Count();
  out_ready_sid.assign(static_cast<std::size_t>(std::max(0, n_ss)), 0);
  if (n_ss <= 0 || paused_at_sid == nullptr) {
    return false;
  }

  std::vector<std::int64_t> desc_paused(static_cast<std::size_t>(n_ss), 0);
  for (std::int32_t sid = 0; sid < n_ss; ++sid) {
    if (!ss_tbl.Valid(sid) || paused_at_sid[sid] <= 0) {
      continue;
    }
    std::int32_t p = ss_tbl.ParentID[sid];
    int guard = 0;
    while (p >= 0 && p < n_ss && ++guard <= n_ss) {
      desc_paused[static_cast<std::size_t>(p)] += paused_at_sid[sid];
      p = ss_tbl.ParentID[p];
    }
  }

  // Flag valid frontier nodes with paused rays and no paused rays in any descendant subtree.
  bool any_ready = false;
  for (std::int32_t sid = 0; sid < n_ss; ++sid) {
    if (ss_tbl.Valid(sid) && paused_at_sid[sid] > 0 &&
        desc_paused[static_cast<std::size_t>(sid)] == 0) {
      out_ready_sid[static_cast<std::size_t>(sid)] = 1;
      any_ready = true;
    }
  }
  return any_ready;
}

// Grows reusable host open-addressing arrays to the next power of two >= max(256, 2*num_rays)
// so load factor stays <= 0.50, reserves touched_slots_, and clears prior touched entries
// without re-zeroing the full table.
void FlatMergeHashTable::EnsureCapacity(std::size_t num_rays) {
  const std::size_t hcap = next_pow2_at_least(std::max<std::size_t>(256, 2 * num_rays));
  if (head_ray_.size() < hcap) {
    head_ray_.assign(hcap, -1);
    sum_photons_.assign(hcap, 0.0);
    sum_w_edti_.assign(hcap, 0.0);
    sum_w_col_.assign(hcap, 0.0);
    sum_w_rad_.assign(hcap, 0.0);
    sum_w_ct_.assign(hcap, 0.0);
    sum_w_et_.assign(hcap, 0.0);
  }
  if (touched_slots_.capacity() < num_rays) {
    touched_slots_.reserve(num_rays);
  }
  touched_slots_.clear();
}

// Merges ready paused rays sharing an identical merge key into active_out and retains any
// unready rays in paused_io.
//
// Role & Conservation: Host PhotonPackageSoA merger for super-source tree reduction. Sums
// Photons in double precision, sets EmissionTimeInterval and ColumnDensity to photon-weighted
// averages, resets SourcePositionDiff to 0, and advances SuperSourceID to ss_tbl.ParentID[sid]
// (or -1 when invalid). Exact equality matches (ipix, SuperSourceID, level, Type, GridFlatID,
// Energy).
//
// Algorithm (BITWISE_IDENTICALITY runs canonical sort-reduce; default uses O(M) open-addressing
// hash with load <= 0.50 and O(n_unique) sparse slot clearing):
//   Step 1: Partition paused rays by ready_sid_mask (null treats all rays as ready).
//   Step 2: Group matching ready rays via PhotonOrderLess sort or linear-probing hash table.
//   Step 3: Accumulate double-precision weighted sums, emit merged rays into active_out, and
//           sparsely reset touched hash slots back to empty sentinels.
//   Step 4: Compact retained unready rays in paused_io (or clear it) and return merged count.
//
// Residency: Host-only; caller owns thread-local FlatMergeHashTable (no atomics or MPI).
int FlatMergeHashTable::MergeReadyPausedSoA(PhotonPackageSoA &paused_io,
                                            PhotonPackageSoA &active_out,
                                            const enzo_rt::SuperSourceTable &ss_tbl,
                                            const std::uint8_t *ready_sid_mask) {
  const std::size_t nphotons = paused_io.size();
  if (nphotons == 0) {
    return 0;
  }

  const std::int32_t ss_cnt = ss_tbl.Count();

#ifdef BITWISE_IDENTICALITY
  // Canonical deterministic sort-reduce path when BITWISE_IDENTICALITY is enabled.
  std::vector<std::int32_t> ready_indices;
  ready_indices.reserve(nphotons);
  std::size_t keep_unready = 0;
  const PhotonSoAConstView pv_init = paused_io.const_view();
  PhotonPackageSoA unready_soa;
  // Step 1: Filter paused rays by ready_sid_mask, preserving unready slots for retention.
  if (ready_sid_mask != nullptr) {
    for (std::size_t i = 0; i < nphotons; ++i) {
      const std::int32_t sid = pv_init.SuperSourceID[i];
      const bool ready = (sid >= 0 && sid < ss_cnt) ? (ready_sid_mask[sid] != 0) : true;
      if (ready) {
        ready_indices.push_back(static_cast<std::int32_t>(i));
      } else {
        unready_soa.append(paused_io.load_slot(i));
        ++keep_unready;
      }
    }
  } else {
    ready_indices.resize(nphotons);
    std::iota(ready_indices.begin(), ready_indices.end(), std::int32_t(0));
  }
  if (ready_indices.empty()) {
    return 0;
  }
  // Step 2: Sort ready indices in canonical PhotonOrderLess order (tie-breaking on index).
  std::sort(ready_indices.begin(), ready_indices.end(), [&](std::int32_t a, std::int32_t b) {
    if (!enzo_rt::PhotonOrderLess(pv_init, a, b) && !enzo_rt::PhotonOrderLess(pv_init, b, a)) {
      return a < b;
    }
    return enzo_rt::PhotonOrderLess(pv_init, a, b);
  });

  // Step 3: Run-length reduce equal-key groups in double precision and advance SuperSourceID.
  int merges = 0;
  std::size_t pos = 0;
  while (pos < ready_indices.size()) {
    const std::int32_t rep = ready_indices[pos];
    PhotonRaySlot cur;
    cur.load(pv_init, static_cast<std::size_t>(rep));
    double sum_p = static_cast<double>(cur.Photons);
    double sum_dt = sum_p * static_cast<double>(cur.EmissionTimeInterval);
    double sum_c = sum_p * static_cast<double>(cur.ColumnDensity);
    double sum_r = sum_p * static_cast<double>(cur.Radius);
    double sum_ct = sum_p * static_cast<double>(cur.CurrentTime);
    double sum_et = sum_p * static_cast<double>(cur.EmissionTime);
    ++pos;
    while (pos < ready_indices.size()) {
      const std::int32_t nxt = ready_indices[pos];
      if (!paused_ray_keys_match(pv_init, rep, pv_init.ipix[nxt], pv_init.SuperSourceID[nxt],
                                 pv_init.level[nxt], pv_init.Type[nxt], pv_init.GridFlatID[nxt],
                                 pv_init.Energy[nxt])) {
        break;
      }
      const double w = static_cast<double>(pv_init.Photons[nxt]);
      sum_p += w;
      sum_dt += w * static_cast<double>(pv_init.EmissionTimeInterval[nxt]);
      sum_c += w * static_cast<double>(pv_init.ColumnDensity[nxt]);
      sum_r += w * static_cast<double>(pv_init.Radius[nxt]);
      sum_ct += w * static_cast<double>(pv_init.CurrentTime[nxt]);
      sum_et += w * static_cast<double>(pv_init.EmissionTime[nxt]);
      ++pos;
    }
    cur.Photons = static_cast<enzo::Real>(sum_p);
    if (sum_p > 0.0) {
      const double inv_p = 1.0 / sum_p;
      cur.EmissionTimeInterval = static_cast<enzo::Coord>(sum_dt * inv_p);
      cur.ColumnDensity = static_cast<enzo::Real>(sum_c * inv_p);
      cur.Radius = static_cast<enzo::Coord>(sum_r * inv_p);
      cur.CurrentTime = static_cast<enzo::Coord>(sum_ct * inv_p);
      cur.EmissionTime = static_cast<enzo::Coord>(sum_et * inv_p);
    }
    cur.SourcePositionDiff = enzo::Real(0.0);
    cur.SuperSourceID = ss_tbl.Valid(cur.SuperSourceID) ? ss_tbl.ParentID[cur.SuperSourceID] : -1;
    active_out.append(cur);
    ++merges;
  }
  // Step 4: Retain only unready paused rays or clear paused_io when all rays merged.
  if (ready_sid_mask != nullptr && keep_unready > 0) {
    paused_io.swap(unready_soa);
  } else {
    paused_io.clear();
  }
  return merges;
#else
  // Step 1: Size hash table (load <= 0.50) and reserve space for deferred unready indices.
  EnsureCapacity(nphotons);
  const std::size_t mask = head_ray_.size() - 1u;
  const PhotonSoAConstView pv = paused_io.const_view();

  std::vector<std::int32_t> unready_indices;
  if (ready_sid_mask != nullptr) {
    unready_indices.reserve(nphotons / 2 + 8);
  }

  for (std::size_t i = 0; i < nphotons; ++i) {
    const std::int32_t ri = static_cast<std::int32_t>(i);
    const std::int32_t sid = pv.SuperSourceID[i];
    if (ready_sid_mask != nullptr) {
      const bool ready = (sid >= 0 && sid < ss_cnt) ? (ready_sid_mask[sid] != 0) : true;
      if (!ready) {
        unready_indices.push_back(ri);
        continue;
      }
    }

    // Step 2: Linear-probe on the full merge key; first arrival anchors the slot index.
    const std::int64_t ipix = pv.ipix[i];
    const std::int32_t lvl = pv.level[i];
    const std::int32_t typ = pv.Type[i];
    const std::int32_t fid = pv.GridFlatID[i];
    const enzo::Real energy = pv.Energy[i];

    std::size_t slot =
        static_cast<std::size_t>(hash_paused_ray_key(ipix, sid, lvl, typ, fid, energy)) & mask;
    for (;;) {
      const std::int32_t cur = head_ray_[slot];
      if (cur < 0) {
        head_ray_[slot] = ri;
        touched_slots_.push_back(static_cast<std::int32_t>(slot));
        const double w = static_cast<double>(pv.Photons[i]);
        sum_photons_[slot] = w;
        sum_w_edti_[slot] = w * static_cast<double>(pv.EmissionTimeInterval[i]);
        sum_w_col_[slot] = w * static_cast<double>(pv.ColumnDensity[i]);
        sum_w_rad_[slot] = w * static_cast<double>(pv.Radius[i]);
        sum_w_ct_[slot] = w * static_cast<double>(pv.CurrentTime[i]);
        sum_w_et_[slot] = w * static_cast<double>(pv.EmissionTime[i]);
        break;
      }
      if (paused_ray_keys_match(pv, cur, ipix, sid, lvl, typ, fid, energy)) {
        const double w = static_cast<double>(pv.Photons[i]);
        sum_photons_[slot] += w;
        sum_w_edti_[slot] += w * static_cast<double>(pv.EmissionTimeInterval[i]);
        sum_w_col_[slot] += w * static_cast<double>(pv.ColumnDensity[i]);
        sum_w_rad_[slot] += w * static_cast<double>(pv.Radius[i]);
        sum_w_ct_[slot] += w * static_cast<double>(pv.CurrentTime[i]);
        sum_w_et_[slot] += w * static_cast<double>(pv.EmissionTime[i]);
        break;
      }
      slot = (slot + 1u) & mask;
    }
  }

  // Step 3: Emit merged rays with weighted averages and sparsely reset touched hash slots.
  const std::size_t n_unique = touched_slots_.size();
  if (n_unique > 0) {
    const std::size_t dst_off = active_out.size();
    active_out.resize_uninit(dst_off + n_unique);
    const PhotonSoAView out_v = active_out.view();

    for (std::size_t u = 0; u < n_unique; ++u) {
      const std::size_t slot = static_cast<std::size_t>(touched_slots_[u]);
      const std::size_t rep = static_cast<std::size_t>(head_ray_[slot]);
      const double sum_p = sum_photons_[slot];
      const double sum_dt = sum_w_edti_[slot];
      const double sum_c = sum_w_col_[slot];
      const double sum_r = sum_w_rad_[slot];
      const double sum_ct = sum_w_ct_[slot];
      const double sum_et = sum_w_et_[slot];

      // O(n_unique) sparse slot clear!
      head_ray_[slot] = -1;
      sum_photons_[slot] = 0.0;
      sum_w_edti_[slot] = 0.0;
      sum_w_col_[slot] = 0.0;
      sum_w_rad_[slot] = 0.0;
      sum_w_ct_[slot] = 0.0;
      sum_w_et_[slot] = 0.0;

      PhotonRaySlot ray;
      ray.load(pv, rep);
      ray.Photons = static_cast<enzo::Real>(sum_p);
      if (sum_p > 0.0) {
        const double inv_p = 1.0 / sum_p;
        ray.EmissionTimeInterval = static_cast<enzo::Coord>(sum_dt * inv_p);
        ray.ColumnDensity = static_cast<enzo::Real>(sum_c * inv_p);
        ray.Radius = static_cast<enzo::Coord>(sum_r * inv_p);
        ray.CurrentTime = static_cast<enzo::Coord>(sum_ct * inv_p);
        ray.EmissionTime = static_cast<enzo::Coord>(sum_et * inv_p);
      }
      ray.SourcePositionDiff = enzo::Real(0.0);
      ray.SuperSourceID = ss_tbl.Valid(ray.SuperSourceID) ? ss_tbl.ParentID[ray.SuperSourceID] : -1;
      ray.store(out_v, dst_off + u);
    }
    touched_slots_.clear();
  }

  // Step 4: Compact unready paused rays in place or clear paused_io when none remain.
  if (unready_indices.empty()) {
    paused_io.clear();
  } else if (unready_indices.size() < nphotons) {
    const PhotonSoAView mut_v = paused_io.view();
    for (std::size_t k = 0; k < unready_indices.size(); ++k) {
      const std::size_t src_i = static_cast<std::size_t>(unready_indices[k]);
      if (src_i != k) {
        PhotonRaySlot s;
        s.load(pv, src_i);
        s.store(mut_v, k);
      }
    }
    paused_io.set_size_unchecked(unready_indices.size());
  }

  return static_cast<int>(n_unique);
#endif
}

// Unconditionally merges all rays in paused_in into merged_out (ready_sid_mask = nullptr)
// and clears paused_in. When clear_grid_flat_id is true, resets GridFlatID to -1 on the newly
// appended range so downstream routing re-binds rays to target grids. Host-only.
int FlatMergeHashTable::MergePausedSoA(PhotonPackageSoA &paused_in, PhotonPackageSoA &merged_out,
                                       const enzo_rt::SuperSourceTable &ss_tbl,
                                       bool clear_grid_flat_id) {
  const std::size_t before = merged_out.size();
  const int n_merged = MergeReadyPausedSoA(paused_in, merged_out, ss_tbl, nullptr);
  if (clear_grid_flat_id && n_merged > 0) {
    std::fill(merged_out.GridFlatID + before, merged_out.GridFlatID + merged_out.size(), -1);
  }
  return n_merged;
}

// Combines duplicate paused remote photon packets in outgoing prior to MPI send. Groups paused
// entries by (ToProcessor, ToLevel, ToGrid, SuperSourceID, level, ipix, Type, Energy), sums
// Photons and photon-weighted EmissionTimeInterval and ColumnDensity in double precision,
// compacts outgoing in place, and returns the count of eliminated packets. Non-paused packets
// are preserved untouched. Host-only, single-threaded per outgoing buffer.
std::size_t PrecombineOutgoingPausedPackets(std::vector<RemotePhotonPacket> &outgoing) {
  if (outgoing.size() <= 1) {
    return 0;
  }

  // Quick scan: skip completely when <= 1 paused packet is present.
  std::size_t n_paused = 0;
  for (const RemotePhotonPacket &rp : outgoing) {
    if (rp.pkt.PausedPhoton != 0) {
      ++n_paused;
    }
  }
  if (n_paused <= 1) {
    return 0;
  }

  // Reuse thread-local power-of-two table with load <= 0.50 (O(n_touched) clear, zero heap allocs).
  const std::size_t hcap = next_pow2_at_least(std::max<std::size_t>(64, 2 * n_paused));
  const std::size_t mask = hcap - 1u;
  thread_local std::vector<std::int32_t> head_out_idx;
  thread_local std::vector<double> sum_p;
  thread_local std::vector<double> sum_dt;
  thread_local std::vector<double> sum_col;
  thread_local std::vector<double> sum_rad;
  thread_local std::vector<double> sum_ct;
  thread_local std::vector<double> sum_et;
  thread_local std::vector<std::size_t> touched;
  if (head_out_idx.size() < hcap) {
    head_out_idx.assign(hcap, -1);
    sum_p.resize(hcap);
    sum_dt.resize(hcap);
    sum_col.resize(hcap);
    sum_rad.resize(hcap);
    sum_ct.resize(hcap);
    sum_et.resize(hcap);
  }
  touched.clear();
  if (touched.capacity() < n_paused) {
    touched.reserve(n_paused);
  }

  const std::size_t orig_sz = outgoing.size();
  std::size_t write_idx = 0;

  // Compact non-paused packets forward and hash paused packets into destination-keyed buckets.
  for (std::size_t i = 0; i < orig_sz; ++i) {
    const RemotePhotonPacket &rp = outgoing[i];
    if (rp.pkt.PausedPhoton == 0) {
      if (write_idx != i) {
        outgoing[write_idx] = rp;
      }
      ++write_idx;
      continue;
    }

    // Pack (ToProcessor:10b, ToLevel:6b, ToGrid:16b) into dst_key for hashing; exact fields
    // are compared below so processor/level/grid ID overflow still merges correctly.
    const PhotonBuffer &b = rp.pkt.buffer;
    const std::int32_t dst_key =
        static_cast<std::int32_t>((rp.ToProcessor & 0x3FF) | ((rp.pkt.ToLevel & 0x3F) << 10) |
                                  ((rp.pkt.ToGrid & 0xFFFF) << 16));
    std::size_t slot = static_cast<std::size_t>(hash_paused_ray_key(
                           b.ipix, b.SuperSourceID, b.level, b.Type, dst_key, b.Energy)) &
                       mask;

    for (;;) {
      const std::int32_t cur_out = head_out_idx[slot];
      if (cur_out < 0) {
        head_out_idx[slot] = static_cast<std::int32_t>(write_idx);
        touched.push_back(slot);
        const double w = static_cast<double>(b.Photons);
        sum_p[slot] = w;
        sum_dt[slot] = w * static_cast<double>(b.EmissionTimeInterval);
        sum_col[slot] = w * static_cast<double>(b.ColumnDensity);
        sum_rad[slot] = w * static_cast<double>(b.Radius);
        sum_ct[slot] = w * static_cast<double>(b.CurrentTime);
        sum_et[slot] = w * static_cast<double>(b.EmissionTime);
        if (write_idx != i) {
          outgoing[write_idx] = rp;
        }
        ++write_idx;
        break;
      }
      // On hash hit, verify full destination and ray key before accumulating weighted totals.
      const RemotePhotonPacket &crp = outgoing[static_cast<std::size_t>(cur_out)];
      const PhotonBuffer &cb = crp.pkt.buffer;
      if (crp.ToProcessor == rp.ToProcessor && crp.pkt.ToLevel == rp.pkt.ToLevel &&
          crp.pkt.ToGrid == rp.pkt.ToGrid && cb.SuperSourceID == b.SuperSourceID &&
          cb.level == b.level && cb.ipix == b.ipix && cb.Type == b.Type && cb.Energy == b.Energy) {
        const double w = static_cast<double>(b.Photons);
        sum_p[slot] += w;
        sum_dt[slot] += w * static_cast<double>(b.EmissionTimeInterval);
        sum_col[slot] += w * static_cast<double>(b.ColumnDensity);
        sum_rad[slot] += w * static_cast<double>(b.Radius);
        sum_ct[slot] += w * static_cast<double>(b.CurrentTime);
        sum_et[slot] += w * static_cast<double>(b.EmissionTime);
        break;
      }
      slot = (slot + 1u) & mask;
    }
  }

  // Finalize summed photon counts and photon-weighted averages, reset touched slots, trim tail.
  for (std::size_t slot : touched) {
    RemotePhotonPacket &dst = outgoing[static_cast<std::size_t>(head_out_idx[slot])];
    head_out_idx[slot] = -1;
    const double sp = sum_p[slot];
    dst.pkt.buffer.Photons = static_cast<enzo::Real>(sp);
    if (sp > 0.0) {
      const double inv_p = 1.0 / sp;
      dst.pkt.buffer.EmissionTimeInterval = static_cast<enzo::Coord>(sum_dt[slot] * inv_p);
      dst.pkt.buffer.ColumnDensity = static_cast<enzo::Real>(sum_col[slot] * inv_p);
      dst.pkt.buffer.Radius = static_cast<enzo::Coord>(sum_rad[slot] * inv_p);
      dst.pkt.buffer.CurrentTime = static_cast<enzo::Coord>(sum_ct[slot] * inv_p);
      dst.pkt.buffer.EmissionTime = static_cast<enzo::Coord>(sum_et[slot] * inv_p);
    }
  }

  outgoing.resize(write_idx);
  return orig_sz - write_idx;
}

// Merges ready paused rays on the active GPU offload (or host-backed slab) queue into
// d_active_out_q starting at active_out_offset, retaining unready rays in d_paused_q.
//
// Role & Conservation: Device counterpart to FlatMergeHashTable::MergeReadyPausedSoA for
// super-source tree reduction. Bounds pooled hash scratch by processing at most
// kMaxGpuMergeChunkRays (256k) rays per launch at load <= 0.50 in d_head_ray
// (kMaxGpuHashSlots = 512k). Sums Photons, Photons * EmissionTimeInterval, and Photons *
// ColumnDensity in double precision, sets SourcePositionDiff = 0, and advances SuperSourceID
// to ParentID[sid] (or -1 when invalid).
//
// Algorithm:
//   Step 1: Ensure d_active_out_q uses full-capacity layout for active_out_offset + n_paused.
//   Step 2: Ensure persistent hash slab, upload h_ready_sid_mask, and size unready_tmp_q.
//   Step 3: Loop over <= 256k-ray chunks running Kernel 1 (CAS hash) and Kernel 2 (compact).
//   Step 4: If multi-chunk (> 256k rays), defer ParentID advance and run a final dedup pass
//           on device (<= 256k unique) or via host FlatMergeHashTable (> 256k unique).
//   Step 5: Swap unready carryover rays into d_paused_q and update n_paused_io / n_active_out.
//           Returns the total count of emitted merged rays.
//
// Residency: GPU offload via OpenMP target when active (host-slab fallback otherwise). Under
// BITWISE_IDENTICALITY, downloads queues and delegates to host canonical sort-reduce.
int MergePausedPhotonsDevice(enzo_rt::DevicePhotonQueue &d_paused_q, std::int32_t &n_paused_io,
                             enzo_rt::DevicePhotonQueue &d_active_out_q,
                             std::int32_t active_out_offset, std::int32_t &n_active_out,
                             [[maybe_unused]] const enzo_rt::SuperSourceTable &h_ss_tbl,
                             [[maybe_unused]] const enzo_rt::SuperSourceDeviceView &d_ss_view,
                             const std::uint8_t *h_ready_sid_mask) {
  const std::int32_t n_paused = n_paused_io;
  if (n_paused <= 0) {
    n_active_out = active_out_offset;
    return 0;
  }

#ifdef BITWISE_IDENTICALITY
  // Under BITWISE_IDENTICALITY, execute canonical sort-reduce for bit-exact reduction ordering.
  PhotonPackageSoA h_paused;
  PhotonPackageSoA h_active;
  if (active_out_offset > 0) {
    d_active_out_q.download_to_host(static_cast<std::size_t>(active_out_offset), h_active);
  }
  d_paused_q.download_to_host(static_cast<std::size_t>(n_paused), h_paused);
  FlatMergeHashTable cpu_merger;
  const int n_merged =
      cpu_merger.MergeReadyPausedSoA(h_paused, h_active, h_ss_tbl, h_ready_sid_mask);
  n_paused_io = static_cast<std::int32_t>(h_paused.size());
  if (n_paused_io > 0) {
    d_paused_q.append_from_host(h_paused, 0, static_cast<std::size_t>(n_paused_io), 0);
  } else {
    d_paused_q.rebind_full_capacity();
  }
  n_active_out = static_cast<std::int32_t>(h_active.size());
  if (n_active_out > 0) {
    d_active_out_q.append_from_host(h_active, 0, static_cast<std::size_t>(n_active_out), 0);
  } else {
    d_active_out_q.rebind_full_capacity();
  }
  return n_merged;
#else
  // Step 1: Ensure `d_active_out_q` can hold `active_out_offset + n_paused` worst-case unique
  // rays with full-capacity layout strides before appending merged outputs.
  const std::size_t need_out_cap =
      static_cast<std::size_t>(active_out_offset) + static_cast<std::size_t>(n_paused);
  const bool layout_is_full =
      (d_active_out_q.capacity > 0) &&
      (d_active_out_q.layout.total_bytes ==
       enzo_rt::DevicePhotonQueue::ComputeLayout(d_active_out_q.capacity).total_bytes);
  if (d_active_out_q.capacity < need_out_cap || (active_out_offset > 0 && !layout_is_full)) {
    if (active_out_offset > 0) {
      enzo_rt::DevicePhotonQueue grown_q;
      const std::size_t target_cap =
          (d_active_out_q.capacity < need_out_cap)
              ? std::max<std::size_t>(need_out_cap, d_active_out_q.capacity * 2)
              : d_active_out_q.capacity;
      grown_q.ensure_capacity(target_cap);
      grown_q.rebind_full_capacity();
      CopyDevicePhotonSlotsKernel(grown_q.d_view, enzo_rt::make_const_view(d_active_out_q.d_view),
                                  active_out_offset);
      d_active_out_q.swap_with(grown_q);
      grown_q.release();
    } else {
      d_active_out_q.ensure_capacity(need_out_cap);
      d_active_out_q.rebind_full_capacity();
    }
  } else {
    d_active_out_q.rebind_full_capacity();
  }

  // Step 2: Ensure persistent hash slab (load <= 0.50), upload ready mask, size unready queue.
  const std::int32_t chunk_cap = resolve_gpu_merge_chunk_rays();
  const std::int32_t max_chunk = std::min<std::int32_t>(n_paused, chunk_cap);
  const std::int32_t hcap = static_cast<std::int32_t>(std::min<std::size_t>(
      static_cast<std::size_t>(kMaxGpuHashSlotsCap),
      next_pow2_at_least(std::max<std::size_t>(4096, 2u * static_cast<std::size_t>(max_chunk)))));
  const std::int32_t ss_cnt = d_ss_view.count;

  PersistentDeviceMergeWorkspace &ws = device_merge_ws();
  ws.Ensure(hcap, static_cast<std::size_t>(std::max(1, ss_cnt)));

  std::uint8_t *d_mask_ptr = nullptr;
  std::size_t pending_mask_bytes = 0;
  if (h_ready_sid_mask != nullptr && ss_cnt > 0) {
    const std::size_t mbytes = static_cast<std::size_t>(ss_cnt) * sizeof(std::uint8_t);
    std::memcpy(ws.h_mask_pinned, h_ready_sid_mask, mbytes);
    d_mask_ptr = ws.d_ready_mask;
    pending_mask_bytes = mbytes;
    ws.unready_tmp_q.ensure_capacity(static_cast<std::size_t>(n_paused));
    ws.unready_tmp_q.rebind_full_capacity();
  }

  // Step 3: Process paused rays in <= chunk_cap chunks via Kernel 1 (hash) and Kernel 2 (emit).
  const bool multi_chunk = (n_paused > chunk_cap);
  std::int32_t total_merged = 0;
  std::int32_t total_unready = 0;
  std::int32_t cur_out_off = active_out_offset;
  const PhotonSoAConstView paused_cv = enzo_rt::make_const_view(d_paused_q.d_view);

  for (std::int32_t off = 0; off < n_paused; off += chunk_cap) {
    const std::int32_t chunk_len = std::min<std::int32_t>(chunk_cap, n_paused - off);
    ws.h_counts_pinned[0] = 0;
    ws.h_counts_pinned[1] = total_unready;

    const PhotonSoAView unready_v =
        (d_mask_ptr != nullptr) ? ws.unready_tmp_q.d_view : PhotonSoAView{};
    const std::int32_t unready_cap =
        (d_mask_ptr != nullptr) ? static_cast<std::int32_t>(ws.unready_tmp_q.capacity) : 0;

    bool ran_fused_direct = false;
#if defined(ENZO_GPU_GRAPHS)
    if (!ws.host_backed_slab && enzo::graph::graphs_enabled()) {
      ran_fused_direct = enzo::graph::global_moray_wavefront_graph().try_hash_and_compact_paused(
          paused_cv, off, chunk_len, hcap - 1, ws.d_head_ray, ws.d_touched_slots, ws.d_sum_photons,
          ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct, ws.d_sum_w_et,
          ws.d_counts, ws.h_counts_pinned, d_mask_ptr,
          (pending_mask_bytes > 0) ? ws.h_mask_pinned : nullptr, pending_mask_bytes, ss_cnt,
          unready_v, unready_cap, d_active_out_q.d_view, cur_out_off, d_ss_view.ParentID,
          d_ss_view.Valid, /*advance_parent_sid=*/!multi_chunk);
      if (ran_fused_direct) {
        pending_mask_bytes = 0;
      }
    }
#endif
    if (ran_fused_direct) {
      const std::int32_t n_unique = ws.h_counts_pinned[0];
      total_unready = ws.h_counts_pinned[1];
      cur_out_off += n_unique;
      total_merged += n_unique;
      continue;
    }

    bool ran_hash_direct = false;
#if defined(ENZO_GPU_GRAPHS)
    if (!ws.host_backed_slab && enzo::graph::graphs_enabled()) {
      ran_hash_direct = enzo::graph::global_moray_wavefront_graph().try_hash_accum_paused(
          paused_cv, off, chunk_len, hcap - 1, ws.d_head_ray, ws.d_touched_slots, ws.d_sum_photons,
          ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct, ws.d_sum_w_et,
          ws.d_counts, ws.h_counts_pinned, d_mask_ptr,
          (pending_mask_bytes > 0) ? ws.h_mask_pinned : nullptr, pending_mask_bytes, ss_cnt,
          unready_v, unready_cap);
      if (ran_hash_direct) {
        pending_mask_bytes = 0;
      }
    }
#endif
    if (!ran_hash_direct) {
      if (pending_mask_bytes > 0) {
        ws.CopyH2D(ws.d_ready_mask, ws.h_mask_pinned, pending_mask_bytes);
        pending_mask_bytes = 0;
      }
      ws.CopyH2D(ws.d_counts, ws.h_counts_pinned, 2 * sizeof(std::int32_t));
      LaunchHashAccumulatePausedKernel(paused_cv, off, chunk_len, hcap - 1, ws.d_head_ray,
                                       ws.d_touched_slots, ws.d_sum_photons, ws.d_sum_w_edti,
                                       ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct, ws.d_sum_w_et,
                                       ws.d_counts, d_mask_ptr, ss_cnt, unready_v, unready_cap);
      ws.CopyD2H(ws.h_counts_pinned, ws.d_counts, 2 * sizeof(std::int32_t));
    }
    const std::int32_t n_unique = ws.h_counts_pinned[0];
    total_unready = ws.h_counts_pinned[1];

    if (n_unique > 0) {
      bool ran_cmp_direct = false;
#if defined(ENZO_GPU_GRAPHS)
      if (!ws.host_backed_slab && enzo::graph::graphs_enabled()) {
        const bool is_last_chunk = (off + chunk_cap >= n_paused);
        ran_cmp_direct = enzo::graph::global_moray_wavefront_graph().try_compact_merged(
            paused_cv, d_active_out_q.d_view, cur_out_off, n_unique, ws.d_touched_slots,
            ws.d_head_ray, ws.d_sum_photons, ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad,
            ws.d_sum_w_ct, ws.d_sum_w_et, d_ss_view.ParentID, d_ss_view.Valid, ss_cnt,
            /*advance_parent_sid=*/!multi_chunk, /*do_sync=*/is_last_chunk);
      }
#endif
      if (!ran_cmp_direct) {
        LaunchCompactAndClearMergedKernel(
            paused_cv, d_active_out_q.d_view, cur_out_off, n_unique, ws.d_touched_slots,
            ws.d_head_ray, ws.d_sum_photons, ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad,
            ws.d_sum_w_ct, ws.d_sum_w_et, d_ss_view.ParentID, d_ss_view.Valid, ss_cnt,
            /*advance_parent_sid=*/!multi_chunk);
      }
      cur_out_off += n_unique;
      total_merged += n_unique;
    }
  }

  // When `multi_chunk == true`, per-chunk passes preserved `sid` so one final dedup pass
  // merges cross-chunk duplicates and advances `sid -> ParentID[sid]`.
  if (multi_chunk && total_merged > 0) {
    // Step 4: Dedup cross-chunk buckets and advance SuperSourceID once.
    if (total_merged <= chunk_cap) {
      ws.h_counts_pinned[0] = 0;
      ws.h_counts_pinned[1] = 0;
      const PhotonSoAConstView act_cv = enzo_rt::make_const_view(d_active_out_q.d_view);
      bool ran_dedup_hash = false;
#if defined(ENZO_GPU_GRAPHS)
      if (!ws.host_backed_slab && enzo::graph::graphs_enabled()) {
        ran_dedup_hash = enzo::graph::global_moray_wavefront_graph().try_hash_accum_paused(
            act_cv, active_out_offset, total_merged, hcap - 1, ws.d_head_ray, ws.d_touched_slots,
            ws.d_sum_photons, ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct,
            ws.d_sum_w_et, ws.d_counts, ws.h_counts_pinned, nullptr, nullptr, 0, 0, PhotonSoAView{},
            0);
      }
#endif
      if (!ran_dedup_hash) {
        ws.CopyH2D(ws.d_counts, ws.h_counts_pinned, 2 * sizeof(std::int32_t));
        LaunchHashAccumulatePausedKernel(
            act_cv, active_out_offset, total_merged, hcap - 1, ws.d_head_ray, ws.d_touched_slots,
            ws.d_sum_photons, ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct,
            ws.d_sum_w_et, ws.d_counts, nullptr, 0, PhotonSoAView{}, 0);
        ws.CopyD2H(ws.h_counts_pinned, ws.d_counts, 2 * sizeof(std::int32_t));
      }
      const std::int32_t dedup_u = ws.h_counts_pinned[0];
      enzo_rt::DevicePhotonQueue dedup_q;
      dedup_q.ensure_capacity(static_cast<std::size_t>(dedup_u));
      dedup_q.rebind_full_capacity();
      bool ran_dedup_cmp = false;
#if defined(ENZO_GPU_GRAPHS)
      if (!ws.host_backed_slab && enzo::graph::graphs_enabled()) {
        ran_dedup_cmp = enzo::graph::global_moray_wavefront_graph().try_compact_merged(
            act_cv, dedup_q.d_view, 0, dedup_u, ws.d_touched_slots, ws.d_head_ray, ws.d_sum_photons,
            ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct, ws.d_sum_w_et,
            d_ss_view.ParentID, d_ss_view.Valid, ss_cnt, /*advance_parent_sid=*/true,
            /*do_sync=*/false);
      }
#endif
      if (!ran_dedup_cmp) {
        LaunchCompactAndClearMergedKernel(
            act_cv, dedup_q.d_view, 0, dedup_u, ws.d_touched_slots, ws.d_head_ray, ws.d_sum_photons,
            ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct, ws.d_sum_w_et,
            d_ss_view.ParentID, d_ss_view.Valid, ss_cnt, /*advance_parent_sid=*/true);
      }
      total_merged = dedup_u;
      cur_out_off = active_out_offset + dedup_u;
      // Copy deduplicated rays back into d_active_out_q[active_out_offset..cur_out_off).
      PhotonSoAView dst_av = d_active_out_q.d_view;
      PhotonSoAConstView src_dv = enzo_rt::make_const_view(dedup_q.d_view);
      bool ran_dedup_cp = false;
#if defined(ENZO_GPU_GRAPHS)
      if (!ws.host_backed_slab && enzo::graph::graphs_enabled()) {
        ran_dedup_cp = enzo::graph::global_moray_wavefront_graph().try_copy_slots(
            dst_av, active_out_offset, src_dv, dedup_u, /*do_sync=*/true);
      }
#endif
      if (!ran_dedup_cp) {
        [[maybe_unused]] const std::int32_t n_teams_cp = (dedup_u + 255) / 256;
        const std::int32_t out_off = active_out_offset;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
        enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for num_teams(n_teams_cp) thread_limit(256) \
    firstprivate(dst_av, src_dv, dedup_u, out_off)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
        for (std::int32_t i = 0; i < dedup_u; ++i) {
          enzo_rt::copy_photon_slot(dst_av, static_cast<std::size_t>(out_off + i), src_dv,
                                    static_cast<std::size_t>(i));
        }
      }
      dedup_q.release();
    } else {
      // >256k unique merged buckets even after per-chunk combine: finish final dedup on host hash.
      PhotonPackageSoA h_mid;
      PhotonPackageSoA h_out;
      if (active_out_offset > 0) {
        d_active_out_q.download_to_host(static_cast<std::size_t>(active_out_offset), h_out);
      }
      d_active_out_q.download_to_host(static_cast<std::size_t>(cur_out_off), h_mid);
      PhotonPackageSoA h_tail;
      h_tail.reserve(static_cast<std::size_t>(total_merged));
      for (std::int32_t i = 0; i < total_merged; ++i) {
        h_tail.append(h_mid.load_slot(static_cast<std::size_t>(active_out_offset + i)));
      }
      FlatMergeHashTable host_dedup;
      total_merged = host_dedup.MergeReadyPausedSoA(h_tail, h_out, h_ss_tbl, nullptr);
      cur_out_off = static_cast<std::int32_t>(h_out.size());
      if (cur_out_off > 0) {
        d_active_out_q.append_from_host(h_out, 0, h_out.size(), 0);
      } else {
        d_active_out_q.rebind_full_capacity();
      }
    }
  }

  // Step 5: Swap unready carryover rays into d_paused_q (if any) and publish updated counts.
  if (d_mask_ptr != nullptr && total_unready > 0) {
    d_paused_q.swap_with(ws.unready_tmp_q);
    d_paused_q.rebind_full_capacity();
    n_paused_io = total_unready;
  } else {
    d_paused_q.rebind_full_capacity();
    n_paused_io = 0;
  }

  n_active_out = cur_out_off;
  return total_merged;
#endif
}

bool TryMergeFrontierPausedPhotonsDevice(
    [[maybe_unused]] enzo_rt::DevicePhotonQueue &d_paused_q,
    [[maybe_unused]] std::int32_t &n_paused_io,
    [[maybe_unused]] enzo_rt::DevicePhotonQueue &d_active_out_q,
    [[maybe_unused]] std::int32_t active_out_offset, [[maybe_unused]] std::int32_t &n_active_out,
    [[maybe_unused]] const enzo_rt::SuperSourceDeviceView &d_ss_view,
    [[maybe_unused]] std::int32_t *d_ss_hist, int &out_merged) {
  out_merged = 0;
#if defined(BITWISE_IDENTICALITY) || !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  const std::int32_t n_paused = n_paused_io;
  const std::int32_t ss_cnt = d_ss_view.count;
  if (n_paused <= 0 || ss_cnt <= 0 || d_ss_hist == nullptr || d_ss_view.ParentID == nullptr ||
      d_ss_view.Valid == nullptr || !enzo::graph::graphs_enabled()) {
    return false;
  }
  const std::int32_t chunk_cap = resolve_gpu_merge_chunk_rays();
  if (n_paused > chunk_cap) {
    return false;
  }
  const std::size_t need_out_cap =
      static_cast<std::size_t>(active_out_offset) + static_cast<std::size_t>(n_paused);
  const bool layout_is_full =
      (d_active_out_q.capacity > 0) &&
      (d_active_out_q.layout.total_bytes ==
       enzo_rt::DevicePhotonQueue::ComputeLayout(d_active_out_q.capacity).total_bytes);
  if (d_active_out_q.capacity < need_out_cap || (active_out_offset > 0 && !layout_is_full)) {
    if (active_out_offset > 0) {
      return false;
    }
    d_active_out_q.ensure_capacity(need_out_cap);
    d_active_out_q.rebind_full_capacity();
  } else {
    d_active_out_q.rebind_full_capacity();
  }
  const std::int32_t hcap = static_cast<std::int32_t>(std::min<std::size_t>(
      static_cast<std::size_t>(kMaxGpuHashSlotsCap),
      next_pow2_at_least(std::max<std::size_t>(4096, 2u * static_cast<std::size_t>(n_paused)))));
  PersistentDeviceMergeWorkspace &ws = device_merge_ws();
  ws.Ensure(hcap, static_cast<std::size_t>(std::max(1, ss_cnt)));
  if (ws.host_backed_slab) {
    return false;
  }
  ws.unready_tmp_q.ensure_capacity(static_cast<std::size_t>(n_paused));
  ws.unready_tmp_q.rebind_full_capacity();

  const PhotonSoAConstView paused_cv = enzo_rt::make_const_view(d_paused_q.d_view);
  if (!enzo::graph::global_moray_wavefront_graph().try_frontier_merge_paused(
          paused_cv, n_paused, hcap - 1, ws.d_head_ray, ws.d_touched_slots, ws.d_sum_photons,
          ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_sum_w_rad, ws.d_sum_w_ct, ws.d_sum_w_et,
          ws.d_counts, ws.h_counts_pinned, d_ss_hist, ws.d_ready_mask, ss_cnt,
          ws.unready_tmp_q.d_view, static_cast<std::int32_t>(ws.unready_tmp_q.capacity),
          d_active_out_q.d_view, active_out_offset, d_ss_view.ParentID, d_ss_view.Valid)) {
    return false;
  }
  const std::int32_t n_unique = ws.h_counts_pinned[0];
  const std::int32_t n_unready = ws.h_counts_pinned[1];
  if (n_unready > 0) {
    d_paused_q.swap_with(ws.unready_tmp_q);
    d_paused_q.rebind_full_capacity();
    n_paused_io = n_unready;
  } else {
    d_paused_q.rebind_full_capacity();
    n_paused_io = 0;
  }
  n_active_out = active_out_offset + n_unique;
  out_merged = static_cast<int>(n_unique);
  return true;
#endif
}

bool PrepareInGraphSuperSourceMergeWorkspace([[maybe_unused]] std::int32_t min_paused_cap,
                                             [[maybe_unused]] std::int32_t ss_count,
                                             InGraphMergeWorkspaceView &out) {
  out = InGraphMergeWorkspaceView{};
#if defined(BITWISE_IDENTICALITY) || !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (ss_count <= 0 || min_paused_cap <= 0 || !enzo::graph::graphs_enabled()) {
    return false;
  }
  const std::int32_t chunk_cap = resolve_gpu_merge_chunk_rays();
  PersistentDeviceMergeWorkspace &ws = device_merge_ws();
  const std::int32_t want_rays =
      std::min<std::int32_t>(chunk_cap, std::max<std::int32_t>(min_paused_cap, ws.hash_cap / 2));
  const std::int32_t hcap = static_cast<std::int32_t>(std::min<std::size_t>(
      static_cast<std::size_t>(kMaxGpuHashSlotsCap),
      next_pow2_at_least(std::max<std::size_t>(4096, 2u * static_cast<std::size_t>(want_rays)))));
  ws.Ensure(hcap, static_cast<std::size_t>(std::max(1, ss_count)));
  if (ws.host_backed_slab) {
    return false;
  }
  ws.unready_tmp_q.ensure_capacity(static_cast<std::size_t>(min_paused_cap));
  ws.unready_tmp_q.rebind_full_capacity();
  out.d_head_ray = ws.d_head_ray;
  out.d_touched_slots = ws.d_touched_slots;
  out.d_sum_photons = ws.d_sum_photons;
  out.d_sum_w_edti = ws.d_sum_w_edti;
  out.d_sum_w_col = ws.d_sum_w_col;
  out.d_sum_w_rad = ws.d_sum_w_rad;
  out.d_sum_w_ct = ws.d_sum_w_ct;
  out.d_sum_w_et = ws.d_sum_w_et;
  out.d_counts = ws.d_counts;
  out.d_ready_mask = ws.d_ready_mask;
  out.unready_view = ws.unready_tmp_q.d_view;
  out.unready_cap = static_cast<std::int32_t>(ws.unready_tmp_q.capacity);
  out.hash_cap = ws.hash_cap;
  out.chunk_cap = chunk_cap;
  return true;
#endif
}

void SwapInGraphUnreadyPausedQueue(enzo_rt::DevicePhotonQueue &d_paused_q) noexcept {
  PersistentDeviceMergeWorkspace &ws = device_merge_ws();
  d_paused_q.swap_with(ws.unready_tmp_q);
  d_paused_q.rebind_full_capacity();
}

void ReleasePausedRayMergerDeviceCache() noexcept {
  device_merge_ws().Release();
}

}  // namespace enzo::rt
