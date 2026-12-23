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
#include "EnzoTarget.h"
#include "PhotonSort.h"
#include "rt/MorayDeviceKernels.h"
#include "rt/SuperSourceBuilder.h"

namespace enzo::rt {

namespace {

ENZO_BEGIN_DECLARE_TARGET

inline std::uint64_t splitmix64_hash(std::uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

inline std::uint64_t hash_paused_ray_key(std::int64_t ipix, std::int32_t sid, std::int32_t lvl,
                                         std::int32_t type, std::int32_t fid,
                                         enzo::Real energy) noexcept {
  std::uint32_t ebits = 0;
  if constexpr (sizeof(enzo::Real) == 4) {
    float ef = static_cast<float>(energy);
    std::memcpy(&ebits, &ef, sizeof(std::uint32_t));
  } else {
    std::uint64_t ed = 0;
    double dv = static_cast<double>(energy);
    std::memcpy(&ed, &dv, sizeof(std::uint64_t));
    ebits = static_cast<std::uint32_t>(ed ^ (ed >> 32));
  }
  const std::uint64_t k0 = static_cast<std::uint64_t>(ipix);
  const std::uint64_t k1 =
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(sid))) |
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(fid) & 0x3FFFFFu) << 32) |
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(lvl) & 0x1Fu) << 54) |
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(type) & 0x1Fu) << 59);
  return splitmix64_hash(k0 ^ splitmix64_hash(k1 ^ static_cast<std::uint64_t>(ebits)));
}

inline bool paused_ray_keys_match(const PhotonSoAConstView &v, std::int32_t a, std::int64_t ipix_b,
                                  std::int32_t sid_b, std::int32_t lvl_b, std::int32_t type_b,
                                  std::int32_t fid_b, enzo::Real energy_b) noexcept {
  return v.ipix[a] == ipix_b && v.SuperSourceID[a] == sid_b && v.level[a] == lvl_b &&
         v.Type[a] == type_b && v.GridFlatID[a] == fid_b && v.Energy[a] == energy_b;
}

ENZO_END_DECLARE_TARGET

inline std::size_t next_pow2_at_least(std::size_t min_val) noexcept {
  std::size_t p = 256;
  while (p < min_val) {
    p <<= 1;
  }
  return p;
}

// Maximum paused rays hashed per GPU kernel launch (`256k` rays -> `H = 524,288` slots,
// load factor <= 0.50 guaranteed, total pooled device scratch = 14.7 MiB <= 24 MiB on 2 GiB GPUs).
inline constexpr std::int32_t kMaxGpuMergeChunkRays = 262144;
inline constexpr std::int32_t kMaxGpuHashSlots = 524288;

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
  std::int32_t *d_counts = nullptr;  // [0] = n_unique, [1] = n_unready
  std::uint8_t *d_ready_mask = nullptr;
  std::size_t ready_mask_cap = 0;

  enzo_rt::DevicePhotonQueue unready_tmp_q;

  // Intentionally no static-destructor device_pool free at process exit (matches MorayDeviceKernels).
  ~PersistentDeviceMergeWorkspace() = default;

  void Release() noexcept {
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
    d_counts = nullptr;
    d_ready_mask = nullptr;
    ready_mask_cap = 0;
    unready_tmp_q.release();
  }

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

    const std::size_t hc = static_cast<std::size_t>(hcap);
    const std::size_t o_head = 0;
    const std::size_t o_touch = enzo::staging::align128(o_head + hc * sizeof(std::int32_t));
    const std::size_t o_phot = enzo::staging::align128(o_touch + hc * sizeof(std::int32_t));
    const std::size_t o_edti = enzo::staging::align128(o_phot + hc * sizeof(double));
    const std::size_t o_col = enzo::staging::align128(o_edti + hc * sizeof(double));
    const std::size_t o_cnt = enzo::staging::align128(o_col + hc * sizeof(double));
    const std::size_t o_mask = enzo::staging::align128(o_cnt + 4 * sizeof(std::int32_t));
    slab_bytes = enzo::staging::align128(o_mask + mcap * sizeof(std::uint8_t));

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
    d_counts = reinterpret_cast<std::int32_t *>(base + o_cnt);
    d_ready_mask = reinterpret_cast<std::uint8_t *>(base + o_mask);
    hash_cap = hcap;
    ready_mask_cap = mcap;
    dev_id = dev;

    // Initialize `d_head_ray[0..hcap-1] = -1` once on allocation; subsequent calls clear ONLY the
    // `n_unique` touched slots in Kernel 2 (`O(n_unique)`, zero full-table memset!).
    std::int32_t *dh = d_head_ray;
    const std::int32_t n_slots = hcap;
    [[maybe_unused]] const std::int32_t n_teams = (n_slots + 255) / 256;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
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
// Kernel 1: Wait-free 32-bit head-index CAS + double accumulation over chunk [chunk_beg, chunk_end).
void LaunchHashAccumulatePausedKernel(PhotonSoAConstView paused_cv, std::int32_t chunk_beg,
                                      std::int32_t chunk_len, std::int32_t hash_mask,
                                      std::int32_t *d_head_ray, std::int32_t *d_touched_slots,
                                      double *d_sum_photons, double *d_sum_w_edti,
                                      double *d_sum_w_col, std::int32_t *d_counts,
                                      const std::uint8_t *d_ready_mask, std::int32_t ss_count,
                                      PhotonSoAView unready_v, std::int32_t unready_cap) {
  if (chunk_len <= 0) {
    return;
  }
  [[maybe_unused]] const std::int32_t n_teams = (chunk_len + 255) / 256;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256)              \
    is_device_ptr(d_head_ray, d_touched_slots, d_sum_photons, d_sum_w_edti, d_sum_w_col, d_counts, \
                      d_ready_mask)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t k = 0; k < chunk_len; ++k) {
    const std::int32_t ri = chunk_beg + k;
    const std::int32_t sid = paused_cv.SuperSourceID[ri];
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

      if (cur == ri || paused_ray_keys_match(paused_cv, cur, ipix, sid, lvl, typ, fid, energy)) {
        const double w = static_cast<double>(paused_cv.Photons[ri]);
        const double wedti = w * static_cast<double>(paused_cv.EmissionTimeInterval[ri]);
        const double wcol = w * static_cast<double>(paused_cv.ColumnDensity[ri]);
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
        break;
      }

      slot = (slot + 1) & hash_mask;
    }
  }
}

// Kernel 2: O(n_unique) compaction into `out_v[out_offset + u]` + sparse slot reset (zero memset!).
void LaunchCompactAndClearMergedKernel(PhotonSoAConstView paused_cv, PhotonSoAView out_v,
                                       std::int32_t out_offset, std::int32_t n_unique,
                                       const std::int32_t *d_touched_slots,
                                       std::int32_t *d_head_ray, double *d_sum_photons,
                                       double *d_sum_w_edti, double *d_sum_w_col,
                                       const std::int32_t *d_ss_parent,
                                       const std::uint8_t *d_ss_valid, std::int32_t ss_count,
                                       bool advance_parent_sid) {
  if (n_unique <= 0) {
    return;
  }
  [[maybe_unused]] const std::int32_t n_teams = (n_unique + 255) / 256;
  const int adv_flag = advance_parent_sid ? 1 : 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256)    \
    is_device_ptr(d_touched_slots, d_head_ray, d_sum_photons, d_sum_w_edti, d_sum_w_col, \
                      d_ss_parent, d_ss_valid)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t u = 0; u < n_unique; ++u) {
    const std::int32_t slot = d_touched_slots[u];
    const std::int32_t rep = d_head_ray[slot];
    const double sum_p = d_sum_photons[slot];
    const double sum_dt = d_sum_w_edti[slot];
    const double sum_c = d_sum_w_col[slot];

    // Sparse clear of only touched slots!
    d_head_ray[slot] = -1;
    d_sum_photons[slot] = 0.0;
    d_sum_w_edti[slot] = 0.0;
    d_sum_w_col[slot] = 0.0;

    const double inv_p = (sum_p > 0.0) ? (1.0 / sum_p) : 0.0;
    const enzo::Coord merged_edti = (sum_p > 0.0) ? static_cast<enzo::Coord>(sum_dt * inv_p)
                                                  : paused_cv.EmissionTimeInterval[rep];
    const enzo::Real merged_col =
        (sum_p > 0.0) ? static_cast<enzo::Real>(sum_c * inv_p) : paused_cv.ColumnDensity[rep];
    const std::int32_t sid = paused_cv.SuperSourceID[rep];
    const std::int32_t next_sid = (adv_flag == 0)
                                      ? sid
                                      : ((sid >= 0 && sid < ss_count && d_ss_valid != nullptr &&
                                          d_ss_valid[sid] != 0 && d_ss_parent != nullptr)
                                             ? d_ss_parent[sid]
                                             : -1);

    enzo_rt::write_photon_slot(
        out_v, static_cast<std::size_t>(out_offset + u), static_cast<enzo::Real>(sum_p),
        paused_cv.Radius[rep], paused_cv.SourcePositionX[rep], paused_cv.SourcePositionY[rep],
        paused_cv.SourcePositionZ[rep], paused_cv.ipix[rep], paused_cv.level[rep],
        paused_cv.Type[rep], paused_cv.Energy[rep], paused_cv.CrossSection[rep], merged_col,
        enzo::Real(0.0), merged_edti, paused_cv.EmissionTime[rep], paused_cv.CurrentTime[rep],
        next_sid, paused_cv.GridFlatID[rep]);
  }
}

void CopyDevicePhotonSlotsKernel(PhotonSoAView dst_v, PhotonSoAConstView src_v,
                                 std::int32_t count) {
  if (count <= 0) {
    return;
  }
  [[maybe_unused]] const std::int32_t n_teams = (count + 255) / 256;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams) thread_limit(256)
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

void FlatMergeHashTable::EnsureCapacity(std::size_t num_rays) {
  const std::size_t hcap = next_pow2_at_least(std::max<std::size_t>(256, 2 * num_rays));
  if (head_ray_.size() < hcap) {
    head_ray_.assign(hcap, -1);
    sum_photons_.assign(hcap, 0.0);
    sum_w_edti_.assign(hcap, 0.0);
    sum_w_col_.assign(hcap, 0.0);
  }
  if (touched_slots_.capacity() < num_rays) {
    touched_slots_.reserve(num_rays);
  }
  touched_slots_.clear();
}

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
  std::sort(ready_indices.begin(), ready_indices.end(), [&](std::int32_t a, std::int32_t b) {
    if (!enzo_rt::PhotonOrderLess(pv_init, a, b) && !enzo_rt::PhotonOrderLess(pv_init, b, a)) {
      return a < b;
    }
    return enzo_rt::PhotonOrderLess(pv_init, a, b);
  });

  int merges = 0;
  std::size_t pos = 0;
  while (pos < ready_indices.size()) {
    const std::int32_t rep = ready_indices[pos];
    PhotonRaySlot cur;
    cur.load(pv_init, static_cast<std::size_t>(rep));
    double sum_p = static_cast<double>(cur.Photons);
    double sum_dt = sum_p * static_cast<double>(cur.EmissionTimeInterval);
    double sum_c = sum_p * static_cast<double>(cur.ColumnDensity);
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
      ++pos;
    }
    cur.Photons = static_cast<enzo::Real>(sum_p);
    if (sum_p > 0.0) {
      const double inv_p = 1.0 / sum_p;
      cur.EmissionTimeInterval = static_cast<enzo::Coord>(sum_dt * inv_p);
      cur.ColumnDensity = static_cast<enzo::Real>(sum_c * inv_p);
    }
    cur.SourcePositionDiff = enzo::Real(0.0);
    cur.SuperSourceID = ss_tbl.Valid(cur.SuperSourceID) ? ss_tbl.ParentID[cur.SuperSourceID] : -1;
    active_out.append(cur);
    ++merges;
  }
  if (ready_sid_mask != nullptr && keep_unready > 0) {
    paused_io.swap(unready_soa);
  } else {
    paused_io.clear();
  }
  return merges;
#else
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
        break;
      }
      if (paused_ray_keys_match(pv, cur, ipix, sid, lvl, typ, fid, energy)) {
        const double w = static_cast<double>(pv.Photons[i]);
        sum_photons_[slot] += w;
        sum_w_edti_[slot] += w * static_cast<double>(pv.EmissionTimeInterval[i]);
        sum_w_col_[slot] += w * static_cast<double>(pv.ColumnDensity[i]);
        break;
      }
      slot = (slot + 1u) & mask;
    }
  }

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

      // O(n_unique) sparse slot clear!
      head_ray_[slot] = -1;
      sum_photons_[slot] = 0.0;
      sum_w_edti_[slot] = 0.0;
      sum_w_col_[slot] = 0.0;

      PhotonRaySlot ray;
      ray.load(pv, rep);
      ray.Photons = static_cast<enzo::Real>(sum_p);
      if (sum_p > 0.0) {
        const double inv_p = 1.0 / sum_p;
        ray.EmissionTimeInterval = static_cast<enzo::Coord>(sum_dt * inv_p);
        ray.ColumnDensity = static_cast<enzo::Real>(sum_c * inv_p);
      }
      ray.SourcePositionDiff = enzo::Real(0.0);
      ray.SuperSourceID = ss_tbl.Valid(ray.SuperSourceID) ? ss_tbl.ParentID[ray.SuperSourceID] : -1;
      ray.store(out_v, dst_off + u);
    }
    touched_slots_.clear();
  }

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

  const std::size_t hcap = next_pow2_at_least(std::max<std::size_t>(64, 2 * n_paused));
  const std::size_t mask = hcap - 1u;
  std::vector<std::int32_t> head_out_idx(hcap, -1);
  std::vector<double> sum_p(hcap, 0.0);
  std::vector<double> sum_dt(hcap, 0.0);
  std::vector<double> sum_col(hcap, 0.0);
  std::vector<std::size_t> touched;
  touched.reserve(n_paused);

  const std::size_t orig_sz = outgoing.size();
  std::size_t write_idx = 0;

  for (std::size_t i = 0; i < orig_sz; ++i) {
    const RemotePhotonPacket &rp = outgoing[i];
    if (rp.pkt.PausedPhoton == 0) {
      if (write_idx != i) {
        outgoing[write_idx] = rp;
      }
      ++write_idx;
      continue;
    }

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
        if (write_idx != i) {
          outgoing[write_idx] = rp;
        }
        ++write_idx;
        break;
      }
      const RemotePhotonPacket &crp = outgoing[static_cast<std::size_t>(cur_out)];
      const PhotonBuffer &cb = crp.pkt.buffer;
      if (crp.ToProcessor == rp.ToProcessor && crp.pkt.ToLevel == rp.pkt.ToLevel &&
          crp.pkt.ToGrid == rp.pkt.ToGrid && cb.SuperSourceID == b.SuperSourceID &&
          cb.level == b.level && cb.ipix == b.ipix && cb.Type == b.Type && cb.Energy == b.Energy) {
        const double w = static_cast<double>(b.Photons);
        sum_p[slot] += w;
        sum_dt[slot] += w * static_cast<double>(b.EmissionTimeInterval);
        sum_col[slot] += w * static_cast<double>(b.ColumnDensity);
        break;
      }
      slot = (slot + 1u) & mask;
    }
  }

  for (std::size_t slot : touched) {
    RemotePhotonPacket &dst = outgoing[static_cast<std::size_t>(head_out_idx[slot])];
    const double sp = sum_p[slot];
    dst.pkt.buffer.Photons = static_cast<enzo::Real>(sp);
    if (sp > 0.0) {
      const double inv_p = 1.0 / sp;
      dst.pkt.buffer.EmissionTimeInterval = static_cast<enzo::Coord>(sum_dt[slot] * inv_p);
      dst.pkt.buffer.ColumnDensity = static_cast<enzo::Real>(sum_col[slot] * inv_p);
    }
  }

  outgoing.resize(write_idx);
  return orig_sz - write_idx;
}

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
  // Ensure `d_active_out_q` can hold `active_out_offset + n_paused` worst-case unique rays
  // with full-capacity layout strides before appending merged outputs.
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

  const std::int32_t max_chunk = std::min<std::int32_t>(n_paused, kMaxGpuMergeChunkRays);
  const std::int32_t hcap = static_cast<std::int32_t>(std::min<std::size_t>(
      kMaxGpuHashSlots, next_pow2_at_least(std::max<std::size_t>(4096, 2u * max_chunk))));
  const std::int32_t ss_cnt = d_ss_view.count;

  PersistentDeviceMergeWorkspace &ws = device_merge_ws();
  ws.Ensure(hcap, static_cast<std::size_t>(std::max(1, ss_cnt)));

  const std::uint8_t *d_mask_ptr = nullptr;
  if (h_ready_sid_mask != nullptr && ss_cnt > 0) {
    ws.CopyH2D(ws.d_ready_mask, h_ready_sid_mask,
               static_cast<std::size_t>(ss_cnt) * sizeof(std::uint8_t));
    d_mask_ptr = ws.d_ready_mask;
    ws.unready_tmp_q.ensure_capacity(static_cast<std::size_t>(n_paused));
    ws.unready_tmp_q.rebind_full_capacity();
  }

  const bool multi_chunk = (n_paused > kMaxGpuMergeChunkRays);
  std::int32_t total_merged = 0;
  std::int32_t total_unready = 0;
  std::int32_t cur_out_off = active_out_offset;
  const PhotonSoAConstView paused_cv = enzo_rt::make_const_view(d_paused_q.d_view);

  for (std::int32_t off = 0; off < n_paused; off += kMaxGpuMergeChunkRays) {
    const std::int32_t chunk_len = std::min<std::int32_t>(kMaxGpuMergeChunkRays, n_paused - off);
    const std::int32_t zero_cnts[2] = {0, total_unready};
    ws.CopyH2D(ws.d_counts, zero_cnts, sizeof(zero_cnts));

    const PhotonSoAView unready_v =
        (d_mask_ptr != nullptr) ? ws.unready_tmp_q.d_view : PhotonSoAView{};
    const std::int32_t unready_cap =
        (d_mask_ptr != nullptr) ? static_cast<std::int32_t>(ws.unready_tmp_q.capacity) : 0;

    LaunchHashAccumulatePausedKernel(
        paused_cv, off, chunk_len, hcap - 1, ws.d_head_ray, ws.d_touched_slots, ws.d_sum_photons,
        ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_counts, d_mask_ptr, ss_cnt, unready_v, unready_cap);

    std::int32_t h_cnts[2] = {0, 0};
    ws.CopyD2H(h_cnts, ws.d_counts, sizeof(h_cnts));
    const std::int32_t n_unique = h_cnts[0];
    total_unready = h_cnts[1];

    if (n_unique > 0) {
      LaunchCompactAndClearMergedKernel(
          paused_cv, d_active_out_q.d_view, cur_out_off, n_unique, ws.d_touched_slots,
          ws.d_head_ray, ws.d_sum_photons, ws.d_sum_w_edti, ws.d_sum_w_col, d_ss_view.ParentID,
          d_ss_view.Valid, ss_cnt, /*advance_parent_sid=*/!multi_chunk);
      cur_out_off += n_unique;
      total_merged += n_unique;
    }
  }

  // When `multi_chunk == true` (>256k simultaneous paused rays), per-chunk passes preserved `sid`
  // so one final dedup pass merges cross-chunk duplicates and advances `sid -> ParentID[sid]`.
  if (multi_chunk && total_merged > 0) {
    if (total_merged <= kMaxGpuMergeChunkRays) {
      const std::int32_t zero_cnts[2] = {0, 0};
      ws.CopyH2D(ws.d_counts, zero_cnts, sizeof(zero_cnts));
      const PhotonSoAConstView act_cv = enzo_rt::make_const_view(d_active_out_q.d_view);
      LaunchHashAccumulatePausedKernel(act_cv, active_out_offset, total_merged, hcap - 1,
                                       ws.d_head_ray, ws.d_touched_slots, ws.d_sum_photons,
                                       ws.d_sum_w_edti, ws.d_sum_w_col, ws.d_counts, nullptr, 0,
                                       PhotonSoAView{}, 0);
      std::int32_t h_cnts2[2] = {0, 0};
      ws.CopyD2H(h_cnts2, ws.d_counts, sizeof(h_cnts2));
      const std::int32_t dedup_u = h_cnts2[0];
      enzo_rt::DevicePhotonQueue dedup_q;
      dedup_q.ensure_capacity(static_cast<std::size_t>(dedup_u));
      dedup_q.rebind_full_capacity();
      LaunchCompactAndClearMergedKernel(act_cv, dedup_q.d_view, 0, dedup_u, ws.d_touched_slots,
                                        ws.d_head_ray, ws.d_sum_photons, ws.d_sum_w_edti,
                                        ws.d_sum_w_col, d_ss_view.ParentID, d_ss_view.Valid, ss_cnt,
                                        /*advance_parent_sid=*/true);
      total_merged = dedup_u;
      cur_out_off = active_out_offset + dedup_u;
      [[maybe_unused]] const std::int32_t n_teams_cp = (dedup_u + 255) / 256;
      PhotonSoAView dst_av = d_active_out_q.d_view;
      PhotonSoAConstView src_dv = enzo_rt::make_const_view(dedup_q.d_view);
      const std::int32_t out_off = active_out_offset;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_cp) thread_limit(256)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
      for (std::int32_t i = 0; i < dedup_u; ++i) {
        enzo_rt::copy_photon_slot(dst_av, static_cast<std::size_t>(out_off + i), src_dv,
                                  static_cast<std::size_t>(i));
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

void ReleasePausedRayMergerDeviceCache() noexcept {
  device_merge_ws().Release();
}

}  // namespace enzo::rt
