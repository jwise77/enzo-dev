/***********************************************************************
/
/  FLAT MORTON/LBVH SUPERSOURCE TREE BUILDER, RAMPED SUB-CELL BIRTH
/  COALESCING, & TWO-TIER DISTRIBUTED CLUSTERING CACHE
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "rt/SuperSourceBuilder.h"
#include "graph/DeviceMorayState.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <ctime>
#include <unordered_map>
#include <utility>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "PhotonPackage.h"
#include "RadiationSource.h"
#include "TopGridData.h"
#include "mpi/EnzoMpi.h"
#include "phys_constants.h"
#include "rt/PausedRayMerger.h"

FLOAT FindCrossSection(int type, Real energy);
void DeleteSourceClusteringTree(SuperSourceEntry *&leaf);

namespace enzo::rt {

namespace {

// Spreads the low 21 bits of `v` into every third bit (positions 0, 3, ..., 60) via branchless
// mask-and-shift interleaving for 63-bit Z-order keys. Host-only pure helper.
inline std::uint64_t expand_bits_21(std::uint32_t v) noexcept {
  std::uint64_t x = static_cast<std::uint64_t>(v) & 0x1fffffull;
  x = (x | (x << 32)) & 0x1f00000000ffffull;
  x = (x | (x << 16)) & 0x1f0000ff0000ffull;
  x = (x | (x << 8)) & 0x100f00f00f00f00full;
  x = (x | (x << 4)) & 0x10c30c30c30c30c3ull;
  x = (x | (x << 2)) & 0x1249249249249249ull;
  return x;
}

// Encodes code-unit `pos` inside [dom_lo, dom_lo + 1/inv_span] into a 63-bit Morton key
// (21 bits/axis, x/y/z interleaved MSB-to-LSB); clamps out-of-range and NaN values to [0, 1].
// Host-only pure helper.
inline std::uint64_t morton3d_u63(const enzo::Coord pos[3], const enzo::Coord dom_lo[3],
                                  const enzo::Coord inv_span[3]) noexcept {
  constexpr double kScale = static_cast<double>((1u << 21) - 1u);
  std::uint32_t c[3] = {0, 0, 0};
  for (int d = 0; d < 3; ++d) {
    double u = static_cast<double>((pos[d] - dom_lo[d]) * inv_span[d]);
    if (!(u >= 0.0)) {
      u = 0.0;
    } else if (u > 1.0) {
      u = 1.0;
    }
    c[d] = static_cast<std::uint32_t>(u * kScale);
  }
  return (expand_bits_21(c[0]) << 2) | (expand_bits_21(c[1]) << 1) | expand_bits_21(c[2]);
}

struct MortonLeafPair {
  std::uint64_t key = 0;
  std::int32_t leaf_idx = 0;
};

// Sorts `arr` in ascending (key, leaf_idx) order for deterministic LBVH construction. Uses
// `std::sort` below 256 leaves to skip histogram overhead and a 4-pass 16-bit stable LSD radix
// sort otherwise (even pass count leaves final sorted output in `arr`). Host-only, serial.
void sort_morton_leaves(std::vector<MortonLeafPair> &arr) {
  const std::size_t n = arr.size();
  if (n <= 1) {
    return;
  }
  if (n < 256) {
    std::sort(arr.begin(), arr.end(), [](const MortonLeafPair &a, const MortonLeafPair &b) {
      if (a.key != b.key) {
        return a.key < b.key;
      }
      return a.leaf_idx < b.leaf_idx;
    });
    return;
  }

  // 4-pass 16-bit stable LSD radix sort over 64-bit Morton keys (< 0.25 ms on 10^5 leaves).
  std::vector<MortonLeafPair> tmp(n);
  MortonLeafPair *src = arr.data();
  MortonLeafPair *dst = tmp.data();
  std::vector<std::uint32_t> counts(65536u);

  for (int pass = 0; pass < 4; ++pass) {
    const unsigned shift = static_cast<unsigned>(pass * 16);
    std::fill(counts.begin(), counts.end(), 0u);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t bucket = static_cast<std::size_t>((src[i].key >> shift) & 0xFFFFull);
      counts[bucket] += 1u;
    }
    std::uint32_t running = 0u;
    for (std::size_t b = 0; b < 65536u; ++b) {
      const std::uint32_t c = counts[b];
      counts[b] = running;
      running += c;
    }
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t bucket = static_cast<std::size_t>((src[i].key >> shift) & 0xFFFFull);
      dst[counts[bucket]++] = src[i];
    }
    std::swap(src, dst);
  }
}

// Karras (2012) binary radix-tree split finder on Morton-sorted [first, last]. Returns the
// largest index sharing a longer leading prefix with `sorted[first].key` than the full
// range prefix; falls back to the midpoint when all keys in the range match. Host-only.
inline int choose_morton_split(const MortonLeafPair *sorted, int first, int last) noexcept {
  const std::uint64_t k_first = sorted[first].key;
  const std::uint64_t k_last = sorted[last].key;
  if (k_first == k_last) {
    return (first + last) >> 1;
  }
  const int common_prefix = __builtin_clzll(k_first ^ k_last);
  int split = first;
  int step = last - first;
  do {
    step = (step + 1) >> 1;
    const int new_split = split + step;
    if (new_split < last) {
      const std::uint64_t k_mid = sorted[new_split].key;
      const int split_prefix = (k_first == k_mid) ? 64 : __builtin_clzll(k_first ^ k_mid);
      if (split_prefix > common_prefix) {
        split = new_split;
      }
    }
  } while (step > 1);
  return split;
}

// Returns squared Euclidean distance (code length^2) from `center` to the farthest corner of
// axis-aligned box [lo, hi], providing a conservative upper bound for branch-and-bound pruning.
// Host-only pure helper.
inline double max_corner_dist_sq(const double lo[3], const double hi[3],
                                 const double center[3]) noexcept {
  double d2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    const double a = std::fabs(center[d] - lo[d]);
    const double b = std::fabs(hi[d] - center[d]);
    const double m = (a > b) ? a : b;
    d2 += m * m;
  }
  return d2;
}

struct SubCellCellKey {
  int level = -1;
  int grid_id = -1;
  std::int64_t ix = 0;
  std::int64_t iy = 0;
  std::int64_t iz = 0;

  bool operator==(const SubCellCellKey &o) const noexcept {
    return level == o.level && grid_id == o.grid_id && ix == o.ix && iy == o.iy && iz == o.iz;
  }
};

struct SubCellCellKeyHash {
  // Combines (level, grid_id, ix, iy, iz) from an FNV-1a basis with golden-ratio mixing for
  // host-cell bucket lookup inside CoalesceSubCellSources. Host-only pure helper.
  std::size_t operator()(const SubCellCellKey &k) const noexcept {
    std::uint64_t h = 0xcbf29ce484222325ull;
    auto mix = [&](std::uint64_t v) { h ^= v + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2); };
    mix(static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.level)));
    mix(static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.grid_id)));
    mix(static_cast<std::uint64_t>(k.ix));
    mix(static_cast<std::uint64_t>(k.iy));
    mix(static_cast<std::uint64_t>(k.iz));
    return static_cast<std::size_t>(h);
  }
};

}  // namespace

// Returns the dimensionless instantaneous luminosity ramp factor in [0, 1] shared by
// CoalesceSubCellSources and Shine(). All time arguments (`photon_time`, `dt_photon`,
// `creation_time`, `ramp_time`) are in code time units; `episodic_type_code` selects periodic
// exponential pulsing of width `ramp_time / 4`, while other ramped sources use normalized
// exponential turn-on over `creation_time + ramp_time`. Host-only pure helper.
double ComputeSourceRampPercent(int src_type, int episodic_type_code, enzo::Coord photon_time,
                                enzo::Real dt_photon, enzo::Real creation_time,
                                enzo::Real ramp_time) noexcept {
  double ramp_pct = 1.0;
  if (src_type == episodic_type_code && ramp_time > enzo::Real(0.0)) {
    const double sigma_inv = 4.0;
    const double t =
        static_cast<double>(photon_time) - static_cast<double>(creation_time) + dt_photon;
    const double rt = static_cast<double>(ramp_time);
    const double frac = 2.0 * std::fabs(t - std::round(t / rt) * rt) / rt;
    ramp_pct = std::exp((frac - 1.0) * sigma_inv);
  } else if (ramp_time > enzo::Real(0.0) &&
             photon_time < static_cast<enzo::Coord>(creation_time + ramp_time)) {
    const double t =
        static_cast<double>(photon_time) - static_cast<double>(creation_time) + dt_photon;
    const double denom = static_cast<double>(ramp_time) + static_cast<double>(dt_photon);
    const double frac = (denom > 0.0) ? (t / denom) : 1.0;
    ramp_pct = (std::exp(frac) - 1.0) / (std::exp(1.0) - 1.0);
    ramp_pct = std::clamp(ramp_pct, 0.0, 1.0);
  }
  return ramp_pct;
}

// Normalizes a legacy `RadiationSourceEntry` into a `RawEmitterInput` with consistent ramping
// on `eff_luminosity` (photons/s) and `lw_luminosity` (Lyman-Werner photons/s). Resolves
// `host_dx` (code length) from active cells of `host_grid` (fallback `TopGridDx[0]`) and copies
// up to `kMaxInlineEmitterBins` energies (eV) and normalized SED weights inline. Host-only.
RawEmitterInput BuildRawEmitterFromRadiationSource(RadiationSourceEntry *rs, grid *host_grid,
                                                   enzo::Coord photon_time, enzo::Real dt_photon,
                                                   int owner_rank) {
  RawEmitterInput ri{};
  if (rs == nullptr) {
    return ri;
  }
  constexpr int kLymanWernerBin = 3;
  // Copy position and beam orientation, then apply instantaneous luminosity ramp factor.
  for (int d = 0; d < 3; ++d) {
    ri.pos[d] = rs->Position[d];
    if (rs->Orientation != nullptr) {
      ri.orientation[d] = rs->Orientation[d];
    }
  }
  const enzo::Real eff_dt = (dt_photon > enzo::Real(0)) ? dt_photon : enzo::Real(0);
  const double ramp = ComputeSourceRampPercent(rs->Type, Episodic, photon_time, eff_dt,
                                               rs->CreationTime, rs->RampTime);
  ri.base_luminosity = rs->Luminosity;
  ri.eff_luminosity = ramp * static_cast<double>(rs->Luminosity);

  // Locate Lyman-Werner band [11.2, 13.6) eV; fall back to bin 3 or ramped `LWLuminosity`.
  int lw_bin = -1;
  for (int ebin = 0; ebin < rs->EnergyBins; ++ebin) {
    if (rs->Energy[ebin] >= enzo::Real(11.2) && rs->Energy[ebin] < enzo::Real(13.6)) {
      lw_bin = ebin;
      break;
    }
  }
  if (lw_bin >= 0) {
    ri.lw_luminosity = static_cast<enzo::Real>(ri.eff_luminosity) * rs->SED[lw_bin];
  } else if (rs->EnergyBins > kLymanWernerBin) {
    ri.lw_luminosity = static_cast<enzo::Real>(ri.eff_luminosity) * rs->SED[kLymanWernerBin];
  } else {
    ri.lw_luminosity = static_cast<enzo::Real>(ramp) * rs->LWLuminosity;
  }

  // Derive host cell spacing from active zones (no ghost cells) and pack inline SED bins.
  ri.host_dx = (TopGridDx[0] > enzo::Real(0)) ? TopGridDx[0] : enzo::Real(1);
  ri.host_level = rs->GridLevel;
  ri.host_grid_id = rs->GridID;
  if (host_grid != nullptr) {
    int r = 3;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT le[MAX_DIMENSION] = {};
    FLOAT re[MAX_DIMENSION] = {};
    host_grid->ReturnGridInfo(&r, dims, le, re);
    const int nact = std::max(1, dims[0] - 2 * NumberOfGhostZones);
    ri.host_dx = static_cast<enzo::Real>((re[0] - le[0]) / static_cast<FLOAT>(nact));
    ri.host_flat_id = host_grid->GetRTGridFlatID();
  }
  ri.owner_rank = owner_rank;
  ri.src_type = rs->Type;
  ri.energy_bins = rs->EnergyBins;
  const int inline_n = std::clamp(rs->EnergyBins, 0, kMaxInlineEmitterBins);
  for (int b = 0; b < inline_n; ++b) {
    ri.energy[static_cast<std::size_t>(b)] = rs->Energy[b];
    ri.sed[static_cast<std::size_t>(b)] = rs->SED[b];
  }
  ri.raw_rs = rs;
  return ri;
}

// Coalesces co-located sub-cell radiation emitters before ray emission and SuperSourceTable
// construction so crowded star-forming cells emit from fewer equivalent point sources without
// changing total photon output or spectrum.
//
// Matching criteria & weighting: two sources merge only when they share `owner_rank`,
// `host_flat_id`, integer host cell index `floor(pos / host_dx)`, inline `energy_bins`
// (<= kMaxInlineEmitterBins = 16), and beaming flag (`src_type == beamed_type_code`), with beam
// axes aligned to `1 - cos(theta) <= 1e-4`, bin energies (eV) matching within rel tol `1e-6`,
// and Euclidean distance `<= 0.5 * host_dx` from the group's running centroid. Merged positions
// and normalized SED weights use ramped `eff_luminosity` (photons/s), with an unweighted
// geometric-mean position fallback when `sum_w == 0`; `lw_luminosity` adds linearly
// and `host_dx` takes the minimum.
//
// Algorithm steps:
//   Step 1: Fast pass-through when coalescing is disabled or at most one source exists.
//   Step 2: Allocate per-cell hash buckets; pass unplaced, non-positive-dx, or >16-bin emitters
//           through unmerged.
//   Step 3: Scan candidates in the source's `(level, grid_id, ix, iy, iz)` bucket and check
//           ownership, beaming alignment, bin-energy agreement, and `0.5 * host_dx` radius.
//   Step 4: Seed a new `AccumGroup` or merge into the matched group, updating centroid,
//           minimum `host_dx`, additive `lw_luminosity`, and renormalized inline SED.
//   Step 5: Copy finalized `CoalescedEmitter` records into `out_emitters`.
//
// Residency & conservation: host-only, single-threaded, deterministic in input order. Never
// merges across distinct `owner_rank` or `host_flat_id`; conserves per-bin photon luminosity
// (`sum L_eff * SED_b`), total `lw_luminosity`, and `merged_member_count` up to FP rounding.
void CoalesceSubCellSources(const std::vector<RawEmitterInput> &raw_sources, int beamed_type_code,
                            bool enable_subcell_coalescing,
                            std::vector<CoalescedEmitter> &out_emitters) {
  out_emitters.clear();
  if (raw_sources.empty()) {
    return;
  }
  out_emitters.reserve(raw_sources.size());

  // Packs a single RawEmitterInput into an unmerged CoalescedEmitter, clamping inline bins.
  auto make_single_emitter = [](const RawEmitterInput &src) -> CoalescedEmitter {
    CoalescedEmitter em{};
    for (int d = 0; d < 3; ++d) {
      em.pos[d] = src.pos[d];
      em.orientation[d] = src.orientation[d];
    }
    em.eff_luminosity = src.eff_luminosity;
    em.lw_luminosity = src.lw_luminosity;
    em.host_dx = src.host_dx;
    em.host_level = static_cast<std::int32_t>(src.host_level);
    em.host_grid_id = static_cast<std::int32_t>(src.host_grid_id);
    em.host_flat_id = static_cast<std::int32_t>(src.host_flat_id);
    em.owner_rank = static_cast<std::int32_t>(src.owner_rank);
    em.src_type = static_cast<std::int32_t>(src.src_type);
    const int nb = std::clamp(src.energy_bins, 0, kMaxInlineEmitterBins);
    em.energy_bins = static_cast<std::int32_t>(nb);
    em.super_source_id = -1;
    em.merged_member_count = 1;
    for (int b = 0; b < nb; ++b) {
      em.energy[static_cast<std::size_t>(b)] = src.energy[static_cast<std::size_t>(b)];
      em.sed[static_cast<std::size_t>(b)] = src.sed[static_cast<std::size_t>(b)];
    }
    return em;
  };

  // Step 1: Bypass hashing when coalescing is disabled or only one source is present.
  if (!enable_subcell_coalescing || raw_sources.size() == 1) {
    for (const RawEmitterInput &src : raw_sources) {
      out_emitters.push_back(make_single_emitter(src));
    }
    return;
  }

  // Step 2: Running luminosity-weighted accumulators keyed by host integer cell index.
  struct AccumGroup {
    CoalescedEmitter em;
    double sum_w = 0.0;
    double sum_wx[3] = {0.0, 0.0, 0.0};
    double sum_geom_x[3] = {0.0, 0.0, 0.0};
    std::array<double, kMaxInlineEmitterBins> bin_lum{};
  };

  std::vector<AccumGroup> groups;
  groups.reserve(raw_sources.size());
  std::unordered_map<SubCellCellKey, std::vector<int>, SubCellCellKeyHash> cell_to_groups;
  cell_to_groups.reserve(raw_sources.size());

  for (const RawEmitterInput &src : raw_sources) {
    // Emit invalid, unplaced, or >kMaxInlineEmitterBins sources as standalone groups.
    const double dx = static_cast<double>(src.host_dx);
    if (!(dx > 0.0) || src.host_level < 0 || src.host_grid_id < 0 ||
        src.energy_bins > kMaxInlineEmitterBins) {
      AccumGroup g{};
      g.em = make_single_emitter(src);
      g.sum_w = src.eff_luminosity;
      for (int d = 0; d < 3; ++d) {
        g.sum_wx[d] = src.eff_luminosity * static_cast<double>(src.pos[d]);
        g.sum_geom_x[d] = static_cast<double>(src.pos[d]);
      }
      for (int b = 0; b < g.em.energy_bins; ++b) {
        g.bin_lum[static_cast<std::size_t>(b)] =
            src.eff_luminosity * static_cast<double>(src.sed[static_cast<std::size_t>(b)]);
      }
      groups.push_back(g);
      continue;
    }

    // Step 3: Bucket by integer host cell coordinates and scan compatible candidate groups.
    const double inv_dx = 1.0 / dx;
    SubCellCellKey ckey{};
    ckey.level = src.host_level;
    ckey.grid_id = src.host_grid_id;
    ckey.ix = static_cast<std::int64_t>(std::floor(static_cast<double>(src.pos[0]) * inv_dx));
    ckey.iy = static_cast<std::int64_t>(std::floor(static_cast<double>(src.pos[1]) * inv_dx));
    ckey.iz = static_cast<std::int64_t>(std::floor(static_cast<double>(src.pos[2]) * inv_dx));

    auto &cand_list = cell_to_groups[ckey];
    const bool src_beamed = (src.src_type == beamed_type_code);
    const int nb = std::clamp(src.energy_bins, 0, kMaxInlineEmitterBins);
    const double max_dist2 = (0.5 * dx) * (0.5 * dx);

    int matched_gi = -1;
    for (int gi : cand_list) {
      const AccumGroup &cg = groups[static_cast<std::size_t>(gi)];
      if (cg.em.owner_rank != src.owner_rank || cg.em.host_flat_id != src.host_flat_id ||
          cg.em.energy_bins != nb) {
        continue;
      }
      const bool cg_beamed = (cg.em.src_type == beamed_type_code);
      if (src_beamed != cg_beamed) {
        continue;
      }
      // Require beamed axes to agree within 1 - cos(theta) <= 1e-4 (~0.81 deg).
      if (src_beamed) {
        const double ax = static_cast<double>(src.orientation[0]);
        const double ay = static_cast<double>(src.orientation[1]);
        const double az = static_cast<double>(src.orientation[2]);
        const double bx = static_cast<double>(cg.em.orientation[0]);
        const double by = static_cast<double>(cg.em.orientation[1]);
        const double bz = static_cast<double>(cg.em.orientation[2]);
        const double na = std::sqrt(ax * ax + ay * ay + az * az);
        const double nb_len = std::sqrt(bx * bx + by * by + bz * bz);
        if (!(na > 0.0 && nb_len > 0.0)) {
          continue;
        }
        const double cos_ang = (ax * bx + ay * by + az * bz) / (na * nb_len);
        if (1.0 - cos_ang > 1.0e-4) {
          continue;
        }
      }
      // Require matching bin energy grid (rel tol 1e-6) and centroid distance <= 0.5 * dx.
      bool bins_match = true;
      for (int b = 0; b < nb; ++b) {
        const double ea = static_cast<double>(src.energy[static_cast<std::size_t>(b)]);
        const double eb = static_cast<double>(cg.em.energy[static_cast<std::size_t>(b)]);
        if (std::fabs(ea - eb) > 1.0e-6 * std::max({ea, eb, 1.0e-30})) {
          bins_match = false;
          break;
        }
      }
      if (!bins_match) {
        continue;
      }

      double d2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double diff = static_cast<double>(src.pos[d]) - static_cast<double>(cg.em.pos[d]);
        d2 += diff * diff;
      }
      if (d2 <= max_dist2) {
        matched_gi = gi;
        break;
      }
    }

    // Step 4: Create a new cell-bucket group or accumulate into the matched group.
    if (matched_gi < 0) {
      const int new_gi = static_cast<int>(groups.size());
      AccumGroup g{};
      g.em = make_single_emitter(src);
      g.sum_w = src.eff_luminosity;
      for (int d = 0; d < 3; ++d) {
        g.sum_wx[d] = src.eff_luminosity * static_cast<double>(src.pos[d]);
        g.sum_geom_x[d] = static_cast<double>(src.pos[d]);
      }
      for (int b = 0; b < nb; ++b) {
        g.bin_lum[static_cast<std::size_t>(b)] =
            src.eff_luminosity * static_cast<double>(src.sed[static_cast<std::size_t>(b)]);
      }
      groups.push_back(g);
      cand_list.push_back(new_gi);
    } else {
      // Update luminosity-weighted centroid (geometric-mean fallback if sum_w == 0) and min dx.
      AccumGroup &g = groups[static_cast<std::size_t>(matched_gi)];
      g.sum_w += src.eff_luminosity;
      g.em.eff_luminosity = g.sum_w;
      g.em.lw_luminosity += src.lw_luminosity;
      g.em.host_dx = std::min(g.em.host_dx, src.host_dx);
      g.em.merged_member_count += 1;
      for (int d = 0; d < 3; ++d) {
        g.sum_wx[d] += src.eff_luminosity * static_cast<double>(src.pos[d]);
        g.sum_geom_x[d] += static_cast<double>(src.pos[d]);
        if (g.sum_w > 0.0) {
          g.em.pos[d] = static_cast<enzo::Coord>(g.sum_wx[d] / g.sum_w);
        } else {
          g.em.pos[d] = static_cast<enzo::Coord>(g.sum_geom_x[d] /
                                                 static_cast<double>(g.em.merged_member_count));
        }
      }
      // Renormalize inline SED so sum(SED_b) = 1 and eff_luminosity tracks sum(bin_lum).
      double tot_bin_lum = 0.0;
      for (int b = 0; b < nb; ++b) {
        g.bin_lum[static_cast<std::size_t>(b)] +=
            src.eff_luminosity * static_cast<double>(src.sed[static_cast<std::size_t>(b)]);
        tot_bin_lum += g.bin_lum[static_cast<std::size_t>(b)];
      }
      if (tot_bin_lum > 0.0) {
        g.em.eff_luminosity = tot_bin_lum;
        const double inv_tot = 1.0 / tot_bin_lum;
        for (int b = 0; b < nb; ++b) {
          g.em.sed[static_cast<std::size_t>(b)] =
              static_cast<enzo::Real>(g.bin_lum[static_cast<std::size_t>(b)] * inv_tot);
        }
      }
    }
  }

  // Step 5: Emit finalized coalesced emitters in deterministic group-creation order.
  for (const AccumGroup &g : groups) {
    out_emitters.push_back(g.em);
  }
}

// Builds a flat, topologically ordered (`0 <= ParentID[sid] < sid`) LBVH `SuperSourceTable` and
// optional contiguous `SuperSourceEntry` arena from `leaves` (code coordinates inside
// `[domain_left, domain_right]`), writing each leaf's finest surviving `SuperSourceID` into
// `out_leaf_super_source_id`. Replaces per-node heap trees with contiguous SoA storage.
//
// Geometry & merge floor: leaf positions are sorted on a 63-bit Morton curve and split with
// Karras binary radix partitions. Each node tracks its luminosity-weighted center of light
// (geometric mean fallback when `sum_w == 0`), AABB, minimum `host_dx`, summed `lw_luminosity`,
// rank-locality flag, and exact `R_clust = max ||x_i - center||_2`. Effective merge radius is
// `eff_r_merge = max(alpha * R_clust, 1.5 * min_dx)` when `enable_cell_floor` is true
// (`alpha = merge_radius_factor`, default 3.0), enforcing `eff_r_merge[child] <= 0.9 * parent`.
// Stored `ClusteringRadius` equals `eff_r_merge / alpha`.
//
// Algorithm steps:
//   Step 1: Compute domain inverse spans and 63-bit Morton-sort leaves.
//   Step 2: Build raw internal binary tree iteratively in index order (`parent < child`).
//   Step 3: Bottom-up reduction of bounds, center of light, locality, and branch-and-bound
//           `R_clust`.
//   Step 4: Top-down cell-scale floor collapse and nested-sphere monotonicity clamping.
//   Step 5: Compact surviving nodes, link intrusive `(FirstChild, NextSibling)` lists, and map
//           leaves to surviving `SuperSourceID`s.
//   Step 6: Optionally populate a contiguous `SuperSourceEntry` arena (folding degree > 2
//           collapsed parents into binary LW helper nodes with `LeafID = INT_UNDEFINED`).
//
// Residency & conservation: host-only, single-threaded, deterministic for a given input order.
// Conserves total `lw_luminosity` in both `out_table` and collapsed binary `out_entry_arena` so
// `CalculateLWFromTree` visits every leaf despite `MAX_LEAF == 2`.
void BuildFlatSuperSourceTable(const SuperSourceLeafInput *leaves, int num_leaves,
                               const enzo::Coord domain_left[3], const enzo::Coord domain_right[3],
                               enzo::Real merge_radius_factor, bool enable_cell_floor, int my_rank,
                               enzo_rt::SuperSourceTable &out_table,
                               std::vector<std::int32_t> &out_leaf_super_source_id,
                               std::vector<SuperSourceEntry> *out_entry_arena) {
  out_table.Clear();
  out_leaf_super_source_id.assign(static_cast<std::size_t>(std::max(0, num_leaves)), -1);
  if (out_entry_arena != nullptr) {
    out_entry_arena->clear();
  }
  if (leaves == nullptr || num_leaves <= 1) {
    return;
  }

  enzo::Coord dom_lo[3] = {};
  enzo::Coord inv_span[3] = {};
  for (int d = 0; d < 3; ++d) {
    dom_lo[d] = (domain_left != nullptr) ? domain_left[d] : static_cast<enzo::Coord>(0);
    const enzo::Coord hi =
        (domain_right != nullptr) ? domain_right[d] : static_cast<enzo::Coord>(1);
    const enzo::Coord sp = hi - dom_lo[d];
    inv_span[d] = (sp > static_cast<enzo::Coord>(0)) ? (static_cast<enzo::Coord>(1) / sp)
                                                     : static_cast<enzo::Coord>(1);
  }

  // Step 1: Compute 63-bit Morton codes and radix-sort leaves in O(N).
  std::vector<MortonLeafPair> sorted(static_cast<std::size_t>(num_leaves));
  for (int i = 0; i < num_leaves; ++i) {
    sorted[static_cast<std::size_t>(i)].key = morton3d_u63(leaves[i].pos, dom_lo, inv_span);
    sorted[static_cast<std::size_t>(i)].leaf_idx = static_cast<std::int32_t>(i);
  }
  sort_morton_leaves(sorted);

  // Step 2: Build raw topological binary internal tree (`0 <= parent < node < num_leaves - 1`)
  // without recursion via explicit range queue/stack.
  struct RawNode {
    std::int32_t parent = -1;
    std::int32_t child[2] = {-1, -1};  // >= 0: raw internal node; < 0: -1 - sorted_pos (leaf)
    std::int32_t first = 0;
    std::int32_t last = 0;
    double center[3] = {0.0, 0.0, 0.0};
    double bbox_lo[3] = {0.0, 0.0, 0.0};
    double bbox_hi[3] = {0.0, 0.0, 0.0};
    double sum_w = 0.0;
    double sum_geom[3] = {0.0, 0.0, 0.0};
    double raw_cr = 0.0;
    double eff_r_merge = 0.0;
    double min_dx = 1.0e30;
    enzo::Real lw_lum = static_cast<enzo::Real>(0);
    std::uint8_t all_rank_local = 1;
  };

  std::vector<RawNode> raw_nodes;
  raw_nodes.reserve(static_cast<std::size_t>(num_leaves - 1));
  {
    RawNode root{};
    root.parent = -1;
    root.first = 0;
    root.last = num_leaves - 1;
    raw_nodes.push_back(root);

    // Process nodes in index order u = 0, 1, ... -> guarantees strict `parent < child`!
    for (std::size_t u = 0; u < raw_nodes.size(); ++u) {
      const int first = raw_nodes[u].first;
      const int last = raw_nodes[u].last;
      const int split = choose_morton_split(sorted.data(), first, last);

      // Left range [first, split]
      if (first == split) {
        raw_nodes[u].child[0] = -1 - first;
      } else {
        RawNode lc{};
        lc.parent = static_cast<std::int32_t>(u);
        lc.first = first;
        lc.last = split;
        raw_nodes[u].child[0] = static_cast<std::int32_t>(raw_nodes.size());
        raw_nodes.push_back(lc);
      }

      // Right range [split + 1, last]
      if (split + 1 == last) {
        raw_nodes[u].child[1] = -1 - (split + 1);
      } else {
        RawNode rc{};
        rc.parent = static_cast<std::int32_t>(u);
        rc.first = split + 1;
        rc.last = last;
        raw_nodes[u].child[1] = static_cast<std::int32_t>(raw_nodes.size());
        raw_nodes.push_back(rc);
      }
    }
  }

  const int n_raw = static_cast<int>(raw_nodes.size());
  const double alpha =
      (merge_radius_factor > enzo::Real(0)) ? static_cast<double>(merge_radius_factor) : 3.0;

  // Step 3: Bottom-up center-of-light, bounding box, min_dx, rank-locality, and exact
  // branch-and-bound maximum separation R_clust = max_{i in subtree} ||x_i - center_u||_2.
  std::vector<std::int32_t> bnb_stack;
  bnb_stack.reserve(128);

  for (int u = n_raw - 1; u >= 0; --u) {
    RawNode &nd = raw_nodes[static_cast<std::size_t>(u)];
    for (int d = 0; d < 3; ++d) {
      nd.bbox_lo[d] = 1.0e300;
      nd.bbox_hi[d] = -1.0e300;
    }
    double sum_wx[3] = {0.0, 0.0, 0.0};
    // Accumulate luminosity, minimum host_dx, locality bit, and AABB from both raw children.
    for (int c = 0; c < 2; ++c) {
      const std::int32_t cid = nd.child[c];
      if (cid < 0) {
        const int sp = -1 - cid;
        const SuperSourceLeafInput &lf = leaves[sorted[static_cast<std::size_t>(sp)].leaf_idx];
        const double w = (lf.eff_luminosity > 0.0) ? lf.eff_luminosity : 0.0;
        nd.sum_w += w;
        nd.lw_lum += lf.lw_luminosity;
        const double hdx = (lf.host_dx > enzo::Real(0)) ? static_cast<double>(lf.host_dx) : 1.0;
        nd.min_dx = std::min(nd.min_dx, hdx);
        if (lf.owner_rank != my_rank || lf.is_replicated != 0) {
          nd.all_rank_local = 0;
        }
        for (int d = 0; d < 3; ++d) {
          const double px = static_cast<double>(lf.pos[d]);
          sum_wx[d] += w * px;
          nd.sum_geom[d] += px;
          nd.bbox_lo[d] = std::min(nd.bbox_lo[d], px);
          nd.bbox_hi[d] = std::max(nd.bbox_hi[d], px);
        }
      } else {
        // Merge pre-reduced internal child statistics and grow the enclosing AABB.
        const RawNode &ch = raw_nodes[static_cast<std::size_t>(cid)];
        nd.sum_w += ch.sum_w;
        nd.lw_lum += ch.lw_lum;
        nd.min_dx = std::min(nd.min_dx, ch.min_dx);
        if (ch.all_rank_local == 0) {
          nd.all_rank_local = 0;
        }
        for (int d = 0; d < 3; ++d) {
          sum_wx[d] += ch.sum_w * ch.center[d];
          nd.sum_geom[d] += ch.sum_geom[d];
          nd.bbox_lo[d] = std::min(nd.bbox_lo[d], ch.bbox_lo[d]);
          nd.bbox_hi[d] = std::max(nd.bbox_hi[d], ch.bbox_hi[d]);
        }
      }
    }

    // Compute center of light (geometric mean fallback if sum_w == 0) and exact subtree radius.
    const double leaf_cnt = static_cast<double>(nd.last - nd.first + 1);
    for (int d = 0; d < 3; ++d) {
      nd.center[d] = (nd.sum_w > 0.0) ? (sum_wx[d] / nd.sum_w) : (nd.sum_geom[d] / leaf_cnt);
    }

    double max_r2 = 0.0;
    if (nd.last - nd.first <= 64) {
      for (int sp = nd.first; sp <= nd.last; ++sp) {
        const SuperSourceLeafInput &lf = leaves[sorted[static_cast<std::size_t>(sp)].leaf_idx];
        double r2 = 0.0;
        for (int d = 0; d < 3; ++d) {
          const double dx = static_cast<double>(lf.pos[d]) - nd.center[d];
          r2 += dx * dx;
        }
        if (r2 > max_r2) {
          max_r2 = r2;
        }
      }
    } else {
      // Exact branch-and-bound farthest-point search using child AABBs (O(1) average per node).
      // Seed `max_r2` with the two extreme leaves in `[first, last]` first for tight pruning.
      for (int sp : {nd.first, (nd.first + nd.last) >> 1, nd.last}) {
        const SuperSourceLeafInput &lf = leaves[sorted[static_cast<std::size_t>(sp)].leaf_idx];
        double r2 = 0.0;
        for (int d = 0; d < 3; ++d) {
          const double dx = static_cast<double>(lf.pos[d]) - nd.center[d];
          r2 += dx * dx;
        }
        max_r2 = std::max(max_r2, r2);
      }
      bnb_stack.clear();
      bnb_stack.push_back(u);
      while (!bnb_stack.empty()) {
        const std::int32_t v = bnb_stack.back();
        bnb_stack.pop_back();
        const RawNode &vn = raw_nodes[static_cast<std::size_t>(v)];
        if (max_corner_dist_sq(vn.bbox_lo, vn.bbox_hi, nd.center) <= max_r2) {
          continue;
        }
        if (vn.last - vn.first <= 32) {
          // Small subtree leaf-range scan avoids pushing further stack frames.
          for (int sp = vn.first; sp <= vn.last; ++sp) {
            const SuperSourceLeafInput &lf = leaves[sorted[static_cast<std::size_t>(sp)].leaf_idx];
            double r2 = 0.0;
            for (int d = 0; d < 3; ++d) {
              const double dx = static_cast<double>(lf.pos[d]) - nd.center[d];
              r2 += dx * dx;
            }
            if (r2 > max_r2) {
              max_r2 = r2;
            }
          }
        } else {
          // Descend both children: test leaf children immediately and defer internal nodes.
          for (int c = 0; c < 2; ++c) {
            const std::int32_t cid = vn.child[c];
            if (cid < 0) {
              const int sp = -1 - cid;
              const SuperSourceLeafInput &lf =
                  leaves[sorted[static_cast<std::size_t>(sp)].leaf_idx];
              double r2 = 0.0;
              for (int d = 0; d < 3; ++d) {
                const double dx = static_cast<double>(lf.pos[d]) - nd.center[d];
                r2 += dx * dx;
              }
              if (r2 > max_r2) {
                max_r2 = r2;
              }
            } else {
              bnb_stack.push_back(cid);
            }
          }
        }
      }
    }

    // Enforce optional cell-scale merge-sphere floor `1.5 * min_dx` over `alpha * R_clust`.
    nd.raw_cr = std::sqrt(max_r2);
    const double r_raw_merge = alpha * nd.raw_cr;
    const double r_floor = enable_cell_floor ? (1.5 * nd.min_dx) : 0.0;
    nd.eff_r_merge = std::max(r_raw_merge, r_floor);
  }

  // Step 4: Top-down sub-cell floor collapse and nested-sphere monotonicity
  // (`r_merge[child] <= 0.9 * r_merge[parent]`).
  std::vector<std::int32_t> active_rep(static_cast<std::size_t>(n_raw));
  for (int u = 0; u < n_raw; ++u) {
    active_rep[static_cast<std::size_t>(u)] = u;
  }

  for (int u = 1; u < n_raw; ++u) {
    RawNode &nd = raw_nodes[static_cast<std::size_t>(u)];
    const std::int32_t rep_p = active_rep[static_cast<std::size_t>(nd.parent)];
    const RawNode &pn = raw_nodes[static_cast<std::size_t>(rep_p)];
    if (enable_cell_floor) {
      const double parent_floor = 1.5 * pn.min_dx;
      const double child_floor = 1.5 * nd.min_dx;
      // Collapse sub-resolution child splits AND near-degenerate caterpillar chains
      // (whose merge radius is already >= 0.78x their parent's) directly into their
      // enclosing parent so rays never pay 10+ artificial 0.9^k global merge barriers
      // at virtually identical radii!
      if (alpha * pn.raw_cr <= parent_floor * 1.05 ||
          (alpha * nd.raw_cr <= child_floor && nd.eff_r_merge >= 0.92 * pn.eff_r_merge) ||
          nd.eff_r_merge >= 0.78 * pn.eff_r_merge) {
        active_rep[static_cast<std::size_t>(u)] = rep_p;
        continue;
      }
    }
    if (nd.eff_r_merge >= pn.eff_r_merge) {
      nd.eff_r_merge = 0.9 * pn.eff_r_merge;
    }
  }

  // Step 5: Compact surviving internal nodes into contiguous IDs `0 .. n_keep - 1`
  // (topological order).
  std::vector<std::int32_t> raw_to_final(static_cast<std::size_t>(n_raw), -1);
  std::int32_t n_keep = 0;
  for (int u = 0; u < n_raw; ++u) {
    if (active_rep[static_cast<std::size_t>(u)] == u) {
      raw_to_final[static_cast<std::size_t>(u)] = n_keep++;
    }
  }

  const std::size_t nk = static_cast<std::size_t>(n_keep);
  out_table.PosX.resize(nk);
  out_table.PosY.resize(nk);
  out_table.PosZ.resize(nk);
  out_table.ClusteringRadius.resize(nk);
  out_table.ParentID.assign(nk, -1);
  out_table.FirstChild.assign(nk, -1);
  out_table.NextSibling.assign(nk, -1);
  out_table.LWLuminosity.resize(nk);
  out_table.ValidFlag.assign(nk, 1);
  out_table.IsRankLocal.resize(nk);
  out_table.LeafPtr.assign(nk, nullptr);

  for (int u = 0; u < n_raw; ++u) {
    const std::int32_t fid = raw_to_final[static_cast<std::size_t>(u)];
    if (fid < 0) {
      continue;
    }
    const RawNode &nd = raw_nodes[static_cast<std::size_t>(u)];
    const std::size_t fsz = static_cast<std::size_t>(fid);
    out_table.PosX[fsz] = static_cast<enzo::Coord>(nd.center[0]);
    out_table.PosY[fsz] = static_cast<enzo::Coord>(nd.center[1]);
    out_table.PosZ[fsz] = static_cast<enzo::Coord>(nd.center[2]);
    out_table.ClusteringRadius[fsz] = static_cast<enzo::Real>(nd.eff_r_merge / alpha);
    out_table.LWLuminosity[fsz] = nd.lw_lum;
    out_table.IsRankLocal[fsz] = nd.all_rank_local;
    if (nd.parent >= 0) {
      const std::int32_t rep_p = active_rep[static_cast<std::size_t>(nd.parent)];
      out_table.ParentID[fsz] = raw_to_final[static_cast<std::size_t>(rep_p)];
    }
  }

  // Link all direct surviving children via an intrusive `(FirstChild, NextSibling)` list in
  // deterministic ascending ID order so collapsed parents with degree >= 3 never drop children!
  std::vector<std::int32_t> last_child(nk, -1);
  for (std::size_t fsz = 1; fsz < nk; ++fsz) {
    const std::int32_t pid = out_table.ParentID[fsz];
    if (pid >= 0 && static_cast<std::size_t>(pid) < nk) {
      const std::size_t up = static_cast<std::size_t>(pid);
      const auto cid = static_cast<std::int32_t>(fsz);
      if (last_child[up] < 0) {
        out_table.FirstChild[up] = cid;
      } else {
        out_table.NextSibling[static_cast<std::size_t>(last_child[up])] = cid;
      }
      last_child[up] = cid;
    }
  }

  // Assign each leaf to its finest surviving internal node!
  for (int u = 0; u < n_raw; ++u) {
    const RawNode &nd = raw_nodes[static_cast<std::size_t>(u)];
    const std::int32_t rep_u = active_rep[static_cast<std::size_t>(u)];
    const std::int32_t fid = raw_to_final[static_cast<std::size_t>(rep_u)];
    for (int c = 0; c < 2; ++c) {
      if (nd.child[c] < 0) {
        const int sp = -1 - nd.child[c];
        const std::int32_t orig_idx = sorted[static_cast<std::size_t>(sp)].leaf_idx;
        out_leaf_super_source_id[static_cast<std::size_t>(orig_idx)] = fid;
      }
    }
  }

  // Step 6: Optional contiguous `SuperSourceEntry` arena for legacy `SourceClusteringTree`
  // consumers (`CalculateLWFromTree` and `RS->SuperSource`) with zero per-node `new`.
  if (out_entry_arena != nullptr) {
    if (!enable_cell_floor && static_cast<int>(nk) == n_raw) {
      // Exact uncollapsed binary tree (nk internal nodes + num_leaves terminal leaf entries).
      out_entry_arena->assign(nk + static_cast<std::size_t>(num_leaves), SuperSourceEntry{});
      // Populate internal nodes and terminal leaf entries inside the single pre-sized arena.
      SuperSourceEntry *base = out_entry_arena->data();
      for (int u = 0; u < n_raw; ++u) {
        const std::int32_t fid = raw_to_final[static_cast<std::size_t>(u)];
        const RawNode &nd = raw_nodes[static_cast<std::size_t>(u)];
        SuperSourceEntry &e = base[fid];
        e.ParentSource = (out_table.ParentID[fid] >= 0) ? &base[out_table.ParentID[fid]] : nullptr;
        e.Position[0] = out_table.PosX[fid];
        e.Position[1] = out_table.PosY[fid];
        e.Position[2] = out_table.PosZ[fid];
        e.LeafID = fid;
        e.ClusteringRadius = out_table.ClusteringRadius[fid];
        e.LWLuminosity = out_table.LWLuminosity[fid];
        for (int c = 0; c < 2; ++c) {
          if (nd.child[c] >= 0) {
            e.ChildSource[c] = &base[raw_to_final[static_cast<std::size_t>(nd.child[c])]];
          } else {
            const int sp = -1 - nd.child[c];
            const SuperSourceLeafInput &lf = leaves[sorted[static_cast<std::size_t>(sp)].leaf_idx];
            SuperSourceEntry &le = base[nk + static_cast<std::size_t>(sp)];
            le.ParentSource = &e;
            le.ChildSource[0] = nullptr;
            le.ChildSource[1] = nullptr;
            le.Position[0] = lf.pos[0];
            le.Position[1] = lf.pos[1];
            le.Position[2] = lf.pos[2];
            le.LeafID = INT_UNDEFINED;
            le.ClusteringRadius = static_cast<enzo::Real>(0);
            le.LWLuminosity = lf.lw_luminosity;
            e.ChildSource[c] = &le;
          }
        }
        out_table.LeafPtr[fid] = &e;
      }
    } else {
      // Collapsed tree: build binary `SuperSourceEntry` view over surviving internal nodes +
      // coalesced leaf groups so `MAX_LEAF == 2` traversal in `CalculateLWFromTree` visits 100% of
      // LW luminosity without dropping any collapsed leaf!
      // Reserve generously ONCE upfront so pointers never invalidate on growth.
      out_entry_arena->assign(nk, SuperSourceEntry{});
      out_entry_arena->reserve(nk + static_cast<std::size_t>(3 * num_leaves + 8));
      struct ChildRef {
        bool is_internal = false;
        std::int32_t idx = -1;
      };
      std::vector<std::vector<ChildRef>> children_of(nk);
      // Gather surviving internal children and direct leaf attachments per parent node.
      for (std::size_t fsz = 1; fsz < nk; ++fsz) {
        const std::int32_t pid = out_table.ParentID[fsz];
        if (pid >= 0) {
          children_of[static_cast<std::size_t>(pid)].push_back(
              {true, static_cast<std::int32_t>(fsz)});
        }
      }
      for (int sp = 0; sp < num_leaves; ++sp) {
        const std::int32_t orig_idx = sorted[static_cast<std::size_t>(sp)].leaf_idx;
        const std::int32_t fid = out_leaf_super_source_id[static_cast<std::size_t>(orig_idx)];
        if (fid >= 0) {
          children_of[static_cast<std::size_t>(fid)].push_back({false, orig_idx});
        }
      }

      // Appends a zero-radius terminal leaf entry into the pre-reserved contiguous arena.
      auto alloc_leaf_entry = [&](const SuperSourceLeafInput &lf) -> std::size_t {
        const std::size_t idx = out_entry_arena->size();
        SuperSourceEntry le{};
        le.Position[0] = lf.pos[0];
        le.Position[1] = lf.pos[1];
        le.Position[2] = lf.pos[2];
        le.LeafID = INT_UNDEFINED;
        le.ClusteringRadius = static_cast<enzo::Real>(0);
        le.LWLuminosity = lf.lw_luminosity;
        out_entry_arena->push_back(le);
        return idx;
      };

      std::vector<std::pair<std::int32_t, std::int32_t>> child_arena_idx(nk, {-1, -1});
      // Materialize arena child lists and fold degree > 2 parents into binary helper nodes.
      for (std::size_t fsz = 0; fsz < nk; ++fsz) {
        const auto &clist = children_of[fsz];
        std::vector<std::int32_t> cur_nodes;
        cur_nodes.reserve(clist.size());
        for (const ChildRef &cr : clist) {
          if (cr.is_internal) {
            cur_nodes.push_back(cr.idx);
          } else {
            cur_nodes.push_back(static_cast<std::int32_t>(alloc_leaf_entry(leaves[cr.idx])));
          }
        }
        // Fold >2 children into zero-radius LW helper binary nodes (`LeafID = INT_UNDEFINED`).
        while (cur_nodes.size() > 2) {
          std::vector<std::int32_t> next_nodes;
          next_nodes.reserve((cur_nodes.size() + 1) / 2);
          for (std::size_t k = 0; k < cur_nodes.size(); k += 2) {
            if (k + 1 == cur_nodes.size()) {
              next_nodes.push_back(cur_nodes[k]);
            } else {
              const SuperSourceEntry &a =
                  (*out_entry_arena)[static_cast<std::size_t>(cur_nodes[k])];
              const SuperSourceEntry &b =
                  (*out_entry_arena)[static_cast<std::size_t>(cur_nodes[k + 1])];
              const enzo::Real wsum = a.LWLuminosity + b.LWLuminosity;
              SuperSourceEntry mid{};
              for (int d = 0; d < 3; ++d) {
                mid.Position[d] =
                    (wsum > enzo::Real(0))
                        ? ((a.Position[d] * a.LWLuminosity + b.Position[d] * b.LWLuminosity) / wsum)
                        : (enzo::Coord(0.5) * (a.Position[d] + b.Position[d]));
              }
              mid.LeafID = INT_UNDEFINED;
              // Bound the helper sphere via triangle inequality over both child radii.
              const double dx0 = static_cast<double>(a.Position[0] - mid.Position[0]);
              const double dy0 = static_cast<double>(a.Position[1] - mid.Position[1]);
              const double dz0 = static_cast<double>(a.Position[2] - mid.Position[2]);
              const double dx1 = static_cast<double>(b.Position[0] - mid.Position[0]);
              const double dy1 = static_cast<double>(b.Position[1] - mid.Position[1]);
              const double dz1 = static_cast<double>(b.Position[2] - mid.Position[2]);
              mid.ClusteringRadius = static_cast<enzo::Real>(
                  std::max(std::sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0) + a.ClusteringRadius,
                           std::sqrt(dx1 * dx1 + dy1 * dy1 + dz1 * dz1) + b.ClusteringRadius));
              mid.LWLuminosity = wsum;
              const std::int32_t mid_idx = static_cast<std::int32_t>(out_entry_arena->size());
              out_entry_arena->push_back(mid);
              (*out_entry_arena)[static_cast<std::size_t>(mid_idx)].ChildSource[0] =
                  &(*out_entry_arena)[static_cast<std::size_t>(cur_nodes[k])];
              (*out_entry_arena)[static_cast<std::size_t>(mid_idx)].ChildSource[1] =
                  &(*out_entry_arena)[static_cast<std::size_t>(cur_nodes[k + 1])];
              next_nodes.push_back(mid_idx);
            }
          }
          cur_nodes.swap(next_nodes);
        }
        if (!cur_nodes.empty()) {
          child_arena_idx[fsz].first = cur_nodes[0];
        }
        if (cur_nodes.size() >= 2) {
          child_arena_idx[fsz].second = cur_nodes[1];
        }
      }

      // Wire final parent/child pointers once arena growth is complete (zero reallocations).
      SuperSourceEntry *base = out_entry_arena->data();
      for (std::size_t fsz = 0; fsz < nk; ++fsz) {
        SuperSourceEntry &e = base[fsz];
        e.ParentSource = (out_table.ParentID[fsz] >= 0) ? &base[out_table.ParentID[fsz]] : nullptr;
        e.Position[0] = out_table.PosX[fsz];
        e.Position[1] = out_table.PosY[fsz];
        e.Position[2] = out_table.PosZ[fsz];
        e.LeafID = static_cast<int>(fsz);
        e.ClusteringRadius = out_table.ClusteringRadius[fsz];
        e.LWLuminosity = out_table.LWLuminosity[fsz];
        e.ChildSource[0] =
            (child_arena_idx[fsz].first >= 0) ? &base[child_arena_idx[fsz].first] : nullptr;
        e.ChildSource[1] =
            (child_arena_idx[fsz].second >= 0) ? &base[child_arena_idx[fsz].second] : nullptr;
        if (e.ChildSource[0] != nullptr) {
          e.ChildSource[0]->ParentSource = &e;
        }
        if (e.ChildSource[1] != nullptr) {
          e.ChildSource[1]->ParentSource = &e;
        }
        out_table.LeafPtr[fsz] = &e;
      }
    }
  }
}

#ifdef TRANSFER
namespace {

// Single-source Moray energy-band classifier: maps photon energy [eV] directly to its Moray
// ray package type (-2 = invalid/undefined, -1 = optically-thin transport skip).
inline std::int32_t ClassifyMorayEnergyBin(Real energy, bool fuv_pe_enabled, bool ray_fuv,
                                           bool ray_ir, bool ray_lw, bool ray_ion) noexcept {
  if (fuv_pe_enabled && energy >= static_cast<Real>(FUV_threshold_energy_eV) &&
      energy < enzo_rt::kEnergyThresholds[LW]) {
    return ray_fuv ? FUVPEHEATING : -1;
  }
  if (energy < enzo_rt::kEnergyThresholds[LW]) {
    const bool use_ir_flag = (energy < static_cast<Real>(FUV_threshold_energy_eV));
    if (use_ir_flag ? !ray_ir : !ray_lw) {
      return -1;
    }
    return (energy >= Real(0.01)) ? IR : -2;
  }
  if (energy < enzo_rt::kEnergyThresholds[iHI]) {
    return ray_lw ? LW : -1;
  }
  if (!ray_ion) {
    return -1;
  }
  if (energy < enzo_rt::kEnergyThresholds[iHeI]) {
    return iHI;
  }
  if (energy < enzo_rt::kEnergyThresholds[iHeII]) {
    return iHeI;
  }
  if (energy < enzo_rt::kEnergyThresholds[XRAYS]) {
    return iHeII;
  }
  return (energy >= enzo_rt::kEnergyThresholds[XRAYS]) ? XRAYS : -2;
}

}  // namespace
#endif  // TRANSFER

// Shared span-based HEALPix photon ray emitter invoked by `grid::Shine` (arbitrary bin counts)
// and `ShineCoalescedEmitter` (inline coalesced bins with optional Tier-2 replica sharding).
// Appends initialized ray packages directly onto `host_grid->ReturnPhotonPackages()`.
//
// Discretization & units: divides `eff_luminosity * sed_arr[ebin] * dtPhoton` (photons emitted
// over code `dtPhoton` at `PhotonTime`) evenly across `base_packages = 12 * 4^min_level`
// HEALPix rays, forcing `min_level >= 1` (48 base cones) when `num_replicas > 1` so every ray
// maps unambiguously to one replica. Photon energies are in eV; cross-sections use
// `FindCrossSection` for ionizing/LW bands `type < 4` (else `tiny_number`). Source radius
// offsets shift emission sites by `RadiativeTransferSourceRadius * all_cw[d] * rd.u[d]` (code).
//
// Algorithm steps:
//   Step 1: Choose HEALPix level, beam cutoff, active cell widths `all_cw`, RNG seed, and
//           cached `HealpixRayTable`.
//   Step 2: Classify energy bins into Moray ray types (FUV photoelectric, IR, LW, HI/HeI/HeII,
//           X-ray, spectrum trace, or optically-thin skip) and collect positive `EmitBin`s.
//   Step 3: Pre-filter eligible ray indices once across bins for beamed cuts and parallax-aware
//           48-cone Tier-2 replica sharding.
//   Step 4: Pre-resize `PhotonPackageSoA` once and populate ray slots with OpenMP parallelism
//           across rays when ray count >= 768, then refresh the grid's total package count.
//
// Residency & conservation: compiled only under `#ifdef TRANSFER`. Parallel OpenMP stores write
// disjoint SoA slots after a single allocation. Replica sharding assigns each base-48 cone to a
// single `my_replica_slot`, conserving emitted photon count across replicas.
int EmitPhotonRaysFromSpectrum(grid *host_grid, const enzo::Coord src_pos[3], int src_type,
                               const enzo::Real orientation[3], double eff_luminosity,
                               int energy_bins, const enzo::Real *energy_arr,
                               const enzo::Real *sed_arr, enzo::Real fallback_dx,
                               std::int32_t ss_id, const enzo_rt::SuperSourceTable *ss_table,
                               int num_replicas, int my_replica_slot,
                               const std::uint8_t *cone_to_replica) {
#ifdef TRANSFER
  if (host_grid == nullptr || energy_bins <= 0 || energy_arr == nullptr || sed_arr == nullptr) {
    return SUCCESS;
  }

  // Step 1: Select initial HEALPix level, beam cosine cutoff, active widths, and ray tables.
  std::int32_t min_level = static_cast<std::int32_t>(RadiativeTransferInitialHEALPixLevel);
  // When sharding across R_g > 1 Tier-2 replicas via 48 level-1 base cones, ensure min_level >= 1
  // so every emitted ray belongs cleanly to a single base-48 sky cone with exact 1/4 flux split.
  if (num_replicas > 1 && min_level < 1) {
    min_level = 1;
  }
  const std::int64_t base_packages = enzo_rt::HealpixNpix(min_level);

  FLOAT min_beam_zvec = 0.0;
  if (src_type == Beamed) {
    min_beam_zvec = std::cos(pi * RadiativeTransferSourceBeamAngle / 180.0);
  }

  int grank = 3;
  int gdims[MAX_DIMENSION] = {1, 1, 1};
  FLOAT gle[MAX_DIMENSION] = {};
  FLOAT gre[MAX_DIMENSION] = {};
  host_grid->ReturnGridInfo(&grank, gdims, gle, gre);
  FLOAT all_cw[3] = {fallback_dx, fallback_dx, fallback_dx};
  for (int dim = 0; dim < grank && dim < 3; ++dim) {
    const int nact = std::max(1, gdims[dim] - 2 * NumberOfGhostZones);
    all_cw[dim] = (gre[dim] - gle[dim]) / static_cast<FLOAT>(nact);
  }

  if (rand_init == 0) {
    std::srand(static_cast<unsigned int>(std::time(nullptr)));
    rand_init = 1;
  }

  enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
  ray_table.EnsureBuilt(RadiativeTransferRaysPerCell);

  struct EmitBin {
    Real photons_per_pkg;
    Real energy;
    double cross_section;
    std::int32_t type;
  };
  std::vector<EmitBin> active_bins;
  active_bins.reserve(static_cast<std::size_t>(energy_bins));

  const bool fuv_pe_enabled = enzo::rt::IsFUVPhotoelectricHeatingEnabled();
  const bool ray_fuv = enzo::rt::IsRayTracedFUVActive();
  const bool ray_ir = enzo::rt::IsRayTracedIRActive();
  const bool ray_lw = (RadiativeTransferOpticallyThinH2 == FALSE);
  const bool ray_ion = (RadiativeTransferNoIonisingRadiation == FALSE);

  // Step 2: Convert each active energy bin to photons per ray package and look up its cross-section.
  for (int ebin = 0; ebin < energy_bins; ++ebin) {
    const Real energy = energy_arr[ebin];
    if (energy <= Real(0.0)) {
      continue;
    }
    std::int32_t this_type =
        ClassifyMorayEnergyBin(energy, fuv_pe_enabled, ray_fuv, ray_ir, ray_lw, ray_ion);
    if (this_type == -1) {
      continue;
    }
    if (this_type < 0) {
      enzo::print(stderr, "Undefined energy bin found\n");
      return FAIL;
    }

    const Real photons_per_package =
        static_cast<Real>(eff_luminosity * static_cast<double>(sed_arr[ebin]) *
                          static_cast<double>(dtPhoton) / static_cast<double>(base_packages));

    // Apply spectrum-tracing and hydrogen-only overrides before resolving photo-cross-section.
    if (RadiativeTransferTraceSpectrum && this_type != FUVPEHEATING) {
      this_type = TRACINGSPECTRUM;
    }
    if (RadiativeTransferHydrogenOnly && this_type >= iHI && this_type <= iHeII) {
      this_type = 0;
    }

    if (!std::isnan(photons_per_package) && photons_per_package > Real(0.0)) {
      const double xsec = (this_type < 4) ? static_cast<double>(FindCrossSection(this_type, energy))
                                          : static_cast<double>(tiny_number);
      active_bins.push_back({photons_per_package, energy, xsec, this_type});
    }
  }

  if (active_bins.empty()) {
    return SUCCESS;
  }

  const FLOAT src_x = src_pos[0];
  const FLOAT src_y = src_pos[1];
  const FLOAT src_z = src_pos[2];
  const FLOAT rad_scale_x = RadiativeTransferSourceRadius * all_cw[0];
  const FLOAT rad_scale_y = RadiativeTransferSourceRadius * all_cw[1];
  const FLOAT rad_scale_z = RadiativeTransferSourceRadius * all_cw[2];
  const bool has_src_radius = (RadiativeTransferSourceRadius != Real(0.0));
  const bool shard_sectors = (num_replicas > 1 && cone_to_replica != nullptr);

  // Step 3: Filter eligible rays once across bins (handles both Beamed filtering and
  // parallax-aware 48-cone Tier-2 replica sharding).
  std::vector<std::int64_t> selected_rays;
  if (src_type == Beamed || shard_sectors) {
    selected_rays.reserve(
        static_cast<std::size_t>(shard_sectors ? (base_packages / std::max(1, num_replicas) + 64)
                                               : (base_packages / 4 + 16)));
    for (std::int64_t ray = 0; ray < base_packages; ++ray) {
      enzo_rt::RayDirData rd;
      ray_table.GetRayDir(min_level, ray, rd);
      if (src_type == Beamed && orientation != nullptr) {
        const FLOAT dot_prod = orientation[0] * rd.dir_vec[0] + orientation[1] * rd.dir_vec[1] +
                               orientation[2] * rd.dir_vec[2];
        if (std::fabs(dot_prod) < min_beam_zvec) {
          continue;
        }
      }
      // Assign sharded ray by its post-parallax leaf merge-sphere base-48 cone on this replica.
      if (shard_sectors) {
        FLOAT emit_pos[3] = {src_x, src_y, src_z};
        if (has_src_radius) {
          emit_pos[0] += rad_scale_x * rd.u[0];
          emit_pos[1] += rad_scale_y * rd.u[1];
          emit_pos[2] += rad_scale_z * rd.u[2];
        }
        const int cone48 = ComputeInitialRayReplicaCone48(emit_pos, rd.dir_vec, ss_id, ss_table,
                                                          RadiativeTransferPhotonMergeRadius);
        if (static_cast<int>(cone_to_replica[cone48]) != my_replica_slot) {
          continue;
        }
      }
      selected_rays.push_back(ray);
    }
    if (selected_rays.empty()) {
      return SUCCESS;
    }
  }

  // Step 4: Pre-resize PhotonPackageSoA once and populate disjoint ray slots in parallel.
  PhotonPackageSoA &pkg_soa = host_grid->ReturnPhotonPackages();
  auto emit_ray_slot = [&](const PhotonSoAView &v, std::size_t idx, std::int64_t ray,
                           const EmitBin &eb) noexcept {
    PhotonRaySlot slot;
    slot.Photons = eb.photons_per_pkg;
    slot.Radius = FLOAT(0.0);
    slot.SourcePositionX = src_x;
    slot.SourcePositionY = src_y;
    slot.SourcePositionZ = src_z;
    slot.ipix = ray;
    slot.level = min_level;
    slot.Type = eb.type;
    slot.Energy = eb.energy;
    slot.CrossSection = eb.cross_section;
    slot.ColumnDensity = Real(0.0);
    slot.SourcePositionDiff = Real(0.0);
    slot.EmissionTimeInterval = dtPhoton;
    slot.EmissionTime = PhotonTime;
    slot.CurrentTime = PhotonTime;
    slot.SuperSourceID = ss_id;
    slot.GridFlatID = -1;
    // Shift ray origin along `rd.u` when emitting from a finite cell-scaled source radius.
    if (has_src_radius) {
      enzo_rt::RayDirData rd;
      ray_table.GetRayDir(min_level, ray, rd);
      const FLOAT fx = rad_scale_x * rd.u[0];
      const FLOAT fy = rad_scale_y * rd.u[1];
      const FLOAT fz = rad_scale_z * rd.u[2];
      slot.SourcePositionX += fx;
      slot.SourcePositionY += fy;
      slot.SourcePositionZ += fz;
      slot.SourcePositionDiff = static_cast<Real>(std::sqrt(fx * fx + fy * fy + fz * fz));
    }
    slot.store(v, idx);
  };

  // Dense isotropic path emits all `base_packages` rays per bin; filtered path indexes them.
  const std::size_t nbins = active_bins.size();
  if (src_type != Beamed && !shard_sectors) {
    const std::size_t bp = static_cast<std::size_t>(base_packages);
    const std::size_t total_new = nbins * bp;
    const std::size_t base_off = pkg_soa.size();
    pkg_soa.resize_uninit(base_off + total_new);
    const PhotonSoAView v = pkg_soa.view();
    // Contiguous column-wise fills eliminate 17-stream scattered store stalls across SoA arrays.
    std::fill_n(v.Radius + base_off, total_new, FLOAT(0.0));
    std::fill_n(v.level + base_off, total_new, min_level);
    std::fill_n(v.ColumnDensity + base_off, total_new, Real(0.0));
    std::fill_n(v.EmissionTimeInterval + base_off, total_new, dtPhoton);
    std::fill_n(v.EmissionTime + base_off, total_new, PhotonTime);
    std::fill_n(v.CurrentTime + base_off, total_new, PhotonTime);
    std::fill_n(v.SuperSourceID + base_off, total_new, ss_id);
    std::fill_n(v.GridFlatID + base_off, total_new, static_cast<std::int32_t>(-1));
    if (!has_src_radius) {
      std::fill_n(v.SourcePositionX + base_off, total_new, src_x);
      std::fill_n(v.SourcePositionY + base_off, total_new, src_y);
      std::fill_n(v.SourcePositionZ + base_off, total_new, src_z);
      std::fill_n(v.SourcePositionDiff + base_off, total_new, Real(0.0));
    }
    for (std::size_t bi = 0; bi < nbins; ++bi) {
      const EmitBin &eb = active_bins[bi];
      const std::size_t bin_off = base_off + bi * bp;
      std::fill_n(v.Photons + bin_off, bp, eb.photons_per_pkg);
      std::fill_n(v.Type + bin_off, bp, eb.type);
      std::fill_n(v.Energy + bin_off, bp, eb.energy);
      std::fill_n(v.CrossSection + bin_off, bp, eb.cross_section);
      for (std::size_t r = 0; r < bp; ++r) {
        v.ipix[bin_off + r] = static_cast<std::int64_t>(r);
      }
      if (has_src_radius) {
        if (bi == 0u) {
          for (std::int64_t ray = 0; ray < base_packages; ++ray) {
            enzo_rt::RayDirData rd;
            ray_table.GetRayDir(min_level, ray, rd);
            const FLOAT fx = rad_scale_x * rd.u[0];
            const FLOAT fy = rad_scale_y * rd.u[1];
            const FLOAT fz = rad_scale_z * rd.u[2];
            const std::size_t idx = bin_off + static_cast<std::size_t>(ray);
            v.SourcePositionX[idx] = src_x + fx;
            v.SourcePositionY[idx] = src_y + fy;
            v.SourcePositionZ[idx] = src_z + fz;
            v.SourcePositionDiff[idx] = static_cast<Real>(std::sqrt(fx * fx + fy * fy + fz * fz));
          }
        } else {
          std::memcpy(v.SourcePositionX + bin_off, v.SourcePositionX + base_off,
                      bp * sizeof(FLOAT));
          std::memcpy(v.SourcePositionY + bin_off, v.SourcePositionY + base_off,
                      bp * sizeof(FLOAT));
          std::memcpy(v.SourcePositionZ + bin_off, v.SourcePositionZ + base_off,
                      bp * sizeof(FLOAT));
          std::memcpy(v.SourcePositionDiff + bin_off, v.SourcePositionDiff + base_off,
                      bp * sizeof(Real));
        }
      }
    }
  } else {
    const std::size_t nsel = selected_rays.size();
    const std::size_t base_off = pkg_soa.size();
    pkg_soa.resize_uninit(base_off + nbins * nsel);
    const PhotonSoAView v = pkg_soa.view();
    for (std::size_t bi = 0; bi < nbins; ++bi) {
      const EmitBin &eb = active_bins[bi];
      const std::size_t bin_off = base_off + bi * nsel;
#ifdef _OPENMP
#pragma omp parallel for if (nsel >= 768) schedule(static)
#endif
      for (std::size_t ri = 0; ri < nsel; ++ri) {
        emit_ray_slot(v, bin_off + ri, selected_rays[ri], eb);
      }
    }
  }

  host_grid->SetNumberOfPhotonPackages(
      static_cast<int>(pkg_soa.size() + host_grid->ReturnFinishedPhotonPackages().size()));
#endif  // TRANSFER
  return SUCCESS;
}

// Adapter emitting HEALPix rays for a `CoalescedEmitter` via `EmitPhotonRaysFromSpectrum`.
// Validates `emitter.super_source_id` against `ss_table` when clustering is active and clamps
// inline bins to `kMaxInlineEmitterBins`; no-op returning `SUCCESS` without `TRANSFER`.
int ShineCoalescedEmitter(grid *host_grid, const CoalescedEmitter &emitter,
                          const enzo_rt::SuperSourceTable *ss_table, int num_replicas,
                          int my_replica_slot, const std::uint8_t *cone_to_replica) {
#ifdef TRANSFER
  const int stype = std::clamp<int>(emitter.energy_bins, 0, kMaxInlineEmitterBins);
  const std::int32_t ss_id = (RadiativeTransferSourceClustering && ss_table != nullptr &&
                              ss_table->Valid(emitter.super_source_id))
                                 ? emitter.super_source_id
                                 : -1;
  return EmitPhotonRaysFromSpectrum(host_grid, emitter.pos, emitter.src_type, emitter.orientation,
                                    emitter.eff_luminosity, stype, emitter.energy.data(),
                                    emitter.sed.data(), emitter.host_dx, ss_id, ss_table,
                                    num_replicas, my_replica_slot, cone_to_replica);
#else
  return SUCCESS;
#endif
}

int AppendCoalescedEmitterGpuBins(
    [[maybe_unused]] int host_flat_id, [[maybe_unused]] const CoalescedEmitter &emitter,
    [[maybe_unused]] const enzo_rt::SuperSourceTable *ss_table,
    [[maybe_unused]] std::vector<enzo::graph::MorayGpuEmitBinPOD> &out_bins,
    [[maybe_unused]] std::int64_t &io_total_rays) {
#ifdef TRANSFER
  const int energy_bins = std::clamp<int>(emitter.energy_bins, 0, kMaxInlineEmitterBins);
  if (energy_bins <= 0 || emitter.eff_luminosity <= 0.0) {
    return SUCCESS;
  }
  const std::int32_t min_level = static_cast<std::int32_t>(RadiativeTransferInitialHEALPixLevel);
  const std::int64_t base_packages = enzo_rt::HealpixNpix(min_level);
  if (base_packages <= 0 || base_packages > static_cast<std::int64_t>(INT32_MAX)) {
    return FAIL;
  }
  const std::int32_t ss_id = (RadiativeTransferSourceClustering && ss_table != nullptr &&
                              ss_table->Valid(emitter.super_source_id))
                                 ? emitter.super_source_id
                                 : -1;
  const bool fuv_pe_enabled = enzo::rt::IsFUVPhotoelectricHeatingEnabled();
  const bool ray_fuv = enzo::rt::IsRayTracedFUVActive();
  const bool ray_ir = enzo::rt::IsRayTracedIRActive();
  const bool ray_lw = (RadiativeTransferOpticallyThinH2 == FALSE);
  const bool ray_ion = (RadiativeTransferNoIonisingRadiation == FALSE);

  for (int ebin = 0; ebin < energy_bins; ++ebin) {
    const Real energy = emitter.energy[static_cast<std::size_t>(ebin)];
    if (energy <= Real(0.0)) {
      continue;
    }
    std::int32_t this_type =
        ClassifyMorayEnergyBin(energy, fuv_pe_enabled, ray_fuv, ray_ir, ray_lw, ray_ion);
    if (this_type == -1) {
      continue;
    }
    if (this_type < 0) {
      enzo::print(stderr, "Undefined energy bin found\n");
      return FAIL;
    }
    const Real photons_per_package = static_cast<Real>(
        emitter.eff_luminosity * static_cast<double>(emitter.sed[static_cast<std::size_t>(ebin)]) *
        static_cast<double>(dtPhoton) / static_cast<double>(base_packages));
    if (RadiativeTransferTraceSpectrum && this_type != FUVPEHEATING) {
      this_type = TRACINGSPECTRUM;
    }
    if (RadiativeTransferHydrogenOnly && this_type >= iHI && this_type <= iHeII) {
      this_type = 0;
    }
    if (!std::isnan(photons_per_package) && photons_per_package > Real(0.0)) {
      const double xsec = (this_type < 4) ? static_cast<double>(FindCrossSection(this_type, energy))
                                          : static_cast<double>(tiny_number);
      enzo::graph::MorayGpuEmitBinPOD pod{};
      pod.photons_per_pkg = photons_per_package;
      pod.energy = energy;
      pod.cross_section = xsec;
      pod.src_x = emitter.pos[0];
      pod.src_y = emitter.pos[1];
      pod.src_z = emitter.pos[2];
      pod.dt_photon = dtPhoton;
      pod.photon_time = PhotonTime;
      pod.type = this_type;
      pod.min_level = min_level;
      pod.super_source_id = ss_id;
      pod.grid_flat_id = static_cast<std::int32_t>(host_flat_id);
      pod.base_packages = static_cast<std::int32_t>(base_packages);
      pod.out_offset = static_cast<std::int32_t>(io_total_rays);
      out_bins.push_back(pod);
      io_total_rays += base_packages;
    }
  }
#endif
  return SUCCESS;
}

SuperSourceManager &SuperSourceManager::instance() noexcept {
  static SuperSourceManager s_mgr;
  return s_mgr;
}

// Releases cached flat tables, contiguous `SuperSourceEntry` arenas, emitter bindings, and the
// GPU device slab, nulling global clustering tree pointers only when owned by this manager.
// Host-only, noexcept, idempotent.
void SuperSourceManager::Clear() noexcept {
#ifdef TRANSFER
  if (OwnsTreePointer(SourceClusteringTree)) {
    SourceClusteringTree = nullptr;
  }
  if (OwnsTreePointer(OldSourceClusteringTree)) {
    OldSourceClusteringTree = nullptr;
  }
#endif
  current_table_.Clear();
  prev_table_.Clear();
  current_arena_.clear();
  prev_arena_.clear();
  cached_bindings_.clear();
  ReleaseDeviceView();
  valid_ = false;
}

// Returns true iff `ptr` lies inside `current_arena_` or `prev_arena_` so rotation and cleanup
// never pass contiguous arena memory to legacy `DeleteSourceClusteringTree`. Host-only.
bool SuperSourceManager::OwnsTreePointer(const SuperSourceEntry *ptr) const noexcept {
  if (ptr == nullptr) {
    return false;
  }
  if (!current_arena_.empty()) {
    const SuperSourceEntry *b = current_arena_.data();
    if (ptr >= b && ptr < b + current_arena_.size()) {
      return true;
    }
  }
  if (!prev_arena_.empty()) {
    const SuperSourceEntry *b = prev_arena_.data();
    if (ptr >= b && ptr < b + prev_arena_.size()) {
      return true;
    }
  }
  return false;
}

// Descends greedily from root `0` of `table` along closest valid children (minimum-image wrap
// over `[domain_left, domain_right]` when `periodic_bc` is true) until the nearest child's
// `ClusteringRadius` drops below `0.5 * radius / alpha` (`alpha = merge_radius_factor`, default
// 3.0) or no children exist. Positions and radii are in code units. Returns `-1` if `table` is
// empty or root invalid; host-only, bounded to 128 levels with sibling-cycle guard.
std::int32_t SuperSourceManager::FindLeafIDInTable(const enzo_rt::SuperSourceTable &table,
                                                   const enzo::Coord pos[3], enzo::Coord radius,
                                                   enzo::Real merge_radius_factor,
                                                   const enzo::Coord domain_left[3],
                                                   const enzo::Coord domain_right[3],
                                                   bool periodic_bc) noexcept {
  if (table.Empty() || !table.Valid(0)) {
    return -1;
  }
  const double alpha =
      (merge_radius_factor > enzo::Real(0)) ? static_cast<double>(merge_radius_factor) : 3.0;
  const double search_r = 0.5 * static_cast<double>(radius) / alpha;

  // Squared Euclidean separation to node `sid`, wrapping periodic axes into [-w/2, w/2].
  auto dist_sq = [&](std::int32_t sid) -> double {
    double d2 = 0.0;
    const enzo::Coord sp[3] = {table.PosX[sid], table.PosY[sid], table.PosZ[sid]};
    for (int d = 0; d < 3; ++d) {
      double dx = static_cast<double>(pos[d] - sp[d]);
      if (periodic_bc && domain_left != nullptr && domain_right != nullptr) {
        const double w = static_cast<double>(domain_right[d] - domain_left[d]);
        if (w > 0.0) {
          if (dx > 0.5 * w) {
            dx -= w;
          } else if (dx < -0.5 * w) {
            dx += w;
          }
        }
      }
      d2 += dx * dx;
    }
    return d2;
  };

  // Walk intrusive (FirstChild, NextSibling) lists; stop when nearest child < search_r.
  std::int32_t cur = 0;
  const std::int32_t n_nodes = table.Count();
  for (int depth = 0; depth < 128; ++depth) {
    if (cur < 0 || static_cast<std::size_t>(cur) >= table.FirstChild.size()) {
      break;
    }
    std::int32_t best_c = -1;
    double best_d2 = 0.0;
    int sib_guard = 0;
    for (std::int32_t c = table.FirstChild[static_cast<std::size_t>(cur)];
         c >= 0 && c < n_nodes && ++sib_guard <= n_nodes;
         c = table.NextSibling[static_cast<std::size_t>(c)]) {
      if (!table.Valid(c)) {
        continue;
      }
      const double d2 = dist_sq(c);
      if (best_c < 0 || d2 < best_d2) {
        best_c = c;
        best_d2 = d2;
      }
    }
    if (best_c < 0) {
      break;
    }
    if (static_cast<double>(table.ClusteringRadius[static_cast<std::size_t>(best_c)]) < search_r) {
      break;
    }
    cur = best_c;
  }
  return cur;
}

// Rebinds `SuperSourceID` on carry-over photon packages after `current_table_` rotates from
// `prev_table_` on non-adaptive RT steps (`RadiativeTransferAdaptiveTimestep == FALSE`). Keeps
// `old_id` when valid and its center shifted by at most `ClusteringRadius[old_id]` (periodic
// min-image if enabled); otherwise re-queries `FindLeafIDInTable` using ray `SourcePosition`
// and `Radius` (code units). Host-only, OpenMP-parallel over rank-local grids; no MPI calls.
int SuperSourceManager::ReassignCarryoverPhotons(LevelHierarchyEntry *LevelArray[]) {
#ifdef TRANSFER
  if (LevelArray == nullptr || RadiativeTransferAdaptiveTimestep != FALSE) {
    return SUCCESS;
  }
  if (prev_table_.Empty()) {
    return SUCCESS;
  }

  // Collect rank-local grids holding active carry-over photon packages for parallel traversal.
  std::vector<grid *> local_with_photons;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY - 1; ++lvl) {
    for (LevelHierarchyEntry *t = LevelArray[lvl]; t != nullptr; t = t->NextGridThisLevel) {
      grid *g = t->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber &&
          !g->ReturnPhotonPackages().empty()) {
        local_with_photons.push_back(g);
      }
    }
  }
  if (local_with_photons.empty()) {
    return SUCCESS;
  }

  // Parallel over grids: keep `old_id` if cluster center moved <= `ClusteringRadius[old_id]`.
  const int ng = static_cast<int>(local_with_photons.size());
  const bool periodic = (RadiativeTransferPeriodicBoundary != FALSE);
#ifdef _OPENMP
#pragma omp parallel for if (ng > 1) schedule(dynamic, 1)
#endif
  for (int gi = 0; gi < ng; ++gi) {
    PhotonPackageSoA &soa = local_with_photons[gi]->ReturnPhotonPackages();
    PhotonSoAView v = soa.view();
    const std::size_t n = soa.size();
    for (std::size_t i = 0; i < n; ++i) {
      const std::int32_t old_id = v.SuperSourceID[i];
      if (old_id < 0) {
        continue;
      }
      if (current_table_.Empty()) {
        v.SuperSourceID[i] = -1;
        continue;
      }
      // Check periodic min-image center drift; fall back to full tree search if invalidated.
      bool outside = false;
      const bool found_new = current_table_.Valid(old_id);
      if (found_new && prev_table_.Valid(old_id)) {
        FLOAT dx0 = current_table_.PosX[old_id] - prev_table_.PosX[old_id];
        FLOAT dx1 = current_table_.PosY[old_id] - prev_table_.PosY[old_id];
        FLOAT dx2 = current_table_.PosZ[old_id] - prev_table_.PosZ[old_id];
        if (periodic) {
          auto wrap = [](FLOAT d, int dim) -> FLOAT {
            const FLOAT w = DomainRightEdge[dim] - DomainLeftEdge[dim];
            if (d > FLOAT(0.5) * w)
              return d - w;
            if (d < FLOAT(-0.5) * w)
              return d + w;
            return d;
          };
          dx0 = wrap(dx0, 0);
          dx1 = wrap(dx1, 1);
          dx2 = wrap(dx2, 2);
        }
        const Real r2 = static_cast<Real>(dx0 * dx0 + dx1 * dx1 + dx2 * dx2);
        const Real cr = current_table_.ClusteringRadius[old_id];
        outside = (r2 > cr * cr);
      }
      if (outside || !found_new) {
        const FLOAT spos[3] = {v.SourcePositionX[i], v.SourcePositionY[i], v.SourcePositionZ[i]};
        v.SuperSourceID[i] =
            FindLeafIDInTable(current_table_, spos, v.Radius[i], RadiativeTransferPhotonMergeRadius,
                              DomainLeftEdge, DomainRightEdge, periodic);
      }
    }
  }
#endif  // TRANSFER
  return SUCCESS;
}

// Builds or reuses the substep-cached global `SuperSourceTable` and optional contiguous
// `SuperSourceEntry` arena across substeps `1..K_sub` of `EvolvePhotons`, binds
// `super_source_id` onto `local_emitters` (plus `RS->SuperSource` when `raw_inputs` is given),
// rotates `current -> prev`, and invokes `ReassignCarryoverPhotons`.
//
// Caching & distributed tiers: reuses cached table when every rank reports matching emitter
// count, `host_flat_id`, and position within `1e-5 * max(1e-12, host_dx)` (code units). When
// `emitters_are_rank_partitioned`, secondary Tier-2 replica mirrors (`owner_rank != my_rank`)
// skip gathering so physical emitters are never double-counted. Above
// `RadiativeTransferGlobalClusterLeafThreshold` (default 16384), Tier A builds rank-local LBVH
// subtrees in 16^3 domain macro-cells; Tier B gathers root proxies and serialized subtrees
// via `MPI_Allgatherv`, splicing them in deterministic rank order so all ranks share one global
// `SuperSourceID` space. At or below threshold, all leaves are gathered directly.
//
// Algorithm steps:
//   Step 1: Verify substep cache consistency across ranks and rebind `super_source_id` on hit.
//   Step 2: Rotate `current` into `prev`, collect rank-primary leaves, and gather global count.
//   Step 3: Fast-exit when `glob_count <= 1` (no tree required).
//   Step 4: Two-tier distributed macro-cell assembly when MPI is active above leaf threshold.
//   Step 5: Exact global leaf gather and single `BuildFlatSuperSourceTable` call otherwise.
//   Step 6: Fill remaining unbound emitters and `RS->SuperSource` pointers, reassign carry-over
//           photons, snapshot bindings, and increment `generation_`.
//
// Residency & conservation: collective on `MPI_COMM_WORLD` when `NumberOfProcessors > 1 &&
// emitters_are_rank_partitioned`; host-only (GPU slab is staged lazily in `EnsureDeviceView`).
// Spliced roots clamp `ClusteringRadius <= 0.9 * parent` to preserve nested spheres, and
// skipping replica mirrors conserves global `eff_luminosity` and `lw_luminosity`.
int SuperSourceManager::EnsureBuiltForSubstep(std::vector<CoalescedEmitter> &local_emitters,
                                              const std::vector<RawEmitterInput> *raw_inputs,
                                              const std::uint8_t *grid_is_replicated,
                                              int total_flat_grids,
                                              LevelHierarchyEntry *LevelArray[], bool force_rebuild,
                                              [[maybe_unused]] bool emitters_are_rank_partitioned) {
#ifdef TRANSFER
  const bool enable_floor = (RadiativeTransferSubCellSourceClustering != FALSE);

  // Step 1: Snapshot emitter bindings for substep cache validation across substeps 2..K_sub
  // and consecutive adaptive-RT EvolvePhotons calls when emitters & hierarchy are unchanged.
  auto emitter_is_replicated = [&](const CoalescedEmitter &em) noexcept -> std::uint8_t {
    return (grid_is_replicated != nullptr && em.host_flat_id >= 0 &&
            em.host_flat_id < total_flat_grids && grid_is_replicated[em.host_flat_id] != 0)
               ? 1u
               : 0u;
  };
  auto save_cached_bindings = [&]() {
    cached_enable_floor_ = enable_floor;
    cached_merge_radius_ = RadiativeTransferPhotonMergeRadius;
    cached_bindings_.resize(local_emitters.size());
    for (std::size_t k = 0; k < local_emitters.size(); ++k) {
      CachedEmitterBinding &cb = cached_bindings_[k];
      cb.host_flat_id = local_emitters[k].host_flat_id;
      cb.pos[0] = local_emitters[k].pos[0];
      cb.pos[1] = local_emitters[k].pos[1];
      cb.pos[2] = local_emitters[k].pos[2];
      cb.eff_luminosity = local_emitters[k].eff_luminosity;
      cb.lw_luminosity = local_emitters[k].lw_luminosity;
      cb.host_dx = local_emitters[k].host_dx;
      cb.owner_rank = local_emitters[k].owner_rank;
      cb.is_replicated = emitter_is_replicated(local_emitters[k]);
      cb.super_source_id = local_emitters[k].super_source_id;
    }
  };

  if (!force_rebuild && valid_) {
    // Fast substep cache hit: verify emitter count, hosts, positions, luminosities, cell widths,
    // replication state, and tree parameters are unchanged, then re-bind `super_source_id`.
    const SuperSourceEntry *expected_tree =
        current_arena_.empty() ? nullptr : current_arena_.data();
    bool local_same = (cached_bindings_.size() == local_emitters.size() &&
                       cached_enable_floor_ == enable_floor &&
                       cached_merge_radius_ == RadiativeTransferPhotonMergeRadius &&
                       SourceClusteringTree == expected_tree);
    if (local_same) {
      for (std::size_t k = 0; k < local_emitters.size(); ++k) {
        const CachedEmitterBinding &cb = cached_bindings_[k];
        const CoalescedEmitter &em = local_emitters[k];
        if (em.host_flat_id != cb.host_flat_id || em.owner_rank != cb.owner_rank ||
            em.host_dx != cb.host_dx || emitter_is_replicated(em) != cb.is_replicated) {
          local_same = false;
          break;
        }
        const double lum_tol = 1.0e-6 * std::max(1.0, std::fabs(cb.eff_luminosity));
        const double lw_tol = 1.0e-6 * std::max(1.0, std::fabs(cb.lw_luminosity));
        if (std::fabs(em.eff_luminosity - cb.eff_luminosity) > lum_tol ||
            std::fabs(em.lw_luminosity - cb.lw_luminosity) > lw_tol) {
          local_same = false;
          break;
        }
        const double tol = 1.0e-5 * std::max(1.0e-12, static_cast<double>(em.host_dx));
        for (int d = 0; d < 3; ++d) {
          if (std::fabs(static_cast<double>(em.pos[d] - cb.pos[d])) > tol) {
            local_same = false;
            break;
          }
        }
        if (!local_same) {
          break;
        }
      }
    }
    bool all_same = local_same;
#ifdef USE_MPI
    if (NumberOfProcessors > 1 && emitters_are_rank_partitioned) {
      int loc_ok = local_same ? 1 : 0;
      int glb_ok = loc_ok;
      MPI_Allreduce(&loc_ok, &glb_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      all_same = (glb_ok != 0);
    }
#endif
    if (all_same) {
      for (std::size_t k = 0; k < local_emitters.size(); ++k) {
        local_emitters[k].super_source_id = cached_bindings_[k].super_source_id;
      }
      if (raw_inputs != nullptr && !current_arena_.empty()) {
        for (const RawEmitterInput &ri : *raw_inputs) {
          if (ri.raw_rs != nullptr) {
            const std::int32_t sid = FindLeafIDInTable(
                current_table_, ri.pos, static_cast<enzo::Coord>(0),
                RadiativeTransferPhotonMergeRadius, DomainLeftEdge, DomainRightEdge,
                RadiativeTransferPeriodicBoundary != FALSE);
            ri.raw_rs->SuperSource =
                (sid >= 0 && static_cast<std::size_t>(sid) < current_arena_.size())
                    ? &current_arena_[static_cast<std::size_t>(sid)]
                    : nullptr;
          }
        }
      }
      return SUCCESS;
    }
  }

  // Step 2: Rotate current -> prev for O(N_grids + N_s) ReassignCarryoverPhotons.
  if (OldSourceClusteringTree != nullptr && !OwnsTreePointer(OldSourceClusteringTree)) {
    DeleteSourceClusteringTree(OldSourceClusteringTree);
  }
  prev_table_ = std::move(current_table_);
  prev_arena_ = std::move(current_arena_);
  current_table_.Clear();
  current_arena_.clear();
  cached_bindings_.clear();
  OldSourceClusteringTree = prev_arena_.empty() ? nullptr : prev_arena_.data();
  SourceClusteringTree = nullptr;

  std::vector<SuperSourceLeafInput> loc_leaves;
  loc_leaves.reserve(local_emitters.size());
  for (std::size_t k = 0; k < local_emitters.size(); ++k) {
    CoalescedEmitter &em = local_emitters[k];
    em.super_source_id = -1;
    if (emitters_are_rank_partitioned && NumberOfProcessors > 1 &&
        em.owner_rank != MyProcessorNumber) {
      // Secondary Tier-2 replica mirror of an emitter owned by `primary_proc = em.owner_rank`:
      // skip during global leaf gather so physical emitters are never double-counted!
      continue;
    }
    SuperSourceLeafInput lf{};
    for (int d = 0; d < 3; ++d) {
      lf.pos[d] = em.pos[d];
    }
    lf.eff_luminosity = em.eff_luminosity;
    lf.lw_luminosity = em.lw_luminosity;
    lf.host_dx = em.host_dx;
    lf.owner_rank = MyProcessorNumber;
    lf.local_emitter_idx = static_cast<std::int32_t>(k);
    lf.host_flat_id = em.host_flat_id;
    lf.is_replicated =
        (grid_is_replicated != nullptr && em.host_flat_id >= 0 &&
         em.host_flat_id < total_flat_grids && grid_is_replicated[em.host_flat_id] != 0)
            ? 1
            : 0;
    loc_leaves.push_back(lf);
  }

  // Gather rank-primary leaf counts and prefix-sum displacements across MPI ranks.
  int glob_count = static_cast<int>(loc_leaves.size());
  std::vector<int> rank_cnts;
  std::vector<int> rank_displs;
#ifdef USE_MPI
  const bool need_mpi_gather = (NumberOfProcessors > 1) && emitters_are_rank_partitioned;
  if (need_mpi_gather) {
    const int loc_n = static_cast<int>(loc_leaves.size());
    rank_cnts.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_n, 1, MPI_INT, rank_cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    rank_displs.assign(static_cast<std::size_t>(NumberOfProcessors), 0);
    glob_count = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      rank_displs[static_cast<std::size_t>(r)] = glob_count;
      glob_count += rank_cnts[static_cast<std::size_t>(r)];
    }
  }
#endif

  // Step 3: With at most one global emitter, skip tree build and only update carry-over rays.
  if (glob_count <= 1) {
    ReassignCarryoverPhotons(LevelArray);
    save_cached_bindings();
    ++generation_;
    valid_ = true;
    return SUCCESS;
  }

#ifdef USE_MPI
  const int leaf_thresh = (RadiativeTransferGlobalClusterLeafThreshold > 0)
                              ? RadiativeTransferGlobalClusterLeafThreshold
                              : 16384;
  if (need_mpi_gather && glob_count > leaf_thresh) {
    // Step 4 (Tier A): Bin local leaves into 16^3 domain macro-cells for rank-local LBVH
    // subtrees; Tier B gathers and splices them so all ranks share 0 <= ParentID[sid] < sid.
    constexpr int kMacroDim = 16;
    std::unordered_map<int, std::vector<int>> macro_buckets;
    macro_buckets.reserve(256);
    for (int k = 0; k < static_cast<int>(loc_leaves.size()); ++k) {
      int mc[3] = {0, 0, 0};
      for (int d = 0; d < 3; ++d) {
        const double w = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
        const double u =
            (w > 0.0) ? (static_cast<double>(loc_leaves[k].pos[d] - DomainLeftEdge[d]) / w) : 0.0;
        mc[d] = std::clamp(static_cast<int>(u * kMacroDim), 0, kMacroDim - 1);
      }
      const int cid = (mc[2] * kMacroDim + mc[1]) * kMacroDim + mc[0];
      macro_buckets[cid].push_back(k);
    }

    struct LocalSubtreeRecord {
      enzo_rt::SuperSourceTable sub_tbl;
      std::vector<int> leaf_indices;
      std::vector<std::int32_t> leaf_sub_sid;
      int root_proxy_ord = -1;
    };
    std::vector<LocalSubtreeRecord> loc_subtrees;
    std::vector<SuperSourceLeafInput> loc_roots;
    std::vector<int> singleton_leaf_for_root;
    loc_roots.reserve(macro_buckets.size());
    singleton_leaf_for_root.reserve(macro_buckets.size());

    // Deterministic macro-cell order on this rank.
    std::vector<int> sorted_cids;
    sorted_cids.reserve(macro_buckets.size());
    for (const auto &kv : macro_buckets) {
      sorted_cids.push_back(kv.first);
    }
    std::sort(sorted_cids.begin(), sorted_cids.end());

    // Emit singleton macro-cells directly or build a rank-local LBVH subtree per bucket.
    for (int cid : sorted_cids) {
      const std::vector<int> &idxs = macro_buckets[cid];
      if (idxs.size() == 1) {
        const int lk = idxs[0];
        SuperSourceLeafInput rt_lf = loc_leaves[static_cast<std::size_t>(lk)];
        rt_lf.local_emitter_idx = lk;
        loc_roots.push_back(rt_lf);
        singleton_leaf_for_root.push_back(lk);
      } else {
        std::vector<SuperSourceLeafInput> sub_in(idxs.size());
        double tot_lum = 0.0;
        enzo::Real tot_lw = static_cast<enzo::Real>(0);
        enzo::Real min_dx = static_cast<enzo::Real>(1.0e30);
        std::int32_t any_rep = 0;
        for (std::size_t m = 0; m < idxs.size(); ++m) {
          sub_in[m] = loc_leaves[static_cast<std::size_t>(idxs[m])];
          tot_lum += sub_in[m].eff_luminosity;
          tot_lw += sub_in[m].lw_luminosity;
          min_dx = std::min(min_dx, sub_in[m].host_dx);
          any_rep |= sub_in[m].is_replicated;
        }
        LocalSubtreeRecord rec{};
        rec.leaf_indices = idxs;
        BuildFlatSuperSourceTable(sub_in.data(), static_cast<int>(sub_in.size()), DomainLeftEdge,
                                  DomainRightEdge, RadiativeTransferPhotonMergeRadius, enable_floor,
                                  MyProcessorNumber, rec.sub_tbl, rec.leaf_sub_sid, nullptr);
        // Represent the subtree with a root proxy whose host_dx covers its merge sphere.
        SuperSourceLeafInput rt_lf{};
        rt_lf.pos[0] = rec.sub_tbl.PosX[0];
        rt_lf.pos[1] = rec.sub_tbl.PosY[0];
        rt_lf.pos[2] = rec.sub_tbl.PosZ[0];
        rt_lf.eff_luminosity = tot_lum;
        rt_lf.lw_luminosity = tot_lw;
        rt_lf.host_dx =
            std::max(min_dx, static_cast<enzo::Real>(RadiativeTransferPhotonMergeRadius *
                                                     rec.sub_tbl.ClusteringRadius[0]));
        rt_lf.owner_rank = MyProcessorNumber;
        rt_lf.local_emitter_idx = -1 - static_cast<std::int32_t>(loc_subtrees.size());
        rt_lf.host_flat_id = -1;
        rt_lf.is_replicated = any_rep;
        rec.root_proxy_ord = static_cast<int>(loc_roots.size());
        loc_roots.push_back(rt_lf);
        singleton_leaf_for_root.push_back(-1);
        loc_subtrees.push_back(std::move(rec));
      }
    }

    // Tier B: gather macro-cell root proxies across ranks and build the global top-level tree.
    const int n_loc_roots = static_cast<int>(loc_roots.size());
    std::vector<int> root_cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&n_loc_roots, 1, MPI_INT, root_cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> root_displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot_roots = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      root_displs[static_cast<std::size_t>(r)] = tot_roots;
      tot_roots += root_cnts[static_cast<std::size_t>(r)];
    }
    std::vector<SuperSourceLeafInput> all_roots(static_cast<std::size_t>(std::max(0, tot_roots)));
    const MPI_Datatype dt_leaf = enzo::mpi::contiguous_type<SuperSourceLeafInput>();
    if (tot_roots > 0) {
      MPI_Allgatherv(n_loc_roots > 0 ? loc_roots.data() : nullptr, n_loc_roots, dt_leaf,
                     all_roots.data(), root_cnts.data(), root_displs.data(), dt_leaf,
                     MPI_COMM_WORLD);
    }

    std::vector<std::int32_t> root_top_sid;
    if (tot_roots >= 2) {
      BuildFlatSuperSourceTable(all_roots.data(), tot_roots, DomainLeftEdge, DomainRightEdge,
                                RadiativeTransferPhotonMergeRadius, enable_floor, MyProcessorNumber,
                                current_table_, root_top_sid, &current_arena_);
    } else {
      root_top_sid.assign(static_cast<std::size_t>(std::max(0, tot_roots)), -1);
    }

    // Fixed-layout POD records for contiguous MPI_Allgatherv transport of rank-local subtrees.
    struct PackedSubtreeHeaderPOD {
      std::int32_t root_global_ord = -1;
      std::int32_t owner_rank = 0;
      std::int32_t node_count = 0;
      std::int32_t pad = 0;
    };
    struct PackedSubtreeNodePOD {
      enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                            static_cast<enzo::Coord>(0)};
      enzo::Real clustering_radius = static_cast<enzo::Real>(0);
      enzo::Real lw_luminosity = static_cast<enzo::Real>(0);
      std::int32_t parent_id = -1;
      std::int32_t first_child = -1;
      std::int32_t next_sibling = -1;
      std::uint8_t sub_is_rank_local = 0;
      std::uint8_t pad[3] = {0, 0, 0};
    };
    struct PackedRepBindingPOD {
      enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                            static_cast<enzo::Coord>(0)};
      std::int32_t host_flat_id = -1;
      std::int32_t local_subtree_ord = -1;
      std::int32_t owner_rank = 0;
      std::int32_t leaf_sub_sid = -1;
      std::int32_t singleton_root_global_ord = -1;
      std::int32_t pad = 0;
    };

    // Bind local singleton roots and export replicated-grid bindings for Tier-2 mirrors.
    const int my_root_off = root_displs[static_cast<std::size_t>(MyProcessorNumber)];
    std::vector<PackedSubtreeHeaderPOD> loc_hdrs;
    std::vector<PackedSubtreeNodePOD> loc_nodes;
    std::vector<PackedRepBindingPOD> loc_rep_binds;
    loc_hdrs.reserve(loc_subtrees.size());

    for (int r_ord = 0; r_ord < n_loc_roots; ++r_ord) {
      const int lk = singleton_leaf_for_root[static_cast<std::size_t>(r_ord)];
      if (lk >= 0) {
        const SuperSourceLeafInput &lf = loc_leaves[static_cast<std::size_t>(lk)];
        if (lf.local_emitter_idx >= 0 &&
            static_cast<std::size_t>(lf.local_emitter_idx) < local_emitters.size()) {
          local_emitters[static_cast<std::size_t>(lf.local_emitter_idx)].super_source_id =
              root_top_sid[static_cast<std::size_t>(my_root_off + r_ord)];
        }
        if (lf.is_replicated != 0) {
          PackedRepBindingPOD rb{};
          for (int d = 0; d < 3; ++d) {
            rb.pos[d] = lf.pos[d];
          }
          rb.host_flat_id = lf.host_flat_id;
          rb.local_subtree_ord = -1;
          rb.owner_rank = MyProcessorNumber;
          rb.leaf_sub_sid = -1;
          rb.singleton_root_global_ord = my_root_off + r_ord;
          loc_rep_binds.push_back(rb);
        }
      }
    }

    // Serialize local subtree headers, SoA node rows, and replicated-leaf mirror bindings.
    for (std::size_t si = 0; si < loc_subtrees.size(); ++si) {
      const LocalSubtreeRecord &rec = loc_subtrees[si];
      const std::int32_t sc = rec.sub_tbl.Count();
      PackedSubtreeHeaderPOD hdr{};
      hdr.root_global_ord = my_root_off + rec.root_proxy_ord;
      hdr.owner_rank = MyProcessorNumber;
      hdr.node_count = sc;
      loc_hdrs.push_back(hdr);

      for (std::int32_t s = 0; s < sc; ++s) {
        const std::size_t us = static_cast<std::size_t>(s);
        PackedSubtreeNodePOD nd{};
        nd.pos[0] = rec.sub_tbl.PosX[us];
        nd.pos[1] = rec.sub_tbl.PosY[us];
        nd.pos[2] = rec.sub_tbl.PosZ[us];
        nd.clustering_radius = rec.sub_tbl.ClusteringRadius[us];
        nd.lw_luminosity = rec.sub_tbl.LWLuminosity[us];
        nd.parent_id = rec.sub_tbl.ParentID[us];
        nd.first_child = rec.sub_tbl.FirstChild[us];
        nd.next_sibling = rec.sub_tbl.NextSibling[us];
        nd.sub_is_rank_local = rec.sub_tbl.IsRankLocal[us];
        loc_nodes.push_back(nd);
      }

      for (std::size_t m = 0; m < rec.leaf_indices.size(); ++m) {
        const SuperSourceLeafInput &lf = loc_leaves[static_cast<std::size_t>(rec.leaf_indices[m])];
        if (lf.is_replicated != 0) {
          PackedRepBindingPOD rb{};
          for (int d = 0; d < 3; ++d) {
            rb.pos[d] = lf.pos[d];
          }
          rb.host_flat_id = lf.host_flat_id;
          rb.local_subtree_ord = static_cast<std::int32_t>(si);
          rb.owner_rank = MyProcessorNumber;
          rb.leaf_sub_sid = rec.leaf_sub_sid[m];
          rb.singleton_root_global_ord = hdr.root_global_ord;
          loc_rep_binds.push_back(rb);
        }
      }
    }

    // Exchange packed subtree metadata and compute per-rank receive displacements.
    int loc_meta[3] = {static_cast<int>(loc_hdrs.size()), static_cast<int>(loc_nodes.size()),
                       static_cast<int>(loc_rep_binds.size())};
    std::vector<int> all_meta(static_cast<std::size_t>(3 * NumberOfProcessors), 0);
    MPI_Allgather(loc_meta, 3, MPI_INT, all_meta.data(), 3, MPI_INT, MPI_COMM_WORLD);

    std::vector<int> hdr_cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> hdr_displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> node_cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> node_displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> rep_cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> rep_displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot_hdrs = 0, tot_nodes = 0, tot_reps = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      const std::size_t ur = static_cast<std::size_t>(r);
      hdr_cnts[ur] = all_meta[3 * ur + 0];
      node_cnts[ur] = all_meta[3 * ur + 1];
      rep_cnts[ur] = all_meta[3 * ur + 2];
      hdr_displs[ur] = tot_hdrs;
      node_displs[ur] = tot_nodes;
      rep_displs[ur] = tot_reps;
      tot_hdrs += hdr_cnts[ur];
      tot_nodes += node_cnts[ur];
      tot_reps += rep_cnts[ur];
    }

    // Gather packed subtree headers, nodes, and mirror bindings across all ranks in rank order.
    std::vector<PackedSubtreeHeaderPOD> all_hdrs(static_cast<std::size_t>(std::max(0, tot_hdrs)));
    std::vector<PackedSubtreeNodePOD> all_nodes(static_cast<std::size_t>(std::max(0, tot_nodes)));
    std::vector<PackedRepBindingPOD> all_reps(static_cast<std::size_t>(std::max(0, tot_reps)));
    if (tot_hdrs > 0) {
      const MPI_Datatype dt_hdr = enzo::mpi::contiguous_type<PackedSubtreeHeaderPOD>();
      MPI_Allgatherv(loc_meta[0] > 0 ? loc_hdrs.data() : nullptr, loc_meta[0], dt_hdr,
                     all_hdrs.data(), hdr_cnts.data(), hdr_displs.data(), dt_hdr, MPI_COMM_WORLD);
    }
    if (tot_nodes > 0) {
      const MPI_Datatype dt_nd = enzo::mpi::contiguous_type<PackedSubtreeNodePOD>();
      MPI_Allgatherv(loc_meta[1] > 0 ? loc_nodes.data() : nullptr, loc_meta[1], dt_nd,
                     all_nodes.data(), node_cnts.data(), node_displs.data(), dt_nd, MPI_COMM_WORLD);
    }
    if (tot_reps > 0) {
      const MPI_Datatype dt_rb = enzo::mpi::contiguous_type<PackedRepBindingPOD>();
      MPI_Allgatherv(loc_meta[2] > 0 ? loc_rep_binds.data() : nullptr, loc_meta[2], dt_rb,
                     all_reps.data(), rep_cnts.data(), rep_displs.data(), dt_rb, MPI_COMM_WORLD);
    }

    // Splice ALL ranks' intra-halo subtrees deterministically in rank order so every rank gets
    // the exact same `current_table_` (`ss_count` and global `SuperSourceID` space)!
    std::vector<std::int32_t> subtree_base_id(static_cast<std::size_t>(tot_hdrs), -1);
    std::size_t node_cursor = 0;
    for (int h = 0; h < tot_hdrs; ++h) {
      const PackedSubtreeHeaderPOD &hdr = all_hdrs[static_cast<std::size_t>(h)];
      const std::int32_t top_parent =
          (hdr.root_global_ord >= 0 && hdr.root_global_ord < tot_roots)
              ? root_top_sid[static_cast<std::size_t>(hdr.root_global_ord)]
              : -1;
      const std::int32_t base_id = current_table_.Count();
      subtree_base_id[static_cast<std::size_t>(h)] = base_id;

      // Clamp spliced root radius below 0.9 * parent and prepend onto top_parent's child list.
      for (std::int32_t s = 0; s < hdr.node_count; ++s) {
        const PackedSubtreeNodePOD &nd = all_nodes[node_cursor++];
        current_table_.PosX.push_back(nd.pos[0]);
        current_table_.PosY.push_back(nd.pos[1]);
        current_table_.PosZ.push_back(nd.pos[2]);
        enzo::Real cr = nd.clustering_radius;
        if (s == 0 && top_parent >= 0 && current_table_.Valid(top_parent) &&
            cr >= current_table_.ClusteringRadius[static_cast<std::size_t>(top_parent)]) {
          cr = enzo::Real(0.9) *
               current_table_.ClusteringRadius[static_cast<std::size_t>(top_parent)];
        }
        current_table_.ClusteringRadius.push_back(cr);
        const std::int32_t pid = (nd.parent_id >= 0) ? (base_id + nd.parent_id) : top_parent;
        current_table_.ParentID.push_back(pid);
        current_table_.FirstChild.push_back((nd.first_child >= 0) ? (base_id + nd.first_child)
                                                                  : -1);
        std::int32_t next_sib = (nd.next_sibling >= 0) ? (base_id + nd.next_sibling) : -1;
        if (s == 0 && top_parent >= 0 && current_table_.Valid(top_parent)) {
          next_sib = current_table_.FirstChild[static_cast<std::size_t>(top_parent)];
          current_table_.FirstChild[static_cast<std::size_t>(top_parent)] = base_id;
        }
        current_table_.NextSibling.push_back(next_sib);
        current_table_.LWLuminosity.push_back(nd.lw_luminosity);
        current_table_.ValidFlag.push_back(1);
        current_table_.IsRankLocal.push_back(
            (hdr.owner_rank == MyProcessorNumber) ? nd.sub_is_rank_local : 0);
        current_table_.LeafPtr.push_back(nullptr);
      }
    }

    // If `tot_roots == 1` (all > leaf_thresh sources fell inside a single macro-cell on one rank),
    // populate a 1-node `current_arena_` root so legacy `SourceClusteringTree` consumers see the
    // valid root monopole on every rank!
    if (tot_roots == 1 && current_arena_.empty() && !current_table_.Empty()) {
      current_arena_.assign(1, SuperSourceEntry{});
      SuperSourceEntry &rt = current_arena_[0];
      rt.Position[0] = current_table_.PosX[0];
      rt.Position[1] = current_table_.PosY[0];
      rt.Position[2] = current_table_.PosZ[0];
      rt.LeafID = 0;
      rt.ClusteringRadius = current_table_.ClusteringRadius[0];
      rt.LWLuminosity = current_table_.LWLuminosity[0];
      current_table_.LeafPtr[0] = &rt;
    }

    // Bind local primary subtree emitters using this rank's global subtree slice offsets.
    const int my_hdr_off = hdr_displs[static_cast<std::size_t>(MyProcessorNumber)];
    for (std::size_t si = 0; si < loc_subtrees.size(); ++si) {
      const LocalSubtreeRecord &rec = loc_subtrees[si];
      const std::int32_t base_id =
          subtree_base_id[static_cast<std::size_t>(my_hdr_off + static_cast<int>(si))];
      const std::int32_t top_parent =
          root_top_sid[static_cast<std::size_t>(my_root_off + rec.root_proxy_ord)];
      for (std::size_t m = 0; m < rec.leaf_indices.size(); ++m) {
        const SuperSourceLeafInput &lf = loc_leaves[static_cast<std::size_t>(rec.leaf_indices[m])];
        if (lf.local_emitter_idx >= 0 &&
            static_cast<std::size_t>(lf.local_emitter_idx) < local_emitters.size()) {
          const std::int32_t sub_sid = rec.leaf_sub_sid[m];
          local_emitters[static_cast<std::size_t>(lf.local_emitter_idx)].super_source_id =
              (sub_sid >= 0) ? (base_id + sub_sid) : top_parent;
        }
      }
    }

    // Bind Tier-2 secondary replica mirror emitters (`em.owner_rank != MyProcessorNumber`) to the
    // exact global `SuperSourceID` assigned on `owner_rank`!
    if (tot_reps > 0) {
      for (CoalescedEmitter &em : local_emitters) {
        if (em.super_source_id >= 0) {
          continue;
        }
        for (const PackedRepBindingPOD &rb : all_reps) {
          if (rb.host_flat_id == em.host_flat_id && rb.pos[0] == em.pos[0] &&
              rb.pos[1] == em.pos[1] && rb.pos[2] == em.pos[2]) {
            if (rb.local_subtree_ord >= 0 && rb.owner_rank >= 0 &&
                rb.owner_rank < NumberOfProcessors) {
              const int gh =
                  hdr_displs[static_cast<std::size_t>(rb.owner_rank)] + rb.local_subtree_ord;
              const std::int32_t base_id = subtree_base_id[static_cast<std::size_t>(gh)];
              const std::int32_t top_p =
                  (rb.singleton_root_global_ord >= 0 && rb.singleton_root_global_ord < tot_roots)
                      ? root_top_sid[static_cast<std::size_t>(rb.singleton_root_global_ord)]
                      : -1;
              em.super_source_id = (rb.leaf_sub_sid >= 0) ? (base_id + rb.leaf_sub_sid) : top_p;
            } else if (rb.singleton_root_global_ord >= 0 &&
                       rb.singleton_root_global_ord < tot_roots) {
              em.super_source_id =
                  root_top_sid[static_cast<std::size_t>(rb.singleton_root_global_ord)];
            }
            break;
          }
        }
      }
    }
  } else
#endif  // USE_MPI
  {
    // Step 5: Exact global leaf gather (<= 16,384 global coalesced emitters, <= 900 KiB).
    std::vector<SuperSourceLeafInput> all_leaves;
#ifdef USE_MPI
    if (need_mpi_gather) {
      all_leaves.resize(static_cast<std::size_t>(glob_count));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<SuperSourceLeafInput>();
      const int loc_n = static_cast<int>(loc_leaves.size());
      MPI_Allgatherv(loc_n > 0 ? loc_leaves.data() : nullptr, loc_n, dt, all_leaves.data(),
                     rank_cnts.data(), rank_displs.data(), dt, MPI_COMM_WORLD);
    } else
#endif
    {
      all_leaves = loc_leaves;
    }

    std::vector<std::int32_t> leaf_sids;
    BuildFlatSuperSourceTable(all_leaves.data(), static_cast<int>(all_leaves.size()),
                              DomainLeftEdge, DomainRightEdge, RadiativeTransferPhotonMergeRadius,
                              enable_floor, MyProcessorNumber, current_table_, leaf_sids,
                              &current_arena_);

    for (std::size_t i = 0; i < all_leaves.size(); ++i) {
      const SuperSourceLeafInput &lf = all_leaves[i];
      if ((!emitters_are_rank_partitioned || lf.owner_rank == MyProcessorNumber) &&
          lf.local_emitter_idx >= 0 &&
          static_cast<std::size_t>(lf.local_emitter_idx) < local_emitters.size()) {
        local_emitters[static_cast<std::size_t>(lf.local_emitter_idx)].super_source_id =
            leaf_sids[i];
      }
    }
    // Bind any Tier-2 secondary replica mirror emitters (`em.owner_rank != MyProcessorNumber`) to
    // the exact `leaf_sids[i]` of their primary emitter!
    for (CoalescedEmitter &em : local_emitters) {
      if (em.super_source_id >= 0) {
        continue;
      }
      for (std::size_t i = 0; i < all_leaves.size(); ++i) {
        const SuperSourceLeafInput &lf = all_leaves[i];
        if (lf.host_flat_id == em.host_flat_id && lf.pos[0] == em.pos[0] &&
            lf.pos[1] == em.pos[1] && lf.pos[2] == em.pos[2]) {
          em.super_source_id = leaf_sids[i];
          break;
        }
      }
    }
  }

  // Step 6: Bind remaining emitters, legacy `RS->SuperSource` pointers, and carry-over photons.
  if (!current_table_.Empty()) {
    for (CoalescedEmitter &em : local_emitters) {
      if (em.super_source_id < 0) {
        em.super_source_id = FindLeafIDInTable(
            current_table_, em.pos, static_cast<enzo::Coord>(0), RadiativeTransferPhotonMergeRadius,
            DomainLeftEdge, DomainRightEdge, RadiativeTransferPeriodicBoundary != FALSE);
      }
    }
  }

  SourceClusteringTree = current_arena_.empty() ? nullptr : current_arena_.data();

  // Also bind raw `RadiationSourceEntry::SuperSource` pointers when `raw_inputs` is supplied
  // (preserves legacy `RS->SuperSource` compatibility for diagnostics and unit tests).
  if (raw_inputs != nullptr && !current_arena_.empty()) {
    for (const RawEmitterInput &ri : *raw_inputs) {
      if (ri.raw_rs != nullptr) {
        const std::int32_t sid = FindLeafIDInTable(
            current_table_, ri.pos, static_cast<enzo::Coord>(0), RadiativeTransferPhotonMergeRadius,
            DomainLeftEdge, DomainRightEdge, RadiativeTransferPeriodicBoundary != FALSE);
        ri.raw_rs->SuperSource = (sid >= 0 && static_cast<std::size_t>(sid) < current_arena_.size())
                                     ? &current_arena_[static_cast<std::size_t>(sid)]
                                     : nullptr;
      }
    }
  }

  ReassignCarryoverPhotons(LevelArray);
  save_cached_bindings();

  ++generation_;
  valid_ = true;
#endif  // TRANSFER
  return SUCCESS;
}

// Legacy bridge called by `CreateSourceClusteringTree(0, NULL, LevelArray)`. Indexes grids by
// level to resolve `host_dx`, filters `GlobalRadiationSources` to `CreationTime <= PhotonTime`
// (bypassed for `ProblemType == 50`), coalesces sub-cell emitters, and forces rebuild via
// `EnsureBuiltForSubstep`. Host-only; collective on `MPI_COMM_WORLD` when `ProblemType != 50`.
int SuperSourceManager::BuildFromGlobalRadiationSources(LevelHierarchyEntry *LevelArray[]) {
#ifdef TRANSFER
  if (GlobalRadiationSources == nullptr) {
    return SUCCESS;
  }

  // Build level grid array lookup when LevelArray is supplied so host_dx is known.
  std::vector<std::vector<grid *>> level_grids(MAX_DEPTH_OF_HIERARCHY);
  if (LevelArray != nullptr) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *t = LevelArray[l]; t != nullptr; t = t->NextGridThisLevel) {
        level_grids[static_cast<std::size_t>(l)].push_back(t->GridData);
      }
    }
  }

  std::vector<RawEmitterInput> raw_list;
  const Real phot_t_real = static_cast<Real>(PhotonTime);
  for (RadiationSourceEntry *rs = GlobalRadiationSources->NextSource; rs != nullptr;
       rs = rs->NextSource) {
    if (ProblemType != 50 && rs->CreationTime > phot_t_real) {
      continue;
    }
    grid *hg = nullptr;
    if (rs->GridLevel >= 0 && rs->GridLevel < MAX_DEPTH_OF_HIERARCHY && rs->GridID >= 0 &&
        static_cast<std::size_t>(rs->GridID) <
            level_grids[static_cast<std::size_t>(rs->GridLevel)].size()) {
      hg = level_grids[static_cast<std::size_t>(rs->GridLevel)]
                      [static_cast<std::size_t>(rs->GridID)];
    }
    raw_list.push_back(
        BuildRawEmitterFromRadiationSource(rs, hg, PhotonTime, dtPhoton, MyProcessorNumber));
  }

  std::vector<CoalescedEmitter> coalesced;
  CoalesceSubCellSources(raw_list, Beamed, RadiativeTransferSubCellSourceClustering != FALSE,
                         coalesced);
  return EnsureBuiltForSubstep(coalesced, &raw_list, nullptr, 0, LevelArray, /*force_rebuild=*/true,
                               /*emitters_are_rank_partitioned=*/(ProblemType != 50));
#else
  return SUCCESS;
#endif
}

// Returns a cached 128B-aligned device SoA view (`SuperSourceDeviceView`) of `current_table_`
// on `enzo::target::target_device()`, incurring zero H2D traffic on substeps 2..K_sub when
// `generation_` and device ID match. On miss, stages all 7 arrays in a pooled host slab,
// copies to a persistent `EnzoDevicePool` slab (`kRtFields`), and frees host staging.
enzo_rt::SuperSourceDeviceView SuperSourceManager::EnsureDeviceView() {
  if (current_table_.Empty()) {
    return enzo_rt::SuperSourceDeviceView{};
  }
  const int dev = enzo::target::target_device();
  if (d_ss_slab_ != nullptr && d_cached_gen_ == generation_ && d_cached_dev_ == dev) {
    return d_view_;
  }

  // Compute 128B-aligned SoA offsets within one contiguous device slab.
  const std::size_t ns = static_cast<std::size_t>(current_table_.Count());
  const std::size_t o_px = 0;
  const std::size_t o_py = enzo::staging::align128(o_px + ns * sizeof(enzo::Coord));
  const std::size_t o_pz = enzo::staging::align128(o_py + ns * sizeof(enzo::Coord));
  const std::size_t o_cr = enzo::staging::align128(o_pz + ns * sizeof(enzo::Coord));
  const std::size_t o_pi = enzo::staging::align128(o_cr + ns * sizeof(enzo::Real));
  const std::size_t o_va = enzo::staging::align128(o_pi + ns * sizeof(std::int32_t));
  const std::size_t o_rl = enzo::staging::align128(o_va + ns * sizeof(std::uint8_t));
  const std::size_t need_bytes = enzo::staging::align128(o_rl + ns * sizeof(std::uint8_t));

  // Reuse persistent device + pinned host staging slabs across RT substeps when capacity fits
  // (eliminating per-step pool alloc/free and synchronous memcpy_h2d stalls in zero -> moray).
  if (d_ss_slab_ == nullptr || h_ss_slab_ == nullptr || d_cached_dev_ != dev ||
      need_bytes > d_ss_cap_) {
    ReleaseDeviceView();
    const std::size_t alloc_bytes = enzo::staging::align128(need_bytes + need_bytes / 2u + 4096u);
    d_ss_slab_ = enzo::device_pool::alloc_device_slab(alloc_bytes);
    h_ss_slab_ = enzo::device_pool::alloc_host_slab(alloc_bytes);
    d_ss_cap_ = alloc_bytes;
  }
  d_ss_bytes_ = need_bytes;

#if defined(ENZO_GPU_GRAPHS)
  if (d_ss_busy_epoch_ != 0u && d_ss_busy_epoch_ == enzo::graph::current_sync_epoch()) {
    enzo::graph::sync_active_backend_if_dirty();
  }
#endif

  // Pack SoA arrays into persistent pinned host slab, deriving default validity/locality flags.
  char *hb = static_cast<char *>(h_ss_slab_);
  std::memcpy(hb + o_px, current_table_.PosX.data(), ns * sizeof(enzo::Coord));
  std::memcpy(hb + o_py, current_table_.PosY.data(), ns * sizeof(enzo::Coord));
  std::memcpy(hb + o_pz, current_table_.PosZ.data(), ns * sizeof(enzo::Coord));
  std::memcpy(hb + o_cr, current_table_.ClusteringRadius.data(), ns * sizeof(enzo::Real));
  std::memcpy(hb + o_pi, current_table_.ParentID.data(), ns * sizeof(std::int32_t));
  if (!current_table_.ValidFlag.empty()) {
    std::memcpy(hb + o_va, current_table_.ValidFlag.data(), ns * sizeof(std::uint8_t));
  } else {
    auto *hv = reinterpret_cast<std::uint8_t *>(hb + o_va);
    for (std::size_t s = 0; s < ns; ++s) {
      hv[s] = (current_table_.LeafPtr[s] != nullptr) ? 1 : 0;
    }
  }
  if (!current_table_.IsRankLocal.empty()) {
    std::memcpy(hb + o_rl, current_table_.IsRankLocal.data(), ns * sizeof(std::uint8_t));
  } else {
    std::memset(hb + o_rl, 0, ns * sizeof(std::uint8_t));
  }

  // Copy packed slab H2D asynchronously onto the active graph stream when available,
  // avoiding a blocking cuStreamSynchronize between rt_zero and Moray wavefront launch.
  bool uploaded_async = false;
#if defined(ENZO_GPU_GRAPHS)
  if (enzo::graph::async_pipeline_enabled()) {
    auto *be = enzo::graph::active_backend();
    if (be != nullptr && be->is_available() &&
        be->memcpy_h2d_async(d_ss_slab_, h_ss_slab_, d_ss_bytes_)) {
      uploaded_async = true;
      d_ss_busy_epoch_ = enzo::graph::current_sync_epoch();
    }
  }
#endif
  if (!uploaded_async) {
    enzo::device_pool::memcpy_h2d(d_ss_slab_, h_ss_slab_, d_ss_bytes_, 0,
                                  enzo::target::FieldGroupIndex::kRtFields);
    d_ss_busy_epoch_ = 0;
  }

  char *db = static_cast<char *>(d_ss_slab_);
  d_view_.PosX = reinterpret_cast<const enzo::Coord *>(db + o_px);
  d_view_.PosY = reinterpret_cast<const enzo::Coord *>(db + o_py);
  d_view_.PosZ = reinterpret_cast<const enzo::Coord *>(db + o_pz);
  d_view_.ClusteringRadius = reinterpret_cast<const enzo::Real *>(db + o_cr);
  d_view_.ParentID = reinterpret_cast<const std::int32_t *>(db + o_pi);
  d_view_.Valid = reinterpret_cast<const std::uint8_t *>(db + o_va);
  d_view_.IsRankLocal = reinterpret_cast<const std::uint8_t *>(db + o_rl);
  d_view_.count = static_cast<std::int32_t>(ns);
  d_cached_gen_ = generation_;
  d_cached_dev_ = dev;
  return d_view_;
}

// Frees the persistent `d_ss_slab_` device slab to `EnzoDevicePool` and resets cached
// generation, device index, and `d_view_` pointers. Host-only, noexcept.
void SuperSourceManager::ReleaseDeviceView() noexcept {
  if (d_ss_slab_ != nullptr) {
    enzo::device_pool::free_device_slab(d_ss_slab_, d_ss_cap_);
    d_ss_slab_ = nullptr;
  }
  if (h_ss_slab_ != nullptr) {
    enzo::device_pool::free_host_slab(h_ss_slab_, d_ss_cap_);
    h_ss_slab_ = nullptr;
  }
  d_ss_bytes_ = 0;
  d_ss_cap_ = 0;
  d_ss_busy_epoch_ = 0;
  d_cached_gen_ = 0;
  d_cached_dev_ = -1;
  d_view_ = enzo_rt::SuperSourceDeviceView{};
}

}  // namespace enzo::rt
