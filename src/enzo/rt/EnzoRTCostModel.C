/***********************************************************************
/
/  MORAY RADIATIVE TRANSFER SCALAR WORK PRIOR & 2-STATE KALMAN COST MODEL
/  (PR 12: perf/moray-rt-load-balancing)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "rt/EnzoRTCostModel.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "phys_constants.h"

namespace enzo::rt {

namespace {

// Computes minimum Euclidean distance (code length) from point `p` to AABB
// `[lo, hi]`. When `periodic_bc` is true and `dom_w != nullptr`, applies
// minimum-image periodic wrapping per axis using `dom_w[d]`.
inline double min_dist_point_to_box_3d(const enzo::Coord p[3], const enzo::Coord lo[3],
                                       const enzo::Coord hi[3], const enzo::Real dom_w[3],
                                       bool periodic_bc) noexcept {
  double d2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    const double pd = static_cast<double>(p[d]);
    const double lod = static_cast<double>(lo[d]);
    const double hid = static_cast<double>(hi[d]);
    double gap = 0.0;
    if (pd < lod) {
      gap = lod - pd;
    } else if (pd > hid) {
      gap = pd - hid;
    }
    if (periodic_bc && gap > 0.0 && dom_w != nullptr && dom_w[d] > enzo::Real(0)) {
      const double w = static_cast<double>(dom_w[d]);
      const double box_span = std::max(0.0, hid - lod);
      const double wrap_gap = std::max(0.0, w - box_span - gap);
      gap = std::min(gap, wrap_gap);
    }
    d2 += gap * gap;
  }
  return std::sqrt(d2);
}

// Updates a 1D zero-intercept Kalman slope `theta` [s/unit] and variance `var`
// from rank-aggregated regression moments `(sum_xy, sum_xx)`. Uses forgetting
// factor 0.85, clamps to `[min_theta, max_theta]`, and widens prediction
// variance on large innovations (`innov^2 > 6.25 * (p_pred + r_meas)`).
inline void update_1d_kalman_slope(double &theta, double &var, double sum_xy, double sum_xx,
                                   double min_theta, double max_theta,
                                   bool &initialized_io) noexcept {
  if (!(sum_xx > 0.0) || !(sum_xy >= 0.0) || !std::isfinite(sum_xx) || !std::isfinite(sum_xy)) {
    return;
  }
  const double z_obs = std::clamp(sum_xy / sum_xx, min_theta, max_theta);
  if (!initialized_io) {
    theta = z_obs;
    var = std::max(1.0e-18, 0.25 * theta * theta);
    initialized_io = true;
    return;
  }

  // Process noise + innovation-triggered jump adaptation for rapid regime shifts.
  const double q_proc = std::max(1.0e-20, 0.04 * theta * theta);
  const double r_meas = std::max(1.0e-20, 0.09 * std::max(theta, z_obs) * std::max(theta, z_obs));
  const double innov = z_obs - theta;
  double p_pred = var / 0.85 + q_proc;
  if (innov * innov > 6.25 * (p_pred + r_meas)) {
    p_pred = std::max(p_pred, 0.5 * innov * innov);
  }
  const double k_gain = p_pred / (p_pred + r_meas);
  theta = std::clamp(theta + k_gain * innov, min_theta, max_theta);
  var = std::max(1.0e-22, (1.0 - k_gain) * p_pred);
}

}  // namespace

bool IsDeterministicRTLB() noexcept {
  const char *env = std::getenv("ENZO_DETERMINISTIC_LB");
  return (env != nullptr && env[0] != '\0' && env[0] != '0');
}

// Purpose:
//   Predicts per-grid Moray ray-segment counts for the upcoming RT step as
//   work weights for ATPHR Tier-1/Tier-2 load balancing, blending observed
//   history with analytical birth and surrounding-shell priors.
//
// Analytical Model:
//   Starts from `n_rays0 = 12 * 4^l0` base HEALPix rays and split radius
//   `m_split0 = sqrt(n_rays0 / (4*pi*rpc))` [cells]. Inside `m_in =
//   min(half_chord_cells, r_merge_cells)`, near-field host work integrates
//   `n_rays0 * m0 + (4*pi/3) * rpc * (m_in^3 - m0^3)`. Outside a cluster's
//   merge sphere (`dist >= r_merge`), solid-angle merging caps each cluster to
//   one merged fan (`<= rpc * N_cells`), scaling up to 8x inside overlap zones.
//
// Algorithm Steps:
//   Step 1: Check for prior history and seed `out_pred_segments`.
//   Step 2: Add per-source near-field host floors and cluster by `cluster_id`.
//   Step 3: Normalize luminosity-weighted cluster centers of mass.
//   Step 4: On cold start only, add distance-bounded surrounding-shell estimates.
//
// Residency & Invariants:
//   Pure host routine (no MPI, OpenMP, or GPU calls). Deterministic for given
//   inputs. Uses `max` against observed prior counts to avoid double counting.
void EstimatePredictedRaySegments(const RTGridGeomPOD *grids, int num_grids,
                                  const std::uint64_t *prior_ray_segments,
                                  const std::uint8_t *prior_has_radiation,
                                  const RTSourcePriorPOD *sources, int num_sources,
                                  int initial_healpix_level, enzo::Real rays_per_cell,
                                  enzo::Coord max_ray_radius, const enzo::Real dom_width[3],
                                  bool periodic_bc, std::vector<double> &out_pred_segments) {
  out_pred_segments.assign(static_cast<std::size_t>(std::max(0, num_grids)), 0.0);
  if (num_grids <= 0 || grids == nullptr) {
    return;
  }

  const int l0 = std::clamp(initial_healpix_level, 0, 12);
  const double n_rays0 = static_cast<double>(std::int64_t(12) << (2 * l0));
  const double rpc = std::max(1.0, static_cast<double>(rays_per_cell));
  const double r_horizon =
      (max_ray_radius > static_cast<enzo::Coord>(0)) ? static_cast<double>(max_ray_radius) : 0.25;

  // Step 1: Check whether any active grid already has observed ray segments.
  bool any_prior_history = false;
  if (prior_ray_segments != nullptr) {
    for (int g = 0; g < num_grids; ++g) {
      if (prior_ray_segments[g] > 0) {
        any_prior_history = true;
        break;
      }
    }
  }

  // Seed with observed prior segment counts when present.
  if (prior_ray_segments != nullptr) {
    for (int g = 0; g < num_grids; ++g) {
      out_pred_segments[static_cast<std::size_t>(g)] = static_cast<double>(prior_ray_segments[g]);
    }
  }

  if (num_sources <= 0 || sources == nullptr) {
    return;
  }

  // Group sources by cluster_id (or individual index if unclustered) so far-field shells outside
  // a cluster's PauseRadius sphere saturate at ONE merged cluster fan (<= rpc * N_cells(g)).
  struct ClusterSummary {
    enzo::Coord com[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                          static_cast<enzo::Coord>(0)};
    double tot_lum = 0.0;
    double r_merge = 0.0;
    double min_host_dx = 1.0;
    int member_count = 0;
  };
  std::vector<ClusterSummary> clusters;
  std::unordered_map<int, int> cid_to_idx;
  clusters.reserve(static_cast<std::size_t>(num_sources));

  // Step 2: Near-field host-grid analytical floor (always active so newly
  // ignited star clusters with prior_ray_segments == 0 are visible to ATPHR).
  const double m_split0 = std::sqrt(n_rays0 / (4.0 * pi * rpc));
  for (int s = 0; s < num_sources; ++s) {
    const RTSourcePriorPOD &src = sources[s];
    if (!(src.lum_eff > 0.0) && num_sources > 1) {
      // Keep zero-ramped sources minimal unless sole active source.
    }
    const int hg = src.host_grid;
    double host_dx = 1.0;
    if (hg >= 0 && hg < num_grids) {
      const RTGridGeomPOD &gg = grids[hg];
      host_dx = std::max(1.0e-12, static_cast<double>(gg.dx));
      const double n_cells = static_cast<double>(gg.active_cells());
      const double half_chord_cells = std::max(1.0, 0.5 * std::cbrt(n_cells));
      const double r_merge_cells = (src.r_merge < enzo::Real(1.0e20))
                                       ? std::max(1.5, static_cast<double>(src.r_merge) / host_dx)
                                       : half_chord_cells;
      const double m_in = std::min(half_chord_cells, r_merge_cells);
      const double m0 = std::min(m_in, m_split0);
      const double seg_host =
          n_rays0 * m0 + (4.0 * pi / 3.0) * rpc * std::max(0.0, m_in * m_in * m_in - m0 * m0 * m0);
      // Accumulate hosted birth floor into temporary or take max with observed history.
      if (prior_ray_segments == nullptr || prior_ray_segments[hg] == 0) {
        out_pred_segments[static_cast<std::size_t>(hg)] += seg_host;
      } else {
        out_pred_segments[static_cast<std::size_t>(hg)] =
            std::max(out_pred_segments[static_cast<std::size_t>(hg)], seg_host);
      }
    }

    // Group sources sharing cluster_id; unclustered entries get unique negative keys.
    const int cid = (src.cluster_id >= 0) ? src.cluster_id : (-1 - s);
    auto it = cid_to_idx.find(cid);
    int cidx = -1;
    if (it == cid_to_idx.end()) {
      cidx = static_cast<int>(clusters.size());
      cid_to_idx.emplace(cid, cidx);
      ClusterSummary cs{};
      cs.min_host_dx = host_dx;
      clusters.push_back(cs);
    } else {
      cidx = it->second;
    }
    ClusterSummary &cs = clusters[static_cast<std::size_t>(cidx)];
    const double w = std::max(1.0e-30, src.lum_eff);
    for (int d = 0; d < 3; ++d) {
      cs.com[d] += static_cast<enzo::Coord>(w * static_cast<double>(src.pos[d]));
    }
    cs.tot_lum += w;
    if (src.r_merge < enzo::Real(1.0e20)) {
      cs.r_merge = std::max(cs.r_merge, static_cast<double>(src.r_merge));
    }
    cs.min_host_dx = std::min(cs.min_host_dx, host_dx);
    cs.member_count += 1;
  }

  // Step 3: Normalize luminosity-weighted cluster centers of mass.
  for (ClusterSummary &cs : clusters) {
    if (cs.tot_lum > 0.0) {
      const double inv_w = 1.0 / cs.tot_lum;
      for (int d = 0; d < 3; ++d) {
        cs.com[d] = static_cast<enzo::Coord>(static_cast<double>(cs.com[d]) * inv_w);
      }
    }
  }

  // Step 4: Cold-start surrounding-shell estimate when no prior history exists.
  // Outside each cluster's merge sphere (dist >= r_merge), solid-angle merging
  // caps the cluster's contribution to <= rpc * N_cells(g).
  if (!any_prior_history) {
    for (int g = 0; g < num_grids; ++g) {
      const RTGridGeomPOD &gg = grids[g];
      const double n_cells = static_cast<double>(gg.active_cells());
      const double g_dx = std::max(1.0e-12, static_cast<double>(gg.dx));
      const double box_rad = 0.5 * std::cbrt(n_cells) * g_dx;
      const bool had_rad = (prior_has_radiation != nullptr && prior_has_radiation[g] != 0);

      double shell_est = 0.0;
      for (const ClusterSummary &cs : clusters) {
        const double dist =
            min_dist_point_to_box_3d(cs.com, gg.left_edge, gg.right_edge, dom_width, periodic_bc);
        // On cold start without HasRadiation flags, bound initial shell radius conservatively around
        // each source cluster (~16 finest/local cells, capped by r_horizon) so cold IGM grids stay 0.
        const double eff_hor =
            had_rad ? r_horizon : std::min(r_horizon, std::max(16.0 * cs.min_host_dx, 4.0 * g_dx));
        if (dist > eff_hor) {
          continue;
        }
        const double r_eff = std::max(dist + box_rad, g_dx);
        const double solid_angle_frac =
            std::min(1.0, (n_cells * g_dx * g_dx) / (4.0 * pi * r_eff * r_eff));
        const double single_fan_segs = std::min(
            rpc * n_cells, std::max(n_rays0 * solid_angle_frac * std::cbrt(n_cells),
                                    rpc * n_cells * (eff_hor - dist) / std::max(eff_hor, g_dx)));
        if (cs.r_merge > 0.0 && dist > 0.0 && dist < cs.r_merge) {
          // Neighbor patch straddling inside merge sphere before rays combine at PauseRadius.
          const double overlap_frac = (cs.r_merge - dist) / cs.r_merge;
          const double mult =
              1.0 + overlap_frac * std::min(static_cast<double>(cs.member_count - 1), 7.0);
          shell_est += mult * single_fan_segs;
        } else {
          // Host patch (whose pre-merge near-field integral `sum seg_host` is already in
          // `out_pred_segments[g]`) or outer far-field patch (`dist >= r_merge`): add 1 merged fan!
          shell_est += single_fan_segs;
        }
      }
      if (prior_ray_segments == nullptr || prior_ray_segments[g] == 0) {
        out_pred_segments[static_cast<std::size_t>(g)] += shell_est;
      } else {
        out_pred_segments[static_cast<std::size_t>(g)] =
            std::max(out_pred_segments[static_cast<std::size_t>(g)], shell_est);
      }
    }
  }
}

// Resets Kalman cost slopes (`theta_seg_` [s/seg], `theta_cpl_` [s/cell]) and
// variances (50% relative std dev) to compiled CPU or GPU default priors.
void RTCostKalman::Reset(bool gpu_active) noexcept {
  theta_seg_ = gpu_active ? kDefaultThetaSegGpuSec : kDefaultThetaSegCpuSec;
  theta_cpl_ = gpu_active ? kDefaultThetaCplGpuSec : kDefaultThetaCplCpuSec;
  var_seg_ = 0.25 * theta_seg_ * theta_seg_;
  var_cpl_ = 0.25 * theta_cpl_ * theta_cpl_;
  updates_ = 0;
  initialized_ = false;
  last_gpu_active_ = gpu_active;
}

// Aggregates valid, finite rank timing samples into zero-intercept regression
// moments and updates `theta_seg_` [s/ray-segment] and `theta_cpl_`
// [s/coupled-cell]. Automatically calls `Reset` if `gpu_active` changes.
void RTCostKalman::UpdateFromRankSamples(const RTRankTimingSample *samples, int num_ranks,
                                         bool gpu_active) noexcept {
  if (samples == nullptr || num_ranks <= 0) {
    return;
  }
  if (gpu_active != last_gpu_active_) {
    Reset(gpu_active);
  }

  double sum_seg_xy = 0.0;
  double sum_seg_xx = 0.0;
  double sum_cpl_xy = 0.0;
  double sum_cpl_xx = 0.0;

  for (int r = 0; r < num_ranks; ++r) {
    const RTRankTimingSample &s = samples[r];
    if (s.sum_ray_segments > 0.0 && s.t_transport_sec > 0.0 && std::isfinite(s.sum_ray_segments) &&
        std::isfinite(s.t_transport_sec)) {
      sum_seg_xy += s.sum_ray_segments * s.t_transport_sec;
      sum_seg_xx += s.sum_ray_segments * s.sum_ray_segments;
    }
    if (s.sum_coupled_cells > 0.0 && s.t_coupled_sec > 0.0 && std::isfinite(s.sum_coupled_cells) &&
        std::isfinite(s.t_coupled_sec)) {
      sum_cpl_xy += s.sum_coupled_cells * s.t_coupled_sec;
      sum_cpl_xx += s.sum_coupled_cells * s.sum_coupled_cells;
    }
  }

  bool init_seg = initialized_;
  bool init_cpl = initialized_;
  update_1d_kalman_slope(theta_seg_, var_seg_, sum_seg_xy, sum_seg_xx, kMinThetaSegSec,
                         kMaxThetaSegSec, init_seg);
  update_1d_kalman_slope(theta_cpl_, var_cpl_, sum_cpl_xy, sum_cpl_xx, kMinThetaCplSec,
                         kMaxThetaCplSec, init_cpl);
  if (init_seg || init_cpl) {
    initialized_ = true;
    ++updates_;
  }
}

// Predicts Moray ray-transport wall time [s] for `pred_ray_segments`. Uses
// fixed default slopes when `deterministic` is true or `gpu_active` differs
// from the backend observed during the last Kalman update.
double RTCostKalman::PredictTransportSec(double pred_ray_segments, bool deterministic,
                                         bool gpu_active) const noexcept {
  if (!(pred_ray_segments > 0.0)) {
    return 0.0;
  }
  const double rate = deterministic
                          ? (gpu_active ? kDefaultThetaSegGpuSec : kDefaultThetaSegCpuSec)
                          : ((gpu_active == last_gpu_active_)
                                 ? theta_seg_
                                 : (gpu_active ? kDefaultThetaSegGpuSec : kDefaultThetaSegCpuSec));
  return rate * pred_ray_segments;
}

// Predicts coupled chemistry/heating wall time [s] for `active_cells` when both
// `coupled_enabled` and `has_radiation` are true. Uses fixed default slopes in
// deterministic mode or when `gpu_active` differs from `last_gpu_active_`.
double RTCostKalman::PredictCoupledSec(double active_cells, bool has_radiation,
                                       bool coupled_enabled, bool deterministic,
                                       bool gpu_active) const noexcept {
  if (!coupled_enabled || !has_radiation || !(active_cells > 0.0)) {
    return 0.0;
  }
  const double rate = deterministic
                          ? (gpu_active ? kDefaultThetaCplGpuSec : kDefaultThetaCplCpuSec)
                          : ((gpu_active == last_gpu_active_)
                                 ? theta_cpl_
                                 : (gpu_active ? kDefaultThetaCplGpuSec : kDefaultThetaCplCpuSec));
  return rate * active_cells;
}

RTCostKalman &GlobalRTCostKalman() noexcept {
  static RTCostKalman s_kalman;
  return s_kalman;
}

// Purpose:
//   Transfers per-grid `RTRaySegmentsLastStep` counts from `old_grids` onto
//   newly rebuilt `new_subgrids` during AMR regridding so RT load balancing
//   preserves ray-work history across hierarchy changes.
//
// Discretization & Rationale:
//   Computes volume-weighted overlap projection `sum_o segs_o * Vol(o & n) /
//   Vol(o)` rounded to nearest integer (threshold >= 0.5). Uses a
//   rank-independent 16^3 uniform spatial bin grid instead of
//   `FastSiblingLocator`, which skips remote-remote pairs and would break
//   rank-identical history when `RadiativeTransferLoadBalance > 0`.
//
// Algorithm Steps:
//   Step 1: Gather local old-grid segment counts; `MPI_Allreduce(MPI_MAX)` if LB active.
//   Step 2: Materialize positive-volume `OldPatchBox` entries with non-zero segments.
//   Step 3: Bin active old patches into the 16^3 uniform domain index.
//   Step 4: Accumulate stamp-deduplicated overlap fractions onto each new subgrid.
//
// Residency & Invariants:
//   Collective on `MPI_COMM_WORLD` when `USE_MPI`, `NumberOfProcessors > 1`,
//   and `RadiativeTransferLoadBalance > 0`. No-op without `TRANSFER` or when
//   `!RadiativeTransfer`. Produces identical inherited counts across all ranks.
void InheritRTRaySegmentsOnRebuild(LevelHierarchyEntry *old_grids,
                                   HierarchyEntry *const *new_subgrids, int num_subgrids,
                                   TopGridData *meta_data,
                                   [[maybe_unused]] ChainingMeshStructure &chaining_mesh) {
#ifdef TRANSFER
  if (!RadiativeTransfer || old_grids == nullptr || new_subgrids == nullptr || num_subgrids <= 0 ||
      meta_data == nullptr) {
    return;
  }

  struct OldPatchBox {
    double lo[3] = {0.0, 0.0, 0.0};
    double hi[3] = {0.0, 0.0, 0.0};
    double vol = 0.0;
    unsigned long long segs = 0ull;
  };

  // Step 1: Collect old-level grid pointers on this hierarchy level.
  const int ndim = std::clamp(meta_data->TopGridRank, 1, 3);
  std::vector<grid *> old_list;
  for (LevelHierarchyEntry *t = old_grids; t != nullptr; t = t->NextGridThisLevel) {
    if (t->GridData != nullptr) {
      old_list.push_back(t->GridData);
    }
  }
  const int n_old = static_cast<int>(old_list.size());
  if (n_old == 0) {
    return;
  }

  // Read rank-local RTRaySegmentsLastStep values before optional reduction.
  std::vector<unsigned long long> loc_segs(static_cast<std::size_t>(n_old), 0ull);
  unsigned long long any_loc = 0ull;
  for (int i = 0; i < n_old; ++i) {
    if (old_list[i]->ReturnProcessorNumber() == MyProcessorNumber) {
      const unsigned long long v =
          static_cast<unsigned long long>(old_list[i]->GetRTRaySegmentsLastStep());
      loc_segs[static_cast<std::size_t>(i)] = v;
      any_loc |= v;
    }
  }

  // Reduce global counts across ranks with MAX when RT load balancing is enabled.
  std::vector<unsigned long long> glb_segs;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    if (RadiativeTransferLoadBalance > 0) {
      glb_segs.assign(static_cast<std::size_t>(n_old), 0ull);
      MPI_Allreduce(loc_segs.data(), glb_segs.data(), n_old, MPI_UNSIGNED_LONG_LONG, MPI_MAX,
                    MPI_COMM_WORLD);
    } else {
      if (any_loc == 0ull) {
        return;
      }
      glb_segs.swap(loc_segs);
    }
  } else
#endif
  {
    if (any_loc == 0ull) {
      return;
    }
    glb_segs.swap(loc_segs);
  }

  // Step 2: Retain only old patches with non-zero ray segments and volume.
  std::vector<OldPatchBox> active_old;
  active_old.reserve(static_cast<std::size_t>(n_old));
  for (int i = 0; i < n_old; ++i) {
    const unsigned long long oseg = glb_segs[static_cast<std::size_t>(i)];
    if (oseg == 0ull) {
      continue;
    }
    int orank = ndim;
    int odims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT ole[MAX_DIMENSION] = {};
    FLOAT ore[MAX_DIMENSION] = {};
    old_list[i]->ReturnGridInfo(&orank, odims, ole, ore);
    OldPatchBox ob{};
    ob.vol = 1.0;
    for (int d = 0; d < ndim; ++d) {
      ob.lo[d] = static_cast<double>(ole[d]);
      ob.hi[d] = static_cast<double>(ore[d]);
      ob.vol *= std::max(0.0, ob.hi[d] - ob.lo[d]);
    }
    ob.segs = oseg;
    if (ob.vol > 0.0) {
      active_old.push_back(ob);
    }
  }
  if (active_old.empty()) {
    return;
  }

  // Step 3: Build rank-independent 16^3 uniform spatial grid index over
  // active_old (FastSiblingLocator intentionally skips remote-remote pairs),
  // yielding identical inherited counts across all ranks in O(N_old + N_new).
  constexpr int kBins = 16;
  constexpr int kTotalBins = kBins * kBins * kBins;
  double dom_lo[3] = {0.0, 0.0, 0.0};
  double inv_dom[3] = {1.0, 1.0, 1.0};
  for (int d = 0; d < 3; ++d) {
    dom_lo[d] = static_cast<double>(DomainLeftEdge[d]);
    const double span = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
    inv_dom[d] = (span > 0.0) ? (static_cast<double>(kBins) / span) : 1.0;
  }
  auto clamp_bin = [](double x, double lo, double scale) noexcept -> int {
    return std::clamp(static_cast<int>(std::floor((x - lo) * scale)), 0, kBins - 1);
  };

  // Insert each active patch into all touched bins (-1e-12 avoids right-edge spill).
  std::vector<std::vector<int>> bin_old(kTotalBins);
  for (int oi = 0; oi < static_cast<int>(active_old.size()); ++oi) {
    const OldPatchBox &ob = active_old[static_cast<std::size_t>(oi)];
    const int b0x = clamp_bin(ob.lo[0], dom_lo[0], inv_dom[0]);
    const int b1x = clamp_bin(ob.hi[0] - 1.0e-12, dom_lo[0], inv_dom[0]);
    const int b0y = (ndim > 1) ? clamp_bin(ob.lo[1], dom_lo[1], inv_dom[1]) : 0;
    const int b1y = (ndim > 1) ? clamp_bin(ob.hi[1] - 1.0e-12, dom_lo[1], inv_dom[1]) : 0;
    const int b0z = (ndim > 2) ? clamp_bin(ob.lo[2], dom_lo[2], inv_dom[2]) : 0;
    const int b1z = (ndim > 2) ? clamp_bin(ob.hi[2] - 1.0e-12, dom_lo[2], inv_dom[2]) : 0;
    for (int bz = b0z; bz <= b1z; ++bz) {
      for (int by = b0y; by <= b1y; ++by) {
        for (int bx = b0x; bx <= b1x; ++bx) {
          bin_old[(bz * kBins + by) * kBins + bx].push_back(oi);
        }
      }
    }
  }

  // Step 4: Project old-patch segment counts onto each new subgrid by overlap fraction.
  std::vector<int> seen_stamp(active_old.size(), -1);
  for (int sg = 0; sg < num_subgrids; ++sg) {
    grid *ng = new_subgrids[sg]->GridData;
    ng->SetRTRaySegmentsLastStep(0);
    int nrank = ndim;
    int ndims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT nle[MAX_DIMENSION] = {};
    FLOAT nre[MAX_DIMENSION] = {};
    ng->ReturnGridInfo(&nrank, ndims, nle, nre);

    const int b0x = clamp_bin(static_cast<double>(nle[0]), dom_lo[0], inv_dom[0]);
    const int b1x = clamp_bin(static_cast<double>(nre[0]) - 1.0e-12, dom_lo[0], inv_dom[0]);
    const int b0y = (ndim > 1) ? clamp_bin(static_cast<double>(nle[1]), dom_lo[1], inv_dom[1]) : 0;
    const int b1y =
        (ndim > 1) ? clamp_bin(static_cast<double>(nre[1]) - 1.0e-12, dom_lo[1], inv_dom[1]) : 0;
    const int b0z = (ndim > 2) ? clamp_bin(static_cast<double>(nle[2]), dom_lo[2], inv_dom[2]) : 0;
    const int b1z =
        (ndim > 2) ? clamp_bin(static_cast<double>(nre[2]) - 1.0e-12, dom_lo[2], inv_dom[2]) : 0;

    // Deduplicate patches spanning multiple bins via seen_stamp == sg.
    double accum = 0.0;
    for (int bz = b0z; bz <= b1z; ++bz) {
      for (int by = b0y; by <= b1y; ++by) {
        for (int bx = b0x; bx <= b1x; ++bx) {
          for (int oi : bin_old[(bz * kBins + by) * kBins + bx]) {
            if (seen_stamp[static_cast<std::size_t>(oi)] == sg) {
              continue;
            }
            seen_stamp[static_cast<std::size_t>(oi)] = sg;
            const OldPatchBox &ob = active_old[static_cast<std::size_t>(oi)];
            double ivol = 1.0;
            for (int d = 0; d < ndim; ++d) {
              const double lo = std::max(ob.lo[d], static_cast<double>(nle[d]));
              const double hi = std::min(ob.hi[d], static_cast<double>(nre[d]));
              if (hi <= lo) {
                ivol = 0.0;
                break;
              }
              ivol *= (hi - lo);
            }
            if (ivol > 0.0) {
              accum += static_cast<double>(ob.segs) * (ivol / ob.vol);
            }
          }
        }
      }
    }
    if (accum >= 0.5) {
      ng->SetRTRaySegmentsLastStep(static_cast<std::uint64_t>(std::llround(accum)));
    }
  }
#endif  // TRANSFER
}

}  // namespace enzo::rt
