/***********************************************************************
/
/  DISTRIBUTED BARNES-HUT LOCALLY ESSENTIAL TREE FOR OPTICALLY THIN LW / IR
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "RadiationSource.h"
#include "Star.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiCollectives.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "rt/DistributedSourceLET.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::rt {

namespace {

inline constexpr int kMaxLeafSources = 8;
inline constexpr int kTopTreeSummaryMaxDepth = 2;  // 1 + 8 + 64 = <= 73 nodes/rank
// Quadrupole safety multiplier: 3 * (R_max / d)^2 < 0.01 at s_node / d <= 0.25 => s_node = 4.5*R_max
inline constexpr double kMultipoleErrorScale = 4.5;

double calc_h2ii_sigma_cgs(Real energy_ev) noexcept {
  const double x = std::log(static_cast<double>(energy_ev) / 8.0);
  return 3.35485518 * std::pow(10.0, -0.93891875 * x * x) * std::exp(0.01176537 * x) * 1.0e-18;
}

double calc_ir_sigma_cgs(Real energy_ev) noexcept {
  const double x = static_cast<double>(energy_ev) / 0.74;
  return (x > 1.0) ? (3.486e-16 * std::pow(x - 1.0, 1.5) / std::pow(x, 3.11)) : 0.0;
}

// Wraps `x` into the half-open periodic interval `[left, right)` of span
// `width` (code coordinates); returns `x` unchanged when non-periodic.
// Guards against fmod rounding onto `right` by snapping back to `left`.
Coord wrap_domain_coord(Coord x, Coord left, Coord right, Coord width, bool periodic) noexcept {
  if (!periodic || width <= static_cast<Coord>(0)) {
    return x;
  }
  if (x >= left && x < right) {
    return x;
  }
  Coord rel = std::fmod(x - left, width);
  if (rel < static_cast<Coord>(0)) {
    rel += width;
  }
  Coord out = left + rel;
  if (out >= right) {
    out = left;
  }
  return out;
}

// Shifts `x` by at most one periodic domain `width` (code coordinates) so it
// lies within `[-width/2, +width/2]` of `anchor` for wrap-safe COM averaging.
Coord unwrap_near_anchor(Coord x, Coord anchor, Coord width, bool periodic) noexcept {
  if (!periodic || width <= static_cast<Coord>(0)) {
    return x;
  }
  const Coord diff = x - anchor;
  const Coord half = static_cast<Coord>(0.5) * width;
  if (diff > half) {
    return x - width;
  }
  if (diff < -half) {
    return x + width;
  }
  return x;
}

// Computes the squared minimum Euclidean distance (code length^2) from point
// `pt` to axis-aligned box `[bmin, bmax]`, applying single-image periodic
// wrapping along axes where `per[d]` is true and domain width `dw[d] > 0`.
// Axes with inverted bounds (`bmin[d] > bmax[d]`) are skipped as empty.
double min_periodic_dist_sq_point_box(const Coord pt[3], const Coord bmin[3], const Coord bmax[3],
                                      const Coord dw[3], const bool per[3]) noexcept {
  double r2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    if (bmin[d] > bmax[d]) {
      continue;
    }
    Coord dist = static_cast<Coord>(0);
    if (pt[d] < bmin[d]) {
      dist = bmin[d] - pt[d];
    } else if (pt[d] > bmax[d]) {
      dist = pt[d] - bmax[d];
    }
    if (per[d] && dist > static_cast<Coord>(0) && dw[d] > static_cast<Coord>(0)) {
      const Coord wrap1 = (pt[d] < bmin[d])
                              ? std::max(static_cast<Coord>(0), (pt[d] + dw[d]) - bmax[d])
                              : std::max(static_cast<Coord>(0), bmin[d] - (pt[d] - dw[d]));
      if (wrap1 < dist) {
        dist = wrap1;
      }
    }
    const double dd = static_cast<double>(dist);
    r2 += dd * dd;
  }
  return r2;
}

// Evaluates the Barnes-Hut opening criterion against box `[bmin, bmax]` across
// all active spectral bands: opens when `eff_size^2 > theta^2 * min_d2`, where
// `min_d2` is the minimum periodic squared distance from any active band COM
// (falling back to overall `com`). Zero-extent single points never open, and
// `theta <= 0` always opens multi-source nodes for exact summation.
bool should_open_multipole_bands(const LETBandMomentsPOD &m, const Coord bmin[3],
                                 const Coord bmax[3], const Coord dw[3], const bool per[3],
                                 Real theta) noexcept {
  if (m.eff_size <= static_cast<Real>(0)) {
    return false;  // Single point source (or coincident points): exact already!
  }
  if (theta <= static_cast<Real>(0)) {
    return true;  // theta == 0.0 => open all multi-source nodes to exact point sources!
  }
  double min_d2 = std::numeric_limits<double>::infinity();
  bool any_band = false;
  for (int b = 0; b < kNumLETBands; ++b) {
    if (m.band_r2[b] > 0.0) {
      min_d2 = std::min(min_d2, min_periodic_dist_sq_point_box(m.band_com[b], bmin, bmax, dw, per));
      any_band = true;
    }
  }
  if (!any_band) {
    min_d2 = min_periodic_dist_sq_point_box(m.com, bmin, bmax, dw, per);
  }
  if (min_d2 <= 0.0) {
    return true;
  }
  const double s = static_cast<double>(m.eff_size);
  const double th = static_cast<double>(theta);
  return (s * s) > (th * th * min_d2);
}

// Builds a zero-extent point-source moment bundle (`eff_size = 0`) at `pos`
// (code coordinates) with identical COM across all `kNumLETBands` bands.
inline LETBandMomentsPOD make_point_moments(const Coord pos[3],
                                            const double band_r2[kNumLETBands]) noexcept {
  LETBandMomentsPOD m{};
  for (int d = 0; d < 3; ++d) {
    m.com[d] = pos[d];
    for (int b = 0; b < kNumLETBands; ++b) {
      m.band_com[b][d] = pos[d];
    }
  }
  m.eff_size = static_cast<Real>(0.0);
  for (int b = 0; b < kNumLETBands; ++b) {
    m.band_r2[b] = band_r2[b];
  }
  return m;
}

struct TopTreeSummaryWirePOD {
  LETBandMomentsPOD moments;
  PINT single_sort_id;
  std::int32_t owner_rank;
  std::int32_t node_idx;
  std::int32_t children[8];  // indices within owner_rank's top-tree summary (-1 if absent)
  std::uint8_t is_terminal_in_full_tree;
  std::uint8_t pad[7];
};

struct SubtreeRequestWirePOD {
  std::int32_t node_idx;
  std::int32_t num_target_boxes;
  Real theta;
  Coord box_min[4][3];
  Coord box_max[4][3];
};

struct SubtreeReplyWirePOD {
  LETBandMomentsPOD moments;
  PINT sort_id;
  std::int32_t src_rank;
  std::int32_t src_ord;
};

struct Box3D {
  Coord lo[3];
  Coord hi[3];
};

// Clusters local grid AABBs into up to 4 tight bounding boxes (by octant of grid center)
// so periodic wrap-around domains never collapse to the whole box unless grids span all octants.
int build_local_target_boxes(grid *const *grids, int ngrids, Box3D out_boxes[4]) {
  if (grids == nullptr || ngrids <= 0) {
    return 0;
  }
  // Single-pass zero-allocation quadrant AABB accumulation (replaces 9k-element heap vector).
  const Coord mid0 = static_cast<Coord>(0.5) * (DomainLeftEdge[0] + DomainRightEdge[0]);
  const Coord mid1 = static_cast<Coord>(0.5) * (DomainLeftEdge[1] + DomainRightEdge[1]);
  Box3D small_raw[4];
  int raw_cnt = 0;
  Box3D quads[4];
  bool quad_used[4] = {false, false, false, false};
  for (int i = 0; i < ngrids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    Box3D b{};
    for (int d = 0; d < 3; ++d) {
      b.lo[d] = g->GetGridLeftEdge(d);
      b.hi[d] = g->GetGridRightEdge(d);
    }
    if (raw_cnt < 4) {
      small_raw[raw_cnt] = b;
    }
    ++raw_cnt;
    const Coord cx = static_cast<Coord>(0.5) * (b.lo[0] + b.hi[0]);
    const Coord cy = static_cast<Coord>(0.5) * (b.lo[1] + b.hi[1]);
    const int q = ((cx >= mid0) ? 1 : 0) | ((cy >= mid1) ? 2 : 0);
    if (!quad_used[q]) {
      quads[q] = b;
      quad_used[q] = true;
    } else {
      for (int d = 0; d < 3; ++d) {
        quads[q].lo[d] = std::min(quads[q].lo[d], b.lo[d]);
        quads[q].hi[d] = std::max(quads[q].hi[d], b.hi[d]);
      }
    }
  }
  if (raw_cnt == 0) {
    return 0;
  }
  if (raw_cnt <= 4) {
    for (int i = 0; i < raw_cnt; ++i) {
      out_boxes[i] = small_raw[i];
    }
    return raw_cnt;
  }
  int cnt = 0;
  for (int q = 0; q < 4; ++q) {
    if (quad_used[q]) {
      out_boxes[cnt++] = quads[q];
    }
  }
  return cnt;
}

#ifdef USE_MPI
// Returns true if multipole moments `m` must be opened for any of the `nboxes`
// rank-local target AABBs in `boxes` under periodic domain widths `dw`.
// Host-only helper used during MPI summary walking and NBX subtree serving.
bool should_open_for_box_set(const LETBandMomentsPOD &m, const Box3D *boxes, int nboxes,
                             const Coord dw[3], const bool per[3], Real theta) noexcept {
  if (m.eff_size <= static_cast<Real>(0)) {
    return false;
  }
  if (theta <= static_cast<Real>(0)) {
    return true;
  }
  if (nboxes <= 0) {
    return false;
  }
  for (int b = 0; b < nboxes; ++b) {
    if (should_open_multipole_bands(m, boxes[b].lo, boxes[b].hi, dw, per, theta)) {
      return true;
    }
  }
  return false;
}
#endif  // USE_MPI

}  // namespace

DistributedSourceLET &DistributedSourceLET::instance() noexcept {
  static DistributedSourceLET inst;
  return inst;
}

// Invalidates cached LET state and clears local, remote, and combined source
// buffers. Preserves `generation_` and `hierarchical_summary_min_ranks_`.
void DistributedSourceLET::clear() noexcept {
  valid_ = false;
  global_source_count_ = 0;
  global_has_ir_or_h2ii_ = false;
  global_has_fuv_ = false;
  cached_ot_mode_sig_ = 0;
  cached_num_target_boxes_ = -1;
  local_leaves_.clear();
  leaf_perm_.clear();
  local_nodes_.clear();
  remote_essential_nodes_.clear();
  combined_items_.clear();
  combined_perm_.clear();
  combined_nodes_.clear();
}

// Purpose:
//   Collects rank-local optically thin LW, H-, H2+, and FUV luminous sources
//   at `eval_photon_time` into `local_leaves_`, feeding both the local octree
//   and the distributed LET exchange inside `ensure_built`.
//
// Physics & Units:
//   Converts per-bin photon emission rates `q_s` [s^-1] at `eval_photon_time`
//   via `GetUnits` into `k * r^2` proxies at unit code radius: photo-rates
//   LW/H-/H2+ carry units [code_time^-1 * code_length^2] via `time_u / len_u^2`,
//   while FUV carries [erg s^-1 cm^-2 * code_length^2] via `erg_eV / (4*pi*len_u^2)`.
//   Bins are routed strictly by photon energy (< 5.6 eV IR, [5.6, 11.2) eV FUV,
//   [11.2, 13.6) eV LW), with legacy slot `lum[3]` added to LW when `nbins <= 3`.
//   `GlobalRadiationSources->Luminosity` is converted via `lconv = time_u / len_u^3`.
//
// Algorithm Steps:
//   Step 1: Compute unit conversion factors and active band-routing flags.
//   Step 2: Define band-accumulation and periodic-wrapping leaf emitters.
//   Step 3: Gather rank-local shining stars from `RankStarTable` (skip NSBinary).
//   Step 4: Gather active-particle entries from `GlobalRadiationSources`.
//   Step 5: Sort leaves canonically by `(sort_id, local_ord)` and re-index.
//
// Residency & Invariants:
//   Host-only mutation of `local_leaves_` with no MPI calls. Source positions
//   are wrapped into `[DomainLeftEdge, DomainRightEdge)` along periodic axes.
//   High-bit `sort_id` tags keep active particles ordered after regular stars
//   for deterministic summation order when `theta_lw == 0`.
void DistributedSourceLET::gather_local_luminous_sources(FLOAT eval_photon_time) {
  local_leaves_.clear();

  // Step 1: Resolve unit conversion factors at eval_photon_time and band flags.
  Real dens_u = 1, len_u = 1, temp_u = 1, time_u = 1, vel_u = 1;
  GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, eval_photon_time);

  const double len_u_d = static_cast<double>(len_u);
  const double len_u2 = len_u_d * len_u_d;
  const double unit_sigma_scale = static_cast<double>(time_u) / len_u2;
  const double h2i_sigma = sigmaH2I_LW * unit_sigma_scale;
  const double inv_4pi = 1.0 / (4.0 * pi);
  const double lconv = static_cast<double>(time_u) / (len_u2 * len_u_d);

  const bool want_ot_lw = enzo::rt::IsOpticallyThinLWActive();
  const bool want_ot_fuv = enzo::rt::IsOpticallyThinFUVActive();
  const bool ot_ir_bins = !enzo::rt::IsRayTracedIRActive();
  const bool ot_fuv_gas_bins =
      (MultiSpecies > 1) &&
      (want_ot_fuv || (!enzo::rt::IsRayTracedFUVActive() && RadiativeTransfer &&
                       RadiativeTransferOpticallyThinH2));
  const bool do_h2ii = (MultiSpecies > 1 && RadiativeTransferH2IIDiss == TRUE);

  // Step 2: Unified source-agnostic energy-band accumulator shared across
  // RankStarTable stars and ActiveParticle RadiationSourceEntry sources.
  // Bins are classified strictly by photon energy (< 5.6 eV IR, [5.6, 11.2) eV
  // FUV, [11.2, 13.6) eV LW) with no per-star-type special cases.
  auto accumulate_ot_spectrum_bands = [&](int n_bins, const Real *e_arr, const double *q_phot_s,
                                          double legacy_out_of_band_lw_q_s, bool allow_lw_h2ii,
                                          double band_out[kNumLETBands]) {
    for (int b = 0; b < kNumLETBands; ++b) {
      band_out[b] = 0.0;
    }
    for (int eb = 0; eb < n_bins; ++eb) {
      const Real e_ev = e_arr[eb];
      const double q_s = q_phot_s[eb];
      if (!(e_ev > static_cast<Real>(0.0)) || !(q_s > 0.0) ||
          e_ev >= static_cast<Real>(HI_ionizing_energy_eV)) {
        continue;
      }
      // Route sub-13.6 eV bins into LW, FUV, or IR photo-rate/flux moments.
      if (e_ev >= static_cast<Real>(LW_threshold_energy_eV)) {
        if (want_ot_lw) {
          band_out[kLETBandLW] += q_s * h2i_sigma * inv_4pi;
          if (do_h2ii && allow_lw_h2ii) {
            band_out[kLETBandH2II] += q_s * calc_h2ii_sigma_cgs(e_ev) * unit_sigma_scale * inv_4pi;
          }
        }
      } else if (e_ev >= static_cast<Real>(FUV_threshold_energy_eV)) {
        if (want_ot_fuv && len_u2 > 0.0) {
          const double l_fuv_erg_s = q_s * static_cast<double>(e_ev) * static_cast<double>(erg_eV);
          band_out[kLETBandFUV] += l_fuv_erg_s * inv_4pi / len_u2;
        }
        if (ot_fuv_gas_bins) {
          band_out[kLETBandHM] += q_s * calc_ir_sigma_cgs(e_ev) * unit_sigma_scale * inv_4pi;
          if (do_h2ii) {
            band_out[kLETBandH2II] += q_s * calc_h2ii_sigma_cgs(e_ev) * unit_sigma_scale * inv_4pi;
          }
        }
      } else if (ot_ir_bins) {
        band_out[kLETBandHM] += q_s * calc_ir_sigma_cgs(e_ev) * unit_sigma_scale * inv_4pi;
        if (do_h2ii) {
          band_out[kLETBandH2II] += q_s * calc_h2ii_sigma_cgs(e_ev) * unit_sigma_scale * inv_4pi;
        }
      }
    }
    // Include legacy out-of-band LW slot populated when nbins <= 3.
    if (want_ot_lw && legacy_out_of_band_lw_q_s > 0.0) {
      band_out[kLETBandLW] += legacy_out_of_band_lw_q_s * h2i_sigma * inv_4pi;
    }
  };

  // Emit a wrapped point leaf only if at least one active band is non-zero.
  auto emit_leaf_if_nonzero = [&](const Coord src_pos[3], const double band_r2[kNumLETBands],
                                  PINT sort_id) {
    if (!(band_r2[kLETBandLW] > 0.0 || band_r2[kLETBandHM] > 0.0 || band_r2[kLETBandH2II] > 0.0 ||
          band_r2[kLETBandFUV] > 0.0)) {
      return;
    }
    LocalPointLeaf lf{};
    for (int d = 0; d < 3; ++d) {
      lf.pos[d] =
          wrap_domain_coord(src_pos[d], DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d]);
    }
    for (int b = 0; b < kNumLETBands; ++b) {
      lf.band_r2[b] = band_r2[b];
    }
    lf.sort_id = sort_id;
    lf.local_ord = static_cast<std::int32_t>(local_leaves_.size());
    local_leaves_.push_back(lf);
  };

  // Step 3: Rank-local shining stars from RankStarTable.
  auto &star_tbl = enzo::particles::RankStarTable::instance();
  const int nstars = star_tbl.num_local_stars();
  double lum[MAX_ENERGY_BINS];
  Real energies[MAX_ENERGY_BINS];
  int nbins = 0;
  const bool allow_star_lw_h2ii = enzo::rt::IsOpticallyThinIRActive() || want_ot_fuv;
  for (int i = 0; i < nstars; ++i) {
    const auto &rec = star_tbl.records()[static_cast<std::size_t>(i)];
    if (rec.type == NSBinary || rec.type == -NSBinary) {
      continue;
    }
    Star s;
    star_tbl.record_to_star(i, s);
    if (!s.IsARadiationSource(eval_photon_time)) {
      continue;
    }
    for (int eb = 0; eb < MAX_ENERGY_BINS; ++eb) {
      energies[eb] = static_cast<Real>(0.0);
      lum[eb] = 0.0;
    }
    if (s.ComputePhotonRates(time_u, nbins, energies, lum) == FAIL) {
      ENZO_FAIL("DistributedSourceLET: Error in Star::ComputePhotonRates.\n");
    }
    const double out_of_band_lw = (nbins <= 3) ? lum[3] : 0.0;
    double band_r2[kNumLETBands] = {};
    accumulate_ot_spectrum_bands(nbins, energies, lum, out_of_band_lw,
                                 allow_star_lw_h2ii && (nbins > 3), band_r2);
    emit_leaf_if_nonzero(rec.pos, band_r2, rec.id);
  }

  // Step 4: Rank-local active-particle radiation sources.
  if (ProblemType != 50 && GlobalRadiationSources != NULL && lconv > 0.0) {
    std::int64_t ap_seq = 0;
    std::vector<double> ap_q_s;
    for (RadiationSourceEntry *rs = GlobalRadiationSources->NextSource; rs != NULL;
         rs = rs->NextSource, ++ap_seq) {
      if (!rs->IsActiveParticle) {
        continue;
      }
      const Real eval_t_real = static_cast<Real>(eval_photon_time);
      if (eval_t_real < rs->CreationTime ||
          eval_photon_time >
              static_cast<FLOAT>(rs->CreationTime) + static_cast<FLOAT>(rs->LifeTime) ||
          rs->EnergyBins <= 0) {
        continue;
      }
      ap_q_s.resize(static_cast<std::size_t>(rs->EnergyBins));
      const double tot_phot_s = static_cast<double>(rs->Luminosity) / lconv;
      for (int eb = 0; eb < rs->EnergyBins; ++eb) {
        ap_q_s[static_cast<std::size_t>(eb)] = static_cast<double>(rs->SED[eb]) * tot_phot_s;
      }
      double band_r2[kNumLETBands] = {};
      accumulate_ot_spectrum_bands(rs->EnergyBins, rs->Energy, ap_q_s.data(), 0.0, ot_ir_bins,
                                   band_r2);
      // High bit tag keeps AP sources deterministically ordered after regular stars.
      const PINT ap_id = (static_cast<PINT>(1) << 58) |
                         (static_cast<PINT>(MyProcessorNumber) << 32) | static_cast<PINT>(ap_seq);
      emit_leaf_if_nonzero(rs->Position, band_r2, ap_id);
    }
  }

  // Step 5: Canonical sort by (sort_id, local_ord) for deterministic traversal.
  if (local_leaves_.size() > 1) {
    std::sort(local_leaves_.begin(), local_leaves_.end(),
              [](const LocalPointLeaf &a, const LocalPointLeaf &b) {
                if (a.sort_id != b.sort_id) {
                  return a.sort_id < b.sort_id;
                }
                return a.local_ord < b.local_ord;
              });
    for (std::size_t i = 0; i < local_leaves_.size(); ++i) {
      local_leaves_[i].local_ord = static_cast<std::int32_t>(i);
    }
  }
}

// Purpose:
//   Recursively builds the rank-local flat Barnes-Hut octree in `local_nodes_`
//   over index slice `indices[begin..end)` inside cube `[box_c - box_h, box_c + box_h]`.
//
// Multipole Equations & Error Bound:
//   Unwraps leaf coordinates relative to `indices[begin]` for periodic-safe
//   band-weighted centroids `band_com[b]`. Forms the overall centroid `com` via
//   dimensionless normalized band shares `sum_b r2_i,b / r2_tot,b` so code
//   photo-rates and CGS FUV energy flux are never summed directly. Sets
//   `eff_size = kMultipoleErrorScale * max_{c,i} d_per(x_i, com_c)` (4.5 * R_max),
//   bounding quadrupole error below 1% at opening angle `theta_lw = 0.25`.
//
// Algorithm Steps:
//   Step 1: Reserve node slot and accumulate periodic-unwrapped band moments.
//   Step 2: Compute overall COM, wrap centroids, and evaluate `eff_size`.
//   Step 3: Terminate as leaf on `kMaxLeafSources`, `kMaxOctreeDepth`, or `eff_size == 0`.
//   Step 4: Histogram octants around `box_c` and stop degenerate chains at depth >= 14.
//   Step 5: Partition via `scratch` and recurse into non-empty child octants.
//
// Residency & Invariants:
//   Host-only builder. Child indices are written via `my_idx` after recursion
//   returns so `local_nodes_` reallocation never invalidates references.
std::int32_t DistributedSourceLET::build_octree_recursive(std::vector<int> &indices,
                                                          std::vector<int> &scratch, int begin,
                                                          int end, const Coord box_c[3],
                                                          const Coord box_h[3], int depth) {
  // Step 1: Reserve node slot and initialize bounding cube and leaf range.
  const std::int32_t my_idx = static_cast<std::int32_t>(local_nodes_.size());
  local_nodes_.emplace_back();

  LETLocalOctreeNode node{};
  for (int d = 0; d < 3; ++d) {
    node.box_center[d] = box_c[d];
    node.box_half[d] = box_h[d];
  }
  node.leaf_begin = begin;
  node.leaf_count = end - begin;
  node.depth = depth;

  const Coord anchor[3] = {local_leaves_[static_cast<std::size_t>(indices[begin])].pos[0],
                           local_leaves_[static_cast<std::size_t>(indices[begin])].pos[1],
                           local_leaves_[static_cast<std::size_t>(indices[begin])].pos[2]};
  double wx_band[kNumLETBands][3] = {};
  for (int i = begin; i < end; ++i) {
    const auto &lf = local_leaves_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    for (int b = 0; b < kNumLETBands; ++b) {
      node.moments.band_r2[b] += lf.band_r2[b];
    }
    for (int d = 0; d < 3; ++d) {
      const double up =
          static_cast<double>(unwrap_near_anchor(lf.pos[d], anchor[d], dom_w_[d], per_[d]));
      for (int b = 0; b < kNumLETBands; ++b) {
        wx_band[b][d] += lf.band_r2[b] * up;
      }
    }
  }
  // Step 2: Dimensionless normalized band-share weight for overall node COM
  // (never mixes code photo-rates with CGS FUV energy flux!).
  double w_tot = 0.0;
  double wx[3] = {0.0, 0.0, 0.0};
  for (int i = begin; i < end; ++i) {
    const auto &lf = local_leaves_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    double w_dimless = 0.0;
    for (int b = 0; b < kNumLETBands; ++b) {
      if (node.moments.band_r2[b] > 0.0) {
        w_dimless += lf.band_r2[b] / node.moments.band_r2[b];
      }
    }
    w_tot += w_dimless;
    for (int d = 0; d < 3; ++d) {
      const double up =
          static_cast<double>(unwrap_near_anchor(lf.pos[d], anchor[d], dom_w_[d], per_[d]));
      wx[d] += w_dimless * up;
    }
  }
  // Wrap overall and per-band centroids back into the periodic domain box.
  for (int d = 0; d < 3; ++d) {
    const Coord raw_c = (w_tot > 0.0) ? static_cast<Coord>(wx[d] / w_tot) : anchor[d];
    node.moments.com[d] =
        wrap_domain_coord(raw_c, DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d]);
    for (int b = 0; b < kNumLETBands; ++b) {
      node.moments.band_com[b][d] =
          (node.moments.band_r2[b] > 0.0)
              ? wrap_domain_coord(static_cast<Coord>(wx_band[b][d] / node.moments.band_r2[b]),
                                  DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d])
              : node.moments.com[d];
    }
  }

  // Evaluate minimum-image maximum radius across overall and per-band COMs.
  auto periodic_dist_sq = [&](const Coord a[3], const Coord b[3]) noexcept -> double {
    double r2 = 0.0;
    for (int d = 0; d < 3; ++d) {
      Coord dx = std::fabs(a[d] - b[d]);
      if (per_[d] && dom_w_[d] - dx < dx) {
        dx = dom_w_[d] - dx;
      }
      r2 += static_cast<double>(dx) * static_cast<double>(dx);
    }
    return r2;
  };

  double max_r2 = 0.0;
  for (int i = begin; i < end; ++i) {
    const auto &lf = local_leaves_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.moments.com));
    for (int b = 0; b < kNumLETBands; ++b) {
      if (lf.band_r2[b] > 0.0) {
        max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.moments.band_com[b]));
      }
    }
  }
  node.moments.eff_size = (end - begin <= 1 || max_r2 <= 0.0)
                              ? static_cast<Real>(0.0)
                              : static_cast<Real>(kMultipoleErrorScale * std::sqrt(max_r2));

  // Step 3: Terminate as a leaf at capacity, depth limit, or zero extent.
  if ((end - begin) <= kMaxLeafSources || depth >= kMaxOctreeDepth ||
      node.moments.eff_size <= static_cast<Real>(0.0)) {
    node.is_leaf = true;
    local_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  // Step 4: Count leaves per octant around box_c before prefix partitioning.
  node.is_leaf = false;
  int oct_cnt[8] = {};
  for (int i = begin; i < end; ++i) {
    const int li = indices[static_cast<std::size_t>(i)];
    const auto &lf = local_leaves_[static_cast<std::size_t>(li)];
    int oct = 0;
    if (lf.pos[0] >= box_c[0])
      oct |= 1;
    if (lf.pos[1] >= box_c[1])
      oct |= 2;
    if (lf.pos[2] >= box_c[2])
      oct |= 4;
    ++oct_cnt[oct];
  }

  // Compute contiguous per-octant output ranges within [begin, end).
  int oct_beg[8] = {};
  int oct_end[8] = {};
  int oct_cur[8] = {};
  int non_empty_octs = 0;
  int run = begin;
  for (int oct = 0; oct < 8; ++oct) {
    oct_beg[oct] = run;
    oct_cur[oct] = run;
    run += oct_cnt[oct];
    oct_end[oct] = run;
    if (oct_cnt[oct] > 0) {
      ++non_empty_octs;
    }
  }

  // If all points fell into the same octant at deep level, keep as a leaf to avoid degenerate
  // deep chains when N > kMaxLeafSources share sub-cell coordinates.
  if (non_empty_octs <= 1 && depth >= 14) {
    node.is_leaf = true;
    local_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  // Step 5: Scatter indices into octant buckets via scratch and recurse.
  for (int i = begin; i < end; ++i) {
    const int li = indices[static_cast<std::size_t>(i)];
    const auto &lf = local_leaves_[static_cast<std::size_t>(li)];
    int oct = 0;
    if (lf.pos[0] >= box_c[0])
      oct |= 1;
    if (lf.pos[1] >= box_c[1])
      oct |= 2;
    if (lf.pos[2] >= box_c[2])
      oct |= 4;
    scratch[static_cast<std::size_t>(oct_cur[oct]++)] = li;
  }
  for (int i = begin; i < end; ++i) {
    indices[static_cast<std::size_t>(i)] = scratch[static_cast<std::size_t>(i)];
  }

  local_nodes_[static_cast<std::size_t>(my_idx)] = node;
  for (int oct = 0; oct < 8; ++oct) {
    if (oct_end[oct] <= oct_beg[oct]) {
      continue;
    }
    Coord child_h[3] = {static_cast<Coord>(0.5) * box_h[0], static_cast<Coord>(0.5) * box_h[1],
                        static_cast<Coord>(0.5) * box_h[2]};
    Coord child_c[3] = {
        box_c[0] + ((oct & 1) ? child_h[0] : -child_h[0]),
        box_c[1] + ((oct & 2) ? child_h[1] : -child_h[1]),
        box_c[2] + ((oct & 4) ? child_h[2] : -child_h[2]),
    };
    const std::int32_t child_idx = build_octree_recursive(
        indices, scratch, oct_beg[oct], oct_end[oct], child_c, child_h, depth + 1);
    local_nodes_[static_cast<std::size_t>(my_idx)].children[oct] = child_idx;
  }
  return my_idx;
}

// Purpose:
//   Recursively builds the unified local + remote Barnes-Hut octree in
//   `combined_nodes_` over `combined_items_` once per `ensure_built` when
//   `theta_lw > 0`, enabling O(log N_src) pruning in `collect_for_box`.
//
// Multipole Equations & Error Bound:
//   Aggregates child `LETBandMomentsPOD` moments using periodic-unwrapped
//   band-weighted COMs and dimensionless overall COM shares. Bounds `eff_size`
//   via the triangle inequality: `max_r = max_i(d_per(com_i, com_node) +
//   eff_size_i / kMultipoleErrorScale)`, keeping a strict upper bound on all
//   underlying point-source radii across remote multipole subtrees.
//
// Algorithm Steps:
//   Step 1: Reserve node slot; single-item slices copy moments verbatim as leaves.
//   Step 2: Unwrap child centroids near the slice anchor and accumulate moments.
//   Step 3: Wrap centroids and compute the triangle-inequality `eff_size` bound.
//   Step 4: Terminate as leaf on `kMaxLeafSources`, `kMaxOctreeDepth`, or `eff_size == 0`.
//   Step 5: Partition by `com` octant via `scratch` and recurse into children.
//
// Residency & Invariants:
//   Host-only builder. Parent child links are written via `my_idx` after each
//   recursive call returns so vector reallocation cannot dangle references.
std::int32_t DistributedSourceLET::build_combined_octree_recursive(
    std::vector<int> &indices, std::vector<int> &scratch, int begin, int end, const Coord box_c[3],
    const Coord box_h[3], int depth) {
  // Step 1: Reserve node slot and initialize cube geometry and index range.
  const std::int32_t my_idx = static_cast<std::int32_t>(combined_nodes_.size());
  combined_nodes_.emplace_back();

  LETLocalOctreeNode node{};
  for (int d = 0; d < 3; ++d) {
    node.box_center[d] = box_c[d];
    node.box_half[d] = box_h[d];
  }
  node.leaf_begin = begin;
  node.leaf_count = end - begin;
  node.depth = depth;

  // Single-item leaf fast path preserves exact point or remote-node moments.
  if (end - begin == 1) {
    const auto &it = combined_items_[static_cast<std::size_t>(indices[begin])];
    node.moments = it.moments;
    node.is_leaf = true;
    combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  // Step 2: Anchor periodic unwrapping at the first item's centroids.
  const auto &first_it = combined_items_[static_cast<std::size_t>(indices[begin])];
  const Coord anchor[3] = {first_it.moments.com[0], first_it.moments.com[1],
                           first_it.moments.com[2]};
  Coord anchor_band[kNumLETBands][3] = {};
  for (int b = 0; b < kNumLETBands; ++b) {
    for (int d = 0; d < 3; ++d) {
      anchor_band[b][d] = first_it.moments.band_com[b][d];
    }
  }

  double wx_band[kNumLETBands][3] = {};
  for (int i = begin; i < end; ++i) {
    const auto &it =
        combined_items_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    for (int b = 0; b < kNumLETBands; ++b) {
      node.moments.band_r2[b] += it.moments.band_r2[b];
      if (it.moments.band_r2[b] > 0.0) {
        for (int d = 0; d < 3; ++d) {
          wx_band[b][d] += it.moments.band_r2[b] *
                           static_cast<double>(unwrap_near_anchor(
                               it.moments.band_com[b][d], anchor_band[b][d], dom_w_[d], per_[d]));
        }
      }
    }
  }
  // Combine dimensionless band-share weights so photo-rates and FUV never mix.
  double w_tot = 0.0;
  double wx[3] = {0.0, 0.0, 0.0};
  for (int i = begin; i < end; ++i) {
    const auto &it =
        combined_items_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    double w_dimless = 0.0;
    for (int b = 0; b < kNumLETBands; ++b) {
      if (node.moments.band_r2[b] > 0.0) {
        w_dimless += it.moments.band_r2[b] / node.moments.band_r2[b];
      }
    }
    w_tot += w_dimless;
    for (int d = 0; d < 3; ++d) {
      wx[d] += w_dimless * static_cast<double>(unwrap_near_anchor(it.moments.com[d], anchor[d],
                                                                  dom_w_[d], per_[d]));
    }
  }
  // Wrap overall and per-band centroids back into the periodic domain box.
  for (int d = 0; d < 3; ++d) {
    const Coord raw_c = (w_tot > 0.0) ? static_cast<Coord>(wx[d] / w_tot) : anchor[d];
    node.moments.com[d] =
        wrap_domain_coord(raw_c, DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d]);
    for (int b = 0; b < kNumLETBands; ++b) {
      node.moments.band_com[b][d] =
          (node.moments.band_r2[b] > 0.0)
              ? wrap_domain_coord(static_cast<Coord>(wx_band[b][d] / node.moments.band_r2[b]),
                                  DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d])
              : node.moments.com[d];
    }
  }

  // Step 3: Minimum-image distance squared for triangle-inequality radius bound.
  auto periodic_dist_sq = [&](const Coord a[3], const Coord b[3]) noexcept -> double {
    double r2 = 0.0;
    for (int d = 0; d < 3; ++d) {
      Coord dx = std::fabs(a[d] - b[d]);
      if (per_[d] && dom_w_[d] - dx < dx) {
        dx = dom_w_[d] - dx;
      }
      r2 += static_cast<double>(dx) * static_cast<double>(dx);
    }
    return r2;
  };

  // Triangle-inequality bound: every underlying point source inside child item `it` lies
  // within `it.eff_size / kMultipoleErrorScale` of `it.com_band`, so
  // `max_r = max_i( ||it.com_band - node.com_band||_2 + it.eff_size / kMultipoleErrorScale )`
  // strictly bounds the true maximum radius of all point sources in this combined node.
  const double inv_scale = 1.0 / kMultipoleErrorScale;
  double max_r = 0.0;
  for (int i = begin; i < end; ++i) {
    const auto &it =
        combined_items_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    const double r_it = static_cast<double>(it.moments.eff_size) * inv_scale;
    max_r = std::max(max_r, std::sqrt(periodic_dist_sq(it.moments.com, node.moments.com)) + r_it);
    for (int b = 0; b < kNumLETBands; ++b) {
      if (it.moments.band_r2[b] > 0.0) {
        max_r = std::max(
            max_r,
            std::sqrt(periodic_dist_sq(it.moments.band_com[b], node.moments.band_com[b])) + r_it);
      }
    }
  }
  node.moments.eff_size =
      (max_r <= 0.0) ? static_cast<Real>(0.0) : static_cast<Real>(kMultipoleErrorScale * max_r);

  // Step 4: Terminate as a leaf at capacity, depth limit, or zero extent.
  if ((end - begin) <= kMaxLeafSources || depth >= kMaxOctreeDepth ||
      node.moments.eff_size <= static_cast<Real>(0.0)) {
    node.is_leaf = true;
    combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  // Step 5: Histogram child items into octants around box_c.
  node.is_leaf = false;
  int oct_cnt[8] = {};
  for (int i = begin; i < end; ++i) {
    const int li = indices[static_cast<std::size_t>(i)];
    const auto &it = combined_items_[static_cast<std::size_t>(li)];
    int oct = 0;
    if (it.moments.com[0] >= box_c[0])
      oct |= 1;
    if (it.moments.com[1] >= box_c[1])
      oct |= 2;
    if (it.moments.com[2] >= box_c[2])
      oct |= 4;
    ++oct_cnt[oct];
  }

  // Compute contiguous per-octant output ranges within [begin, end).
  int oct_beg[8] = {};
  int oct_end[8] = {};
  int oct_cur[8] = {};
  int non_empty_octs = 0;
  int run = begin;
  for (int oct = 0; oct < 8; ++oct) {
    oct_beg[oct] = run;
    oct_cur[oct] = run;
    run += oct_cnt[oct];
    oct_end[oct] = run;
    if (oct_cnt[oct] > 0) {
      ++non_empty_octs;
    }
  }

  // Keep degenerate deep single-octant clusters as leaves to cap tree depth.
  if (non_empty_octs <= 1 && depth >= 14) {
    node.is_leaf = true;
    combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  // Scatter item indices into octant buckets using scratch buffer.
  for (int i = begin; i < end; ++i) {
    const int li = indices[static_cast<std::size_t>(i)];
    const auto &it = combined_items_[static_cast<std::size_t>(li)];
    int oct = 0;
    if (it.moments.com[0] >= box_c[0])
      oct |= 1;
    if (it.moments.com[1] >= box_c[1])
      oct |= 2;
    if (it.moments.com[2] >= box_c[2])
      oct |= 4;
    scratch[static_cast<std::size_t>(oct_cur[oct]++)] = li;
  }
  for (int i = begin; i < end; ++i) {
    indices[static_cast<std::size_t>(i)] = scratch[static_cast<std::size_t>(i)];
  }

  // Commit parent slot and recurse into each non-empty child octant.
  combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
  for (int oct = 0; oct < 8; ++oct) {
    if (oct_end[oct] <= oct_beg[oct]) {
      continue;
    }
    Coord child_h[3] = {static_cast<Coord>(0.5) * box_h[0], static_cast<Coord>(0.5) * box_h[1],
                        static_cast<Coord>(0.5) * box_h[2]};
    Coord child_c[3] = {
        box_c[0] + ((oct & 1) ? child_h[0] : -child_h[0]),
        box_c[1] + ((oct & 2) ? child_h[1] : -child_h[1]),
        box_c[2] + ((oct & 4) ? child_h[2] : -child_h[2]),
    };
    const std::int32_t child_idx = build_combined_octree_recursive(
        indices, scratch, oct_beg[oct], oct_end[oct], child_c, child_h, depth + 1);
    combined_nodes_[static_cast<std::size_t>(my_idx)].children[oct] = child_idx;
  }
  return my_idx;
}

// Convenience collective builder that gathers all rank-local grids from
// `LevelArray` and forwards them to `ensure_built` with
// `collective_exchange = true`. Must be called on all MPI ranks together.
int DistributedSourceLET::ensure_built_for_hierarchy(LevelHierarchyEntry *LevelArray[],
                                                     FLOAT eval_photon_time,
                                                     Real theta_lw_override) {
  std::vector<grid *> local_grids;
  if (LevelArray != nullptr) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
        if (cur->GridData != nullptr &&
            cur->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          local_grids.push_back(cur->GridData);
        }
      }
    }
  }
  return ensure_built(local_grids.empty() ? nullptr : local_grids.data(),
                      static_cast<int>(local_grids.size()), eval_photon_time, theta_lw_override,
                      /*collective_exchange=*/true);
}

// Purpose:
//   Builds or reuses this rank's Locally Essential Tree (LET) and unified
//   local + remote query structure for `local_eval_grids`, `eval_photon_time`,
//   and opening angle `theta_lw_override` (code-length / distance threshold).
//
// Exchange & Multipole Design:
//   Uses a single fused `MPI_Allgather` (4 ints/rank: cache hit, local leaf
//   count, IR/H2+ flag, and FUV flag) so cache validation, band presence, and
//   direct-leaf counts complete in one collective. When active sources total
//   <= 1024, ranks perform one direct `MPI_Allgatherv` of compact leaf PODs;
//   otherwise ranks exchange depth <= 2 top-tree summaries (<= 73 nodes/rank,
//   switching to hierarchical node-leader gather + intra-node `MPI_Bcast` at
//   `>= hierarchical_summary_min_ranks_`) and resolve opened remote subtrees
//   via one-round `SparseExchangeNBX` request/reply messaging.
//
// Algorithm Steps:
//   Step 1: Resolve `req_theta`, cluster target boxes, and check local cache.
//   Step 2: On local miss, refresh periodicity and gather rank-local leaves.
//   Step 3: Run fused 4-int `MPI_Allgather` for cache agreement & band flags.
//   Step 4: Build `local_nodes_` octree and exchange remote essential nodes.
//   Step 5: Build `combined_items_` (canonically sorted if theta == 0) or tree.
//   Step 6: Commit cache metadata and increment `generation_`.
//
// Residency & Invariants:
//   Collective on `MPI_COMM_WORLD` when `collective_exchange == true` and
//   `NumberOfProcessors > 1`. Host-only construction; queries (`collect_for_box`
//   and `collect_for_grid`) are thread-safe read-only after return. Canonical
//   `(sort_id, src_rank, src_ord)` sorting guarantees rank-count-invariant
//   exact summation when `theta_lw == 0`.
int DistributedSourceLET::ensure_built(grid *const *local_eval_grids, int num_local_eval_grids,
                                       FLOAT eval_photon_time, Real theta_lw_override,
                                       bool collective_exchange) {
  // Step 1: Resolve effective opening angle and cluster local grid AABBs.
  Real req_theta = (theta_lw_override >= static_cast<Real>(0.0))
                       ? theta_lw_override
                       : ResolveLWOpeningAngleFromEnv(RadiativeTransferLWOpeningAngle);
  req_theta = std::max(req_theta, static_cast<Real>(0.0));

  Box3D my_boxes[4];
  // Target bounding boxes are only consumed by multi-rank remote LET subtree exchange
  // when global_source_count > 1024 (direct-leaf Allgather gathers all leaves regardless
  // of target boxes!). Skip the 10k-grid serial AABB scan up front whenever the previous
  // build used direct-leaf mode (`global_source_count_ <= 1024`), computing lazily only if
  // global_source_count_ exceeds 1024 after the fused metadata Allgather.
  const bool need_target_boxes =
      (collective_exchange &&
       (NumberOfProcessors > 1 || NumberOfProcessors >= hierarchical_summary_min_ranks_));
  const bool defer_target_boxes =
      (need_target_boxes && valid_ && global_source_count_ > 0 && global_source_count_ <= 1024 &&
       NumberOfProcessors < hierarchical_summary_min_ranks_);
  bool target_boxes_built = !defer_target_boxes;
  int n_my_boxes =
      (need_target_boxes && !defer_target_boxes)
          ? build_local_target_boxes(local_eval_grids, num_local_eval_grids, my_boxes)
          : 0;
  bool boxes_match = defer_target_boxes ? true : (n_my_boxes == cached_num_target_boxes_);
  if (boxes_match && !defer_target_boxes) {
    for (int b = 0; b < n_my_boxes; ++b) {
      for (int d = 0; d < 3; ++d) {
        if (my_boxes[b].lo[d] != cached_target_boxes_[b].lo[d] ||
            my_boxes[b].hi[d] != cached_target_boxes_[b].hi[d]) {
          boxes_match = false;
          break;
        }
      }
      if (!boxes_match) {
        break;
      }
    }
  }

  // Compare cache epochs and target AABBs globally so all ranks agree.
  const std::uint64_t star_ep = enzo::stars::StarCacheEpoch();
  const std::uint64_t ap_ep = enzo::particles::RankActiveParticleTable::instance().epoch();
  const std::uint64_t ot_mode_sig = enzo::rt::OpticallyThinTransportModeSignature();

  int local_cache_hit = (valid_ && boxes_match && star_ep == cached_star_epoch_ &&
                         ap_ep == cached_ap_epoch_ && ot_mode_sig == cached_ot_mode_sig_ &&
                         eval_photon_time == cached_photon_time_ && req_theta == theta_lw_)
                            ? 1
                            : 0;

  // Step 2: Gather rank-local luminous sources BEFORE the single fused metadata Allgather
  // on local cache miss so cache validation, global source count, band flags, and direct-leaf
  // Allgatherv counts complete in ONE collective instead of three. When only eval_photon_time
  // or star/AP epochs advanced without changing any local luminous leaf bit-for-bit, promote
  // back to local_cache_hit = 1 to skip MPI_Allgatherv, octree rebuild, and GPU LET upload.
  if (local_cache_hit == 0) {
    const bool can_leaf_match =
        (valid_ && boxes_match && ot_mode_sig == cached_ot_mode_sig_ && req_theta == theta_lw_);
    std::vector<LocalPointLeaf> prev_leaves;
    if (can_leaf_match) {
      prev_leaves.swap(local_leaves_);
    }
    for (int d = 0; d < 3; ++d) {
      dom_w_[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per_[d] = (RadiativeTransferPeriodicBoundary != 0) && IsDomainPeriodicAxis(d);
    }
    gather_local_luminous_sources(eval_photon_time);
    if (can_leaf_match && local_leaves_.size() == prev_leaves.size()) {
      bool leaves_identical = true;
      for (std::size_t i = 0; i < local_leaves_.size(); ++i) {
        const LocalPointLeaf &a = local_leaves_[i];
        const LocalPointLeaf &b = prev_leaves[i];
        if (a.sort_id != b.sort_id || a.local_ord != b.local_ord || a.pos[0] != b.pos[0] ||
            a.pos[1] != b.pos[1] || a.pos[2] != b.pos[2] || a.band_r2[0] != b.band_r2[0] ||
            a.band_r2[1] != b.band_r2[1] || a.band_r2[2] != b.band_r2[2] ||
            a.band_r2[3] != b.band_r2[3]) {
          leaves_identical = false;
          break;
        }
      }
      if (leaves_identical) {
        local_cache_hit = 1;
      }
    }
  }

  // Scan local leaves to flag presence of IR/H2+ and FUV bands.
  int local_has_ir = 0;
  int local_has_fuv = 0;
  for (const auto &lf : local_leaves_) {
    if (lf.band_r2[kLETBandHM] > 0.0 || lf.band_r2[kLETBandH2II] > 0.0) {
      local_has_ir = 1;
    }
    if (lf.band_r2[kLETBandFUV] > 0.0) {
      local_has_fuv = 1;
    }
  }
  const int my_cnt = static_cast<int>(local_leaves_.size());
  std::vector<int> icnts;

  // Step 3: Fuse cache-hit check, per-rank leaf counts, active-band flags, and (for small
  // rank counts <= 16) up to 64 inline leaves per rank into ONE single MPI_Allgather,
  // eliminating the second MPI_Allgatherv collective on steady-state RT substeps.
#ifdef USE_MPI
  static_assert(kNumLETBands == 4, "DirectLeafWirePOD assumes 4 radiation bands");
  struct DirectLeafWirePOD {
    Coord pos[3];
    double band_r2[kNumLETBands];
    PINT sort_id;
    std::int32_t owner_rank;
    std::int32_t local_ord;
  };
  constexpr int kInlineLeafMax = 64;
  struct InlineMetaLeavesPOD {
    int meta[4];
    DirectLeafWirePOD leaves[kInlineLeafMax];
  };
  bool inline_leaves_complete = false;
  std::vector<InlineMetaLeavesPOD> all_inline_pkts;
  if (collective_exchange && NumberOfProcessors > 1) {
    int global_hit = 1;
    int glb_cnt = 0;
    int glb_ir = 0;
    int glb_fuv = 0;
    icnts.resize(static_cast<std::size_t>(NumberOfProcessors), 0);
    if (NumberOfProcessors <= 16) {
      InlineMetaLeavesPOD my_pkt{};
      my_pkt.meta[0] = local_cache_hit;
      my_pkt.meta[1] = my_cnt;
      my_pkt.meta[2] = local_has_ir;
      my_pkt.meta[3] = local_has_fuv;
      if (my_cnt > 0 && my_cnt <= kInlineLeafMax) {
        for (int i = 0; i < my_cnt; ++i) {
          const auto &lf = local_leaves_[static_cast<std::size_t>(i)];
          DirectLeafWirePOD &w = my_pkt.leaves[i];
          for (int d = 0; d < 3; ++d) {
            w.pos[d] = lf.pos[d];
          }
          for (int b = 0; b < kNumLETBands; ++b) {
            w.band_r2[b] = lf.band_r2[b];
          }
          w.sort_id = lf.sort_id;
          w.owner_rank = MyProcessorNumber;
          w.local_ord = lf.local_ord;
        }
      }
      const MPI_Datatype pkt_dt = enzo::mpi::contiguous_type<InlineMetaLeavesPOD>();
      all_inline_pkts.resize(static_cast<std::size_t>(NumberOfProcessors));
      MPI_Allgather(&my_pkt, 1, pkt_dt, all_inline_pkts.data(), 1, pkt_dt, MPI_COMM_WORLD);
      bool all_fit_inline = true;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        const auto &m = all_inline_pkts[static_cast<std::size_t>(r)].meta;
        if (m[0] == 0) {
          global_hit = 0;
        }
        icnts[static_cast<std::size_t>(r)] = m[1];
        glb_cnt += m[1];
        if (m[1] > kInlineLeafMax) {
          all_fit_inline = false;
        }
        if (m[2] != 0) {
          glb_ir = 1;
        }
        if (m[3] != 0) {
          glb_fuv = 1;
        }
      }
      inline_leaves_complete = all_fit_inline && (glb_cnt > 0) && (glb_cnt <= 1024);
    } else {
      int my_meta[4] = {local_cache_hit, my_cnt, local_has_ir, local_has_fuv};
      std::vector<int> all_meta(static_cast<std::size_t>(NumberOfProcessors) * 4u, 0);
      MPI_Allgather(my_meta, 4, MPI_INT, all_meta.data(), 4, MPI_INT, MPI_COMM_WORLD);
      for (int r = 0; r < NumberOfProcessors; ++r) {
        const std::size_t base = static_cast<std::size_t>(r) * 4u;
        if (all_meta[base] == 0) {
          global_hit = 0;
        }
        icnts[static_cast<std::size_t>(r)] = all_meta[base + 1u];
        glb_cnt += all_meta[base + 1u];
        if (all_meta[base + 2u] != 0) {
          glb_ir = 1;
        }
        if (all_meta[base + 3u] != 0) {
          glb_fuv = 1;
        }
      }
    }
    if (global_hit != 0) {
      cached_star_epoch_ = star_ep;
      cached_ap_epoch_ = ap_ep;
      cached_photon_time_ = eval_photon_time;
      return SUCCESS;
    }
    global_source_count_ = glb_cnt;
    global_has_ir_or_h2ii_ = (glb_ir != 0);
    global_has_fuv_ = (glb_fuv != 0);
  } else
#endif
  {
    if (local_cache_hit != 0) {
      cached_star_epoch_ = star_ep;
      cached_ap_epoch_ = ap_ep;
      cached_photon_time_ = eval_photon_time;
      return SUCCESS;
    }
    global_source_count_ = my_cnt;
    global_has_ir_or_h2ii_ = (local_has_ir != 0);
    global_has_fuv_ = (local_has_fuv != 0);
  }

  // Step 4: Build local octree ONLY when the >1024-source top-tree summary exchange needs it,
  // and exchange remote essential leaves/nodes across MPI ranks.
#ifdef USE_MPI
  const bool use_direct_leaf_allgather = (collective_exchange && NumberOfProcessors > 1 &&
                                          global_source_count_ > 0 && global_source_count_ <= 1024);
  const bool need_local_octree =
      (collective_exchange && NumberOfProcessors > 1 && global_source_count_ > 1024);
#else
  const bool need_local_octree = false;
#endif
  if (need_local_octree && (local_cache_hit == 0 || local_nodes_.empty())) {
    // Enclose local leaves in a slightly padded root cube for local octree build.
    local_nodes_.clear();
    leaf_perm_.resize(local_leaves_.size());
    for (std::size_t i = 0; i < local_leaves_.size(); ++i) {
      leaf_perm_[i] = static_cast<int>(i);
    }
    if (!local_leaves_.empty()) {
      Coord lo_min[3] = {local_leaves_[0].pos[0], local_leaves_[0].pos[1], local_leaves_[0].pos[2]};
      Coord hi_max[3] = {local_leaves_[0].pos[0], local_leaves_[0].pos[1], local_leaves_[0].pos[2]};
      for (std::size_t i = 1; i < local_leaves_.size(); ++i) {
        for (int d = 0; d < 3; ++d) {
          lo_min[d] = std::min(lo_min[d], local_leaves_[i].pos[d]);
          hi_max[d] = std::max(hi_max[d], local_leaves_[i].pos[d]);
        }
      }
      Coord max_span = static_cast<Coord>(1.0e-12);
      for (int d = 0; d < 3; ++d) {
        max_span = std::max(max_span, hi_max[d] - lo_min[d]);
      }
      const Coord half_cube = static_cast<Coord>(0.500001) * max_span;
      Coord root_c[3];
      Coord root_h[3];
      for (int d = 0; d < 3; ++d) {
        root_c[d] = static_cast<Coord>(0.5) * (lo_min[d] + hi_max[d]);
        root_h[d] = half_cube;
      }
      std::vector<int> scratch(local_leaves_.size());
      local_nodes_.reserve(local_leaves_.size() * 2);
      build_octree_recursive(leaf_perm_, scratch, 0, static_cast<int>(local_leaves_.size()), root_c,
                             root_h, 0);
    }
  }
  remote_essential_nodes_.clear();

#ifdef USE_MPI
  if (use_direct_leaf_allgather) {
    if (inline_leaves_complete) {
      remote_essential_nodes_.reserve(static_cast<std::size_t>(global_source_count_));
      for (int r = 0; r < NumberOfProcessors; ++r) {
        if (r == MyProcessorNumber) {
          continue;
        }
        const int rcnt = icnts[static_cast<std::size_t>(r)];
        const auto &pkt = all_inline_pkts[static_cast<std::size_t>(r)];
        for (int i = 0; i < rcnt; ++i) {
          const auto &sw = pkt.leaves[i];
          LETRemoteNode rn{};
          rn.moments = make_point_moments(sw.pos, sw.band_r2);
          rn.sort_id = sw.sort_id;
          rn.src_rank = sw.owner_rank;
          rn.src_ord = sw.local_ord;
          remote_essential_nodes_.push_back(rn);
        }
      }
    } else {
      std::vector<DirectLeafWirePOD> my_wire(static_cast<std::size_t>(my_cnt));
      for (int i = 0; i < my_cnt; ++i) {
        const auto &lf = local_leaves_[static_cast<std::size_t>(i)];
        DirectLeafWirePOD w{};
        for (int d = 0; d < 3; ++d) {
          w.pos[d] = lf.pos[d];
        }
        for (int b = 0; b < kNumLETBands; ++b) {
          w.band_r2[b] = lf.band_r2[b];
        }
        w.sort_id = lf.sort_id;
        w.owner_rank = MyProcessorNumber;
        w.local_ord = lf.local_ord;
        my_wire[static_cast<std::size_t>(i)] = w;
      }
      // Gather wire-packed leaves from every rank using counts from the fused Allgather,
      // retaining only non-local entries with exact sort_id/owner_rank for deterministic theta=0.
      const MPI_Datatype leaf_dt = enzo::mpi::contiguous_type<DirectLeafWirePOD>();
      std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
      int glb_tot = 0;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        displs[static_cast<std::size_t>(r)] = glb_tot;
        glb_tot += icnts[static_cast<std::size_t>(r)];
      }
      if (glb_tot > 0) {
        std::vector<DirectLeafWirePOD> all_wire(static_cast<std::size_t>(glb_tot));
        MPI_Allgatherv(my_cnt > 0 ? my_wire.data() : nullptr, my_cnt, leaf_dt, all_wire.data(),
                       icnts.data(), displs.data(), leaf_dt, MPI_COMM_WORLD);
        remote_essential_nodes_.reserve(static_cast<std::size_t>(glb_tot));
        for (const auto &sw : all_wire) {
          if (sw.owner_rank == MyProcessorNumber) {
            continue;
          }
          LETRemoteNode rn{};
          rn.moments = make_point_moments(sw.pos, sw.band_r2);
          rn.sort_id = sw.sort_id;
          rn.src_rank = sw.owner_rank;
          rn.src_ord = sw.local_ord;
          remote_essential_nodes_.push_back(rn);
        }
      }
    }
  } else if (collective_exchange && NumberOfProcessors > 1 && global_source_count_ > 0) {
    if (!target_boxes_built) {
      n_my_boxes = build_local_target_boxes(local_eval_grids, num_local_eval_grids, my_boxes);
      target_boxes_built = true;
    }
    // 1. Export compact depth <= 2 top-tree summary (<= 73 nodes per rank).
    std::vector<TopTreeSummaryWirePOD> my_summary;
    if (!local_nodes_.empty()) {
      std::vector<int> full_to_sum(local_nodes_.size(), -1);
      auto emit_summary = [&](auto &&self, std::int32_t nidx) -> std::int32_t {
        const auto &nd = local_nodes_[static_cast<std::size_t>(nidx)];
        const std::int32_t sidx = static_cast<std::int32_t>(my_summary.size());
        full_to_sum[static_cast<std::size_t>(nidx)] = sidx;
        TopTreeSummaryWirePOD w{};
        w.moments = nd.moments;
        w.single_sort_id =
            (nd.leaf_count == 1)
                ? local_leaves_[static_cast<std::size_t>(
                                    leaf_perm_[static_cast<std::size_t>(nd.leaf_begin)])]
                      .sort_id
                : static_cast<PINT>(-1);
        w.owner_rank = MyProcessorNumber;
        w.node_idx = nidx;
        for (int c = 0; c < 8; ++c) {
          w.children[c] = -1;
        }
        w.is_terminal_in_full_tree =
            (nd.leaf_count <= 1 || nd.moments.eff_size <= Real(0.0)) ? 1U : 0U;
        my_summary.push_back(w);
        if (!nd.is_leaf && nd.depth < kTopTreeSummaryMaxDepth) {
          for (int c = 0; c < 8; ++c) {
            if (nd.children[c] >= 0) {
              const std::int32_t cs = self(self, nd.children[c]);
              my_summary[static_cast<std::size_t>(sidx)].children[c] = cs;
            }
          }
        }
        return sidx;
      };
      emit_summary(emit_summary, 0);
    }

    // Exchange top-tree summaries across ranks (hierarchical node-leader gather + node bcast
    // when NumberOfProcessors > 256 so MPI_COMM_WORLD never runs an O(P) Allgatherv at scale).
    std::vector<TopTreeSummaryWirePOD> all_summaries;
    std::vector<int> rank_sum_offset(static_cast<std::size_t>(NumberOfProcessors + 1), 0);
    const MPI_Datatype sum_dt = enzo::mpi::contiguous_type<TopTreeSummaryWirePOD>();

    auto &topo = enzo::mpi::Topology::ensure_initialized();
    const bool use_hierarchical_summary =
        (NumberOfProcessors >= hierarchical_summary_min_ranks_) &&
        (topo.node_comm() != MPI_COMM_NULL) &&
        (topo.num_nodes() > 1 || hierarchical_summary_min_ranks_ <= 256);
    if (use_hierarchical_summary) {
      // Stage A: Gather per-rank summaries within each shared-memory node onto node_rank == 0.
      const int nsz = topo.node_size();
      const int my_cnt = static_cast<int>(my_summary.size());
      std::vector<int> node_cnts(static_cast<std::size_t>(nsz), 0);
      MPI_Gather(&my_cnt, 1, MPI_INT, node_cnts.data(), 1, MPI_INT, 0, topo.node_comm());
      std::vector<int> node_disp(static_cast<std::size_t>(nsz), 0);
      int node_tot = 0;
      if (topo.node_rank() == 0) {
        for (int i = 0; i < nsz; ++i) {
          node_disp[static_cast<std::size_t>(i)] = node_tot;
          node_tot += node_cnts[static_cast<std::size_t>(i)];
        }
      }
      std::vector<TopTreeSummaryWirePOD> node_buf(static_cast<std::size_t>(node_tot));
      MPI_Gatherv(my_cnt > 0 ? my_summary.data() : nullptr, my_cnt, sum_dt,
                  node_tot > 0 ? node_buf.data() : nullptr, node_cnts.data(), node_disp.data(),
                  sum_dt, 0, topo.node_comm());

      // Stage B: Exchange node_buf across node leaders only!
      int glb_tot = 0;
      if (topo.node_rank() == 0 && topo.node_leader_comm() != MPI_COMM_NULL) {
        const int nnodes = topo.num_nodes();
        std::vector<int> ldr_cnts(static_cast<std::size_t>(nnodes), 0);
        MPI_Allgather(&node_tot, 1, MPI_INT, ldr_cnts.data(), 1, MPI_INT, topo.node_leader_comm());
        std::vector<int> ldr_disp(static_cast<std::size_t>(nnodes), 0);
        for (int i = 0; i < nnodes; ++i) {
          ldr_disp[static_cast<std::size_t>(i)] = glb_tot;
          glb_tot += ldr_cnts[static_cast<std::size_t>(i)];
        }
        all_summaries.resize(static_cast<std::size_t>(glb_tot));
        if (glb_tot > 0) {
          MPI_Allgatherv(node_tot > 0 ? node_buf.data() : nullptr, node_tot, sum_dt,
                         all_summaries.data(), ldr_cnts.data(), ldr_disp.data(), sum_dt,
                         topo.node_leader_comm());
        }
      }

      // Stage C: Broadcast within shared-memory node_comm.
      MPI_Bcast(&glb_tot, 1, MPI_INT, 0, topo.node_comm());
      if (topo.node_rank() != 0) {
        all_summaries.resize(static_cast<std::size_t>(glb_tot));
      }
      if (glb_tot > 0) {
        MPI_Bcast(all_summaries.data(), glb_tot, sum_dt, 0, topo.node_comm());
      }

      // Group summaries by owner_rank so rank_sum_offset[r..r+1) indexes rank r's summary slice.
      std::vector<int> per_rank_cnt(static_cast<std::size_t>(NumberOfProcessors), 0);
      for (const auto &w : all_summaries) {
        if (w.owner_rank >= 0 && w.owner_rank < NumberOfProcessors) {
          ++per_rank_cnt[static_cast<std::size_t>(w.owner_rank)];
        }
      }
      for (int r = 0; r < NumberOfProcessors; ++r) {
        rank_sum_offset[static_cast<std::size_t>(r + 1)] =
            rank_sum_offset[static_cast<std::size_t>(r)] +
            per_rank_cnt[static_cast<std::size_t>(r)];
      }
      // Reorder gathered summaries by owner_rank for slice indexing.
      std::vector<int> cursor = rank_sum_offset;
      std::vector<TopTreeSummaryWirePOD> ordered(
          static_cast<std::size_t>(rank_sum_offset[static_cast<std::size_t>(NumberOfProcessors)]));
      for (const auto &w : all_summaries) {
        if (w.owner_rank >= 0 && w.owner_rank < NumberOfProcessors) {
          const int pos = cursor[static_cast<std::size_t>(w.owner_rank)]++;
          ordered[static_cast<std::size_t>(pos)] = w;
        }
      }
      all_summaries.swap(ordered);
    } else {
      // Flat AsyncAllgather + Allgatherv summary exchange for smaller rank counts.
      const std::int32_t my_cnt = static_cast<std::int32_t>(my_summary.size());
      std::vector<std::int32_t> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      enzo::mpi::AsyncAllgather<std::int32_t> ag;
      ag.start(&my_cnt, 1, cnts.data(), MPI_COMM_WORLD);
      ag.wait();

      // Build per-rank displacement offsets and gather summary payloads.
      std::vector<int> icnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
      int glb_tot = 0;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        icnts[static_cast<std::size_t>(r)] = static_cast<int>(cnts[static_cast<std::size_t>(r)]);
        displs[static_cast<std::size_t>(r)] = glb_tot;
        rank_sum_offset[static_cast<std::size_t>(r)] = glb_tot;
        glb_tot += icnts[static_cast<std::size_t>(r)];
      }
      rank_sum_offset[static_cast<std::size_t>(NumberOfProcessors)] = glb_tot;
      if (glb_tot > 0) {
        all_summaries.resize(static_cast<std::size_t>(glb_tot));
        MPI_Allgatherv(my_cnt > 0 ? my_summary.data() : nullptr, static_cast<int>(my_cnt), sum_dt,
                       all_summaries.data(), icnts.data(), displs.data(), sum_dt, MPI_COMM_WORLD);
      }
    }

    // 2. Walk every remote rank's top-tree summary against this rank's local grid boxes;
    //    accept closed far-field top-tree nodes immediately, and request deeper subtrees via NBX!
    std::map<int, std::vector<SubtreeRequestWirePOD>> req_sends;

    if (n_my_boxes > 0) {
      for (int r = 0; r < NumberOfProcessors; ++r) {
        if (r == MyProcessorNumber) {
          continue;
        }
        const int base = rank_sum_offset[static_cast<std::size_t>(r)];
        const int end = rank_sum_offset[static_cast<std::size_t>(r + 1)];
        if (base >= end) {
          continue;
        }

        // Accept closed summary nodes directly; enqueue deeper subtree requests
        // carrying up to 4 target AABBs when an open node has no summary child.
        auto walk_remote_summary = [&](auto &&self, int rel_idx) -> void {
          const auto &sw = all_summaries[static_cast<std::size_t>(base + rel_idx)];
          const bool need_open =
              (sw.is_terminal_in_full_tree == 0U) &&
              should_open_for_box_set(sw.moments, my_boxes, n_my_boxes, dom_w_, per_, req_theta);
          if (!need_open) {
            LETRemoteNode rn{};
            rn.moments = sw.moments;
            rn.sort_id = sw.single_sort_id;
            rn.src_rank = r;
            rn.src_ord = sw.node_idx;
            remote_essential_nodes_.push_back(rn);
            return;
          }

          // Traverse summary children if present, otherwise request remote subtree.
          bool has_summary_child = false;
          for (int c = 0; c < 8; ++c) {
            if (sw.children[c] >= 0) {
              has_summary_child = true;
              self(self, sw.children[c]);
            }
          }
          if (!has_summary_child) {
            SubtreeRequestWirePOD req{};
            req.node_idx = sw.node_idx;
            req.num_target_boxes = n_my_boxes;
            req.theta = req_theta;
            for (int b = 0; b < n_my_boxes; ++b) {
              for (int d = 0; d < 3; ++d) {
                req.box_min[b][d] = my_boxes[b].lo[d];
                req.box_max[b][d] = my_boxes[b].hi[d];
              }
            }
            req_sends[r].push_back(req);
          }
        };
        walk_remote_summary(walk_remote_summary, 0);
      }
    }

    // Exchange subtree requests and serve pruned multipole / point-source replies via NBX.
    std::map<int, std::vector<SubtreeReplyWirePOD>> rep_sends;
    enzo::mpi::SparseExchangeNBX<SubtreeRequestWirePOD>(
        req_sends, enzo::mpi::Tag::kLwLetRequestNbx, MPI_COMM_WORLD,
        [&](int requester_rank, const SubtreeRequestWirePOD *reqs, std::size_t count) {
          auto &out_vec = rep_sends[requester_rank];
          for (std::size_t qi = 0; qi < count; ++qi) {
            const auto &rq = reqs[qi];
            if (rq.node_idx < 0 || rq.node_idx >= static_cast<std::int32_t>(local_nodes_.size())) {
              continue;
            }
            Box3D rboxes[4];
            const int nb = std::clamp<int>(rq.num_target_boxes, 0, 4);
            for (int b = 0; b < nb; ++b) {
              for (int d = 0; d < 3; ++d) {
                rboxes[b].lo[d] = rq.box_min[b][d];
                rboxes[b].hi[d] = rq.box_max[b][d];
              }
            }

            // Prune requested subtree against requester AABBs; emit closed nodes
            // or individual point leaves when an open node reaches a leaf octant.
            auto serve_subtree = [&](auto &&self, std::int32_t nidx) -> void {
              const auto &nd = local_nodes_[static_cast<std::size_t>(nidx)];
              const bool open_it =
                  (nd.leaf_count > 1) &&
                  should_open_for_box_set(nd.moments, rboxes, nb, dom_w_, per_, rq.theta);
              if (!open_it) {
                SubtreeReplyWirePOD rp{};
                rp.moments = nd.moments;
                rp.sort_id =
                    (nd.leaf_count == 1)
                        ? local_leaves_[static_cast<std::size_t>(
                                            leaf_perm_[static_cast<std::size_t>(nd.leaf_begin)])]
                              .sort_id
                        : static_cast<PINT>(-1);
                rp.src_rank = MyProcessorNumber;
                rp.src_ord = nidx;
                out_vec.push_back(rp);
                return;
              }
              // Expand open leaf octants into individual exact point-source replies.
              if (nd.is_leaf) {
                for (int i = nd.leaf_begin; i < nd.leaf_begin + nd.leaf_count; ++i) {
                  const auto &lf = local_leaves_[static_cast<std::size_t>(
                      leaf_perm_[static_cast<std::size_t>(i)])];
                  SubtreeReplyWirePOD rp{};
                  rp.moments = make_point_moments(lf.pos, lf.band_r2);
                  rp.sort_id = lf.sort_id;
                  rp.src_rank = MyProcessorNumber;
                  rp.src_ord = lf.local_ord;
                  out_vec.push_back(rp);
                }
                return;
              }
              for (int c = 0; c < 8; ++c) {
                if (nd.children[c] >= 0) {
                  self(self, nd.children[c]);
                }
              }
            };
            serve_subtree(serve_subtree, rq.node_idx);
          }
        });

    // Collect NBX replies and append them to remote_essential_nodes_.
    std::vector<SubtreeReplyWirePOD> arrived_replies;
    enzo::mpi::SparseExchangeNBXCollect<SubtreeReplyWirePOD>(
        rep_sends, enzo::mpi::Tag::kLwLetReplyNbx, MPI_COMM_WORLD, arrived_replies);

    remote_essential_nodes_.reserve(remote_essential_nodes_.size() + arrived_replies.size());
    for (const auto &rp : arrived_replies) {
      LETRemoteNode rn{};
      rn.moments = rp.moments;
      rn.sort_id = rp.sort_id;
      rn.src_rank = rp.src_rank;
      rn.src_ord = rp.src_ord;
      remote_essential_nodes_.push_back(rn);
    }
  }
#endif

  // Step 5: Build unified local + remote Barnes-Hut octree (when theta > 0) or
  // pre-sorted canonical list (when theta == 0) ONCE per ensure_built so every
  // per-grid / per-brick query prunes BOTH local AND remote sources in
  // O(log N_src) without per-grid sorting or flat O(N_remote) scans!
  combined_items_.clear();
  combined_perm_.clear();
  combined_nodes_.clear();
  combined_items_.reserve(local_leaves_.size() + remote_essential_nodes_.size());
  for (const auto &lf : local_leaves_) {
    LETRemoteNode rn{};
    rn.moments = make_point_moments(lf.pos, lf.band_r2);
    rn.sort_id = lf.sort_id;
    rn.src_rank = MyProcessorNumber;
    rn.src_ord = lf.local_ord;
    combined_items_.push_back(rn);
  }
  combined_items_.insert(combined_items_.end(), remote_essential_nodes_.begin(),
                         remote_essential_nodes_.end());

  if (req_theta <= static_cast<Real>(0.0)) {
    // Exact point-to-point mode: canonical sort ONCE so 1P == 2P == 4P summation order is bit-exact!
    if (combined_items_.size() > 1) {
      std::sort(combined_items_.begin(), combined_items_.end(),
                [](const LETRemoteNode &a, const LETRemoteNode &b) {
                  const bool ap = (a.sort_id >= 0);
                  const bool bp = (b.sort_id >= 0);
                  if (ap != bp) {
                    return ap;
                  }
                  if (ap && a.sort_id != b.sort_id) {
                    return a.sort_id < b.sort_id;
                  }
                  if (a.src_rank != b.src_rank) {
                    return a.src_rank < b.src_rank;
                  }
                  return a.src_ord < b.src_ord;
                });
    }
  } else if (!combined_items_.empty()) {
    // Enclose combined centroids in a padded root cube (0.500001 margin) and
    // build the unified query octree.
    combined_perm_.resize(combined_items_.size());
    for (std::size_t i = 0; i < combined_items_.size(); ++i) {
      combined_perm_[i] = static_cast<int>(i);
    }
    Coord lo_min[3] = {combined_items_[0].moments.com[0], combined_items_[0].moments.com[1],
                       combined_items_[0].moments.com[2]};
    Coord hi_max[3] = {combined_items_[0].moments.com[0], combined_items_[0].moments.com[1],
                       combined_items_[0].moments.com[2]};
    for (std::size_t i = 1; i < combined_items_.size(); ++i) {
      for (int d = 0; d < 3; ++d) {
        lo_min[d] = std::min(lo_min[d], combined_items_[i].moments.com[d]);
        hi_max[d] = std::max(hi_max[d], combined_items_[i].moments.com[d]);
      }
    }
    Coord max_span = static_cast<Coord>(1.0e-12);
    for (int d = 0; d < 3; ++d) {
      max_span = std::max(max_span, hi_max[d] - lo_min[d]);
    }
    const Coord half_cube = static_cast<Coord>(0.500001) * max_span;
    Coord root_c[3];
    Coord root_h[3];
    for (int d = 0; d < 3; ++d) {
      root_c[d] = static_cast<Coord>(0.5) * (lo_min[d] + hi_max[d]);
      root_h[d] = half_cube;
    }
    std::vector<int> scratch(combined_items_.size());
    combined_nodes_.reserve(combined_items_.size() * 2);
    build_combined_octree_recursive(combined_perm_, scratch, 0,
                                    static_cast<int>(combined_items_.size()), root_c, root_h, 0);
  }

  // Step 6: Commit cache keys, target AABBs, and advance generation_.
  valid_ = true;
  cached_star_epoch_ = star_ep;
  cached_ap_epoch_ = ap_ep;
  cached_ot_mode_sig_ = ot_mode_sig;
  cached_photon_time_ = eval_photon_time;
  theta_lw_ = req_theta;
  if (target_boxes_built) {
    cached_num_target_boxes_ = n_my_boxes;
    for (int b = 0; b < n_my_boxes; ++b) {
      for (int d = 0; d < 3; ++d) {
        cached_target_boxes_[b].lo[d] = my_boxes[b].lo[d];
        cached_target_boxes_[b].hi[d] = my_boxes[b].hi[d];
      }
    }
  }
  ++generation_;
  return SUCCESS;
}

namespace {

// Converts a node's 4-band `LETBandMomentsPOD` into 1-4 `LETSourceProxyPOD`
// entries in `out_proxies`. Single points emit one proxy; multi-source nodes
// merge bands that share identical coordinates to reduce per-cell 1/r^2 work.
inline void emit_4band_node_proxies(bool single_point, const LETBandMomentsPOD &m,
                                    std::vector<LETSourceProxyPOD> &out_proxies) {
  auto same_coord = [](const Coord a[3], const Coord b[3]) noexcept -> bool {
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
  };
  const double lw = m.band_r2[kLETBandLW];
  const double hm = m.band_r2[kLETBandHM];
  const double h2ii = m.band_r2[kLETBandH2II];
  const double fuv = m.band_r2[kLETBandFUV];
  // Fast path for a single point source: emit one proxy at dominant centroid.
  if (single_point) {
    const Coord *c =
        (lw > 0.0) ? m.band_com[kLETBandLW] : ((fuv > 0.0) ? m.band_com[kLETBandFUV] : m.com);
    out_proxies.push_back(LETSourceProxyPOD{c[0], c[1], c[2], lw, hm, h2ii, fuv});
    return;
  }
  const Coord *primary = m.com;
  for (int b = 0; b < kNumLETBands; ++b) {
    if (m.band_r2[b] > 0.0) {
      primary = m.band_com[b];
      break;
    }
  }
  bool all_coincident = true;
  for (int b = 0; b < kNumLETBands; ++b) {
    if (m.band_r2[b] > 0.0 && !same_coord(primary, m.band_com[b])) {
      all_coincident = false;
      break;
    }
  }
  if (all_coincident) {
    out_proxies.push_back(LETSourceProxyPOD{primary[0], primary[1], primary[2], lw, hm, h2ii, fuv});
    return;
  }
  // Merge active bands sharing exact centroids into at most kNumLETBands proxies.
  struct BandItem {
    const Coord *c;
    double r2[kNumLETBands];
  };
  BandItem items[kNumLETBands];
  int n = 0;
  for (int b = 0; b < kNumLETBands; ++b) {
    if (!(m.band_r2[b] > 0.0)) {
      continue;
    }
    bool merged = false;
    for (int i = 0; i < n; ++i) {
      if (same_coord(items[i].c, m.band_com[b])) {
        items[i].r2[b] += m.band_r2[b];
        merged = true;
        break;
      }
    }
    if (!merged) {
      BandItem it{m.band_com[b], {0.0, 0.0, 0.0, 0.0}};
      it.r2[b] = m.band_r2[b];
      items[n++] = it;
    }
  }
  for (int i = 0; i < n; ++i) {
    out_proxies.push_back(LETSourceProxyPOD{items[i].c[0], items[i].c[1], items[i].c[2],
                                            items[i].r2[kLETBandLW], items[i].r2[kLETBandHM],
                                            items[i].r2[kLETBandH2II], items[i].r2[kLETBandFUV]});
  }
}

}  // namespace

void DistributedSourceLET::emit_remote_node_proxies(
    const LETRemoteNode &rn, std::vector<LETSourceProxyPOD> &out_proxies) const {
  emit_4band_node_proxies(rn.sort_id >= 0, rn.moments, out_proxies);
}

void DistributedSourceLET::emit_octree_node_proxies(
    const LETLocalOctreeNode &nd, std::vector<LETSourceProxyPOD> &out_proxies) const {
  emit_4band_node_proxies(nd.leaf_count <= 1, nd.moments, out_proxies);
}

// Appends pruned `LETSourceProxyPOD` entries covering AABB `[bleft, bright]`
// (code coordinates) to `out_proxies` and returns the count appended. Uses a
// linear scan of canonically sorted `combined_items_` when `theta_lw_ <= 0`,
// otherwise traverses `combined_nodes_` iteratively. Thread-safe read-only
// once `ensure_built` returns.
int DistributedSourceLET::collect_for_box(const Coord bleft[3], const Coord bright[3],
                                          std::vector<LETSourceProxyPOD> &out_proxies) const {
  if (global_source_count_ <= 0 || combined_items_.empty()) {
    return 0;
  }
  const std::size_t before = out_proxies.size();

  if (theta_lw_ <= static_cast<Real>(0.0) || combined_nodes_.empty()) {
    out_proxies.reserve(before + combined_items_.size());
    for (const auto &rn : combined_items_) {
      emit_remote_node_proxies(rn, out_proxies);
    }
    return static_cast<int>(out_proxies.size() - before);
  }

  // Iterative DFS with a fixed 256-entry stack; push children in reverse
  // octant order (7..0) for deterministic pop sequence without heap allocation.
  std::int32_t stk[256];
  int sp = 0;
  stk[sp++] = 0;
  while (sp > 0) {
    const std::int32_t nidx = stk[--sp];
    const auto &nd = combined_nodes_[static_cast<std::size_t>(nidx)];
    const bool open_it =
        (nd.leaf_count > 1) &&
        should_open_multipole_bands(nd.moments, bleft, bright, dom_w_, per_, theta_lw_);
    if (!open_it) {
      emit_octree_node_proxies(nd, out_proxies);
      continue;
    }
    if (nd.is_leaf) {
      const int i_end = nd.leaf_begin + nd.leaf_count;
      for (int i = nd.leaf_begin; i < i_end; ++i) {
        emit_remote_node_proxies(
            combined_items_[static_cast<std::size_t>(combined_perm_[static_cast<std::size_t>(i)])],
            out_proxies);
      }
      continue;
    }
    for (int c = 7; c >= 0; --c) {
      if (nd.children[c] >= 0 && sp < 256) {
        stk[sp++] = nd.children[c];
      }
    }
  }

  return static_cast<int>(out_proxies.size() - before);
}

// Extracts `target_grid`'s left/right code-coordinate bounding box and
// forwards to `collect_for_box`. Returns 0 if null or no global sources exist.
int DistributedSourceLET::collect_for_grid(grid *target_grid,
                                           std::vector<LETSourceProxyPOD> &out_proxies) const {
  if (target_grid == nullptr || global_source_count_ <= 0) {
    return 0;
  }

  Coord gleft[3];
  Coord gright[3];
  for (int d = 0; d < 3; ++d) {
    gleft[d] = target_grid->GetGridLeftEdge(d);
    gright[d] = target_grid->GetGridRightEdge(d);
  }
  return collect_for_box(gleft, gright, out_proxies);
}

}  // namespace enzo::rt
