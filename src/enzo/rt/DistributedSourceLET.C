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
#include "star/IndividualStarParams.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::rt {

namespace {

inline constexpr int kMaxOctreeDepth = 18;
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

bool should_open_multipole_bands(Real eff_size, const Coord com[3], const Coord com_lw[3],
                                 const Coord com_hm[3], const Coord com_h2ii[3],
                                 const Coord com_fuv[3], double kdr2_lw, double kdr2_hm,
                                 double kdr2_h2ii, double fuv_flux_r2, const Coord bmin[3],
                                 const Coord bmax[3], const Coord dw[3], const bool per[3],
                                 Real theta) noexcept {
  if (eff_size <= static_cast<Real>(0)) {
    return false;  // Single point source (or coincident points): exact already!
  }
  if (theta <= static_cast<Real>(0)) {
    return true;  // theta == 0.0 => open all multi-source nodes to exact point sources!
  }
  double min_d2 = std::numeric_limits<double>::infinity();
  bool any_band = false;
  if (kdr2_lw > 0.0) {
    min_d2 = std::min(min_d2, min_periodic_dist_sq_point_box(com_lw, bmin, bmax, dw, per));
    any_band = true;
  }
  if (kdr2_hm > 0.0) {
    min_d2 = std::min(min_d2, min_periodic_dist_sq_point_box(com_hm, bmin, bmax, dw, per));
    any_band = true;
  }
  if (kdr2_h2ii > 0.0) {
    min_d2 = std::min(min_d2, min_periodic_dist_sq_point_box(com_h2ii, bmin, bmax, dw, per));
    any_band = true;
  }
  if (fuv_flux_r2 > 0.0) {
    min_d2 = std::min(min_d2, min_periodic_dist_sq_point_box(com_fuv, bmin, bmax, dw, per));
    any_band = true;
  }
  if (!any_band) {
    min_d2 = min_periodic_dist_sq_point_box(com, bmin, bmax, dw, per);
  }
  if (min_d2 <= 0.0) {
    return true;
  }
  const double s = static_cast<double>(eff_size);
  const double th = static_cast<double>(theta);
  return (s * s) > (th * th * min_d2);
}

struct TopTreeSummaryWirePOD {
  Coord com[3];
  Coord com_lw[3];
  Coord com_hm[3];
  Coord com_h2ii[3];
  Coord com_fuv[3];
  Real eff_size;
  double kdr2_lw;
  double kdr2_hm;
  double kdr2_h2ii;
  double fuv_flux_r2;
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
  Coord com[3];
  Coord com_lw[3];
  Coord com_hm[3];
  Coord com_h2ii[3];
  Coord com_fuv[3];
  Real eff_size;
  double kdr2_lw;
  double kdr2_hm;
  double kdr2_h2ii;
  double fuv_flux_r2;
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
  std::vector<Box3D> raw;
  raw.reserve(static_cast<std::size_t>(std::max(0, ngrids)));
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
    raw.push_back(b);
  }
  if (raw.empty()) {
    return 0;
  }
  if (raw.size() <= 4) {
    for (std::size_t i = 0; i < raw.size(); ++i) {
      out_boxes[i] = raw[i];
    }
    return static_cast<int>(raw.size());
  }

  // Partition into 4 quadrants along the two widest domain axes.
  Coord mid0 = static_cast<Coord>(0.5) * (DomainLeftEdge[0] + DomainRightEdge[0]);
  Coord mid1 = static_cast<Coord>(0.5) * (DomainLeftEdge[1] + DomainRightEdge[1]);
  Box3D quads[4];
  bool quad_used[4] = {false, false, false, false};
  for (const Box3D &b : raw) {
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
  int cnt = 0;
  for (int q = 0; q < 4; ++q) {
    if (quad_used[q]) {
      out_boxes[cnt++] = quads[q];
    }
  }
  return cnt;
}

#ifdef USE_MPI
bool should_open_for_box_set(Real eff_size, const Coord com[3], const Coord com_lw[3],
                             const Coord com_hm[3], const Coord com_h2ii[3], const Coord com_fuv[3],
                             double kdr2_lw, double kdr2_hm, double kdr2_h2ii, double fuv_flux_r2,
                             const Box3D *boxes, int nboxes, const Coord dw[3], const bool per[3],
                             Real theta) noexcept {
  if (eff_size <= static_cast<Real>(0)) {
    return false;
  }
  if (theta <= static_cast<Real>(0)) {
    return true;
  }
  if (nboxes <= 0) {
    return false;
  }
  for (int b = 0; b < nboxes; ++b) {
    if (should_open_multipole_bands(eff_size, com, com_lw, com_hm, com_h2ii, com_fuv, kdr2_lw,
                                    kdr2_hm, kdr2_h2ii, fuv_flux_r2, boxes[b].lo, boxes[b].hi, dw,
                                    per, theta)) {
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

void DistributedSourceLET::gather_local_luminous_sources(FLOAT eval_photon_time) {
  local_leaves_.clear();

  Real dens_u = 1, len_u = 1, temp_u = 1, time_u = 1, vel_u = 1;
  GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, eval_photon_time);

  const double len_u_d = static_cast<double>(len_u);
  const double len_u2 = len_u_d * len_u_d;
  const double unit_sigma_scale = static_cast<double>(time_u) / len_u2;
  const double h2i_sigma = 3.71e-18 * unit_sigma_scale;
  const double inv_4pi = 1.0 / (4.0 * pi);
  const double lconv = static_cast<double>(time_u) / (len_u2 * len_u_d);

  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_ot_lw = (RadiativeTransfer && RadiativeTransferOpticallyThinH2) ||
                          (!RadiativeTransfer && indiv_p.lw_radiation != 0);
  const bool want_ot_fuv =
      (indiv_p.fuv_heating != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_fuv != 0);
  const bool want_ot_ir =
      (indiv_p.ir_radiation != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_ir != 0);
  const bool do_h2ii = (MultiSpecies > 1 && RadiativeTransferH2IIDiss == TRUE);

  // 1. Rank-local living LW / FUV / IR stars from RankStarTable.
  auto &star_tbl = enzo::particles::RankStarTable::instance();
  const int nstars = star_tbl.num_local_stars();
  double lum[MAX_ENERGY_BINS];
  Real energies[MAX_ENERGY_BINS];
  int nbins = 0;
  for (int i = 0; i < nstars; ++i) {
    const auto &rec = star_tbl.records()[static_cast<std::size_t>(i)];
    if (rec.type == NSBinary || rec.type == -NSBinary) {
      continue;
    }
    const bool is_indiv = (rec.type == IndividualStar || rec.type == IndividualStarPopIII ||
                           rec.type == -IndividualStar || rec.type == -IndividualStarPopIII);
    if (is_indiv) {
      if (rec.type <= 0) {
        continue;
      }
      if (!(rec.feedback_flag == NO_FEEDBACK || rec.feedback_flag == CONT_SUPERNOVA ||
            rec.feedback_flag == INDIVIDUAL_STAR_STELLAR_WIND)) {
        continue;
      }
      if (eval_photon_time < rec.birth_time || eval_photon_time > rec.birth_time + rec.lifetime) {
        continue;
      }
    } else {
      if (!(rec.feedback_flag == NO_FEEDBACK || rec.feedback_flag == CONT_SUPERNOVA)) {
        continue;
      }
    }
    Star s;
    star_tbl.record_to_star(i, s);
    for (int eb = 0; eb < MAX_ENERGY_BINS; ++eb) {
      energies[eb] = static_cast<Real>(0.0);
      lum[eb] = 0.0;
    }
    if (s.ComputePhotonRates(time_u, nbins, energies, lum) == FAIL) {
      ENZO_FAIL("DistributedSourceLET: Error in Star::ComputePhotonRates.\n");
    }
    const double kdr2_lw = want_ot_lw ? (lum[3] * h2i_sigma * inv_4pi) : 0.0;
    double kdr2_hm = 0.0;
    double kdr2_h2ii = 0.0;
    double fuv_flux_r2 = 0.0;

    if (want_ot_ir && nbins > 4 && lum[4] > 0.0) {
      kdr2_hm += lum[4] * calc_ir_sigma_cgs(energies[4]) * unit_sigma_scale * inv_4pi;
      if (do_h2ii) {
        kdr2_h2ii += lum[4] * calc_h2ii_sigma_cgs(energies[4]) * unit_sigma_scale * inv_4pi;
      }
    }
    if (want_ot_fuv && nbins > 7 && lum[7] > 0.0) {
      const double l_fuv_erg_s =
          lum[7] * (static_cast<double>(energies[7]) * static_cast<double>(erg_eV));
      fuv_flux_r2 = (len_u2 > 0.0) ? (l_fuv_erg_s * inv_4pi / len_u2) : 0.0;
      if (MultiSpecies > 1) {
        kdr2_hm += lum[7] * calc_ir_sigma_cgs(energies[7]) * unit_sigma_scale * inv_4pi;
        if (do_h2ii) {
          kdr2_h2ii += lum[7] * calc_h2ii_sigma_cgs(energies[7]) * unit_sigma_scale * inv_4pi;
        }
      }
    }
    if (is_indiv && want_ot_lw && (want_ot_ir || want_ot_fuv) && lum[3] > 0.0 && do_h2ii) {
      const double e_lw =
          (energies[3] > Real(0.0)) ? static_cast<double>(energies[3]) : LW_photon_energy_eV;
      kdr2_h2ii +=
          lum[3] * calc_h2ii_sigma_cgs(static_cast<Real>(e_lw)) * unit_sigma_scale * inv_4pi;
    }

    if (kdr2_lw > 0.0 || kdr2_hm > 0.0 || kdr2_h2ii > 0.0 || fuv_flux_r2 > 0.0) {
      LocalPointLeaf lf{};
      for (int d = 0; d < 3; ++d) {
        lf.pos[d] = wrap_domain_coord(rec.pos[d], DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d],
                                      per_[d]);
      }
      lf.kdr2_lw = kdr2_lw;
      lf.kdr2_hm = kdr2_hm;
      lf.kdr2_h2ii = kdr2_h2ii;
      lf.fuv_flux_r2 = fuv_flux_r2;
      lf.sort_id = rec.id;
      lf.local_ord = static_cast<std::int32_t>(local_leaves_.size());
      local_leaves_.push_back(lf);
    }
  }

  // 2. Rank-local active-particle radiation sources (SmartStar / RadiationParticle / Accreting).
  if (ProblemType != 50 && GlobalRadiationSources != NULL && lconv > 0.0) {
    std::int64_t ap_seq = 0;
    for (RadiationSourceEntry *rs = GlobalRadiationSources->NextSource; rs != NULL;
         rs = rs->NextSource, ++ap_seq) {
      if (!rs->IsActiveParticle) {
        continue;
      }
      if (eval_photon_time < rs->CreationTime ||
          eval_photon_time > rs->CreationTime + rs->LifeTime) {
        continue;
      }
      double sum_lw = 0.0;
      double sum_hm = 0.0;
      double sum_h2ii = 0.0;
      double sum_fuv = 0.0;
      for (int eb = 0; eb < rs->EnergyBins; ++eb) {
        Real ir_sed = Real(0.0);
        Real lw_sed = Real(0.0);
        if (rs->Energy[eb] < Real(11.2)) {
          ir_sed = rs->SED[eb];
        } else if (rs->Energy[eb] < Real(13.6)) {
          lw_sed = rs->SED[eb];
        }
        if (ir_sed == Real(0.0) && lw_sed == Real(0.0)) {
          continue;
        }
        const double hm_sig = calc_ir_sigma_cgs(rs->Energy[eb]) * unit_sigma_scale;
        const double h2ii_sig = calc_h2ii_sigma_cgs(rs->Energy[eb]) * unit_sigma_scale;
        const double ir_lum = static_cast<double>(ir_sed) * rs->Luminosity / lconv;
        const double lw_lum = static_cast<double>(lw_sed) * rs->Luminosity / lconv;
        sum_lw += lw_lum * h2i_sigma * inv_4pi;
        sum_hm += ir_lum * hm_sig * inv_4pi;
        sum_h2ii += (ir_lum + lw_lum) * h2ii_sig * inv_4pi;
        if (want_ot_fuv && rs->Energy[eb] >= static_cast<Real>(FUV_threshold_energy_eV) &&
            rs->Energy[eb] < Real(11.2) && len_u2 > 0.0) {
          const double l_fuv_erg_s =
              ir_lum * static_cast<double>(rs->Energy[eb]) * static_cast<double>(erg_eV);
          sum_fuv += l_fuv_erg_s * inv_4pi / len_u2;
        }
      }
      if (sum_lw > 0.0 || sum_hm > 0.0 || sum_h2ii > 0.0 || sum_fuv > 0.0) {
        LocalPointLeaf lf{};
        for (int d = 0; d < 3; ++d) {
          lf.pos[d] = wrap_domain_coord(rs->Position[d], DomainLeftEdge[d], DomainRightEdge[d],
                                        dom_w_[d], per_[d]);
        }
        lf.kdr2_lw = sum_lw;
        lf.kdr2_hm = sum_hm;
        lf.kdr2_h2ii = sum_h2ii;
        lf.fuv_flux_r2 = sum_fuv;
        // High bit tag keeps AP sources deterministically ordered after regular stars.
        lf.sort_id = (static_cast<PINT>(1) << 58) | (static_cast<PINT>(MyProcessorNumber) << 32) |
                     static_cast<PINT>(ap_seq);
        lf.local_ord = static_cast<std::int32_t>(local_leaves_.size());
        local_leaves_.push_back(lf);
      }
    }
  }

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

std::int32_t DistributedSourceLET::build_octree_recursive(std::vector<int> &indices,
                                                          std::vector<int> &scratch, int begin,
                                                          int end, const Coord box_c[3],
                                                          const Coord box_h[3], int depth) {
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
  double w_tot = 0.0;
  double wx[3] = {0.0, 0.0, 0.0};
  double wx_lw[3] = {0.0, 0.0, 0.0};
  double wx_hm[3] = {0.0, 0.0, 0.0};
  double wx_h2ii[3] = {0.0, 0.0, 0.0};
  double wx_fuv[3] = {0.0, 0.0, 0.0};
  for (int i = begin; i < end; ++i) {
    const auto &lf = local_leaves_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    const double w = lf.kdr2_lw + lf.kdr2_hm + lf.kdr2_h2ii + lf.fuv_flux_r2;
    node.kdr2_lw += lf.kdr2_lw;
    node.kdr2_hm += lf.kdr2_hm;
    node.kdr2_h2ii += lf.kdr2_h2ii;
    node.fuv_flux_r2 += lf.fuv_flux_r2;
    w_tot += w;
    for (int d = 0; d < 3; ++d) {
      const double up =
          static_cast<double>(unwrap_near_anchor(lf.pos[d], anchor[d], dom_w_[d], per_[d]));
      wx[d] += w * up;
      wx_lw[d] += lf.kdr2_lw * up;
      wx_hm[d] += lf.kdr2_hm * up;
      wx_h2ii[d] += lf.kdr2_h2ii * up;
      wx_fuv[d] += lf.fuv_flux_r2 * up;
    }
  }
  for (int d = 0; d < 3; ++d) {
    const Coord raw_c = (w_tot > 0.0) ? static_cast<Coord>(wx[d] / w_tot) : anchor[d];
    node.com[d] =
        wrap_domain_coord(raw_c, DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d]);
    node.com_lw[d] =
        (node.kdr2_lw > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_lw[d] / node.kdr2_lw), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
    node.com_hm[d] =
        (node.kdr2_hm > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_hm[d] / node.kdr2_hm), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
    node.com_h2ii[d] =
        (node.kdr2_h2ii > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_h2ii[d] / node.kdr2_h2ii), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
    node.com_fuv[d] =
        (node.fuv_flux_r2 > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_fuv[d] / node.fuv_flux_r2), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
  }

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
    max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.com));
    if (lf.kdr2_lw > 0.0) {
      max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.com_lw));
    }
    if (lf.kdr2_hm > 0.0) {
      max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.com_hm));
    }
    if (lf.kdr2_h2ii > 0.0) {
      max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.com_h2ii));
    }
    if (lf.fuv_flux_r2 > 0.0) {
      max_r2 = std::max(max_r2, periodic_dist_sq(lf.pos, node.com_fuv));
    }
  }
  node.eff_size = (end - begin <= 1 || max_r2 <= 0.0)
                      ? static_cast<Real>(0.0)
                      : static_cast<Real>(kMultipoleErrorScale * std::sqrt(max_r2));

  if ((end - begin) <= kMaxLeafSources || depth >= kMaxOctreeDepth ||
      node.eff_size <= static_cast<Real>(0.0)) {
    node.is_leaf = true;
    local_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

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

std::int32_t DistributedSourceLET::build_combined_octree_recursive(
    std::vector<int> &indices, std::vector<int> &scratch, int begin, int end, const Coord box_c[3],
    const Coord box_h[3], int depth) {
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

  if (end - begin == 1) {
    const auto &it = combined_items_[static_cast<std::size_t>(indices[begin])];
    for (int d = 0; d < 3; ++d) {
      node.com[d] = it.com[d];
      node.com_lw[d] = it.com_lw[d];
      node.com_hm[d] = it.com_hm[d];
      node.com_h2ii[d] = it.com_h2ii[d];
      node.com_fuv[d] = it.com_fuv[d];
    }
    node.eff_size = it.eff_size;
    node.kdr2_lw = it.kdr2_lw;
    node.kdr2_hm = it.kdr2_hm;
    node.kdr2_h2ii = it.kdr2_h2ii;
    node.fuv_flux_r2 = it.fuv_flux_r2;
    node.is_leaf = true;
    combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  const auto &first_it = combined_items_[static_cast<std::size_t>(indices[begin])];
  const Coord anchor[3] = {first_it.com[0], first_it.com[1], first_it.com[2]};
  const Coord anchor_lw[3] = {first_it.com_lw[0], first_it.com_lw[1], first_it.com_lw[2]};
  const Coord anchor_hm[3] = {first_it.com_hm[0], first_it.com_hm[1], first_it.com_hm[2]};
  const Coord anchor_h2ii[3] = {first_it.com_h2ii[0], first_it.com_h2ii[1], first_it.com_h2ii[2]};
  const Coord anchor_fuv[3] = {first_it.com_fuv[0], first_it.com_fuv[1], first_it.com_fuv[2]};

  double w_tot = 0.0;
  double wx[3] = {0.0, 0.0, 0.0};
  double wx_lw[3] = {0.0, 0.0, 0.0};
  double wx_hm[3] = {0.0, 0.0, 0.0};
  double wx_h2ii[3] = {0.0, 0.0, 0.0};
  double wx_fuv[3] = {0.0, 0.0, 0.0};
  for (int i = begin; i < end; ++i) {
    const auto &it =
        combined_items_[static_cast<std::size_t>(indices[static_cast<std::size_t>(i)])];
    const double w = it.kdr2_lw + it.kdr2_hm + it.kdr2_h2ii + it.fuv_flux_r2;
    node.kdr2_lw += it.kdr2_lw;
    node.kdr2_hm += it.kdr2_hm;
    node.kdr2_h2ii += it.kdr2_h2ii;
    node.fuv_flux_r2 += it.fuv_flux_r2;
    w_tot += w;
    for (int d = 0; d < 3; ++d) {
      wx[d] +=
          w * static_cast<double>(unwrap_near_anchor(it.com[d], anchor[d], dom_w_[d], per_[d]));
      if (it.kdr2_lw > 0.0) {
        wx_lw[d] += it.kdr2_lw * static_cast<double>(unwrap_near_anchor(it.com_lw[d], anchor_lw[d],
                                                                        dom_w_[d], per_[d]));
      }
      if (it.kdr2_hm > 0.0) {
        wx_hm[d] += it.kdr2_hm * static_cast<double>(unwrap_near_anchor(it.com_hm[d], anchor_hm[d],
                                                                        dom_w_[d], per_[d]));
      }
      if (it.kdr2_h2ii > 0.0) {
        wx_h2ii[d] += it.kdr2_h2ii * static_cast<double>(unwrap_near_anchor(
                                         it.com_h2ii[d], anchor_h2ii[d], dom_w_[d], per_[d]));
      }
      if (it.fuv_flux_r2 > 0.0) {
        wx_fuv[d] += it.fuv_flux_r2 * static_cast<double>(unwrap_near_anchor(
                                          it.com_fuv[d], anchor_fuv[d], dom_w_[d], per_[d]));
      }
    }
  }
  for (int d = 0; d < 3; ++d) {
    const Coord raw_c = (w_tot > 0.0) ? static_cast<Coord>(wx[d] / w_tot) : anchor[d];
    node.com[d] =
        wrap_domain_coord(raw_c, DomainLeftEdge[d], DomainRightEdge[d], dom_w_[d], per_[d]);
    node.com_lw[d] =
        (node.kdr2_lw > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_lw[d] / node.kdr2_lw), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
    node.com_hm[d] =
        (node.kdr2_hm > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_hm[d] / node.kdr2_hm), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
    node.com_h2ii[d] =
        (node.kdr2_h2ii > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_h2ii[d] / node.kdr2_h2ii), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
    node.com_fuv[d] =
        (node.fuv_flux_r2 > 0.0)
            ? wrap_domain_coord(static_cast<Coord>(wx_fuv[d] / node.fuv_flux_r2), DomainLeftEdge[d],
                                DomainRightEdge[d], dom_w_[d], per_[d])
            : node.com[d];
  }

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
    const double r_it = static_cast<double>(it.eff_size) * inv_scale;
    max_r = std::max(max_r, std::sqrt(periodic_dist_sq(it.com, node.com)) + r_it);
    if (it.kdr2_lw > 0.0) {
      max_r = std::max(max_r, std::sqrt(periodic_dist_sq(it.com_lw, node.com_lw)) + r_it);
    }
    if (it.kdr2_hm > 0.0) {
      max_r = std::max(max_r, std::sqrt(periodic_dist_sq(it.com_hm, node.com_hm)) + r_it);
    }
    if (it.kdr2_h2ii > 0.0) {
      max_r = std::max(max_r, std::sqrt(periodic_dist_sq(it.com_h2ii, node.com_h2ii)) + r_it);
    }
    if (it.fuv_flux_r2 > 0.0) {
      max_r = std::max(max_r, std::sqrt(periodic_dist_sq(it.com_fuv, node.com_fuv)) + r_it);
    }
  }
  node.eff_size =
      (max_r <= 0.0) ? static_cast<Real>(0.0) : static_cast<Real>(kMultipoleErrorScale * max_r);

  if ((end - begin) <= kMaxLeafSources || depth >= kMaxOctreeDepth ||
      node.eff_size <= static_cast<Real>(0.0)) {
    node.is_leaf = true;
    combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  node.is_leaf = false;
  int oct_cnt[8] = {};
  for (int i = begin; i < end; ++i) {
    const int li = indices[static_cast<std::size_t>(i)];
    const auto &it = combined_items_[static_cast<std::size_t>(li)];
    int oct = 0;
    if (it.com[0] >= box_c[0])
      oct |= 1;
    if (it.com[1] >= box_c[1])
      oct |= 2;
    if (it.com[2] >= box_c[2])
      oct |= 4;
    ++oct_cnt[oct];
  }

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

  if (non_empty_octs <= 1 && depth >= 14) {
    node.is_leaf = true;
    combined_nodes_[static_cast<std::size_t>(my_idx)] = node;
    return my_idx;
  }

  for (int i = begin; i < end; ++i) {
    const int li = indices[static_cast<std::size_t>(i)];
    const auto &it = combined_items_[static_cast<std::size_t>(li)];
    int oct = 0;
    if (it.com[0] >= box_c[0])
      oct |= 1;
    if (it.com[1] >= box_c[1])
      oct |= 2;
    if (it.com[2] >= box_c[2])
      oct |= 4;
    scratch[static_cast<std::size_t>(oct_cur[oct]++)] = li;
  }
  for (int i = begin; i < end; ++i) {
    indices[static_cast<std::size_t>(i)] = scratch[static_cast<std::size_t>(i)];
  }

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

int DistributedSourceLET::ensure_built(grid *const *local_eval_grids, int num_local_eval_grids,
                                       FLOAT eval_photon_time, Real theta_lw_override,
                                       bool collective_exchange) {
  Real req_theta = (theta_lw_override >= static_cast<Real>(0.0))
                       ? theta_lw_override
                       : ResolveLWOpeningAngleFromEnv(RadiativeTransferLWOpeningAngle);
  req_theta = std::max(req_theta, static_cast<Real>(0.0));

  Box3D my_boxes[4];
  const int n_my_boxes = build_local_target_boxes(local_eval_grids, num_local_eval_grids, my_boxes);
  bool boxes_match = (n_my_boxes == cached_num_target_boxes_);
  if (boxes_match) {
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

  const std::uint64_t star_ep = enzo::stars::StarCacheEpoch();
  const std::uint64_t ap_ep = enzo::particles::RankActiveParticleTable::instance().epoch();
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const std::uint64_t ot_mode_sig =
      (static_cast<std::uint64_t>(RadiativeTransfer != 0) << 0) |
      (static_cast<std::uint64_t>(RadiativeTransferOpticallyThinH2 != 0) << 1) |
      (static_cast<std::uint64_t>(indiv_p.lw_radiation != 0) << 2) |
      (static_cast<std::uint64_t>(indiv_p.fuv_heating != 0) << 3) |
      (static_cast<std::uint64_t>(indiv_p.ir_radiation != 0) << 4) |
      (static_cast<std::uint64_t>(indiv_p.rt_optically_thin_fuv != 0) << 5) |
      (static_cast<std::uint64_t>(indiv_p.rt_optically_thin_ir != 0) << 6) |
      (static_cast<std::uint64_t>(indiv_p.pop3_radiation_model & 0x7) << 7) |
      (static_cast<std::uint64_t>(indiv_p.blackbody_only != 0) << 10);

  int local_cache_hit = (valid_ && boxes_match && star_ep == cached_star_epoch_ &&
                         ap_ep == cached_ap_epoch_ && ot_mode_sig == cached_ot_mode_sig_ &&
                         eval_photon_time == cached_photon_time_ && req_theta == theta_lw_)
                            ? 1
                            : 0;
#ifdef USE_MPI
  if (collective_exchange && NumberOfProcessors > 1) {
    int global_hit = local_cache_hit;
    MPI_Allreduce(&local_cache_hit, &global_hit, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    local_cache_hit = global_hit;
  }
#endif
  if (local_cache_hit != 0) {
    return SUCCESS;
  }

  for (int d = 0; d < 3; ++d) {
    dom_w_[d] = DomainRightEdge[d] - DomainLeftEdge[d];
    per_[d] = (RadiativeTransferPeriodicBoundary != 0) && IsDomainPeriodicAxis(d);
  }

  gather_local_luminous_sources(eval_photon_time);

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

  remote_essential_nodes_.clear();
  int local_has_ir = 0;
  int local_has_fuv = 0;
  for (const auto &lf : local_leaves_) {
    if (lf.kdr2_hm > 0.0 || lf.kdr2_h2ii > 0.0) {
      local_has_ir = 1;
    }
    if (lf.fuv_flux_r2 > 0.0) {
      local_has_fuv = 1;
    }
  }

  std::int64_t loc_meta[3] = {static_cast<std::int64_t>(local_leaves_.size()),
                              static_cast<std::int64_t>(local_has_ir),
                              static_cast<std::int64_t>(local_has_fuv)};
  std::int64_t glb_meta[3] = {loc_meta[0], loc_meta[1], loc_meta[2]};
#ifdef USE_MPI
  if (collective_exchange && NumberOfProcessors > 1) {
    MPI_Allreduce(loc_meta, glb_meta, 3, enzo::mpi_type<std::int64_t>(), MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  global_source_count_ = static_cast<int>(glb_meta[0]);
  global_has_ir_or_h2ii_ = (glb_meta[1] > 0);
  global_has_fuv_ = (glb_meta[2] > 0);

#ifdef USE_MPI
  if (collective_exchange && NumberOfProcessors > 1 && global_source_count_ > 0 &&
      global_source_count_ <= 32) {
    // Fast direct-leaf path for small global source counts: avoid building/exchanging
    // 73-node top-tree summaries and two SparseExchangeNBX (MPI_Ibarrier) rounds.
    const int my_cnt = static_cast<int>(local_leaves_.size());
    std::vector<TopTreeSummaryWirePOD> my_wire(static_cast<std::size_t>(my_cnt));
    for (int i = 0; i < my_cnt; ++i) {
      const auto &lf = local_leaves_[static_cast<std::size_t>(i)];
      TopTreeSummaryWirePOD w{};
      for (int d = 0; d < 3; ++d) {
        w.com[d] = lf.pos[d];
        w.com_lw[d] = lf.pos[d];
        w.com_hm[d] = lf.pos[d];
        w.com_h2ii[d] = lf.pos[d];
        w.com_fuv[d] = lf.pos[d];
      }
      w.eff_size = static_cast<Real>(0.0);
      w.kdr2_lw = lf.kdr2_lw;
      w.kdr2_hm = lf.kdr2_hm;
      w.kdr2_h2ii = lf.kdr2_h2ii;
      w.fuv_flux_r2 = lf.fuv_flux_r2;
      w.single_sort_id = lf.sort_id;
      w.owner_rank = MyProcessorNumber;
      w.node_idx = lf.local_ord;
      for (int c = 0; c < 8; ++c) {
        w.children[c] = -1;
      }
      w.is_terminal_in_full_tree = 1U;
      my_wire[static_cast<std::size_t>(i)] = w;
    }
    const MPI_Datatype sum_dt = enzo::mpi::contiguous_type<TopTreeSummaryWirePOD>();
    std::vector<int> icnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&my_cnt, 1, MPI_INT, icnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int glb_tot = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] = glb_tot;
      glb_tot += icnts[static_cast<std::size_t>(r)];
    }
    if (glb_tot > 0) {
      std::vector<TopTreeSummaryWirePOD> all_wire(static_cast<std::size_t>(glb_tot));
      MPI_Allgatherv(my_cnt > 0 ? my_wire.data() : nullptr, my_cnt, sum_dt, all_wire.data(),
                     icnts.data(), displs.data(), sum_dt, MPI_COMM_WORLD);
      remote_essential_nodes_.reserve(static_cast<std::size_t>(glb_tot));
      for (const auto &sw : all_wire) {
        if (sw.owner_rank == MyProcessorNumber) {
          continue;
        }
        LETRemoteNode rn{};
        for (int d = 0; d < 3; ++d) {
          rn.com[d] = sw.com[d];
          rn.com_lw[d] = sw.com_lw[d];
          rn.com_hm[d] = sw.com_hm[d];
          rn.com_h2ii[d] = sw.com_h2ii[d];
          rn.com_fuv[d] = sw.com_fuv[d];
        }
        rn.eff_size = sw.eff_size;
        rn.kdr2_lw = sw.kdr2_lw;
        rn.kdr2_hm = sw.kdr2_hm;
        rn.kdr2_h2ii = sw.kdr2_h2ii;
        rn.fuv_flux_r2 = sw.fuv_flux_r2;
        rn.sort_id = sw.single_sort_id;
        rn.src_rank = sw.owner_rank;
        rn.src_ord = sw.node_idx;
        remote_essential_nodes_.push_back(rn);
      }
    }
  } else if (collective_exchange && NumberOfProcessors > 1 && global_source_count_ > 0) {
    // 1. Export compact depth <= 2 top-tree summary (<= 73 nodes per rank).
    std::vector<TopTreeSummaryWirePOD> my_summary;
    if (!local_nodes_.empty()) {
      std::vector<int> full_to_sum(local_nodes_.size(), -1);
      auto emit_summary = [&](auto &&self, std::int32_t nidx) -> std::int32_t {
        const auto &nd = local_nodes_[static_cast<std::size_t>(nidx)];
        const std::int32_t sidx = static_cast<std::int32_t>(my_summary.size());
        full_to_sum[static_cast<std::size_t>(nidx)] = sidx;
        TopTreeSummaryWirePOD w{};
        for (int d = 0; d < 3; ++d) {
          w.com[d] = nd.com[d];
          w.com_lw[d] = nd.com_lw[d];
          w.com_hm[d] = nd.com_hm[d];
          w.com_h2ii[d] = nd.com_h2ii[d];
          w.com_fuv[d] = nd.com_fuv[d];
        }
        w.eff_size = nd.eff_size;
        w.kdr2_lw = nd.kdr2_lw;
        w.kdr2_hm = nd.kdr2_hm;
        w.kdr2_h2ii = nd.kdr2_h2ii;
        w.fuv_flux_r2 = nd.fuv_flux_r2;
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
        w.is_terminal_in_full_tree = (nd.leaf_count <= 1 || nd.eff_size <= Real(0.0)) ? 1U : 0U;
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
      const std::int32_t my_cnt = static_cast<std::int32_t>(my_summary.size());
      std::vector<std::int32_t> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      enzo::mpi::AsyncAllgather<std::int32_t> ag;
      ag.start(&my_cnt, 1, cnts.data(), MPI_COMM_WORLD);
      ag.wait();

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

        auto walk_remote_summary = [&](auto &&self, int rel_idx) -> void {
          const auto &sw = all_summaries[static_cast<std::size_t>(base + rel_idx)];
          const bool need_open = (sw.is_terminal_in_full_tree == 0U) &&
                                 should_open_for_box_set(
                                     sw.eff_size, sw.com, sw.com_lw, sw.com_hm, sw.com_h2ii,
                                     sw.com_fuv, sw.kdr2_lw, sw.kdr2_hm, sw.kdr2_h2ii,
                                     sw.fuv_flux_r2, my_boxes, n_my_boxes, dom_w_, per_, req_theta);
          if (!need_open) {
            LETRemoteNode rn{};
            for (int d = 0; d < 3; ++d) {
              rn.com[d] = sw.com[d];
              rn.com_lw[d] = sw.com_lw[d];
              rn.com_hm[d] = sw.com_hm[d];
              rn.com_h2ii[d] = sw.com_h2ii[d];
              rn.com_fuv[d] = sw.com_fuv[d];
            }
            rn.eff_size = sw.eff_size;
            rn.kdr2_lw = sw.kdr2_lw;
            rn.kdr2_hm = sw.kdr2_hm;
            rn.kdr2_h2ii = sw.kdr2_h2ii;
            rn.fuv_flux_r2 = sw.fuv_flux_r2;
            rn.sort_id = sw.single_sort_id;
            rn.src_rank = r;
            rn.src_ord = sw.node_idx;
            remote_essential_nodes_.push_back(rn);
            return;
          }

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

            auto serve_subtree = [&](auto &&self, std::int32_t nidx) -> void {
              const auto &nd = local_nodes_[static_cast<std::size_t>(nidx)];
              const bool open_it =
                  (nd.leaf_count > 1) &&
                  should_open_for_box_set(nd.eff_size, nd.com, nd.com_lw, nd.com_hm, nd.com_h2ii,
                                          nd.com_fuv, nd.kdr2_lw, nd.kdr2_hm, nd.kdr2_h2ii,
                                          nd.fuv_flux_r2, rboxes, nb, dom_w_, per_, rq.theta);
              if (!open_it) {
                SubtreeReplyWirePOD rp{};
                for (int d = 0; d < 3; ++d) {
                  rp.com[d] = nd.com[d];
                  rp.com_lw[d] = nd.com_lw[d];
                  rp.com_hm[d] = nd.com_hm[d];
                  rp.com_h2ii[d] = nd.com_h2ii[d];
                  rp.com_fuv[d] = nd.com_fuv[d];
                }
                rp.eff_size = nd.eff_size;
                rp.kdr2_lw = nd.kdr2_lw;
                rp.kdr2_hm = nd.kdr2_hm;
                rp.kdr2_h2ii = nd.kdr2_h2ii;
                rp.fuv_flux_r2 = nd.fuv_flux_r2;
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
              if (nd.is_leaf) {
                for (int i = nd.leaf_begin; i < nd.leaf_begin + nd.leaf_count; ++i) {
                  const auto &lf = local_leaves_[static_cast<std::size_t>(
                      leaf_perm_[static_cast<std::size_t>(i)])];
                  SubtreeReplyWirePOD rp{};
                  for (int d = 0; d < 3; ++d) {
                    rp.com[d] = lf.pos[d];
                    rp.com_lw[d] = lf.pos[d];
                    rp.com_hm[d] = lf.pos[d];
                    rp.com_h2ii[d] = lf.pos[d];
                    rp.com_fuv[d] = lf.pos[d];
                  }
                  rp.eff_size = static_cast<Real>(0.0);
                  rp.kdr2_lw = lf.kdr2_lw;
                  rp.kdr2_hm = lf.kdr2_hm;
                  rp.kdr2_h2ii = lf.kdr2_h2ii;
                  rp.fuv_flux_r2 = lf.fuv_flux_r2;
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

    std::vector<SubtreeReplyWirePOD> arrived_replies;
    enzo::mpi::SparseExchangeNBXCollect<SubtreeReplyWirePOD>(
        rep_sends, enzo::mpi::Tag::kLwLetReplyNbx, MPI_COMM_WORLD, arrived_replies);

    remote_essential_nodes_.reserve(remote_essential_nodes_.size() + arrived_replies.size());
    for (const auto &rp : arrived_replies) {
      LETRemoteNode rn{};
      for (int d = 0; d < 3; ++d) {
        rn.com[d] = rp.com[d];
        rn.com_lw[d] = rp.com_lw[d];
        rn.com_hm[d] = rp.com_hm[d];
        rn.com_h2ii[d] = rp.com_h2ii[d];
        rn.com_fuv[d] = rp.com_fuv[d];
      }
      rn.eff_size = rp.eff_size;
      rn.kdr2_lw = rp.kdr2_lw;
      rn.kdr2_hm = rp.kdr2_hm;
      rn.kdr2_h2ii = rp.kdr2_h2ii;
      rn.fuv_flux_r2 = rp.fuv_flux_r2;
      rn.sort_id = rp.sort_id;
      rn.src_rank = rp.src_rank;
      rn.src_ord = rp.src_ord;
      remote_essential_nodes_.push_back(rn);
    }
  }
#endif

  // Build unified local + remote Barnes-Hut octree (when theta > 0) or pre-sorted canonical list
  // (when theta == 0) ONCE per ensure_built so every per-grid / per-brick query prunes BOTH local
  // AND remote sources in O(log N_src) without per-grid sorting or flat O(N_remote) scans!
  combined_items_.clear();
  combined_perm_.clear();
  combined_nodes_.clear();
  combined_items_.reserve(local_leaves_.size() + remote_essential_nodes_.size());
  for (const auto &lf : local_leaves_) {
    LETRemoteNode rn{};
    for (int d = 0; d < 3; ++d) {
      rn.com[d] = lf.pos[d];
      rn.com_lw[d] = lf.pos[d];
      rn.com_hm[d] = lf.pos[d];
      rn.com_h2ii[d] = lf.pos[d];
      rn.com_fuv[d] = lf.pos[d];
    }
    rn.eff_size = static_cast<Real>(0.0);
    rn.kdr2_lw = lf.kdr2_lw;
    rn.kdr2_hm = lf.kdr2_hm;
    rn.kdr2_h2ii = lf.kdr2_h2ii;
    rn.fuv_flux_r2 = lf.fuv_flux_r2;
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
    combined_perm_.resize(combined_items_.size());
    for (std::size_t i = 0; i < combined_items_.size(); ++i) {
      combined_perm_[i] = static_cast<int>(i);
    }
    Coord lo_min[3] = {combined_items_[0].com[0], combined_items_[0].com[1],
                       combined_items_[0].com[2]};
    Coord hi_max[3] = {combined_items_[0].com[0], combined_items_[0].com[1],
                       combined_items_[0].com[2]};
    for (std::size_t i = 1; i < combined_items_.size(); ++i) {
      for (int d = 0; d < 3; ++d) {
        lo_min[d] = std::min(lo_min[d], combined_items_[i].com[d]);
        hi_max[d] = std::max(hi_max[d], combined_items_[i].com[d]);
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

  valid_ = true;
  cached_star_epoch_ = star_ep;
  cached_ap_epoch_ = ap_ep;
  cached_ot_mode_sig_ = ot_mode_sig;
  cached_photon_time_ = eval_photon_time;
  theta_lw_ = req_theta;
  cached_num_target_boxes_ = n_my_boxes;
  for (int b = 0; b < n_my_boxes; ++b) {
    for (int d = 0; d < 3; ++d) {
      cached_target_boxes_[b].lo[d] = my_boxes[b].lo[d];
      cached_target_boxes_[b].hi[d] = my_boxes[b].hi[d];
    }
  }
  ++generation_;
  return SUCCESS;
}

namespace {

inline void emit_4band_node_proxies(bool single_point, const Coord com[3], const Coord com_lw[3],
                                    const Coord com_hm[3], const Coord com_h2ii[3],
                                    const Coord com_fuv[3], double kdr2_lw, double kdr2_hm,
                                    double kdr2_h2ii, double fuv_flux_r2,
                                    std::vector<LETSourceProxyPOD> &out_proxies) {
  auto same_coord = [](const Coord a[3], const Coord b[3]) noexcept -> bool {
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
  };
  if (single_point) {
    const Coord *c = (kdr2_lw > 0.0) ? com_lw : ((fuv_flux_r2 > 0.0) ? com_fuv : com);
    out_proxies.push_back(
        LETSourceProxyPOD{c[0], c[1], c[2], kdr2_lw, kdr2_hm, kdr2_h2ii, fuv_flux_r2});
    return;
  }
  const bool has_lw = (kdr2_lw > 0.0);
  const bool has_hm = (kdr2_hm > 0.0);
  const bool has_h2ii = (kdr2_h2ii > 0.0);
  const bool has_fuv = (fuv_flux_r2 > 0.0);
  const Coord *primary = has_lw ? com_lw : (has_fuv ? com_fuv : (has_hm ? com_hm : com));
  if ((!has_lw || same_coord(primary, com_lw)) && (!has_hm || same_coord(primary, com_hm)) &&
      (!has_h2ii || same_coord(primary, com_h2ii)) && (!has_fuv || same_coord(primary, com_fuv))) {
    out_proxies.push_back(LETSourceProxyPOD{primary[0], primary[1], primary[2], kdr2_lw, kdr2_hm,
                                            kdr2_h2ii, fuv_flux_r2});
    return;
  }
  struct BandItem {
    const Coord *c;
    double lw;
    double hm;
    double h2ii;
    double fuv;
  };
  BandItem items[4];
  int n = 0;
  auto push_band = [&](const Coord *bc, double lw, double hm, double h2ii, double fuv) {
    for (int i = 0; i < n; ++i) {
      if (same_coord(items[i].c, bc)) {
        items[i].lw += lw;
        items[i].hm += hm;
        items[i].h2ii += h2ii;
        items[i].fuv += fuv;
        return;
      }
    }
    items[n++] = BandItem{bc, lw, hm, h2ii, fuv};
  };
  if (has_lw)
    push_band(com_lw, kdr2_lw, 0.0, 0.0, 0.0);
  if (has_hm)
    push_band(com_hm, 0.0, kdr2_hm, 0.0, 0.0);
  if (has_h2ii)
    push_band(com_h2ii, 0.0, 0.0, kdr2_h2ii, 0.0);
  if (has_fuv)
    push_band(com_fuv, 0.0, 0.0, 0.0, fuv_flux_r2);
  for (int i = 0; i < n; ++i) {
    out_proxies.push_back(LETSourceProxyPOD{items[i].c[0], items[i].c[1], items[i].c[2],
                                            items[i].lw, items[i].hm, items[i].h2ii, items[i].fuv});
  }
}

}  // namespace

void DistributedSourceLET::emit_remote_node_proxies(
    const LETRemoteNode &rn, std::vector<LETSourceProxyPOD> &out_proxies) const {
  emit_4band_node_proxies(rn.sort_id >= 0, rn.com, rn.com_lw, rn.com_hm, rn.com_h2ii, rn.com_fuv,
                          rn.kdr2_lw, rn.kdr2_hm, rn.kdr2_h2ii, rn.fuv_flux_r2, out_proxies);
}

void DistributedSourceLET::emit_octree_node_proxies(
    const LETLocalOctreeNode &nd, std::vector<LETSourceProxyPOD> &out_proxies) const {
  emit_4band_node_proxies(nd.leaf_count <= 1, nd.com, nd.com_lw, nd.com_hm, nd.com_h2ii, nd.com_fuv,
                          nd.kdr2_lw, nd.kdr2_hm, nd.kdr2_h2ii, nd.fuv_flux_r2, out_proxies);
}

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

  std::int32_t stk[256];
  int sp = 0;
  stk[sp++] = 0;
  while (sp > 0) {
    const std::int32_t nidx = stk[--sp];
    const auto &nd = combined_nodes_[static_cast<std::size_t>(nidx)];
    const bool open_it =
        (nd.leaf_count > 1) &&
        should_open_multipole_bands(nd.eff_size, nd.com, nd.com_lw, nd.com_hm, nd.com_h2ii,
                                    nd.com_fuv, nd.kdr2_lw, nd.kdr2_hm, nd.kdr2_h2ii,
                                    nd.fuv_flux_r2, bleft, bright, dom_w_, per_, theta_lw_);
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
