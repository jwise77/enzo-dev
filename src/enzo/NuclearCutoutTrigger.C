/***********************************************************************
/
/  COSMOLOGICAL NUCLEAR CUTOUT HANDOFF TRIGGER (ENZO4 -> PASTA-LRD)
/
************************************************************************/

#include "preincludes.h"
#include "performance.h"
#include "NuclearCutoutTrigger.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <unordered_set>
#include <vector>

#include "preincludes.h"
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
#include "TopGridData.h"
#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"
#include "DumpPathHelpers.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "particles/RankActiveParticleTable.h"
#include "phys_constants.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

namespace enzo::handoff {

namespace {

double g_last_trigger_time_myr = -1.0;

struct CandidatePOD {
  double center[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  double metric_value = 0.0;
  double metric_ratio = 0.0;
  PINT id = -1;
  std::int32_t priority = 99;
  std::int32_t pad = 0;
};

struct CenterQueryPOD {
  double pos[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  PINT id = -1;
};

inline const char *ReasonForPriority(int priority) noexcept {
  switch (priority) {
    case 1:
      return "sms_accretion";
    case 2:
      return "nsc_surface_density";
    case 3:
      return "bolometric_luminosity";
    case 4:
      return "bh_obscured_inflow";
    default:
      return "";
  }
}

inline bool CandidateBeats(const CandidatePOD &a, const CandidatePOD &b) noexcept {
  if (a.priority != b.priority) {
    return a.priority < b.priority;
  }
  if (a.metric_ratio != b.metric_ratio) {
    return a.metric_ratio > b.metric_ratio;
  }
  return a.id < b.id;
}

inline double MinImageDelta(double pos_a, double pos_b, int dim) noexcept {
  double d = pos_a - pos_b;
  if (IsDomainPeriodicAxis(dim)) {
    const double w = static_cast<double>(DomainRightEdge[dim] - DomainLeftEdge[dim]);
    if (w > 0.0) {
      if (d > 0.5 * w) {
        d -= w;
      } else if (d < -0.5 * w) {
        d += w;
      }
    }
  }
  return d;
}

inline bool IsStellarParticleType(int pt) noexcept {
  return pt == PARTICLE_TYPE_STAR || pt == PARTICLE_TYPE_SINGLE_STAR ||
         pt == PARTICLE_TYPE_CLUSTER || pt == PARTICLE_TYPE_COLOR_STAR ||
         pt == PARTICLE_TYPE_INDIVIDUAL_STAR || pt == PARTICLE_TYPE_INDIVIDUAL_STAR_WD ||
         pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
         pt == PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED;
}

inline int LookupEnabledSmartStarID() noexcept {
  auto &types = get_active_particle_types();
  const auto it = types.find("SmartStar");
  if (it == types.end() || it->second == nullptr) {
    return -1;
  }
  return it->second->GetEnabledParticleID();
}

// Collects rank-local SmartStar trigger candidates (priorities 1, 3, 4) and nuclear center
// queries for the NSC surface-density check (priority 2).
void GatherLocalSmartStarCandidates(LevelHierarchyEntry *LevelArray[], int ss_id, double mass_units,
                                    double time_units, double len_units,
                                    std::vector<CandidatePOD> &cands,
                                    std::vector<CenterQueryPOD> &centers) {
  if (ss_id < 0) {
    return;
  }
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_ss = ap_table.entries(ss_id);

  const double sms_m_thr = static_cast<double>(NuclearCutoutSMSMassMsun);
  const double sms_mdot_thr = static_cast<double>(NuclearCutoutMdotMsunYr);
  const double lbol_thr = static_cast<double>(NuclearCutoutLbolErgS);
  const double nh_thr = static_cast<double>(NuclearCutoutColumnNHCm2);
  const double x_h = std::clamp(static_cast<double>(CoolData.HydrogenFractionByMass), 0.0, 1.0);

  for (ActiveParticleType *base_ap : local_ss) {
    if (base_ap == nullptr || base_ap->ShouldDelete() ||
        base_ap->ReturnBirthTime() == FLOAT_UNDEFINED) {
      continue;
    }
    auto *ss = static_cast<ActiveParticleType_SmartStar *>(base_ap);
    grid *sg = ss->ReturnCurrentGrid();
    if (sg == nullptr || sg->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const double dx = static_cast<double>(sg->GetCellWidth(0, 0));
    const double mass_conv_g = dx * dx * dx * mass_units;
    const double m_msun = std::max(0.0, ss->ReturnMass() * mass_conv_g / SolarMass);
    // CurrentAccretionRate() is already stored in code_mass / TimeUnits (dx^3 applied).
    const double mdot_code = std::max(0.0, static_cast<double>(ss->CurrentAccretionRate()));
    const double mdot_cgs = mdot_code * mass_units / time_units;
    const double mdot_msun_yr = mdot_cgs * yr_s / SolarMass;
    const FLOAT *pos = ss->ReturnPosition();

    CenterQueryPOD cq{};
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      cq.pos[d] = static_cast<double>(pos[d]);
    }
    cq.id = ss->ReturnID();
    centers.push_back(cq);

    auto emit_cand = [&](int prio, double metric, double thr) {
      if (!(thr > 0.0) && !(metric >= thr)) {
        return;
      }
      CandidatePOD c{};
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        c.center[d] = static_cast<double>(pos[d]);
      }
      c.metric_value = metric;
      c.metric_ratio = (thr > 0.0) ? (metric / thr) : (1.0 + metric);
      c.id = ss->ReturnID();
      c.priority = prio;
      cands.push_back(c);
    };

    // Priority 1: SMS mass and accretion rate threshold.
    if (ss->ParticleClass == SMS && m_msun >= sms_m_thr && mdot_msun_yr >= sms_mdot_thr) {
      const double r_m = (sms_m_thr > 0.0) ? (m_msun / sms_m_thr) : 1.0;
      const double r_md =
          (sms_mdot_thr > 0.0) ? (mdot_msun_yr / sms_mdot_thr) : (1.0 + mdot_msun_yr);
      CandidatePOD c{};
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        c.center[d] = static_cast<double>(pos[d]);
      }
      c.metric_value = mdot_msun_yr;
      c.metric_ratio = std::min(r_m, r_md);
      c.id = ss->ReturnID();
      c.priority = 1;
      cands.push_back(c);
    }

    // Priority 3: Bolometric accretion or stellar luminosity.
    double l_bol_erg_s = 0.0;
    if (ss->ParticleClass == BH && mdot_cgs > 0.0) {
      const double eta = std::clamp(static_cast<double>(ss->eta_disk), 0.0, 0.99);
      double eps = eta / (1.0 - eta);
      if (SmartStarSuperEddingtonAdjustment == TRUE && m_msun > 0.0) {
        const double l_edd =
            4.0 * pi * GravConst * (m_msun * SolarMass) * mh * 1.22 * clight / sigma_thompson;
        const double mdot_edd_16 = 16.0 * l_edd / (clight * clight);
        if (mdot_cgs > mdot_edd_16 / 16.0 && mdot_edd_16 > 0.0) {
          l_bol_erg_s = l_edd * static_cast<double>(MadauFit(Real(0.7), mdot_cgs, mdot_edd_16));
        } else {
          l_bol_erg_s = eps * mdot_cgs * clight * clight;
        }
      } else {
        l_bol_erg_s = eps * mdot_cgs * clight * clight;
      }
    } else if (ss->ParticleClass == SMS || ss->ParticleClass == POPIII ||
               ss->ParticleClass == POPII) {
      const double l_per_msun =
          (ss->LuminosityPerSolarMass > 0.0) ? ss->LuminosityPerSolarMass : 3.2e4;
      l_bol_erg_s = l_per_msun * std::min(m_msun, 1.0e5) * SolarLuminosity;
    }
    if (l_bol_erg_s >= lbol_thr) {
      emit_cand(3, l_bol_erg_s, lbol_thr);
    }

    // Priority 4: Obscured active BH inflow column density N_H.
    if (ss->ParticleClass == BH && mdot_cgs > 0.0) {
      const double r_acc_cgs = static_cast<double>(ss->AccretionRadius) * len_units;
      if (r_acc_cgs > 0.0) {
        const double m_sph_g =
            std::max(0.0, static_cast<double>(ss->mass_in_accretion_sphere)) * mass_conv_g;
        const double nh_cm2 = (x_h * m_sph_g) / (pi * r_acc_cgs * r_acc_cgs * mh);
        if (nh_cm2 >= nh_thr) {
          emit_cand(4, nh_cm2, nh_thr);
        }
      }
    }
  }
}

// Collects unique rank-local grids spanning the hierarchy (used once per particle pass).
void CollectLocalGrids(LevelHierarchyEntry *LevelArray[], std::vector<grid *> &local_grids) {
  local_grids.clear();
  std::unordered_set<grid *> seen;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber &&
          seen.insert(g).second) {
        local_grids.push_back(g);
      }
    }
  }
}

// Computes mass-weighted gas + particle COM velocity [cm/s] inside r_cut_pc around `center`.
void ComputeBulkVelocityCgs(const std::vector<grid *> &local_grids, const double center[3],
                            double r_cut_code, double mass_units, double vel_units,
                            double bulk_vel_cgs[MAX_DIMENSION]) {
  double loc_sum[4] = {0.0, 0.0, 0.0, 0.0};  // m, m*vx, m*vy, m*vz (g, g*cm/s)
  const double r2_max = r_cut_code * r_cut_code;
  for (grid *g : local_grids) {
    const int n_part = g->ReturnNumberOfParticles();
    const int n_ap = g->ReturnNumberOfActiveParticles();
    const int nbf = g->ReturnNumberOfBaryonFields();
    if (nbf <= 0 && n_part <= 0 && n_ap <= 0) {
      continue;
    }
    const double dx = static_cast<double>(g->GetCellWidth(0, 0));
    const double vol_code = dx * dx * dx;
    const double cell_mass_g = vol_code * mass_units;
    if (nbf > 0) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      int dens_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0;
      if (g->IdentifyPhysicalQuantities(dens_n, ge_n, v1_n, v2_n, v3_n, te_n) == SUCCESS) {
        const Real *rho = g->AccessBaryonField(dens_n);
        const Real *vx = g->AccessBaryonField(v1_n);
        const Real *vy = g->AccessBaryonField(v2_n);
        const Real *vz = g->AccessBaryonField(v3_n);
        const int nx = g->GetGridDimension(0);
        const int ny = g->GetGridDimension(1);
        for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
          const double cz = static_cast<double>(g->GetCellLeftEdge(2, k)) + 0.5 * dx;
          const double dz = MinImageDelta(cz, center[2], 2);
          if (std::fabs(dz) > r_cut_code) {
            continue;
          }
          for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
            const double cy = static_cast<double>(g->GetCellLeftEdge(1, j)) + 0.5 * dx;
            const double dy = MinImageDelta(cy, center[1], 1);
            if (dy * dy + dz * dz > r2_max) {
              continue;
            }
            for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
              const double cx = static_cast<double>(g->GetCellLeftEdge(0, i)) + 0.5 * dx;
              const double dxp = MinImageDelta(cx, center[0], 0);
              if (dxp * dxp + dy * dy + dz * dz > r2_max) {
                continue;
              }
              const int idx = (k * ny + j) * nx + i;
              const double mg = std::max(0.0, static_cast<double>(rho[idx])) * cell_mass_g;
              loc_sum[0] += mg;
              loc_sum[1] += mg * static_cast<double>(vx[idx]) * vel_units;
              loc_sum[2] += mg * static_cast<double>(vy[idx]) * vel_units;
              loc_sum[3] += mg * static_cast<double>(vz[idx]) * vel_units;
            }
          }
        }
      }
    }
    if (n_part > 0) {
      g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      const Real *pmass = g->GetParticleMassHost();
      const FLOAT *px = g->GetParticlePositionHost(0);
      const FLOAT *py = g->GetParticlePositionHost(1);
      const FLOAT *pz = g->GetParticlePositionHost(2);
      const Real *pvx = g->GetParticleVelocityHost(0);
      const Real *pvy = g->GetParticleVelocityHost(1);
      const Real *pvz = g->GetParticleVelocityHost(2);
      for (int p = 0; p < n_part; ++p) {
        const double mp = static_cast<double>(pmass[p]) * cell_mass_g;
        if (!(mp > 0.0)) {
          continue;
        }
        const double dxp = MinImageDelta(static_cast<double>(px[p]), center[0], 0);
        const double dyp = MinImageDelta(static_cast<double>(py[p]), center[1], 1);
        const double dzp = MinImageDelta(static_cast<double>(pz[p]), center[2], 2);
        if (dxp * dxp + dyp * dyp + dzp * dzp > r2_max) {
          continue;
        }
        loc_sum[0] += mp;
        loc_sum[1] += mp * static_cast<double>(pvx[p]) * vel_units;
        loc_sum[2] += mp * static_cast<double>(pvy[p]) * vel_units;
        loc_sum[3] += mp * static_cast<double>(pvz[p]) * vel_units;
      }
    }
  }
  double glb_sum[4] = {loc_sum[0], loc_sum[1], loc_sum[2], loc_sum[3]};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(loc_sum, glb_sum, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    bulk_vel_cgs[d] = (glb_sum[0] > 0.0) ? (glb_sum[1 + d] / glb_sum[0]) : 0.0;
  }
}

std::string EscapeJsonString(const char *s) {
  std::string out;
  if (s == nullptr) {
    return out;
  }
  for (const char *p = s; *p != '\0'; ++p) {
    if (*p == '"' || *p == '\\') {
      out.push_back('\\');
    }
    out.push_back(*p);
  }
  return out;
}

}  // namespace

void ResetNuclearCutoutTriggerState() noexcept {
  g_last_trigger_time_myr = -1.0;
}

// Evaluates all four handoff triggers across MPI ranks and returns the canonical winner.
NuclearCutoutTriggerDecision EvaluateNuclearCutoutTriggers(LevelHierarchyEntry *LevelArray[],
                                                           const TopGridData &MetaData) {
  NuclearCutoutTriggerDecision decision{};
  if (LevelArray == nullptr || LevelArray[0] == nullptr || LevelArray[0]->GridData == nullptr) {
    return decision;
  }

  // Step 1: Compute physical unit conversions at MetaData.Time.
  Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
  if (GetUnits(&du, &lu, &tu, &tiu, &vu, MetaData.Time) == FAIL) {
    ENZO_FAIL("EvaluateNuclearCutoutTriggers: GetUnits failed.");
  }
  const double len_units = static_cast<double>(lu);
  const double time_units = static_cast<double>(tiu);
  const double vel_units = static_cast<double>(vu);
  const double mass_units = static_cast<double>(du) * len_units * len_units * len_units;

  // Step 2: Gather local SmartStar triggers (1, 3, 4) and candidate nuclear centers.
  const int ss_id = LookupEnabledSmartStarID();
  std::vector<CandidatePOD> cands;
  std::vector<CenterQueryPOD> local_centers;
  GatherLocalSmartStarCandidates(LevelArray, ss_id, mass_units, time_units, len_units, cands,
                                 local_centers);

  std::vector<grid *> local_grids;
  CollectLocalGrids(LevelArray, local_grids);

  // Also include finalized stellar particles as NSC center seeds when SmartStars are absent.
  if (local_centers.empty()) {
    for (grid *g : local_grids) {
      const int n_part = g->ReturnNumberOfParticles();
      if (n_part <= 0) {
        continue;
      }
      g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      double best_m = 0.0;
      CenterQueryPOD best_cq{};
      bool found = false;
      const double dx = static_cast<double>(g->GetCellWidth(0, 0));
      const double cell_mass_g = dx * dx * dx * mass_units;
      const int *ptype = g->GetParticleTypeHost();
      const Real *pmass = g->GetParticleMassHost();
      const PINT *pnum = g->GetParticleNumberHost();
      const FLOAT *px = g->GetParticlePositionHost(0);
      const FLOAT *py = g->GetParticlePositionHost(1);
      const FLOAT *pz = g->GetParticlePositionHost(2);
      for (int p = 0; p < n_part; ++p) {
        if (!IsStellarParticleType(ptype[p])) {
          continue;
        }
        const double mp = static_cast<double>(pmass[p]) * cell_mass_g;
        if (mp > best_m || (mp == best_m && pnum[p] < best_cq.id)) {
          best_m = mp;
          best_cq.pos[0] = static_cast<double>(px[p]);
          best_cq.pos[1] = static_cast<double>(py[p]);
          best_cq.pos[2] = static_cast<double>(pz[p]);
          best_cq.id = pnum[p];
          found = true;
        }
      }
      if (found) {
        local_centers.push_back(best_cq);
      }
    }
  }

  // Step 3: Gather all nuclear center queries across ranks and sum stellar mass (< 10 pc).
  std::vector<CenterQueryPOD> all_centers = local_centers;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int loc_nc = static_cast<int>(local_centers.size());
    std::vector<int> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_nc, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> disp(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot_nc = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      disp[static_cast<std::size_t>(r)] = tot_nc;
      tot_nc += cnts[static_cast<std::size_t>(r)];
    }
    all_centers.resize(static_cast<std::size_t>(tot_nc));
    if (tot_nc > 0) {
      constexpr int kCqBytes = static_cast<int>(sizeof(CenterQueryPOD));
      std::vector<int> bcnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      std::vector<int> bdisp(static_cast<std::size_t>(NumberOfProcessors), 0);
      for (int r = 0; r < NumberOfProcessors; ++r) {
        bcnts[static_cast<std::size_t>(r)] = cnts[static_cast<std::size_t>(r)] * kCqBytes;
        bdisp[static_cast<std::size_t>(r)] = disp[static_cast<std::size_t>(r)] * kCqBytes;
      }
      MPI_Allgatherv(loc_nc > 0 ? local_centers.data() : nullptr, loc_nc * kCqBytes, MPI_BYTE,
                     all_centers.data(), bcnts.data(), bdisp.data(), MPI_BYTE, MPI_COMM_WORLD);
    }
  }
#endif

  if (!all_centers.empty()) {
    const double r_nsc_code = 10.0 * pc_cm / len_units;
    const double r_nsc_sq = r_nsc_code * r_nsc_code;
    std::vector<double> loc_m_star(all_centers.size(), 0.0);
    for (grid *g : local_grids) {
      const int n_part = g->ReturnNumberOfParticles();
      const int n_ap = g->ReturnNumberOfActiveParticles();
      if (n_part <= 0 && n_ap <= 0) {
        continue;
      }
      const double dx = static_cast<double>(g->GetCellWidth(0, 0));
      const double cell_mass_msun = dx * dx * dx * mass_units / SolarMass;
      if (n_part > 0) {
        g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        const int *ptype = g->GetParticleTypeHost();
        const Real *pmass = g->GetParticleMassHost();
        const FLOAT *px = g->GetParticlePositionHost(0);
        const FLOAT *py = g->GetParticlePositionHost(1);
        const FLOAT *pz = g->GetParticlePositionHost(2);
        for (int p = 0; p < n_part; ++p) {
          if (!IsStellarParticleType(ptype[p])) {
            continue;
          }
          const double mp = static_cast<double>(pmass[p]) * cell_mass_msun;
          if (!(mp > 0.0)) {
            continue;
          }
          for (std::size_t ci = 0; ci < all_centers.size(); ++ci) {
            const double dxp =
                MinImageDelta(static_cast<double>(px[p]), all_centers[ci].pos[0], 0);
            const double dyp =
                MinImageDelta(static_cast<double>(py[p]), all_centers[ci].pos[1], 1);
            const double dzp =
                MinImageDelta(static_cast<double>(pz[p]), all_centers[ci].pos[2], 2);
            if (dxp * dxp + dyp * dyp + dzp * dzp < r_nsc_sq) {
              loc_m_star[ci] += mp;
            }
          }
        }
      }
      auto &ap_list = g->ReturnActiveParticles();
      for (int ai = 0; ai < n_ap; ++ai) {
        ActiveParticleType *ap = ap_list[ai];
        if (ap == nullptr || ap->ShouldDelete() || ap->ReturnBirthTime() == FLOAT_UNDEFINED) {
          continue;
        }
        if (ss_id >= 0 && ap->GetEnabledParticleID() == ss_id &&
            static_cast<ActiveParticleType_SmartStar *>(ap)->ParticleClass == BH) {
          continue;
        }
        const double mp = ap->ReturnMass() * cell_mass_msun;
        if (!(mp > 0.0)) {
          continue;
        }
        const FLOAT *apos = ap->ReturnPosition();
        for (std::size_t ci = 0; ci < all_centers.size(); ++ci) {
          const double dxp = MinImageDelta(static_cast<double>(apos[0]), all_centers[ci].pos[0], 0);
          const double dyp = MinImageDelta(static_cast<double>(apos[1]), all_centers[ci].pos[1], 1);
          const double dzp = MinImageDelta(static_cast<double>(apos[2]), all_centers[ci].pos[2], 2);
          if (dxp * dxp + dyp * dyp + dzp * dzp < r_nsc_sq) {
            loc_m_star[ci] += mp;
          }
        }
      }
    }
    std::vector<double> glb_m_star = loc_m_star;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(loc_m_star.data(), glb_m_star.data(), static_cast<int>(all_centers.size()),
                    MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    const double sigma_thr = static_cast<double>(NuclearCutoutNSCSigmaMsunPc2);
    const double area_pc2 = pi * 100.0;
    for (std::size_t ci = 0; ci < all_centers.size(); ++ci) {
      const double sigma_star = glb_m_star[ci] / area_pc2;
      if (sigma_star >= sigma_thr && sigma_thr > 0.0) {
        CandidatePOD c{};
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          c.center[d] = all_centers[ci].pos[d];
        }
        c.metric_value = sigma_star;
        c.metric_ratio = sigma_star / sigma_thr;
        c.id = all_centers[ci].id;
        c.priority = 2;
        cands.push_back(c);
      }
    }
  }

  // Step 4: Choose canonical global winning candidate deterministically across all ranks.
  CandidatePOD best{};
  for (const CandidatePOD &c : cands) {
    if (CandidateBeats(c, best)) {
      best = c;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<CandidatePOD> rank_best(static_cast<std::size_t>(NumberOfProcessors));
    constexpr int kCandBytes = static_cast<int>(sizeof(CandidatePOD));
    MPI_Allgather(&best, kCandBytes, MPI_BYTE, rank_best.data(), kCandBytes, MPI_BYTE,
                  MPI_COMM_WORLD);
    for (const CandidatePOD &c : rank_best) {
      if (CandidateBeats(c, best)) {
        best = c;
      }
    }
  }
#endif
  if (best.priority > 4) {
    return decision;
  }

  decision.triggered = true;
  decision.priority = best.priority;
  decision.reason = ReasonForPriority(best.priority);
  decision.metric_value = best.metric_value;
  decision.metric_ratio = best.metric_ratio;
  decision.target_id = best.id;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    decision.center_code[d] = static_cast<Coord>(best.center[d]);
  }
  const double r_cut_code = static_cast<double>(NuclearCutoutRadiusPc) * pc_cm / len_units;
  ComputeBulkVelocityCgs(local_grids, best.center, r_cut_code, mass_units, vel_units,
                         decision.bulk_vel_cgs);
  return decision;
}

// Evaluates triggers after CheckForOutput, checkpoints on demand, and logs a JSONL record.
int MaybeTriggerNuclearCutoutDump(HierarchyEntry *TopGrid, LevelHierarchyEntry *LevelArray[],
                                  TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                                  ImplicitProblemABC *ImplicitSolver,
#endif
                                  int Restart) {
  if (NuclearCutoutTrigger <= 0 || Restart == TRUE) {
    return SUCCESS;
  }

  Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
  if (GetUnits(&du, &lu, &tu, &tiu, &vu, MetaData.Time) == FAIL) {
    return FAIL;
  }
  const double now_myr = static_cast<double>(MetaData.Time) * static_cast<double>(tiu) / Myr_s;
  const double min_dt_myr = static_cast<double>(NuclearCutoutMinIntervalMyr);
  if (g_last_trigger_time_myr >= 0.0 && (now_myr - g_last_trigger_time_myr) < min_dt_myr) {
    return SUCCESS;
  }

  const NuclearCutoutTriggerDecision dec = EvaluateNuclearCutoutTriggers(LevelArray, MetaData);
  if (!dec.triggered) {
    return SUCCESS;
  }
  g_last_trigger_time_myr = now_myr;

  // Step 1: Write a collective Enzo snapshot if CheckForOutput did not emit one this cycle.
  char output_label[512];
  output_label[0] = '\0';
  if (MetaData.WroteData == FALSE && TopGrid != nullptr && Exterior != nullptr) {
    const int dump_num = MetaData.DataDumpNumber++;
    if (MetaData.DataDumpDir != nullptr && MetaData.DataDumpDir[0] != '\0') {
      enzo::format_to_buf(output_label, sizeof(output_label), "{}{:04d}/{}{:04d}",
                          MetaData.DataDumpDir, dump_num, MetaData.DataDumpName, dump_num);
    } else {
      enzo::format_to_buf(output_label, sizeof(output_label), "{}{:04d}", MetaData.DataDumpName,
                          dump_num);
    }
    Group_WriteAllData(MetaData.DataDumpName, dump_num, TopGrid, MetaData, Exterior
#ifdef TRANSFER
                       ,
                       ImplicitSolver
#endif
    );
    MetaData.WroteData = TRUE;
  } else {
    const int last_num = std::max(0, MetaData.DataDumpNumber - 1);
    if (MetaData.DataDumpDir != nullptr && MetaData.DataDumpDir[0] != '\0') {
      enzo::format_to_buf(output_label, sizeof(output_label), "{}{:04d}/{}{:04d}",
                          MetaData.DataDumpDir, last_num, MetaData.DataDumpName, last_num);
    } else {
      enzo::format_to_buf(output_label, sizeof(output_label), "{}{:04d}",
                          MetaData.DataDumpName != nullptr ? MetaData.DataDumpName : "data",
                          last_num);
    }
  }

  // Step 2: Compute current redshift and append one JSON-lines record on ROOT_PROCESSOR.
  double redshift = 0.0;
  if (ComovingCoordinates) {
    FLOAT a_now = 1, dadt = 0;
    if (CosmologyComputeExpansionFactor(MetaData.Time, &a_now, &dadt) == SUCCESS &&
        a_now > FLOAT(0)) {
      redshift = (1.0 / static_cast<double>(a_now)) - 1.0;
    }
  }

  int root_ok = 1;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const char *mpath =
        (NuclearCutoutManifestFilename != nullptr && NuclearCutoutManifestFilename[0] != '\0')
            ? NuclearCutoutManifestFilename
            : "nuclear_cutout_triggers.jsonl";
    FILE *fp = std::fopen(mpath, "a");
    if (fp == nullptr) {
      root_ok = 0;
    } else {
      const std::string esc_out = EscapeJsonString(output_label);
      const std::string esc_reason = EscapeJsonString(dec.reason);
      enzo::print(fp,
                  "{{\"output_name\":\"{}\",\"cycle\":{},\"redshift\":{:.9g},\"time_code\":{:.17g},"
                  "\"trigger_reason\":\"{}\",\"metric_value\":{:.9g},\"target_id\":{},"
                  "\"r_cut_pc\":{:.9g},\"center_code\":[{:.17g},{:.17g},{:.17g}],"
                  "\"bulk_vel_cgs\":[{:.17g},{:.17g},{:.17g}]}}\n",
                  esc_out, MetaData.CycleNumber, redshift, static_cast<double>(MetaData.Time),
                  esc_reason, dec.metric_value, static_cast<std::int64_t>(dec.target_id),
                  static_cast<double>(NuclearCutoutRadiusPc),
                  static_cast<double>(dec.center_code[0]), static_cast<double>(dec.center_code[1]),
                  static_cast<double>(dec.center_code[2]), dec.bulk_vel_cgs[0], dec.bulk_vel_cgs[1],
                  dec.bulk_vel_cgs[2]);
      std::fclose(fp);
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  if (root_ok == 0) {
    ENZO_VFAIL("MaybeTriggerNuclearCutoutDump: failed to open manifest '{}' for append.",
               NuclearCutoutManifestFilename);
  }
  return SUCCESS;
}

}  // namespace enzo::handoff
