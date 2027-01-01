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
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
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
#include "EnzoSubgridKernels.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "phys_constants.h"

extern char LastFileNameWritten[MAX_LINE_LENGTH];

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

namespace enzo::handoff {

namespace {

double g_last_trigger_time_myr = -1.0;
bool g_cooldown_seeded = false;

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

struct StarSeedPOD {
  double pos[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  double mass_g = 0.0;
  PINT id = -1;
  std::int32_t valid = 0;
  std::int32_t pad = 0;
};

struct LocalGridEntry {
  grid *g = nullptr;
  int level = 0;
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

inline bool StarSeedBeats(const StarSeedPOD &a, const StarSeedPOD &b) noexcept {
  if (a.valid == 0) {
    return false;
  }
  if (b.valid == 0) {
    return true;
  }
  if (a.mass_g != b.mass_g) {
    return a.mass_g > b.mass_g;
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

// Computes physical bolometric luminosity [erg/s] for a SmartStar particle without
// reading the class-static ionizing photon yield `LuminosityPerSolarMass` [photons/s/Msun].
double ComputeSmartStarBolometricLumErgS(const ActiveParticleType_SmartStar *ss, double m_msun,
                                         double mdot_cgs) noexcept {
  if (ss->ParticleClass == BH && mdot_cgs > 0.0) {
    const double eta = std::clamp(static_cast<double>(ss->eta_disk), 1.0e-6, 0.99);
    const double eps = eta / (1.0 - eta);
    if (SmartStarSuperEddingtonAdjustment == TRUE && m_msun > 0.0) {
      const double l_edd =
          4.0 * pi * GravConst * (m_msun * SolarMass) * mh * 1.22 * clight / sigma_thompson;
      const double mdot_edd_16 = 16.0 * l_edd / (clight * clight);
      const double mdot_edd =
          enzo::subgrid::ComputeEddingtonAccretionRateCGS(m_msun * SolarMass, eta);
      if (mdot_cgs > mdot_edd && mdot_edd_16 > 0.0) {
        return l_edd * static_cast<double>(MadauFit(Real(0.7), mdot_cgs, mdot_edd_16));
      }
    }
    return eps * mdot_cgs * clight * clight;
  }
  if (ss->ParticleClass == SMS) {
    // Radiation-pressure-supported SMS near the Eddington limit (~3.2e4 Lsun/Msun).
    return 3.2e4 * std::min(m_msun, 1.0e5) * SolarLuminosity;
  }
  if (ss->ParticleClass == POPIII && m_msun > 1.0) {
    // Schaerer (2002) Table 3 ZAMS bolometric fit capped at the Eddington ceiling.
    const double mc = std::min(m_msun, 500.0);
    const double lm = std::log10(mc);
    const double l_lsun_mc = std::pow(10.0, 1.105 + 3.689 * lm - 0.454 * lm * lm);
    const double l_lsun = (m_msun > 500.0) ? (l_lsun_mc * (m_msun / 500.0)) : l_lsun_mc;
    return std::min(l_lsun, 3.2e4 * m_msun) * SolarLuminosity;
  }
  if (ss->ParticleClass == POPII && m_msun > 0.0) {
    // Young ZAMS SSP bolometric light-to-mass ratio (~1.0e3 Lsun/Msun; Starburst99).
    return 1.0e3 * m_msun * SolarLuminosity;
  }
  return 0.0;
}

// Collects rank-local SmartStar trigger candidates (priorities 1, 3, 4) and nuclear center
// queries for the NSC surface-density check (priority 2).
void GatherLocalSmartStarCandidates(LevelHierarchyEntry *LevelArray[], int ss_id, double mass_units,
                                    double time_units, double len_units,
                                    const NuclearCutoutConfig &cfg,
                                    std::vector<CandidatePOD> &cands,
                                    std::vector<CenterQueryPOD> &centers) {
  if (ss_id < 0) {
    return;
  }
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_ss = ap_table.entries(ss_id);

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
      if (!(thr > 0.0) || !(metric >= thr)) {
        return;
      }
      CandidatePOD c{};
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        c.center[d] = static_cast<double>(pos[d]);
      }
      c.metric_value = metric;
      c.metric_ratio = metric / thr;
      c.id = ss->ReturnID();
      c.priority = prio;
      cands.push_back(c);
    };

    // Priority 1: SMS mass and accretion rate threshold.
    if (ss->ParticleClass == SMS && m_msun >= cfg.sms_mass_msun &&
        mdot_msun_yr >= cfg.mdot_msun_yr) {
      const double r_m = (cfg.sms_mass_msun > 0.0) ? (m_msun / cfg.sms_mass_msun) : 1.0;
      const double r_md =
          (cfg.mdot_msun_yr > 0.0) ? (mdot_msun_yr / cfg.mdot_msun_yr) : (1.0 + mdot_msun_yr);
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
    const double l_bol_erg_s = ComputeSmartStarBolometricLumErgS(ss, m_msun, mdot_cgs);
    if (l_bol_erg_s >= cfg.lbol_erg_s) {
      emit_cand(3, l_bol_erg_s, cfg.lbol_erg_s);
    }

    // Priority 4: Obscured active BH inflow column density N_H.
    if (ss->ParticleClass == BH && mdot_cgs > 0.0) {
      const double r_acc_cgs = static_cast<double>(ss->AccretionRadius) * len_units;
      if (r_acc_cgs > 0.0) {
        const double m_sph_g =
            std::max(0.0, static_cast<double>(ss->mass_in_accretion_sphere)) * mass_conv_g;
        const double nh_cm2 = (x_h * m_sph_g) / (pi * r_acc_cgs * r_acc_cgs * mh);
        if (nh_cm2 >= cfg.column_nh_cm2) {
          emit_cand(4, nh_cm2, cfg.column_nh_cm2);
        }
      }
    }
  }
}

// Collects unique rank-local grids along with their AMR level index.
void CollectLocalGrids(LevelHierarchyEntry *LevelArray[],
                       std::vector<LocalGridEntry> &local_grids) {
  local_grids.clear();
  std::unordered_set<grid *> seen;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber &&
          seen.insert(g).second) {
        local_grids.push_back(LocalGridEntry{g, lvl});
      }
    }
  }
}

// Gathers SmartStar nuclear centers globally; when SmartStars are globally absent across all
// ranks, deterministically selects the single highest-mass finalized stellar particle globally.
void GatherGlobalNuclearCenters(const std::vector<CenterQueryPOD> &local_ss_centers,
                                const std::vector<LocalGridEntry> &local_grids, double mass_units,
                                std::vector<CenterQueryPOD> &all_centers) {
  all_centers = local_ss_centers;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int loc_nc = static_cast<int>(local_ss_centers.size());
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
      MPI_Allgatherv(loc_nc > 0 ? local_ss_centers.data() : nullptr, loc_nc * kCqBytes, MPI_BYTE,
                     all_centers.data(), bcnts.data(), bdisp.data(), MPI_BYTE, MPI_COMM_WORLD);
    }
  }
#endif
  if (!all_centers.empty()) {
    return;
  }

  // Fallback only when no SmartStar exists anywhere in the hierarchy: reduce the single global
  // maximum-mass finalized stellar particle so seeding is invariant to rank count & grid splits.
  StarSeedPOD local_best{};
  for (const LocalGridEntry &entry : local_grids) {
    grid *g = entry.g;
    const int n_part = g->ReturnNumberOfParticles();
    if (n_part <= 0) {
      continue;
    }
    g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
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
      if (!(mp > 0.0)) {
        continue;
      }
      StarSeedPOD cand{};
      cand.pos[0] = static_cast<double>(px[p]);
      cand.pos[1] = static_cast<double>(py[p]);
      cand.pos[2] = static_cast<double>(pz[p]);
      cand.mass_g = mp;
      cand.id = pnum[p];
      cand.valid = 1;
      if (StarSeedBeats(cand, local_best)) {
        local_best = cand;
      }
    }
  }

  StarSeedPOD global_best = local_best;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<StarSeedPOD> all_seeds(static_cast<std::size_t>(NumberOfProcessors));
    constexpr int kSeedBytes = static_cast<int>(sizeof(StarSeedPOD));
    MPI_Allgather(&local_best, kSeedBytes, MPI_BYTE, all_seeds.data(), kSeedBytes, MPI_BYTE,
                  MPI_COMM_WORLD);
    for (const StarSeedPOD &s : all_seeds) {
      if (StarSeedBeats(s, global_best)) {
        global_best = s;
      }
    }
  }
#endif
  if (global_best.valid != 0) {
    CenterQueryPOD cq{};
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      cq.pos[d] = global_best.pos[d];
    }
    cq.id = global_best.id;
    all_centers.push_back(cq);
  }
}

// Evaluates stellar surface density Sigma_* within 10 pc around every candidate center.
void AppendNSCSurfaceDensityCandidates(const std::vector<CenterQueryPOD> &all_centers,
                                       const std::vector<LocalGridEntry> &local_grids, int ss_id,
                                       double mass_units, double len_units,
                                       const NuclearCutoutConfig &cfg,
                                       std::vector<CandidatePOD> &cands) {
  if (all_centers.empty()) {
    return;
  }
  const double r_nsc_code = 10.0 * pc_cm / len_units;
  const double r_nsc_sq = r_nsc_code * r_nsc_code;
  std::vector<double> loc_m_star(all_centers.size(), 0.0);
  for (const LocalGridEntry &entry : local_grids) {
    grid *g = entry.g;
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
          const double dxp = MinImageDelta(static_cast<double>(px[p]), all_centers[ci].pos[0], 0);
          const double dyp = MinImageDelta(static_cast<double>(py[p]), all_centers[ci].pos[1], 1);
          const double dzp = MinImageDelta(static_cast<double>(pz[p]), all_centers[ci].pos[2], 2);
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
  const double area_pc2 = pi * 100.0;
  for (std::size_t ci = 0; ci < all_centers.size(); ++ci) {
    const double sigma_star = glb_m_star[ci] / area_pc2;
    if (cfg.nsc_sigma_msun_pc2 > 0.0 && sigma_star >= cfg.nsc_sigma_msun_pc2) {
      CandidatePOD c{};
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        c.center[d] = all_centers[ci].pos[d];
      }
      c.metric_value = sigma_star;
      c.metric_ratio = sigma_star / cfg.nsc_sigma_msun_pc2;
      c.id = all_centers[ci].id;
      c.priority = 2;
      cands.push_back(c);
    }
  }
}

// Computes mass-weighted uncovered AMR leaf gas + standard + active particle COM velocity [cm/s]
// inside r_cut_code around `center`.
void ComputeBulkVelocityCgs(LevelHierarchyEntry *LevelArray[],
                            const std::vector<LocalGridEntry> &local_grids, const double center[3],
                            double r_cut_code, double mass_units, double vel_units,
                            double bulk_vel_cgs[MAX_DIMENSION]) {
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray);

  double loc_sum[4] = {0.0, 0.0, 0.0, 0.0};  // m, m*vx, m*vy, m*vz (g, g*cm/s)
  const double r2_max = r_cut_code * r_cut_code;
  for (const LocalGridEntry &entry : local_grids) {
    grid *g = entry.g;
    const int lvl = entry.level;
    const int n_part = g->ReturnNumberOfParticles();
    const int n_ap = g->ReturnNumberOfActiveParticles();
    const int nbf = g->ReturnNumberOfBaryonFields();
    if (nbf <= 0 && n_part <= 0 && n_ap <= 0) {
      continue;
    }
    const double dx = static_cast<double>(g->GetCellWidth(0, 0));
    const double vol_code = dx * dx * dx;
    const double cell_mass_g = vol_code * mass_units;
    const bool has_finer =
        (lvl + 1 < MAX_DEPTH_OF_HIERARCHY) && (aabb.num_grids_on_level(lvl + 1) > 0);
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
              if (has_finer) {
                const Coord cell_pt[3] = {static_cast<Coord>(cx), static_cast<Coord>(cy),
                                          static_cast<Coord>(cz)};
                if (aabb.point_in_any_grid(lvl + 1, cell_pt)) {
                  continue;
                }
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
    if (n_ap > 0) {
      auto &ap_list = g->ReturnActiveParticles();
      for (int ai = 0; ai < n_ap; ++ai) {
        ActiveParticleType *ap = ap_list[ai];
        if (ap == nullptr || ap->ShouldDelete() || ap->ReturnBirthTime() == FLOAT_UNDEFINED) {
          continue;
        }
        const double mp = ap->ReturnMass() * cell_mass_g;
        if (!(mp > 0.0)) {
          continue;
        }
        const FLOAT *apos = ap->ReturnPosition();
        const double dxp = MinImageDelta(static_cast<double>(apos[0]), center[0], 0);
        const double dyp = MinImageDelta(static_cast<double>(apos[1]), center[1], 1);
        const double dzp = MinImageDelta(static_cast<double>(apos[2]), center[2], 2);
        if (dxp * dxp + dyp * dyp + dzp * dzp > r2_max) {
          continue;
        }
        const Real *avel = ap->ReturnVelocity();
        loc_sum[0] += mp;
        loc_sum[1] += mp * static_cast<double>(avel[0]) * vel_units;
        loc_sum[2] += mp * static_cast<double>(avel[1]) * vel_units;
        loc_sum[3] += mp * static_cast<double>(avel[2]) * vel_units;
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

// Seeds `g_last_trigger_time_myr` once on checkpoint restart from the last valid JSONL line.
void SeedCooldownFromManifestIfNeeded(const std::string &mpath, double time_units,
                                      FLOAT current_time) {
  if (g_cooldown_seeded || !(current_time > FLOAT(0))) {
    return;
  }
  g_cooldown_seeded = true;
  double seeded_myr = -1.0;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::ifstream ifs(mpath);
    if (ifs.is_open()) {
      std::string line, last_line;
      while (std::getline(ifs, line)) {
        if (line.find_first_not_of(" \t\r\n") != std::string::npos) {
          last_line = line;
        }
      }
      const std::string key = "\"time_code\":";
      const std::size_t pos = last_line.find(key);
      if (pos != std::string::npos) {
        const char *start = last_line.c_str() + pos + key.size();
        char *endptr = nullptr;
        const double t_code = std::strtod(start, &endptr);
        if (endptr != start && std::isfinite(t_code) && t_code >= 0.0) {
          seeded_myr = t_code * time_units / Myr_s;
        }
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&seeded_myr, 1, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  if (seeded_myr >= 0.0) {
    g_last_trigger_time_myr = seeded_myr;
  }
}

}  // namespace

NuclearCutoutConfig &GlobalNuclearCutoutConfig() noexcept {
  static NuclearCutoutConfig instance;
  return instance;
}

void ResetNuclearCutoutConfigDefaults() noexcept {
  GlobalNuclearCutoutConfig().reset_defaults();
}

// Parses one parameter-file line into NuclearCutoutConfig. Returns number of matched parameters.
int ReadNuclearCutoutParam(const char *line, NuclearCutoutConfig &cfg) {
  int ret = 0;
  char dummy[MAX_LINE_LENGTH];
  ret += enzo::read_param(line, "NuclearCutoutTrigger", cfg.trigger);
  ret += enzo::read_param(line, "NuclearCutoutSMSMassMsun", cfg.sms_mass_msun);
  ret += enzo::read_param(line, "NuclearCutoutMdotMsunYr", cfg.mdot_msun_yr);
  ret += enzo::read_param(line, "NuclearCutoutNSCSigmaMsunPc2", cfg.nsc_sigma_msun_pc2);
  ret += enzo::read_param(line, "NuclearCutoutLbolErgS", cfg.lbol_erg_s);
  ret += enzo::read_param(line, "NuclearCutoutColumnNHCm2", cfg.column_nh_cm2);
  ret += enzo::read_param(line, "NuclearCutoutMinIntervalMyr", cfg.min_interval_myr);
  ret += enzo::read_param(line, "NuclearCutoutRadiusPc", cfg.radius_pc);
  if (enzo::read_param_str(line, "NuclearCutoutManifestFilename", dummy, MAX_LINE_LENGTH) == 1) {
    cfg.manifest_filename = dummy;
    ret++;
  }
  return ret;
}

// Validates NuclearCutoutConfig bounds and finiteness at startup, aborting via ENZO_VFAIL.
void ValidateNuclearCutoutConfig(const NuclearCutoutConfig &cfg) {
  if (cfg.trigger != 0 && cfg.trigger != 1) {
    ENZO_VFAIL("NuclearCutoutTrigger = {} must be 0 (off) or 1 (on).\n", cfg.trigger);
  }
  if (!std::isfinite(cfg.sms_mass_msun) || !(cfg.sms_mass_msun > 0.0)) {
    ENZO_VFAIL("NuclearCutoutSMSMassMsun = {:g} must be finite and > 0.\n", cfg.sms_mass_msun);
  }
  if (!std::isfinite(cfg.mdot_msun_yr) || cfg.mdot_msun_yr < 0.0) {
    ENZO_VFAIL("NuclearCutoutMdotMsunYr = {:g} must be finite and >= 0.\n", cfg.mdot_msun_yr);
  }
  if (!std::isfinite(cfg.nsc_sigma_msun_pc2) || !(cfg.nsc_sigma_msun_pc2 > 0.0)) {
    ENZO_VFAIL("NuclearCutoutNSCSigmaMsunPc2 = {:g} must be finite and > 0.\n",
               cfg.nsc_sigma_msun_pc2);
  }
  if (!std::isfinite(cfg.lbol_erg_s) || !(cfg.lbol_erg_s > 0.0)) {
    ENZO_VFAIL("NuclearCutoutLbolErgS = {:g} must be finite and > 0.\n", cfg.lbol_erg_s);
  }
  if (!std::isfinite(cfg.column_nh_cm2) || !(cfg.column_nh_cm2 > 0.0)) {
    ENZO_VFAIL("NuclearCutoutColumnNHCm2 = {:g} must be finite and > 0.\n", cfg.column_nh_cm2);
  }
  if (!std::isfinite(cfg.min_interval_myr) || cfg.min_interval_myr < 0.0) {
    ENZO_VFAIL("NuclearCutoutMinIntervalMyr = {:g} must be finite and >= 0.\n",
               cfg.min_interval_myr);
  }
  if (!std::isfinite(cfg.radius_pc) || !(cfg.radius_pc > 0.0)) {
    ENZO_VFAIL("NuclearCutoutRadiusPc = {:g} must be finite and > 0.\n", cfg.radius_pc);
  }
  if (cfg.trigger > 0 && cfg.manifest_filename.empty()) {
    ENZO_FAIL("NuclearCutoutTrigger > 0 requires non-empty NuclearCutoutManifestFilename.\n");
  }
}

// Writes canonical NuclearCutoutConfig keys to parameter stream `fptr`.
void WriteNuclearCutoutParams(std::FILE *fptr, const NuclearCutoutConfig &cfg) {
  if (fptr == nullptr) {
    return;
  }
  enzo::ParamSection sec(fptr, "Nuclear Cutout Handoff");
  sec.write("NuclearCutoutTrigger", cfg.trigger);
  sec.write("NuclearCutoutSMSMassMsun", cfg.sms_mass_msun);
  sec.write("NuclearCutoutMdotMsunYr", cfg.mdot_msun_yr);
  sec.write("NuclearCutoutNSCSigmaMsunPc2", cfg.nsc_sigma_msun_pc2);
  sec.write("NuclearCutoutLbolErgS", cfg.lbol_erg_s);
  sec.write("NuclearCutoutColumnNHCm2", cfg.column_nh_cm2);
  sec.write("NuclearCutoutMinIntervalMyr", cfg.min_interval_myr);
  sec.write("NuclearCutoutRadiusPc", cfg.radius_pc);
  sec.write_if_set("NuclearCutoutManifestFilename",
                   cfg.manifest_filename.empty() ? nullptr : cfg.manifest_filename.c_str());
}

void ResetNuclearCutoutTriggerState() noexcept {
  g_last_trigger_time_myr = -1.0;
  g_cooldown_seeded = false;
}

// Evaluates all four handoff triggers across MPI ranks and returns the canonical winner.
NuclearCutoutTriggerDecision EvaluateNuclearCutoutTriggers(LevelHierarchyEntry *LevelArray[],
                                                           const TopGridData &MetaData) {
  NuclearCutoutTriggerDecision decision{};
  if (MetaData.TopGridRank < 3 || LevelArray == nullptr || LevelArray[0] == nullptr ||
      LevelArray[0]->GridData == nullptr) {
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
  const NuclearCutoutConfig &cfg = GlobalNuclearCutoutConfig();

  // Step 2: Gather local SmartStar triggers (1, 3, 4) and global candidate nuclear centers.
  const int ss_id = LookupEnabledSmartStarID();
  std::vector<CandidatePOD> cands;
  std::vector<CenterQueryPOD> local_ss_centers;
  GatherLocalSmartStarCandidates(LevelArray, ss_id, mass_units, time_units, len_units, cfg, cands,
                                 local_ss_centers);

  std::vector<LocalGridEntry> local_grids;
  CollectLocalGrids(LevelArray, local_grids);

  std::vector<CenterQueryPOD> all_centers;
  GatherGlobalNuclearCenters(local_ss_centers, local_grids, mass_units, all_centers);

  // Step 3: Evaluate NSC surface density within 10 pc across all candidate nuclear centers.
  AppendNSCSurfaceDensityCandidates(all_centers, local_grids, ss_id, mass_units, len_units, cfg,
                                    cands);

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
  const double r_cut_code = cfg.radius_pc * pc_cm / len_units;
  ComputeBulkVelocityCgs(LevelArray, local_grids, best.center, r_cut_code, mass_units, vel_units,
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
  const NuclearCutoutConfig &cfg = GlobalNuclearCutoutConfig();
  if (cfg.trigger <= 0 || Restart == TRUE) {
    return SUCCESS;
  }

  Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
  if (GetUnits(&du, &lu, &tu, &tiu, &vu, MetaData.Time) == FAIL) {
    return FAIL;
  }
  const std::string mpath = cfg.manifest_filename.empty()
                                ? std::string("nuclear_cutout_triggers.jsonl")
                                : cfg.manifest_filename;
  const double time_units = static_cast<double>(tiu);
  SeedCooldownFromManifestIfNeeded(mpath, time_units, MetaData.Time);

  const double now_myr = static_cast<double>(MetaData.Time) * time_units / Myr_s;
  if (g_last_trigger_time_myr >= 0.0 &&
      (now_myr - g_last_trigger_time_myr) < cfg.min_interval_myr) {
    return SUCCESS;
  }

  const NuclearCutoutTriggerDecision dec = EvaluateNuclearCutoutTriggers(LevelArray, MetaData);
  if (!dec.triggered) {
    return SUCCESS;
  }

  // Step 1: Write a collective Enzo snapshot if CheckForOutput did not emit one this cycle.
  if (MetaData.WroteData == FALSE && TopGrid != nullptr && Exterior != nullptr) {
    const float saved_cpu_time = MetaData.CPUTime;
    MetaData.CPUTime = 0.0f;
    const int dump_num = MetaData.DataDumpNumber++;
    const int write_rc =
        Group_WriteAllData(MetaData.DataDumpName, dump_num, TopGrid, MetaData, Exterior
#ifdef TRANSFER
                           ,
                           ImplicitSolver
#endif
        );
    MetaData.CPUTime = saved_cpu_time;
    if (write_rc == FAIL) {
      return FAIL;
    }
    MetaData.WroteData = TRUE;
  }
  g_last_trigger_time_myr = now_myr;

  // Resolve the actual written snapshot label (handles DD, RD, TimeDump, GlobalDir, and RRRR).
  char output_label[MAX_LINE_LENGTH];
  output_label[0] = '\0';
  if (LastFileNameWritten[0] != '\0') {
    enzo::format_to_buf(output_label, sizeof(output_label), "{}", LastFileNameWritten);
  } else {
    const int last_num = std::max(0, MetaData.DataDumpNumber - 1);
    const char *dname = (MetaData.DataDumpName != nullptr) ? MetaData.DataDumpName : "data";
    if (MetaData.DataDumpDir != nullptr && MetaData.DataDumpDir[0] != '\0') {
      enzo::format_to_buf(output_label, sizeof(output_label), "{}{:04d}/{}{:04d}",
                          MetaData.DataDumpDir, last_num, dname, last_num);
    } else {
      enzo::format_to_buf(output_label, sizeof(output_label), "{}{:04d}", dname, last_num);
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
    FILE *fp = std::fopen(mpath.c_str(), "a");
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
                  cfg.radius_pc, static_cast<double>(dec.center_code[0]),
                  static_cast<double>(dec.center_code[1]), static_cast<double>(dec.center_code[2]),
                  dec.bulk_vel_cgs[0], dec.bulk_vel_cgs[1], dec.bulk_vel_cgs[2]);
      if (std::ferror(fp) != 0) {
        root_ok = 0;
      }
      if (std::fclose(fp) != 0) {
        root_ok = 0;
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  if (root_ok == 0) {
    ENZO_VFAIL("MaybeTriggerNuclearCutoutDump: failed writing manifest '{}'.", mpath);
  }
  return SUCCESS;
}

}  // namespace enzo::handoff
