/***********************************************************************
/
/  HOST-FREE FULL-PHYSICS LEVEL & W-CYCLE SUBTREE EXECUTORS
/
/  PURPOSE:
/    Implements single-level (`try_evolve_level_full_physics_host_free`),
/    multi-level W-cycle (`try_evolve_subtree_full_physics_host_free`),
/    and high-level `EvolveLevel.C` facade
/    (`try_evolve_level_host_free_entry`) execution using shared slab
/    residency, live-state initialization, clock/counter sync, and
/    mid-step star-candidate bailout handlers.
/
************************************************************************/

#include "preincludes.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <mutex>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoDevicePool.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "EvolveLevelHelpers.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelAdjacencyCache.h"
#include "LevelHierarchy.h"
#include "RadiativeTransferParameters.h"
#include "StarParticleData.h"
#include "StarTypeDescriptors.h"
#include "TopGridData.h"
#include "graph/EvolveLevelHostFree.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphCacheUtils.h"
#include "graph/GraphLaunchHelpers.h"
#include "graph/HostFreeInternal.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/PopIIINSMPhysics.h"

int CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                 int NumberOfSubgrids[]);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
bool ReleaseLevelFluxArena(fluxes ***SubgridFluxesEstimate);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[],
                          int level, TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level, enzo::amr::BoundaryFieldTarget target);
int StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                         LevelHierarchyEntry *LevelArray[], int level,
                         int TotalStarParticleCountPrevious[], int &OutputNow);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]);
int OutputFromEvolveLevel(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                          ExternalBoundary *Exterior, int OutputNow
#ifdef TRANSFER
                          ,
                          ImplicitProblemABC *ImplicitSolver
#endif
);
extern double LevelZoneCycleCount[MAX_DEPTH_OF_HIERARCHY];
extern double LevelZoneCycleCountPerProc[MAX_DEPTH_OF_HIERARCHY];

namespace enzo::stars {
void InvalidateStarCache() noexcept;
}  // namespace enzo::stars

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace {

using hf_internal::build_full_physics_leaf_epoch;
using hf_internal::collect_hf_level_snapshots;
using hf_internal::ensure_shared_hf_graph;
using hf_internal::ensure_shared_hf_wcycle_graph;
using hf_internal::FullPhysicsLevelEpoch;
using hf_internal::hf_mutex;
using hf_internal::hf_state;
using hf_internal::HfSnapshotBundle;
using hf_internal::HostFreeRuntimeState;
using hf_internal::leaf_epoch_pointers_match;
using hf_internal::SharedHfGraph;
using hf_internal::SharedHfGraphKey;
using hf_internal::SharedHfWCycleGraph;

enum class StarQuietMode : std::uint8_t {
  kBlocked = 0,
  kHostStarTail = 1,
  kCompletelyQuiet = 2,
};

StarQuietMode classify_star_feedback_on_level(LevelHierarchyEntry *LevelArray[], int level,
                                              Coord t_start, Coord t_end, std::uint32_t &mask_out,
                                              bool post_rt_step = false) {
  if (!(StarParticleCreation || StarParticleFeedback) || G_TotalNumberOfStars <= 0) {
    return StarQuietMode::kCompletelyQuiet;
  }
  if (STARMAKE_METHOD(SINK_PARTICLE) || STARMAKE_METHOD(MBH_PARTICLE) || MBHFeedback != 0 ||
      MBHAccretion > 0 || StarFormationOncePerRootGridTimeStep) {
    mask_out |= 1u << 0;
    return StarQuietMode::kBlocked;
  }
  auto &table = enzo::particles::RankStarTable::instance();
  if (table.global_summary_dirty()) {
    if (enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false) ==
        FAIL) {
      mask_out |= 1u << 1;
      return StarQuietMode::kBlocked;
    }
  }
  if (!post_rt_step &&
      (NextParticleID != table.last_merge_checked_next_id() ||
       (MBHCombineRadius > static_cast<Real>(0) && table.global_mbh_count() > 1))) {
    mask_out |= 1u << 1;
    return StarQuietMode::kBlocked;
  }
  const auto &fs = table.ensure_fast_summary();
  if (!post_rt_step && fs.any_dirty_to_particle) {
    mask_out |= 1u << 6;
    return StarQuietMode::kBlocked;
  }
  if (level >= 0 && level < 64 &&
      ((fs.normal_star_level_mask & (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u)) {
    mask_out |= 1u << 8;
    return StarQuietMode::kBlocked;
  }

  Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
  if (GetUnits(&du, &lu, &tu, &time_u, &vu, t_start) == FAIL) {
    mask_out |= 1u << 9;
    return StarQuietMode::kBlocked;
  }
  const Real inv_myr_code = time_u / static_cast<Real>(Myr_s);
  const double inv_myr_d = static_cast<double>(time_u) / Myr_s;
  const double sn_start_dt = static_cast<double>(enzo::star::kStarClusterSNeStartMyr) / inv_myr_d;
  const double sn_end_dt = static_cast<double>(enzo::star::kStarClusterSNeEndMyr) / inv_myr_d;
  const double inv_lu = (static_cast<double>(lu) > 0.0) ? (1.0 / static_cast<double>(lu)) : 1.0;
  const double r_cl = static_cast<double>(StarClusterSNRadius) * pc_cm * inv_lu;
  const double r_sn = static_cast<double>(PopIIISupernovaRadius) * pc_cm * inv_lu;
  const Coord check_r = static_cast<Coord>(std::max({r_cl, r_sn, 1.0e-7}));
  const double star_dx_lvl =
      (LevelArray[level] != nullptr && LevelArray[level]->GridData != nullptr)
          ? static_cast<double>(LevelArray[level]->GridData->GetCellWidthSafe(0))
          : 0.0;
  const bool cl_sphere_check = (star_dx_lvl > 0.0 && r_cl >= 2.0 * star_dx_lvl);
  const double dt_win = (t_end > t_start) ? static_cast<double>(t_end - t_start) : 0.0;
  const bool has_child_lvl =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY && LevelArray[level + 1] != nullptr);
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  bool aabb_ready = false;
  auto ensure_aabb = [&]() {
    if (!aabb_ready) {
      aabb.ensure_built(LevelArray, level, has_child_lvl ? (level + 1) : level);
      aabb_ready = true;
    }
  };
  auto star_disp_bound = [&](const enzo::particles::StarRecordPOD &r) noexcept -> double {
    const double v_l1 = std::fabs(static_cast<double>(r.vel[0])) +
                        std::fabs(static_cast<double>(r.vel[1])) +
                        std::fabs(static_cast<double>(r.vel[2]));
    return v_l1 * dt_win + 1.0e-9;
  };
  // Exact match to StarParticleInitialize.C Step 4 classic-POD feedback-flag update at t_start.
  auto expected_init_flag = [&](const enzo::particles::StarRecordPOD &rec) noexcept -> int {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (abs_t == PopII) {
      if (rec.type > 0) {
        const Real age_myr = static_cast<Real>(t_start - rec.birth_time) * inv_myr_code;
        return ((age_myr > enzo::star::kStarClusterSNeStartMyr &&
                 age_myr < enzo::star::kStarClusterSNeEndMyr) ||
                StarClusterUnresolvedModel)
                   ? CONT_SUPERNOVA
                   : NO_FEEDBACK;
      }
      return FORMATION;
    }
    if (abs_t == PopIII) {
      if (rec.feedback_flag != DEATH && rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
        if (rec.type < 0) {
          return FORMATION;
        }
        if (t_start > static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime)) {
          return enzo::star::WillPopIIIExplode(static_cast<double>(rec.mass_msun),
                                               PopIIISupernovaExplosions == TRUE)
                     ? SUPERNOVA
                     : NO_FEEDBACK;
        }
        return NO_FEEDBACK;
      }
      return rec.feedback_flag;
    }
    if (abs_t == BlackHole) {
      return NO_FEEDBACK;
    }
    if (abs_t == SimpleSource) {
      return (rec.type < 0) ? FORMATION : NO_FEEDBACK;
    }
    if (abs_t == PopIII_CF) {
      return (rec.type < 0) ? COLOR_FIELD : NO_FEEDBACK;
    }
    return rec.feedback_flag;
  };

  bool need_host_star_tail = (fs.any_accrete_any_level ||
                              (!has_child_lvl && fs.any_accrete_finest) || fs.any_finalize_step6);
  for (const auto &rec : table.records()) {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (rec.indiv_sidecar_idx >= 0 || !(abs_t == PopII || abs_t == PopIII || abs_t == BlackHole ||
                                        abs_t == SimpleSource || abs_t == PopIII_CF)) {
      mask_out |= 1u << 2;
      return StarQuietMode::kBlocked;
    }
    if (!post_rt_step && expected_init_flag(rec) != rec.feedback_flag) {
      mask_out |= 1u << 10;
      return StarQuietMode::kBlocked;
    }
    const bool is_steady_cont_sn =
        (abs_t == PopII && !StarClusterUnresolvedModel && rec.type > 0 &&
         rec.feedback_flag == CONT_SUPERNOVA &&
         t_start > static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt) &&
         t_end < static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt) &&
         t_end < static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime));
    if (rec.level == level) {
      if (rec.type < 0) {
        need_host_star_tail = true;
        continue;
      }
      const Coord t_dead = static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime);
      if (t_end >= t_dead) {
        need_host_star_tail = true;
        continue;
      }
      if (is_steady_cont_sn) {
        if (cl_sphere_check) {
          ensure_aabb();
          const double disp = star_disp_bound(rec);
          const bool outside_lvl =
              (r_cl > disp) &&
              !aabb.sphere_contained(level, rec.pos, static_cast<Real>(r_cl - disp));
          const bool inside_child =
              has_child_lvl &&
              aabb.sphere_contained(level + 1, rec.pos, static_cast<Real>(r_cl + disp));
          if (outside_lvl || inside_child) {
            continue;
          }
        }
        need_host_star_tail = true;
        continue;
      }
      if (rec.feedback_flag != NO_FEEDBACK && rec.feedback_flag != DEATH &&
          rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
        need_host_star_tail = true;
        continue;
      }
      if (abs_t == PopII && !StarClusterUnresolvedModel) {
        const Coord t_s = static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt);
        const Coord t_e = static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt);
        if (t_end > t_s && t_start < t_e) {
          need_host_star_tail = true;
          continue;
        }
      }
      continue;
    }
    const bool may_have_fb =
        (rec.type < 0) ||
        (rec.feedback_flag != NO_FEEDBACK && rec.feedback_flag != DEATH &&
         rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) ||
        (abs_t == PopII && !StarClusterUnresolvedModel &&
         t_end > static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt) &&
         t_start < static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt)) ||
        (abs_t == PopIII && rec.feedback_flag != DEATH &&
         rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE &&
         t_end >= static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime));
    if (may_have_fb) {
      ensure_aabb();
      if (aabb.sphere_contained(level, rec.pos, static_cast<Real>(check_r))) {
        if (is_steady_cont_sn) {
          if (has_child_lvl) {
            const double disp = star_disp_bound(rec);
            if (aabb.sphere_contained(level + 1, rec.pos, static_cast<Real>(r_cl + disp))) {
              continue;
            }
          }
          need_host_star_tail = true;
          continue;
        }
        need_host_star_tail = true;
        continue;
      }
    }
  }
  return need_host_star_tail ? StarQuietMode::kHostStarTail : StarQuietMode::kCompletelyQuiet;
}

bool ensure_level_slabs_on_device(HierarchyEntry *Grids[], int ng, bool is_leaf, bool wcycle_mode) {
  for (int g1 = 0; g1 < ng; ++g1) {
    grid *g = Grids[g1]->GridData;
    grid *par = Grids[g1]->ParentGrid->GridData;
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (!is_leaf) {
      const int nf = g->ReturnNumberOfBaryonFields();
      const int sz = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
      g->EnsureOldBaryonSlab(nf, sz);
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
      if (SelfGravity) {
        g->EnsureOldAccelSlab(sz, false);
        g->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
      }
    } else if (g->GetDeviceOldBaryonSlab() != nullptr) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadWrite);
    }
    par->RequireOnDevice(enzo::target::kBaryons | enzo::target::kOldBaryons,
                         enzo::target::AccessMode::kReadOnly);
    if (SelfGravity) {
      g->RequireOnDevice(enzo::target::kPotential | enzo::target::kGravMass |
                             enzo::target::kGravMassParticles | enzo::target::kAccel,
                         enzo::target::AccessMode::kReadWrite);
      par->RequireOnDevice(
          enzo::target::kPotential | enzo::target::kGravMass | enzo::target::kAccel,
          enzo::target::AccessMode::kReadOnly);
      if (par->GetDeviceOldAccelSlab() != nullptr) {
        par->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kReadOnly);
      }
    }
    if (wcycle_mode) {
      if (FluxCorrection) {
        if (g->ReturnBoundaryFluxesPtr() == nullptr) {
          g->PrepareBoundaryFluxes();
        }
        fluxes *bf = g->ReturnBoundaryFluxesPtr();
        if (bf == nullptr) {
          return false;
        }
        RequireFluxesOnDevice(bf, g->GetGridRank(), g->ReturnNumberOfBaryonFields(),
                              enzo::target::AccessMode::kReadWrite);
      }
    } else if (is_leaf && FluxCorrection && g->ReturnBoundaryFluxesPtr() != nullptr) {
      RequireFluxesOnDevice(g->ReturnBoundaryFluxesPtr(), g->GetGridRank(),
                            g->ReturnNumberOfBaryonFields(), enzo::target::AccessMode::kReadWrite);
    }
  }
  return true;
}

void ensure_level_particles_on_device(int level, const DepPartCacheSnap &dep) {
  auto &pstore = enzo::particles::RankParticleStore::instance();
  if (!pstore.is_initialized()) {
    return;
  }
  const auto hv = pstore.host_view();
  const int pcnt = hv.level_offsets[level + 1] - hv.level_offsets[level];
  if (pcnt > 0) {
    pstore.require_level_on_device(level, enzo::target::AccessMode::kReadWrite);
    if (SelfGravity) {
      pstore.ensure_accel_capacity(/*include_pot=*/false, /*on_device=*/true);
      pstore.require_accel_level_on_device(level, enzo::target::AccessMode::kReadWrite);
    }
  }
  if (SelfGravity && dep.valid && dep.n_dep_particles > pcnt) {
    for (int ls = level + 1; ls < MAX_DEPTH_OF_HIERARCHY; ++ls) {
      if (hv.level_offsets[ls + 1] > hv.level_offsets[ls]) {
        pstore.require_level_on_device(ls, enzo::target::AccessMode::kReadOnly);
      }
    }
  }
}

bool prepare_nonleaf_subgrid_fluxes(HierarchyEntry *Grids[], const std::vector<int> &hydro_order,
                                    int ng, int NumberOfSubgrids[],
                                    fluxes **SubgridFluxesEstimate[], grid *fg_hydro,
                                    PpmCacheSnap &ppm, std::vector<Real *> &flat_sf_slabs,
                                    std::vector<int> &flat_sf_grid_idx,
                                    std::vector<int> &flat_sf_nfields, bool &created_fluxes) {
  if (CreateFluxes(Grids, SubgridFluxesEstimate, ng, NumberOfSubgrids) == FAIL) {
    return false;
  }
  created_fluxes = true;
  const bool rebuild_sf = ppm.subfaces_stale;
  if (rebuild_sf) {
    for (int d = 0; d < 3; ++d) {
      ppm.h_subfaces[d].clear();
      ppm.d_subface_offs[d] = nullptr;
      ppm.total_face_elems[d] = 0u;
    }
  } else {
    flat_sf_slabs.reserve(ppm.h_subfaces[0].size());
    flat_sf_grid_idx.reserve(ppm.h_subfaces[0].size());
    flat_sf_nfields.reserve(ppm.h_subfaces[0].size());
  }
  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    const int nsub = NumberOfSubgrids[g1];
    grid *g = Grids[g1]->GridData;
    const int rank = g->GetGridRank();
    std::int64_t ggs[3] = {0, 0, 0};
    if (rebuild_sf) {
      for (int d = 0; d < rank; ++d) {
        ggs[d] = enzo::nint<std::int64_t>((g->GetGridLeftEdge(d) - DomainLeftEdge[d]) /
                                          g->GetCellWidthSafe(d)) -
                 g->GetGridStartIndex(d);
      }
    }
    for (int s = 0; s < nsub; ++s) {
      fluxes *sf = SubgridFluxesEstimate[g1][s];
      if (sf == nullptr) {
        continue;
      }
      if (sf->FluxDeviceSlab == nullptr || !sf->FluxDeviceValid) {
        return false;
      }
      flat_sf_slabs.push_back(sf->FluxDeviceSlab);
      flat_sf_grid_idx.push_back(li);
      flat_sf_nfields.push_back(sf->FluxNumFields);
      if (rebuild_sf) {
        for (int d = 0; d < rank; ++d) {
          const int idim = (d == 0) ? 1 : 0;
          const int jdim = (d == 2) ? 1 : 2;
          enzo::ppm::PpmSubgridFaceDesc fd{};
          fd.d_flux_slab = sf->FluxDeviceSlab;
          fd.h_flux_slab = sf->FluxHostSlab;
          fd.dim_offset = sf->FluxDimOffset[d];
          fd.face_size = sf->FluxFaceSize[d];
          fd.nfields = sf->FluxNumFields;
          fd.fistart = static_cast<int>(sf->RightFluxStartGlobalIndex[d][idim] - ggs[idim]);
          fd.fiend = static_cast<int>(sf->RightFluxEndGlobalIndex[d][idim] - ggs[idim]);
          fd.fjstart = static_cast<int>(sf->RightFluxStartGlobalIndex[d][jdim] - ggs[jdim]);
          fd.fjend = static_cast<int>(sf->RightFluxEndGlobalIndex[d][jdim] - ggs[jdim]);
          fd.lface = static_cast<int>(sf->LeftFluxStartGlobalIndex[d][d] - ggs[d]);
          fd.rface = static_cast<int>(sf->RightFluxStartGlobalIndex[d][d] - ggs[d] + 1);
          fd.grid_idx = li;
          fd.dim = d;
          ppm.h_subfaces[d].push_back(fd);
          ppm.total_face_elems[d] += static_cast<std::uint64_t>(fd.fiend - fd.fistart + 1) *
                                     static_cast<std::uint64_t>(fd.fjend - fd.fjstart + 1);
        }
      }
    }
  }
  const int rank0 = fg_hydro->GetGridRank();
  for (int d = 0; d < rank0; ++d) {
    if (flat_sf_slabs.size() != ppm.h_subfaces[d].size()) {
      return false;
    }
  }
  return true;
}

HfLeafLiveState prepare_hf_live_state_for_entry(
    const FullPhysicsLevelEpoch &ep, enzo::ppm::PpmGraphLiveBind *d_ppm_bind,
    enzo::grav::MgGraphLiveBind *d_mg_bind, Coord t_start, Coord old_time, Real dt_so_far,
    Real dt_this_level, Real dt_level_above, Coord p_time, Coord p_old_time,
    const TopGridData *MetaData, int level, bool is_leaf, bool need_host_star_tail,
    bool post_rt_step) noexcept {
  HfLeafLiveState h_live = ep.h_live_template;
  h_live.d_ppm_bind = d_ppm_bind;
  h_live.d_mg_bind = d_mg_bind;
  h_live.t_cur = t_start;
  h_live.old_time = old_time;
  if (post_rt_step) {
    h_live.fixed_dt_mode = 1;
    h_live.dt_cur = dt_this_level;
    h_live.next_dt_so_far = static_cast<Coord>(dt_so_far);
    h_live.dt_so_far = h_live.next_dt_so_far - static_cast<Coord>(dt_this_level);
    h_live.rt_enabled = 0;
    h_live.photon_time = Coord(1.0e20);
  } else {
    h_live.fixed_dt_mode = 0;
    h_live.dt_so_far = static_cast<Coord>(dt_so_far);
    h_live.next_dt_so_far = h_live.dt_so_far;
#ifdef TRANSFER
    h_live.rt_enabled = (RadiativeTransfer != 0) ? 1 : 0;
    h_live.photon_time = PhotonTime;
#else
    h_live.rt_enabled = 0;
    h_live.photon_time = Coord(1.0e20);
#endif
  }
  h_live.dt_parent = static_cast<Coord>(dt_level_above);
  h_live.parent_time = p_time;
  h_live.parent_old_time = p_old_time;
  h_live.stop_time = MetaData->StopTime;
  h_live.level_cycle_count = LevelCycleCount[level];
  h_live.steps_since_rebuild = StepsSinceRebuildHierarchy[level];
  h_live.subcycles_done = 0;
  h_live.max_burst_steps =
      (is_leaf && !post_rt_step) ? GraphTuningConfig::host_free_burst_ticks_full_physics() : 1;
  h_live.force_star_tail = need_host_star_tail ? 1 : 0;
  h_live.bailout_mask = kBailoutNone;
  return h_live;
}

int sync_hf_host_clocks_and_counters(HierarchyEntry *Grids[], int ng, int level, int k_done,
                                     Coord old_time, Coord t_cur, Real dt_last, Coord dt_elapsed,
                                     int steps_since_rebuild, int level_cycle_count,
                                     bool full_level_accounting, bool reset_subcycle_if_dynamic,
                                     [[maybe_unused]] bool mark_rt_dirty, bool update_rebuild_time,
                                     const TopGridData *MetaData,
                                     HostFreeRuntimeState &st) noexcept {
  if (update_rebuild_time) {
    TimeSinceRebuildHierarchy[level] += static_cast<Real>(dt_elapsed);
  }
  if (full_level_accounting) {
    StepsSinceRebuildHierarchy[level] = steps_since_rebuild;
    LevelCycleCount[level] = level_cycle_count;
    if (reset_subcycle_if_dynamic && MetaData->StaticHierarchy == 0) {
      LevelSubCycleCount[level] = 0;
    } else {
      LevelSubCycleCount[level] += k_done;
    }
  }
  if (level < kHfSummaryMaxDepth) {
    st.summary.subcycles_gpu_lvl[level] += static_cast<std::uint64_t>(k_done);
  }
  int tot_act_cells = 0;
  for (int g1 = 0; g1 < ng; ++g1) {
    grid *g = Grids[g1]->GridData;
    g->SetOldTime(old_time);
    g->SetTime(t_cur);
    g->SetTimeStep(dt_last);
    if (g->ReturnNumberOfStars() > 0) {
      g->MarkStarParticlesDirty();
    }
#ifdef TRANSFER
    if (mark_rt_dirty) {
      g->MarkRTFieldsDirty();
      g->MarkKdissH2IDirty();
    }
#endif
    tot_act_cells += g->GetActiveSize();
  }
  if (full_level_accounting) {
    LevelZoneCycleCount[level] += static_cast<double>(tot_act_cells) * static_cast<double>(k_done);
    LevelZoneCycleCountPerProc[level] +=
        static_cast<double>(tot_act_cells) * static_cast<double>(k_done);
  }
  return tot_act_cells;
}

struct HfLeafSyncMsg {
  int outcome = static_cast<int>(HfLeafBurstOutcome::kNotEligible);
  int k_done = 0;
  int star_mid_step = 0;
  int steps_since_rebuild = 0;
  int level_cycle_count = 0;
  Coord t_start = Coord(0.0);
  Coord t_cur = Coord(0.0);
  Coord old_time = Coord(0.0);
  Coord dt_so_far = Coord(0.0);
  Coord next_dt_so_far = Coord(0.0);
  Real dt_last_completed = Real(0.0);
  Real dt_cur = Real(0.0);
};

struct HfWCycleSyncMsg {
  int outcome = static_cast<int>(HfLeafBurstOutcome::kNotEligible);
  int l_max = 0;
  int rebuild_lvl = -1;
  Coord t_start = Coord(0.0);
  HfWCycleState out_w{};
};

// Returns the unique owning MPI rank if every grid on `level` AND every parent grid on `level-1`
// resides on that same rank; otherwise returns -1 (zero MPI communication).
int find_single_owner_for_level(HierarchyEntry *Grids[], int NumberOfGrids) noexcept {
  if (Grids == nullptr || NumberOfGrids <= 0 || Grids[0] == nullptr ||
      Grids[0]->GridData == nullptr || Grids[0]->ParentGrid == nullptr ||
      Grids[0]->ParentGrid->GridData == nullptr) {
    return -1;
  }
  const int owner = Grids[0]->GridData->ReturnProcessorNumber();
  if (owner < 0 || owner >= NumberOfProcessors) {
    return -1;
  }
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == nullptr || Grids[g1]->GridData == nullptr ||
        Grids[g1]->ParentGrid == nullptr || Grids[g1]->ParentGrid->GridData == nullptr) {
      return -1;
    }
    if (Grids[g1]->GridData->ReturnProcessorNumber() != owner ||
        Grids[g1]->ParentGrid->GridData->ReturnProcessorNumber() != owner) {
      return -1;
    }
  }
  return owner;
}

// Returns the unique owning MPI rank if every grid across `[level .. l_max]` AND every parent of
// `level` on `level-1` resides on that same rank; otherwise returns -1 (zero MPI communication).
int find_single_owner_for_subtree(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
                                  int NumberOfGrids, int level, int l_max) noexcept {
  const int owner = find_single_owner_for_level(Grids, NumberOfGrids);
  if (owner < 0) {
    return -1;
  }
  for (int l = level + 1; l <= l_max; ++l) {
    int count_l = 0;
    for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      if (tmp->GridData == nullptr || tmp->GridData->ReturnProcessorNumber() != owner) {
        return -1;
      }
      ++count_l;
    }
    if (count_l == 0) {
      return -1;
    }
  }
  return owner;
}

HfLeafBurstOutcome handle_hf_star_midstep_bailout(
    GpuGraphBackend *be, HostFreeRuntimeState &st, const FullPhysicsLevelEpoch &ep,
    const HfLeafLiveState &out, bool is_leaf, bool need_host_star_tail, bool post_rt_step,
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    int NumberOfGrids, SiblingGridList SiblingList[], int level, Real dtLevelAbove,
    ExternalBoundary *Exterior, Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io,
    int &output_now_io, HfLeafSyncMsg *sync_out, std::vector<int> *star_prev_cnt_out) {
  bool any_star_cand = false;
  std::vector<std::uint8_t> h_sflags;
  if (out.comov_done_in_step == 0) {
    h_sflags.assign(static_cast<std::size_t>(std::max(1, ep.n_star_grids)), 1u);
    if (ep.d_star_flags != nullptr && ep.n_star_grids > 0) {
      enzo::device_pool::memcpy_d2h(h_sflags.data(), ep.d_star_flags,
                                    static_cast<std::size_t>(ep.n_star_grids), 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (g1 >= static_cast<int>(h_sflags.size()) || h_sflags[static_cast<std::size_t>(g1)] != 0u) {
        any_star_cand = true;
        break;
      }
    }
  }
  if (!need_host_star_tail || any_star_cand) {
    ++st.summary.leaf_star_bailouts;
  }

  if (!post_rt_step) {
    *dtThisLevel = out.dt_cur;
    *dtThisLevelSoFar = static_cast<Real>(out.next_dt_so_far);
    TimeSinceRebuildHierarchy[level] += out.dt_cur;
  }
  enzo::particles::RankParticleStore::instance().mark_level_device_dirty(level);
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    g->SetOldTime(out.t_cur);
    g->SetTime(out.t_cur);
    g->SetTimeStep(out.dt_cur);
    if (g->ReturnNumberOfStars() > 0) {
      g->MarkStarParticlesDirty();
    }
  }

  std::vector<int> prev_star_cnt(static_cast<std::size_t>(NumberOfGrids), 0);
  RecordTotalStarParticleCount(Grids, NumberOfGrids, prev_star_cnt.data());

  if (any_star_cand) {
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (g1 < static_cast<int>(h_sflags.size()) && h_sflags[static_cast<std::size_t>(g1)] == 0u) {
        continue;
      }
      Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level, dtLevelAbove,
                                               Real(0.0));
    }
  }
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    Grids[g1]->GridData->DeleteParticleAcceleration();
    Grids[g1]->GridData->SetTimeNextTimestep();
  }
  enzo::level::LevelPipeline::FlushLevelParticleMutations(level);
  if (G_TotalNumberOfStars > 0 && (any_star_cand || need_host_star_tail)) {
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (Grids[g1]->GridData->ReturnNumberOfStars() > 0) {
        enzo::stars::InvalidateStarCache();
        break;
      }
    }
  }
  if (ComovingCoordinates && EOSType == 0 && out.comov_done_in_step == 0) {
    enzo::level::LevelPipeline::ApplyLevelComovingExpansion(Grids, NumberOfGrids);
  }
  if (is_leaf && sync_out != nullptr) {
    // Accumulate GPU exterior subfluxes before collective StarParticleFinalize + SBC in wrapper.
    if (ep.flux_add_tiles > 0 && ep.d_flux_add_descs != nullptr) {
      launch_typed(be, st.leaf_kt.flux_add,
                   Dim3{static_cast<std::uint32_t>(ep.flux_add_tiles), 1u, 1u}, Dim3{256u, 1u, 1u},
                   0u, ep.d_flux_add_descs, ep.d_flux_add_toffs, ep.n_flux_add, ep.flux_add_tiles);
    }
    sync_out->star_mid_step = 1;
    sync_out->t_cur = out.t_cur;
    sync_out->dt_cur = out.dt_cur;
    sync_out->next_dt_so_far = out.next_dt_so_far;
    if (star_prev_cnt_out != nullptr) {
      *star_prev_cnt_out = std::move(prev_star_cnt);
    }
    return HfLeafBurstOutcome::kStarMidStepHandled;
  }
  StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, prev_star_cnt.data(),
                       output_now_io);
  SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                        LevelArray[level], enzo::amr::BoundaryFieldTarget::Baryons);

  if (is_leaf) {
    if (ep.flux_add_tiles > 0 && ep.d_flux_add_descs != nullptr) {
      launch_typed(be, st.leaf_kt.flux_add,
                   Dim3{static_cast<std::uint32_t>(ep.flux_add_tiles), 1u, 1u}, Dim3{256u, 1u, 1u},
                   0u, ep.d_flux_add_descs, ep.d_flux_add_toffs, ep.n_flux_add, ep.flux_add_tiles);
    }

    int tot_act = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      tot_act += Grids[g1]->GridData->GetActiveSize();
    }
    LevelZoneCycleCount[level] += static_cast<double>(tot_act);
    LevelZoneCycleCountPerProc[level] += static_cast<double>(tot_act);
    MetaData->SubcycleNumber++;
    MetaData->MovieTimestepCounter++;
    StepsSinceRebuildHierarchy[level]++;
    LevelCycleCount[level]++;
    LevelSubCycleCount[level]++;
    cycle_io++;
    st.summary.subcycles_total_all++;
    if (level < kHfSummaryMaxDepth) {
      st.summary.subcycles_host_lvl[level]++;
    }
    return HfLeafBurstOutcome::kStarMidStepHandled;
  }

  if (need_host_star_tail && !any_star_cand) {
    st.summary.subcycles_gpu += 1u;
    if (level < kHfSummaryMaxDepth) {
      st.summary.subcycles_gpu_lvl[level] += 1u;
    }
  } else {
    st.summary.subcycles_total_all++;
    if (level < kHfSummaryMaxDepth) {
      st.summary.subcycles_host_lvl[level]++;
    }
  }
  return HfLeafBurstOutcome::kNonLeafPreStepDone;
}

struct WCycleLevelGridsGuard {
  HierarchyEntry **arr[kHfWCycleMaxLevels] = {};
  int ng[kHfWCycleMaxLevels] = {};
  std::vector<int> horder[kHfWCycleMaxLevels];
  bool owned[kHfWCycleMaxLevels] = {};

  ~WCycleLevelGridsGuard() {
    for (int l = 0; l < kHfWCycleMaxLevels; ++l) {
      if (owned[l] && arr[l] != nullptr) {
        delete[] arr[l];
      }
    }
  }
};

bool prepare_wcycle_level_epochs(GpuGraphBackend *be, HostFreeRuntimeState &st,
                                 TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                 WCycleLevelGridsGuard &lg, int level, int l_max, Coord t_start,
                                 Coord t_window_end, Coord top_p_time, Coord top_p_old_time,
                                 SharedHfGraphKey &out_shared_key) {
  static const std::vector<Real *> kEmptyRealPtrs;
  static const std::vector<int> kEmptyInts;
  bool have_key = false;

  const std::uint64_t evict_gen_start = enzo::device_pool::vram_eviction_generation();
  for (int l = level; l <= l_max; ++l) {
    HierarchyEntry **Gl = lg.arr[l];
    const int ngl = lg.ng[l];
    const auto &hol = lg.horder[l];
    const bool is_leaf_l = (l == l_max);
    grid *fg = Gl[0]->GridData;
    grid *fg_hydro = Gl[hol[0]]->GridData;
    for (int g1 = 0; g1 < ngl; ++g1) {
      grid *g = Gl[g1]->GridData;
      grid *par = (Gl[g1]->ParentGrid != nullptr) ? Gl[g1]->ParentGrid->GridData : nullptr;
      if (g == nullptr || par == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          g->ReturnTime() != t_start) {
        return false;
      }
      if (l == level &&
          (par->ReturnTime() != top_p_time || par->ReturnOldTime() != top_p_old_time)) {
        return false;
      }
    }
    if (classify_star_feedback_on_level(LevelArray, l, t_start, t_window_end,
                                        st.summary.star_rej_mask) !=
        StarQuietMode::kCompletelyQuiet) {
      return false;
    }

    HfSnapshotBundle snaps{};
    grid *first_child = (!is_leaf_l) ? lg.arr[l + 1][0]->GridData : nullptr;
    if (!collect_hf_level_snapshots(l, ngl, Gl, fg, fg_hydro, is_leaf_l, /*need_ufg=*/!is_leaf_l,
                                    first_child, snaps)) {
      return false;
    }
    if (!ensure_level_slabs_on_device(Gl, ngl, is_leaf_l, /*wcycle_mode=*/true)) {
      return false;
    }

    auto &ep = st.wcycle_epochs[l];
    if (!leaf_epoch_pointers_match(ep, is_leaf_l, /*wcycle_mode=*/true, Gl, hol, ngl, l, snaps,
                                   kEmptyRealPtrs)) {
      if (!build_full_physics_leaf_epoch(be, ep, is_leaf_l, /*wcycle_mode=*/true, MetaData, Gl, hol,
                                         ngl, l, snaps, kEmptyRealPtrs, kEmptyInts, kEmptyInts)) {
        return false;
      }
    }

    if (enzo::device_pool::vram_eviction_generation() != evict_gen_start) {
      for (int k = level; k <= l; ++k) {
        st.wcycle_epochs[k].invalidate_meta();
      }
      return false;
    }

    if (!have_key) {
      out_shared_key = ep.graph_key;
      have_key = true;
    } else {
      SharedHfGraphKey cmp = ep.graph_key;
      const int max_bkt = std::max(out_shared_key.mg_bucket_patches, cmp.mg_bucket_patches);
      const int max_ol = std::max(out_shared_key.mg_outer_launches, cmp.mg_outer_launches);
      const bool any_pers = out_shared_key.mg_use_persistent || cmp.mg_use_persistent;
      const bool any_stat = out_shared_key.mg_use_static_persistent || cmp.mg_use_static_persistent;
      const bool all_pers = out_shared_key.mg_all_persistent && cmp.mg_all_persistent;
      const int max_pt = std::max(out_shared_key.mg_persist_teams, cmp.mg_persist_teams);
      const int max_st = std::max(out_shared_key.mg_static_teams, cmp.mg_static_teams);
      const bool all_nowf = out_shared_key.mg_use_nowf && cmp.mg_use_nowf;
      out_shared_key.mg_bucket_patches = max_bkt;
      out_shared_key.mg_outer_launches = max_ol;
      out_shared_key.mg_use_persistent = any_pers;
      out_shared_key.mg_use_static_persistent = any_stat;
      out_shared_key.mg_all_persistent = all_pers;
      out_shared_key.mg_persist_teams = max_pt;
      out_shared_key.mg_static_teams = max_st;
      out_shared_key.mg_use_nowf = all_nowf;
      cmp.mg_bucket_patches = max_bkt;
      cmp.mg_outer_launches = max_ol;
      cmp.mg_use_persistent = any_pers;
      cmp.mg_use_static_persistent = any_stat;
      cmp.mg_all_persistent = all_pers;
      cmp.mg_persist_teams = max_pt;
      cmp.mg_static_teams = max_st;
      cmp.mg_use_nowf = all_nowf;
      if (!(out_shared_key == cmp)) {
        return false;
      }
    }
  }
  return have_key;
}

HfLeafBurstOutcome try_evolve_level_full_physics_host_free_impl(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], SiblingGridList SiblingList[], int level, Real dtLevelAbove,
    ExternalBoundary *Exterior, Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io,
    int &output_now_io, bool post_rt_step, HfLeafSyncMsg *sync_out,
    std::vector<int> *star_prev_cnt_out) {
  const bool is_leaf = (LevelArray[level + 1] == nullptr);
  if (!is_leaf && (NumberOfSubgrids == nullptr || SubgridFluxesEstimate == nullptr)) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  auto rec_rej = [&](int slot) noexcept {
    ++st.summary.leaf_rej[slot];
    if (level >= 0 && level < kHfSummaryMaxDepth) {
      ++st.summary.leaf_rej_lvl[level][slot];
    }
  };
  if (!st.full_physics_level_eligible[level]) {
    rec_rej(0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available() || !be->supports_conditional_nodes()) {
    rec_rej(0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  grid *fg = Grids[0]->GridData;
  grid *fg_hydro = (!hydro_order.empty() && Grids[hydro_order[0]] != nullptr)
                       ? Grids[hydro_order[0]]->GridData
                       : fg;
  grid *fg_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg == nullptr || fg_par == nullptr) {
    rec_rej(0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  const Coord t_start = fg->ReturnTime();
  const Coord dt_rem =
      post_rt_step ? static_cast<Coord>(*dtThisLevel)
                   : (static_cast<Coord>(dtLevelAbove) - static_cast<Coord>(*dtThisLevelSoFar));
  if (dt_rem <= Coord(0.0)) {
    return (is_leaf && !post_rt_step) ? HfLeafBurstOutcome::kCompleted
                                      : HfLeafBurstOutcome::kNotEligible;
  }
#ifdef TRANSFER
  if (!post_rt_step && RadiativeTransfer != 0) {
    if (t_start >= PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    const Coord prev_dt = static_cast<Coord>(fg->ReturnTimeStep());
    const Coord est_dt = (prev_dt > Coord(0.0) && prev_dt < dt_rem) ? prev_dt : dt_rem;
    if (t_start + est_dt * Coord(0.95) > PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
#endif
  const Coord t_window_end = t_start + dt_rem;
  const Coord p_time = fg_par->ReturnTime();
  const Coord p_old_time = fg_par->ReturnOldTime();
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    grid *par = (Grids[g1]->ParentGrid != nullptr) ? Grids[g1]->ParentGrid->GridData : nullptr;
    if (g == nullptr || par == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnTime() != t_start || par->ReturnTime() != p_time ||
        par->ReturnOldTime() != p_old_time) {
      rec_rej(0);
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  const StarQuietMode star_mode = classify_star_feedback_on_level(
      LevelArray, level, t_start, t_window_end, st.summary.star_rej_mask, post_rt_step);
  const bool need_host_star_tail =
      ((!is_leaf || post_rt_step) && star_mode == StarQuietMode::kHostStarTail);
  if (star_mode == StarQuietMode::kBlocked ||
      (is_leaf && !post_rt_step && star_mode != StarQuietMode::kCompletelyQuiet)) {
    rec_rej(1);
    return HfLeafBurstOutcome::kNotEligible;
  }

  const std::uint64_t evict_gen_before = enzo::device_pool::vram_eviction_generation();
  HfSnapshotBundle snaps{};
  int fail_slot = 0;
  if (!collect_hf_level_snapshots(level, NumberOfGrids, Grids, fg, fg_hydro, is_leaf,
                                  /*need_ufg=*/false, nullptr, snaps, &fail_slot,
                                  &st.summary.pdf_rej_mask, SiblingList, MetaData)) {
    rec_rej(fail_slot);
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (!st.leaf_kt.ensure_loaded(be)) {
    rec_rej(11);
    return HfLeafBurstOutcome::kNotEligible;
  }

  std::vector<Real *> flat_sf_slabs;
  std::vector<int> flat_sf_grid_idx;
  std::vector<int> flat_sf_nfields;
  bool created_nonleaf_fluxes = false;
  auto release_nonleaf_fluxes = [&]() noexcept {
    if (!created_nonleaf_fluxes) {
      return;
    }
    if (ReleaseLevelFluxArena(SubgridFluxesEstimate)) {
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        SubgridFluxesEstimate[g1] = nullptr;
      }
    }
    created_nonleaf_fluxes = false;
  };
  if (!is_leaf &&
      !prepare_nonleaf_subgrid_fluxes(Grids, hydro_order, NumberOfGrids, NumberOfSubgrids,
                                      SubgridFluxesEstimate, fg_hydro, snaps.ppm, flat_sf_slabs,
                                      flat_sf_grid_idx, flat_sf_nfields, created_nonleaf_fluxes)) {
    release_nonleaf_fluxes();
    rec_rej(11);
    return HfLeafBurstOutcome::kNotEligible;
  }

  ensure_level_slabs_on_device(Grids, NumberOfGrids, is_leaf, /*wcycle_mode=*/false);
  ensure_level_particles_on_device(level, snaps.dep);

  auto &ep = st.level_epochs[level];
  bool only_sf_changed = false;
  int ep_fail_rsn = 0;
  if (!leaf_epoch_pointers_match(ep, is_leaf, /*wcycle_mode=*/false, Grids, hydro_order,
                                 NumberOfGrids, level, snaps, flat_sf_slabs, &only_sf_changed,
                                 &ep_fail_rsn)) {
    ++st.summary.epoch_rebuilds;
    if (ep_fail_rsn >= 0 && ep_fail_rsn < 8) {
      ++st.summary.ep_reb_rsn[ep_fail_rsn];
    }
    if (!build_full_physics_leaf_epoch(be, ep, is_leaf, /*wcycle_mode=*/false, MetaData, Grids,
                                       hydro_order, NumberOfGrids, level, snaps, flat_sf_slabs,
                                       flat_sf_grid_idx, flat_sf_nfields)) {
      release_nonleaf_fluxes();
      rec_rej(11);
      return HfLeafBurstOutcome::kNotEligible;
    }
  } else if (only_sf_changed && ep.pack.has_value()) {
    // Fast in-place subface flux-slab pointer refresh (zero StagingPack realloc or CPU rebuild!).
    auto &pk = *ep.pack;
    bool patch_ok = true;
    for (int d = 0; d < 3 && patch_ok; ++d) {
      if (ep.sl_sf[d].empty()) {
        continue;
      }
      if (ep.sl_sf[d].count != flat_sf_slabs.size()) {
        patch_ok = false;
        break;
      }
      auto *h_arr = pk.host_ptr(ep.sl_sf[d]);
      for (std::size_t k = 0; k < flat_sf_slabs.size(); ++k) {
        h_arr[k].d_flux_slab = flat_sf_slabs[k];
      }
      patch_ok &= be->memcpy_h2d_async(pk.device_ptr(ep.sl_sf[d]), h_arr, ep.sl_sf[d].bytes);
    }
    if (!patch_ok) {
      release_nonleaf_fluxes();
      rec_rej(11);
      return HfLeafBurstOutcome::kNotEligible;
    }
    ep.bound_subflux_slabs.assign(flat_sf_slabs.begin(), flat_sf_slabs.end());
    ++st.summary.subflux_patches;
  }

  SharedHfGraph *sg = ensure_shared_hf_graph(be, st.leaf_kt, st.shared_graphs, ep.graph_key,
                                             st.summary.epochs_built);
  if (sg == nullptr) {
    release_nonleaf_fluxes();
    rec_rej(11);
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (enzo::device_pool::vram_eviction_generation() != evict_gen_before) {
    ep.invalidate_meta();
    release_nonleaf_fluxes();
    rec_rej(11);
    return HfLeafBurstOutcome::kNotEligible;
  }

  HfLeafLiveState h_live = prepare_hf_live_state_for_entry(
      ep, sg->d_ppm_bind, sg->d_mg_bind, t_start, fg->ReturnOldTime(), *dtThisLevelSoFar,
      *dtThisLevel, dtLevelAbove, p_time, p_old_time, MetaData, level, is_leaf, need_host_star_tail,
      post_rt_step);
  HfStepBind h_bind = ep.h_bind_template;
  h_bind.d_live = sg->d_live;

  auto &bp = *sg->bind_pack;
  *bp.host_ptr(sg->sl_live) = h_live;
  *bp.host_ptr(sg->sl_bind) = h_bind;
  *bp.host_ptr(sg->sl_mg_bind) = ep.h_mg_bind_template;
  *bp.host_ptr(sg->sl_ppm_bind) = ep.h_ppm_bind_template;
  *bp.host_ptr(sg->sl_cool_bind) = ep.h_cool_bind_template;
  const bool ok_h2d = be->memcpy_h2d_async(bp.device_base(), bp.host_base(), bp.total_bytes());
  const bool ok_lch = ok_h2d && be->launch(sg->exec);
  const bool ok_d2h =
      ok_lch && be->memcpy_d2h_async(bp.host_ptr(sg->sl_live), sg->d_live, sizeof(HfLeafLiveState));
  const bool ok_syn = ok_d2h && be->sync();
  if (!ok_syn) {
    release_nonleaf_fluxes();
    std::fprintf(stderr, "[HF_SYNC_ERR] lvl=%d ng=%d ok_h2d=%d ok_lch=%d ok_d2h=%d ok_syn=%d\n",
                 level, NumberOfGrids, ok_h2d ? 1 : 0, ok_lch ? 1 : 0, ok_d2h ? 1 : 0,
                 ok_syn ? 1 : 0);
    return HfLeafBurstOutcome::kNotEligible;
  }
  const HfLeafLiveState out = *bp.host_ptr(sg->sl_live);
  ++st.summary.leaf_burst_launches;
  st.summary.last_bailout_mask = out.bailout_mask;

  const int k_done = out.subcycles_done;
  if (is_leaf) {
    if (k_done > 0) {
      if (!post_rt_step) {
        *dtThisLevelSoFar = static_cast<Real>(out.dt_so_far);
        *dtThisLevel = out.dt_last_completed;
      }
      MetaData->SubcycleNumber += k_done;
      MetaData->MovieTimestepCounter += k_done;
      cycle_io += k_done;
      st.summary.subcycles_gpu += static_cast<std::uint64_t>(k_done);
      if (G_TotalNumberOfStars > 0) {
        LastSupernovaTime = out.t_cur;
      }
      sync_hf_host_clocks_and_counters(Grids, NumberOfGrids, level, k_done, out.old_time, out.t_cur,
                                       out.dt_last_completed, out.t_cur - t_start,
                                       out.steps_since_rebuild, out.level_cycle_count,
                                       /*full_level_accounting=*/true,
                                       /*reset_subcycle_if_dynamic=*/false,
                                       /*mark_rt_dirty=*/false,
                                       /*update_rebuild_time=*/!post_rt_step, MetaData, st);
      if (sync_out != nullptr) {
        sync_out->k_done = k_done;
        sync_out->steps_since_rebuild = out.steps_since_rebuild;
        sync_out->level_cycle_count = out.level_cycle_count;
        sync_out->t_start = t_start;
        sync_out->t_cur = out.t_cur;
        sync_out->old_time = out.old_time;
        sync_out->dt_so_far = out.dt_so_far;
        sync_out->dt_last_completed = out.dt_last_completed;
      }
    }
    if ((out.bailout_mask & kBailoutNumeric) != 0u) {
      ++st.summary.subtrees_bailed;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
    if (post_rt_step && k_done == 1 && (out.bailout_mask & kBailoutStarEvent) == 0u) {
      if ((out.bailout_mask & kBailoutDone) != 0u) {
        ++st.summary.subtrees_completed;
      }
      return HfLeafBurstOutcome::kStarMidStepHandled;
    }
    if ((out.bailout_mask & kBailoutDone) != 0u) {
      ++st.summary.subtrees_completed;
      return HfLeafBurstOutcome::kCompleted;
    }
    if ((out.bailout_mask & kBailoutRT) != 0u) {
      ++st.summary.leaf_rt_bailouts;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
  } else {
    if ((out.bailout_mask & kBailoutNumeric) != 0u) {
      release_nonleaf_fluxes();
      ++st.summary.subtrees_bailed;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
    if ((out.bailout_mask & kBailoutRT) != 0u) {
      release_nonleaf_fluxes();
      ++st.summary.leaf_rt_bailouts;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
    if (k_done == 1 && (out.bailout_mask & kBailoutStarEvent) == 0u) {
      if (!post_rt_step) {
        *dtThisLevelSoFar = static_cast<Real>(out.dt_so_far);
        *dtThisLevel = out.dt_last_completed;
      }
      st.summary.subcycles_gpu += 1u;
      if (G_TotalNumberOfStars > 0) {
        LastSupernovaTime = out.t_cur;
      }
      sync_hf_host_clocks_and_counters(Grids, NumberOfGrids, level, 1, out.old_time, out.t_cur,
                                       out.dt_last_completed,
                                       static_cast<Coord>(out.dt_last_completed), 0, 0,
                                       /*full_level_accounting=*/false,
                                       /*reset_subcycle_if_dynamic=*/false,
                                       /*mark_rt_dirty=*/false,
                                       /*update_rebuild_time=*/!post_rt_step, MetaData, st);
      if ((out.bailout_mask & kBailoutDone) != 0u) {
        ++st.summary.subtrees_completed;
      }
      return HfLeafBurstOutcome::kNonLeafPreStepDone;
    }
    if ((out.bailout_mask & kBailoutStarEvent) == 0u) {
      release_nonleaf_fluxes();
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
  }

  if ((out.bailout_mask & kBailoutStarEvent) != 0u) {
    return handle_hf_star_midstep_bailout(
        be, st, ep, out, is_leaf, need_host_star_tail, post_rt_step, MetaData, LevelArray, Grids,
        NumberOfGrids, SiblingList, level, dtLevelAbove, Exterior, dtThisLevelSoFar, dtThisLevel,
        cycle_io, output_now_io, sync_out, star_prev_cnt_out);
  }

  release_nonleaf_fluxes();
  return HfLeafBurstOutcome::kBailoutContinueHost;
}

HfLeafBurstOutcome try_evolve_subtree_full_physics_host_free_impl(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int level, int l_max, Real dtLevelAbove,
    Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io, HfWCycleSyncMsg *sync_out) {
  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  for (int l = level; l <= l_max; ++l) {
    if (!st.full_physics_level_eligible[l]) {
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  int min_inter_rem =
      std::max(1, RebuildHierarchyCycleSkip[level]) - StepsSinceRebuildHierarchy[level];
  for (int l = level + 1; l < l_max; ++l) {
    const int rskip = std::max(1, RebuildHierarchyCycleSkip[l]);
    const int rem = rskip - StepsSinceRebuildHierarchy[l];
    if (rem <= 1) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (rem - 1 < min_inter_rem) {
      min_inter_rem = rem - 1;
    }
  }
  const int safe_max_top_steps = std::max(1, std::min(4, min_inter_rem));

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available() || !be->supports_conditional_nodes()) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  grid *fg_top = Grids[0]->GridData;
  grid *fg_top_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg_top == nullptr || fg_top_par == nullptr) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  const Coord t_start = fg_top->ReturnTime();
  const Coord dt_rem = static_cast<Coord>(dtLevelAbove) - static_cast<Coord>(*dtThisLevelSoFar);
  if (dt_rem <= Coord(0.0)) {
    return HfLeafBurstOutcome::kCompleted;
  }
#ifdef TRANSFER
  if (RadiativeTransfer != 0) {
    if (t_start >= PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    const Coord prev_dt = static_cast<Coord>(fg_top->ReturnTimeStep());
    const Coord est_dt = (prev_dt > Coord(0.0) && prev_dt < dt_rem) ? prev_dt : dt_rem;
    if (t_start + est_dt * Coord(0.95) > PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
#endif
  const Coord t_window_end = t_start + dt_rem;
  const Coord top_p_time = fg_top_par->ReturnTime();
  const Coord top_p_old_time = fg_top_par->ReturnOldTime();

  WCycleLevelGridsGuard lg;
  lg.arr[level] = Grids;
  lg.ng[level] = NumberOfGrids;
  lg.horder[level] = hydro_order;

  for (int l = level + 1; l <= l_max; ++l) {
    HierarchyEntry **gl = nullptr;
    const int ngl = GenerateGridArray(LevelArray, l, &gl);
    lg.arr[l] = gl;
    lg.ng[l] = ngl;
    lg.owned[l] = true;
    if (ngl <= 0 || ngl > kHfLeafMaxGrids || gl == nullptr) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    lg.horder[l].resize(static_cast<std::size_t>(ngl));
    for (int g1 = 0; g1 < ngl; ++g1) {
      lg.horder[l][static_cast<std::size_t>(g1)] = g1;
    }
    if (ngl > 1) {
      std::sort(lg.horder[l].begin(), lg.horder[l].end(), [&](int a, int b) {
        const bool la = (gl[a]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
        const bool lb = (gl[b]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
        if (la != lb) {
          return la;
        }
        if (!la) {
          return a < b;
        }
        return gl[a]->GridData->GetActiveSize() > gl[b]->GridData->GetActiveSize();
      });
    }
  }

  if (!st.leaf_kt.ensure_loaded(be)) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  const std::uint64_t evict_gen_before = enzo::device_pool::vram_eviction_generation();
  SharedHfGraphKey shared_key{};
  if (!prepare_wcycle_level_epochs(be, st, MetaData, LevelArray, lg, level, l_max, t_start,
                                   t_window_end, top_p_time, top_p_old_time, shared_key)) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  SharedHfWCycleGraph *wg = ensure_shared_hf_wcycle_graph(be, st.leaf_kt, st.shared_wcycle_graphs,
                                                          shared_key, st.summary.epochs_built);
  if (wg == nullptr || enzo::device_pool::vram_eviction_generation() != evict_gen_before) {
    if (enzo::device_pool::vram_eviction_generation() != evict_gen_before) {
      for (int l = level; l <= l_max; ++l) {
        st.wcycle_epochs[l].invalidate_meta();
      }
    }
    return HfLeafBurstOutcome::kNotEligible;
  }

  auto &bp = *wg->bind_pack;
  HfWCycleState h_w{};
  h_w.l_top = level;
  h_w.l_max = l_max;
  h_w.cur_lvl = level;
  h_w.phase = 1;  // level's Step-2 SBC/ClearBF already ran on host.
  h_w.top_steps_done = 0;
  const int env_top_cap = parse_env_int("ENZO_HOST_FREE_WCYCLE_TOP_STEPS", 4);
  h_w.max_top_steps = std::max(1, std::min(safe_max_top_steps, env_top_cap));
  h_w.total_ticks = 0;
  h_w.max_ticks = std::max(32, parse_env_int("ENZO_HOST_FREE_WCYCLE_MAX_TICKS", 256));
  h_w.bailout_mask = kBailoutNone;
  h_w.bailout_level = -1;
  h_w.top_parent_time = top_p_time;
  h_w.top_parent_old_time = top_p_old_time;
#ifdef TRANSFER
  h_w.rt_enabled = (RadiativeTransfer != 0) ? 1 : 0;
  h_w.photon_time = PhotonTime;
#else
  h_w.rt_enabled = 0;
  h_w.photon_time = Coord(1.0e20);
#endif
  h_w.stop_time = MetaData->StopTime;
  h_w.d_active_live = wg->d_live;
  h_w.d_active_bind = wg->d_bind;
  h_w.d_active_mg_bind = wg->d_mg_bind;
  h_w.d_active_ppm_bind = wg->d_ppm_bind;
  h_w.d_active_cool_bind = wg->d_cool_bind;

  HfLeafLiveState *h_lvl_live = bp.host_ptr(wg->sl_lvl_live);
  HfStepBind *h_lvl_bind = bp.host_ptr(wg->sl_lvl_bind);
  enzo::grav::MgGraphLiveBind *h_lvl_mg = bp.host_ptr(wg->sl_lvl_mg_bind);
  enzo::cooling::HfCoolBind *h_lvl_cool = bp.host_ptr(wg->sl_lvl_cool_bind);

  for (int l = level; l <= l_max; ++l) {
    const auto &ep = st.wcycle_epochs[l];
    h_w.t_cur[l] = t_start;
    h_w.old_time[l] = lg.arr[l][0]->GridData->ReturnOldTime();
    h_w.dt_so_far[l] = (l == level) ? static_cast<Coord>(*dtThisLevelSoFar) : Coord(0.0);
    h_w.dt_parent[l] = (l == level) ? static_cast<Coord>(dtLevelAbove) : Coord(0.0);
    h_w.dt_last[l] = Real(0.0);
    h_w.level_cycle_count[l] = LevelCycleCount[l];
    h_w.steps_since_rebuild[l] = StepsSinceRebuildHierarchy[l];
    h_w.rebuild_skip[l] = std::max(1, RebuildHierarchyCycleSkip[l]);
    h_w.subcycles_done[l] = 0;

    h_lvl_live[l] = ep.h_live_template;
    h_lvl_bind[l] = ep.h_bind_template;
    h_lvl_mg[l] = ep.h_mg_bind_template;
    h_lvl_cool[l] = ep.h_cool_bind_template;
    h_w.d_lvl_live[l] = wg->d_lvl_live + l;
    h_w.d_lvl_bind[l] = wg->d_lvl_bind + l;
    h_w.d_lvl_mg_bind[l] = wg->d_lvl_mg_bind + l;
    h_w.d_lvl_cool_bind[l] = wg->d_lvl_cool_bind + l;
  }

  *bp.host_ptr(wg->sl_wstate) = h_w;
  *bp.host_ptr(wg->sl_live) = st.wcycle_epochs[level].h_live_template;
  *bp.host_ptr(wg->sl_bind) = st.wcycle_epochs[level].h_bind_template;
  *bp.host_ptr(wg->sl_mg_bind) = st.wcycle_epochs[level].h_mg_bind_template;
  *bp.host_ptr(wg->sl_ppm_bind) = st.wcycle_epochs[level].h_ppm_bind_template;
  *bp.host_ptr(wg->sl_cool_bind) = st.wcycle_epochs[level].h_cool_bind_template;

  const bool ok_h2d = be->memcpy_h2d_async(bp.device_base(), bp.host_base(), bp.total_bytes());
  const bool ok_lch = ok_h2d && be->launch(wg->exec);
  const bool ok_d2h1 = ok_lch && be->memcpy_d2h_async(bp.host_ptr(wg->sl_wstate), wg->d_wstate,
                                                      sizeof(HfWCycleState));
  const bool ok_d2h2 = ok_d2h1 && be->memcpy_d2h_async(bp.host_ptr(wg->sl_live), wg->d_live,
                                                       sizeof(HfLeafLiveState));
  const bool ok_syn = ok_d2h2 && be->sync();
  if (!ok_syn) {
    std::fprintf(stderr, "[HF_WCYCLE_SYNC_ERR] l_top=%d l_max=%d ok=%d/%d/%d/%d/%d\n", level, l_max,
                 ok_h2d ? 1 : 0, ok_lch ? 1 : 0, ok_d2h1 ? 1 : 0, ok_d2h2 ? 1 : 0, ok_syn ? 1 : 0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  const HfWCycleState out_w = *bp.host_ptr(wg->sl_wstate);
  const HfLeafLiveState out_live = *bp.host_ptr(wg->sl_live);

  if (out_w.total_ticks == 0) {
    if ((out_live.bailout_mask & kBailoutRT) != 0u) {
      ++st.summary.leaf_rt_bailouts;
    }
    return HfLeafBurstOutcome::kNotEligible;
  }

  const bool clean_top_rt =
      (out_live.bailout_mask == kBailoutRT && out_w.cur_lvl == level && out_w.phase == 1 &&
       out_w.top_steps_done > 0 && (out_w.bailout_mask & kBailoutNumeric) == 0u);
  const bool clean_done =
      clean_top_rt ||
      ((out_live.bailout_mask == kBailoutNone) &&
       ((out_w.bailout_mask & (kBailoutDone | kBailoutRebuild)) != 0u) &&
       ((out_w.bailout_mask & kBailoutNumeric) == 0u) && (out_w.top_steps_done > 0));
  if (clean_top_rt) {
    ++st.summary.leaf_rt_bailouts;
  }
  if (!clean_done) {
    ENZO_VFAIL(
        "Host-free W-cycle mid-subtree bailout: l_top={} l_max={} cur_lvl={} phase={} "
        "ticks={} top_done={} w_mask=0x{:x} live_mask=0x{:x}\n",
        level, l_max, out_w.cur_lvl, out_w.phase, out_w.total_ticks, out_w.top_steps_done,
        out_w.bailout_mask, out_live.bailout_mask);
  }

  std::uint64_t total_sc = 0;
  for (int l = level; l <= l_max; ++l) {
    const int k_l = out_w.subcycles_done[l];
    if (k_l <= 0) {
      continue;
    }
    total_sc += static_cast<std::uint64_t>(k_l);
    sync_hf_host_clocks_and_counters(lg.arr[l], lg.ng[l], l, k_l, out_w.old_time[l], out_w.t_cur[l],
                                     out_w.dt_last[l], out_w.t_cur[l] - t_start,
                                     out_w.steps_since_rebuild[l], out_w.level_cycle_count[l],
                                     /*full_level_accounting=*/true,
                                     /*reset_subcycle_if_dynamic=*/(l != level),
                                     /*mark_rt_dirty=*/(l < l_max),
                                     /*update_rebuild_time=*/true, MetaData, st);
  }

  *dtThisLevelSoFar = static_cast<Real>(out_w.dt_so_far[level]);
  *dtThisLevel = out_w.dt_last[level];
  cycle_io += out_w.top_steps_done;
  MetaData->SubcycleNumber += out_w.subcycles_done[l_max];
  MetaData->MovieTimestepCounter += out_w.subcycles_done[l_max];
  if (G_TotalNumberOfStars > 0) {
    LastSupernovaTime = out_w.t_cur[level];
  }

  ++st.summary.wcycle_launches;
  st.summary.wcycle_subcycles_gpu += total_sc;
  st.summary.subcycles_gpu += total_sc;
  st.summary.last_bailout_mask = out_w.bailout_mask;

  const HfLeafBurstOutcome ret_rc = ((out_w.bailout_mask & kBailoutDone) != 0u)
                                        ? HfLeafBurstOutcome::kCompleted
                                        : HfLeafBurstOutcome::kWCycleSubtreeStepDone;
  if (ret_rc == HfLeafBurstOutcome::kCompleted) {
    ++st.summary.subtrees_completed;
  }

  // Release hf_mutex BEFORE returning so caller can run RebuildHierarchy safely.
  int rebuild_lvl = -1;
  if (StepsSinceRebuildHierarchy[level] < std::max(1, RebuildHierarchyCycleSkip[level])) {
    for (int l = level + 1; l < l_max; ++l) {
      if (StepsSinceRebuildHierarchy[l] >= std::max(1, RebuildHierarchyCycleSkip[l])) {
        rebuild_lvl = l;
        break;
      }
    }
  }
  if (sync_out != nullptr) {
    sync_out->outcome = static_cast<int>(ret_rc);
    sync_out->l_max = l_max;
    sync_out->rebuild_lvl = rebuild_lvl;
    sync_out->t_start = t_start;
    sync_out->out_w = out_w;
  }
  lock.unlock();
  return ret_rc;
}

}  // namespace
#endif  // ENZO_GPU_GRAPHS

HfLeafBurstOutcome try_evolve_level_full_physics_host_free(
    [[maybe_unused]] TopGridData *MetaData, [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] const std::vector<int> &hydro_order,
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int NumberOfSubgrids[],
    [[maybe_unused]] fluxes **SubgridFluxesEstimate[],
    [[maybe_unused]] SiblingGridList SiblingList[], [[maybe_unused]] int level,
    [[maybe_unused]] Real dtLevelAbove, [[maybe_unused]] ExternalBoundary *Exterior,
    [[maybe_unused]] Real *dtThisLevelSoFar, [[maybe_unused]] Real *dtThisLevel,
    [[maybe_unused]] int &cycle_io, [[maybe_unused]] int &output_now_io,
    [[maybe_unused]] bool post_rt_step) {
#if !defined(ENZO_GPU_GRAPHS)
  return HfLeafBurstOutcome::kNotEligible;
#else
  if (!graphs_enabled() || MetaData == nullptr || LevelArray == nullptr || Grids == nullptr ||
      NumberOfGrids <= 0 || NumberOfGrids > kHfLeafMaxGrids || level <= 0 ||
      level >= kMaxGraphHierarchyDepth || dtLevelAbove <= Real(0.0) ||
      (!post_rt_step && *dtThisLevelSoFar >= dtLevelAbove) ||
      (post_rt_step && (*dtThisLevel <= Real(0.0) ||
                        level > parse_env_int("ENZO_HOST_FREE_POST_RT_MAX_LEVEL", 6))) ||
      OutputOnDensity != 0 || StopFirstTimeAtDensity > 0.0 ||
      StopFirstTimeAtMetalEnrichedDensity > 0.0 || DrivenFlowProfile != 0 ||
      MetaData->FirstTimestepAfterRestart != FALSE) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (NumberOfProcessors <= 1) {
    if (LoadBalancing != 0) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    return try_evolve_level_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, NumberOfSubgrids,
        SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior, dtThisLevelSoFar,
        dtThisLevel, cycle_io, output_now_io, post_rt_step, nullptr, nullptr);
  }
#ifdef USE_MPI
  const bool is_leaf = (LevelArray[level + 1] == nullptr);
  if (!is_leaf || post_rt_step || parse_env_int("ENZO_HOST_FREE_MULTIRANK_SINGLE_OWNER", 1) == 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  const int owner = find_single_owner_for_level(Grids, NumberOfGrids);
  if (owner < 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  if ((StarParticleCreation || StarParticleFeedback) && G_TotalNumberOfStars > 0 &&
      enzo::particles::RankStarTable::instance().global_summary_dirty()) {
    enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false);
  }
  HfLeafSyncMsg msg{};
  std::vector<int> prev_star_cnt;
  if (MyProcessorNumber == owner) {
    const HfLeafBurstOutcome rc = try_evolve_level_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, NumberOfSubgrids,
        SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior, dtThisLevelSoFar,
        dtThisLevel, cycle_io, output_now_io, post_rt_step, &msg, &prev_star_cnt);
    msg.outcome = static_cast<int>(rc);
  }
  MPI_Bcast(&msg, static_cast<int>(sizeof(msg)), MPI_BYTE, owner, MPI_COMM_WORLD);
  if (MyProcessorNumber != owner && msg.k_done > 0) {
    const Coord dt_elapsed = msg.t_cur - msg.t_start;
    *dtThisLevelSoFar = static_cast<Real>(msg.dt_so_far);
    *dtThisLevel = msg.dt_last_completed;
    TimeSinceRebuildHierarchy[level] += static_cast<Real>(dt_elapsed);
    StepsSinceRebuildHierarchy[level] = msg.steps_since_rebuild;
    LevelCycleCount[level] = msg.level_cycle_count;
    LevelSubCycleCount[level] += msg.k_done;
    MetaData->SubcycleNumber += msg.k_done;
    MetaData->MovieTimestepCounter += msg.k_done;
    cycle_io += msg.k_done;
    if (G_TotalNumberOfStars > 0) {
      LastSupernovaTime = msg.t_cur;
    }
    int tot_act_cells = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *g = Grids[g1]->GridData;
      g->SetOldTime(msg.old_time);
      g->SetTime(msg.t_cur);
      g->SetTimeStep(msg.dt_last_completed);
      tot_act_cells += g->GetActiveSize();
    }
    LevelZoneCycleCount[level] +=
        static_cast<double>(tot_act_cells) * static_cast<double>(msg.k_done);
  }
  if (msg.star_mid_step != 0) {
    if (MyProcessorNumber != owner) {
      prev_star_cnt.assign(static_cast<std::size_t>(NumberOfGrids), 0);
      *dtThisLevel = msg.dt_cur;
      *dtThisLevelSoFar = static_cast<Real>(msg.next_dt_so_far);
      TimeSinceRebuildHierarchy[level] += msg.dt_cur;
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        grid *g = Grids[g1]->GridData;
        g->SetOldTime(msg.t_cur);
        g->SetTime(msg.t_cur);
        g->SetTimeStep(msg.dt_cur);
        g->SetTimeNextTimestep();
      }
    }
    StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, prev_star_cnt.data(),
                         output_now_io);
    SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                          LevelArray[level], enzo::amr::BoundaryFieldTarget::Baryons);
    int tot_act = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      tot_act += Grids[g1]->GridData->GetActiveSize();
    }
    LevelZoneCycleCount[level] += static_cast<double>(tot_act);
    if (MyProcessorNumber == owner) {
      LevelZoneCycleCountPerProc[level] += static_cast<double>(tot_act);
    }
    MetaData->SubcycleNumber++;
    MetaData->MovieTimestepCounter++;
    StepsSinceRebuildHierarchy[level]++;
    LevelCycleCount[level]++;
    LevelSubCycleCount[level]++;
    cycle_io++;
    if (MyProcessorNumber == owner) {
      std::lock_guard<std::mutex> lock(hf_mutex());
      auto &st = hf_state();
      st.summary.subcycles_total_all++;
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_host_lvl[level]++;
      }
    }
    return HfLeafBurstOutcome::kStarMidStepHandled;
  }
  return static_cast<HfLeafBurstOutcome>(msg.outcome);
#else
  return HfLeafBurstOutcome::kNotEligible;
#endif
#endif
}

HfLeafBurstOutcome try_evolve_subtree_full_physics_host_free(
    [[maybe_unused]] TopGridData *MetaData, [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] const std::vector<int> &hydro_order,
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int level,
    [[maybe_unused]] Real dtLevelAbove, [[maybe_unused]] Real *dtThisLevelSoFar,
    [[maybe_unused]] Real *dtThisLevel, [[maybe_unused]] int &cycle_io) {
#if !defined(ENZO_GPU_GRAPHS)
  return HfLeafBurstOutcome::kNotEligible;
#else
  if (parse_env_int("ENZO_HOST_FREE_WCYCLE", 1) == 0 || !graphs_enabled() || MetaData == nullptr ||
      LevelArray == nullptr || Grids == nullptr || NumberOfGrids <= 0 ||
      NumberOfGrids > kHfLeafMaxGrids || level <= 0 || level + 1 >= kHfWCycleMaxLevels ||
      LevelArray[level + 1] == nullptr || ProperNestingBufferZones != 0 ||
      dtLevelAbove <= Real(0.0) || *dtThisLevelSoFar >= dtLevelAbove || OutputOnDensity != 0 ||
      StopFirstTimeAtDensity > 0.0 || StopFirstTimeAtMetalEnrichedDensity > 0.0 ||
      DrivenFlowProfile != 0 || MetaData->FirstTimestepAfterRestart != FALSE ||
      STARMAKE_METHOD(MBH_PARTICLE)) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  int l_max = level;
  while (l_max + 1 < kHfWCycleMaxLevels && l_max + 1 < MAX_DEPTH_OF_HIERARCHY &&
         LevelArray[l_max + 1] != nullptr) {
    ++l_max;
  }
  if (l_max <= level || l_max >= kHfWCycleMaxLevels) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  HfWCycleSyncMsg msg{};
  if (NumberOfProcessors <= 1) {
    if (LoadBalancing != 0) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    const HfLeafBurstOutcome rc = try_evolve_subtree_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, level, l_max, dtLevelAbove,
        dtThisLevelSoFar, dtThisLevel, cycle_io, &msg);
    if (msg.rebuild_lvl > 0) {
      RebuildHierarchy(MetaData, LevelArray, msg.rebuild_lvl);
    }
    return rc;
  }
#ifdef USE_MPI
  if (parse_env_int("ENZO_HOST_FREE_MULTIRANK_SINGLE_OWNER", 1) == 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  const int owner = find_single_owner_for_subtree(LevelArray, Grids, NumberOfGrids, level, l_max);
  if (owner < 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  if ((StarParticleCreation || StarParticleFeedback) && G_TotalNumberOfStars > 0 &&
      enzo::particles::RankStarTable::instance().global_summary_dirty()) {
    enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false);
  }
  if (MyProcessorNumber == owner) {
    const HfLeafBurstOutcome rc = try_evolve_subtree_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, level, l_max, dtLevelAbove,
        dtThisLevelSoFar, dtThisLevel, cycle_io, &msg);
    msg.outcome = static_cast<int>(rc);
  }
  MPI_Bcast(&msg, static_cast<int>(sizeof(msg)), MPI_BYTE, owner, MPI_COMM_WORLD);
  const auto ret_rc = static_cast<HfLeafBurstOutcome>(msg.outcome);
  if (MyProcessorNumber != owner && (ret_rc == HfLeafBurstOutcome::kCompleted ||
                                     ret_rc == HfLeafBurstOutcome::kWCycleSubtreeStepDone)) {
    const HfWCycleState &out_w = msg.out_w;
    for (int l = level; l <= msg.l_max; ++l) {
      const int k_l = out_w.subcycles_done[l];
      if (k_l <= 0) {
        continue;
      }
      const Coord dt_el = out_w.t_cur[l] - msg.t_start;
      TimeSinceRebuildHierarchy[l] += static_cast<Real>(dt_el);
      StepsSinceRebuildHierarchy[l] = out_w.steps_since_rebuild[l];
      LevelCycleCount[l] = out_w.level_cycle_count[l];
      if (l == level) {
        LevelSubCycleCount[l] += k_l;
      } else if (MetaData->StaticHierarchy == 0) {
        LevelSubCycleCount[l] = 0;
      } else {
        LevelSubCycleCount[l] += k_l;
      }
      int tot_act = 0;
      for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
        grid *g = tmp->GridData;
        if (g == nullptr) {
          continue;
        }
        g->SetOldTime(out_w.old_time[l]);
        g->SetTime(out_w.t_cur[l]);
        g->SetTimeStep(out_w.dt_last[l]);
#ifdef TRANSFER
        if (l < msg.l_max) {
          g->MarkRTFieldsDirty();
          g->MarkKdissH2IDirty();
        }
#endif
        tot_act += g->GetActiveSize();
      }
      LevelZoneCycleCount[l] += static_cast<double>(tot_act) * static_cast<double>(k_l);
    }
    *dtThisLevelSoFar = static_cast<Real>(out_w.dt_so_far[level]);
    *dtThisLevel = out_w.dt_last[level];
    cycle_io += out_w.top_steps_done;
    MetaData->SubcycleNumber += out_w.subcycles_done[msg.l_max];
    MetaData->MovieTimestepCounter += out_w.subcycles_done[msg.l_max];
    if (G_TotalNumberOfStars > 0) {
      LastSupernovaTime = out_w.t_cur[level];
    }
  }
  if (msg.rebuild_lvl > 0) {
    RebuildHierarchy(MetaData, LevelArray, msg.rebuild_lvl);
  }
  return ret_rc;
#else
  return HfLeafBurstOutcome::kNotEligible;
#endif
#endif
}

HfLeafBurstOutcome try_evolve_level_host_free_entry(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], SiblingGridList SiblingList[], int level, Real dtLevelAbove,
    ExternalBoundary *Exterior, Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io,
    int &output_now_io
#ifdef TRANSFER
    ,
    ImplicitProblemABC *ImplicitSolver
#endif
) {
  if (CheckpointRestart != FALSE || level <= 0 || dtThisLevelSoFar == nullptr ||
      *dtThisLevelSoFar >= dtLevelAbove) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  if (LevelArray != nullptr && LevelArray[level + 1] != nullptr) {
    const HfLeafBurstOutcome wc_rc = try_evolve_subtree_full_physics_host_free(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, level, dtLevelAbove,
        dtThisLevelSoFar, dtThisLevel, cycle_io);
    if (wc_rc == HfLeafBurstOutcome::kCompleted ||
        wc_rc == HfLeafBurstOutcome::kWCycleSubtreeStepDone) {
      if ((*dtThisLevelSoFar < dtLevelAbove) ||
          (level > 0 && !AncestorWillRebuildHierarchy(level))) {
        RebuildHierarchy(MetaData, LevelArray, level);
      }
      if (output_now_io) {
        OutputFromEvolveLevel(LevelArray, MetaData, level, Exterior, output_now_io
#ifdef TRANSFER
                              ,
                              ImplicitSolver
#endif
        );
      }
      return wc_rc;
    }
  }

  const HfLeafBurstOutcome hf_rc = try_evolve_level_full_physics_host_free(
      MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, NumberOfSubgrids,
      SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior, dtThisLevelSoFar,
      dtThisLevel, cycle_io, output_now_io);
  if (hf_rc == HfLeafBurstOutcome::kStarMidStepHandled && output_now_io) {
    OutputFromEvolveLevel(LevelArray, MetaData, level, Exterior, output_now_io
#ifdef TRANSFER
                          ,
                          ImplicitSolver
#endif
    );
  }
  return hf_rc;
}

}  // namespace enzo::graph
