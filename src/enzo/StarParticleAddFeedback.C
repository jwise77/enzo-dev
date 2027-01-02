/***********************************************************************
/
/  ADD SPHERICAL FEEDBACK OVER MULTIPLE GRIDS (DistributedSphereEngine)
/
/  PURPOSE:
/    Replaces per-star global AllStars loops, per-shell MPI_Allreduce
/    FindFeedbackSphere walks, and O(N_fb * N_grids) AddFeedbackSphere
/    grid scans with:
/      1. Batched 1-pass K=16 radial shell gather (GatherMultiGridRadialShells)
/         for FORMATION, COLOR_FIELD, and constant-mass MBH_THERMAL spheres.
/      2. Zero-MPI SphereContained(level) & !SphereContained(level + 1) via
/         epoch-cached HierarchyAABBIndex.
/      3. 1-way SparseExchangeNBX SphereSourceProxyPOD scatter + 1 cell-parallel
/         GPU/OpenMP sub-brick kernel per level (ExecuteMultiGridSources).
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "ErrorExceptions.h"
#include "performance.h"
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
#include "EnzoChemicalRegistry.h"
#include "StarParticleData.h"
#include "Star.h"
#include "EnzoSubgridKernels.h"
#include "StarTypeDescriptors.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/IndividualStarFeedback.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int RecalibrateMBHFeedbackThermalRadiusBatch(
    LevelHierarchyEntry *LevelArray[], int level, const std::vector<int> &star_indices,
    std::vector<Real> &radii, std::vector<double> &ejecta_dens,
    std::vector<double> &ejecta_metal_dens, std::vector<double> &ejecta_thermal_energy,
    const std::vector<PINT> &ids, const std::vector<Coord> &pos_xyz);

// Evaluates active star particles for spherical, jet, and multi-element feedback on `level`,
// gathers multi-grid radial enclosure shells, and scatters source proxies across MPI ranks.
//
// Governing Physics & Discretization:
// - NormalStar particles on `level` update negative `AccretionMass` via `CalculateMassLoss`.
// - `FORMATION` and `COLOR_FIELD` spheres expand outward via progressive radial shell histograms
//   (batch sizes 4, 8, 16, ...) up to >= 128 cells until meeting enclosure targets: `2*FinalMass`
//   for PopIII/SimpleSource, `t_dyn = sqrt(3 pi / (32 G rho_avg)) >= tdyn_code` for PopII
//   (with cold-mass-weighted `StarClusterFormEfficiency`), or `PopIIIColorMass` for PopIII_CF.
// - `CONT_SUPERNOVA` scales ejecta density and energy by uncovered LBVH volume ratios
//   (`v0_code / leaf_volume_code`, `v0_code / ramp_volume_code`) and clamps mass to `old_mass`.
// - Individual/multi-element stars convert Msun/erg outputs to code units and normalize overlap
//   weights across the coarsest hierarchy level enclosing their feedback radius.
//
// Algorithm Steps:
//   Step 1: Evaluate local star eligibility, mass loss, and feedback parameters before AABB build.
//   Step 2: Build `HierarchyAABBIndex` and run optional constant-mass MBH thermal recalibration.
//   Step 3: Run batched multi-grid radial shell searches and finalize `FORMATION` schedules.
//   Step 4: Filter containment, inject local `MBH_JETS`, and assemble `SphereSourceProxyPOD`s.
//   Step 5: Scatter proxies via `SparseExchangeNBX` and run cell-parallel sub-brick kernels.
//
// MPI / OpenMP / GPU & Conservation Invariants:
// - Updates `LastSupernovaTime` identically on every rank when `G_TotalNumberOfStars > 0`.
// - `MPI_Allreduce` gates collective shell-search iterations across ranks.
// - `ExecuteMultiGridSources` performs 1-way `SparseExchangeNBX` scatter and executes one
//   GPU/OpenMP cell-parallel kernel per touched level.
// - `local_added_feedback_out` is resized to `nloc` and marks committed local records.
namespace {

// Single-source per-record feedback hydration predicate shared by both the zero-MPI
// pre-filter (`StarParticleCheckLocalFeedbackOnLevel`) and `StarParticleAddFeedback`.
// Keeping both paths on one predicate ensures the pre-filter is always a strict superset.
inline bool StarRecordNeedsFeedbackHydration(const enzo::particles::StarRecordPOD &rec,
                                             int level) noexcept {
  const int fb = rec.feedback_flag;
  if (fb == DEATH || fb == INDIVIDUAL_STAR_SN_COMPLETE) {
    return (rec.type == NormalStar && rec.level == level);
  }
  return (rec.type == NormalStar && rec.level == level) ||
         enzo::star::IsMultiElementStarFeedbackFlag(fb) || fb == MBH_THERMAL || fb == MBH_JETS ||
         (fb != NO_FEEDBACK && !(fb == STROEMGREN && RadiativeTransfer));
}

// Single-source formation mass-threshold check shared by pre-filter and full feedback path.
inline bool FormationReachedTargetMass(int star_type, int fb_flag, Real mass_msun,
                                       Real final_mass_msun) noexcept {
  const Real thresh_fac = static_cast<Real>(1) - enzo::subgrid::kStarMassThresholdSnapTol;
  const int abs_t = enzo::abs(star_type);
  return (abs_t == PopII && fb_flag == FORMATION &&
          mass_msun >= StarClusterMinimumMass * thresh_fac) ||
         (abs_t == PopIII && fb_flag == FORMATION && mass_msun >= final_mass_msun * thresh_fac);
}

}  // namespace

// Read-only zero-MPI local pre-filter for StarParticleFinalize's fused collective fast path:
// returns true if this rank may emit feedback, run shell searches, or update NormalStar mass loss
// at `level`. Strictly conservative (never returns false if StarParticleAddFeedback could perform
// any work), while filtering out CONT_SUPERNOVA spheres not contained on `[level, level+1)` using
// zero-MPI HierarchyAABBIndex queries without hydrating Star objects.
void StarParticleCheckLocalFeedbackOnLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                           int level, bool &out_need_fb, bool &out_need_shells,
                                           bool &out_need_summary_risk) {
  out_need_fb = false;
  out_need_shells = false;
  out_need_summary_risk = false;
  if (G_TotalNumberOfStars <= 0) {
    return;
  }
  const bool need_mbh_recal = (MBHFeedback == 1 && MBHFeedbackThermalRadius < 0);
  if (need_mbh_recal) {
    out_need_fb = true;
    out_need_shells = true;
    out_need_summary_risk = true;
    return;
  }
  auto &table = enzo::particles::RankStarTable::instance();
  const auto &fs = table.ensure_fast_summary();
  const bool has_normal_this_lvl =
      (level >= 0 && level < 64 &&
       ((fs.normal_star_level_mask & (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u));
  if (has_normal_this_lvl) {
    out_need_fb = true;
    out_need_shells = true;
    out_need_summary_risk = true;
    return;
  }
  if (!fs.any_feedback_non_normal) {
    return;
  }
  const int nloc = table.num_local_stars();
  if (nloc <= 0) {
    return;
  }
  const FLOAT Time = LevelArray[level]->GridData->ReturnTime();
  const Real RootCellWidth = static_cast<Real>(1.0) / static_cast<Real>(MetaData->TopGridDims[0]);
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  bool units_ready = false;
  bool aabb_ready = false;
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  const auto &recs = table.records();
  for (int i = 0; i < nloc; ++i) {
    const auto &rec = recs[static_cast<std::size_t>(i)];
    if (!StarRecordNeedsFeedbackHydration(rec, level)) {
      continue;
    }
    const int fb = rec.feedback_flag;
    if (fb == CONT_SUPERNOVA && rec.indiv_sidecar_idx < 0 &&
        !enzo::star::IsMultiElementStarFeedbackFlag(fb)) {
      if (!units_ready) {
        GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
        units_ready = true;
      }
      const Real star_dx =
          RootCellWidth / std::pow(static_cast<Real>(RefineBy), static_cast<Real>(rec.level));
      const Real phys_r =
          static_cast<Real>(StarClusterSNRadius * pc_cm / static_cast<double>(LengthUnits));
      if (phys_r < static_cast<Real>(2) * star_dx) {
        if (level == rec.level) {
          out_need_fb = true;
        }
        continue;
      }
      if (phys_r <= static_cast<Real>(tiny_number)) {
        continue;
      }
      if (!aabb_ready) {
        aabb.ensure_built(LevelArray, level, MAX_DEPTH_OF_HIERARCHY - 1);
        aabb_ready = true;
      }
      if (!aabb.sphere_contained(level, rec.pos, phys_r)) {
        continue;
      }
      if (LevelArray[level + 1] != NULL && aabb.sphere_contained(level + 1, rec.pos, phys_r)) {
        continue;
      }
      out_need_fb = true;
      continue;
    }
    if ((fb == FORMATION || fb == COLOR_FIELD) && rec.indiv_sidecar_idx < 0 &&
        !enzo::star::IsMultiElementStarFeedbackFlag(fb)) {
      if (FormationReachedTargetMass(static_cast<int>(rec.type), fb, rec.mass_msun,
                                     rec.final_mass_msun)) {
        out_need_fb = true;
        out_need_summary_risk = true;
        continue;
      }
      if (!aabb_ready) {
        aabb.ensure_built(LevelArray, level, MAX_DEPTH_OF_HIERARCHY - 1);
        aabb_ready = true;
      }
      const Real cell_w = static_cast<Real>(aabb.level_cell_width(level));
      if (cell_w > static_cast<Real>(0) && aabb.sphere_contained(level, rec.pos, cell_w)) {
        out_need_fb = true;
        out_need_shells = true;
        if (fb == FORMATION) {
          out_need_summary_risk = true;
        }
        return;
      }
      continue;
    }
    // Conservative pass-through for SUPERNOVA, MBH, individual stars, etc.
    out_need_fb = true;
    out_need_shells = true;
    out_need_summary_risk = true;
    return;
  }
}

int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out,
                            const int *prefused_fb_flags);

int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out) {
  return StarParticleAddFeedback(MetaData, LevelArray, level, local_added_feedback_out, nullptr);
}

int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out,
                            const int *prefused_fb_flags) {
  auto &table = enzo::particles::RankStarTable::instance();
  const int nloc = table.num_local_stars();
  local_added_feedback_out.clear();

  if (G_TotalNumberOfStars <= 0) {
    return SUCCESS;
  }

  LCAPERF_START("StarParticleAddFeedback");

  // Update LastSupernovaTime identically across all MPI ranks whenever active stars exist.
  const FLOAT Time = LevelArray[level]->GridData->ReturnTime();
  const Real SNe_dt = (LastSupernovaTime < static_cast<FLOAT>(0))
                          ? static_cast<Real>(0.0)
                          : static_cast<Real>(Time - LastSupernovaTime);
  LastSupernovaTime = Time;
  const Real RootCellWidth = static_cast<Real>(1.0) / static_cast<Real>(MetaData->TopGridDims[0]);
  const Real dtForThisStar = LevelArray[level]->GridData->ReturnTimeStep();

  // O(1) cached summary pre-filter before hydrating Star objects: skip GetUnits and
  // LocalCandidateState allocations completely on idle subcycles when no local star needs
  // feedback or NormalStar mass-loss updates.
  const bool need_mbh_recal = (MBHFeedback == 1 && MBHFeedbackThermalRadius < 0);
  const auto &fs = table.ensure_fast_summary();
  const bool has_normal_this_lvl =
      (level >= 0 && level < 64 &&
       ((fs.normal_star_level_mask & (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u));
  const bool any_local_candidate = fs.any_feedback_non_normal || has_normal_this_lvl;
  if (!any_local_candidate && NumberOfProcessors == 1 && !need_mbh_recal) {
    LCAPERF_STOP("StarParticleAddFeedback");
    return SUCCESS;
  }
  local_added_feedback_out.assign(static_cast<std::size_t>(nloc), 0U);
  const auto &recs = table.records();

  // Evaluate eligibility BEFORE building HierarchyAABBIndex so steps with no active
  // feedback stars (the common case) skip walking all hierarchy grids.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  const Real tdyn_code = StarClusterMinDynamicalTime / (TimeUnits / static_cast<Real>(yr_s));

  struct LocalCandidateState {
    int rec_idx = -1;
    Star star;
    Real radius = static_cast<Real>(0);
    double ejecta_dens = 0.0;
    double ejecta_metal_dens = 0.0;
    double ejecta_thermal_energy = 0.0;
    double formation_colour_dens[enzo::particles::kNumColourChannels] = {};
    bool use_homogenized_formation_metals = false;
    bool sphere_check = true;
    bool eligible = false;
    bool skip_mass_removal = false;
    bool sphere_contained = true;
    bool is_individual_star = false;
  };

  static thread_local std::vector<LocalCandidateState> cands;
  static thread_local std::vector<int> mbh_recal_rec_idxs;
  static thread_local std::vector<int> mbh_recal_cand_idxs;
  static thread_local std::vector<int> shell_search_slots;
  cands.clear();
  mbh_recal_rec_idxs.clear();
  mbh_recal_cand_idxs.clear();
  shell_search_slots.clear();
  bool any_eligible = false;

  const bool has_indiv_fb_method = STARFEED_METHOD(INDIVIDUAL_STAR);
  const bool need_multi_elem_channels =
      has_indiv_fb_method || (enzo::star::GlobalPopIIINSMParams().enabled != 0) ||
      enzo::chem::GlobalConfig().has_any_baryon_chemical_fields(MultiMetals);
  const std::vector<field_type> indiv_yield_channels =
      need_multi_elem_channels ? enzo::star::BuildIndividualStarYieldChannels()
                               : std::vector<field_type>{};

  // Step 1: Scan local star records, update NormalStar mass loss, and evaluate eligibility.
  // Hydrate ONLY records passing `rec_needs_hydration` into compact `cands` (avoiding O(nloc)
  // Star object construction/destruction on every subcycle).
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  bool aabb_built = false;
  auto ensure_aabb = [&]() {
    if (!aabb_built) {
      aabb.ensure_built(LevelArray, level, MAX_DEPTH_OF_HIERARCHY - 1);
      aabb_built = true;
    }
  };
  for (int i = 0; i < nloc; ++i) {
    if (!StarRecordNeedsFeedbackHydration(recs[static_cast<std::size_t>(i)], level)) {
      continue;
    }
    const int ci = static_cast<int>(cands.size());
    cands.emplace_back();
    LocalCandidateState &st = cands.back();
    st.rec_idx = i;
    table.record_to_star(i, st.star);

    if (st.star.ReturnType() == NormalStar && st.star.ReturnLevel() == level) {
      const Real mass_loss = st.star.CalculateMassLoss(SNe_dt);
      st.star.SetAccretionMass(-mass_loss);
      table.star_to_record(st.star, i, /*mark_dirty=*/false);
    }

    // Route classic Pop III binary/multi-metal SNe and multi-element flags through the
    // individual-star feedback path using the star's own refinement-level cell width.
    const int fb = st.star.ReturnFeedbackFlag();
    const bool route_classic_pop3_multi_elem =
        (fb == SUPERNOVA && enzo::abs(st.star.ReturnType()) == PopIII &&
         (st.star.HasBinaryState() || (!indiv_yield_channels.empty() && MultiMetals == 2)));
    if (enzo::star::IsMultiElementStarFeedbackFlag(fb) || route_classic_pop3_multi_elem) {
      const Real star_lvl_dx = RootCellWidth / std::pow(static_cast<Real>(RefineBy),
                                                        static_cast<Real>(st.star.ReturnLevel()));
      st.radius =
          enzo::star::ComputeMultiElementFeedbackRadiusCode(st.star, star_lvl_dx, LengthUnits);
      st.sphere_check = true;
      st.eligible = true;
      st.is_individual_star = true;
      any_eligible = true;
      continue;
    }

    if (fb != MBH_THERMAL && fb != MBH_JETS && !st.star.ApplyFeedbackTrue(SNe_dt)) {
      cands.pop_back();
      continue;
    }

    // Compute legacy feedback radius, ejecta density/energy/metal payloads, and `sphere_check`
    // at `Time` and `dtForThisStar` before any hierarchy AABB query is constructed.
    st.star.CalculateFeedbackParameters(st.radius, RootCellWidth, SNe_dt, st.ejecta_dens,
                                        st.ejecta_thermal_energy, st.ejecta_metal_dens,
                                        DensityUnits, LengthUnits, TemperatureUnits, TimeUnits,
                                        VelocityUnits, dtForThisStar, Time, st.sphere_check);

    // Pre-filter non-shell legacy stars by zero-MPI `[level, level+1)` AABB containment before
    // the global MPI_Allreduce so subcycles with no active spheres at `level` exit immediately.
    if (st.sphere_check && fb != FORMATION && fb != COLOR_FIELD) {
      if (st.radius <= static_cast<Real>(tiny_number) ||
          ((fb == MBH_THERMAL || fb == MBH_JETS) &&
           (st.radius >= RootCellWidth / static_cast<Real>(2) ||
            st.ejecta_thermal_energy <= static_cast<double>(tiny_number)))) {
        cands.pop_back();
        continue;
      }
      if (!(fb == MBH_THERMAL && MBHFeedback == 1 && MBHFeedbackThermalRadius < 0)) {
        ensure_aabb();
        const Coord *p = st.star.GetPositionPtr();
        if (!aabb.sphere_contained(level, p, st.radius) ||
            ((fb == MBH_THERMAL || fb == MBH_JETS || fb == CONT_SUPERNOVA) &&
             LevelArray[level + 1] != NULL && aabb.sphere_contained(level + 1, p, st.radius))) {
          cands.pop_back();
          continue;
        }
      }
    } else if (!st.sphere_check && level != st.star.ReturnLevel()) {
      cands.pop_back();
      continue;
    }

    st.eligible = true;

    if (st.sphere_check) {
      if (fb == MBH_THERMAL && MBHFeedback == 1 && MBHFeedbackThermalRadius < 0) {
        mbh_recal_rec_idxs.push_back(i);
        mbh_recal_cand_idxs.push_back(ci);
      }
      if (FormationReachedTargetMass(st.star.ReturnType(), fb, st.star.ReturnMass(),
                                     st.star.ReturnFinalMass())) {
        st.skip_mass_removal = true;
        st.sphere_contained = true;
      } else if (fb == FORMATION || fb == COLOR_FIELD) {
        ensure_aabb();
        const Real cell_w = static_cast<Real>(aabb.level_cell_width(level));
        const Coord *p = st.star.GetPositionPtr();
        if (cell_w <= static_cast<Real>(0) ||
            !aabb.sphere_contained(level, p, st.radius + cell_w)) {
          st.eligible = false;
          cands.pop_back();
          continue;
        }
        shell_search_slots.push_back(ci);
      }
    }
    any_eligible = true;
  }

  // Fuse global eligibility, radial-shell existence, and summary-mutation risk
  // (FORMATION activation, individual-star evolution, MBH feedback) into one 3-int
  // Allreduce so idle subcycles skip HierarchyAABBIndex/ExecuteMultiGridSources and
  // routine CONT_SUPERNOVA subcycles avoid forcing a redundant summary refresh.
  bool any_summary_risk = false;
  for (LocalCandidateState &st : cands) {
    if (!st.eligible) {
      continue;
    }
    const int fb = st.star.ReturnFeedbackFlag();
    if (st.is_individual_star || fb == FORMATION || fb == MBH_THERMAL || fb == MBH_JETS) {
      any_summary_risk = true;
      break;
    }
  }
  int loc_fb_flags[3] = {any_eligible ? 1 : 0, shell_search_slots.empty() ? 0 : 1,
                         any_summary_risk ? 1 : 0};
  int glb_fb_flags[3] = {loc_fb_flags[0], loc_fb_flags[1], loc_fb_flags[2]};
  // When StarParticleFinalize already reduced {need_fb, need_shells, need_summary_risk} inside
  // CommunicationUpdateStarParticleCountFused and confirmed zero global shell searches and zero
  // summary-mutation risk, skip this redundant second MPI_Allreduce completely.
  const bool can_skip_fb_allreduce = (prefused_fb_flags != nullptr && !need_mbh_recal &&
                                      prefused_fb_flags[1] == 0 && prefused_fb_flags[2] == 0);
  if (can_skip_fb_allreduce) {
    glb_fb_flags[0] = prefused_fb_flags[0];
    glb_fb_flags[1] = 0;
    glb_fb_flags[2] = 0;
  } else {
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(loc_fb_flags, glb_fb_flags, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
  }
  if (glb_fb_flags[0] == 0 && !need_mbh_recal) {
    LCAPERF_STOP("StarParticleAddFeedback");
    return SUCCESS;
  }
  if (glb_fb_flags[2] != 0 || need_mbh_recal) {
    table.set_global_summary_dirty(true);
  }

  Real cell_width_lvl = static_cast<Real>(0);
  int max_pop = level;
  if (any_eligible) {
    ensure_aabb();
    cell_width_lvl = static_cast<Real>(aabb.level_cell_width(level));
    max_pop = std::max(level, aabb.max_populated_level());
  }

  // Step 2: Optional constant-mass MBH thermal radius recalibration (globally identical params).
  if (need_mbh_recal) {
    const std::size_t nm = mbh_recal_cand_idxs.size();
    std::vector<Real> m_rad(nm);
    std::vector<double> m_ed(nm), m_emd(nm), m_ete(nm);
    std::vector<PINT> m_ids(nm);
    std::vector<Coord> m_pos(3 * nm);
    for (std::size_t k = 0; k < nm; ++k) {
      const auto &st = cands[static_cast<std::size_t>(mbh_recal_cand_idxs[k])];
      m_rad[k] = st.radius;
      m_ed[k] = st.ejecta_dens;
      m_emd[k] = st.ejecta_metal_dens;
      m_ete[k] = st.ejecta_thermal_energy;
      m_ids[k] = st.star.GetIDValue();
      const Coord *p = st.star.GetPositionPtr();
      for (int d = 0; d < 3; ++d) {
        m_pos[3 * k + static_cast<std::size_t>(d)] = p[d];
      }
    }
    if (RecalibrateMBHFeedbackThermalRadiusBatch(LevelArray, level, mbh_recal_rec_idxs, m_rad, m_ed,
                                                 m_emd, m_ete, m_ids, m_pos) == FAIL) {
      LCAPERF_STOP("StarParticleAddFeedback");
      return FAIL;
    }
    for (std::size_t k = 0; k < nm; ++k) {
      auto &st = cands[static_cast<std::size_t>(mbh_recal_cand_idxs[k])];
      st.radius = m_rad[k];
      st.ejecta_dens = m_ed[k];
      st.ejecta_metal_dens = m_emd[k];
      st.ejecta_thermal_energy = m_ete[k];
    }
  }

  // Step 3: Batched 1-pass K=16 radial shell search for FORMATION and COLOR_FIELD spheres.
  const int glb_has_shells = glb_fb_flags[1];
  if (glb_has_shells != 0) {
    const std::size_t ns = shell_search_slots.size();
    std::vector<double> cum_vol_code(ns, 0.0);
    std::vector<double> cum_mass(ns, 0.0);
    std::vector<double> cum_cold(ns, 0.0);
    std::vector<double> cum_z2(ns, 0.0);
    std::vector<double> cum_z3(ns, 0.0);
    std::array<std::vector<double>, enzo::particles::kNumColourChannels> cum_col;
    for (int c = 0; c < enzo::particles::kNumColourChannels; ++c) {
      cum_col[static_cast<std::size_t>(c)].assign(ns, 0.0);
    }
    std::vector<double> cum_mom(3 * ns, 0.0);
    std::vector<Real> accreted_mass(ns, static_cast<Real>(0));
    std::vector<Real> dyn_time(ns, static_cast<Real>(0));
    std::vector<std::uint8_t> done(ns, 0U);

    // Progressive radial shell batch sizes (4, 8, 16, 16, ...) cover >= 128 cells across up to
    // 10 passes with bit-exact shell boundaries while avoiding 64x wasted outer-shell volume scans
    // when spheres converge within the first 1..4 cells!
    for (int pass = 0; pass < 10; ++pass) {
      const int pass_max_bins =
          (pass == 0) ? 4 : ((pass == 1) ? 8 : enzo::particles::kMaxRadialBins);
      std::vector<enzo::particles::RadialShellRequest> reqs;
      std::vector<std::size_t> req_owner;
      for (std::size_t si = 0; si < ns; ++si) {
        if (done[si] != 0U) {
          continue;
        }
        auto &st = cands[static_cast<std::size_t>(shell_search_slots[si])];
        const Coord *p = st.star.GetPositionPtr();

        // Pre-filter maximum contained shell bin using zero-MPI LBVH SphereContained!
        int max_contained_bins = 0;
        for (int b = 1; b <= pass_max_bins; ++b) {
          const Real r_try = st.radius + static_cast<Real>(b) * cell_width_lvl;
          if (!aabb.sphere_contained(level, p, r_try)) {
            break;
          }
          max_contained_bins = b;
        }
        if (max_contained_bins == 0) {
          st.sphere_contained = false;
          done[si] = 1U;
          continue;
        }

        // Pack monotonically expanding code-unit shell edges up to `max_contained_bins`.
        enzo::particles::RadialShellRequest q{};
        q.source_id = st.star.GetIDValue();
        for (int d = 0; d < 3; ++d) {
          q.pos[d] = p[d];
        }
        q.min_level = level;
        q.max_level = max_pop;
        q.num_bins = max_contained_bins;
        q.need_inv_r2 = false;
        q.bin_edges[0] = (pass == 0) ? static_cast<Real>(0) : st.radius;
        for (int b = 1; b <= max_contained_bins; ++b) {
          q.bin_edges[b] = st.radius + static_cast<Real>(b) * cell_width_lvl;
        }
        reqs.push_back(q);
        req_owner.push_back(si);
      }

      std::vector<enzo::particles::RadialShellHistogram> hists;
      if (enzo::particles::GatherMultiGridRadialShells(LevelArray, level, reqs, hists) == FAIL) {
        LCAPERF_STOP("StarParticleAddFeedback");
        return FAIL;
      }

      // Accumulate shell histograms in Msun, code volume, and Msun * code-velocity units.
      int loc_more = 0;
      for (std::size_t qi = 0; qi < reqs.size(); ++qi) {
        const std::size_t si = req_owner[qi];
        auto &st = cands[static_cast<std::size_t>(shell_search_slots[si])];
        const auto &q = reqs[qi];
        const auto &h = hists[qi];
        const int star_type = enzo::abs(st.star.ReturnType());
        const double cur_star_mass = static_cast<double>(st.star.ReturnMass());
        const double final_mass = static_cast<double>(st.star.ReturnFinalMass());

        bool satisfied = false;
        for (int b = 0; b < q.num_bins; ++b) {
          st.radius = q.bin_edges[b + 1];
          cum_vol_code[si] += h.vol_code[b];
          cum_mass[si] += h.mass_msun[b];
          cum_cold[si] += h.cold_mass_msun[b];
          cum_z2[si] += h.metal_z2_msun[b];
          cum_z3[si] += h.colour_z3_msun[b];
          for (int c = 0; c < enzo::particles::kNumColourChannels; ++c) {
            cum_col[static_cast<std::size_t>(c)][si] += h.colour_mass_msun[c][b];
          }
          for (int d = 0; d < 3; ++d) {
            cum_mom[3 * si + static_cast<std::size_t>(d)] += h.mom_msun_codevel[d][b];
          }

          if (!(cum_mass[si] > 0.0)) {
            st.sphere_contained = false;
            done[si] = 1U;
            satisfied = true;
            break;
          }

          // Test enclosure stopping condition and update remaining ejecta code density.
          bool too_small = false;
          if (star_type == PopIII || star_type == SimpleSource) {
            too_small = (cum_mass[si] < 2.0 * final_mass);
            accreted_mass[si] = static_cast<Real>(final_mass - cur_star_mass);
          } else if (star_type == PopII) {
            const double r_cgs = static_cast<double>(st.radius) * static_cast<double>(LengthUnits);
            const double avg_rho = (SolarMass * (cum_mass[si] + cur_star_mass)) /
                                   ((4.0 * pi / 3.0) * r_cgs * r_cgs * r_cgs);
            const Real td = static_cast<Real>(std::sqrt((3.0 * pi) / (32.0 * GravConst * avg_rho)) /
                                              static_cast<double>(TimeUnits));
            dyn_time[si] = td;
            const double f_cold = cum_cold[si] / (cum_mass[si] + cur_star_mass);
            accreted_mass[si] = static_cast<Real>(
                f_cold * static_cast<double>(StarClusterFormEfficiency) * cum_mass[si]);
            too_small = (td < tdyn_code);
          } else if (star_type == PopIII_CF) {
            too_small = (cum_mass[si] < static_cast<double>(PopIIIColorMass));
          }

          if (st.star.ReturnType() != MBH) {
            const double rem_msun =
                std::max(0.0, cum_mass[si] - static_cast<double>(accreted_mass[si]));
            const double len_u = static_cast<double>(LengthUnits);
            const double vol_cgs =
                (cum_vol_code[si] > 0.0)
                    ? (cum_vol_code[si] * len_u * len_u * len_u)
                    : ((4.0 * pi / 3.0) * std::pow(static_cast<double>(st.radius) * len_u, 3.0));
            st.ejecta_dens = (SolarMass * rem_msun) / vol_cgs / static_cast<double>(DensityUnits);
          }

          if (!too_small) {
            done[si] = 1U;
            satisfied = true;
            break;
          }
        }

        // Abort as uncontained if LBVH truncated the batch before enclosure; else iterate.
        if (!satisfied) {
          if (q.num_bins < pass_max_bins) {
            // Next radial bin already failed SphereContained!
            st.sphere_contained = false;
            done[si] = 1U;
          } else {
            loc_more = 1;
          }
        }
      }

      int glb_more = loc_more;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&loc_more, &glb_more, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      }
#endif
      if (glb_more == 0) {
        break;
      }
    }

    // Finalize FORMATION sphere oversize checks and initial 2-slot accretion schedules.
    const Real eps_mass = static_cast<Real>(9.0);
    for (std::size_t si = 0; si < ns; ++si) {
      auto &st = cands[static_cast<std::size_t>(shell_search_slots[si])];
      if (!st.sphere_contained) {
        continue;
      }
      const int fb = st.star.ReturnFeedbackFlag();
      const int star_type = enzo::abs(st.star.ReturnType());
      if (fb == FORMATION && LevelArray[level + 1] != NULL) {
        if ((star_type == PopIII || star_type == SimpleSource) &&
            cum_mass[si] > static_cast<double>(1.0 + eps_mass) *
                               static_cast<double>(accreted_mass[si] + st.star.ReturnMass())) {
          st.sphere_contained = false;
          continue;
        }
        if (star_type == PopII) {
          const Real eps_tdyn = std::sqrt(static_cast<Real>(1.0) + eps_mass) * tdyn_code;
          if (dyn_time[si] > eps_tdyn) {
            st.sphere_contained = false;
            continue;
          }
        }
      }

      // Re-zero PopII birth clock past 0.1*tdyn below minimum mass, then save mass-weighted
      // metallicity, bulk velocity, and homogenized post-accretion colour code densities.
      if (st.sphere_contained && fb == FORMATION && cum_mass[si] > 0.0) {
        if (star_type == PopII && st.star.ReturnMass() < StarClusterMinimumMass &&
            static_cast<Real>(Time - st.star.ReturnBirthTime()) >
                static_cast<Real>(0.1) * tdyn_code) {
          st.star.SetBirthTime(Time);
          st.star.SetType(PopII);
        }
        const Real z_avg = static_cast<Real>((cum_z2[si] + cum_z3[si]) / cum_mass[si]);
        Real v_avg[3] = {
            static_cast<Real>(cum_mom[3 * si] / cum_mass[si]),
            static_cast<Real>(cum_mom[3 * si + 1] / cum_mass[si]),
            static_cast<Real>(cum_mom[3 * si + 2] / cum_mass[si]),
        };
        st.star.SetDeltaZ(z_avg);
        st.star.SetDeltaVelocity(v_avg);

        if (cum_vol_code[si] > 0.0) {
          const double f_rem = std::clamp(
              (cum_mass[si] - static_cast<double>(accreted_mass[si])) / cum_mass[si], 0.0, 1.0);
          const double len_u = static_cast<double>(LengthUnits);
          const double vol_cgs = cum_vol_code[si] * len_u * len_u * len_u;
          const double mass_to_code_dens =
              SolarMass / (vol_cgs * static_cast<double>(DensityUnits));
          for (int nc = 0; nc < enzo::particles::kNumColourChannels; ++nc) {
            st.formation_colour_dens[nc] =
                f_rem * cum_col[static_cast<std::size_t>(nc)][si] * mass_to_code_dens;
          }
          st.use_homogenized_formation_metals = true;
        }

        // Match Star::Accrete(), which integrates against CurrentGrid->Time and
        // GetUnits(CurrentGrid->Time). For a subgrid-hosted star whose formation
        // sphere expanded onto coarse `level`, CurrentGrid->Time is still t (not t + dt_level).
        grid *cg = st.star.ReturnCurrentGrid();
        const FLOAT cg_time = (cg != nullptr) ? cg->ReturnTime() : Time;
        const Real cg_dt = (cg != nullptr && cg->ReturnTimeStep() > static_cast<Real>(0))
                               ? cg->ReturnTimeStep()
                               : dtForThisStar;
        Real cg_time_units = TimeUnits;
        if (cg != nullptr && cg_time != Time) {
          Real du = 1, lu = 1, tu = 1, vu = 1;
          GetUnits(&du, &lu, &tu, &cg_time_units, &vu, cg_time);
        }
        const bool pos_time = (cg_time > static_cast<FLOAT>(0.0));
        const FLOAT t0 = pos_time ? static_cast<FLOAT>(0.0) : (cg_time - static_cast<FLOAT>(cg_dt));
        const FLOAT sched_t[2] = {t0, cg_time};
        const Real span_code = pos_time ? static_cast<Real>(cg_time) : static_cast<Real>(cg_dt);
        const Real denom_t = span_code * cg_time_units;
        if (denom_t > static_cast<Real>(0)) {
          const Real rate0 = accreted_mass[si] / denom_t;
          const Real sched_r[2] = {rate0, static_cast<Real>(0.0)};
          st.star.SetAccretionSchedule(1, sched_t, sched_r);
        } else {
          st.star.ResetAccretionPointers();
          st.star.SetAccretionMass(accreted_mass[si]);
        }
      }
    }
  }

  // Step 4: Zero-MPI SphereContained filtering on `level` & `level + 1`, local MBH_JETS
  // supercell injection, and multi-grid SphereSourceProxyPOD assembly.
  static thread_local std::vector<enzo::particles::SphereSourceProxyPOD> local_proxies;
  static thread_local std::vector<double> local_proxy_yields;
  local_proxies.clear();
  local_proxy_yields.clear();
  const double mass_units_g = static_cast<double>(DensityUnits) * static_cast<double>(LengthUnits) *
                              static_cast<double>(LengthUnits) * static_cast<double>(LengthUnits);
  const double energy_units_erg =
      mass_units_g * static_cast<double>(VelocityUnits) * static_cast<double>(VelocityUnits);
  const double msun_to_code_mass = (mass_units_g > 0.0) ? (SolarMass / mass_units_g) : 0.0;
  const double erg_to_code_energy = (energy_units_erg > 0.0) ? (1.0 / energy_units_erg) : 0.0;
  const int indiv_nsample = enzo::star::GlobalIndividualStarParams().feedback_overlap_sample;

  // Precompute uncovered LBVH volumes across eligible CONT_SUPERNOVA stars in parallel on host
  // threads before the serial proxy assembly loop (100% read-only & bit-for-bit deterministic).
  std::vector<int> cont_sn_cands;
  cont_sn_cands.reserve(cands.size());
  std::vector<int> cand_to_cont_sn(cands.size(), -1);
  for (std::size_t ci = 0; ci < cands.size(); ++ci) {
    LocalCandidateState &st = cands[ci];
    if (st.eligible && !st.is_individual_star && !st.skip_mass_removal &&
        st.star.ReturnFeedbackFlag() == CONT_SUPERNOVA &&
        st.radius > static_cast<Real>(tiny_number) && (!st.sphere_check || st.sphere_contained)) {
      cand_to_cont_sn[ci] = static_cast<int>(cont_sn_cands.size());
      cont_sn_cands.push_back(static_cast<int>(ci));
    }
  }
  std::vector<enzo::subgrid::DiscreteSphereVolumeStats> cont_sn_vstats(cont_sn_cands.size());
  if (!cont_sn_cands.empty()) {
    ensure_aabb();
    const int n_csn = static_cast<int>(cont_sn_cands.size());
    LocalCandidateState *const cands_ptr = cands.data();
    const int *const csn_idx_ptr = cont_sn_cands.data();
    auto *const vstats_ptr = cont_sn_vstats.data();
#ifdef _OPENMP
#pragma omp parallel for if (n_csn >= 2) schedule(dynamic, 1)
#endif
    for (int k = 0; k < n_csn; ++k) {
      LocalCandidateState &st = cands_ptr[csn_idx_ptr[k]];
      vstats_ptr[k] = enzo::particles::ComputeUncoveredSphereVolumeLBVHPrepared(
          aabb, st.star.GetPositionPtr(), st.radius, level, MAX_DEPTH_OF_HIERARCHY - 1,
          static_cast<Real>(1.2));
    }
  }

  for (std::size_t ci = 0; ci < cands.size(); ++ci) {
    LocalCandidateState &st = cands[ci];
    if (!st.eligible) {
      continue;
    }
    const int rec_i = st.rec_idx;
    const int fb = st.star.ReturnFeedbackFlag();
    const Coord *pos = st.star.GetPositionPtr();

    // Individual/multi-element stars inject once at the coarsest level enclosing `st.radius`.
    if (st.is_individual_star) {
      const bool fb_authorized =
          has_indiv_fb_method ||
          (STARFEED_METHOD(POP3_STAR) &&
           (fb == INDIVIDUAL_STAR_NSM || enzo::abs(st.star.ReturnType()) == PopIII));
      if (!fb_authorized || st.radius <= static_cast<Real>(tiny_number)) {
        continue;
      }
      st.sphere_contained =
          (level == 0) ? true
                       : aabb.sphere_contained(level, pos, st.radius, static_cast<Real>(1.0));
      if (!st.sphere_contained) {
        continue;
      }
      if (LevelArray[level + 1] != NULL &&
          aabb.sphere_contained(level + 1, pos, st.radius, static_cast<Real>(1.0))) {
        continue;
      }

      const int max_pop = std::max(0, aabb.max_populated_level());
      const int eff_star_lvl = std::clamp(st.star.ReturnLevel(), 0, max_pop);
      const Real star_lvl_dx =
          RootCellWidth / std::pow(static_cast<Real>(RefineBy), static_cast<Real>(eff_star_lvl));
      const Star star_backup = st.star;
      enzo::star::IndividualStarFeedbackEvent ev{};
      const bool should_inject = enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
          st.star, Time, dtForThisStar, star_lvl_dx, DensityUnits, LengthUnits, TimeUnits,
          VelocityUnits, indiv_yield_channels, ev);

      // Convert Msun ejecta and erg energy to code units and attach per-channel yield offsets.
      if (should_inject) {
        enzo::particles::SphereSourceProxyPOD prx{};
        for (int d = 0; d < 3; ++d) {
          prx.pos[d] = pos[d];
          prx.vel[d] = st.star.GetVelocityPtr()[d];
        }
        prx.ejecta_density = ev.ejecta_mass_msun * msun_to_code_mass;
        prx.ejecta_metal_density = ev.ejecta_metal_msun * msun_to_code_mass;
        prx.ejecta_h_mass = ev.ejecta_h_msun * msun_to_code_mass;
        prx.ejecta_he_mass = ev.ejecta_he_msun * msun_to_code_mass;
        prx.radius = ev.radius_code;
        prx.source_id = st.star.GetIDValue();
        prx.star_type = static_cast<std::int32_t>(st.star.ReturnType());
        prx.mode = static_cast<std::int32_t>(
            enzo::particles::DistributedSourceMode::kIndividualStarFeedback);
        prx.min_level = level;
        prx.max_level = MAX_DEPTH_OF_HIERARCHY - 1;
        prx.overlap_nsample = indiv_nsample;
        const std::size_t prev_yields_sz = local_proxy_yields.size();
        if (!indiv_yield_channels.empty() &&
            ev.channel_yields_msun.size() == indiv_yield_channels.size()) {
          prx.yield_offset = static_cast<std::int32_t>(local_proxy_yields.size());
          for (double ym : ev.channel_yields_msun) {
            local_proxy_yields.push_back(ym * msun_to_code_mass);
          }
        } else {
          prx.yield_offset = -1;
        }
        // Normalize overlap weights across covered cells at the current epoch before commit.
        const double e_tot_code = ev.total_energy_erg * erg_to_code_energy;
        bool norm_ok = enzo::particles::NormalizeIndividualStarSourceProxy(
            LevelArray, prx, e_tot_code, ev.kinetic_fraction);
        if (!norm_ok) {
          // Post-derefinement fallback: inflate radius to reach the coarsest populated cell so
          // a committed stellar mass/SN advance never drops its gas ejecta.
          const Real coarse_fallback_r =
              std::max(prx.radius, static_cast<Real>(0.75) * RootCellWidth);
          prx.radius = coarse_fallback_r;
          norm_ok = enzo::particles::NormalizeIndividualStarSourceProxy(LevelArray, prx, e_tot_code,
                                                                        ev.kinetic_fraction);
        }
        if (norm_ok) {
          local_proxies.push_back(prx);
        } else {
          local_proxy_yields.resize(prev_yields_sz);
          st.star = star_backup;
          continue;
        }
      }

      local_added_feedback_out[static_cast<std::size_t>(rec_i)] = 1U;
      table.star_to_record(st.star, rec_i, /*mark_dirty=*/true);
      continue;
    }

    if (st.sphere_check) {
      if (st.skip_mass_removal) {
        local_added_feedback_out[static_cast<std::size_t>(rec_i)] = 1U;
      }
      if (!st.skip_mass_removal && fb != FORMATION && fb != COLOR_FIELD) {
        st.sphere_contained = aabb.sphere_contained(level, pos, st.radius);
      }
      if (st.radius <= static_cast<Real>(tiny_number) || !st.sphere_contained ||
          ((fb == MBH_THERMAL || fb == MBH_JETS) &&
           (st.radius >= RootCellWidth / static_cast<Real>(2) ||
            st.ejecta_thermal_energy <= static_cast<double>(tiny_number)))) {
        continue;
      }
      if ((fb == MBH_THERMAL || fb == MBH_JETS || fb == CONT_SUPERNOVA) &&
          LevelArray[level + 1] != NULL) {
        if (aabb.sphere_contained(level + 1, pos, st.radius)) {
          continue;
        }
      }
    } else {
      if (level != st.star.ReturnLevel()) {
        continue;
      }
    }

    if (!st.skip_mass_removal) {
      if (fb == MBH_JETS) {
        // MBH_JETS operates strictly inside the 5^3 supercell on the finest owning local grid.
        grid *cg = st.star.ReturnCurrentGrid();
        if (cg != NULL && st.star.ReturnLevel() == level) {
          int cells_mod = 0;
          cg->AddFeedbackSphere(&st.star, level, st.radius, DensityUnits, LengthUnits,
                                VelocityUnits, TemperatureUnits, TimeUnits, st.ejecta_dens,
                                st.ejecta_metal_dens, st.ejecta_thermal_energy, 0.0, 0.0,
                                static_cast<Real>(0), cells_mod);
        }
      } else {
        // Assemble distributed proxy in code density/energy units with optional formation colours.
        enzo::particles::SphereSourceProxyPOD prx{};
        for (int d = 0; d < 3; ++d) {
          prx.pos[d] = pos[d];
          prx.vel[d] = st.star.GetVelocityPtr()[d];
        }
        prx.ejecta_density = st.ejecta_dens;
        prx.ejecta_metal_density = st.ejecta_metal_dens;
        prx.ejecta_thermal_energy = st.ejecta_thermal_energy;
        if (fb == FORMATION && st.use_homogenized_formation_metals) {
          for (int nc = 0; nc < enzo::particles::kNumColourChannels; ++nc) {
            prx.formation_colour_dens[nc] = st.formation_colour_dens[nc];
          }
          prx.use_homogenized_formation_metals = 1;
        }
        prx.radius = st.radius;
        prx.source_id = st.star.GetIDValue();
        prx.star_type = static_cast<std::int32_t>(st.star.ReturnType());
        prx.min_level = level;
        prx.max_level = MAX_DEPTH_OF_HIERARCHY - 1;
        // Map Enzo feedback flag to `DistributedSourceMode` for the sub-brick kernel.
        if (fb == SUPERNOVA || fb == CONT_SUPERNOVA) {
          prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kSupernova);
        } else if (fb == MBH_THERMAL) {
          prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kMbhThermal);
        } else if (fb == STROEMGREN) {
          prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kStroemgren);
        } else if (fb == FORMATION) {
          prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kFormation);
        } else {
          prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kColorField);
        }

        // For CONT_SUPERNOVA, rescale ejecta by uncovered LBVH volumes and clamp to `old_mass`.
        bool push_proxy = true;
        if (fb == CONT_SUPERNOVA) {
          const int csn_idx = cand_to_cont_sn[ci];
          const auto vstats = (csn_idx >= 0)
                                  ? cont_sn_vstats[static_cast<std::size_t>(csn_idx)]
                                  : enzo::particles::ComputeUncoveredSphereVolumeLBVH(
                                        LevelArray, pos, st.radius, level,
                                        MAX_DEPTH_OF_HIERARCHY - 1, static_cast<Real>(1.2));
          if (vstats.leaf_cells <= 0 || vstats.leaf_volume_code <= 0.0) {
            push_proxy = false;
          } else {
            const double v0_code = (4.0 * pi / 3.0) * std::pow(static_cast<double>(st.radius), 3.0);
            prx.mass_volume_scale = v0_code / vstats.leaf_volume_code;
            prx.energy_volume_scale =
                (vstats.ramp_volume_code > 0.0) ? (v0_code / vstats.ramp_volume_code) : 0.0;
            const double old_mass = static_cast<double>(st.star.ReturnMass());
            const double ej_mass = st.ejecta_dens * static_cast<double>(DensityUnits) * v0_code *
                                   std::pow(static_cast<double>(LengthUnits), 3.0) / SolarMass;
            if (old_mass <= 0.0) {
              push_proxy = false;
            } else if (ej_mass > old_mass) {
              const double mass_clamp = old_mass / ej_mass;
              prx.ejecta_density *= mass_clamp;
              prx.ejecta_metal_density *= mass_clamp;
              st.star.AddMass(-static_cast<Real>(old_mass));
              table.mark_local_summary_mutated();
            } else {
              st.star.AddMass(-static_cast<Real>(ej_mass));
              if (old_mass > 1.0e-9 && st.star.ReturnMass() <= static_cast<Real>(1.0e-9)) {
                table.mark_local_summary_mutated();
              }
            }
          }
        }
        if (push_proxy) {
          local_proxies.push_back(prx);
        }
      }
    }

    // Transition single-shot SUPERNOVA particles to DEATH and mark local record dirty.
    if (fb == SUPERNOVA) {
      st.star.SetFeedbackFlag(DEATH);
    }
    local_added_feedback_out[static_cast<std::size_t>(rec_i)] = 1U;
    table.star_to_record(st.star, rec_i, /*mark_dirty=*/true);
  }

  // Step 5: Scatter proxies via 1-way SparseExchangeNBX and execute 1 cell-parallel sub-brick
  // kernel per touched level across the AMR hierarchy.
  const std::vector<field_type> *ych_ptr =
      indiv_yield_channels.empty() ? nullptr : &indiv_yield_channels;
  const std::vector<double> *yval_ptr = local_proxy_yields.empty() ? nullptr : &local_proxy_yields;
  if (enzo::particles::ExecuteMultiGridSources(LevelArray, level, local_proxies, -1, ych_ptr,
                                               yval_ptr) == FAIL) {
    LCAPERF_STOP("StarParticleAddFeedback");
    return FAIL;
  }

  LCAPERF_STOP("StarParticleAddFeedback");
  return SUCCESS;
}
