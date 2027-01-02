/***********************************************************************
/
/  PER-MPI-RANK ACTIVE-ONLY STAR TABLE (RankStarTable)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include "particles/RankStarTable.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "Star.h"
#include "StarTypeDescriptors.h"
#include "EnzoLevelPipeline.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/RankStarChemicalTable.h"
#include "phys_constants.h"
#include "star/PopIIINSMPhysics.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::particles {

namespace {

// Returns solar masses per code mass unit for grid g at g->ReturnTime() via
// (dx_phys)^3 * DensityUnits / SolarMass. Falls back to 1.0 when g is null or non-positive.
double compute_grid_mass_conversion_msun(grid *g) {
  if (g == nullptr) {
    return 1.0;
  }
  Real dens_u = static_cast<Real>(1.0);
  Real len_u = static_cast<Real>(1.0);
  Real temp_u = static_cast<Real>(1.0);
  Real time_u = static_cast<Real>(1.0);
  Real vel_u = static_cast<Real>(1.0);
  GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, g->ReturnTime());
  const double dx = static_cast<double>(len_u) * static_cast<double>(g->GetCellWidthSafe(0));
  const double conv = dx * dx * dx * static_cast<double>(dens_u) / enzo::phys::SolarMass;
  return (conv > 0.0) ? conv : 1.0;
}

// Copies individual-star and Pop III binary sidecar state from a Star wrapper into a POD
// tagged with 64-bit particle ID id. Masses are in M_sun, Teff in K, radius in cm, surface
// gravity in cm s^-2, luminosity in L_sun, and agb_start_s in seconds; host-only.
IndividualStarSidecarPOD BuildSidecarFromStar(const Star &s, PINT id) noexcept {
  IndividualStarSidecarPOD sc{};
  sc.star_id = id;
  sc.birth_mass_msun = s.GetBirthMassValue();
  sc.wind_mass_ejected_msun = s.GetWindMassEjectedValue();
  sc.sn_mass_ejected_msun = s.GetSNMassEjectedValue();
  sc.secondary_birth_mass_msun = s.GetSecondaryBirthMassValue();
  sc.remnant_mass1_msun = s.GetRemnantMass1Value();
  sc.remnant_mass2_msun = s.GetRemnantMass2Value();
  sc.teff_k = s.GetTeffKValue();
  sc.radius_cm = s.GetRadiusCmValue();
  sc.surface_gravity_cgs = s.GetSurfaceGravityCgsValue();
  sc.luminosity_lsun = s.GetLuminosityLsunValue();
  sc.agb_start_s = s.GetAgbStartSecValue();
  sc.snia_channel = s.GetSNIaChannelValue();
  sc.pop3_flag = s.GetPopIIIFlagValue();
  sc.properties_valid = s.GetIndivPropsValidValue();
  sc.binary_stage = s.GetBinaryStageValue();
  sc.primary_remnant_kind = s.GetPrimaryRemnantKindValue();
  sc.secondary_remnant_kind = s.GetSecondaryRemnantKindValue();
  sc.origin_individual_star = s.GetOriginIndividualStarValue();
  return sc;
}

}  // namespace

RankStarTable &RankStarTable::instance() noexcept {
  static RankStarTable table;
  return table;
}

// Resets all rank-local star records, overflow/sidecar pools, CSR offsets, epoch watermarks,
// and per-grid NumberOfStars counts. Does not touch RankParticleStore or invoke MPI; host-only.
void RankStarTable::clear() noexcept {
  for (grid *g : local_grids_) {
    if (g != nullptr) {
      g->SetNumberOfStars(0);
    }
  }
  num_local_grids_ = 0;
  std::fill_n(level_offsets_, MAX_DEPTH_OF_HIERARCHY + 1, 0);
  grid_offsets_.assign(1, 0);
  local_grids_.clear();
  grid_to_local_idx_.clear();
  records_.clear();
  overflow_samples_.clear();
  indiv_sidecars_.clear();
  id_to_idx_.clear();
  last_merge_checked_next_id_ = -1;
  global_mbh_count_ = 0;
  last_grid_layout_epoch_ = 0u;
  std::fill_n(last_synced_level_epoch_, MAX_DEPTH_OF_HIERARCHY, std::uint64_t(0u));
  std::fill_n(last_clean_new_star_gen_, MAX_DEPTH_OF_HIERARCHY, std::uint64_t(0u));
  std::fill_n(last_clean_mutation_gen_, MAX_DEPTH_OF_HIERARCHY, std::uint64_t(0u));
  std::fill_n(last_clean_star_dirty_gen_, MAX_DEPTH_OF_HIERARCHY, std::uint64_t(0u));
  std::fill_n(level_has_unborn_scan_pending_, MAX_DEPTH_OF_HIERARCHY, false);
  initial_discovery_done_ = false;
  global_summary_dirty_ = true;
  csr_partition_valid_ = false;
  fast_summary_ = FastSummary{};
}

const RankStarTable::FastSummary &RankStarTable::ensure_fast_summary() const {
  if (fast_summary_.valid) {
    return fast_summary_;
  }
  FastSummary fs{};
  fs.valid = true;
  fs.all_classic_pod = true;
  fs.min_death_time = static_cast<Coord>(huge_number);
  fs.init_flag_valid_lo = static_cast<Coord>(0);
  fs.init_flag_valid_hi = static_cast<Coord>(-1);

  for (const StarRecordPOD &rec : records_) {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (rec.indiv_sidecar_idx >= 0 || !(abs_t == PopII || abs_t == PopIII || abs_t == BlackHole ||
                                        abs_t == SimpleSource || abs_t == PopIII_CF)) {
      fs.all_classic_pod = false;
    }
    const int fb = rec.feedback_flag;
    if (rec.type == NormalStar && rec.level >= 0 && rec.level < 64) {
      fs.normal_star_level_mask |= (std::uint64_t(1) << static_cast<unsigned>(rec.level));
    }
    if (enzo::star::IsMultiElementStarFeedbackFlag(fb) || fb == MBH_THERMAL || fb == MBH_JETS ||
        (fb != NO_FEEDBACK && !(fb == STROEMGREN && RadiativeTransfer))) {
      fs.any_feedback_non_normal = true;
    }
    const bool accr_core =
        (rec.type == BlackHole) ||
        (rec.type == MBH && (MBHAccretion != 0 || (MBHFeedback >= 2 && MBHFeedback <= 5))) ||
        (rec.naccretions > 0) ||
        (std::fabs(static_cast<double>(rec.delta_mass_msun)) >= static_cast<double>(tiny_number));
    if (accr_core) {
      fs.any_accrete_finest = true;
      if (fb == FORMATION) {
        fs.any_accrete_any_level = true;
      }
    }
    if (rec.type == BlackHole) {
      fs.any_blackhole = true;
    }
    if (rec.dirty_to_particle != 0U) {
      fs.any_dirty_to_particle = true;
      fs.any_finalize_step6 = true;
    }
    if (rec.delta_mass_msun != static_cast<Real>(0)) {
      fs.any_finalize_step6 = true;
    }
    if (rec.type < 0 &&
        (abs_t == IndividualStar || abs_t == IndividualStarPopIII || abs_t == IndividualStarWD ||
         abs_t == IndividualStarRemnant || abs_t == IndividualStarUnresolved ||
         abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY)) {
      fs.any_finalize_step6 = true;
    }
    if (rec.type >= 0) {
      const Coord death_t = static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime);
      if (death_t < fs.min_death_time) {
        fs.min_death_time = death_t;
      }
    }
  }
  fast_summary_ = fs;
  return fast_summary_;
}

bool RankStarTable::can_skip_init_flag_scan(Coord time_now, Real /*inv_myr_code*/) const {
  const FastSummary &fs = ensure_fast_summary();
  return fs.all_classic_pod && fs.init_flag_valid_hi >= fs.init_flag_valid_lo &&
         time_now >= fs.init_flag_valid_lo && time_now <= fs.init_flag_valid_hi;
}

void RankStarTable::record_clean_init_flag_scan(Coord time_now, Real inv_myr_code) const {
  const FastSummary &fs_cur = ensure_fast_summary();
  if (!fs_cur.all_classic_pod || inv_myr_code <= static_cast<Real>(0)) {
    fast_summary_.init_flag_valid_lo = static_cast<Coord>(0);
    fast_summary_.init_flag_valid_hi = static_cast<Coord>(-1);
    return;
  }
  Coord lo = static_cast<Coord>(-huge_number);
  Coord hi = static_cast<Coord>(huge_number);
  const double inv_myr_d = static_cast<double>(inv_myr_code);
  const double sn_start_dt = static_cast<double>(enzo::star::kStarClusterSNeStartMyr) / inv_myr_d;
  const double sn_end_dt = static_cast<double>(enzo::star::kStarClusterSNeEndMyr) / inv_myr_d;
  for (const StarRecordPOD &rec : records_) {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (abs_t == PopII && rec.type > 0 && !StarClusterUnresolvedModel) {
      const double t_start = static_cast<double>(rec.birth_time) + sn_start_dt;
      const double t_end = static_cast<double>(rec.birth_time) + sn_end_dt;
      const double eps = 1e-6 * std::max(1.0, std::fabs(t_end));
      if (rec.feedback_flag == CONT_SUPERNOVA) {
        lo = std::max<Coord>(lo, static_cast<Coord>(t_start + eps));
        hi = std::min<Coord>(hi, static_cast<Coord>(t_end - eps));
      } else if (rec.feedback_flag == NO_FEEDBACK) {
        if (static_cast<double>(time_now) <= t_start) {
          hi = std::min<Coord>(hi, static_cast<Coord>(t_start - eps));
        } else if (static_cast<double>(time_now) >= t_end) {
          lo = std::max<Coord>(lo, static_cast<Coord>(t_end + eps));
        } else {
          hi = static_cast<Coord>(-1);
          break;
        }
      } else {
        hi = static_cast<Coord>(-1);
        break;
      }
    } else if (abs_t == PopIII && rec.type > 0 && rec.feedback_flag != DEATH &&
               rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
      const double t_dead = static_cast<double>(rec.birth_time) + static_cast<double>(rec.lifetime);
      const double eps = 1e-6 * std::max(1.0, std::fabs(t_dead));
      if (rec.feedback_flag == NO_FEEDBACK && static_cast<double>(time_now) <= t_dead) {
        hi = std::min<Coord>(hi, static_cast<Coord>(t_dead - eps));
      } else if (rec.feedback_flag == SUPERNOVA && static_cast<double>(time_now) > t_dead) {
        lo = std::max<Coord>(lo, static_cast<Coord>(t_dead + eps));
      } else {
        hi = static_cast<Coord>(-1);
        break;
      }
    }
  }
  fast_summary_.init_flag_valid_lo = lo;
  fast_summary_.init_flag_valid_hi = hi;
}

int RankStarTable::find_index_by_id(PINT id) const noexcept {
  const auto it = id_to_idx_.find(id);
  return (it != id_to_idx_.end()) ? it->second : -1;
}

// Resolves g to its index in local_grids_ in O(1) via grid::GetParticleStoreLocalGridIdx()
// when aligned with RankParticleStore, or via grid_to_local_idx_. Returns -1 if absent.
int RankStarTable::find_local_grid_index(const grid *g) const noexcept {
  if (g == nullptr) {
    return -1;
  }
  const int sidx = g->GetParticleStoreLocalGridIdx();
  if (sidx >= 0 && sidx < static_cast<int>(local_grids_.size()) &&
      local_grids_[static_cast<std::size_t>(sidx)] == g) {
    return sidx;
  }
  const auto it = grid_to_local_idx_.find(g);
  return (it != grid_to_local_idx_.end()) ? it->second : -1;
}

// Populates local_grids_ with grids owned by MyProcessorNumber. Mirrors RankParticleStore's
// local grid order when initialized (skipped when grid_layout_epoch is unchanged), otherwise
// scans LevelArray across all hierarchy levels and populates grid_to_local_idx_; host-only.
void RankStarTable::collect_local_grids(LevelHierarchyEntry *LevelArray[]) {
  auto &store = RankParticleStore::instance();
  if (store.is_initialized()) {
    const std::uint64_t cur_epoch = store.grid_layout_epoch();
    if (cur_epoch != 0u && cur_epoch == last_grid_layout_epoch_ &&
        local_grids_.size() == store.local_grids().size()) {
      num_local_grids_ = static_cast<int>(local_grids_.size());
      return;
    }
    const auto &store_grids = store.local_grids();
    // Keep 1:1 index alignment with RankParticleStore::local_grids_ so find_local_grid_index
    // resolves in O(1) via grid::GetParticleStoreLocalGridIdx() without rebuilding an O(Ngrids)
    // std::unordered_map on every RebuildHierarchy particle commit.
    local_grids_ = store_grids;
    grid_to_local_idx_.clear();
    last_grid_layout_epoch_ = cur_epoch;
    std::fill_n(last_clean_new_star_gen_, MAX_DEPTH_OF_HIERARCHY, std::uint64_t(0u));
    std::fill_n(last_clean_star_dirty_gen_, MAX_DEPTH_OF_HIERARCHY, std::uint64_t(0u));
  } else if (LevelArray != nullptr) {
    local_grids_.clear();
    grid_to_local_idx_.clear();
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
        grid *g = cur->GridData;
        if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
          const int idx = static_cast<int>(local_grids_.size());
          local_grids_.push_back(g);
          grid_to_local_idx_[g] = idx;
        }
      }
    }
  } else {
    local_grids_.clear();
    grid_to_local_idx_.clear();
  }
  num_local_grids_ = static_cast<int>(local_grids_.size());
}

// Stores a star's future accretion schedule (code-time times, accretion rates) in rec. Keeps
// up to 2 samples inline; larger schedules also append the full sequence to overflow_samples_
// and record the starting offset in rec.accr_overflow_offset. Host-only.
void RankStarTable::set_record_accretion_schedule(StarRecordPOD &rec, int count, const Coord *times,
                                                  const Real *rates) {
  const int n = (count > 0 && times != nullptr && rates != nullptr) ? count : 0;
  rec.naccretions = n;
  rec.accr_time_inline[0] = static_cast<Coord>(0);
  rec.accr_time_inline[1] = static_cast<Coord>(0);
  rec.accr_rate_inline[0] = static_cast<Real>(0);
  rec.accr_rate_inline[1] = static_cast<Real>(0);
  if (n <= 2) {
    rec.accr_overflow_offset = -1;
    for (int i = 0; i < n; ++i) {
      rec.accr_time_inline[i] = times[i];
      rec.accr_rate_inline[i] = rates[i];
    }
  } else {
    rec.accr_time_inline[0] = times[0];
    rec.accr_time_inline[1] = times[1];
    rec.accr_rate_inline[0] = rates[0];
    rec.accr_rate_inline[1] = rates[1];
    rec.accr_overflow_offset = static_cast<int>(overflow_samples_.size());
    for (int i = 0; i < n; ++i) {
      overflow_samples_.push_back(StarAccretionSamplePOD{times[i], rates[i]});
    }
  }
}

// Reclaims dead entries from overflow_samples_ by retaining only slices referenced by active
// records with naccretions > 2 and valid bounds, remapping accr_overflow_offset in place.
// Out-of-range overflow references are reset to -1 and truncated to 2 inline slots; host-only.
void RankStarTable::compact_overflow_pool() {
  bool any_overflow = false;
  for (const StarRecordPOD &r : records_) {
    if (r.naccretions > 2 && r.accr_overflow_offset >= 0) {
      any_overflow = true;
      break;
    }
  }
  if (!any_overflow) {
    overflow_samples_.clear();
    for (StarRecordPOD &r : records_) {
      r.accr_overflow_offset = -1;
    }
    return;
  }
  std::vector<StarAccretionSamplePOD> compacted;
  compacted.reserve(overflow_samples_.size());
  for (StarRecordPOD &r : records_) {
    if (r.naccretions > 2 && r.accr_overflow_offset >= 0 &&
        r.accr_overflow_offset + r.naccretions <= static_cast<int>(overflow_samples_.size())) {
      const int new_off = static_cast<int>(compacted.size());
      for (int i = 0; i < r.naccretions; ++i) {
        compacted.push_back(
            overflow_samples_[static_cast<std::size_t>(r.accr_overflow_offset + i)]);
      }
      r.accr_overflow_offset = new_off;
    } else {
      r.accr_overflow_offset = -1;
      if (r.naccretions > 2) {
        r.naccretions = 2;
      }
    }
  }
  overflow_samples_.swap(compacted);
}

// Reclaims unused entries from indiv_sidecars_ by copying only slots still referenced by
// records_ and rewriting indiv_sidecar_idx contiguously, resetting invalid indices to -1.
// Host-only, rank-local.
void RankStarTable::compact_indiv_sidecars() {
  bool any_indiv = false;
  for (const StarRecordPOD &r : records_) {
    if (r.indiv_sidecar_idx >= 0 &&
        r.indiv_sidecar_idx < static_cast<int>(indiv_sidecars_.size())) {
      any_indiv = true;
      break;
    }
  }
  if (!any_indiv) {
    indiv_sidecars_.clear();
    for (StarRecordPOD &r : records_) {
      r.indiv_sidecar_idx = -1;
    }
    return;
  }
  std::vector<IndividualStarSidecarPOD> compacted;
  compacted.reserve(records_.size());
  for (StarRecordPOD &r : records_) {
    if (r.indiv_sidecar_idx >= 0 &&
        r.indiv_sidecar_idx < static_cast<int>(indiv_sidecars_.size())) {
      const int new_idx = static_cast<int>(compacted.size());
      compacted.push_back(indiv_sidecars_[static_cast<std::size_t>(r.indiv_sidecar_idx)]);
      r.indiv_sidecar_idx = new_idx;
    } else {
      r.indiv_sidecar_idx = -1;
    }
  }
  indiv_sidecars_.swap(compacted);
}

// Serializes a Star wrapper into a StarRecordPOD bound to local_grid_idx (positions/times in
// code units, masses in M_sun). When non-null, appends an IndividualStarSidecarPOD to indiv_out
// for stars requiring sidecar state and full accretion schedules (>2 samples) to overflow_out.
// Clears dirty_to_particle on the returned record; host-only.
StarRecordPOD RankStarTable::make_record_from_star(
    const Star &in_star, int local_grid_idx, std::vector<StarAccretionSamplePOD> *overflow_out,
    std::vector<IndividualStarSidecarPOD> *indiv_out) const {
  StarRecordPOD rec{};
  const Coord *p = in_star.GetPositionPtr();
  const Real *v = in_star.GetVelocityPtr();
  const Real *dv = in_star.GetDeltaVelocityPtr();
  const Real *am = in_star.GetAccretedAngMomPtr();
  for (int d = 0; d < 3; ++d) {
    rec.pos[d] = p[d];
    rec.vel[d] = v[d];
    rec.delta_vel[d] = dv[d];
    rec.accreted_angmom[d] = am[d];
  }
  rec.birth_time = static_cast<Coord>(in_star.GetBirthTimeValue());
  rec.last_accretion_rate = in_star.GetLastAccretionRateValue();
  rec.mass_msun = in_star.GetMassValue();
  rec.final_mass_msun = in_star.GetFinalMassValue();
  rec.delta_mass_msun = in_star.GetDeltaMassValue();
  rec.not_ejected_mass_msun = in_star.GetNotEjectedMassValue();
  rec.lifetime = in_star.GetLifetimeValue();
  rec.metallicity = in_star.GetMetallicityValue();
  rec.delta_z = in_star.GetDeltaZValue();
  rec.id = in_star.GetIDValue();
  rec.type = static_cast<std::int32_t>(in_star.GetTypeValue());
  rec.feedback_flag = static_cast<std::int32_t>(in_star.GetFeedbackFlagValue());
  rec.level = static_cast<std::int32_t>(in_star.GetLevelValue());
  rec.grid_id = static_cast<std::int32_t>(in_star.GetGridIDValue());
  rec.local_grid_idx = static_cast<std::int32_t>(local_grid_idx);
  rec.added_emissivity = in_star.GetEmissivityFlagValue() ? 1U : 0U;
  rec.dirty_to_particle = 0U;
  rec.indiv_sidecar_idx = -1;

  // Attach sidecar payload only for star types carrying individual/binary evolution state.
  if (indiv_out != nullptr && in_star.NeedsStarSidecar()) {
    rec.indiv_sidecar_idx = static_cast<int>(indiv_out->size());
    indiv_out->push_back(BuildSidecarFromStar(in_star, rec.id));
  }

  // Always mirror the first 2 accretion samples inline; append >2 schedules to overflow_out.
  const int nacc = in_star.GetNumAccretions();
  const Coord *at = in_star.GetAccretionTimePtr();
  const Real *ar = in_star.GetAccretionRatePtr();
  rec.naccretions = (nacc > 0 && at != nullptr && ar != nullptr) ? nacc : 0;
  rec.accr_overflow_offset = -1;
  for (int i = 0; i < 2; ++i) {
    rec.accr_time_inline[i] = (i < rec.naccretions) ? at[i] : static_cast<Coord>(0);
    rec.accr_rate_inline[i] = (i < rec.naccretions) ? ar[i] : static_cast<Real>(0);
  }
  if (rec.naccretions > 2 && overflow_out != nullptr) {
    rec.accr_overflow_offset = static_cast<int>(overflow_out->size());
    for (int i = 0; i < rec.naccretions; ++i) {
      overflow_out->push_back(StarAccretionSamplePOD{at[i], ar[i]});
    }
  }
  return rec;
}

// Hydrates out_star from rec, cur_grid, optional overflow_base samples, and optional
// indiv_base sidecar fields. Uses the 2 inline accretion slots when naccretions <= 2 or no
// overflow buffer is provided, and restores full sidecar state when indiv_sidecar_idx >= 0.
// Host-only; does not copy data from RankParticleStore.
void RankStarTable::populate_star_from_record_pod(
    const StarRecordPOD &rec, const StarAccretionSamplePOD *overflow_base, grid *cur_grid,
    Star &out_star, const IndividualStarSidecarPOD *indiv_base) const {
  Coord inline_times[2] = {rec.accr_time_inline[0], rec.accr_time_inline[1]};
  Real inline_rates[2] = {rec.accr_rate_inline[0], rec.accr_rate_inline[1]};
  if (rec.naccretions <= 2 || overflow_base == nullptr || rec.accr_overflow_offset < 0) {
    const int n = std::min<int>(std::max<int>(0, rec.naccretions), 2);
    out_star.LoadFromPODFields(
        cur_grid, rec.id, rec.type, rec.feedback_flag, rec.level, rec.grid_id, rec.pos, rec.vel,
        rec.delta_vel, rec.accreted_angmom, rec.mass_msun, rec.final_mass_msun, rec.delta_mass_msun,
        rec.not_ejected_mass_msun, rec.birth_time, rec.lifetime, rec.metallicity, rec.delta_z,
        rec.last_accretion_rate, rec.added_emissivity != 0, n, inline_times, inline_rates);
  } else {
    std::vector<Coord> times(static_cast<std::size_t>(rec.naccretions));
    std::vector<Real> rates(static_cast<std::size_t>(rec.naccretions));
    for (int i = 0; i < rec.naccretions; ++i) {
      times[static_cast<std::size_t>(i)] = overflow_base[rec.accr_overflow_offset + i].time;
      rates[static_cast<std::size_t>(i)] = overflow_base[rec.accr_overflow_offset + i].rate;
    }
    out_star.LoadFromPODFields(
        cur_grid, rec.id, rec.type, rec.feedback_flag, rec.level, rec.grid_id, rec.pos, rec.vel,
        rec.delta_vel, rec.accreted_angmom, rec.mass_msun, rec.final_mass_msun, rec.delta_mass_msun,
        rec.not_ejected_mass_msun, rec.birth_time, rec.lifetime, rec.metallicity, rec.delta_z,
        rec.last_accretion_rate, rec.added_emissivity != 0, rec.naccretions, times.data(),
        rates.data());
  }
  if (indiv_base != nullptr && rec.indiv_sidecar_idx >= 0) {
    const IndividualStarSidecarPOD &sc = indiv_base[rec.indiv_sidecar_idx];
    out_star.LoadIndividualSidecarFields(
        sc.birth_mass_msun, sc.wind_mass_ejected_msun, sc.sn_mass_ejected_msun, sc.teff_k,
        sc.radius_cm, sc.surface_gravity_cgs, sc.luminosity_lsun, sc.agb_start_s, sc.snia_channel,
        sc.pop3_flag, sc.properties_valid, sc.secondary_birth_mass_msun, sc.remnant_mass1_msun,
        sc.remnant_mass2_msun, sc.binary_stage, sc.primary_remnant_kind, sc.secondary_remnant_kind,
        sc.origin_individual_star);
  }
}

// Materializes out_star from records_[record_idx] using the table's current overflow/sidecar
// pools and local grid pointer. No-op when record_idx is out of bounds; host-only.
void RankStarTable::record_to_star(int record_idx, Star &out_star) const {
  if (record_idx < 0 || record_idx >= static_cast<int>(records_.size())) {
    return;
  }
  const StarRecordPOD &rec = records_[static_cast<std::size_t>(record_idx)];
  grid *cg = local_grid(rec.local_grid_idx);
  populate_star_from_record_pod(rec, overflow_samples_.empty() ? nullptr : overflow_samples_.data(),
                                cg, out_star,
                                indiv_sidecars_.empty() ? nullptr : indiv_sidecars_.data());
}

// Writes in_star back into records_[record_idx], preserving local_grid_idx and reusing the
// existing indiv_sidecar_idx slot when present. Also updates RankStarChemicalTable lifecycle
// and binary state for sidecar-backed stars. Sets dirty_to_particle if mark_dirty is true,
// otherwise preserves the previous dirty flag; host-only.
void RankStarTable::star_to_record(const Star &in_star, int record_idx, bool mark_dirty) {
  if (record_idx < 0 || record_idx >= static_cast<int>(records_.size())) {
    return;
  }
  StarRecordPOD &dst = records_[static_cast<std::size_t>(record_idx)];
  const int keep_lgi = dst.local_grid_idx;
  const int prev_sidx = dst.indiv_sidecar_idx;
  const std::uint8_t prev_dirty = dst.dirty_to_particle;
  StarRecordPOD updated = make_record_from_star(in_star, keep_lgi, &overflow_samples_, nullptr);
  if (in_star.NeedsStarSidecar()) {
    const IndividualStarSidecarPOD sc = BuildSidecarFromStar(in_star, updated.id);
    if (prev_sidx >= 0 && prev_sidx < static_cast<int>(indiv_sidecars_.size())) {
      indiv_sidecars_[static_cast<std::size_t>(prev_sidx)] = sc;
      updated.indiv_sidecar_idx = prev_sidx;
    } else {
      updated.indiv_sidecar_idx = static_cast<int>(indiv_sidecars_.size());
      indiv_sidecars_.push_back(sc);
    }
    auto &chem_tbl = RankStarChemicalTable::instance();
    chem_tbl.update_lifecycle_state(updated.id, updated.type, sc.snia_channel, sc.pop3_flag);
    if (in_star.HasBinaryState()) {
      chem_tbl.update_binary_state(
          updated.id, updated.type, sc.birth_mass_msun, updated.birth_time, updated.metallicity,
          sc.binary_stage, sc.secondary_birth_mass_msun, sc.remnant_mass1_msun,
          sc.remnant_mass2_msun, sc.primary_remnant_kind, sc.secondary_remnant_kind,
          sc.origin_individual_star, sc.pop3_flag);
    }
  }
  updated.dirty_to_particle = mark_dirty ? 1U : prev_dirty;
  const bool summary_fields_same =
      fast_summary_.valid && (updated.type == dst.type) &&
      (updated.feedback_flag == dst.feedback_flag) && (updated.level == dst.level) &&
      (updated.naccretions == dst.naccretions) &&
      (updated.delta_mass_msun == dst.delta_mass_msun) && (updated.birth_time == dst.birth_time) &&
      (updated.lifetime == dst.lifetime) && (updated.indiv_sidecar_idx == dst.indiv_sidecar_idx);
  dst = updated;
  if (summary_fields_same) {
    if (dst.dirty_to_particle != 0U) {
      fast_summary_.any_dirty_to_particle = true;
      fast_summary_.any_finalize_step6 = true;
    }
  } else {
    invalidate_fast_summary();
  }
}

// Inserts a new StarRecordPOD for in_star or updates the existing record matching its 64-bit
// PINT id (marking it dirty to particle store). Resolves local_grid_idx from in_star's grid
// when negative, increments the grid's NumberOfStars on insert, and returns the record index.
// Callers must run rebuild_csr_partition() before relying on level/grid CSR ranges.
int RankStarTable::upsert_from_star(const Star &in_star, int local_grid_idx) {
  int lgi = local_grid_idx;
  if (lgi < 0 && in_star.GetCurrentGridPtr() != nullptr) {
    lgi = find_local_grid_index(in_star.GetCurrentGridPtr());
  }
  const int existing = find_index_by_id(in_star.GetIDValue());
  if (existing >= 0) {
    star_to_record(in_star, existing, true);
    if (lgi >= 0) {
      records_[static_cast<std::size_t>(existing)].local_grid_idx = lgi;
    }
    return existing;
  }
  StarRecordPOD rec = make_record_from_star(in_star, lgi, &overflow_samples_, &indiv_sidecars_);
  const int idx = static_cast<int>(records_.size());
  records_.push_back(rec);
  id_to_idx_[rec.id] = idx;
  csr_partition_valid_ = false;
  invalidate_fast_summary();
  if (lgi >= 0 && lgi < static_cast<int>(local_grids_.size()) &&
      local_grids_[static_cast<std::size_t>(lgi)] != nullptr) {
    grid *g = local_grids_[static_cast<std::size_t>(lgi)];
    g->SetNumberOfStars(g->ReturnNumberOfStars() + 1);
  }
  return idx;
}

// Sorts records_ into deterministic (level, local_grid_idx, id) CSR order, compacts overflow
// and individual-sidecar pools, rebuilds id_to_idx_, level_offsets_, and grid_offsets_, and
// writes each local grid's NumberOfStars count. Refreshes local_grids_ first when LevelArray
// is non-null; resets out-of-range local_grid_idx to 0 and clamps level bounds.
void RankStarTable::rebuild_csr_partition(LevelHierarchyEntry *LevelArray[]) {
  if (LevelArray != nullptr) {
    collect_local_grids(LevelArray);
  }

  for (StarRecordPOD &rec : records_) {
    if (rec.local_grid_idx < 0 || rec.local_grid_idx >= num_local_grids_) {
      rec.local_grid_idx = 0;
    }
    grid *g = local_grid(rec.local_grid_idx);
    if (g != nullptr) {
      rec.grid_id = g->GetGridID();
    }
    rec.level =
        std::max<std::int32_t>(0, std::min<std::int32_t>(MAX_DEPTH_OF_HIERARCHY - 1, rec.level));
  }

  // Deterministic lexicographic ordering enables contiguous CSR ranges per level and grid.
  std::sort(records_.begin(), records_.end(), [](const StarRecordPOD &a, const StarRecordPOD &b) {
    if (a.level != b.level) {
      return a.level < b.level;
    }
    if (a.local_grid_idx != b.local_grid_idx) {
      return a.local_grid_idx < b.local_grid_idx;
    }
    return a.id < b.id;
  });

  compact_overflow_pool();
  compact_indiv_sidecars();

  // Rebuild O(1) id lookup and exclusive prefix sums for level and local-grid CSR slices.
  id_to_idx_.clear();
  id_to_idx_.reserve(records_.size() * 2 + 8);
  std::fill_n(level_offsets_, MAX_DEPTH_OF_HIERARCHY + 1, 0);
  grid_offsets_.assign(static_cast<std::size_t>(num_local_grids_ + 1), 0);

  const int n = static_cast<int>(records_.size());
  for (int i = 0; i < n; ++i) {
    const StarRecordPOD &r = records_[static_cast<std::size_t>(i)];
    id_to_idx_[r.id] = i;
    ++level_offsets_[r.level + 1];
    if (r.local_grid_idx >= 0 && r.local_grid_idx < num_local_grids_) {
      ++grid_offsets_[static_cast<std::size_t>(r.local_grid_idx + 1)];
    }
  }
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    level_offsets_[l + 1] += level_offsets_[l];
  }
  for (int g = 0; g < num_local_grids_; ++g) {
    grid_offsets_[static_cast<std::size_t>(g + 1)] += grid_offsets_[static_cast<std::size_t>(g)];
    if (local_grids_[static_cast<std::size_t>(g)] != nullptr) {
      const int cnt = grid_offsets_[static_cast<std::size_t>(g + 1)] -
                      grid_offsets_[static_cast<std::size_t>(g)];
      local_grids_[static_cast<std::size_t>(g)]->SetNumberOfStars(cnt);
    }
  }
  csr_partition_valid_ = true;
  invalidate_fast_summary();
}

// Enrolls active stars on a single locally owned grid g at hierarchy level during
// checkpoint-restart reconstruction.
//
// Evaluates enzo::star::IsRestartActiveStarCandidate at g->ReturnTime() (code units) along
// with RankStarChemicalTable flags for SN Ia-destined white dwarfs and active Pop III binaries.
// Black-hole particles with attr_life < 1.0 are normalized to huge_number to remain active,
// and MBH stars print diagnostics and assign accreted angular momentum for MBHFeedback 2..5.
//
// Algorithm:
//   Step 1: On store-backed slices, scan host-authoritative type/id arrays (parallel OpenMP
//           pre-check when inner_threads() > 1 and np >= 16384) to skip empty candidate grids.
//   Step 2: When <= 4096 candidates exist, batch point-read only those special slots from
//           RankParticleStore without triggering a full-slab D2H copy or dirtying H2D state.
//   Step 3: Otherwise call RequireOnHost(kParticles, kReadWrite) and register g if missing.
//   Step 4: Filter candidates, normalize BH lifetimes, append deduplicated StarRecordPOD rows
//           entries with sidecars/overflow, and add the enrolled count to g->NumberOfStars.
//
// Rank-local and host-only (no MPI). Call rebuild_csr_partition() after enrolling all grids.
int RankStarTable::enroll_grid_restart_stars(grid *g, int level) {
  if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }
  const int np = g->ReturnNumberOfParticles();
  if (np <= 0) {
    g->ClearNewStarScanDirty();
    g->ClearStarParticlesDirty();
    return SUCCESS;
  }

  const bool rad_fb = (StarParticleRadiativeFeedback == TRUE);
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);
  const Coord now = g->ReturnTime();

  auto is_restart_candidate_type = [rad_fb](int pt) noexcept -> bool {
    return enzo::star::IsRestartStarCandidateType(pt, rad_fb);
  };
  auto is_unborn_star_type = [](int pt) noexcept -> bool {
    return pt < 0 && pt != kDeletedParticleType;
  };

  // Step 1: Fast host-metadata scan for store-backed slices. h_type_ and h_id_ are always
  // authoritative on host in RankParticleStore, so grids with zero restart-star candidates need
  // 0 B D2H/H2D, and grids with <= 4096 candidates can point-read only those particles without
  // pulling millions of dark-matter particles to host or dirtying the level for H2D re-upload.
  auto &store = RankParticleStore::instance();
  if (g->IsStoreBackedParticleSlice() && store.is_initialized()) {
    const auto hv = store.host_view();
    const int slice_b = g->GetParticleSliceBegin();
    if (hv.type != nullptr && hv.id != nullptr && slice_b >= 0 &&
        slice_b + np <= store.num_particles()) {
      const int *type_p = hv.type + slice_b;
      [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
      if (inner_nt > 1 && np >= 16384) {
        int any_cand = 0;
        int any_unborn = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(| : any_cand, any_unborn) schedule(static)
#endif
        for (int pi = 0; pi < np; ++pi) {
          const int pt = type_p[pi];
          if (is_restart_candidate_type(pt)) {
            any_cand = 1;
          } else if (is_unborn_star_type(pt)) {
            any_unborn = 1;
          }
        }
        if (any_cand == 0) {
          if (any_unborn == 0) {
            g->ClearNewStarScanDirty();
          } else if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
            level_has_unborn_scan_pending_[level] = true;
          }
          g->ClearStarParticlesDirty();
          return SUCCESS;
        }
      }
      std::vector<int> cand_local_idx;
      bool has_unborn = false;
      for (int pi = 0; pi < np; ++pi) {
        const int pt = type_p[pi];
        if (is_restart_candidate_type(pt)) {
          cand_local_idx.push_back(pi);
        } else if (is_unborn_star_type(pt)) {
          has_unborn = true;
        }
      }
      if (cand_local_idx.empty()) {
        if (!has_unborn) {
          g->ClearNewStarScanDirty();
        } else if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
          level_has_unborn_scan_pending_[level] = true;
        }
        g->ClearStarParticlesDirty();
        return SUCCESS;
      }
      // Step 2: Batched point-read path avoids full-slab D2H/H2D on sparse star populations.
      if (cand_local_idx.size() <= 4096u) {
        int lgi = find_local_grid_index(g);
        if (lgi < 0) {
          lgi = static_cast<int>(local_grids_.size());
          local_grids_.push_back(g);
          grid_to_local_idx_[g] = lgi;
          num_local_grids_ = static_cast<int>(local_grids_.size());
        }
        const int ncand = static_cast<int>(cand_local_idx.size());
        std::vector<int> cand_slots(static_cast<std::size_t>(ncand));
        for (int c = 0; c < ncand; ++c) {
          cand_slots[static_cast<std::size_t>(c)] =
              slice_b + cand_local_idx[static_cast<std::size_t>(c)];
        }
        std::vector<RankParticleStore::SpecialStarStatePOD> states(static_cast<std::size_t>(ncand));
        store.read_special_star_states_batch(cand_slots.data(), ncand, states.data());
        // Filter candidates against restart active-window rules and normalize BH lifetimes.
        int added = 0;
        for (int c = 0; c < ncand; ++c) {
          const int i = cand_local_idx[static_cast<std::size_t>(c)];
          const int pt = type_p[i];
          const auto &st = states[static_cast<std::size_t>(c)];
          if (!st.valid) {
            continue;
          }
          const Coord bt = (st.num_attrs >= 1) ? static_cast<Coord>(st.attr[0]) : Coord(0);
          Real attr_life = (st.num_attrs >= 2) ? st.attr[1] : Real(0);
          const PINT pid = hv.id[slice_b + i];
          const bool snia_wd = (pt == PARTICLE_TYPE_INDIVIDUAL_STAR_WD) &&
                               RankStarChemicalTable::instance().is_snia_destined_wd(pid);
          const bool active_pop3_binary =
              (pt == PARTICLE_TYPE_SINGLE_STAR) &&
              RankStarChemicalTable::instance().has_active_binary_stage(pid);
          if (!enzo::star::IsRestartActiveStarCandidate(pt, now, bt, attr_life, rad_fb, mag_sn,
                                                        snia_wd, active_pop3_binary)) {
            continue;
          }
          if (pt == PARTICLE_TYPE_BLACK_HOLE && attr_life < static_cast<Real>(1.0)) {
            attr_life = static_cast<Real>(huge_number);
            g->SetParticleAttributeAt(1, i, attr_life);
            Real attr_upd[3] = {st.attr[0], attr_life, st.attr[2]};
            store.mirror_update_special(pid, g, st.pos, st.vel, st.mass, pt, attr_upd);
          }
          // Skip duplicate IDs; initialize angular momentum for MBHFeedback modes 2 to 5.
          if (find_index_by_id(pid) >= 0) {
            continue;
          }
          Star s(g, i, level);
          if ((MBHFeedback >= 2 && MBHFeedback <= 5) && pt == PARTICLE_TYPE_MBH) {
            s.AssignAccretedAngularMomentum();
            enzo::print("MBH particle info (for MBHFeedback=2 to 5, check angular momentum): \n");
            s.PrintInfo();
          }
          StarRecordPOD rec = make_record_from_star(s, lgi, &overflow_samples_, &indiv_sidecars_);
          const int idx = static_cast<int>(records_.size());
          records_.push_back(rec);
          id_to_idx_[rec.id] = idx;
          ++added;
        }
        if (added > 0) {
          g->SetNumberOfStars(g->ReturnNumberOfStars() + added);
        }
        if (!has_unborn) {
          g->ClearNewStarScanDirty();
        }
        g->ClearStarParticlesDirty();
        return SUCCESS;
      }
    }
  }

  // Step 3: Fallback full-host grid scan when non-store-backed or > 4096 candidates.
  g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);

  int lgi = find_local_grid_index(g);
  if (lgi < 0) {
    lgi = static_cast<int>(local_grids_.size());
    local_grids_.push_back(g);
    grid_to_local_idx_[g] = lgi;
    num_local_grids_ = static_cast<int>(local_grids_.size());
  }

  // Step 4: Scan host particle arrays, normalize BH lifetime, and enroll unique active stars.
  int added = 0;
  bool has_unborn = false;

  for (int i = 0; i < np; ++i) {
    const int pt = g->GetParticleTypeAt(i);
    if (pt == kDeletedParticleType) {
      continue;
    }
    if (is_unborn_star_type(pt)) {
      has_unborn = true;
    }
    const Coord bt = static_cast<Coord>(g->GetParticleAttributeAt(0, i));
    Real attr_life = g->GetParticleAttributeAt(1, i);
    const PINT pid = g->GetParticleNumberAt(i);
    const bool snia_wd = (pt == PARTICLE_TYPE_INDIVIDUAL_STAR_WD) &&
                         RankStarChemicalTable::instance().is_snia_destined_wd(pid);
    const bool active_pop3_binary = (pt == PARTICLE_TYPE_SINGLE_STAR) &&
                                    RankStarChemicalTable::instance().has_active_binary_stage(pid);
    if (!enzo::star::IsRestartActiveStarCandidate(pt, now, bt, attr_life, rad_fb, mag_sn, snia_wd,
                                                  active_pop3_binary)) {
      continue;
    }
    if (pt == PARTICLE_TYPE_BLACK_HOLE && attr_life < static_cast<Real>(1.0)) {
      attr_life = static_cast<Real>(huge_number);
      g->SetParticleAttributeAt(1, i, attr_life);
    }
    // Deduplicate against already-enrolled records; construct Star and copy POD state.
    if (find_index_by_id(pid) >= 0) {
      continue;
    }
    Star s(g, i, level);
    if ((MBHFeedback >= 2 && MBHFeedback <= 5) && pt == PARTICLE_TYPE_MBH) {
      s.AssignAccretedAngularMomentum();
      enzo::print("MBH particle info (for MBHFeedback=2 to 5, check angular momentum): \n");
      s.PrintInfo();
    }
    StarRecordPOD rec = make_record_from_star(s, lgi, &overflow_samples_, &indiv_sidecars_);
    const int idx = static_cast<int>(records_.size());
    records_.push_back(rec);
    id_to_idx_[rec.id] = idx;
    ++added;
  }
  if (added > 0) {
    g->SetNumberOfStars(g->ReturnNumberOfStars() + added);
  }
  if (!has_unborn) {
    g->ClearNewStarScanDirty();
  } else if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    level_has_unborn_scan_pending_[level] = true;
  }
  g->ClearStarParticlesDirty();
  return SUCCESS;
}

// Clears all rank-local star state, marks initial_discovery_done_, enrolls restart-active
// stars across all locally owned grids on levels [0, MAX_DEPTH_OF_HIERARCHY - 2], and rebuilds
// the CSR partition and per-grid NumberOfStars counts. Rank-local and host-only (no MPI).
int RankStarTable::rebuild_from_restart(LevelHierarchyEntry *LevelArray[]) {
  initial_discovery_done_ = true;
  global_summary_dirty_ = true;
  records_.clear();
  overflow_samples_.clear();
  indiv_sidecars_.clear();
  id_to_idx_.clear();
  collect_local_grids(LevelArray);
  for (grid *g : local_grids_) {
    if (g != nullptr) {
      g->SetNumberOfStars(0);
    }
  }
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY - 1; ++l) {
    for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
      if (cur->GridData != nullptr && cur->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        if (enroll_grid_restart_stars(cur->GridData, l) == FAIL) {
          return FAIL;
        }
      }
    }
  }
  rebuild_csr_partition(LevelArray);
  return SUCCESS;
}

// Enrolls newly formed or newly active stars on a single locally owned grid g at level.
//
// Evaluates enzo::star::IsRuntimeNewStarCandidate at g->ReturnTime() (code units), including
// Pop III binary stars tracked in RankStarChemicalTable when PopIIINSMParams is enabled.
// Unborn negative-type SINGLE_STAR particles (outside binary/IMF/ProblemType 252 modes) and
// SIMPLE_SOURCE particles receive PopIIIStarMass as their assigned final mass.
//
// Algorithm:
//   Step 1: On store-backed slices, scan host-authoritative type/id arrays (parallel OpenMP
//           pre-check when inner_threads() > 1 and np >= 16384) to skip non-candidate grids.
//   Step 2: Re-anchor already-enrolled IDs to (level, lgi, grid_id) and use point reads for
//           <= 256 candidates so PARTICLE_TYPE_STAR checks avoid full-slab D2H copies.
//   Step 3: If any unenrolled candidate remains (or non-store-backed), call RequireOnHost
//           read-only and run an OpenMP reduction pre-check when np >= 8192.
//   Step 4: Re-anchor existing IDs or construct StarRecordPOD entries with optional sidecars
//           and overflow samples, then increment g->NumberOfStars.
//
// Rank-local and host-only (no MPI). Caller must rebuild CSR offsets when records are added.
int RankStarTable::enroll_grid_new_stars(grid *g, int level, bool *out_has_unassigned_ids) {
  if (out_has_unassigned_ids != nullptr) {
    *out_has_unassigned_ids = false;
  }
  if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }
  const int np = g->ReturnNumberOfParticles();
  if (np <= 0) {
    return SUCCESS;
  }

  const bool rad_fb = (StarParticleRadiativeFeedback == TRUE);
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);
  const bool scan_pop3_binaries = (enzo::star::GlobalPopIIINSMParams().enabled != 0) &&
                                  !RankStarChemicalTable::instance().empty();
  const Coord now = g->ReturnTime();

  auto is_candidate_type = [rad_fb, scan_pop3_binaries](int pt) noexcept -> bool {
    return enzo::star::IsNewStarCandidateType(pt, rad_fb, scan_pop3_binaries);
  };

  // Step 1: Fast host-metadata check for store-backed slices. RankParticleStore always keeps
  // h_type_ and h_id_ authoritative on host, so grids with zero unenrolled candidates never
  // need to D2H-copy millions of dark-matter particles just to verify membership.
  auto &store = RankParticleStore::instance();
  if (g->IsStoreBackedParticleSlice() && store.is_initialized()) {
    const auto hv = store.host_view();
    const int slice_b = g->GetParticleSliceBegin();
    if (hv.type != nullptr && hv.id != nullptr && slice_b >= 0 &&
        slice_b + np <= store.num_particles()) {
      const int *type_p = hv.type + slice_b;
      const PINT *id_p = hv.id + slice_b;
      std::vector<int> cand_local_idx;
      [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
      if (inner_nt > 1 && np >= 16384) {
        int any_type_cand = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(| : any_type_cand) schedule(static)
#endif
        for (int pi = 0; pi < np; ++pi) {
          if (is_candidate_type(type_p[pi])) {
            any_type_cand = 1;
          }
        }
        if (any_type_cand == 0) {
          return SUCCESS;
        }
      }
      for (int pi = 0; pi < np; ++pi) {
        if (is_candidate_type(type_p[pi])) {
          cand_local_idx.push_back(pi);
        }
      }
      if (cand_local_idx.empty()) {
        return SUCCESS;
      }
      // Step 2: Re-anchor enrolled candidates and point-read sparse PARTICLE_TYPE_STAR slots
      // so already-expired or inactive stars do not trigger a full-slab D2H transfer.
      int lgi = find_local_grid_index(g);
      bool any_unenrolled = false;
      const bool use_point_reads = (cand_local_idx.size() <= 256u);
      std::vector<int> star_point_slots;
      for (int pi : cand_local_idx) {
        const int pt = type_p[pi];
        const PINT pid = id_p[pi];
        if (pid == INT_UNDEFINED) {
          if (out_has_unassigned_ids != nullptr) {
            *out_has_unassigned_ids = true;
          }
          continue;
        }
        const int existing = find_index_by_id(pid);
        if (existing >= 0) {
          if (lgi < 0) {
            lgi = static_cast<int>(local_grids_.size());
            local_grids_.push_back(g);
            grid_to_local_idx_[g] = lgi;
            num_local_grids_ = static_cast<int>(local_grids_.size());
          }
          records_[static_cast<std::size_t>(existing)].level = level;
          records_[static_cast<std::size_t>(existing)].local_grid_idx = lgi;
          records_[static_cast<std::size_t>(existing)].grid_id = g->GetGridID();
        } else if (pt == PARTICLE_TYPE_SINGLE_STAR) {
          if (RankStarChemicalTable::instance().has_active_binary_stage(pid)) {
            any_unenrolled = true;
          }
          // Defer PARTICLE_TYPE_STAR attribute checks into one batched GPU gather + D2H.
        } else if (use_point_reads && pt == PARTICLE_TYPE_STAR) {
          star_point_slots.push_back(slice_b + pi);
        } else {
          any_unenrolled = true;
        }
      }
      if (!any_unenrolled && !star_point_slots.empty()) {
        const int nps = static_cast<int>(star_point_slots.size());
        std::vector<RankParticleStore::SpecialStarStatePOD> st_batch(static_cast<std::size_t>(nps));
        store.read_special_star_states_batch(star_point_slots.data(), nps, st_batch.data());
        for (int bi = 0; bi < nps; ++bi) {
          const auto &st = st_batch[static_cast<std::size_t>(bi)];
          if (st.valid) {
            const Coord bt = (st.num_attrs >= 1) ? static_cast<Coord>(st.attr[0]) : Coord(0);
            const Real lt = (st.num_attrs >= 2) ? st.attr[1] : Real(0);
            if (enzo::star::IsRuntimeNewStarCandidate(PARTICLE_TYPE_STAR, now, bt, lt, rad_fb,
                                                      mag_sn)) {
              any_unenrolled = true;
              break;
            }
          } else {
            any_unenrolled = true;
            break;
          }
        }
      }
      if (!any_unenrolled) {
        return SUCCESS;
      }
    }
  }

  // Step 3: Fall back to read-only host particle arrays with parallel reduction pre-check.
  g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);

  int lgi = find_local_grid_index(g);
  if (lgi < 0) {
    lgi = static_cast<int>(local_grids_.size());
    local_grids_.push_back(g);
    grid_to_local_idx_[g] = lgi;
    num_local_grids_ = static_cast<int>(local_grids_.size());
  }

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  if (inner_nt > 1 && np >= 8192) {
    int has_cand = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(| : has_cand) schedule(static)
#endif
    for (int pi = 0; pi < np; ++pi) {
      const int pt = g->GetParticleTypeAt(pi);
      if (pt != kDeletedParticleType) {
        const Coord bt = static_cast<Coord>(g->GetParticleAttributeAt(0, pi));
        const Real lt = g->GetParticleAttributeAt(1, pi);
        const bool active_pop3_bin =
            scan_pop3_binaries && (pt == PARTICLE_TYPE_SINGLE_STAR) &&
            RankStarChemicalTable::instance().has_active_binary_stage(g->GetParticleNumberAt(pi));
        if (enzo::star::IsRuntimeNewStarCandidate(pt, now, bt, lt, rad_fb, mag_sn,
                                                  active_pop3_bin)) {
          has_cand = 1;
        }
      }
    }
    if (!has_cand) {
      return SUCCESS;
    }
  }

  // Step 4: Enroll each active unenrolled candidate and re-anchor existing records in place.
  int added = 0;
  for (int i = 0; i < np; ++i) {
    const int pt = g->GetParticleTypeAt(i);
    if (pt == kDeletedParticleType) {
      continue;
    }
    const Coord bt = static_cast<Coord>(g->GetParticleAttributeAt(0, i));
    const Real lt = g->GetParticleAttributeAt(1, i);
    const PINT pid = g->GetParticleNumberAt(i);
    if (pid == INT_UNDEFINED) {
      if (out_has_unassigned_ids != nullptr) {
        *out_has_unassigned_ids = true;
      }
      continue;
    }
    const bool active_pop3_bin = scan_pop3_binaries && (pt == PARTICLE_TYPE_SINGLE_STAR) &&
                                 RankStarChemicalTable::instance().has_active_binary_stage(pid);
    if (!enzo::star::IsRuntimeNewStarCandidate(pt, now, bt, lt, rad_fb, mag_sn, active_pop3_bin)) {
      continue;
    }
    const int existing = find_index_by_id(pid);
    if (existing >= 0) {
      records_[static_cast<std::size_t>(existing)].level = level;
      records_[static_cast<std::size_t>(existing)].local_grid_idx = lgi;
      records_[static_cast<std::size_t>(existing)].grid_id = g->GetGridID();
      continue;
    }
    // Assign PopIIIStarMass for unborn single stars (outside binary/IMF/ProblemType 252) and
    // simple sources before serializing Star state into StarRecordPOD.
    Star s(g, i, level);
    if (pt == -PARTICLE_TYPE_SINGLE_STAR && !s.HasBinaryState() &&
        PopIIIInitialMassFunction == FALSE && ProblemType != 252) {
      s.AssignFinalMass(PopIIIStarMass);
    } else if (pt == -PARTICLE_TYPE_SIMPLE_SOURCE) {
      s.AssignFinalMass(PopIIIStarMass);
    }
    StarRecordPOD rec = make_record_from_star(s, lgi, &overflow_samples_, &indiv_sidecars_);
    const int idx = static_cast<int>(records_.size());
    records_.push_back(rec);
    id_to_idx_[rec.id] = idx;
    ++added;
  }
  if (added > 0) {
    g->SetNumberOfStars(g->ReturnNumberOfStars() + added);
  }
  return SUCCESS;
}

// Refreshes position, velocity, level, grid_id, and (for positive-type stars) birth_time,
// lifetime, and metallicity for existing records on locally owned grid g at level. Converts
// PARTICLE_TYPE_STAR code mass to M_sun via compute_grid_mass_conversion_msun(g) and scales
// ParticleAttribute[1] by ActiveStarLifetimeFactor (12 * t_dyn without magnetic SN feedback).
// Uses O(1) RankParticleStore special-slot reads when store-backed, otherwise scans g on host
// while preserving each record's indiv_sidecar_idx slot. Rank-local, host-only.
int RankStarTable::sync_grid_existing_stars(grid *g, int level) {
  if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }
  const int lgi = find_local_grid_index(g);
  if (lgi < 0 || records_.empty()) {
    return SUCCESS;
  }
  auto &store = RankParticleStore::instance();
  const bool store_backed = g->IsStoreBackedParticleSlice() && store.is_initialized();
  const double mass_conv = compute_grid_mass_conversion_msun(g);
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);

  if (store_backed) {
    // Store-backed path: batch-gather all special slots on grid g in 1 coalesced D2H call.
    std::vector<std::size_t> batch_ridx;
    std::vector<int> batch_slots;
    for (std::size_t ri = 0; ri < records_.size(); ++ri) {
      StarRecordPOD &rec = records_[ri];
      if (rec.local_grid_idx != lgi || rec.type == 0 || rec.type == kDeletedParticleType) {
        continue;
      }
      rec.level = level;
      rec.grid_id = g->GetGridID();
      const int slot = store.find_special_slot(rec.id);
      if (slot >= 0) {
        batch_ridx.push_back(ri);
        batch_slots.push_back(slot);
      }
    }
    if (!batch_slots.empty()) {
      const int nb = static_cast<int>(batch_slots.size());
      std::vector<RankParticleStore::SpecialStarStatePOD> st_batch(static_cast<std::size_t>(nb));
      store.read_special_star_states_batch(batch_slots.data(), nb, st_batch.data());
      for (int bi = 0; bi < nb; ++bi) {
        const auto &st = st_batch[static_cast<std::size_t>(bi)];
        if (!st.valid) {
          continue;
        }
        StarRecordPOD &rec = records_[batch_ridx[static_cast<std::size_t>(bi)]];
        for (int d = 0; d < 3; ++d) {
          rec.pos[d] = st.pos[d];
          rec.vel[d] = st.vel[d];
        }
        if (rec.type > 0 && st.num_attrs >= 3) {
          rec.birth_time = static_cast<Coord>(st.attr[0]);
          rec.lifetime = enzo::star::ActiveStarLifetimeFactor(rec.type, mag_sn) * st.attr[1];
          rec.metallicity = st.attr[2];
        }
        if (rec.type == PARTICLE_TYPE_STAR) {
          rec.mass_msun = static_cast<Real>(static_cast<double>(st.mass) * mass_conv);
        }
      }
    }
    return SUCCESS;
  }

  for (StarRecordPOD &rec : records_) {
    if (rec.local_grid_idx != lgi || rec.type == 0 || rec.type == kDeletedParticleType) {
      continue;
    }
    rec.level = level;
    rec.grid_id = g->GetGridID();
    if (g->ReturnNumberOfParticles() > 0) {
      g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      const int np = g->ReturnNumberOfParticles();
      for (int i = 0; i < np; ++i) {
        if (g->GetParticleNumberAt(i) == rec.id) {
          Star s;
          populate_star_from_record_pod(
              rec, overflow_samples_.empty() ? nullptr : overflow_samples_.data(), g, s,
              indiv_sidecars_.empty() ? nullptr : indiv_sidecars_.data());
          s.CopyFromParticle(g, i, level);
          const int prev_sidx = rec.indiv_sidecar_idx;
          StarRecordPOD upd = make_record_from_star(s, lgi, &overflow_samples_, nullptr);
          if (s.NeedsStarSidecar()) {
            const IndividualStarSidecarPOD sc = BuildSidecarFromStar(s, upd.id);
            if (prev_sidx >= 0 && prev_sidx < static_cast<int>(indiv_sidecars_.size())) {
              indiv_sidecars_[static_cast<std::size_t>(prev_sidx)] = sc;
              upd.indiv_sidecar_idx = prev_sidx;
            } else {
              upd.indiv_sidecar_idx = static_cast<int>(indiv_sidecars_.size());
              indiv_sidecars_.push_back(sc);
            }
          }
          rec = upd;
          break;
        }
      }
    }
  }
  return SUCCESS;
}

// Synchronizes existing rank-local star records with RankParticleStore and enrolls newly
// created star candidates on dirty local grids at or above min_level.
//
// Avoids full-slab D2H copies and unnecessary grid scans by gating kinematic refreshes on
// RankParticleStore::level_kinematics_epoch(l) and scanning only grids flagged
// NewStarScanDirty (optionally pre-filtered on GPU via ScanNewStarParticleCandidatesDevice).
//
// Algorithm:
//   Step 1: On first call with empty records_, run rebuild_from_restart; refresh local_grids_
//           and batch point-read living records whose level epoch or star-dirty flag changed.
//           For PARTICLE_TYPE_STAR on dirty grids, convert code mass to M_sun and scale
//           ParticleAttribute[1] by ActiveStarLifetimeFactor (12 * t_dyn unless magnetic SN).
//   Step 2: Collect NewStarScanDirty non-empty local grids using store CSR level bounds (or
//           LevelArray linked lists when store layout is unavailable).
//   Step 3: Pre-filter dirty grids on device when offload is active, enroll candidate grids,
//           clear NewStarScanDirty, and rebuild CSR offsets only if record count changed.
//
// Rank-local (no MPI collectives). Returns FAIL only if restart or enrollment fails.
void RankStarTable::prefetch_local_kinematics_async(int min_level) {
  if (!initial_discovery_done_ || records_.empty() || !enzo::target::gpu_active() ||
      enzo::target::unified_memory_compiled()) {
    return;
  }
  auto &store = RankParticleStore::instance();
  if (!store.is_initialized() || store.grid_layout_epoch() != last_grid_layout_epoch_) {
    return;
  }
  const int ml = std::clamp(min_level, 0, MAX_DEPTH_OF_HIERARCHY);
  const std::uint64_t cur_sp_gen = grid::StarParticlesDirtyGen();
  std::uint64_t cur_lvl_epoch[MAX_DEPTH_OF_HIERARCHY] = {};
  bool any_lvl_dirty = false;
  bool lvl_dirty[MAX_DEPTH_OF_HIERARCHY] = {};
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (l < ml) {
      continue;
    }
    cur_lvl_epoch[l] = store.level_kinematics_epoch(l);
    if (cur_lvl_epoch[l] == 0u || cur_lvl_epoch[l] != last_synced_level_epoch_[l] ||
        cur_sp_gen != last_clean_star_dirty_gen_[l]) {
      lvl_dirty[l] = true;
      any_lvl_dirty = true;
    }
  }
  if (!any_lvl_dirty) {
    return;
  }
  static thread_local std::vector<int> batch_slots;
  batch_slots.clear();
  auto scan_range = [&](int beg, int end) {
    for (int ri = beg; ri < end; ++ri) {
      const StarRecordPOD &rec = records_[static_cast<std::size_t>(ri)];
      if (rec.level < ml) {
        continue;
      }
      grid *cg = local_grid(rec.local_grid_idx);
      if (cg == nullptr || rec.type == 0 || rec.type == kDeletedParticleType) {
        continue;
      }
      bool need_sync = true;
      if (rec.level >= 0 && rec.level < MAX_DEPTH_OF_HIERARCHY) {
        need_sync = (cur_lvl_epoch[rec.level] == 0u) ||
                    (cur_lvl_epoch[rec.level] != last_synced_level_epoch_[rec.level]) ||
                    (rec.type == PARTICLE_TYPE_STAR && cg->ReturnStarParticlesDirty());
      }
      if (!need_sync) {
        continue;
      }
      const int slot = store.find_special_slot(rec.id);
      if (slot >= 0) {
        batch_slots.push_back(slot);
      }
    }
  };
  if (csr_partition_valid_) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (l < ml) {
        continue;
      }
      if (lvl_dirty[l] && level_offsets_[l] < level_offsets_[l + 1]) {
        scan_range(level_offsets_[l], level_offsets_[l + 1]);
      }
    }
  } else {
    scan_range(0, static_cast<int>(records_.size()));
  }
  if (!batch_slots.empty()) {
    store.prefetch_special_star_states_async(batch_slots.data(),
                                             static_cast<int>(batch_slots.size()));
  }
}

int RankStarTable::discover_and_sync_local(LevelHierarchyEntry *LevelArray[], int min_level) {
  if (!initial_discovery_done_) {
    initial_discovery_done_ = true;
    if (records_.empty()) {
      if (rebuild_from_restart(LevelArray) == FAIL) {
        return FAIL;
      }
    }
  }
  const std::uint64_t prev_layout_epoch = last_grid_layout_epoch_;
  collect_local_grids(LevelArray);
  const bool layout_changed = (last_grid_layout_epoch_ != prev_layout_epoch);

  const int star_obj_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER) | (1 << MBH_PARTICLE) |
                            (1 << COLORED_POP3_STAR) | (1 << SINK_PARTICLE) |
                            (1 << INDIVIDUAL_STAR);
  const bool can_create_star_objs =
      ((StarParticleCreation & star_obj_mask) != 0 || (StarParticleFeedback & star_obj_mask) != 0 ||
       BigStarFormation > 0 || StarParticleRadiativeFeedback == TRUE ||
       enzo::star::GlobalPopIIINSMParams().enabled != 0);

  if (records_.empty() && !can_create_star_objs) {
    return SUCCESS;
  }

  // Step 1: Refresh existing active living records from RankParticleStore via batched
  // special-slot read, gated by per-level kinematics epochs.
  auto &store = RankParticleStore::instance();
  const bool store_ok = store.is_initialized();
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);
  if (!records_.empty() && store_ok) {
    const int ml = std::clamp(min_level, 0, MAX_DEPTH_OF_HIERARCHY);
    const std::uint64_t cur_sp_gen = grid::StarParticlesDirtyGen();
    bool synced_lvl[MAX_DEPTH_OF_HIERARCHY] = {};
    bool lvl_dirty[MAX_DEPTH_OF_HIERARCHY] = {};
    std::uint64_t cur_lvl_epoch[MAX_DEPTH_OF_HIERARCHY] = {};
    bool any_lvl_dirty = layout_changed || !csr_partition_valid_;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (l < ml) {
        continue;
      }
      cur_lvl_epoch[l] = store.level_kinematics_epoch(l);
      if (layout_changed || cur_lvl_epoch[l] == 0u ||
          cur_lvl_epoch[l] != last_synced_level_epoch_[l] ||
          cur_sp_gen != last_clean_star_dirty_gen_[l]) {
        lvl_dirty[l] = true;
        any_lvl_dirty = true;
      }
    }
    if (any_lvl_dirty) {
      static thread_local std::vector<int> batch_rec_idx;
      static thread_local std::vector<int> batch_slots;
      batch_rec_idx.clear();
      batch_slots.clear();
      auto sync_range = [&](int beg, int end) {
        for (int ri = beg; ri < end; ++ri) {
          StarRecordPOD &rec = records_[static_cast<std::size_t>(ri)];
          if (rec.level < ml) {
            continue;
          }
          grid *cg = local_grid(rec.local_grid_idx);
          if (cg == nullptr) {
            continue;
          }
          rec.grid_id = cg->GetGridID();
          if (rec.type != 0 && rec.type != kDeletedParticleType) {
            bool need_sync = true;
            if (rec.level >= 0 && rec.level < MAX_DEPTH_OF_HIERARCHY) {
              need_sync = (cur_lvl_epoch[rec.level] == 0u) ||
                          (cur_lvl_epoch[rec.level] != last_synced_level_epoch_[rec.level]) ||
                          (rec.type == PARTICLE_TYPE_STAR && cg->ReturnStarParticlesDirty());
            }
            if (!need_sync) {
              continue;
            }
            if (rec.level >= 0 && rec.level < MAX_DEPTH_OF_HIERARCHY) {
              synced_lvl[rec.level] = true;
            }
            const int slot = store.find_special_slot(rec.id);
            if (slot >= 0) {
              batch_rec_idx.push_back(ri);
              batch_slots.push_back(slot);
            } else {
              store.read_special_kinematics(rec.id, cg, rec.pos, rec.vel);
            }
          }
        }
      };
      if (csr_partition_valid_) {
        for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          if (l < ml) {
            continue;
          }
          if (lvl_dirty[l] && level_offsets_[l] < level_offsets_[l + 1]) {
            sync_range(level_offsets_[l], level_offsets_[l + 1]);
          }
        }
      } else {
        sync_range(0, static_cast<int>(records_.size()));
      }
      // Execute batched special-slot read; update mass/attributes only for dirty NormalStars.
      if (!batch_slots.empty()) {
        const int nb = static_cast<int>(batch_slots.size());
        std::vector<RankParticleStore::SpecialStarStatePOD> states(static_cast<std::size_t>(nb));
        store.read_special_star_states_batch(batch_slots.data(), nb, states.data());
        bool summary_invalidated = false;
        for (int bi = 0; bi < nb; ++bi) {
          const auto &st = states[static_cast<std::size_t>(bi)];
          if (!st.valid) {
            continue;
          }
          StarRecordPOD &rec =
              records_[static_cast<std::size_t>(batch_rec_idx[static_cast<std::size_t>(bi)])];
          grid *cg = local_grid(rec.local_grid_idx);
          for (int d = 0; d < 3; ++d) {
            rec.pos[d] = st.pos[d];
            rec.vel[d] = st.vel[d];
          }
          if (rec.type == PARTICLE_TYPE_STAR && cg != nullptr && cg->ReturnStarParticlesDirty()) {
            rec.mass_msun = static_cast<Real>(static_cast<double>(st.mass) *
                                              compute_grid_mass_conversion_msun(cg));
            if (st.num_attrs >= 3) {
              rec.birth_time = static_cast<Coord>(st.attr[0]);
              rec.lifetime = enzo::star::ActiveStarLifetimeFactor(rec.type, mag_sn) * st.attr[1];
              rec.metallicity = st.attr[2];
            }
            summary_invalidated = true;
          }
        }
        if (summary_invalidated) {
          invalidate_fast_summary();
        }
      }
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        if (l < ml) {
          continue;
        }
        if (synced_lvl[l] ||
            (csr_partition_valid_ && lvl_dirty[l] && level_offsets_[l] == level_offsets_[l + 1])) {
          last_synced_level_epoch_[l] = cur_lvl_epoch[l];
        }
      }
    }
  }

  // Fast exit when no star-object creation, feedback, radiative transfer, or Pop III NSM
  // model can produce new records; clear transient dirty flags on all local grids.
  if (!can_create_star_objs) {
    for (grid *g : local_grids_) {
      if (g != nullptr) {
        g->ClearStarParticlesDirty();
        g->ClearNewStarScanDirty();
      }
    }
    return SUCCESS;
  }

  // Step 2: Scan only NewStarScanDirty local grids (using batched GPU pre-filter when active).
  // Skip any level in O(1) when neither NewStarScanDirtyGen nor StarParticlesDirtyGen advanced
  // since that level was last scanned and cleared.
  std::vector<grid *> dirty_grids;
  std::vector<int> dirty_levels;

  if (store_ok && num_local_grids_ == static_cast<int>(local_grids_.size())) {
    const std::uint64_t cur_ns_gen = grid::NewStarScanDirtyGen();
    const std::uint64_t cur_mut_gen = grid::NewStarMutationGen();
    const std::uint64_t cur_sp_gen = grid::StarParticlesDirtyGen();
    const int min_l = std::max(0, min_level);
    for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (last_clean_new_star_gen_[l] == cur_ns_gen &&
          last_clean_star_dirty_gen_[l] == cur_sp_gen && !level_has_unborn_scan_pending_[l]) {
        continue;
      }
      const int gbeg = store.level_first_grid(l);
      const int gend = store.level_first_grid(l + 1);
      for (int gi = gbeg; gi < gend; ++gi) {
        grid *g = local_grids_[static_cast<std::size_t>(gi)];
        if (g == nullptr) {
          continue;
        }
        g->ClearStarParticlesDirty();
        if (g->ReturnNewStarScanDirty()) {
          if (g->ReturnNumberOfParticles() <= 0) {
            g->ClearNewStarScanDirty();
          } else {
            dirty_grids.push_back(g);
            dirty_levels.push_back(l);
          }
        }
      }
      last_clean_new_star_gen_[l] = cur_ns_gen;
      last_clean_mutation_gen_[l] = cur_mut_gen;
      last_clean_star_dirty_gen_[l] = cur_sp_gen;
      level_has_unborn_scan_pending_[l] = false;
    }
    // Fallback linked-list traversal when RankParticleStore is uninitialized or unsized.
  } else {
    for (int l = std::max(0, min_level); l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
        grid *g = cur->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->ClearStarParticlesDirty();
        if (g->ReturnNewStarScanDirty()) {
          if (g->ReturnNumberOfParticles() <= 0) {
            g->ClearNewStarScanDirty();
          } else {
            dirty_grids.push_back(g);
            dirty_levels.push_back(l);
          }
        }
      }
    }
  }

  // Step 3: Optionally pre-filter dirty grids on GPU, enroll candidates, and rebuild CSR
  // offsets only when at least one new record was inserted.
  const int ndirty = static_cast<int>(dirty_grids.size());
  if (ndirty > 0) {
    std::vector<std::uint8_t> cand_status(static_cast<std::size_t>(ndirty), 2U);
    if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
      enzo::level::LevelPipeline::ScanNewStarParticleCandidatesDevice(dirty_grids.data(), ndirty,
                                                                      cand_status.data());
    }
    const std::size_t prev_count = records_.size();
    for (int di = 0; di < ndirty; ++di) {
      grid *g = dirty_grids[static_cast<std::size_t>(di)];
      const int dl = dirty_levels[static_cast<std::size_t>(di)];
      bool has_unassigned_ids = false;
      if (cand_status[static_cast<std::size_t>(di)] != 0U) {
        if (enroll_grid_new_stars(g, dl, &has_unassigned_ids) == FAIL) {
          return FAIL;
        }
      }
      if (!has_unassigned_ids) {
        g->ClearNewStarScanDirty();
      } else if (dl >= 0 && dl < MAX_DEPTH_OF_HIERARCHY) {
        level_has_unborn_scan_pending_[dl] = true;
      }
    }
    if (records_.size() != prev_count) {
      rebuild_csr_partition(LevelArray);
    }
  }
  return SUCCESS;
}

// Writes dirty active records (or all records when force_all is true) back to their backing
// particles. Converts mass_msun back to code mass via compute_grid_mass_conversion_msun(cg) and
// divides lifetime by ActiveStarLifetimeFactor so NormalStar ParticleAttribute[1] retains
// t_dyn (not 12 * t_dyn). Uses O(1) RankParticleStore::mirror_update_special on store-backed
// slices, or Star::MirrorToParticle() on standalone grids, and clears dirty_to_particle.
void RankStarTable::mirror_dirty_to_particle_store(bool force_all) {
  if (records_.empty()) {
    return;
  }
  if (!force_all && fast_summary_.valid && !fast_summary_.any_dirty_to_particle) {
    return;
  }
  auto &store = RankParticleStore::instance();
  const bool store_ok = store.is_initialized();
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);
  bool cleared_any = false;

  for (StarRecordPOD &rec : records_) {
    if (!force_all && rec.dirty_to_particle == 0U) {
      continue;
    }
    grid *cg = local_grid(rec.local_grid_idx);
    if (cg == nullptr) {
      continue;
    }
    const double mass_conv = compute_grid_mass_conversion_msun(cg);
    const Real code_mass = static_cast<Real>(static_cast<double>(rec.mass_msun) / mass_conv);
    const Real life_factor = enzo::star::ActiveStarLifetimeFactor(rec.type, mag_sn);
    const Real attr_life =
        (life_factor > static_cast<Real>(0)) ? (rec.lifetime / life_factor) : rec.lifetime;
    const Real attrs[3] = {static_cast<Real>(rec.birth_time), attr_life, rec.metallicity};

    if (store_ok && cg->IsStoreBackedParticleSlice() &&
        store.mirror_update_special(rec.id, cg, rec.pos, rec.vel, code_mass, rec.type, attrs)) {
      rec.dirty_to_particle = 0U;
      cleared_any = true;
      continue;
    }
    // Fallback for standalone non-store unit-test grids.
    Star s;
    populate_star_from_record_pod(
        rec, overflow_samples_.empty() ? nullptr : overflow_samples_.data(), cg, s,
        indiv_sidecars_.empty() ? nullptr : indiv_sidecars_.data());
    s.MirrorToParticle();
    rec.dirty_to_particle = 0U;
    cleared_any = true;
  }
  if (cleared_any) {
    invalidate_fast_summary();
  }
}

// Migrates active StarRecordPOD entries, >2-sample accretion overflow histories, and
// individual-star sidecars across grids and MPI ranks in lockstep with RankParticleStore.
//
// Algorithm:
//   Step 1: Partition records listed in outgoing_special_to_proc by destination rank, serialize
//           associated overflow samples and sidecars (tagging star_id), and compact local rows.
//   Step 2: When do_mpi_exchange is true and NumberOfProcessors > 1, gate each payload channel
//           with a single 3-int MPI_Allreduce(MPI_MAX) and run 1-hop SparseExchangeNBXCollect
//           (deterministic ascending src_rank order); reassemble overflow and sidecar maps.
//   Step 3: If no records remain on this rank, clear CSR offsets, maps, pools, and star counts.
//   Step 4: Re-anchor surviving and received records to RankParticleStore special slots without
//           full-slab D2H copies on device-valid levels, then rebuild CSR offsets.
//
// Collective over MPI_COMM_WORLD when do_mpi_exchange is true and NumberOfProcessors > 1.
void RankStarTable::migrate_with_particles(
    LevelHierarchyEntry *LevelArray[], int min_level,
    const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc,
    [[maybe_unused]] bool do_mpi_exchange, bool host_special_kinematics_synced) {
  // Fast suffix-only update for single-rank / no-MPI fine-level rebuilds (min_level > 0):
  // avoids copying all 30k+ local_grids_ pointers and touching prefix grids [0, prefix_grids)
  // that were untouched by RebuildHierarchy(min_level).
  {
    auto &store = RankParticleStore::instance();
    const int min_l = std::max(0, min_level);
    const bool no_mpi_xfer = !(do_mpi_exchange && NumberOfProcessors > 1);
    if (store.is_initialized() && no_mpi_xfer && outgoing_special_to_proc.empty() && min_l > 0 &&
        min_l < MAX_DEPTH_OF_HIERARCHY && csr_partition_valid_ && !records_.empty()) {
      const int prefix_grids = store.level_first_grid(min_l);
      const int prefix_stars = level_offsets_[min_l];
      const auto &store_grids = store.local_grids();
      if (prefix_grids > 0 && prefix_grids <= static_cast<int>(local_grids_.size()) &&
          prefix_grids <= static_cast<int>(store_grids.size()) &&
          prefix_grids + 1 <= static_cast<int>(grid_offsets_.size()) && prefix_stars >= 0 &&
          prefix_stars <= static_cast<int>(records_.size()) &&
          grid_offsets_[static_cast<std::size_t>(prefix_grids)] == prefix_stars &&
          local_grids_[0] == store_grids[0] &&
          local_grids_[static_cast<std::size_t>(prefix_grids - 1)] ==
              store_grids[static_cast<std::size_t>(prefix_grids - 1)]) {
        const RankParticleSoAView hv = store.host_view();
        bool prefix_ok = true;
        for (int i = 0; i < prefix_stars; ++i) {
          const StarRecordPOD &r = records_[static_cast<std::size_t>(i)];
          const int slot = store.find_special_slot(r.id);
          if (slot < 0 || r.level >= min_l || r.local_grid_idx < 0 ||
              r.local_grid_idx >= prefix_grids || static_cast<int>(hv.level[slot]) != r.level ||
              hv.local_grid_idx[slot] != r.local_grid_idx ||
              local_grids_[static_cast<std::size_t>(r.local_grid_idx)] !=
                  store_grids[static_cast<std::size_t>(r.local_grid_idx)]) {
            prefix_ok = false;
            break;
          }
        }
        if (prefix_ok) {
          // Verify all suffix stars remain in [min_l, MAX_DEPTH) and [prefix_grids, new_ng).
          const int new_ng = static_cast<int>(store_grids.size());
          const int n_suf_stars = static_cast<int>(records_.size()) - prefix_stars;
          bool suffix_ok = true;
          std::vector<int> suf_slots(static_cast<std::size_t>(n_suf_stars), -1);
          for (int k = 0; k < n_suf_stars; ++k) {
            const StarRecordPOD &r = records_[static_cast<std::size_t>(prefix_stars + k)];
            const int slot = store.find_special_slot(r.id);
            if (slot < 0) {
              suffix_ok = false;
              break;
            }
            const int nl = static_cast<int>(hv.level[slot]);
            const int nlgi = hv.local_grid_idx[slot];
            if (nl < min_l || nl >= MAX_DEPTH_OF_HIERARCHY || nlgi < prefix_grids ||
                nlgi >= new_ng) {
              suffix_ok = false;
              break;
            }
            suf_slots[static_cast<std::size_t>(k)] = slot;
          }
          if (suffix_ok) {
            // Update local_grids_ suffix in-place (O(suffix_grids) instead of O(30k)).
            local_grids_.resize(static_cast<std::size_t>(prefix_grids));
            local_grids_.insert(local_grids_.end(), store_grids.begin() + prefix_grids,
                                store_grids.end());
            grid_to_local_idx_.clear();
            num_local_grids_ = new_ng;
            last_grid_layout_epoch_ = store.grid_layout_epoch();
            for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
              last_clean_new_star_gen_[l] = 0u;
              last_clean_star_dirty_gen_[l] = 0u;
            }

            // Re-anchor suffix stars only and batch-fetch device kinematics if needed.
            std::vector<int> batch_k;
            std::vector<int> batch_slots;
            for (int k = 0; k < n_suf_stars; ++k) {
              StarRecordPOD &rec = records_[static_cast<std::size_t>(prefix_stars + k)];
              const int slot = suf_slots[static_cast<std::size_t>(k)];
              rec.level = static_cast<int>(hv.level[slot]);
              rec.local_grid_idx = hv.local_grid_idx[slot];
              grid *cg = local_grids_[static_cast<std::size_t>(rec.local_grid_idx)];
              if (cg != nullptr) {
                rec.grid_id = cg->GetGridID();
              }
              if (host_special_kinematics_synced ||
                  store.level_residency(rec.level) != enzo::target::Residency::kDeviceValid) {
                for (int d = 0; d < hv.rank_ndim && d < 3; ++d) {
                  rec.pos[d] = hv.pos[d][slot];
                  rec.vel[d] = hv.vel[d][slot];
                }
              } else if (cg != nullptr) {
                batch_k.push_back(k);
                batch_slots.push_back(slot);
              }
            }
            if (!batch_slots.empty()) {
              const int nb = static_cast<int>(batch_slots.size());
              std::vector<RankParticleStore::SpecialStarStatePOD> states(
                  static_cast<std::size_t>(nb));
              store.read_special_star_states_batch(batch_slots.data(), nb, states.data());
              for (int bi = 0; bi < nb; ++bi) {
                const auto &st = states[static_cast<std::size_t>(bi)];
                if (!st.valid) {
                  continue;
                }
                StarRecordPOD &rec = records_[static_cast<std::size_t>(prefix_stars + batch_k[bi])];
                for (int d = 0; d < 3; ++d) {
                  rec.pos[d] = st.pos[d];
                  rec.vel[d] = st.vel[d];
                }
              }
            }

            // Sort suffix records and update suffix id_to_idx_, level_offsets_, grid_offsets_.
            if (n_suf_stars > 1) {
              std::sort(records_.begin() + prefix_stars, records_.end(),
                        [](const StarRecordPOD &a, const StarRecordPOD &b) {
                          if (a.level != b.level) {
                            return a.level < b.level;
                          }
                          if (a.local_grid_idx != b.local_grid_idx) {
                            return a.local_grid_idx < b.local_grid_idx;
                          }
                          return a.id < b.id;
                        });
            }
            for (int l = min_l + 1; l <= MAX_DEPTH_OF_HIERARCHY; ++l) {
              level_offsets_[l] = 0;
            }
            grid_offsets_.resize(static_cast<std::size_t>(new_ng + 1));
            std::fill(grid_offsets_.begin() + prefix_grids + 1, grid_offsets_.end(), 0);
            for (int i = prefix_stars; i < static_cast<int>(records_.size()); ++i) {
              const StarRecordPOD &r = records_[static_cast<std::size_t>(i)];
              id_to_idx_[r.id] = i;
              ++level_offsets_[r.level + 1];
              ++grid_offsets_[static_cast<std::size_t>(r.local_grid_idx + 1)];
            }
            for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
              level_offsets_[l + 1] += level_offsets_[l];
            }
            for (int g = prefix_grids; g < new_ng; ++g) {
              const int cnt = grid_offsets_[static_cast<std::size_t>(g + 1)];
              grid_offsets_[static_cast<std::size_t>(g + 1)] =
                  grid_offsets_[static_cast<std::size_t>(g)] + cnt;
              if (local_grids_[static_cast<std::size_t>(g)] != nullptr) {
                local_grids_[static_cast<std::size_t>(g)]->SetNumberOfStars(cnt);
              }
            }
            invalidate_fast_summary();

            // Preserve pending unborn/new-star dirty flags identically to the full path.
            const std::uint64_t cur_mut_gen_pre = grid::NewStarMutationGen();
            bool any_pending_new_star_scan = false;
            for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
              if (level_has_unborn_scan_pending_[l] ||
                  last_clean_mutation_gen_[l] != cur_mut_gen_pre) {
                any_pending_new_star_scan = true;
                break;
              }
            }
            if (initial_discovery_done_) {
              if (!any_pending_new_star_scan) {
                for (int gi = prefix_grids; gi < new_ng; ++gi) {
                  grid *g = local_grids_[static_cast<std::size_t>(gi)];
                  if (g != nullptr) {
                    g->ClearNewStarScanDirty();
                    g->ClearStarParticlesDirty();
                  }
                }
              } else {
                for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
                  level_has_unborn_scan_pending_[l] = true;
                }
              }
            }
            return;
          }
        }
      }
    }
  }

  collect_local_grids(LevelArray);

  std::map<int, std::vector<StarRecordPOD>> peer_sends;
  std::map<int, std::vector<StarAccretionOverflowWirePOD>> peer_overflow_sends;
  std::map<int, std::vector<IndividualStarSidecarPOD>> peer_indiv_sends;

  // Step 1: Extract outgoing stars by destination rank and compact surviving local records.
  if (!records_.empty() && !outgoing_special_to_proc.empty()) {
    std::vector<std::uint8_t> remove_mask(records_.size(), 0U);
    bool any_removed = false;
    for (const auto &kv : outgoing_special_to_proc) {
      const PINT pid = kv.first;
      const int dst_proc = kv.second;
      if (dst_proc == MyProcessorNumber || dst_proc < 0 || dst_proc >= NumberOfProcessors) {
        continue;
      }
      const int idx = find_index_by_id(pid);
      if (idx < 0) {
        continue;
      }
      remove_mask[static_cast<std::size_t>(idx)] = 1U;
      any_removed = true;
      StarRecordPOD wire = records_[static_cast<std::size_t>(idx)];
      if (wire.naccretions > 2 && wire.accr_overflow_offset >= 0 &&
          wire.accr_overflow_offset + wire.naccretions <=
              static_cast<int>(overflow_samples_.size())) {
        auto &ov_vec = peer_overflow_sends[dst_proc];
        for (int s = 0; s < wire.naccretions; ++s) {
          const auto &smp =
              overflow_samples_[static_cast<std::size_t>(wire.accr_overflow_offset + s)];
          ov_vec.push_back(
              StarAccretionOverflowWirePOD{wire.id, s, wire.naccretions, smp.time, smp.rate});
        }
      }
      // Copy individual-star sidecar keyed by star_id and detach local pool offsets on wire.
      if (wire.indiv_sidecar_idx >= 0 &&
          wire.indiv_sidecar_idx < static_cast<int>(indiv_sidecars_.size())) {
        IndividualStarSidecarPOD sc =
            indiv_sidecars_[static_cast<std::size_t>(wire.indiv_sidecar_idx)];
        sc.star_id = wire.id;
        peer_indiv_sends[dst_proc].push_back(sc);
      }
      wire.accr_overflow_offset = -1;
      wire.indiv_sidecar_idx = -1;
      peer_sends[dst_proc].push_back(wire);
    }

    if (any_removed) {
      std::vector<StarRecordPOD> kept;
      kept.reserve(records_.size());
      for (std::size_t i = 0; i < records_.size(); ++i) {
        if (remove_mask[i] == 0U) {
          kept.push_back(records_[i]);
        }
      }
      records_.swap(kept);
    }
  }

  // Check whether any pre-migration level >= min_level still has pending unscanned/unborn
  // star particles (e.g., from restart or mid-step star creation before discovery).
  const int min_l_pre = std::max(0, min_level);
  const std::uint64_t cur_mut_gen_pre = grid::NewStarMutationGen();
  bool any_pending_new_star_scan = false;
  for (int l = min_l_pre; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (level_has_unborn_scan_pending_[l] || last_clean_mutation_gen_[l] != cur_mut_gen_pre) {
      any_pending_new_star_scan = true;
      break;
    }
  }

#ifdef USE_MPI
  // Step 2: Single 4-flag MPI_Allreduce skips NBX exchanges for globally empty channels
  // and propagates pending unscanned/unborn star state across ranks.
  if (do_mpi_exchange && NumberOfProcessors > 1) {
    int loc_flags[4] = {peer_sends.empty() ? 0 : 1, peer_overflow_sends.empty() ? 0 : 1,
                        peer_indiv_sends.empty() ? 0 : 1, any_pending_new_star_scan ? 1 : 0};
    int glb_flags[4] = {loc_flags[0], loc_flags[1], loc_flags[2], loc_flags[3]};
    MPI_Allreduce(loc_flags, glb_flags, 4, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    any_pending_new_star_scan = (glb_flags[3] != 0);

    std::vector<StarRecordPOD> recvd;
    if (glb_flags[0] != 0) {
      enzo::mpi::SparseExchangeNBXCollect<StarRecordPOD>(peer_sends, enzo::mpi::Tag::kShareStarsNbx,
                                                         MPI_COMM_WORLD, recvd);
    }

    std::unordered_map<PINT, std::vector<StarAccretionSamplePOD>> recvd_ov_map;
    if (glb_flags[1] != 0) {
      std::vector<StarAccretionOverflowWirePOD> recvd_ov;
      enzo::mpi::SparseExchangeNBXCollect<StarAccretionOverflowWirePOD>(
          peer_overflow_sends, enzo::mpi::Tag::kStarAccrOverflowNbx, MPI_COMM_WORLD, recvd_ov);
      for (const auto &w : recvd_ov) {
        auto &vec = recvd_ov_map[w.star_id];
        if (static_cast<int>(vec.size()) < w.total_samples) {
          vec.resize(static_cast<std::size_t>(w.total_samples));
        }
        if (w.sample_index >= 0 && w.sample_index < w.total_samples) {
          vec[static_cast<std::size_t>(w.sample_index)] = StarAccretionSamplePOD{w.time, w.rate};
        }
      }
    }

    // Exchange individual-star sidecars when any rank sends one, indexing by star_id.
    std::unordered_map<PINT, IndividualStarSidecarPOD> recvd_indiv_map;
    if (glb_flags[2] != 0) {
      std::vector<IndividualStarSidecarPOD> recvd_indiv;
      enzo::mpi::SparseExchangeNBXCollect<IndividualStarSidecarPOD>(
          peer_indiv_sends, enzo::mpi::Tag::kStarIndivSidecarNbx, MPI_COMM_WORLD, recvd_indiv);
      for (const auto &sc : recvd_indiv) {
        recvd_indiv_map[sc.star_id] = sc;
      }
    }

    // Reattach overflow schedules (falling back to 2 inline samples if incomplete) + sidecars.
    for (StarRecordPOD &r : recvd) {
      if (r.naccretions > 2) {
        const auto it = recvd_ov_map.find(r.id);
        if (it != recvd_ov_map.end() && static_cast<int>(it->second.size()) == r.naccretions) {
          r.accr_overflow_offset = static_cast<int>(overflow_samples_.size());
          overflow_samples_.insert(overflow_samples_.end(), it->second.begin(), it->second.end());
        } else {
          r.naccretions = 2;
          r.accr_overflow_offset = -1;
        }
      }
      const auto sit = recvd_indiv_map.find(r.id);
      if (sit != recvd_indiv_map.end()) {
        r.indiv_sidecar_idx = static_cast<int>(indiv_sidecars_.size());
        indiv_sidecars_.push_back(sit->second);
      } else {
        r.indiv_sidecar_idx = -1;
      }
      records_.push_back(r);
    }
  }
#endif

  // Step 3: Clear CSR metadata and per-grid star counts when this rank retains zero records.
  if (records_.empty()) {
    std::fill_n(level_offsets_, MAX_DEPTH_OF_HIERARCHY + 1, 0);
    grid_offsets_.assign(static_cast<std::size_t>(num_local_grids_ + 1), 0);
    id_to_idx_.clear();
    overflow_samples_.clear();
    indiv_sidecars_.clear();
    for (grid *g : local_grids_) {
      if (g != nullptr) {
        g->SetNumberOfStars(0);
      }
    }
    return;
  }

  // Step 4: Re-anchor every surviving + received StarRecordPOD to its backing slot in
  // RankParticleStore without forcing a full-slab D2H copy when particle channels remain
  // GPU-resident.
  auto &store = RankParticleStore::instance();
  if (store.is_initialized()) {
    std::vector<StarRecordPOD> valid_recs;
    valid_recs.reserve(records_.size());
    std::vector<std::size_t> batch_rec_idx;
    std::vector<int> batch_slots;
    batch_rec_idx.reserve(records_.size());
    batch_slots.reserve(records_.size());
    const RankParticleSoAView hv = store.host_view();
    for (StarRecordPOD &rec : records_) {
      const int slot = store.find_special_slot(rec.id);
      if (slot < 0) {
        continue;
      }
      const int new_lvl = static_cast<int>(hv.level[slot]);
      const int new_lgi = hv.local_grid_idx[slot];
      rec.level = new_lvl;
      rec.local_grid_idx = new_lgi;
      grid *cg = local_grid(new_lgi);
      if (cg != nullptr) {
        rec.grid_id = cg->GetGridID();
      }
      // Refresh host kinematics directly, or queue slot for one batched device gather.
      const std::size_t out_idx = valid_recs.size();
      if (new_lvl >= min_level) {
        if (host_special_kinematics_synced ||
            store.level_residency(new_lvl) != enzo::target::Residency::kDeviceValid) {
          for (int d = 0; d < hv.rank_ndim && d < 3; ++d) {
            rec.pos[d] = hv.pos[d][slot];
            rec.vel[d] = hv.vel[d][slot];
          }
        } else if (cg != nullptr) {
          batch_rec_idx.push_back(out_idx);
          batch_slots.push_back(slot);
        }
      }
      valid_recs.push_back(rec);
    }
    if (!batch_slots.empty()) {
      const int nb = static_cast<int>(batch_slots.size());
      std::vector<RankParticleStore::SpecialStarStatePOD> states(static_cast<std::size_t>(nb));
      store.read_special_star_states_batch(batch_slots.data(), nb, states.data());
      for (int bi = 0; bi < nb; ++bi) {
        const auto &st = states[static_cast<std::size_t>(bi)];
        if (!st.valid) {
          continue;
        }
        StarRecordPOD &rec = valid_recs[batch_rec_idx[static_cast<std::size_t>(bi)]];
        for (int d = 0; d < 3; ++d) {
          rec.pos[d] = st.pos[d];
          rec.vel[d] = st.vel[d];
        }
      }
    }
    records_.swap(valid_recs);
  }

  rebuild_csr_partition(nullptr);

  // Migrated grids at levels >= min_level only hold particles rebinned from already-discovered
  // grids; clear constructor-initialized NewStarScanDirty/StarParticlesDirty flags ONLY when
  // no level >= min_level had unscanned/unborn stars pending before migration.
  if (initial_discovery_done_ && store.is_initialized() &&
      num_local_grids_ == static_cast<int>(local_grids_.size())) {
    const int min_l = std::max(0, min_level);
    if (!any_pending_new_star_scan) {
      for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        const int gbeg = store.level_first_grid(l);
        const int gend = store.level_first_grid(l + 1);
        for (int gi = gbeg; gi < gend; ++gi) {
          grid *g = local_grids_[static_cast<std::size_t>(gi)];
          if (g != nullptr) {
            g->ClearNewStarScanDirty();
            g->ClearStarParticlesDirty();
          }
        }
      }
    } else {
      for (int l = min_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        level_has_unborn_scan_pending_[l] = true;
      }
    }
  }
}

// Applies a batch of star retirements and deletions collectively across MPI_COMM_WORLD while
// preserving global particle counts and non-owner grid metadata.
//
// Each StarRemovalAction selects one of three modes:
//   - Passive demotion (!delete_backing_particle): mirrors final state and sidecar metadata
//     into RankParticleStore/RankStarChemicalTable, drops non-special IDs from the special
//     index, and retires the active record while keeping the gravitating particle.
//   - Legacy zombie parity (StarParticleTrueDeletion == FALSE): disables the backing particle
//     via RemoveParticle(..., disable=true) without compacting or incrementing deleted count.
//   - True physical deletion: writes a DeletedParticleRecordPOD graveyard entry (using
//     pre_death_mass_msun when positive), removes the particle, and retires chemical history.
//
// Algorithm:
//   Step 1: Collective MPI_Allreduce(MPI_MAX) early exit when all ranks have zero removals.
//   Step 2: Apply local actions, track touched grids and [del_star, del_other, del_total],
//           compact records_, and rebuild CSR offsets.
//   Step 3: Flush store deletions and MPI_Allreduce int64_t count deltas into global counters.
//   Step 4: Encode deduplicated GridCountDeltaPOD entries for touched grids sorted by level.
//   Step 5: Sparse MPI_Allgatherv deltas to update non-owner grid np/ns counts and bump
//           enzo::stars::InvalidateStarCache().
//
// Collective over MPI_COMM_WORLD when NumberOfProcessors > 1; returns SUCCESS.
int RankStarTable::apply_removals_collective(const std::vector<StarRemovalAction> &local_removals,
                                             LevelHierarchyEntry *LevelArray[],
                                             TopGridData *MetaData, int min_level) {
  // Step 1: Collective early exit when no rank has removals or demotions to process,
  // while folding local_summary_mutated_ into the same 1-int MPI_BOR reduction so
  // global_summary_dirty_ stays rank-symmetric with zero extra collectives.
  const bool local_sum_mut = consume_local_summary_mutated();
  int local_bits = (!local_removals.empty() ? 1 : 0) | (local_sum_mut ? 2 : 0);
  int global_bits = local_bits;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_bits, &global_bits, 1, MPI_INT, MPI_BOR, MPI_COMM_WORLD);
  }
#endif
  if ((global_bits & 3) != 0) {
    global_summary_dirty_ = true;
  }
  const int global_any = (global_bits & 1);
  if (global_any == 0) {
    return SUCCESS;
  }

  auto &store = RankParticleStore::instance();
  const bool store_ok = store.is_initialized();
  std::int64_t local_counts[3] = {0, 0, 0};  // [del_star, del_other, del_total]
  bool need_flush = false;
  std::vector<std::pair<int, grid *>> touched_grids;

  // Step 2: Execute local demotions/deletions, record touched grids, and compact records_.
  if (!local_removals.empty()) {
    touched_grids.reserve(local_removals.size());
    std::vector<std::uint8_t> drop_mask(records_.size(), 0U);
    for (const StarRemovalAction &act : local_removals) {
      const int idx = find_index_by_id(act.id);
      if (idx < 0) {
        continue;
      }
      drop_mask[static_cast<std::size_t>(idx)] = 1U;
      StarRecordPOD &rec = records_[static_cast<std::size_t>(idx)];
      grid *cg = local_grid(rec.local_grid_idx);
      if (cg != nullptr) {
        touched_grids.emplace_back(rec.level, cg);
      }

      if (!act.delete_backing_particle) {
        // Passive demotion: sync final attributes/type to RankParticleStore and retire record.
        if (rec.indiv_sidecar_idx >= 0 &&
            rec.indiv_sidecar_idx < static_cast<int>(indiv_sidecars_.size())) {
          const auto &sc = indiv_sidecars_[static_cast<std::size_t>(rec.indiv_sidecar_idx)];
          auto &chem_tbl = RankStarChemicalTable::instance();
          chem_tbl.update_lifecycle_state(rec.id, rec.type, sc.snia_channel, sc.pop3_flag);
          if (sc.binary_stage != 0U || sc.secondary_birth_mass_msun > static_cast<Real>(0)) {
            chem_tbl.update_binary_state(
                rec.id, rec.type, sc.birth_mass_msun, rec.birth_time, rec.metallicity,
                sc.binary_stage, sc.secondary_birth_mass_msun, sc.remnant_mass1_msun,
                sc.remnant_mass2_msun, sc.primary_remnant_kind, sc.secondary_remnant_kind,
                sc.origin_individual_star, sc.pop3_flag);
          }
        }
        rec.dirty_to_particle = 1U;
        const double mass_conv = compute_grid_mass_conversion_msun(cg);
        const Real code_mass = static_cast<Real>(static_cast<double>(rec.mass_msun) / mass_conv);
        const bool mag_sn = (UseMagneticSupernovaFeedback != 0);
        const Real lf = enzo::star::ActiveStarLifetimeFactor(rec.type, mag_sn);
        const Real attr_life = (lf > static_cast<Real>(0)) ? (rec.lifetime / lf) : rec.lifetime;
        const Real attrs[3] = {static_cast<Real>(rec.birth_time), attr_life, rec.metallicity};
        if (store_ok && cg != nullptr && cg->IsStoreBackedParticleSlice()) {
          store.mirror_update_special(rec.id, cg, rec.pos, rec.vel, code_mass, rec.type, attrs);
          if (!is_special_indexed_particle_type(rec.type)) {
            store.unregister_special_id(rec.id);
          }
        } else if (cg != nullptr) {
          Star s;
          record_to_star(idx, s);
          s.MirrorToParticle();
        }
        // If PopIII demoted to PARTICLE_TYPE_DARK_MATTER, shift star->other live counter.
        if (is_star_counter_particle_type(act.original_type) &&
            !is_star_counter_particle_type(rec.type)) {
          local_counts[0] += 1;
          local_counts[1] -= 1;
        }
      } else if (StarParticleTrueDeletion == FALSE) {
        // Legacy zombie retention parity mode (StarParticleTrueDeletion == 0):
        // set backing particle to PARTICLE_TYPE_DARK_MATTER with tiny_number mass.
        if (cg != nullptr) {
          cg->RemoveParticle(rec.id, /*disable=*/true);
        }
        if (is_star_counter_particle_type(act.original_type)) {
          local_counts[0] += 1;
          local_counts[1] -= 1;
        }
      } else {
        // True physical deletion + DeletedParticleRecordPOD graveyard logging.
        const double mass_conv = compute_grid_mass_conversion_msun(cg);
        const Real true_msun = (act.pre_death_mass_msun > static_cast<Real>(0))
                                   ? act.pre_death_mass_msun
                                   : rec.mass_msun;
        DeletedParticleRecordPOD ledger{};
        ledger.id = rec.id;
        ledger.merged_into_id = act.merged_into_id;
        for (int d = 0; d < 3; ++d) {
          ledger.pos[d] = rec.pos[d];
          ledger.vel[d] = rec.vel[d];
        }
        ledger.birth_time = rec.birth_time;
        ledger.death_time = (cg != nullptr) ? cg->ReturnTime() : act.death_time;
        ledger.stellar_mass_msun = true_msun;
        ledger.particle_mass = static_cast<Real>(static_cast<double>(true_msun) / mass_conv);
        ledger.lifetime = rec.lifetime;
        ledger.metallicity = rec.metallicity;
        ledger.particle_type = act.original_type;
        ledger.death_level = rec.level;
        ledger.death_cycle = static_cast<std::int32_t>(LevelCycleCount[0]);
        ledger.reason = static_cast<std::uint8_t>(act.reason);

        // Defer store compaction to flush_mutations(); compact standalone grids immediately and
        // retire chemical history once deletion succeeds.
        bool deleted_ok = false;
        if (store_ok && cg != nullptr && cg->IsStoreBackedParticleSlice()) {
          deleted_ok = store.delete_special_particle_by_id(rec.id, ledger,
                                                           /*track_count_delta=*/false);
          need_flush = need_flush || deleted_ok;
        } else if (cg != nullptr) {
          if (cg->RemoveParticle(rec.id, /*disable=*/false) == TRUE) {
            cg->CompactMarkedParticles();
            store.record_deleted_particle(ledger);
            deleted_ok = true;
          }
        }
        if (deleted_ok) {
          RankStarChemicalTable::instance().retire_to_deleted_ledger(rec.id, ledger.death_time);
          if (is_star_counter_particle_type(act.original_type)) {
            local_counts[0] += 1;
          } else {
            local_counts[1] += 1;
          }
          local_counts[2] += 1;
        }
      }
    }

    std::vector<StarRecordPOD> kept;
    kept.reserve(records_.size());
    for (std::size_t i = 0; i < records_.size(); ++i) {
      if (drop_mask[i] == 0U) {
        kept.push_back(records_[i]);
      }
    }
    records_.swap(kept);
    rebuild_csr_partition(LevelArray);
  }

  // Step 3: Flush deferred store deletions and reduce [del_star, del_other, del_total] deltas.
  if (need_flush && store_ok) {
    store.flush_mutations(std::max(0, min_level), LevelArray);
  }

  std::int64_t global_counts[3] = {local_counts[0], local_counts[1], local_counts[2]};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(local_counts, global_counts, 3, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  NumberOfStarParticles -= static_cast<PINT>(global_counts[0]);
  NumberOfOtherParticles -= static_cast<PINT>(global_counts[1]);
  if (global_any != 0) {
    global_summary_dirty_ = true;
  }
  NumberOfDeletedParticles += static_cast<int>(global_counts[2]);
  if (MetaData != nullptr) {
    MetaData->NumberOfParticles = NumberOfStarParticles + NumberOfOtherParticles;
  }

  // Step 4: Keep non-owner grid NumberOfParticles & NumberOfStars metadata synchronized across
  // removals, passive demotions, and StarParticleTrueDeletion == 0 disables using sparse delta
  // allgather over ONLY the modified grids (O(K_modified) bytes instead of O(N_all_grids)).
#ifdef USE_MPI
  if (global_any != 0 && LevelArray != nullptr && NumberOfProcessors > 1) {
    struct GridCountDeltaPOD {
      std::int32_t level;
      std::int32_t grid_pos;
      std::int32_t np;
      std::int32_t ns;
    };

    std::vector<GridCountDeltaPOD> local_deltas;
    if (!touched_grids.empty()) {
      std::sort(touched_grids.begin(), touched_grids.end(),
                [](const std::pair<int, grid *> &a, const std::pair<int, grid *> &b) {
                  if (a.first != b.first) {
                    return a.first < b.first;
                  }
                  return a.second < b.second;
                });
      touched_grids.erase(std::unique(touched_grids.begin(), touched_grids.end()),
                          touched_grids.end());
      local_deltas.reserve(touched_grids.size());

      // Map each touched grid to its linked-list position within its hierarchy level.
      std::size_t tg_i = 0;
      while (tg_i < touched_grids.size()) {
        const int lvl = touched_grids[tg_i].first;
        std::size_t tg_j = tg_i + 1;
        while (tg_j < touched_grids.size() && touched_grids[tg_j].first == lvl) {
          ++tg_j;
        }
        std::unordered_map<const grid *, int> want_g;
        want_g.reserve(tg_j - tg_i);
        for (std::size_t k = tg_i; k < tg_j; ++k) {
          want_g[touched_grids[k].second] = -1;
        }
        int remaining = static_cast<int>(want_g.size());
        if (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY) {
          int pos = 0;
          for (LevelHierarchyEntry *cur = LevelArray[lvl]; cur != nullptr && remaining > 0;
               cur = cur->NextGridThisLevel, ++pos) {
            auto it = want_g.find(cur->GridData);
            if (it != want_g.end() && it->second < 0) {
              it->second = pos;
              --remaining;
            }
          }
        }
        // Emit (level, pos, np, ns), scanning all levels if recorded level drifted from layout.
        for (std::size_t k = tg_i; k < tg_j; ++k) {
          grid *g = touched_grids[k].second;
          const int pos = want_g[g];
          if (pos >= 0) {
            local_deltas.push_back(
                GridCountDeltaPOD{static_cast<std::int32_t>(lvl), static_cast<std::int32_t>(pos),
                                  static_cast<std::int32_t>(g->ReturnNumberOfParticles()),
                                  static_cast<std::int32_t>(g->ReturnNumberOfStars())});
          } else {
            // Fallback search if a grid's recorded level differs from LevelArray placement.
            for (int fl = std::max(0, min_level); fl < MAX_DEPTH_OF_HIERARCHY; ++fl) {
              int fpos = 0;
              bool found = false;
              for (LevelHierarchyEntry *cur = LevelArray[fl]; cur != nullptr;
                   cur = cur->NextGridThisLevel, ++fpos) {
                if (cur->GridData == g) {
                  local_deltas.push_back(GridCountDeltaPOD{
                      static_cast<std::int32_t>(fl), static_cast<std::int32_t>(fpos),
                      static_cast<std::int32_t>(g->ReturnNumberOfParticles()),
                      static_cast<std::int32_t>(g->ReturnNumberOfStars())});
                  found = true;
                  break;
                }
              }
              if (found) {
                break;
              }
            }
          }
        }
        tg_i = tg_j;
      }
    }

    // Step 5: Gather sparse GridCountDeltaPOD entries across all ranks via Allgatherv.
    const int loc_nd = static_cast<int>(local_deltas.size());
    std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_nd, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot_nd = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] = tot_nd;
      tot_nd += counts[static_cast<std::size_t>(r)];
    }
    // Exchange delta payloads and sort by (level, grid_pos) for single-pass list traversal.
    if (tot_nd > 0) {
      std::vector<GridCountDeltaPOD> all_deltas(static_cast<std::size_t>(tot_nd));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<GridCountDeltaPOD>();
      MPI_Allgatherv(loc_nd > 0 ? local_deltas.data() : nullptr, loc_nd, dt, all_deltas.data(),
                     counts.data(), displs.data(), dt, MPI_COMM_WORLD);
      std::sort(all_deltas.begin(), all_deltas.end(),
                [](const GridCountDeltaPOD &a, const GridCountDeltaPOD &b) {
                  if (a.level != b.level) {
                    return a.level < b.level;
                  }
                  return a.grid_pos < b.grid_pos;
                });

      // Walk each modified level once and overwrite metadata only on non-owner grid copies.
      std::size_t di = 0;
      while (di < all_deltas.size()) {
        const int lvl = all_deltas[di].level;
        std::size_t dj = di + 1;
        while (dj < all_deltas.size() && all_deltas[dj].level == lvl) {
          ++dj;
        }
        if (lvl >= std::max(0, min_level) && lvl < MAX_DEPTH_OF_HIERARCHY) {
          LevelHierarchyEntry *cur = LevelArray[lvl];
          int pos = 0;
          for (std::size_t k = di; k < dj && cur != nullptr; ++k) {
            const int target_pos = all_deltas[k].grid_pos;
            while (cur != nullptr && pos < target_pos) {
              cur = cur->NextGridThisLevel;
              ++pos;
            }
            if (cur != nullptr && pos == target_pos && cur->GridData != nullptr &&
                cur->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              cur->GridData->SetNumberOfParticles(all_deltas[k].np);
              cur->GridData->SetNumberOfStars(all_deltas[k].ns);
            }
          }
        }
        di = dj;
      }
    }
  }
#endif

  enzo::stars::InvalidateStarCache();
  return SUCCESS;
}

// Gathers active PARTICLE_TYPE_MBH records from all ranks onto ROOT_PROCESSOR via
// GatherPodRecordsToRoot for MBHParticleIO output (code_time in code units, masses in M_sun,
// angular momentum in code units). Sorts out_root by ascending PINT id on root for determinism.
void RankStarTable::gather_mbh_io_records_root(double code_time,
                                               std::vector<MBHIORecordPOD> &out_root) const {
  std::vector<MBHIORecordPOD> local_mbh;
  for (const StarRecordPOD &r : records_) {
    if (r.type == PARTICLE_TYPE_MBH) {
      MBHIORecordPOD io{};
      io.id = r.id;
      io.time = code_time;
      io.mass_msun = r.mass_msun;
      for (int d = 0; d < 3; ++d) {
        io.angmom[d] = r.accreted_angmom[d];
      }
      io.not_ejected_mass_msun = r.not_ejected_mass_msun;
      local_mbh.push_back(io);
    }
  }

  GatherPodRecordsToRoot(local_mbh, /*known_global_count=*/-1, out_root);

  if (MyProcessorNumber == ROOT_PROCESSOR && out_root.size() > 1) {
    std::sort(out_root.begin(), out_root.end(),
              [](const MBHIORecordPOD &a, const MBHIORecordPOD &b) { return a.id < b.id; });
  }
}

}  // namespace enzo::particles

namespace enzo::stars {

namespace {
std::atomic<std::uint64_t> g_star_cache_epoch{1};
}  // namespace

void InvalidateStarCache() noexcept {
  g_star_cache_epoch.fetch_add(1, std::memory_order_acq_rel);
}

std::uint64_t StarCacheEpoch() noexcept {
  return g_star_cache_epoch.load(std::memory_order_acquire);
}

// Computes global active star count, global MBH count, and minimum active-star lifetime across
// MPI_COMM_WORLD (optionally calling discover_and_sync_local first). Filters min_life to stars
// with mass_msun > 1e-9 M_sun (initialized to 1e20) and updates G_TotalNumberOfStars,
// minStarLifetime, and RankStarTable::global_mbh_count(). Collective when MPI ranks > 1.
int RefreshGlobalStarCountAndMinLifetime(LevelHierarchyEntry *LevelArray[], bool sync_local) {
  auto &table = enzo::particles::RankStarTable::instance();
  if (sync_local) {
    if (table.discover_and_sync_local(LevelArray, 0) == FAIL) {
      return FAIL;
    }
  }

  const auto &recs = table.records();
  const std::int64_t local_count = static_cast<std::int64_t>(recs.size());
  std::int64_t local_mbh_count = 0;
  Real local_min_life = static_cast<Real>(1.0e20);
  for (const auto &r : recs) {
    if (r.type == PARTICLE_TYPE_MBH) {
      ++local_mbh_count;
    }
    if (r.mass_msun > static_cast<Real>(1.0e-9)) {
      local_min_life = enzo::min(local_min_life, r.lifetime);
    }
  }

  std::int64_t global_count = local_count;
  std::int64_t global_mbh_count = local_mbh_count;
  Real global_min_life = local_min_life;
#ifdef USE_MPI
  // Fuse sum(count), sum(mbh_count), and min(min_life) into one commutative MPI_Op reduction;
  // attach a MPI_COMM_SELF keyval destructor to free the cached op/keyval at MPI_Finalize().
  if (NumberOfProcessors > 1) {
    struct StarCountMinLifeTriple {
      std::int64_t count;
      std::int64_t mbh_count;
      double min_life;
    };
    static MPI_Op op_count_min = MPI_OP_NULL;
    static int op_keyval = MPI_KEYVAL_INVALID;
    if (op_count_min == MPI_OP_NULL) {
      MPI_Op_create(
          [](void *invec, void *inoutvec, int *len, MPI_Datatype *) {
            const auto *in = static_cast<const StarCountMinLifeTriple *>(invec);
            auto *io = static_cast<StarCountMinLifeTriple *>(inoutvec);
            for (int i = 0; i < *len; ++i) {
              io[i].count += in[i].count;
              io[i].mbh_count += in[i].mbh_count;
              if (in[i].min_life < io[i].min_life) {
                io[i].min_life = in[i].min_life;
              }
            }
          },
          /*commute=*/1, &op_count_min);
      // Free both the cached MPI_Op and the communicator keyval during MPI_Finalize().
      if (op_keyval == MPI_KEYVAL_INVALID) {
        MPI_Comm_create_keyval(
            MPI_COMM_NULL_COPY_FN,
            [](MPI_Comm, int keyval, void *attr_val, void *extra_state) -> int {
              auto *op = static_cast<MPI_Op *>(attr_val);
              if (op != nullptr && *op != MPI_OP_NULL) {
                MPI_Op_free(op);
                *op = MPI_OP_NULL;
              }
              int kv = keyval;
              MPI_Comm_free_keyval(&kv);
              if (extra_state != nullptr) {
                *static_cast<int *>(extra_state) = MPI_KEYVAL_INVALID;
              }
              return MPI_SUCCESS;
            },
            &op_keyval, &op_keyval);
      }
      MPI_Comm_set_attr(MPI_COMM_SELF, op_keyval, &op_count_min);
    }
    StarCountMinLifeTriple loc_t{local_count, local_mbh_count, static_cast<double>(local_min_life)};
    StarCountMinLifeTriple glb_t = loc_t;
    MPI_Allreduce(&loc_t, &glb_t, 1, enzo::mpi::contiguous_type<StarCountMinLifeTriple>(),
                  op_count_min, MPI_COMM_WORLD);
    global_count = glb_t.count;
    global_mbh_count = glb_t.mbh_count;
    global_min_life = static_cast<Real>(glb_t.min_life);
  }
#endif
  G_TotalNumberOfStars = static_cast<int>(global_count);
  minStarLifetime = global_min_life;
  table.set_global_mbh_count(global_mbh_count);
  table.set_global_summary_dirty(false);
  return SUCCESS;
}

}  // namespace enzo::stars
