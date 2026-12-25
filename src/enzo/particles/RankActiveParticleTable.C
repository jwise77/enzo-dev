/***********************************************************************
/
/  PER-MPI-RANK TYPED ACTIVE PARTICLE TABLE (RankActiveParticleTable)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <unordered_map>
#include <unordered_set>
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
#include "ActiveParticle.h"
#include "StarParticleData.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "mctp/MCTracerBaryonCycle.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "phys_constants.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::particles {

namespace {

struct WireFrameHeaderPOD {
  std::int32_t enabled_type_id;
  std::int32_t dst_index;  // locator grid index, level grid index, or winner_rank metadata
  std::int32_t aux_int;    // e.g. dst_level or component root indicator
  std::int32_t count;
  std::int32_t byte_len;
  std::int32_t pre_rebuild_level;  // -1 when unset, >= 0 during RebuildHierarchy
  PINT aux_id;                     // e.g. winner_id for merge payload routing
};

void append_serialized_ap(int type_id, std::int32_t dst_index, std::int32_t aux_int, PINT aux_id,
                          ActiveParticleType *ap, std::vector<char> &out_buf,
                          std::int32_t pre_rebuild_lvl = -1) {
  if (ap == nullptr || type_id < 0 || type_id >= EnabledActiveParticlesCount ||
      EnabledActiveParticles[type_id] == nullptr) {
    return;
  }
  ActiveParticleType_info *info = EnabledActiveParticles[type_id];
  ActiveParticleList<ActiveParticleType> tmp(1);
  tmp.copy_and_insert(*ap);
  const int payload_bytes = info->ReturnListBufferSize(tmp, 1);
  WireFrameHeaderPOD hdr{};
  hdr.enabled_type_id = static_cast<std::int32_t>(type_id);
  hdr.dst_index = dst_index;
  hdr.aux_int = aux_int;
  hdr.count = 1;
  hdr.byte_len = static_cast<std::int32_t>(payload_bytes);
  hdr.pre_rebuild_level = pre_rebuild_lvl;
  hdr.aux_id = aux_id;

  const std::size_t off = out_buf.size();
  out_buf.resize(off + sizeof(WireFrameHeaderPOD) + static_cast<std::size_t>(payload_bytes));
  std::memcpy(out_buf.data() + off, &hdr, sizeof(WireFrameHeaderPOD));
  if (payload_bytes > 0) {
    info->FillBuffer(tmp, 1, out_buf.data() + off + sizeof(WireFrameHeaderPOD));
  }
}

template <typename FrameFn>
void unpack_ap_wire_stream(const char *data, std::size_t total_bytes, FrameFn &&on_particle) {
  std::size_t pos = 0;
  while (pos < total_bytes) {
    if (total_bytes - pos < sizeof(WireFrameHeaderPOD)) {
      ENZO_FAIL("RankActiveParticleTable: truncated NBX wire frame header.\n");
    }
    WireFrameHeaderPOD hdr{};
    std::memcpy(&hdr, data + pos, sizeof(WireFrameHeaderPOD));
    pos += sizeof(WireFrameHeaderPOD);
    if (hdr.byte_len < 0 || static_cast<std::size_t>(hdr.byte_len) > (total_bytes - pos) ||
        hdr.enabled_type_id < 0 || hdr.enabled_type_id >= EnabledActiveParticlesCount ||
        EnabledActiveParticles[hdr.enabled_type_id] == nullptr || hdr.count <= 0) {
      ENZO_FAIL("RankActiveParticleTable: malformed NBX wire frame payload.\n");
    }
    ActiveParticleList<ActiveParticleType> unpacked;
    EnabledActiveParticles[hdr.enabled_type_id]->UnpackBuffer(const_cast<char *>(data + pos), 0,
                                                              unpacked, hdr.count);
    pos += static_cast<std::size_t>(hdr.byte_len);
    for (int i = 0; i < unpacked.size(); ++i) {
      on_particle(hdr, unpacked[i]);
    }
  }
}

Coord wrap_coord_into_domain(Coord x, int dim) noexcept {
  if (!IsDomainPeriodicAxis(dim)) {
    return x;
  }
  const Coord left = DomainLeftEdge[dim];
  const Coord right = DomainRightEdge[dim];
  const Coord width = right - left;
  if (width <= static_cast<Coord>(0) || (x >= left && x < right)) {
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

inline std::int32_t encode_deleted_ap_particle_type(int enabled_type_id) noexcept {
  return -static_cast<std::int32_t>(1000 + std::max(0, enabled_type_id));
}

double compute_grid_code_mass_to_msun(grid *g) {
  if (g == nullptr) {
    return 1.0;
  }
  Real dens_u = 1, len_u = 1, temp_u = 1, time_u = 1, vel_u = 1;
  if (GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, g->ReturnTime()) == FAIL) {
    return 1.0;
  }
  const int ndim = std::clamp(g->GetGridRank(), 1, 3);
  double vol_cgs = 1.0;
  for (int d = 0; d < ndim; ++d) {
    vol_cgs *= static_cast<double>(len_u) * static_cast<double>(g->GetCellWidthSafe(d));
  }
  for (int d = ndim; d < 3; ++d) {
    vol_cgs *= static_cast<double>(len_u) * static_cast<double>(g->GetCellWidthSafe(0));
  }
  return vol_cgs * static_cast<double>(dens_u) / SolarMass;
}

bool point_in_locator_grid(const LocatorGridPOD &lg, const Coord pos[3], int ndim) noexcept {
  for (int d = 0; d < ndim; ++d) {
    if (pos[d] < lg.left_edge[d] || pos[d] >= lg.right_edge[d]) {
      return false;
    }
  }
  return true;
}

int descend_locator_children(const SubgridClassifyState &state, int loc_idx, const Coord pos[3],
                             int ndim) noexcept {
  int cur = loc_idx;
  while (cur >= 0 && cur < static_cast<int>(state.grids.size())) {
    const LocatorGridPOD &lg = state.grids[static_cast<std::size_t>(cur)];
    if (lg.child_begin >= lg.child_end || lg.level >= state.max_level) {
      break;
    }
    int pi[3] = {0, 0, 0};
    for (int d = 0; d < ndim; ++d) {
      const int raw = static_cast<int>(
          std::floor(static_cast<double>((pos[d] - lg.cell_left0[d]) * lg.inv_cw[d])));
      pi[d] = std::clamp(raw, lg.start_index[d], lg.end_index[d]);
    }
    int next_child = -1;
    for (int c = lg.child_begin; c < lg.child_end; ++c) {
      const LocatorChildBoxPOD &cb = state.child_boxes[static_cast<std::size_t>(c)];
      bool in_box = true;
      for (int d = 0; d < ndim; ++d) {
        if (pi[d] < cb.si[d] || pi[d] > cb.ei[d]) {
          in_box = false;
          break;
        }
      }
      if (in_box) {
        const int cand = cb.child_loc_idx;
        if (cand >= 0 && cand < static_cast<int>(state.grids.size()) &&
            point_in_locator_grid(state.grids[static_cast<std::size_t>(cand)], pos, ndim)) {
          next_child = cand;
          break;
        }
      }
    }
    if (next_child < 0) {
      break;
    }
    cur = next_child;
  }
  return cur;
}

int classify_point_in_locator(const SubgridClassifyState &state, const Coord pos[3],
                              int ndim) noexcept {
  const int ngrids = static_cast<int>(state.grids.size());
  if (ngrids <= 0) {
    return -1;
  }
  const int min_b = state.level_grid_begin[state.min_level];
  const int min_e = state.level_grid_begin[state.min_level + 1];
  int base_idx = -1;
  for (int gi = min_b; gi < min_e; ++gi) {
    if (point_in_locator_grid(state.grids[static_cast<std::size_t>(gi)], pos, ndim)) {
      base_idx = gi;
      break;
    }
  }
  if (base_idx >= 0) {
    return descend_locator_children(state, base_idx, pos, ndim);
  }
  // Fallback: scan finest-to-coarsest within [min_level .. max_level] (e.g. non-covering L>0 patch)
  for (int l = state.max_level; l >= state.min_level; --l) {
    for (int gi = state.level_grid_begin[l]; gi < state.level_grid_begin[l + 1]; ++gi) {
      if (point_in_locator_grid(state.grids[static_cast<std::size_t>(gi)], pos, ndim)) {
        return gi;
      }
    }
  }
  // Boundary clamping tolerance fallback on min_level (e.g. pos == DomainRightEdge to roundoff).
  double best_d2 = 1.0e300;
  int best_gi = (min_b < min_e) ? min_b : 0;
  for (int gi = min_b; gi < min_e; ++gi) {
    const auto &lg = state.grids[static_cast<std::size_t>(gi)];
    double d2 = 0.0;
    for (int d = 0; d < ndim; ++d) {
      double dd = 0.0;
      if (pos[d] < lg.left_edge[d]) {
        dd = static_cast<double>(lg.left_edge[d] - pos[d]);
      } else if (pos[d] > lg.right_edge[d]) {
        dd = static_cast<double>(pos[d] - lg.right_edge[d]);
      }
      d2 += dd * dd;
    }
    if (d2 < best_d2) {
      best_d2 = d2;
      best_gi = gi;
    }
  }
  return descend_locator_children(state, best_gi, pos, ndim);
}

}  // namespace

RankActiveParticleTable &RankActiveParticleTable::instance() noexcept {
  static RankActiveParticleTable inst;
  return inst;
}

void RankActiveParticleTable::clear() noexcept {
  for (StashedParticle &sp : stashed_for_rebin_) {
    delete sp.ptr;
  }
  stashed_for_rebin_.clear();
  num_local_grids_ = 0;
  total_local_count_ = 0;
  local_grids_.clear();
  local_grid_levels_.clear();
  grid_to_local_idx_.clear();
  id_to_loc_.clear();
  for (int t = 0; t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
    entries_[t].clear();
    std::fill_n(level_offsets_[t], MAX_DEPTH_OF_HIERARCHY + 1, 0);
    grid_offsets_[t].clear();
  }
  ++epoch_;
}

int RankActiveParticleTable::sync_from_hierarchy(LevelHierarchyEntry *LevelArray[],
                                                 [[maybe_unused]] int min_level) {
  num_local_grids_ = 0;
  total_local_count_ = 0;
  local_grids_.clear();
  local_grid_levels_.clear();
  grid_to_local_idx_.clear();
  id_to_loc_.clear();

  const int ntypes =
      std::clamp(EnabledActiveParticlesCount, 0, static_cast<int>(MAX_ACTIVE_PARTICLE_TYPES));
  for (int t = 0; t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
    entries_[t].clear();
    std::fill_n(level_offsets_[t], MAX_DEPTH_OF_HIERARCHY + 1, 0);
    grid_offsets_[t].clear();
  }
  if (LevelArray == nullptr || ntypes <= 0) {
    return SUCCESS;
  }

  int level_first_grid[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    level_first_grid[l] = static_cast<int>(local_grids_.size());
    int gid = 0;
    for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr;
         cur = cur->NextGridThisLevel, ++gid) {
      grid *g = cur->GridData;
      if (g == nullptr) {
        continue;
      }
      if (g->GetGridID() < 0) {
        g->SetGridID(gid);
      }
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        const int lgi = static_cast<int>(local_grids_.size());
        local_grids_.push_back(g);
        local_grid_levels_.push_back(l);
        grid_to_local_idx_[g] = lgi;
      }
    }
  }
  num_local_grids_ = static_cast<int>(local_grids_.size());
  level_first_grid[MAX_DEPTH_OF_HIERARCHY] = num_local_grids_;

  for (int t = 0; t < ntypes; ++t) {
    grid_offsets_[t].assign(static_cast<std::size_t>(num_local_grids_ + 1), 0);
  }

  for (int lgi = 0; lgi < num_local_grids_; ++lgi) {
    grid *g = local_grids_[static_cast<std::size_t>(lgi)];
    const int lvl = local_grid_levels_[static_cast<std::size_t>(lgi)];
    g->CorrectActiveParticleCounts();
    auto &ap_list = g->ReturnActiveParticles();
    const int nap = ap_list.size();
    int per_type_cnt[MAX_ACTIVE_PARTICLE_TYPES] = {};

    for (int t = 0; t < ntypes; ++t) {
      grid_offsets_[t][static_cast<std::size_t>(lgi)] = static_cast<int>(entries_[t].size());
    }
    for (int i = 0; i < nap; ++i) {
      ActiveParticleType *ap = ap_list[i];
      if (ap == nullptr) {
        continue;
      }
      ap->AssignCurrentGrid(g);
      ap->SetLevel(lvl);
      ap->SetGridID(g->GetGridID());
      const int tid = ap->GetEnabledParticleID();
      if (tid >= 0 && tid < ntypes) {
        const int idx_in_type = static_cast<int>(entries_[tid].size());
        entries_[tid].push_back(ap);
        ++per_type_cnt[tid];
        ++total_local_count_;
        const PINT pid = ap->ReturnID();
        if (pid >= 0 && pid != INT_UNDEFINED) {
          id_to_loc_[pid] = EntryLoc{tid, idx_in_type, lgi};
        }
      }
    }
    for (int t = 0; t < ntypes; ++t) {
      g->SetActiveParticleTypeCounts(t, per_type_cnt[t]);
      grid_offsets_[t][static_cast<std::size_t>(lgi + 1)] = static_cast<int>(entries_[t].size());
    }
    for (int t = ntypes; t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
      g->SetActiveParticleTypeCounts(t, 0);
    }
  }

  for (int t = 0; t < ntypes; ++t) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      const int fg = level_first_grid[l];
      level_offsets_[t][l] =
          (fg >= 0 && fg <= num_local_grids_) ? grid_offsets_[t][static_cast<std::size_t>(fg)] : 0;
    }
    level_offsets_[t][MAX_DEPTH_OF_HIERARCHY] = static_cast<int>(entries_[t].size());
  }

  return SUCCESS;
}

ActiveParticleType *RankActiveParticleTable::find_by_id(PINT id, int *out_type_id,
                                                        int *out_local_grid_idx) const noexcept {
  const auto it = id_to_loc_.find(id);
  if (it == id_to_loc_.end()) {
    return nullptr;
  }
  const EntryLoc &loc = it->second;
  if (loc.type_id < 0 || loc.type_id >= MAX_ACTIVE_PARTICLE_TYPES || loc.index_in_type < 0 ||
      loc.index_in_type >= static_cast<int>(entries_[loc.type_id].size())) {
    return nullptr;
  }
  if (out_type_id != nullptr) {
    *out_type_id = loc.type_id;
  }
  if (out_local_grid_idx != nullptr) {
    *out_local_grid_idx = loc.local_grid_idx;
  }
  return entries_[loc.type_id][static_cast<std::size_t>(loc.index_in_type)];
}

int RankActiveParticleTable::global_count(LevelHierarchyEntry *LevelArray[], int enabled_type_id) {
  if (EnabledActiveParticlesCount <= 0) {
    return 0;
  }
  sync_from_hierarchy(LevelArray);
  const std::int64_t loc = (enabled_type_id >= 0)
                               ? static_cast<std::int64_t>(num_local(enabled_type_id))
                               : static_cast<std::int64_t>(num_local_total());
  std::int64_t glb = loc;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc, &glb, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  return static_cast<int>(glb);
}

void RankActiveParticleTable::snapshot_pre_rebuild_levels(LevelHierarchyEntry *LevelArray[],
                                                          int min_level) {
  pre_rebuild_ap_levels_.clear();
  if (EnabledActiveParticlesCount <= 0 || LevelArray == nullptr) {
    return;
  }
  for (const StashedParticle &sp : stashed_for_rebin_) {
    if (sp.ptr != nullptr) {
      pre_rebuild_ap_levels_[sp.ptr->ReturnID()] = sp.old_level;
    }
  }
  for (int l = std::max(0, min_level); l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
      grid *g = cur->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      auto &ap_list = g->ReturnActiveParticles();
      const int nap = ap_list.size();
      for (int i = 0; i < nap; ++i) {
        if (ap_list[i] != nullptr) {
          pre_rebuild_ap_levels_[ap_list[i]->ReturnID()] = l;
        }
      }
    }
  }
}

void RankActiveParticleTable::stash_levels_for_rebuild(LevelHierarchyEntry *LevelArray[],
                                                       int collapse_level) {
  if (EnabledActiveParticlesCount <= 0 || LevelArray == nullptr) {
    return;
  }
  const int l0 = std::max(0, collapse_level);
  for (int l = l0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
      grid *g = cur->GridData;
      if (g == nullptr) {
        continue;
      }
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        auto &ap_list = g->ReturnActiveParticles();
        const int nap = ap_list.size();
        for (int i = 0; i < nap; ++i) {
          if (ap_list[i] != nullptr) {
            StashedParticle sp{};
            sp.ptr = ap_list[i]->clone();
            sp.old_level = l;
            stashed_for_rebin_.push_back(sp);
          }
        }
        g->DeleteActiveParticles();
      } else {
        g->SetNumberOfActiveParticles(0);
      }
    }
  }
  ++epoch_;
}

int RankActiveParticleTable::rebin_and_migrate(LevelHierarchyEntry *LevelArray[],
                                               const SubgridClassifyState &state,
                                               bool keep_local_on_static, bool do_mpi_exchange) {
  if (EnabledActiveParticlesCount <= 0 || LevelArray == nullptr) {
    return SUCCESS;
  }

  // Gather all local active particles from stashed_for_rebin_ plus live grids on levels >= min_level.
  std::vector<StashedParticle> pool;
  pool.swap(stashed_for_rebin_);

  for (int l = std::max(0, state.min_level); l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
      grid *g = cur->GridData;
      if (g == nullptr) {
        continue;
      }
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        auto &ap_list = g->ReturnActiveParticles();
        const int nap = ap_list.size();
        for (int i = 0; i < nap; ++i) {
          if (ap_list[i] != nullptr) {
            StashedParticle sp{};
            sp.ptr = ap_list[i]->clone();
            sp.old_level = l;
            pool.push_back(sp);
          }
        }
        g->DeleteActiveParticles();
      } else if (!keep_local_on_static) {
        g->SetNumberOfActiveParticles(0);
      }
    }
  }

  // Retain stashed particles whose old_level < state.min_level untouched in stashed_for_rebin_.
  std::vector<StashedParticle> active_pool;
  active_pool.reserve(pool.size());
  for (StashedParticle &sp : pool) {
    if (sp.old_level < state.min_level) {
      stashed_for_rebin_.push_back(sp);
    } else {
      active_pool.push_back(sp);
    }
  }

  int ndim = 3;
  if (LevelArray[0] != nullptr && LevelArray[0]->GridData != nullptr) {
    ndim = std::clamp(LevelArray[0]->GridData->GetGridRank(), 1, 3);
  }

  std::map<int, std::vector<char>> peer_sends;
  for (StashedParticle &sp : active_pool) {
    ActiveParticleType *ap = sp.ptr;
    if (ap == nullptr) {
      continue;
    }
    FLOAT *raw_pos = ap->ReturnPosition();
    Coord wpos[3] = {raw_pos[0], raw_pos[1], raw_pos[2]};
    for (int d = 0; d < ndim; ++d) {
      wpos[d] = wrap_coord_into_domain(raw_pos[d], d);
    }
    ap->SetPosition(wpos);

    const int dst_loc_idx = classify_point_in_locator(state, wpos, ndim);
    if (dst_loc_idx < 0 || dst_loc_idx >= static_cast<int>(state.grids.size())) {
      delete ap;
      continue;
    }

    const LocatorGridPOD &dst_lg = state.grids[static_cast<std::size_t>(dst_loc_idx)];
    const int old_lvl = std::clamp(sp.old_level, 0, MAX_DEPTH_OF_HIERARCHY - 1);
    const int new_lvl = std::clamp(dst_lg.level, 0, MAX_DEPTH_OF_HIERARCHY - 1);
    const Real mscale = state.level_mass_scale[old_lvl][new_lvl];
    if (mscale != static_cast<Real>(1.0)) {
      ap->AdjustMassByFactor(static_cast<double>(mscale));
    }
    ap->SetLevel(new_lvl);
    ap->SetGridID(dst_lg.global_grid_id);

    const int target_proc = dst_lg.proc;
    if (target_proc == MyProcessorNumber) {
      grid *dst_g = state.grid_ptrs[static_cast<std::size_t>(dst_loc_idx)];
      if (dst_g != nullptr) {
        ap->AssignCurrentGrid(dst_g);
        ActiveParticleList<ActiveParticleType> one(1);
        one.copy_and_insert(*ap);
        dst_g->AddActiveParticles(one, 0, 1);
      }
      delete ap;
    } else if (keep_local_on_static) {
      // Static-nested startup pre-placement: keep staged locally at new_lvl until static flush.
      ap->AssignCurrentGrid(nullptr);
      stashed_for_rebin_.push_back(StashedParticle{ap, new_lvl});
    } else {
      const int tid = ap->GetEnabledParticleID();
      const PINT ap_id = ap->ReturnID();
      const int pre_lvl = pre_rebuild_level_for_id(ap_id);
      pre_rebuild_ap_levels_.erase(ap_id);
      append_serialized_ap(tid, static_cast<std::int32_t>(dst_loc_idx),
                           static_cast<std::int32_t>(new_lvl), ap_id, ap, peer_sends[target_proc],
                           static_cast<std::int32_t>(pre_lvl));
      delete ap;
    }
  }

#ifdef USE_MPI
  if (do_mpi_exchange && NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBX<char>(
        peer_sends, enzo::mpi::Tag::kShareActiveParticlesNbx, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const char *bytes, std::size_t nbytes) {
          unpack_ap_wire_stream(
              bytes, nbytes, [&](const WireFrameHeaderPOD &hdr, ActiveParticleType *ap) {
                if (hdr.dst_index >= 0 &&
                    hdr.dst_index < static_cast<std::int32_t>(state.grid_ptrs.size())) {
                  grid *dst_g = state.grid_ptrs[static_cast<std::size_t>(hdr.dst_index)];
                  if (dst_g != nullptr && dst_g->ReturnProcessorNumber() == MyProcessorNumber) {
                    if (hdr.pre_rebuild_level >= 0) {
                      pre_rebuild_ap_levels_[ap->ReturnID()] =
                          static_cast<int>(hdr.pre_rebuild_level);
                    }
                    ap->SetLevel(hdr.aux_int);
                    ap->SetGridID(dst_g->GetGridID());
                    ap->AssignCurrentGrid(dst_g);
                    ActiveParticleList<ActiveParticleType> one(1);
                    one.copy_and_insert(*ap);
                    dst_g->AddActiveParticles(one, 0, 1);
                  }
                }
              });
        });
  }
#endif

  // Deterministically order each touched local grid's ActiveParticles by ascending PINT ID.
  for (grid *gp : state.grid_ptrs) {
    if (gp != nullptr && gp->ReturnProcessorNumber() == MyProcessorNumber &&
        gp->ReturnNumberOfActiveParticles() > 1) {
      gp->SortActiveParticlesByNumber();
    }
  }

  ++epoch_;
  if (sync_from_hierarchy(LevelArray, state.min_level) == FAIL) {
    return FAIL;
  }
  if (MCTracerParams.Enabled && !keep_local_on_static && do_mpi_exchange &&
      !enzo::mctp::RankMCTracerStore::instance().is_in_rebuild_stash()) {
    if (enzo::mctp::RankMCTracerStore::instance().reconcile_carrier_locations(LevelArray) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

int RankActiveParticleTable::migrate_load_balanced_slices(
    HierarchyEntry *const GridHierarchyPointer[], const int *NewProcessorNumber,
    int NumberOfGrids) {
  if (EnabledActiveParticlesCount <= 0 || NumberOfProcessors <= 1 || NumberOfGrids <= 0 ||
      GridHierarchyPointer == nullptr || NewProcessorNumber == nullptr) {
    return SUCCESS;
  }

  bool any_grid_move = false;
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
    if (g != nullptr && g->ReturnProcessorNumber() != NewProcessorNumber[i]) {
      any_grid_move = true;
      break;
    }
  }
  if (!any_grid_move) {
    return SUCCESS;
  }

  std::map<int, std::vector<char>> peer_sends;
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
    if (g == nullptr) {
      continue;
    }
    const int old_p = g->ReturnProcessorNumber();
    const int new_p = NewProcessorNumber[i];
    if (old_p == MyProcessorNumber && new_p != MyProcessorNumber) {
      auto &ap_list = g->ReturnActiveParticles();
      const int nap = ap_list.size();
      for (int k = 0; k < nap; ++k) {
        ActiveParticleType *ap = ap_list[k];
        if (ap != nullptr) {
          const PINT ap_id = ap->ReturnID();
          const int pre_lvl = pre_rebuild_level_for_id(ap_id);
          pre_rebuild_ap_levels_.erase(ap_id);
          append_serialized_ap(ap->GetEnabledParticleID(), static_cast<std::int32_t>(i),
                               ap->ReturnLevel(), ap_id, ap, peer_sends[new_p],
                               static_cast<std::int32_t>(pre_lvl));
        }
      }
      g->DeleteActiveParticles();
    } else if (old_p != MyProcessorNumber && new_p == MyProcessorNumber) {
      g->DeleteActiveParticles();
    }
  }

#ifdef USE_MPI
  std::unordered_set<grid *> touched_dst_grids;
  enzo::mpi::SparseExchangeNBX<char>(
      peer_sends, enzo::mpi::Tag::kShareActiveParticlesNbx, MPI_COMM_WORLD,
      [&](int /*src_rank*/, const char *bytes, std::size_t nbytes) {
        unpack_ap_wire_stream(bytes, nbytes,
                              [&](const WireFrameHeaderPOD &hdr, ActiveParticleType *ap) {
                                if (hdr.dst_index >= 0 && hdr.dst_index < NumberOfGrids &&
                                    NewProcessorNumber[hdr.dst_index] == MyProcessorNumber &&
                                    GridHierarchyPointer[hdr.dst_index] != nullptr) {
                                  grid *dst_g = GridHierarchyPointer[hdr.dst_index]->GridData;
                                  if (dst_g != nullptr) {
                                    if (hdr.pre_rebuild_level >= 0) {
                                      pre_rebuild_ap_levels_[ap->ReturnID()] =
                                          static_cast<int>(hdr.pre_rebuild_level);
                                    }
                                    ap->AssignCurrentGrid(dst_g);
                                    ap->SetGridID(dst_g->GetGridID());
                                    ActiveParticleList<ActiveParticleType> one(1);
                                    one.copy_and_insert(*ap);
                                    dst_g->AddActiveParticles(one, 0, 1);
                                    touched_dst_grids.insert(dst_g);
                                  }
                                }
                              });
      });
  for (grid *dg : touched_dst_grids) {
    dg->CorrectActiveParticleCounts();
    dg->ReallocateActiveParticleAcceleration();
  }

  std::vector<int> lb_ap_counts(static_cast<std::size_t>(NumberOfGrids), 0);
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
    if (g != nullptr && NewProcessorNumber[i] == MyProcessorNumber) {
      lb_ap_counts[static_cast<std::size_t>(i)] = g->ReturnNumberOfActiveParticles();
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, lb_ap_counts.data(), NumberOfGrids, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
    if (g != nullptr && NewProcessorNumber[i] != MyProcessorNumber) {
      g->SetNumberOfActiveParticles(lb_ap_counts[static_cast<std::size_t>(i)]);
    }
  }
#endif

  ++epoch_;
  return SUCCESS;
}

int RankActiveParticleTable::migrate_standalone_grids(grid *const *Grids,
                                                      const int *NewProcessorNumber,
                                                      int NumberOfGrids) {
  if (EnabledActiveParticlesCount <= 0 || NumberOfProcessors <= 1 || NumberOfGrids <= 0 ||
      Grids == nullptr || NewProcessorNumber == nullptr) {
    return SUCCESS;
  }

  std::map<int, std::vector<char>> peer_sends;
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = Grids[i];
    if (g == nullptr) {
      continue;
    }
    const int old_p = g->ReturnProcessorNumber();
    const int new_p = NewProcessorNumber[i];
    if (old_p == new_p) {
      continue;
    }
    if (old_p == MyProcessorNumber && new_p != MyProcessorNumber) {
      auto &ap_list = g->ReturnActiveParticles();
      for (int k = 0; k < ap_list.size(); ++k) {
        ActiveParticleType *ap = ap_list[k];
        if (ap != nullptr) {
          append_serialized_ap(ap->GetEnabledParticleID(), static_cast<std::int32_t>(i),
                               ap->ReturnLevel(), ap->ReturnID(), ap, peer_sends[new_p]);
        }
      }
      g->DeleteActiveParticles();
    } else if (old_p != MyProcessorNumber && new_p == MyProcessorNumber) {
      g->DeleteActiveParticles();
    }
  }

#ifdef USE_MPI
  std::unordered_set<grid *> touched_dst_grids;
  enzo::mpi::SparseExchangeNBX<char>(
      peer_sends, enzo::mpi::Tag::kShareActiveParticlesNbx, MPI_COMM_WORLD,
      [&](int /*src_rank*/, const char *bytes, std::size_t nbytes) {
        unpack_ap_wire_stream(bytes, nbytes,
                              [&](const WireFrameHeaderPOD &hdr, ActiveParticleType *ap) {
                                if (hdr.dst_index >= 0 && hdr.dst_index < NumberOfGrids &&
                                    NewProcessorNumber[hdr.dst_index] == MyProcessorNumber &&
                                    Grids[hdr.dst_index] != nullptr) {
                                  grid *dst_g = Grids[hdr.dst_index];
                                  ap->AssignCurrentGrid(dst_g);
                                  ap->SetGridID(dst_g->GetGridID());
                                  ActiveParticleList<ActiveParticleType> one(1);
                                  one.copy_and_insert(*ap);
                                  dst_g->AddActiveParticles(one, 0, 1);
                                  touched_dst_grids.insert(dst_g);
                                }
                              });
      });
  for (grid *dg : touched_dst_grids) {
    dg->CorrectActiveParticleCounts();
    dg->ReallocateActiveParticleAcceleration();
  }

  std::vector<int> part_ap_counts(static_cast<std::size_t>(NumberOfGrids), 0);
  for (int i = 0; i < NumberOfGrids; ++i) {
    if (Grids[i] != nullptr && NewProcessorNumber[i] == MyProcessorNumber) {
      part_ap_counts[static_cast<std::size_t>(i)] = Grids[i]->ReturnNumberOfActiveParticles();
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, part_ap_counts.data(), NumberOfGrids, MPI_INT, MPI_SUM,
                MPI_COMM_WORLD);
  for (int i = 0; i < NumberOfGrids; ++i) {
    if (Grids[i] != nullptr && NewProcessorNumber[i] != MyProcessorNumber) {
      Grids[i]->SetNumberOfActiveParticles(part_ap_counts[static_cast<std::size_t>(i)]);
    }
  }
#endif

  ++epoch_;
  return SUCCESS;
}

int RankActiveParticleTable::gather_grids_to_target(grid *const *OldGrids, int NumberOfOldGrids,
                                                    grid *NewGrid, int NewProc) {
  if (EnabledActiveParticlesCount <= 0 || NumberOfOldGrids <= 0 || OldGrids == nullptr ||
      NewGrid == nullptr) {
    return SUCCESS;
  }

  std::map<int, std::vector<char>> peer_sends;
  bool touched_local_target = false;
  for (int i = 0; i < NumberOfOldGrids; ++i) {
    grid *og = OldGrids[i];
    if (og == nullptr || og->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    auto &ap_list = og->ReturnActiveParticles();
    const int nap = ap_list.size();
    if (nap <= 0) {
      continue;
    }
    if (NewProc == MyProcessorNumber) {
      ActiveParticleList<ActiveParticleType> cloned(nap);
      for (int k = 0; k < nap; ++k) {
        if (ap_list[k] != nullptr) {
          cloned.copy_and_insert(*ap_list[k]);
          cloned[cloned.size() - 1]->AssignCurrentGrid(NewGrid);
          cloned[cloned.size() - 1]->SetGridID(NewGrid->GetGridID());
        }
      }
      if (cloned.size() > 0) {
        NewGrid->AddActiveParticles(cloned, 0, cloned.size());
        touched_local_target = true;
      }
    } else if (NewProc >= 0 && NewProc < NumberOfProcessors) {
      for (int k = 0; k < nap; ++k) {
        ActiveParticleType *ap = ap_list[k];
        if (ap != nullptr) {
          append_serialized_ap(ap->GetEnabledParticleID(), static_cast<std::int32_t>(i),
                               ap->ReturnLevel(), ap->ReturnID(), ap, peer_sends[NewProc]);
        }
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBX<char>(
        peer_sends, enzo::mpi::Tag::kShareActiveParticlesNbx, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const char *bytes, std::size_t nbytes) {
          if (MyProcessorNumber != NewProc) {
            return;
          }
          unpack_ap_wire_stream(bytes, nbytes,
                                [&](const WireFrameHeaderPOD & /*hdr*/, ActiveParticleType *ap) {
                                  ap->AssignCurrentGrid(NewGrid);
                                  ap->SetGridID(NewGrid->GetGridID());
                                  ActiveParticleList<ActiveParticleType> one(1);
                                  one.copy_and_insert(*ap);
                                  NewGrid->AddActiveParticles(one, 0, 1);
                                  touched_local_target = true;
                                });
        });
  }
#endif

  if (touched_local_target && MyProcessorNumber == NewProc) {
    NewGrid->CorrectActiveParticleCounts();
    NewGrid->ReallocateActiveParticleAcceleration();
  }
  int new_nap = (MyProcessorNumber == NewProc) ? NewGrid->ReturnNumberOfActiveParticles() : 0;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&new_nap, 1, MPI_INT, NewProc, MPI_COMM_WORLD);
  }
#endif
  if (MyProcessorNumber != NewProc) {
    NewGrid->SetNumberOfActiveParticles(new_nap);
  }
  return SUCCESS;
}

int RankActiveParticleTable::relocate_moved_on_level(LevelHierarchyEntry *LevelArray[], int level,
                                                     int enabled_type_id) {
  if (EnabledActiveParticlesCount <= 0 || LevelArray == nullptr || level < 0 ||
      level >= MAX_DEPTH_OF_HIERARCHY || LevelArray[level] == nullptr) {
    return SUCCESS;
  }

  std::vector<std::vector<grid *>> grids_by_lvl(static_cast<std::size_t>(level + 1));
  for (int l = 0; l <= level; ++l) {
    for (LevelHierarchyEntry *cur = LevelArray[l]; cur != nullptr; cur = cur->NextGridThisLevel) {
      if (cur->GridData != nullptr) {
        grids_by_lvl[static_cast<std::size_t>(l)].push_back(cur->GridData);
      }
    }
  }
  const auto &lvl_grids = grids_by_lvl[static_cast<std::size_t>(level)];
  const int ngrids = static_cast<int>(lvl_grids.size());
  if (ngrids <= 0) {
    return SUCCESS;
  }
  const int ndim = std::clamp(lvl_grids[0]->GetGridRank(), 1, 3);

  struct LocalRelocMove {
    int dst_lvl;
    int dst_gi;
    ActiveParticleType *ap;
  };
  std::map<int, std::vector<char>> peer_sends;
  std::vector<LocalRelocMove> local_moves;
  int loc_min_touched_lvl = level;

  for (int gi = 0; gi < ngrids; ++gi) {
    grid *g = lvl_grids[static_cast<std::size_t>(gi)];
    if (g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfActiveParticles() <= 0) {
      continue;
    }
    auto &ap_list = g->ReturnActiveParticles();
    bool removed_any = false;
    for (int i = 0; i < ap_list.size(); ++i) {
      ActiveParticleType *ap = ap_list[i];
      if (ap == nullptr ||
          (enabled_type_id >= 0 && ap->GetEnabledParticleID() != enabled_type_id)) {
        continue;
      }
      FLOAT *p = ap->ReturnPosition();
      Coord wpos[3] = {p[0], p[1], p[2]};
      for (int d = 0; d < ndim; ++d) {
        wpos[d] = wrap_coord_into_domain(p[d], d);
      }
      if (g->PointInGrid(wpos)) {
        ap->SetPosition(wpos);
        continue;
      }

      int dst_lvl = -1;
      int dst_gi = -1;
      for (int cl = level; cl >= 0 && dst_gi < 0; --cl) {
        const auto &cvec = grids_by_lvl[static_cast<std::size_t>(cl)];
        for (int cand = 0; cand < static_cast<int>(cvec.size()); ++cand) {
          if (cvec[static_cast<std::size_t>(cand)]->PointInGrid(wpos)) {
            dst_lvl = cl;
            dst_gi = cand;
            break;
          }
        }
      }
      if (dst_gi < 0 || dst_lvl < 0) {
        ENZO_VFAIL(
            "RankActiveParticleTable::relocate_moved_on_level: active particle ID {} "
            "position ({}, {}, {}) lies outside all root grids.\n",
            ap->ReturnID(), static_cast<double>(wpos[0]), static_cast<double>(wpos[1]),
            static_cast<double>(wpos[2]));
      }

      ActiveParticleType *moved_ap = ap->clone();
      moved_ap->SetPosition(wpos);
      if (dst_lvl < level && RefineBy > 1) {
        const double scale = 1.0 / std::pow(static_cast<double>(RefineBy),
                                            static_cast<double>(ndim * (level - dst_lvl)));
        moved_ap->AdjustMassByFactor(scale);
      }
      moved_ap->SetLevel(dst_lvl);
      loc_min_touched_lvl = std::min(loc_min_touched_lvl, dst_lvl);

      grid *dst_g =
          grids_by_lvl[static_cast<std::size_t>(dst_lvl)][static_cast<std::size_t>(dst_gi)];
      const int dst_proc = dst_g->ReturnProcessorNumber();
      if (dst_proc == MyProcessorNumber) {
        local_moves.push_back(LocalRelocMove{dst_lvl, dst_gi, moved_ap});
      } else {
        append_serialized_ap(moved_ap->GetEnabledParticleID(), static_cast<std::int32_t>(dst_gi),
                             static_cast<std::int32_t>(dst_lvl), moved_ap->ReturnID(), moved_ap,
                             peer_sends[dst_proc]);
        delete moved_ap;
      }
      ap_list.mark_for_deletion(i);
      removed_any = true;
    }
    if (removed_any) {
      ap_list.delete_marked_particles();
      g->CorrectActiveParticleCounts();
      g->ReallocateActiveParticleAcceleration();
    }
  }

  std::unordered_set<grid *> touched_dst_grids;
  for (auto &mv : local_moves) {
    grid *dst_g =
        grids_by_lvl[static_cast<std::size_t>(mv.dst_lvl)][static_cast<std::size_t>(mv.dst_gi)];
    mv.ap->AssignCurrentGrid(dst_g);
    mv.ap->SetLevel(mv.dst_lvl);
    mv.ap->SetGridID(dst_g->GetGridID());
    ActiveParticleList<ActiveParticleType> one(1);
    one.copy_and_insert(*mv.ap);
    dst_g->AddActiveParticles(one, 0, 1);
    touched_dst_grids.insert(dst_g);
    delete mv.ap;
  }

  int glb_min_touched_lvl = loc_min_touched_lvl;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_meta[2] = {peer_sends.empty() ? 0 : 1, -loc_min_touched_lvl};
    int glb_meta[2] = {loc_meta[0], loc_meta[1]};
    MPI_Allreduce(loc_meta, glb_meta, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    glb_min_touched_lvl = -glb_meta[1];
    if (glb_meta[0] != 0) {
      enzo::mpi::SparseExchangeNBX<char>(
          peer_sends, enzo::mpi::Tag::kActiveParticleMergeMigrateNbx, MPI_COMM_WORLD,
          [&](int /*src_rank*/, const char *bytes, std::size_t nbytes) {
            unpack_ap_wire_stream(
                bytes, nbytes, [&](const WireFrameHeaderPOD &hdr, ActiveParticleType *ap) {
                  const int dl = hdr.aux_int;
                  if (dl >= 0 && dl <= level) {
                    const auto &cvec = grids_by_lvl[static_cast<std::size_t>(dl)];
                    if (hdr.dst_index >= 0 && hdr.dst_index < static_cast<int>(cvec.size())) {
                      grid *dst_g = cvec[static_cast<std::size_t>(hdr.dst_index)];
                      if (dst_g->ReturnProcessorNumber() == MyProcessorNumber) {
                        ap->AssignCurrentGrid(dst_g);
                        ap->SetLevel(dl);
                        ap->SetGridID(dst_g->GetGridID());
                        ActiveParticleList<ActiveParticleType> one(1);
                        one.copy_and_insert(*ap);
                        dst_g->AddActiveParticles(one, 0, 1);
                        touched_dst_grids.insert(dst_g);
                      }
                    }
                  }
                });
          });
    }
  }
#endif

  for (grid *dg : touched_dst_grids) {
    dg->CorrectActiveParticleCounts();
    dg->ReallocateActiveParticleAcceleration();
  }

  ++epoch_;
  for (int sl = std::max(0, glb_min_touched_lvl); sl <= level; ++sl) {
    SyncRemoteGridParticleCounts(LevelArray, sl);
  }
  if (sync_from_hierarchy(LevelArray, (glb_min_touched_lvl < level) ? -1 : level) == FAIL) {
    return FAIL;
  }
  if (MCTracerParams.Enabled && !enzo::mctp::RankMCTracerStore::instance().is_in_rebuild_stash()) {
    if (enzo::mctp::RankMCTracerStore::instance().reconcile_carrier_locations(LevelArray) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

int RankActiveParticleTable::apply_removals_collective(
    const std::vector<ActiveParticleRemovalAction> &local_removals,
    LevelHierarchyEntry *LevelArray[], int min_level) {
  int local_any = local_removals.empty() ? 0 : 1;
  int global_any = local_any;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_any, &global_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (global_any == 0) {
    return SUCCESS;
  }

  if (enzo::mctp::IsBaryonCycleActive() && LevelArray != nullptr) {
    std::vector<enzo::mctp::CarrierLifecycleEvent> mctp_events;
    mctp_events.reserve(local_removals.size());
    Coord evt_time = Coord(0);
    for (const ActiveParticleRemovalAction &act : local_removals) {
      evt_time = act.death_time;
      enzo::mctp::CarrierLifecycleEvent ev{};
      ev.carrier_type = enzo::mctp::MCTracerCarrierType::kActiveParticle;
      ev.carrier_id = act.id;
      ev.merged_into_id = act.merged_into_id;
      ev.force_release_to_gas = (act.merged_into_id < 0);
      mctp_events.push_back(ev);
    }
    if (enzo::mctp::HandleCarrierRemovalsAndMergers(LevelArray, mctp_events, evt_time) == FAIL) {
      return FAIL;
    }
  }

  sync_from_hierarchy(LevelArray, min_level);

  std::int64_t local_deleted_cnt = 0;
  std::unordered_set<grid *> touched_grids;
  auto &store = RankParticleStore::instance();

  for (const ActiveParticleRemovalAction &act : local_removals) {
    int tid = -1;
    int lgi = -1;
    ActiveParticleType *ap = find_by_id(act.id, &tid, &lgi);
    if (ap == nullptr) {
      continue;
    }
    grid *cg = local_grid(lgi);
    if (cg == nullptr || cg->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }

    if (StarParticleTrueDeletion != FALSE) {
      const double mass_conv = compute_grid_code_mass_to_msun(cg);
      const Real code_m = (act.pre_death_code_mass > static_cast<Real>(0))
                              ? act.pre_death_code_mass
                              : static_cast<Real>(ap->ReturnMass());
      const Real msun = (act.pre_death_mass_msun > static_cast<Real>(0))
                            ? act.pre_death_mass_msun
                            : static_cast<Real>(static_cast<double>(code_m) * mass_conv);
      DeletedParticleRecordPOD ledger{};
      ledger.id = act.id;
      ledger.merged_into_id = act.merged_into_id;
      for (int d = 0; d < 3; ++d) {
        ledger.pos[d] = ap->ReturnPosition()[d];
        ledger.vel[d] = ap->ReturnVelocity()[d];
      }
      ledger.particle_mass = code_m;
      ledger.stellar_mass_msun = msun;
      ledger.birth_time = static_cast<Coord>(ap->ReturnBirthTime());
      ledger.death_time =
          (act.death_time > static_cast<Coord>(0)) ? act.death_time : cg->ReturnTime();
      ledger.lifetime = ap->ReturnDynamicalTime();
      ledger.metallicity = ap->ReturnMetallicity();
      ledger.particle_type = encode_deleted_ap_particle_type(act.enabled_type_id);
      ledger.death_level = ap->ReturnLevel();
      ledger.death_cycle = static_cast<std::int32_t>(LevelCycleCount[0]);
      ledger.reason = static_cast<std::uint8_t>(act.reason);
      store.record_deleted_particle(ledger);
    }

    if (cg->RemoveActiveParticle(act.id, MyProcessorNumber) != FALSE) {
      ++local_deleted_cnt;
      touched_grids.insert(cg);
    }
  }

  for (grid *g : touched_grids) {
    g->CorrectActiveParticleCounts();
    g->ReallocateActiveParticleAcceleration();
  }

  std::int64_t global_deleted_cnt = local_deleted_cnt;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_deleted_cnt, &global_deleted_cnt, 1, enzo::mpi_type<std::int64_t>(),
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (global_deleted_cnt > 0) {
    NumberOfActiveParticles =
        std::max(0, NumberOfActiveParticles - static_cast<int>(global_deleted_cnt));
    NumberOfDeletedParticles += static_cast<PINT>(global_deleted_cnt);
  }

  ++epoch_;
  SyncRemoteGridParticleCounts(LevelArray, min_level);
  return sync_from_hierarchy(LevelArray, min_level);
}

int RankActiveParticleTable::deposit_refinement_zones(
    LevelHierarchyEntry *LevelArray[], int level,
    const std::vector<APRefinementZonePOD> &local_zones) {
  if (LevelArray == nullptr || level < 0 || level >= MaximumRefinementLevel ||
      LevelArray[level] == nullptr) {
    return SUCCESS;
  }

  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, level, level);
  const auto &lvl_leaves = aabb.level_leaves(level);
  if (lvl_leaves.empty()) {
    return SUCCESS;
  }

  std::vector<APRefinementZonePOD> rank_zones;
  rank_zones.reserve(local_zones.size() + 8);
  std::map<int, std::vector<APRefinementZonePOD>> peer_sends;
  std::vector<int> leaves_buf;
  std::vector<int> remote_ranks;

  for (const APRefinementZonePOD &z : local_zones) {
    if (z.radius <= static_cast<Real>(0)) {
      continue;
    }
    aabb.query_overlapping_grids(level, z.pos, static_cast<Coord>(z.radius),
                                 /*include_ghost_reach=*/true, leaves_buf);
    bool hits_local = false;
    remote_ranks.clear();
    for (int li : leaves_buf) {
      const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
      if (owner == MyProcessorNumber) {
        hits_local = true;
      } else if (owner >= 0 && owner < NumberOfProcessors) {
        remote_ranks.push_back(owner);
      }
    }
    if (hits_local) {
      rank_zones.push_back(z);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      for (int dst : remote_ranks) {
        peer_sends[dst].push_back(z);
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<APRefinementZonePOD>(
        peer_sends, enzo::mpi::Tag::kDepositPmFlagNbx, MPI_COMM_WORLD, rank_zones);
  }
#endif

  for (const APRefinementZonePOD &z : rank_zones) {
    aabb.query_overlapping_grids(level, z.pos, static_cast<Coord>(z.radius),
                                 /*include_ghost_reach=*/true, leaves_buf);
    for (int li : leaves_buf) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
      if (lf.owner_proc == MyProcessorNumber && lf.grid_ptr != nullptr) {
        FLOAT pos_copy[3] = {z.pos[0], z.pos[1], z.pos[2]};
        if (lf.grid_ptr->DepositRefinementZone(level, pos_copy, z.radius) == FAIL) {
          ENZO_FAIL(
              "RankActiveParticleTable::deposit_refinement_zones: DepositRefinementZone failed.\n");
        }
      }
    }
  }

  return SUCCESS;
}

int RankActiveParticleTable::run_single_fof_pass(
    LevelHierarchyEntry *LevelArray[], int level, int enabled_type_id, Real linking_length,
    const std::function<void(ActiveParticleType *, ActiveParticleType *)> &merge_pair) {
  if (linking_length <= static_cast<Real>(0)) {
    return SUCCESS;
  }
  sync_from_hierarchy(LevelArray, level);

  const auto &my_aps = entries(enabled_type_id);
  std::vector<MergeCandidatePOD> local_cands;
  local_cands.reserve(my_aps.size());
  for (ActiveParticleType *ap : my_aps) {
    if (ap == nullptr || ap->ReturnLevel() != level) {
      continue;
    }
    MergeCandidatePOD c{};
    c.id = ap->ReturnID();
    for (int d = 0; d < 3; ++d) {
      c.pos[d] = ap->ReturnPosition()[d];
      c.vel[d] = ap->ReturnVelocity()[d];
    }
    c.mass = static_cast<Real>(ap->ReturnMass());
    c.metallicity = ap->ReturnMetallicity();
    c.search_radius = linking_length;
    c.type = enabled_type_id;
    c.level = level;
    c.home_rank = MyProcessorNumber;
    local_cands.push_back(c);
  }

  MergeRuleParams params{};
  params.kind = MergeRuleKind::kGeneralFof;
  params.base_merge_radius = linking_length;
  params.min_level = level;
  params.max_level = level;
  params.periodic_wrap =
      (IsDomainPeriodicAxis(0) || IsDomainPeriodicAxis(1) || IsDomainPeriodicAxis(2));

  std::vector<MergedSurvivorUpdate> surv_unused;
  std::vector<MergedLoserOutcome> local_losers;
  if (MergeClusteredCandidates(LevelArray, local_cands, params, surv_unused, local_losers) ==
      FAIL) {
    return FAIL;
  }

  int loc_nlosers = static_cast<int>(local_losers.size());
  int glb_nlosers = loc_nlosers;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_nlosers, &glb_nlosers, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (glb_nlosers == 0) {
    return SUCCESS;
  }

  // Resolve owner rank of each winner_id referenced by any loser (typically 1..few merges).
  struct WinnerRankPOD {
    PINT winner_id;
    std::int32_t winner_rank;
    std::int32_t pad32;
  };
  std::unordered_set<PINT> local_loser_ids;
  for (const auto &lo : local_losers) {
    local_loser_ids.insert(lo.loser_id);
  }

  // Any local particle that is NOT a loser may be a component winner; gather (winner_id, rank)
  // for winners referenced across ranks when NumberOfProcessors > 1.
  std::unordered_map<PINT, int> winner_to_rank;
  for (ActiveParticleType *ap : my_aps) {
    if (ap != nullptr && local_loser_ids.find(ap->ReturnID()) == local_loser_ids.end()) {
      winner_to_rank[ap->ReturnID()] = MyProcessorNumber;
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<PINT> needed_winners;
    for (const auto &lo : local_losers) {
      if (winner_to_rank.find(lo.winner_id) == winner_to_rank.end()) {
        needed_winners.push_back(lo.winner_id);
      }
    }
    int loc_need = static_cast<int>(needed_winners.size());
    int glb_need = loc_need;
    MPI_Allreduce(&loc_need, &glb_need, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (glb_need > 0) {
      std::vector<int> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      MPI_Allgather(&loc_need, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
      std::vector<int> disp(static_cast<std::size_t>(NumberOfProcessors), 0);
      for (int r = 1; r < NumberOfProcessors; ++r) {
        disp[static_cast<std::size_t>(r)] =
            disp[static_cast<std::size_t>(r - 1)] + cnts[static_cast<std::size_t>(r - 1)];
      }
      std::vector<PINT> all_needed(static_cast<std::size_t>(glb_need));
      MPI_Allgatherv(loc_need > 0 ? needed_winners.data() : nullptr, loc_need,
                     enzo::mpi_type<PINT>(), all_needed.data(), cnts.data(), disp.data(),
                     enzo::mpi_type<PINT>(), MPI_COMM_WORLD);
      std::sort(all_needed.begin(), all_needed.end());
      all_needed.erase(std::unique(all_needed.begin(), all_needed.end()), all_needed.end());

      std::vector<WinnerRankPOD> my_owned_winners;
      for (PINT wid : all_needed) {
        if (find_by_id(wid) != nullptr) {
          my_owned_winners.push_back(WinnerRankPOD{wid, MyProcessorNumber, 0});
        }
      }
      int loc_ow = static_cast<int>(my_owned_winners.size());
      MPI_Allgather(&loc_ow, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
      int tot_ow = 0;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        disp[static_cast<std::size_t>(r)] = tot_ow;
        tot_ow += cnts[static_cast<std::size_t>(r)];
      }
      if (tot_ow > 0) {
        std::vector<WinnerRankPOD> all_ow(static_cast<std::size_t>(tot_ow));
        const MPI_Datatype wr_dt = enzo::mpi::contiguous_type<WinnerRankPOD>();
        MPI_Allgatherv(loc_ow > 0 ? my_owned_winners.data() : nullptr, loc_ow, wr_dt, all_ow.data(),
                       cnts.data(), disp.data(), wr_dt, MPI_COMM_WORLD);
        for (const auto &wr : all_ow) {
          winner_to_rank[wr.winner_id] = wr.winner_rank;
        }
      }
    }
  }
#endif

  // Collect component losers onto each winner's owning rank (local clones + 1-hop NBX for remote).
  std::unordered_map<PINT, std::vector<ActiveParticleType *>> winner_losers;
  std::map<int, std::vector<char>> peer_loser_sends;
  for (const auto &lo : local_losers) {
    ActiveParticleType *loser_ap = find_by_id(lo.loser_id);
    if (loser_ap == nullptr) {
      continue;
    }
    const auto wit = winner_to_rank.find(lo.winner_id);
    const int wrank = (wit != winner_to_rank.end()) ? wit->second : MyProcessorNumber;
    if (wrank == MyProcessorNumber) {
      winner_losers[lo.winner_id].push_back(loser_ap->clone());
    } else {
      append_serialized_ap(enabled_type_id, wrank, level, lo.winner_id, loser_ap,
                           peer_loser_sends[wrank]);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBX<char>(
        peer_loser_sends, enzo::mpi::Tag::kActiveParticleMergeHaloNbx, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const char *bytes, std::size_t nbytes) {
          unpack_ap_wire_stream(bytes, nbytes,
                                [&](const WireFrameHeaderPOD &hdr, ActiveParticleType *ap) {
                                  winner_losers[hdr.aux_id].push_back(ap->clone());
                                });
        });
  }
#endif

  // Capture pre-merge local loser pointers by original loser_id BEFORE merge_pair can swap IDs
  // onto a same-grid local winner (e.g. SmartMerge keeping the older BirthTime's ID).
  std::unordered_map<PINT, std::pair<ActiveParticleType *, grid *>> pre_merge_local_losers;
  for (const auto &lo : local_losers) {
    int lgi = -1;
    ActiveParticleType *orig_l = find_by_id(lo.loser_id, nullptr, &lgi);
    if (orig_l != nullptr) {
      pre_merge_local_losers[lo.loser_id] = {orig_l, local_grid(lgi)};
    }
  }

  // Fold losers into each local winner in deterministic ascending-PINT order (unwrapping periodic
  // seam coordinates relative to the winner before calling merge_pair).
  struct WinnerIdSwapPOD {
    PINT orig_winner_id;
    PINT final_survivor_id;
    Coord orig_pos[3];
    Real orig_vel[3];
    Real orig_code_mass;
    Real orig_mass_msun;
    Coord orig_birth_time;
    Real orig_lifetime;
    Real orig_metallicity;
    std::int32_t orig_level;
    std::int32_t pad32;
  };
  std::vector<WinnerIdSwapPOD> local_id_swaps;
  Coord dom_w[3] = {DomainRightEdge[0] - DomainLeftEdge[0], DomainRightEdge[1] - DomainLeftEdge[1],
                    DomainRightEdge[2] - DomainLeftEdge[2]};
  for (auto &kv : winner_losers) {
    int w_lgi = -1;
    ActiveParticleType *winner_ap = find_by_id(kv.first, nullptr, &w_lgi);
    auto &losers_vec = kv.second;
    if (winner_ap != nullptr && !losers_vec.empty()) {
      grid *w_grid = local_grid(w_lgi);
      const double w_mconv = compute_grid_code_mass_to_msun(w_grid);
      WinnerIdSwapPOD pre_w{};
      pre_w.orig_winner_id = kv.first;
      for (int d = 0; d < 3; ++d) {
        pre_w.orig_pos[d] = winner_ap->ReturnPosition()[d];
        pre_w.orig_vel[d] = winner_ap->ReturnVelocity()[d];
      }
      pre_w.orig_code_mass = static_cast<Real>(winner_ap->ReturnMass());
      pre_w.orig_mass_msun = static_cast<Real>(static_cast<double>(pre_w.orig_code_mass) * w_mconv);
      pre_w.orig_birth_time = static_cast<Coord>(winner_ap->ReturnBirthTime());
      pre_w.orig_lifetime = winner_ap->ReturnDynamicalTime();
      pre_w.orig_metallicity = winner_ap->ReturnMetallicity();
      pre_w.orig_level = winner_ap->ReturnLevel();

      std::sort(losers_vec.begin(), losers_vec.end(),
                [](ActiveParticleType *a, ActiveParticleType *b) {
                  return a->ReturnID() < b->ReturnID();
                });
      for (ActiveParticleType *l_ap : losers_vec) {
        FLOAT un_pos[3];
        for (int d = 0; d < 3; ++d) {
          Coord x = l_ap->ReturnPosition()[d];
          if (IsDomainPeriodicAxis(d) && dom_w[d] > Coord(0)) {
            const Coord diff = x - winner_ap->ReturnPosition()[d];
            if (diff > Coord(0.5) * dom_w[d]) {
              x -= dom_w[d];
            } else if (diff < Coord(-0.5) * dom_w[d]) {
              x += dom_w[d];
            }
          }
          un_pos[d] = x;
        }
        l_ap->SetPosition(un_pos);
        merge_pair(winner_ap, l_ap);
      }
      FLOAT wpos[3];
      for (int d = 0; d < 3; ++d) {
        wpos[d] = wrap_coord_into_domain(winner_ap->ReturnPosition()[d], d);
      }
      winner_ap->SetPosition(wpos);
      if (winner_ap->ReturnID() != kv.first) {
        pre_w.final_survivor_id = winner_ap->ReturnID();
        local_id_swaps.push_back(pre_w);
      }
    }
    for (ActiveParticleType *l_ap : losers_vec) {
      delete l_ap;
    }
  }

  std::unordered_map<PINT, WinnerIdSwapPOD> swapped_winner_map;
  for (const auto &sw : local_id_swaps) {
    swapped_winner_map[sw.orig_winner_id] = sw;
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_sw = static_cast<int>(local_id_swaps.size());
    int glb_sw = loc_sw;
    MPI_Allreduce(&loc_sw, &glb_sw, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (glb_sw > 0) {
      std::vector<int> cnts(static_cast<std::size_t>(NumberOfProcessors), 0);
      MPI_Allgather(&loc_sw, 1, MPI_INT, cnts.data(), 1, MPI_INT, MPI_COMM_WORLD);
      std::vector<int> disp(static_cast<std::size_t>(NumberOfProcessors), 0);
      for (int r = 1; r < NumberOfProcessors; ++r) {
        disp[static_cast<std::size_t>(r)] =
            disp[static_cast<std::size_t>(r - 1)] + cnts[static_cast<std::size_t>(r - 1)];
      }
      std::vector<WinnerIdSwapPOD> all_sw(static_cast<std::size_t>(glb_sw));
      const MPI_Datatype sw_dt = enzo::mpi::contiguous_type<WinnerIdSwapPOD>();
      MPI_Allgatherv(loc_sw > 0 ? local_id_swaps.data() : nullptr, loc_sw, sw_dt, all_sw.data(),
                     cnts.data(), disp.data(), sw_dt, MPI_COMM_WORLD);
      for (const auto &sw : all_sw) {
        swapped_winner_map[sw.orig_winner_id] = sw;
      }
    }
  }
#endif

  // Physically delete every pre-merge local loser pointer and log exact discarded vs surviving IDs
  // with a single collective MPI_Allreduce keeping NumberOfActiveParticles rank-identical.
  std::int64_t local_deleted_cnt = 0;
  std::unordered_set<grid *> touched_grids;
  const FLOAT time_now = LevelArray[level]->GridData->ReturnTime();
  auto &store = RankParticleStore::instance();
  std::vector<enzo::mctp::CarrierLifecycleEvent> mctp_merge_events;

  for (const auto &lo : local_losers) {
    const auto pit = pre_merge_local_losers.find(lo.loser_id);
    if (pit == pre_merge_local_losers.end()) {
      continue;
    }
    ActiveParticleType *orig_loser = pit->second.first;
    grid *cg = pit->second.second;
    if (orig_loser == nullptr || cg == nullptr) {
      continue;
    }

    PINT final_survivor_id = lo.winner_id;
    PINT logged_deleted_id = lo.loser_id;
    const WinnerIdSwapPOD *retired_winner_snap = nullptr;
    const auto sw_it = swapped_winner_map.find(lo.winner_id);
    if (sw_it != swapped_winner_map.end()) {
      final_survivor_id = sw_it->second.final_survivor_id;
      if (lo.loser_id == final_survivor_id) {
        // Winner adopted this loser's older ID, so the discarded particle/ID is lo.winner_id!
        logged_deleted_id = lo.winner_id;
        retired_winner_snap = &sw_it->second;
      }
    }

    if (StarParticleTrueDeletion != FALSE) {
      DeletedParticleRecordPOD ledger{};
      ledger.id = logged_deleted_id;
      ledger.merged_into_id = final_survivor_id;
      if (retired_winner_snap != nullptr) {
        for (int d = 0; d < 3; ++d) {
          ledger.pos[d] = retired_winner_snap->orig_pos[d];
          ledger.vel[d] = retired_winner_snap->orig_vel[d];
        }
        ledger.particle_mass = retired_winner_snap->orig_code_mass;
        ledger.stellar_mass_msun = retired_winner_snap->orig_mass_msun;
        ledger.birth_time = retired_winner_snap->orig_birth_time;
        ledger.lifetime = retired_winner_snap->orig_lifetime;
        ledger.metallicity = retired_winner_snap->orig_metallicity;
        ledger.death_level = retired_winner_snap->orig_level;
      } else {
        const double mass_conv = compute_grid_code_mass_to_msun(cg);
        const Real code_m = static_cast<Real>(orig_loser->ReturnMass());
        for (int d = 0; d < 3; ++d) {
          ledger.pos[d] = orig_loser->ReturnPosition()[d];
          ledger.vel[d] = orig_loser->ReturnVelocity()[d];
        }
        ledger.particle_mass = code_m;
        ledger.stellar_mass_msun = static_cast<Real>(static_cast<double>(code_m) * mass_conv);
        ledger.birth_time = static_cast<Coord>(orig_loser->ReturnBirthTime());
        ledger.lifetime = orig_loser->ReturnDynamicalTime();
        ledger.metallicity = orig_loser->ReturnMetallicity();
        ledger.death_level = orig_loser->ReturnLevel();
      }
      ledger.death_time = time_now;
      ledger.death_cycle = static_cast<std::int32_t>(LevelCycleCount[0]);
      ledger.particle_type = encode_deleted_ap_particle_type(enabled_type_id);
      ledger.reason = static_cast<std::uint8_t>(ParticleDeletionReason::kMergedSink);
      store.record_deleted_particle(ledger);
    }

    auto &ap_list = cg->ReturnActiveParticles();
    for (int k = 0; k < ap_list.size(); ++k) {
      if (ap_list[k] == orig_loser) {
        ap_list.erase(k);
        ++local_deleted_cnt;
        touched_grids.insert(cg);
        break;
      }
    }
    if (enzo::mctp::IsBaryonCycleActive() && logged_deleted_id >= 0 && final_survivor_id >= 0 &&
        logged_deleted_id != final_survivor_id) {
      enzo::mctp::CarrierLifecycleEvent mev{};
      mev.carrier_type = enzo::mctp::MCTracerCarrierType::kActiveParticle;
      mev.carrier_id = logged_deleted_id;
      mev.merged_into_id = final_survivor_id;
      mev.force_release_to_gas = false;
      mctp_merge_events.push_back(mev);
    }
  }

  if (enzo::mctp::IsBaryonCycleActive()) {
    if (enzo::mctp::HandleCarrierRemovalsAndMergers(LevelArray, mctp_merge_events, time_now) ==
        FAIL) {
      return FAIL;
    }
  }

  for (grid *g : touched_grids) {
    g->CorrectActiveParticleCounts();
    g->ReallocateActiveParticleAcceleration();
  }

  std::int64_t global_deleted_cnt = local_deleted_cnt;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_deleted_cnt, &global_deleted_cnt, 1, enzo::mpi_type<std::int64_t>(),
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (global_deleted_cnt > 0) {
    NumberOfActiveParticles =
        std::max(0, NumberOfActiveParticles - static_cast<int>(global_deleted_cnt));
    NumberOfDeletedParticles += static_cast<PINT>(global_deleted_cnt);
  }

  // Relocate any merged survivor whose COM shifted into a neighboring grid on `level`.
  return relocate_moved_on_level(LevelArray, level, enabled_type_id);
}

int RankActiveParticleTable::double_fof_merge(
    LevelHierarchyEntry *LevelArray[], int level, int enabled_type_id, Real linking_length,
    const std::function<void(ActiveParticleType *, ActiveParticleType *)> &merge_pair) {
  if (run_single_fof_pass(LevelArray, level, enabled_type_id, linking_length, merge_pair) == FAIL) {
    return FAIL;
  }
  return run_single_fof_pass(LevelArray, level, enabled_type_id, linking_length, merge_pair);
}

}  // namespace enzo::particles
