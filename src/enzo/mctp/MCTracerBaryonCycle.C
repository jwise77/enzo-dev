/***********************************************************************
/
/  MONTE CARLO TRACER PARTICLE BARYONIC MASS-CYCLE ENGINE
/
/  PURPOSE:
/    Implements single-source stochastic baryonic exchange primitives
/    between Eulerian leaf gas cells, Star / RankParticleStore particles,
/    and ActiveParticle carriers across 1D/2D/3D AMR and multi-rank MPI.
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
#include <map>
#include <mutex>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoFormat.h"
#include "EnzoMpiTags.h"
#include "EnzoTraits.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "ActiveParticle.h"
#include "mctp/MCTracerBaryonCycle.h"
#include "mctp/RankMCTracerStore.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"

namespace enzo::mctp {

namespace {

struct PendingStarBatch {
  int num_newborn = 0;
  std::vector<LocalCellSinkClaim> captures;
  std::vector<LocalStencilSourceEvent> releases;
  std::vector<LocalSameGridMerger> mergers;
};

struct PendingAPBatch {
  int old_num_ap = 0;
  int num_newborn = 0;
  std::vector<LocalCellSinkClaim> captures;
  std::vector<LocalStencilSourceEvent> releases;
};

std::mutex g_pending_baryon_mtx;
std::unordered_map<grid *, PendingStarBatch> g_pending_star_batches;
std::unordered_map<grid *, PendingAPBatch> g_pending_ap_batches;

inline void stamp_last_star_time(GridMCTracerBucket &b, std::size_t idx, int num_attrs,
                                 Coord time_now) noexcept {
  if (MCTracerParams.RecordHistory >= 3 && num_attrs > kMCAttrLastStarTime &&
      idx < b.attr[kMCAttrLastStarTime].size()) {
    b.attr[kMCAttrLastStarTime][idx] = static_cast<Real>(time_now);
  }
}

inline void stamp_wire_last_star_time(MCTracerWirePOD &w, int num_attrs, Coord time_now) noexcept {
  if (MCTracerParams.RecordHistory >= 3 && num_attrs > kMCAttrLastStarTime) {
    w.attr[kMCAttrLastStarTime] = static_cast<Real>(time_now);
  }
}

void build_manhattan_stencil_cells(grid *g, const int center_ijk[3], int dist_rad, int dist_step,
                                   std::vector<int> &cells_out) {
  cells_out.clear();
  if (g == nullptr) {
    return;
  }
  const int grank = std::clamp(g->GetGridRank(), 1, 3);
  const int nx = g->GetGridDimension(0);
  const int ny = (grank >= 2) ? g->GetGridDimension(1) : 1;
  const int nz = (grank >= 3) ? g->GetGridDimension(2) : 1;
  const int gs0 = g->GetGridStartIndex(0);
  const int ge0 = g->GetGridEndIndex(0);
  const int gs1 = (grank >= 2) ? g->GetGridStartIndex(1) : 0;
  const int ge1 = (grank >= 2) ? g->GetGridEndIndex(1) : 0;
  const int gs2 = (grank >= 3) ? g->GetGridStartIndex(2) : 0;
  const int ge2 = (grank >= 3) ? g->GetGridEndIndex(2) : 0;

  const int rad = std::max(0, dist_rad);
  const int max_step = std::max(0, dist_step);
  const int rx = rad;
  const int ry = (grank >= 2) ? rad : 0;
  const int rz = (grank >= 3) ? rad : 0;

  // Match star_feedback2 boundary-clamped stencil center when rad > 0.
  int ci = std::clamp(center_ijk[0], gs0, ge0);
  int cj = (grank >= 2) ? std::clamp(center_ijk[1], gs1, ge1) : 0;
  int ck = (grank >= 3) ? std::clamp(center_ijk[2], gs2, ge2) : 0;
  if (rad > 0) {
    if (gs0 + rx <= ge0 - rx) {
      ci = std::clamp(ci, gs0 + rx, ge0 - rx);
    }
    if (grank >= 2 && gs1 + ry <= ge1 - ry) {
      cj = std::clamp(cj, gs1 + ry, ge1 - ry);
    }
    if (grank >= 3 && gs2 + rz <= ge2 - rz) {
      ck = std::clamp(ck, gs2 + rz, ge2 - rz);
    }
  }

  for (int dk = -rz; dk <= rz; ++dk) {
    const int kk = ck + dk;
    if (kk < 0 || kk >= nz) {
      continue;
    }
    for (int dj = -ry; dj <= ry; ++dj) {
      const int jj = cj + dj;
      if (jj < 0 || jj >= ny) {
        continue;
      }
      for (int di = -rx; di <= rx; ++di) {
        const int ii = ci + di;
        if (ii < 0 || ii >= nx) {
          continue;
        }
        if (std::abs(di) + std::abs(dj) + std::abs(dk) <= max_step) {
          cells_out.push_back((kk * ny + jj) * nx + ii);
        }
      }
    }
  }
  if (cells_out.empty()) {
    cells_out.push_back((ck * ny + cj) * nx + ci);
  }
}

void execute_local_grid_captures(grid *g, MCTracerCarrierType carrier_type,
                                 const std::vector<LocalCellSinkClaim> &claims, int level,
                                 int cycle) {
  if (g == nullptr || claims.empty()) {
    return;
  }
  auto &store = RankMCTracerStore::instance();
  GridMCTracerBucket *b = store.find_bucket(g);
  if (b == nullptr || b->empty()) {
    return;
  }

  // Group resolved claims by cell_idx.
  std::unordered_map<int, std::vector<std::size_t>> cell_to_claims;
  for (std::size_t ci = 0; ci < claims.size(); ++ci) {
    const auto &cl = claims[ci];
    if (cl.cell_idx >= 0 && cl.existing_carrier_id >= 0 && cl.rho_pre > static_cast<Real>(0) &&
        cl.drained_drho > static_cast<Real>(0)) {
      cell_to_claims[cl.cell_idx].push_back(ci);
    }
  }
  if (cell_to_claims.empty()) {
    return;
  }

  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);
  const int num_attrs = store.num_attrs();
  const Coord time_now = g->ReturnTime();
  const std::size_t n = b->size();
  bool captured_any = false;

  for (std::size_t idx = 0; idx < n; ++idx) {
    if (b->carrier_type[idx] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
      continue;
    }
    auto it = cell_to_claims.find(b->cell_idx[idx]);
    if (it == cell_to_claims.end()) {
      continue;
    }
    const auto &clist = it->second;
    Real rho_pre = static_cast<Real>(0);
    Real sum_drho = static_cast<Real>(0);
    for (std::size_t ci : clist) {
      rho_pre = std::max(rho_pre, claims[ci].rho_pre);
      sum_drho += claims[ci].drained_drho;
    }
    const Real denom = std::max(rho_pre, sum_drho);
    if (!(denom > static_cast<Real>(0)) || !(sum_drho > static_cast<Real>(0))) {
      continue;
    }
    const Real thresh =
        mctp_uniform01(seed64, b->unique_id[idx], cycle, level, kMCStreamBaryonSink) * denom;
    if (thresh >= sum_drho) {
      continue;
    }
    Real accum = static_cast<Real>(0);
    std::size_t picked = clist.back();
    for (std::size_t ci : clist) {
      accum += claims[ci].drained_drho;
      if (thresh < accum) {
        picked = ci;
        break;
      }
    }
    const auto &win = claims[picked];
    b->carrier_type[idx] = static_cast<std::uint8_t>(carrier_type);
    b->carrier_id[idx] = win.existing_carrier_id;
    b->cell_idx[idx] = -1;
    b->old_level[idx] = static_cast<std::int16_t>(level);
    for (int d = 0; d < 3; ++d) {
      b->pos[d][idx] = win.carrier_pos[d];
    }
    b->exchange_count[idx] += 1;
    if (idx < b->accretion_count.size()) {
      b->accretion_count[idx] += 1;
    }
    stamp_last_star_time(*b, idx, num_attrs, time_now);
    captured_any = true;
  }

  if (captured_any) {
    store.note_carrier_tracers_present();
  }
}

void execute_local_grid_releases(grid *g, MCTracerCarrierType carrier_type,
                                 const std::vector<LocalStencilSourceEvent> &releases, int level,
                                 int cycle, PINT &spawn_uid_cursor) {
  if (g == nullptr || releases.empty()) {
    return;
  }
  auto &store = RankMCTracerStore::instance();
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);
  const int num_attrs = store.num_attrs();
  const Coord time_now = g->ReturnTime();
  std::vector<int> stencil_cells;

  for (std::size_t ei = 0; ei < releases.size(); ++ei) {
    const auto &ev = releases[ei];
    if (ev.existing_carrier_id < 0) {
      continue;
    }
    const bool has_mass_rel =
        (ev.pre_mass > static_cast<Real>(0) && ev.ejected_mass > static_cast<Real>(0));
    const int n_spawn = std::max(0, ev.spawn_supernova_count);
    if (!has_mass_rel && n_spawn == 0) {
      continue;
    }

    build_manhattan_stencil_cells(g, ev.center_ijk, ev.dist_rad, ev.dist_step, stencil_cells);
    const int ncells = static_cast<int>(stencil_cells.size());
    if (ncells <= 0) {
      continue;
    }

    GridMCTracerBucket *b = store.find_bucket(g);
    if (has_mass_rel && b != nullptr && !b->empty()) {
      const Real p_rel = std::min(static_cast<Real>(1), ev.ejected_mass / ev.pre_mass);
      const std::size_t n = b->size();
      for (std::size_t idx = 0; idx < n; ++idx) {
        if (b->carrier_type[idx] != static_cast<std::uint8_t>(carrier_type) ||
            b->carrier_id[idx] != ev.existing_carrier_id) {
          continue;
        }
        const std::uint32_t draw_base = static_cast<std::uint32_t>(ei * 2u);
        const Real u_rel = mctp_uniform01(seed64, b->unique_id[idx], cycle, level,
                                          kMCStreamBaryonSource, draw_base);
        if (u_rel >= p_rel) {
          continue;
        }
        const Real u_cell = mctp_uniform01(seed64, b->unique_id[idx], cycle, level,
                                           kMCStreamBaryonPlace, draw_base + 1u);
        int pick = static_cast<int>(u_cell * static_cast<Real>(ncells));
        pick = std::clamp(pick, 0, ncells - 1);
        const int dst_c = stencil_cells[static_cast<std::size_t>(pick)];
        Coord cpos[3];
        store.resolve_cell_center(g, dst_c, cpos);

        b->carrier_type[idx] = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
        b->carrier_id[idx] = -1;
        b->cell_idx[idx] = dst_c;
        b->old_level[idx] = static_cast<std::int16_t>(level);
        for (int d = 0; d < 3; ++d) {
          b->pos[d][idx] = cpos[d];
        }
        b->exchange_count[idx] += 1;
        if (idx < b->ejection_count.size()) {
          b->ejection_count[idx] += 1;
        }
        stamp_last_star_time(*b, idx, num_attrs, time_now);
      }
    }

    if (n_spawn > 0) {
      GridMCTracerBucket &sb = store.get_or_create_bucket(g);
      sb.reserve(sb.size() + static_cast<std::size_t>(n_spawn), num_attrs);
      const Real pkt_mass =
          (ev.ejected_code_mass > 0.0)
              ? static_cast<Real>(ev.ejected_code_mass / static_cast<double>(n_spawn))
              : static_cast<Real>(0);
      for (int s = 0; s < n_spawn; ++s) {
        const PINT uid = spawn_uid_cursor++;
        const Real u_cell = mctp_uniform01(seed64, uid, cycle, level, kMCStreamBaryonPlace, 1u);
        int pick = static_cast<int>(u_cell * static_cast<Real>(ncells));
        pick = std::clamp(pick, 0, ncells - 1);
        const int dst_c = stencil_cells[static_cast<std::size_t>(pick)];
        Coord cpos[3];
        store.resolve_cell_center(g, dst_c, cpos);

        MCTracerWirePOD w{};
        w.unique_id = uid;
        w.group_id = ev.existing_carrier_id;
        w.carrier_id = -1;
        for (int d = 0; d < 3; ++d) {
          w.pos[d] = cpos[d];
          w.initial_pos[d] = cpos[d];
        }
        w.creation_time = time_now;
        w.mass = pkt_mass;
        for (int a = 0; a < kMaxMCTracerAttrs; ++a) {
          w.attr[a] = static_cast<Real>(0);
        }
        stamp_wire_last_star_time(w, num_attrs, time_now);
        w.exchange_count = 0;
        w.accretion_count = 0;
        w.ejection_count = 1;
        w.dst_grid_order_idx = -1;
        w.dst_level = level;
        w.dst_cell_idx = dst_c;
        w.old_level = static_cast<std::int16_t>(level);
        w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
        w.flags = kMCFlagNone;
        sb.append_wire(w, num_attrs);
      }
    }
  }
}

int find_finest_leaf_for_point(const enzo::particles::HierarchyAABBIndex &aabb, int min_lvl,
                               int max_lvl, const Coord pos[3], int &out_lvl, int &out_leaf_idx,
                               std::vector<int> &cand_scratch) {
  out_lvl = -1;
  out_leaf_idx = -1;
  const int ndim = aabb.rank_ndim();
  for (int l = max_lvl; l >= min_lvl; --l) {
    if (l < 0 || l >= MAX_DEPTH_OF_HIERARCHY || aabb.num_grids_on_level(l) <= 0) {
      continue;
    }
    cand_scratch.clear();
    const Coord tiny_r = static_cast<Coord>(1.0e-6) * aabb.level_cell_width(l);
    aabb.query_overlapping_grids(l, pos, tiny_r, /*include_ghost_reach=*/false, cand_scratch);
    const auto &leaves = aabb.level_leaves(l);
    for (int li : cand_scratch) {
      const auto &lf = leaves[static_cast<std::size_t>(li)];
      bool inside = true;
      for (int d = 0; d < ndim && d < 3; ++d) {
        if (pos[d] < lf.left_edge[d] || pos[d] >= lf.right_edge[d]) {
          if (!(pos[d] == DomainRightEdge[d] && lf.right_edge[d] == DomainRightEdge[d])) {
            inside = false;
            break;
          }
        }
      }
      if (inside) {
        out_lvl = l;
        out_leaf_idx = li;
        return SUCCESS;
      }
    }
  }
  return FAIL;
}

PINT allocate_level_spawn_uids_collective(PINT local_spawn_total, int &glb_any_spawn_out) {
  int loc_any = (local_spawn_total > 0) ? 1 : 0;
  glb_any_spawn_out = loc_any;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_any, &glb_any_spawn_out, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  return (glb_any_spawn_out != 0)
             ? RankMCTracerStore::instance().allocate_unique_ids_collective(local_spawn_total)
             : 0;
}

void bind_pending_newborn_ids(const std::vector<PINT> &newborn_ids,
                              std::vector<LocalCellSinkClaim> &captures,
                              std::vector<LocalStencilSourceEvent> &releases) noexcept {
  const int n_nb = static_cast<int>(newborn_ids.size());
  for (auto &cl : captures) {
    if (cl.existing_carrier_id < 0 && cl.newborn_ordinal >= 0 && cl.newborn_ordinal < n_nb) {
      cl.existing_carrier_id = newborn_ids[static_cast<std::size_t>(cl.newborn_ordinal)];
    }
  }
  for (auto &rel : releases) {
    if (rel.existing_carrier_id < 0 && rel.newborn_ordinal >= 0 && rel.newborn_ordinal < n_nb) {
      rel.existing_carrier_id = newborn_ids[static_cast<std::size_t>(rel.newborn_ordinal)];
    }
  }
}

}  // namespace

bool IsBaryonCycleActive() noexcept {
  return MCTracerParams.Enabled != FALSE && MCTracerParams.StarCoupling != FALSE;
}

void ClearPendingBaryonCycleQueues() noexcept {
  std::lock_guard<std::mutex> lk(g_pending_baryon_mtx);
  g_pending_star_batches.clear();
  g_pending_ap_batches.clear();
}

void CaptureSingleCellTracersImmediate(grid *g, int cell_idx, Real rho_pre, Real drained_drho,
                                       MCTracerCarrierType carrier_type, PINT carrier_id,
                                       const Coord carrier_pos[3], int level, int cycle) {
  if (!IsBaryonCycleActive() || g == nullptr || cell_idx < 0 || carrier_id < 0 ||
      !(rho_pre > static_cast<Real>(0)) || !(drained_drho > static_cast<Real>(0))) {
    return;
  }
  LocalCellSinkClaim cl{};
  cl.cell_idx = cell_idx;
  cl.rho_pre = rho_pre;
  cl.drained_drho = drained_drho;
  cl.existing_carrier_id = carrier_id;
  for (int d = 0; d < 3; ++d) {
    cl.carrier_pos[d] = carrier_pos[d];
  }
  std::vector<LocalCellSinkClaim> vec(1, cl);
  execute_local_grid_captures(g, carrier_type, vec, level, cycle);
}

void RecordPendingGridStarEvents(grid *g, int num_newborn,
                                 std::vector<LocalCellSinkClaim> &&captures,
                                 std::vector<LocalStencilSourceEvent> &&releases,
                                 std::vector<LocalSameGridMerger> &&mergers) {
  if (!IsBaryonCycleActive() || g == nullptr) {
    return;
  }
  if (num_newborn <= 0 && captures.empty() && releases.empty() && mergers.empty()) {
    return;
  }
  std::lock_guard<std::mutex> lk(g_pending_baryon_mtx);
  PendingStarBatch &dst = g_pending_star_batches[g];
  dst.num_newborn = num_newborn;
  dst.captures = std::move(captures);
  dst.releases = std::move(releases);
  dst.mergers = std::move(mergers);
}

void RecordPendingGridActiveParticleEvents(grid *g, int old_num_ap, int num_newborn,
                                           std::vector<LocalCellSinkClaim> &&captures,
                                           std::vector<LocalStencilSourceEvent> &&releases) {
  if (!IsBaryonCycleActive() || g == nullptr) {
    return;
  }
  if (num_newborn <= 0 && captures.empty() && releases.empty()) {
    return;
  }
  std::lock_guard<std::mutex> lk(g_pending_baryon_mtx);
  PendingAPBatch &dst = g_pending_ap_batches[g];
  dst.old_num_ap = old_num_ap;
  dst.num_newborn = num_newborn;
  dst.captures = std::move(captures);
  dst.releases = std::move(releases);
}

int FlushPendingLevelStarEvents(LevelHierarchyEntry *LevelArray[], int level, int cycle) {
  if (!IsBaryonCycleActive() || LevelArray == nullptr || level < 0 ||
      level >= MAX_DEPTH_OF_HIERARCHY) {
    return SUCCESS;
  }

  std::vector<std::pair<grid *, PendingStarBatch>> level_batches;
  PINT local_spawn_total = 0;
  {
    std::lock_guard<std::mutex> lk(g_pending_baryon_mtx);
    for (LevelHierarchyEntry *tmp = LevelArray[level]; tmp != nullptr;
         tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      auto it = g_pending_star_batches.find(g);
      if (it != g_pending_star_batches.end()) {
        for (const auto &rel : it->second.releases) {
          local_spawn_total += static_cast<PINT>(std::max(0, rel.spawn_supernova_count));
        }
        level_batches.emplace_back(g, std::move(it->second));
        g_pending_star_batches.erase(it);
      }
    }
  }

  auto &store = RankMCTracerStore::instance();
  int glb_any_spawn = 0;
  PINT spawn_uid_cursor = allocate_level_spawn_uids_collective(local_spawn_total, glb_any_spawn);

  auto &pstore = enzo::particles::RankParticleStore::instance();
  const bool store_ok = pstore.is_initialized();

  for (auto &gb : level_batches) {
    grid *g = gb.first;
    PendingStarBatch &batch = gb.second;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }

    // Resolve newborn_ordinal -> newly assigned permanent PINT ID at tail of g's particle slice.
    std::vector<PINT> newborn_ids;
    if (batch.num_newborn > 0) {
      newborn_ids.assign(static_cast<std::size_t>(batch.num_newborn), PINT(-1));
      const int np = g->ReturnNumberOfParticles();
      const int base_idx = np - batch.num_newborn;
      if (base_idx >= 0) {
        if (store_ok && g->IsStoreBackedParticleSlice()) {
          const auto hv = pstore.host_view();
          const int sb = g->GetParticleSliceBegin();
          if (hv.id != nullptr && sb >= 0 && sb + np <= pstore.num_particles()) {
            for (int i = 0; i < batch.num_newborn; ++i) {
              newborn_ids[static_cast<std::size_t>(i)] = hv.id[sb + base_idx + i];
            }
          }
        } else {
          g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
          for (int i = 0; i < batch.num_newborn; ++i) {
            newborn_ids[static_cast<std::size_t>(i)] = g->GetParticleNumberAt(base_idx + i);
          }
        }
      }
    }
    bind_pending_newborn_ids(newborn_ids, batch.captures, batch.releases);

    // 1. Same-grid local sink mergers (e.g. star_maker8 / star_maker9 / sink_maker).
    if (!batch.mergers.empty()) {
      GridMCTracerBucket *b = store.find_bucket(g);
      if (b != nullptr && !b->empty()) {
        std::unordered_map<PINT, LocalSameGridMerger> merge_map;
        for (const auto &m : batch.mergers) {
          if (m.loser_id >= 0 && m.winner_id >= 0 && m.loser_id != m.winner_id) {
            merge_map[m.loser_id] = m;
          }
        }
        const Coord time_now = g->ReturnTime();
        const int num_attrs = store.num_attrs();
        for (std::size_t idx = 0; idx < b->size(); ++idx) {
          if (b->carrier_type[idx] ==
              static_cast<std::uint8_t>(MCTracerCarrierType::kStarParticle)) {
            auto mit = merge_map.find(b->carrier_id[idx]);
            if (mit != merge_map.end()) {
              b->carrier_id[idx] = mit->second.winner_id;
              for (int d = 0; d < 3; ++d) {
                b->pos[d][idx] = mit->second.winner_pos[d];
              }
              b->exchange_count[idx] += 1;
              stamp_last_star_time(*b, idx, num_attrs, time_now);
            }
          }
        }
      }
    }

    // 2. Single-cell formation & local sink accretion captures.
    execute_local_grid_captures(g, MCTracerCarrierType::kStarParticle, batch.captures, level,
                                cycle);

    // 3. Single-grid Manhattan-stencil stellar mass-return releases (+ optional SN spawning).
    execute_local_grid_releases(g, MCTracerCarrierType::kStarParticle, batch.releases, level, cycle,
                                spawn_uid_cursor);
  }

  if (glb_any_spawn != 0) {
    return store.sync_remote_grid_counts(LevelArray, level);
  }
  return SUCCESS;
}

int FlushPendingLevelActiveParticleEvents(LevelHierarchyEntry *LevelArray[], int level, int cycle) {
  if (!IsBaryonCycleActive() || LevelArray == nullptr || level < 0 ||
      level >= MAX_DEPTH_OF_HIERARCHY) {
    return SUCCESS;
  }

  std::vector<std::pair<grid *, PendingAPBatch>> level_batches;
  PINT local_spawn_total = 0;
  {
    std::lock_guard<std::mutex> lk(g_pending_baryon_mtx);
    for (LevelHierarchyEntry *tmp = LevelArray[level]; tmp != nullptr;
         tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      auto it = g_pending_ap_batches.find(g);
      if (it != g_pending_ap_batches.end()) {
        for (const auto &rel : it->second.releases) {
          local_spawn_total += static_cast<PINT>(std::max(0, rel.spawn_supernova_count));
        }
        level_batches.emplace_back(g, std::move(it->second));
        g_pending_ap_batches.erase(it);
      }
    }
  }

  auto &store = RankMCTracerStore::instance();
  int glb_any_spawn = 0;
  PINT spawn_uid_cursor = allocate_level_spawn_uids_collective(local_spawn_total, glb_any_spawn);

  for (auto &gb : level_batches) {
    grid *g = gb.first;
    PendingAPBatch &batch = gb.second;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }

    std::vector<PINT> newborn_ids;
    if (batch.num_newborn > 0) {
      newborn_ids.assign(static_cast<std::size_t>(batch.num_newborn), PINT(-1));
      auto &ap_list = g->ReturnActiveParticles();
      const int nap = ap_list.size();
      for (int i = 0; i < batch.num_newborn; ++i) {
        const int slot = batch.old_num_ap + i;
        if (slot >= 0 && slot < nap && ap_list[slot] != nullptr) {
          newborn_ids[static_cast<std::size_t>(i)] = ap_list[slot]->ReturnID();
        }
      }
    }
    bind_pending_newborn_ids(newborn_ids, batch.captures, batch.releases);

    execute_local_grid_captures(g, MCTracerCarrierType::kActiveParticle, batch.captures, level,
                                cycle);
    execute_local_grid_releases(g, MCTracerCarrierType::kActiveParticle, batch.releases, level,
                                cycle, spawn_uid_cursor);
  }

  if (glb_any_spawn != 0) {
    return store.sync_remote_grid_counts(LevelArray, level);
  }
  return SUCCESS;
}

void ReleaseExplicitCellListTracers(grid *g, const LocalExplicitCellSourceEvent &ev, int level,
                                    int cycle) {
  if (!IsBaryonCycleActive() || g == nullptr || ev.carrier_id < 0 || ev.target_cells.empty() ||
      !(ev.pre_mass > static_cast<Real>(0)) || !(ev.ejected_mass > static_cast<Real>(0))) {
    return;
  }
  auto &store = RankMCTracerStore::instance();
  GridMCTracerBucket *b = store.find_bucket(g);
  if (b == nullptr || b->empty()) {
    return;
  }
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);
  const Real p_rel = std::min(static_cast<Real>(1), ev.ejected_mass / ev.pre_mass);
  const int ncells = static_cast<int>(ev.target_cells.size());
  const int num_attrs = store.num_attrs();
  const Coord time_now = g->ReturnTime();
  const std::size_t n = b->size();

  for (std::size_t idx = 0; idx < n; ++idx) {
    if (b->carrier_type[idx] != static_cast<std::uint8_t>(ev.carrier_type) ||
        b->carrier_id[idx] != ev.carrier_id) {
      continue;
    }
    const Real u_rel =
        mctp_uniform01(seed64, b->unique_id[idx], cycle, level, kMCStreamBaryonSource, 0u);
    if (u_rel >= p_rel) {
      continue;
    }
    const Real u_cell =
        mctp_uniform01(seed64, b->unique_id[idx], cycle, level, kMCStreamBaryonPlace, 1u);
    int pick = static_cast<int>(u_cell * static_cast<Real>(ncells));
    pick = std::clamp(pick, 0, ncells - 1);
    const int dst_c = ev.target_cells[static_cast<std::size_t>(pick)];
    Coord cpos[3];
    store.resolve_cell_center(g, dst_c, cpos);

    b->carrier_type[idx] = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
    b->carrier_id[idx] = -1;
    b->cell_idx[idx] = dst_c;
    b->old_level[idx] = static_cast<std::int16_t>(level);
    for (int d = 0; d < 3; ++d) {
      b->pos[d][idx] = cpos[d];
    }
    b->exchange_count[idx] += 1;
    if (idx < b->ejection_count.size()) {
      b->ejection_count[idx] += 1;
    }
    stamp_last_star_time(*b, idx, num_attrs, time_now);
  }
}

int ExecuteDistributedSinkCaptures(LevelHierarchyEntry *LevelArray[], int call_level,
                                   const std::vector<DistributedCellSinkEvent> &cell_events,
                                   const std::vector<DistributedCellClaimSlice> &claim_slices,
                                   int cycle) {
  if (!IsBaryonCycleActive() || LevelArray == nullptr) {
    return SUCCESS;
  }

  int loc_has_events = cell_events.empty() ? 0 : 1;
  int glb_has_events = loc_has_events;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_has_events, &glb_has_events, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_has_events == 0) {
    return SUCCESS;
  }

  auto &store = RankMCTracerStore::instance();
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);
  const int num_attrs = store.num_attrs();

  // Group cell_events by grid* so each bucket is scanned once.
  std::unordered_map<grid *, std::unordered_map<int, std::size_t>> grid_cell_map;
  for (std::size_t ei = 0; ei < cell_events.size(); ++ei) {
    const auto &ev = cell_events[ei];
    if (ev.grid_ptr != nullptr && ev.cell_idx >= 0 && ev.claim_end > ev.claim_begin &&
        ev.rho_pre > static_cast<Real>(0)) {
      grid_cell_map[ev.grid_ptr][ev.cell_idx] = ei;
    }
  }

  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> arrived_local;

  for (const auto &gkv : grid_cell_map) {
    grid *g = gkv.first;
    GridMCTracerBucket *b = store.find_bucket(g);
    if (b == nullptr || b->empty()) {
      continue;
    }
    const auto &cmap = gkv.second;
    const Coord time_now = g->ReturnTime();

    std::size_t idx = 0;
    while (idx < b->size()) {
      if (b->carrier_type[idx] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        ++idx;
        continue;
      }
      auto cit = cmap.find(b->cell_idx[idx]);
      if (cit == cmap.end()) {
        ++idx;
        continue;
      }
      const DistributedCellSinkEvent &ev = cell_events[cit->second];
      Real sum_drho = static_cast<Real>(0);
      for (std::size_t k = ev.claim_begin; k < ev.claim_end; ++k) {
        sum_drho += std::max(static_cast<Real>(0), claim_slices[k].drained_drho);
      }
      const Real denom = std::max(ev.rho_pre, sum_drho);
      if (!(denom > static_cast<Real>(0)) || !(sum_drho > static_cast<Real>(0))) {
        ++idx;
        continue;
      }
      const Real thresh =
          mctp_uniform01(seed64, b->unique_id[idx], cycle, ev.level, kMCStreamBaryonSink) * denom;
      if (thresh >= sum_drho) {
        ++idx;
        continue;
      }

      Real accum = static_cast<Real>(0);
      std::size_t picked = ev.claim_end - 1;
      for (std::size_t k = ev.claim_begin; k < ev.claim_end; ++k) {
        accum += std::max(static_cast<Real>(0), claim_slices[k].drained_drho);
        if (thresh < accum) {
          picked = k;
          break;
        }
      }

      const DistributedCellClaimSlice &win = claim_slices[picked];
      MCTracerWirePOD w = b->extract_wire(idx, num_attrs);
      w.carrier_type = static_cast<std::uint8_t>((win.is_active_particle != 0u)
                                                     ? MCTracerCarrierType::kActiveParticle
                                                     : MCTracerCarrierType::kStarParticle);
      w.carrier_id = win.sink_id;
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = win.sink_pos[d];
      }
      w.dst_cell_idx = -1;
      w.exchange_count += 1;
      w.accretion_count += 1;
      stamp_wire_last_star_time(w, num_attrs, time_now);

      if (win.home_rank == MyProcessorNumber) {
        arrived_local.push_back(w);
      } else {
        peer_sends[win.home_rank].push_back(w);
      }
      b->erase_swap(idx, num_attrs);
    }
  }

  int loc_cap = (!arrived_local.empty() || !peer_sends.empty()) ? 1 : 0;
  int glb_cap = loc_cap;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_cap, &glb_cap, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_cap == 0) {
    return SUCCESS;
  }
  store.note_carrier_tracers_present();

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
        peer_sends, enzo::mpi::Tag::kMCTracerSinkCaptureNbx, MPI_COMM_WORLD, arrived_local);
  }
#endif

  if (!arrived_local.empty()) {
    // Stage arrived captured tracers onto any owned grid on call_level (or root), then let
    // reconcile_carrier_locations place every tracer onto its carrier's exact owning grid!
    grid *stage_grid = nullptr;
    for (int lvl = std::max(0, call_level); lvl < MAX_DEPTH_OF_HIERARCHY && stage_grid == nullptr;
         ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        if (tmp->GridData != nullptr &&
            tmp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          stage_grid = tmp->GridData;
          break;
        }
      }
    }
    for (int lvl = 0; lvl < std::max(0, call_level) && stage_grid == nullptr; ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        if (tmp->GridData != nullptr &&
            tmp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          stage_grid = tmp->GridData;
          break;
        }
      }
    }
    if (stage_grid != nullptr) {
      GridMCTracerBucket &sb = store.get_or_create_bucket(stage_grid);
      sb.reserve(sb.size() + arrived_local.size(), num_attrs);
      for (const MCTracerWirePOD &w : arrived_local) {
        sb.append_wire(w, num_attrs);
      }
    }
  }

  return store.reconcile_carrier_locations(LevelArray);
}

int ReleaseDistributedSphereTracers(LevelHierarchyEntry *LevelArray[], int call_level,
                                    const std::vector<SphereMassReturnEvent> &local_events,
                                    int cycle) {
  if (!IsBaryonCycleActive() || LevelArray == nullptr) {
    return SUCCESS;
  }

  int loc_has = local_events.empty() ? 0 : 1;
  int glb_has = loc_has;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_has, &glb_has, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_has == 0) {
    return SUCCESS;
  }

  auto &store = RankMCTracerStore::instance();
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, call_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const int max_pop = std::max(0, aabb.max_populated_level());
  const int num_attrs = store.num_attrs();
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);

  PINT local_spawn_total = 0;
  for (const auto &ev : local_events) {
    local_spawn_total += static_cast<PINT>(std::max(0, ev.spawn_supernova_count));
  }
  int loc_spawn_any = (local_spawn_total > 0) ? 1 : 0;
  int glb_spawn_any = loc_spawn_any;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_spawn_any, &glb_spawn_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  PINT spawn_uid_cursor =
      (glb_spawn_any != 0) ? store.allocate_unique_ids_collective(local_spawn_total) : 0;

  Coord dom_w[3] = {Coord(1), Coord(1), Coord(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < ndim && d < 3; ++d) {
    dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
    per[d] = (StarOverlapMode == 0) && IsDomainPeriodicAxis(d);
  }

  const Coord time_now = (LevelArray[std::max(0, call_level)] != nullptr &&
                          LevelArray[std::max(0, call_level)]->GridData != nullptr)
                             ? LevelArray[std::max(0, call_level)]->GridData->ReturnTime()
                             : Coord(0);

  // Build map from (carrier_type, source_id) -> event indices for local scan.
  struct SourceKey {
    std::uint8_t ctype;
    PINT sid;
    bool operator==(const SourceKey &o) const noexcept { return ctype == o.ctype && sid == o.sid; }
  };
  struct SourceKeyHash {
    std::size_t operator()(const SourceKey &k) const noexcept {
      return static_cast<std::size_t>(
          mctp_mix64(static_cast<std::uint64_t>(k.sid) ^
                     (static_cast<std::uint64_t>(k.ctype) * 0x517cc1b727220a95ULL)));
    }
  };
  std::unordered_map<SourceKey, std::size_t, SourceKeyHash> src_to_event;
  for (std::size_t ei = 0; ei < local_events.size(); ++ei) {
    const auto &ev = local_events[ei];
    if (ev.source_id >= 0 && ev.deposit_radius > static_cast<Real>(0)) {
      src_to_event[SourceKey{static_cast<std::uint8_t>(ev.carrier_type), ev.source_id}] = ei;
    }
  }

  std::vector<int> cand_scratch;
  auto sample_sphere_leaf_destination =
      [&](const SphereMassReturnEvent &ev, PINT uid, std::uint32_t draw_offset, int &dst_rank_out,
          int &dst_lvl_out, int &dst_ord_out, Coord dst_pos_out[3]) -> bool {
    const int l_lo = std::clamp(ev.min_level, 0, max_pop);
    const int l_hi = std::clamp(ev.max_level, l_lo, max_pop);
    const Coord r_dep = static_cast<Coord>(ev.deposit_radius);
    const double r_dep2 = static_cast<double>(r_dep) * static_cast<double>(r_dep);
    const Coord h_pad = aabb.level_cell_width(l_lo);
    const Coord box_half = r_dep + h_pad;

    for (std::uint32_t trial = 0; trial < 128u; ++trial) {
      Coord qpos[3] = {ev.pos[0], ev.pos[1], ev.pos[2]};
      bool in_dom = true;
      for (int d = 0; d < ndim && d < 3; ++d) {
        const Real u = mctp_uniform01(seed64, uid, cycle, call_level, kMCStreamBaryonPlace,
                                      draw_offset + trial * 3u + d + 1u);
        const Coord off =
            (static_cast<Coord>(2) * static_cast<Coord>(u) - static_cast<Coord>(1)) * box_half;
        qpos[d] = ev.pos[d] + off;
        if (per[d] && dom_w[d] > Coord(0)) {
          while (qpos[d] < DomainLeftEdge[d]) {
            qpos[d] += dom_w[d];
          }
          while (qpos[d] >= DomainRightEdge[d]) {
            qpos[d] -= dom_w[d];
          }
        } else if (qpos[d] < DomainLeftEdge[d] || qpos[d] >= DomainRightEdge[d]) {
          in_dom = false;
          break;
        }
      }
      if (!in_dom) {
        continue;
      }

      int hit_lvl = -1;
      int hit_li = -1;
      if (find_finest_leaf_for_point(aabb, l_lo, l_hi, qpos, hit_lvl, hit_li, cand_scratch) ==
          FAIL) {
        continue;
      }
      const auto &lf = aabb.level_leaves(hit_lvl)[static_cast<std::size_t>(hit_li)];
      // Compute leaf cell center x_c and accept iff ||x_c - ev.pos||_min <= r_dep.
      Coord c_center[3] = {Coord(0), Coord(0), Coord(0)};
      double r2_c = 0.0;
      for (int d = 0; d < ndim && d < 3; ++d) {
        const int act = lf.end_index[d] - lf.start_index[d] + 1;
        int ai = static_cast<int>(
            std::floor(static_cast<double>((qpos[d] - lf.left_edge[d]) / lf.dx[d])));
        ai = std::clamp(ai, 0, std::max(0, act - 1));
        c_center[d] =
            lf.left_edge[d] + (static_cast<Coord>(ai) + static_cast<Coord>(0.5)) * lf.dx[d];
        Coord dd = std::fabs(c_center[d] - ev.pos[d]);
        if (per[d] && dom_w[d] - dd < dd) {
          dd = dom_w[d] - dd;
        }
        r2_c += static_cast<double>(dd) * static_cast<double>(dd);
      }
      if (r2_c <= r_dep2) {
        dst_rank_out = lf.owner_proc;
        dst_lvl_out = hit_lvl;
        dst_ord_out = lf.level_order_idx;
        for (int d = 0; d < 3; ++d) {
          dst_pos_out[d] = c_center[d];
        }
        return true;
      }
    }

    // Fallback for sub-cell spheres: place into the finest leaf cell covering ev.pos itself.
    Coord clamped_pos[3] = {ev.pos[0], ev.pos[1], ev.pos[2]};
    for (int d = 0; d < ndim && d < 3; ++d) {
      if (per[d] && dom_w[d] > Coord(0)) {
        while (clamped_pos[d] < DomainLeftEdge[d]) {
          clamped_pos[d] += dom_w[d];
        }
        while (clamped_pos[d] >= DomainRightEdge[d]) {
          clamped_pos[d] -= dom_w[d];
        }
      } else {
        clamped_pos[d] = std::clamp(clamped_pos[d], DomainLeftEdge[d],
                                    DomainRightEdge[d] - static_cast<Coord>(1.0e-6) * dom_w[d]);
      }
    }
    int fb_lvl = -1;
    int fb_li = -1;
    if (find_finest_leaf_for_point(aabb, l_lo, l_hi, clamped_pos, fb_lvl, fb_li, cand_scratch) ==
        SUCCESS) {
      const auto &lf = aabb.level_leaves(fb_lvl)[static_cast<std::size_t>(fb_li)];
      dst_rank_out = lf.owner_proc;
      dst_lvl_out = fb_lvl;
      dst_ord_out = lf.level_order_idx;
      for (int d = 0; d < 3; ++d) {
        dst_pos_out[d] = clamped_pos[d];
      }
      return true;
    }
    return false;
  };

  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> arrived_local;

  // 1. Release bound tracers from local carriers with p_rel = min(1, ejected_mass / pre_mass).
  if (!src_to_event.empty()) {
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        grid *g = tmp->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        GridMCTracerBucket *b = store.find_bucket(g);
        if (b == nullptr || b->empty()) {
          continue;
        }
        std::size_t idx = 0;
        while (idx < b->size()) {
          if (b->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
            ++idx;
            continue;
          }
          auto eit = src_to_event.find(SourceKey{b->carrier_type[idx], b->carrier_id[idx]});
          if (eit == src_to_event.end()) {
            ++idx;
            continue;
          }
          const SphereMassReturnEvent &ev = local_events[eit->second];
          if (!(ev.pre_mass > 0.0) || !(ev.ejected_mass > 0.0)) {
            ++idx;
            continue;
          }
          const Real p_rel = static_cast<Real>(std::min(1.0, ev.ejected_mass / ev.pre_mass));
          const Real u_rel = mctp_uniform01(seed64, b->unique_id[idx], cycle, call_level,
                                            kMCStreamBaryonSource, 0u);
          if (u_rel >= p_rel) {
            ++idx;
            continue;
          }

          int dst_rank = MyProcessorNumber;
          int dst_lvl = lvl;
          int dst_ord = 0;
          Coord dst_pos[3] = {ev.pos[0], ev.pos[1], ev.pos[2]};
          if (!sample_sphere_leaf_destination(ev, b->unique_id[idx], 16u, dst_rank, dst_lvl,
                                              dst_ord, dst_pos)) {
            ++idx;
            continue;
          }

          MCTracerWirePOD w = b->extract_wire(idx, num_attrs);
          w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
          w.carrier_id = -1;
          for (int d = 0; d < 3; ++d) {
            w.pos[d] = dst_pos[d];
          }
          w.dst_level = dst_lvl;
          w.dst_grid_order_idx = dst_ord;
          w.old_level = static_cast<std::int16_t>(dst_lvl);
          w.dst_cell_idx = -1;
          w.exchange_count += 1;
          w.ejection_count += 1;
          stamp_wire_last_star_time(w, num_attrs, time_now);

          if (dst_rank == MyProcessorNumber) {
            arrived_local.push_back(w);
          } else {
            peer_sends[dst_rank].push_back(w);
          }
          b->erase_swap(idx, num_attrs);
        }
      }
    }
  }

  // 2. Optional newly spawned tagged-ejecta supernova tracers (GroupID = source_id).
  for (const auto &ev : local_events) {
    const int n_spawn = std::max(0, ev.spawn_supernova_count);
    if (n_spawn <= 0 || ev.source_id < 0 || !(ev.deposit_radius > static_cast<Real>(0))) {
      continue;
    }
    const Real pkt_mass =
        (ev.ejected_code_mass > 0.0)
            ? static_cast<Real>(ev.ejected_code_mass / static_cast<double>(n_spawn))
            : static_cast<Real>(0);
    for (int s = 0; s < n_spawn; ++s) {
      const PINT uid = spawn_uid_cursor++;
      int dst_rank = MyProcessorNumber;
      int dst_lvl = std::max(0, call_level);
      int dst_ord = 0;
      Coord dst_pos[3] = {ev.pos[0], ev.pos[1], ev.pos[2]};
      if (!sample_sphere_leaf_destination(ev, uid, 32u, dst_rank, dst_lvl, dst_ord, dst_pos)) {
        continue;
      }

      MCTracerWirePOD w{};
      w.unique_id = uid;
      w.group_id = ev.source_id;
      w.carrier_id = -1;
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = dst_pos[d];
        w.initial_pos[d] = dst_pos[d];
      }
      w.creation_time = time_now;
      w.mass = pkt_mass;
      for (int a = 0; a < kMaxMCTracerAttrs; ++a) {
        w.attr[a] = static_cast<Real>(0);
      }
      stamp_wire_last_star_time(w, num_attrs, time_now);
      w.exchange_count = 0;
      w.accretion_count = 0;
      w.ejection_count = 1;
      w.dst_level = dst_lvl;
      w.dst_grid_order_idx = dst_ord;
      w.dst_cell_idx = -1;
      w.old_level = static_cast<std::int16_t>(dst_lvl);
      w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
      w.flags = kMCFlagNone;

      if (dst_rank == MyProcessorNumber) {
        arrived_local.push_back(w);
      } else {
        peer_sends[dst_rank].push_back(w);
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_send = peer_sends.empty() ? 0 : 1;
    int glb_send = loc_send;
    MPI_Allreduce(&loc_send, &glb_send, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (glb_send != 0) {
      enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
          peer_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, arrived_local);
    }
  }
#endif

  if (!arrived_local.empty()) {
    std::vector<grid *> level_grids[MAX_DEPTH_OF_HIERARCHY];
    for (int lvl = 0; lvl <= max_pop; ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        level_grids[lvl].push_back(tmp->GridData);
      }
    }
    for (MCTracerWirePOD &w : arrived_local) {
      if (w.dst_level >= 0 && w.dst_level <= max_pop && w.dst_grid_order_idx >= 0 &&
          w.dst_grid_order_idx < static_cast<int>(level_grids[w.dst_level].size())) {
        grid *dg = level_grids[w.dst_level][static_cast<std::size_t>(w.dst_grid_order_idx)];
        if (dg != nullptr && dg->ReturnProcessorNumber() == MyProcessorNumber) {
          w.dst_cell_idx = store.resolve_active_cell_index(dg, w.pos);
          store.resolve_cell_center(dg, w.dst_cell_idx, w.pos);
          w.old_level = static_cast<std::int16_t>(w.dst_level);
          store.get_or_create_bucket(dg).append_wire(w, num_attrs);
        }
      }
    }
  }

  return store.sync_remote_grid_counts(LevelArray, std::max(0, call_level));
}

int HandleCarrierRemovalsAndMergers(LevelHierarchyEntry *LevelArray[],
                                    const std::vector<CarrierLifecycleEvent> &local_events,
                                    Coord event_time) {
  if (!IsBaryonCycleActive() || LevelArray == nullptr) {
    return SUCCESS;
  }

  int loc_has = local_events.empty() ? 0 : 1;
  int glb_has = loc_has;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_has, &glb_has, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_has == 0) {
    return SUCCESS;
  }

  auto &store = RankMCTracerStore::instance();
  int loc_carrier_tr = store.has_carrier_tracers_ever() ? 1 : 0;
  int glb_carrier_tr = loc_carrier_tr;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_carrier_tr, &glb_carrier_tr, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_carrier_tr == 0) {
    return SUCCESS;
  }

  struct LifecycleKey {
    std::uint8_t ctype;
    PINT cid;
    bool operator==(const LifecycleKey &o) const noexcept {
      return ctype == o.ctype && cid == o.cid;
    }
  };
  struct LifecycleKeyHash {
    std::size_t operator()(const LifecycleKey &k) const noexcept {
      return static_cast<std::size_t>(
          mctp_mix64(static_cast<std::uint64_t>(k.cid) ^
                     (static_cast<std::uint64_t>(k.ctype) * 0x9e3779b97f4a7c15ULL)));
    }
  };

  struct CarrierLifecycleWirePOD {
    PINT carrier_id;
    PINT merged_into_id;
    std::int32_t carrier_type;
    std::int32_t force_release;
  };
  static_assert(std::is_trivially_copyable_v<CarrierLifecycleWirePOD>);

  std::unordered_map<LifecycleKey, CarrierLifecycleEvent, LifecycleKeyHash> ev_map;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<CarrierLifecycleWirePOD> loc_wire;
    loc_wire.reserve(local_events.size());
    for (const auto &ev : local_events) {
      if (ev.carrier_id >= 0 && (ev.merged_into_id >= 0 || ev.force_release_to_gas)) {
        loc_wire.push_back(CarrierLifecycleWirePOD{ev.carrier_id, ev.merged_into_id,
                                                   static_cast<std::int32_t>(ev.carrier_type),
                                                   ev.force_release_to_gas ? 1 : 0});
      }
    }
    const int loc_nw = static_cast<int>(loc_wire.size());
    std::vector<int> rcounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_nw, 1, MPI_INT, rcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    int tot_nw = 0;
    std::vector<int> rdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    for (int r = 0; r < NumberOfProcessors; ++r) {
      rdispls[static_cast<std::size_t>(r)] = tot_nw;
      tot_nw += rcounts[static_cast<std::size_t>(r)];
    }
    if (tot_nw > 0) {
      std::vector<CarrierLifecycleWirePOD> all_wire(static_cast<std::size_t>(tot_nw));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<CarrierLifecycleWirePOD>();
      MPI_Allgatherv(loc_nw > 0 ? loc_wire.data() : nullptr, loc_nw, dt, all_wire.data(),
                     rcounts.data(), rdispls.data(), dt, MPI_COMM_WORLD);
      for (const auto &w : all_wire) {
        CarrierLifecycleEvent ev{};
        ev.carrier_type = static_cast<MCTracerCarrierType>(std::clamp(w.carrier_type, 0, 2));
        ev.carrier_id = w.carrier_id;
        ev.merged_into_id = w.merged_into_id;
        ev.force_release_to_gas = (w.force_release != 0);
        ev_map[LifecycleKey{static_cast<std::uint8_t>(ev.carrier_type), ev.carrier_id}] = ev;
      }
    }
  } else
#endif
  {
    for (const auto &ev : local_events) {
      if (ev.carrier_id >= 0 && (ev.merged_into_id >= 0 || ev.force_release_to_gas)) {
        ev_map[LifecycleKey{static_cast<std::uint8_t>(ev.carrier_type), ev.carrier_id}] = ev;
      }
    }
  }

  // Collapse local multi-hop merge chains (e.g. A -> B -> C => A -> C).
  for (auto &kv : ev_map) {
    PINT cur_win = kv.second.merged_into_id;
    int guard = 0;
    while (cur_win >= 0 && guard < 32) {
      auto nxt = ev_map.find(LifecycleKey{kv.first.ctype, cur_win});
      if (nxt != ev_map.end() && nxt->second.merged_into_id >= 0 &&
          nxt->second.merged_into_id != cur_win) {
        cur_win = nxt->second.merged_into_id;
        ++guard;
      } else {
        break;
      }
    }
    kv.second.merged_into_id = cur_win;
  }

  const int num_attrs = store.num_attrs();
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  bool built_aabb = false;
  int max_pop = 0;
  std::map<int, std::vector<MCTracerWirePOD>> release_sends;
  std::vector<MCTracerWirePOD> release_local;
  std::vector<int> cand_scratch;

  if (!ev_map.empty()) {
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        grid *g = tmp->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        GridMCTracerBucket *b = store.find_bucket(g);
        if (b == nullptr || b->empty()) {
          continue;
        }
        std::size_t idx = 0;
        while (idx < b->size()) {
          if (b->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
            ++idx;
            continue;
          }
          auto it = ev_map.find(LifecycleKey{b->carrier_type[idx], b->carrier_id[idx]});
          if (it == ev_map.end()) {
            ++idx;
            continue;
          }
          const CarrierLifecycleEvent &ev = it->second;
          if (ev.merged_into_id >= 0) {
            b->carrier_id[idx] = ev.merged_into_id;
            b->exchange_count[idx] += 1;
            stamp_last_star_time(*b, idx, num_attrs, event_time);
            ++idx;
            continue;
          }

          if (ev.force_release_to_gas) {
            if (!built_aabb) {
              aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
              max_pop = std::max(0, aabb.max_populated_level());
              built_aabb = true;
            }
            MCTracerWirePOD w = b->extract_wire(idx, num_attrs);
            const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
            for (int d = 0; d < ndim && d < 3; ++d) {
              const Coord dw = DomainRightEdge[d] - DomainLeftEdge[d];
              if (IsDomainPeriodicAxis(d) && dw > Coord(0)) {
                while (w.pos[d] < DomainLeftEdge[d]) {
                  w.pos[d] += dw;
                }
                while (w.pos[d] >= DomainRightEdge[d]) {
                  w.pos[d] -= dw;
                }
              } else {
                w.pos[d] = std::clamp(w.pos[d], DomainLeftEdge[d],
                                      DomainRightEdge[d] - static_cast<Coord>(1.0e-6) * dw);
              }
            }
            int hit_lvl = -1;
            int hit_li = -1;
            if (find_finest_leaf_for_point(aabb, 0, max_pop, w.pos, hit_lvl, hit_li,
                                           cand_scratch) == SUCCESS) {
              const auto &lf = aabb.level_leaves(hit_lvl)[static_cast<std::size_t>(hit_li)];
              w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
              w.carrier_id = -1;
              w.dst_level = hit_lvl;
              w.dst_grid_order_idx = lf.level_order_idx;
              w.old_level = static_cast<std::int16_t>(hit_lvl);
              w.dst_cell_idx = -1;
              w.exchange_count += 1;
              w.ejection_count += 1;
              stamp_wire_last_star_time(w, num_attrs, event_time);
              if (lf.owner_proc == MyProcessorNumber) {
                release_local.push_back(w);
              } else {
                release_sends[lf.owner_proc].push_back(w);
              }
              b->erase_swap(idx, num_attrs);
              continue;
            }
          }
          ++idx;
        }
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_rel_send = release_sends.empty() ? 0 : 1;
    int glb_rel_send = loc_rel_send;
    MPI_Allreduce(&loc_rel_send, &glb_rel_send, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (glb_rel_send != 0) {
      enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
          release_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, release_local);
    }
  }
#endif

  if (!release_local.empty()) {
    std::vector<grid *> level_grids[MAX_DEPTH_OF_HIERARCHY];
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        level_grids[lvl].push_back(tmp->GridData);
      }
    }
    for (MCTracerWirePOD &w : release_local) {
      if (w.dst_level >= 0 && w.dst_level < MAX_DEPTH_OF_HIERARCHY && w.dst_grid_order_idx >= 0 &&
          w.dst_grid_order_idx < static_cast<int>(level_grids[w.dst_level].size())) {
        grid *dg = level_grids[w.dst_level][static_cast<std::size_t>(w.dst_grid_order_idx)];
        if (dg != nullptr && dg->ReturnProcessorNumber() == MyProcessorNumber) {
          w.dst_cell_idx = store.resolve_active_cell_index(dg, w.pos);
          store.resolve_cell_center(dg, w.dst_cell_idx, w.pos);
          store.get_or_create_bucket(dg).append_wire(w, num_attrs);
        }
      }
    }
  }

  return store.reconcile_carrier_locations(LevelArray);
}

}  // namespace enzo::mctp
