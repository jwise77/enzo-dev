/***********************************************************************
/
/  STAR PARTICLE GLOBAL CACHE & TRANSIENT RT AllStars BRIDGE (PR 10D)
/
/  PURPOSE:
/    During PR 10D, all star lifecycle, merging, accretion, and spherical
/    feedback routines operate directly on rank-local `RankStarTable` +
/    `DistributedSphereEngine` without `AllStars`. Until PR 10E retires
/    `AllStars` across Moray/FLD/LW radiative transfer, `StarParticleFindAll`
/    gathers compact `StarRecordPOD`s (~152 B vs 1,736 B legacy `StarBuffer`)
/    from `RankStarTable` with a dirty-epoch cache when RT requires it.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <atomic>
#include <cstdint>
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
#include "StarParticleData.h"
#include "Star.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiCollectives.h"
#include "particles/RankStarTable.h"

namespace {

std::atomic<std::uint64_t> g_star_cache_epoch{1};
bool s_star_cache_valid = false;
std::uint64_t s_star_cached_epoch = 0;
int s_star_cached_total = 0;
Real s_star_cached_min_lifetime = static_cast<Real>(1.0e20);
std::vector<enzo::particles::StarRecordPOD> s_star_cached_records;
int s_star_cached_local_offset = 0;
int s_star_cached_local_count = 0;

Star *materialize_star_list(const std::vector<enzo::particles::StarRecordPOD> &recs,
                            int local_offset, int local_count) {
  auto &table = enzo::particles::RankStarTable::instance();
  Star *head = NULL;
  Star *tail = NULL;
  const int n = static_cast<int>(recs.size());
  for (int i = 0; i < n; ++i) {
    const auto &r = recs[static_cast<std::size_t>(i)];
    const bool is_local = (i >= local_offset && i < local_offset + local_count);
    grid *cg = is_local ? table.local_grid(r.local_grid_idx) : NULL;
    Star *node = new Star();
    table.populate_star_from_record_pod(r, is_local ? table.overflow_samples_data() : nullptr, cg,
                                        *node);
    if (head == NULL) {
      head = node;
      tail = node;
    } else {
      InsertStarAfter(tail, node);
      tail = node;
    }
  }
  return head;
}

}  // namespace

namespace enzo::stars {

void InvalidateStarCache() noexcept {
  g_star_cache_epoch.fetch_add(1, std::memory_order_acq_rel);
}

std::uint64_t StarCacheEpoch() noexcept {
  return g_star_cache_epoch.load(std::memory_order_acquire);
}

int RefreshGlobalStarCountAndMinLifetime(LevelHierarchyEntry *LevelArray[]) {
  auto &table = enzo::particles::RankStarTable::instance();
  if (table.discover_and_sync_local(LevelArray, 0) == FAIL) {
    return FAIL;
  }

  const auto &recs = table.records();
  const std::int64_t local_count = static_cast<std::int64_t>(recs.size());
  Real local_min_life = static_cast<Real>(1.0e20);
  for (const auto &r : recs) {
    if (r.mass_msun > static_cast<Real>(1.0e-9)) {
      local_min_life = enzo::min(local_min_life, r.lifetime);
    }
  }

  std::int64_t global_count = local_count;
  Real global_min_life = local_min_life;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_count, &global_count, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_min_life, &global_min_life, 1, enzo::mpi_type<Real>(), MPI_MIN,
                  MPI_COMM_WORLD);
  }
#endif
  G_TotalNumberOfStars = static_cast<int>(global_count);
  minStarLifetime = global_min_life;
  return SUCCESS;
}

}  // namespace enzo::stars

int StarParticleFindAll(LevelHierarchyEntry *LevelArray[], Star *&AllStars) {
  if (AllStars != NULL) {
    DeleteStarList(AllStars);
  }

  auto &table = enzo::particles::RankStarTable::instance();
  const std::uint64_t cur_epoch = enzo::stars::StarCacheEpoch();
  if (s_star_cache_valid) {
    int local_dirty = (cur_epoch != s_star_cached_epoch) ? 1 : 0;
    int global_dirty = local_dirty;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_dirty, &global_dirty, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    if (!global_dirty) {
      G_TotalNumberOfStars = s_star_cached_total;
      minStarLifetime = s_star_cached_min_lifetime;
      AllStars = (s_star_cached_total > 0)
                     ? materialize_star_list(s_star_cached_records, s_star_cached_local_offset,
                                             s_star_cached_local_count)
                     : NULL;
      return SUCCESS;
    }
  }

  if (table.discover_and_sync_local(LevelArray, 0) == FAIL) {
    ENZO_FAIL("Error in RankStarTable::discover_and_sync_local.\n");
  }

  const auto &local_recs = table.records();
  const int local_n = static_cast<int>(local_recs.size());
  int total_n = local_n;
  int local_off = 0;

  s_star_cached_records.clear();

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<std::int32_t> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    const std::int32_t loc_i32 = static_cast<std::int32_t>(local_n);
    enzo::mpi::AsyncAllgather<std::int32_t> count_gather;
    count_gather.start(&loc_i32, 1, counts.data(), MPI_COMM_WORLD);
    count_gather.wait();

    std::vector<std::int32_t> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    total_n = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] = total_n;
      total_n += counts[static_cast<std::size_t>(r)];
    }
    local_off = displs[static_cast<std::size_t>(MyProcessorNumber)];

    if (total_n > 0) {
      s_star_cached_records.resize(static_cast<std::size_t>(total_n));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<enzo::particles::StarRecordPOD>();
      MPI_Allgatherv(local_n > 0 ? local_recs.data() : nullptr, local_n, dt,
                     s_star_cached_records.data(), counts.data(), displs.data(), dt,
                     MPI_COMM_WORLD);
    }
  } else
#endif
  {
    s_star_cached_records = local_recs;
  }

  minStarLifetime = static_cast<Real>(1.0e20);
  for (const auto &r : s_star_cached_records) {
    if (r.mass_msun > static_cast<Real>(1.0e-9)) {
      minStarLifetime = enzo::min(minStarLifetime, r.lifetime);
    }
  }

  G_TotalNumberOfStars = total_n;
  s_star_cache_valid = true;
  s_star_cached_epoch = cur_epoch;
  s_star_cached_total = total_n;
  s_star_cached_min_lifetime = minStarLifetime;
  s_star_cached_local_offset = local_off;
  s_star_cached_local_count = local_n;

  AllStars =
      (total_n > 0) ? materialize_star_list(s_star_cached_records, local_off, local_n) : NULL;
  return SUCCESS;
}
