/***********************************************************************
/
/  FIND ALL STAR PARTICLES OVER ALL PROCESSORS
/
/  written by: John Wise
/  date:       March, 2009
/  modified1: August 2021 by Ka Hou Leong 
              (fixed MPI issue and lack of memory)
/
/  PURPOSE: First synchronizes particle information in the normal and 
/           star particles.  Then we make a global particle list, which
/           simplifies adding the feedback to the all of the grids.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <atomic>
#include <cstdint>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <utility>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "mpi/EnzoMpiCollectives.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpi.h"

/* Global communication buffers to avoid reallocations and 
   this memory fragmentation */

StarBuffer *recvBuffer = NULL, *sendBuffer = NULL;
int recvBufferSize = 0, sendBufferSize = 0;

namespace {
std::atomic<std::uint64_t> g_star_cache_epoch{1};
bool s_star_cache_valid = false;
std::uint64_t s_star_cached_epoch = 0;
int s_star_cached_total = 0;
Real s_star_cached_min_lifetime = Real(1e20);
std::vector<StarBuffer> s_star_cached_buffers;
std::vector<grid *> s_star_cached_local_grids;
int s_star_cached_local_offset = 0;
int s_star_cached_local_count = 0;
}  // namespace

namespace enzo::stars {

void InvalidateStarCache() noexcept {
  g_star_cache_epoch.fetch_add(1, std::memory_order_acq_rel);
}

std::uint64_t StarCacheEpoch() noexcept {
  return g_star_cache_epoch.load(std::memory_order_acquire);
}

}  // namespace enzo::stars

void InsertStarAfter(Star *&Node, Star *&NewNode);
void DeleteStarList(Star *&Node);
Star *StarBufferToList(StarBuffer *buffer, int n);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

int StarParticleFindAll(LevelHierarchyEntry *LevelArray[], Star *&AllStars) {
  int level, TotalNumberOfStars, LocalNumberOfStars;
  Star *LocalStars = NULL, *GridStars = NULL, *cstar = NULL;

  minStarLifetime = 1e20;
  TotalNumberOfStars = 0;
  LocalNumberOfStars = 0;

  if (AllStars != NULL)
    DeleteStarList(AllStars);

  /* Skip scanning all grids' particle arrays when no Star-object creation method
     is active and no Star objects exist locally (e.g., standard Cen & Ostriker
     NORMAL_STAR runs without StarParticleRadiativeFeedback). */
  const int star_obj_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER) | (1 << MBH_PARTICLE) |
                            (1 << COLORED_POP3_STAR) | (1 << SINK_PARTICLE);
  const bool can_create_star_objs = ((StarParticleCreation & star_obj_mask) != 0 ||
                                     BigStarFormation > 0 || StarParticleRadiativeFeedback == TRUE);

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
      TotalNumberOfStars = s_star_cached_total;
      G_TotalNumberOfStars = TotalNumberOfStars;
      minStarLifetime = s_star_cached_min_lifetime;
      if (TotalNumberOfStars == 0) {
        AllStars = NULL;
        return SUCCESS;
      }
      AllStars = StarBufferToList(s_star_cached_buffers.data(), TotalNumberOfStars);
      cstar = AllStars;
      const int i0 = s_star_cached_local_offset;
      const int i1 = s_star_cached_local_offset + s_star_cached_local_count;
      int li = 0;
      for (int i = 0; i < TotalNumberOfStars && cstar != NULL; ++i, cstar = cstar->NextStar) {
        if (i >= i0 && i < i1 && li < static_cast<int>(s_star_cached_local_grids.size())) {
          cstar->AssignCurrentGrid(s_star_cached_local_grids[static_cast<std::size_t>(li++)]);
        } else {
          cstar->AssignCurrentGrid(NULL);
        }
      }
      return SUCCESS;
    }
  }

  std::vector<std::pair<int, grid *>> all_local_grids;
  all_local_grids.reserve(128);
  bool any_existing_stars = false;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp != NULL;
         Temp = Temp->NextGridThisLevel) {
      if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        all_local_grids.emplace_back(level, Temp->GridData);
        if (Temp->GridData->ReturnNumberOfStars() > 0)
          any_existing_stars = true;
      }
    }
  }

  if (!any_existing_stars && !can_create_star_objs) {
    int global_has = 0;
#ifdef USE_MPI
    int local_has = 0;
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_has, &global_has, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    if (global_has == 0) {
      AllStars = NULL;
      G_TotalNumberOfStars = 0;
      s_star_cache_valid = true;
      s_star_cached_epoch = cur_epoch;
      s_star_cached_total = 0;
      s_star_cached_min_lifetime = Real(1e20);
      s_star_cached_buffers.clear();
      s_star_cached_local_grids.clear();
      s_star_cached_local_offset = 0;
      s_star_cached_local_count = 0;
      return SUCCESS;
    }
  } else {
#ifdef USE_MPI
    if (!can_create_star_objs && NumberOfProcessors > 1) {
      int local_has = any_existing_stars ? 1 : 0;
      [[maybe_unused]] int global_has = local_has;
      MPI_Allreduce(&local_has, &global_has, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    const int nloc_all = static_cast<int>(all_local_grids.size());
    std::vector<std::uint8_t> gpu_cand_status(static_cast<std::size_t>(nloc_all), 0);
    std::vector<grid *> dirty_gptrs;
    std::vector<int> dirty_idx;
    dirty_gptrs.reserve(static_cast<std::size_t>(nloc_all));
    dirty_idx.reserve(static_cast<std::size_t>(nloc_all));
    for (int idx = 0; idx < nloc_all; ++idx) {
      grid *g = all_local_grids[idx].second;
      if (g->ReturnNewStarScanDirty()) {
        if (g->ReturnNumberOfParticles() <= 0) {
          g->ClearNewStarScanDirty();
        } else {
          gpu_cand_status[static_cast<std::size_t>(idx)] = 2;
          dirty_gptrs.push_back(g);
          dirty_idx.push_back(idx);
        }
      }
    }
    const int ndirty = static_cast<int>(dirty_gptrs.size());
    if (enzo::level::LevelPipeline::DeviceOffloadActive() && ndirty > 0) {
      std::vector<std::uint8_t> dirty_status(static_cast<std::size_t>(ndirty), 2);
      enzo::level::LevelPipeline::ScanNewStarParticleCandidatesDevice(dirty_gptrs.data(), ndirty,
                                                                      dirty_status.data());
      for (int di = 0; di < ndirty; ++di) {
        const int idx = dirty_idx[static_cast<std::size_t>(di)];
        const std::uint8_t st = dirty_status[static_cast<std::size_t>(di)];
        gpu_cand_status[static_cast<std::size_t>(idx)] = st;
        if (st == 0) {
          all_local_grids[idx].second->ClearNewStarScanDirty();
        }
      }
    }
    const int sf_max_t = static_cast<int>(enzo_omp::max_threads());
    int tot_p = 0;
    for (int idx = 0; idx < nloc_all; idx++) {
      grid *g = all_local_grids[idx].second;
      if (gpu_cand_status[static_cast<std::size_t>(idx)] != 0 ||
          (g->ReturnNumberOfStars() > 0 && g->ReturnStarParticlesDirty())) {
        tot_p += g->ReturnNumberOfParticles();
      }
    }
    std::vector<int> heavy_idx;
    std::vector<int> light_idx;
    heavy_idx.reserve(nloc_all);
    light_idx.reserve(nloc_all);
    for (int idx = 0; idx < nloc_all; idx++) {
      grid *g = all_local_grids[idx].second;
      const bool need_find = (gpu_cand_status[static_cast<std::size_t>(idx)] != 0);
      const bool need_upd = (g->ReturnNumberOfStars() > 0 && g->ReturnStarParticlesDirty());
      if (!need_find && !need_upd) {
        continue;
      }
      const int np = all_local_grids[idx].second->ReturnNumberOfParticles();
      if (sf_max_t > 1 && (nloc_all == 1 || (np >= 8192 && np * 5 >= tot_p * 2))) {
        heavy_idx.push_back(idx);
      } else {
        light_idx.push_back(idx);
      }
    }
    int star_err = 0;
    if (!heavy_idx.empty()) {
      enzo_omp::ScopedNestedGuard sf_hguard(1, sf_max_t);
      for (int idx : heavy_idx) {
        const int lv = all_local_grids[idx].first;
        grid *g = all_local_grids[idx].second;
        if (g->ReturnNumberOfStars() > 0 && g->ReturnStarParticlesDirty()) {
          if (g->UpdateStarParticles(lv) == FAIL)
            star_err = 1;
          else
            g->ClearStarParticlesDirty();
        }
        if (gpu_cand_status[static_cast<std::size_t>(idx)] != 0) {
          if (g->FindNewStarParticles(lv) == FAIL)
            star_err = 2;
          else
            g->ClearNewStarScanDirty();
        }
      }
    }
    if (!light_idx.empty() && star_err == 0) {
      const int nlight = static_cast<int>(light_idx.size());
      enzo_omp::ScopedNestedGuard sf_lguard((nlight < sf_max_t) ? nlight : sf_max_t, 1);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nlight > 1) schedule(dynamic, 1)
#endif
      for (int li = 0; li < nlight; li++) {
        if (exc_guard.failed()) {
          continue;
        }
        exc_guard.run([&]() -> int {
          const int idx = light_idx[li];
          const int lv = all_local_grids[idx].first;
          grid *g = all_local_grids[idx].second;
          if (g->ReturnNumberOfStars() > 0 && g->ReturnStarParticlesDirty()) {
            if (g->UpdateStarParticles(lv) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              star_err = 1;
            } else {
              g->ClearStarParticlesDirty();
            }
          }
          if (gpu_cand_status[static_cast<std::size_t>(idx)] != 0) {
            if (g->FindNewStarParticles(lv) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              star_err = 2;
            } else {
              g->ClearNewStarScanDirty();
            }
          }
          return SUCCESS;
        });
      }
      if (exc_guard.check_or_rethrow() == FAIL && star_err == 0) {
        star_err = 1;
      }
    }
    if (star_err == 1) {
      ENZO_FAIL("Error in grid::UpdateStarParticles.");
    } else if (star_err == 2) {
      ENZO_FAIL("Error in grid::FindNewStarParticles.");
    }

    for (int idx = 0; idx < nloc_all; idx++) {
      GridStars = all_local_grids[idx].second->ReturnStarPointer();
      while (GridStars != NULL) {
        cstar = GridStars->copy();
        InsertStarAfter(LocalStars, cstar);
        GridStars = GridStars->NextStar;
        LocalNumberOfStars++;
      }
    }
  }

  /***********************************************/
  /*                                             */
  /* Gather all star particles on all processors */
  /*                                             */
  /***********************************************/

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int i;
    const MPI_Datatype MPI_STAR = enzo::mpi::contiguous_type<StarBuffer>();

    /* Start non-blocking count gather overlapped with sendBuffer resize and packing. */

    std::int32_t *nCount = new std::int32_t[NumberOfProcessors];
    std::int32_t *displace = new std::int32_t[NumberOfProcessors];

    const std::int32_t local_stars_i32 = static_cast<std::int32_t>(LocalNumberOfStars);
    enzo::mpi::AsyncAllgather<std::int32_t> count_gather;
    count_gather.start(&local_stars_i32, 1, nCount, MPI_COMM_WORLD);

    if (LocalNumberOfStars > 0) {
      const std::size_t send_cap = enzo_ceil_pow2(static_cast<std::size_t>(LocalNumberOfStars));
      if (static_cast<std::size_t>(sendBufferSize) > 2 * send_cap) {
        delete[] sendBuffer;
        sendBufferSize = 0;
      }
      if (LocalNumberOfStars > sendBufferSize) {
        if (sendBufferSize > 0) {
          delete[] sendBuffer;
        }
        sendBufferSize = static_cast<int>(send_cap);
        sendBuffer = new StarBuffer[sendBufferSize];
      }
      LocalStars->StarListToBuffer(sendBuffer, LocalNumberOfStars);
    } else {
      if (sendBufferSize > 0) {
        delete[] sendBuffer;
        sendBufferSize = 0;
      }
      sendBuffer = NULL;
    }

    count_gather.wait();

    /* Generate displacement list. */

    for (i = 0; i < NumberOfProcessors; i++) {
      displace[i] = TotalNumberOfStars;
      TotalNumberOfStars += nCount[i];
    }

    /* If any, gather all shining particles */

    if (TotalNumberOfStars > 0) {
      const std::size_t recv_cap = enzo_ceil_pow2(static_cast<std::size_t>(TotalNumberOfStars));
      if (static_cast<std::size_t>(recvBufferSize) > 2 * recv_cap) {
        // Avoiding recvBuffer occurs memories which exceed 2 times of the powers of buffer space
        // which has minimum space to contain TotalNumberOfStars.
        delete[] recvBuffer;
        recvBufferSize = 0;
      }
      if (TotalNumberOfStars > recvBufferSize) {
        if (recvBufferSize > 0) {
          delete[] recvBuffer;
        }
        recvBufferSize = static_cast<int>(recv_cap);
        recvBuffer = new StarBuffer[recvBufferSize];
      }

      /* Share all data with all processors */

      MPI_Allgatherv(sendBuffer, LocalNumberOfStars, MPI_STAR, recvBuffer, nCount, displace,
                     MPI_STAR, MPI_COMM_WORLD);

      AllStars = StarBufferToList(recvBuffer, TotalNumberOfStars);

      /* Re-assign CurrentGrid pointers to local particles */

      int i0, i1;
      cstar = AllStars;
      Star *lstar = LocalStars;
      for (i = 0; i < TotalNumberOfStars; i++) {
        i0 = displace[MyProcessorNumber];
        i1 = (MyProcessorNumber < NumberOfProcessors - 1) ? displace[MyProcessorNumber + 1]
                                                          : TotalNumberOfStars;

        // local processors from Allgatherv
        if (i >= i0 && i < i1) {
          cstar->AssignCurrentGrid(lstar->ReturnCurrentGrid());
          lstar = lstar->NextStar;
        }  // ENDIF local
        else
          cstar->AssignCurrentGrid(NULL);

        cstar = cstar->NextStar;

      }  // ENDFOR stars

      DeleteStarList(LocalStars);

    } /* ENDIF TotalNumberOfStars > 0 */

    delete[] nCount;
    delete[] displace;
  } /* ENDIF NumberOfProcessors > 1 */
  else
#endif /* USE_MPI */
  {
    TotalNumberOfStars = LocalNumberOfStars;
    AllStars = LocalStars;
  }

  /* Find minimum stellar lifetime */

  for (cstar = AllStars; cstar; cstar = cstar->NextStar)
    if (cstar->ReturnMass() > 1e-9)
      minStarLifetime = enzo::min(minStarLifetime, cstar->ReturnLifetime());

  /* Store in global variable */

  G_TotalNumberOfStars = TotalNumberOfStars;

  /* Refresh dirty-epoch star cache. */
  s_star_cache_valid = true;
  s_star_cached_epoch = cur_epoch;
  s_star_cached_total = TotalNumberOfStars;
  s_star_cached_min_lifetime = minStarLifetime;
  s_star_cached_buffers.clear();
  s_star_cached_local_grids.clear();
  s_star_cached_local_offset = 0;
  s_star_cached_local_count = 0;
  if (s_star_cache_valid && TotalNumberOfStars > 0) {
    s_star_cached_buffers.resize(static_cast<std::size_t>(TotalNumberOfStars));
    StarBuffer *cache_ptr = s_star_cached_buffers.data();
    AllStars->StarListToBuffer(cache_ptr, TotalNumberOfStars);
    int first_local = -1;
    int idx = 0;
    for (cstar = AllStars; cstar != NULL; cstar = cstar->NextStar, ++idx) {
      grid *cg = cstar->ReturnCurrentGrid();
      if (cg != NULL) {
        if (first_local < 0) {
          first_local = idx;
        }
        s_star_cached_local_grids.push_back(cg);
      }
    }
    s_star_cached_local_offset = (first_local >= 0) ? first_local : 0;
    s_star_cached_local_count = static_cast<int>(s_star_cached_local_grids.size());
  }

  return SUCCESS;
}
