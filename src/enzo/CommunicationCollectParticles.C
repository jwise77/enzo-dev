/***********************************************************************
/
/  COMMUNICATION ROUTINE: COLLECT PARTICLES AFTER REBUILDING HIERARCHY
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   July, 2009 by John Wise to collect stars as well
/  modified2:  December, 2011 by John Wise -- modified for active 
/              particles
/  PURPOSE:
/
/  NOTE: communication modeled after the optimized version of 
/        CommunicationTransferParticles.
/  NOTE1: If MoveStars is false, the temp. memory is still allocated
/         and deallocated but nothing is moved.  This is a bit
/         inefficient but reduced the number of if-statements.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cstdint>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "CommunicationUtilities.h"
#include "SortCompareFunctions.h"
void my_exit(int status);

#define NO_DEBUG_AP

// function prototypes

std::int32_t compare_grid(const void *a, const void *b);
std::int32_t compare_star_grid(const void *a, const void *b);
int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids);
int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer1[], int NumberOfGrids1,
                                       HierarchyEntry *GridHierarchyPointer2[], int NumberOfGrids2);
int CommunicationShareParticles(int *NumberToMove, particle_data *&SendList, int &NumberOfReceives,
                                particle_data *&SharedList);
int CommunicationShareStars(int *NumberToMove, star_data *&SendList, int &NumberOfReceives,
                            star_data *&SharedList);
int CommunicationShareActiveParticles(int *NumberToMove,
                                      ActiveParticleList<ActiveParticleType> &SendList,
                                      int &NumberOfReceives,
                                      ActiveParticleList<ActiveParticleType> &SharedList,
                                      HierarchyEntry *const *TargetGrids = NULL,
                                      int NumTargetGrids = 0);

#define NO_DEBUG_CCP
#define GRIDS_PER_LOOP 100000
#define PARTICLES_PER_LOOP 100000000

thread_local std::vector<int> *g_tsp_subgrid_cache = NULL;
thread_local bool g_tsp_reuse_cache = false;

int CommunicationCollectParticles(LevelHierarchyEntry *LevelArray[], int level,
                                  bool ParticlesAreLocal, bool SyncNumberOfParticles,
                                  bool MoveStars, int CollectMode) {
  /* Create pointer arrays and count grids */

  int NumberOfGrids = 0, NumberOfSubgrids = 0;
  std::vector<HierarchyEntry *> SubgridHierarchyPointer_vec;
  std::vector<HierarchyEntry *> GridHierarchyPointer_vec;
  GridHierarchyPointer_vec.reserve(64);
  SubgridHierarchyPointer_vec.reserve(64);
  LevelHierarchyEntry *Temp;

  Temp = LevelArray[level];
  while (Temp != NULL) {
    if (level == 0)
      Temp->GridHierarchyEntry->GridData->SetGridID(NumberOfGrids);
    GridHierarchyPointer_vec.push_back(Temp->GridHierarchyEntry);
    NumberOfGrids++;
    Temp = Temp->NextGridThisLevel;
  }

  if (level < MAX_DEPTH_OF_HIERARCHY - 1) {
    Temp = LevelArray[level + 1];
    while (Temp != NULL) {
      Temp->GridData->SetGridID(NumberOfSubgrids);
      SubgridHierarchyPointer_vec.push_back(Temp->GridHierarchyEntry);
      NumberOfSubgrids++;
      Temp = Temp->NextGridThisLevel;
    }
  }
  HierarchyEntry **SubgridHierarchyPointer = SubgridHierarchyPointer_vec.data();
  HierarchyEntry **GridHierarchyPointer = GridHierarchyPointer_vec.data();

  /* 
     TWO MODES: 
     1) Move particles to subgrids by either keeping them local or sending 
        them to the home processor.
     2) Move the rest from their "local" processor (i.e. the processor 
        of the previous grid it existed on) to their "home" processor 
	(grid->ProcessorNumber).
  */

  particle_data *SendList = NULL;
  particle_data *SharedList = NULL;
  star_data *StarSendList = NULL;
  star_data *StarSharedList = NULL;
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;

  int NumberOfReceives = 0, APNumberOfReceives = 0, StarNumberOfReceives = 0, TotalNumber = 0,
      TotalStars = 0;
  int *NumberToMove = new int[NumberOfProcessors];
  int *StarsToMove = new int[NumberOfProcessors];
  int *APNumberToMove = new int[NumberOfProcessors];

  int i, j, jstart, jend;
  int Zero = 0;

  /*********************************************************************/
  // First move all particles that exist in new subgrids

  if (CollectMode == SUBGRIDS_LOCAL || CollectMode == SUBGRIDS_GLOBAL || CollectMode == ALLGRIDS) {
    // Nothing to do, but still sync number of particles in grids.
    if (NumberOfSubgrids == 0) {
      CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids);
      delete[] NumberToMove;
      delete[] StarsToMove;
      delete[] APNumberToMove;
      return SUCCESS;
    }

    grid **SubgridPointers = new grid *[NumberOfSubgrids];
    bool KeepLocal = (CollectMode == SUBGRIDS_LOCAL);

#ifdef DEBUG_CCP
    for (i = 0; i < NumberOfGrids; i++)
      enzo::print("CCP[P{}B]: grid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i, GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
    for (i = 0; i < NumberOfSubgrids; i++)
      enzo::print("CCP[P{}B]: subgrid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i,
                  SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

    for (i = 0; i < NumberOfProcessors; i++) {
      NumberToMove[i] = 0;
      StarsToMove[i] = 0;
      APNumberToMove[i] = 0;
    }

    for (j = 0; j < NumberOfSubgrids; j++)
      SubgridPointers[j] = SubgridHierarchyPointer[j]->GridData;

    /* On multi-rank GPU SUBGRIDS_LOCAL (ParticlesAreLocal), scatter local parent
       particles to local children directly device-to-device (0 B kParticles D2H/H2D)
       and stage only rare remote-child particles back to host proxy slabs. */
    std::vector<std::uint8_t> parent_gpu_handled(static_cast<std::size_t>(NumberOfGrids), 0);
    bool gpu_dist_particles = false;
    if (KeepLocal && ParticlesAreLocal && enzo::level::LevelPipeline::DeviceOffloadActive()) {
      gpu_dist_particles = enzo::level::LevelPipeline::DistributeSubgridParticlesLocalDevice(
          GridHierarchyPointer, NumberOfGrids, SubgridPointers, NumberOfSubgrids,
          &parent_gpu_handled);
    }

    /* In each grid, mark subgrid field and copy out particles in those
       subgrids. */

    int ZeroOnAllProcs = (ParticlesAreLocal) ? FALSE : TRUE;

    /* Partition active parent grids into heavy (dominant particle counts or
       single active parent -> run with all inner threads) and light (run concurrently
       across outer threads). */

    const int ccp_max_t = static_cast<int>(enzo_omp::max_threads());
    std::vector<int> active_parents;
    active_parents.reserve(NumberOfGrids);
    int tot_parent_p = 0;
    for (j = 0; j < NumberOfGrids; j++) {
      if (GridHierarchyPointer[j]->NextGridNextLevel != NULL) {
        const bool p_done = gpu_dist_particles && parent_gpu_handled[static_cast<std::size_t>(j)];
        const int np = p_done ? 0 : GridHierarchyPointer[j]->GridData->ReturnNumberOfParticles();
        const int ns = MoveStars ? GridHierarchyPointer[j]->GridData->ReturnNumberOfStars() : 0;
        const int nap = GridHierarchyPointer[j]->GridData->ReturnNumberOfActiveParticles();
        if (np > 0 || ns > 0 || nap > 0) {
          active_parents.push_back(j);
          tot_parent_p += np;
        }
      }
    }
    std::vector<int> heavy_parents;
    std::vector<int> light_parents;
    heavy_parents.reserve(active_parents.size());
    light_parents.reserve(active_parents.size());
    const int nact = static_cast<int>(active_parents.size());
    for (int idx = 0; idx < nact; idx++) {
      const int g = active_parents[idx];
      const int np = GridHierarchyPointer[g]->GridData->ReturnNumberOfParticles();
      if (ccp_max_t > 1 && (nact == 1 || (np >= 4096 && np * 2 >= tot_parent_p))) {
        heavy_parents.push_back(g);
      } else {
        light_parents.push_back(g);
      }
    }

    static std::vector<std::vector<int>> s_parent_subgrid_cache;
    if (static_cast<int>(s_parent_subgrid_cache.size()) < NumberOfGrids)
      s_parent_subgrid_cache.resize(static_cast<std::size_t>(NumberOfGrids));

    auto count_one_parent = [&](int gj, int *ntm, int *stm, int *aptm) {
      GridHierarchyPointer[gj]->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD,
                                                                   1.0, ZeroOnAllProcs);
      for (HierarchyEntry *sg = GridHierarchyPointer[gj]->NextGridNextLevel; sg;
           sg = sg->NextGridThisLevel) {
        int tid_id = sg->GridData->GetGridID();
        GridHierarchyPointer[gj]->GridData->ZeroSolutionUnderSubgrid(
            sg->GridData, ZERO_UNDER_SUBGRID_FIELD, Real(tid_id + 1), ZeroOnAllProcs);
      }
      if (MoveStars)
        GridHierarchyPointer[gj]->GridData->TransferSubgridStars(
            SubgridPointers, NumberOfSubgrids, stm, Zero, Zero, StarSendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, FALSE, TRUE);
      GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
          SubgridPointers, NumberOfSubgrids, aptm, Zero, Zero, APSendList, KeepLocal,
          ParticlesAreLocal, COPY_OUT, FALSE, TRUE);
      if (!gpu_dist_particles || !parent_gpu_handled[static_cast<std::size_t>(gj)]) {
        g_tsp_subgrid_cache = &s_parent_subgrid_cache[gj];
        g_tsp_reuse_cache = false;
        GridHierarchyPointer[gj]->GridData->TransferSubgridParticles(
            SubgridPointers, NumberOfSubgrids, ntm, Zero, Zero, SendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, FALSE, TRUE);
        g_tsp_subgrid_cache = NULL;
      }
    };

    /* Count number of particles to move first to allocate memory */

    if (!heavy_parents.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, ccp_max_t);
      for (int gj : heavy_parents)
        count_one_parent(gj, NumberToMove, StarsToMove, APNumberToMove);
    }
    if (!light_parents.empty()) {
      const int nlight = static_cast<int>(light_parents.size());
      const int light_outer = (nlight < ccp_max_t) ? nlight : ccp_max_t;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, 1);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_outer > 1) schedule(dynamic, 1) default(shared)         \
    reduction(+ : NumberToMove[ : NumberOfProcessors], StarsToMove[ : NumberOfProcessors], \
                  APNumberToMove[ : NumberOfProcessors])
#endif
      for (int idx = 0; idx < nlight; idx++) {
        if (!exc_guard.failed()) {
          exc_guard.run([&]() -> int {
            count_one_parent(light_parents[idx], NumberToMove, StarsToMove, APNumberToMove);
            return SUCCESS;
          });
        }
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in CommunicationCollectParticles (count_one_parent).\n");
      }
    }

    /* Now allocate the memory once and store the particles to move */

    TotalNumber = 0;
    TotalStars = 0;
    for (j = 0; j < NumberOfProcessors; j++) {
      TotalNumber += NumberToMove[j];
      TotalStars += StarsToMove[j];
      NumberToMove[j] = 0;  // Zero-out to use in the next step
      StarsToMove[j] = 0;   // Zero-out to use in the next step
      APNumberToMove[j] = 0;
    }
    static std::vector<particle_data> s_send_pool;
    static std::vector<particle_data> s_shared_pool;
    bool send_pooled = false;
    bool shared_pooled = false;
    if (KeepLocal) {
      if (s_send_pool.size() < static_cast<std::size_t>(TotalNumber))
        s_send_pool.resize(static_cast<std::size_t>(TotalNumber));
      SendList = s_send_pool.data();
      send_pooled = true;
    } else {
      SendList = new particle_data[TotalNumber];
    }
    StarSendList = new star_data[TotalStars];

    int ParticleCounter = 0;
    int StarCounter = 0;
    int APCounter = 0;
    if (!heavy_parents.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, ccp_max_t);
      for (int gj : heavy_parents) {
        GridHierarchyPointer[gj]->GridData->TransferSubgridStars(
            SubgridPointers, NumberOfSubgrids, StarsToMove, StarCounter, Zero, Zero, StarSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
        GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
            SubgridPointers, NumberOfSubgrids, APNumberToMove, APCounter, Zero, Zero, APSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
        if (!gpu_dist_particles || !parent_gpu_handled[static_cast<std::size_t>(gj)]) {
          g_tsp_subgrid_cache = &s_parent_subgrid_cache[gj];
          g_tsp_reuse_cache = true;
          GridHierarchyPointer[gj]->GridData->TransferSubgridParticles(
              SubgridPointers, NumberOfSubgrids, NumberToMove, ParticleCounter, Zero, Zero,
              SendList, KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
          g_tsp_subgrid_cache = NULL;
          g_tsp_reuse_cache = false;
        } else {
          GridHierarchyPointer[gj]->GridData->FreeBaryonFieldSlot(
              GridHierarchyPointer[gj]->GridData->ReturnNumberOfBaryonFields());
        }
      }
    }
    if (!light_parents.empty()) {
      const int nlight = static_cast<int>(light_parents.size());
      const int light_outer = (nlight < ccp_max_t) ? nlight : ccp_max_t;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, 1);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_outer > 1) schedule(dynamic, 1) default(shared)         \
    reduction(+ : NumberToMove[ : NumberOfProcessors], StarsToMove[ : NumberOfProcessors], \
                  APNumberToMove[ : NumberOfProcessors])
#endif
      for (int idx = 0; idx < nlight; idx++) {
        if (exc_guard.failed()) {
          continue;
        }
        exc_guard.run([&]() -> int {
          const int gj = light_parents[idx];
          if (GridHierarchyPointer[gj]->GridData->TransferSubgridStars(
                  SubgridPointers, NumberOfSubgrids, StarsToMove, StarCounter, Zero, Zero,
                  StarSendList, KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE) == FAIL) {
            return FAIL;
          }
          if (GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
                  SubgridPointers, NumberOfSubgrids, APNumberToMove, APCounter, Zero, Zero,
                  APSendList, KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE) == FAIL) {
            return FAIL;
          }
          if (!gpu_dist_particles || !parent_gpu_handled[static_cast<std::size_t>(gj)]) {
            g_tsp_subgrid_cache = &s_parent_subgrid_cache[gj];
            g_tsp_reuse_cache = true;
            const int tsp_rc = GridHierarchyPointer[gj]->GridData->TransferSubgridParticles(
                SubgridPointers, NumberOfSubgrids, NumberToMove, ParticleCounter, Zero, Zero,
                SendList, KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
            g_tsp_subgrid_cache = NULL;
            g_tsp_reuse_cache = false;
            if (tsp_rc == FAIL) {
              return FAIL;
            }
          } else {
            GridHierarchyPointer[gj]->GridData->FreeBaryonFieldSlot(
                GridHierarchyPointer[gj]->GridData->ReturnNumberOfBaryonFields());
          }
          return SUCCESS;
        });
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in CommunicationCollectParticles (copy_out).\n");
      }
    }

    /* Now we have a list of particles to move to subgrids.  If
       specified, we communicate them with all processors.  If not,
       just sort them by subgrid number. */

    if (KeepLocal) {
      /* particles first */

      NumberOfReceives = NumberToMove[MyProcessorNumber];
      if (NumberOfReceives >= 1024 && NumberOfSubgrids > 1) {
        /* Parallel O(N) counting sort by destination subgrid ID */
        if (s_shared_pool.size() < static_cast<std::size_t>(NumberOfReceives))
          s_shared_pool.resize(static_cast<std::size_t>(NumberOfReceives));
        SharedList = s_shared_pool.data();
        shared_pooled = true;
        if (ccp_max_t > 1 && NumberOfReceives >= 1024) {
          std::vector<int> t_hist(static_cast<std::size_t>(ccp_max_t) * NumberOfSubgrids, 0);
          std::vector<int> t_off(static_cast<std::size_t>(ccp_max_t) * NumberOfSubgrids, 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(ccp_max_t)
#endif
          {
#ifdef _OPENMP
            const int tid = omp_get_thread_num();
            const int nt = omp_get_num_threads();
#else
            const int tid = 0;
            const int nt = 1;
#endif
            const int istart =
                static_cast<int>((static_cast<std::int64_t>(NumberOfReceives) * tid) / nt);
            const int iend =
                static_cast<int>((static_cast<std::int64_t>(NumberOfReceives) * (tid + 1)) / nt);
            int *my_h = t_hist.data() + static_cast<std::size_t>(tid) * NumberOfSubgrids;
            for (int pi = istart; pi < iend; pi++) {
              my_h[SendList[pi].grid]++;
            }
#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
            {
              int running = 0;
              for (int g = 0; g < NumberOfSubgrids; g++) {
                for (int t = 0; t < nt; t++) {
                  t_off[static_cast<std::size_t>(t) * NumberOfSubgrids + g] = running;
                  running += t_hist[static_cast<std::size_t>(t) * NumberOfSubgrids + g];
                }
              }
            }
            int *my_o = t_off.data() + static_cast<std::size_t>(tid) * NumberOfSubgrids;
            for (int pi = istart; pi < iend; pi++) {
              const int g = SendList[pi].grid;
              SharedList[my_o[g]++] = SendList[pi];
            }
          }
        } else {
          std::vector<int> counts(NumberOfSubgrids, 0);
          for (i = 0; i < NumberOfReceives; i++) {
            counts[SendList[i].grid]++;
          }
          std::vector<int> offsets(NumberOfSubgrids, 0);
          int running = 0;
          for (j = 0; j < NumberOfSubgrids; j++) {
            offsets[j] = running;
            running += counts[j];
          }
          for (i = 0; i < NumberOfReceives; i++) {
            int g = SendList[i].grid;
            SharedList[offsets[g]++] = SendList[i];
          }
        }
      } else {
        SharedList = SendList;
        std::sort(SharedList, SharedList + NumberOfReceives, cmp_grid());
      }

      /* stars second */

      if (MoveStars) {
        StarSharedList = StarSendList;
        StarNumberOfReceives = StarsToMove[MyProcessorNumber];
        //star_data_size = sizeof(star_data);
        //qsort(StarSharedList, StarNumberOfReceives, star_data_size,
        //      compare_star_grid);
        std::sort(StarSharedList, StarSharedList + StarNumberOfReceives, cmp_star_grid());
      }

      /* Active particles third */

      APSharedList = APSendList;
      APNumberOfReceives = APNumberToMove[MyProcessorNumber];
      APSharedList.sort_grid(0, APNumberOfReceives);

    }  // ENDIF local
    else {
      CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList);
      if (MoveStars)
        CommunicationShareStars(StarsToMove, StarSendList, StarNumberOfReceives, StarSharedList);
      CommunicationShareActiveParticles(APNumberToMove, APSendList, APNumberOfReceives,
                                        APSharedList, SubgridHierarchyPointer, NumberOfSubgrids);

    }  // ENDELSE local

    /*******************************************************************/
    /****************** Copy particles back to grids. ******************/
    /*******************************************************************/

    jstart = 0;
    jend = 0;

    // Copy shared particles to grids, if any

    if (NumberOfReceives > 0) {
      std::vector<int> p_jstart(NumberOfSubgrids, 0);
      std::vector<int> p_jend(NumberOfSubgrids, 0);
      std::vector<int> active_subs;
      active_subs.reserve(NumberOfSubgrids);
      for (j = 0; j < NumberOfSubgrids && jend < NumberOfReceives; j++) {
        while (SharedList[jend].grid <= j) {
          jend++;
          if (jend == NumberOfReceives)
            break;
        }
        p_jstart[j] = jstart;
        p_jend[j] = jend;
        if (jend > jstart)
          active_subs.push_back(j);
        jstart = jend;
      }
      std::vector<int> heavy_subs;
      std::vector<int> light_subs;
      const int nas = static_cast<int>(active_subs.size());
      for (int idx = 0; idx < nas; idx++) {
        const int sj = active_subs[idx];
        const int nnew = p_jend[sj] - p_jstart[sj];
        if (ccp_max_t > 1 && (nas == 1 || (nnew >= 4096 && nnew * 2 >= NumberOfReceives))) {
          heavy_subs.push_back(sj);
        } else {
          light_subs.push_back(sj);
        }
      }
      if (!heavy_subs.empty()) {
        enzo_omp::ScopedNestedGuard heavy_in_guard(1, ccp_max_t);
        for (int sj : heavy_subs) {
          SubgridPointers[sj]->TransferSubgridParticles(
              SubgridPointers, NumberOfSubgrids, NumberToMove, p_jstart[sj], p_jend[sj], SharedList,
              KeepLocal, ParticlesAreLocal, COPY_IN);
        }
      }
      if (!light_subs.empty()) {
        const int nls = static_cast<int>(light_subs.size());
        const int ls_outer = (nls < ccp_max_t) ? nls : ccp_max_t;
        enzo_omp::ScopedNestedGuard light_in_guard(ls_outer, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ls_outer > 1) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nls; idx++) {
          if (exc_guard.failed()) {
            continue;
          }
          exc_guard.run([&]() -> int {
            const int sj = light_subs[idx];
            return SubgridPointers[sj]->TransferSubgridParticles(
                SubgridPointers, NumberOfSubgrids, NumberToMove, p_jstart[sj], p_jend[sj],
                SharedList, KeepLocal, ParticlesAreLocal, COPY_IN);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          ENZO_FAIL("Error in CommunicationCollectParticles (copy_in).\n");
        }
      }
    }

    /*******************************************************************/
    /******************** Copy stars back to grids. ********************/
    /*******************************************************************/

    jstart = 0;
    jend = 0;

    // Copy shared stars to grids, if any

    if (MoveStars) {
      if (StarNumberOfReceives > 0)
        for (j = 0; j < NumberOfSubgrids && jend < StarNumberOfReceives; j++) {
          while (StarSharedList[jend].grid <= j) {
            jend++;
            if (jend == StarNumberOfReceives)
              break;
          }

          SubgridPointers[j]->TransferSubgridStars(SubgridPointers, NumberOfSubgrids, StarsToMove,
                                                   jstart, jend, StarSharedList, KeepLocal,
                                                   ParticlesAreLocal, COPY_IN);

          jstart = jend;
        }  // ENDFOR grids

    }  // ENDIF MoveStars

    /*******************************************************************/
    /************** Copy active particles back to grids. ***************/
    /*******************************************************************/

    jstart = 0;
    jend = 0;

    // Copy shared stars to grids, if any

    if (APNumberOfReceives > 0)
      for (j = 0; j < NumberOfSubgrids && jend < APNumberOfReceives; j++) {
        while (APSharedList[jend]->ReturnGridID() <= j) {
          jend++;
          if (jend == APNumberOfReceives)
            break;
        }

        if (jstart == jend) {
          continue;
        }

        SubgridPointers[j]->TransferSubgridActiveParticles(
            SubgridPointers, NumberOfSubgrids, APNumberToMove, jstart, jend, APSharedList,
            KeepLocal, ParticlesAreLocal, COPY_IN);

        jstart = jend;
      }  // ENDFOR grids

    /************************************************************************
       If the particles and stars are only on the grid's host
       processor, set number of particles so everybody agrees. 
    ************************************************************************/

    if ((!KeepLocal && NumberOfProcessors > 1) || (ParticlesAreLocal && SyncNumberOfParticles)) {
      CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids,
                                         SubgridHierarchyPointer, NumberOfSubgrids);

    }  // ENDIF synchronize particle counts

#ifdef DEBUG_CCP
    for (i = 0; i < NumberOfGrids; i++)
      enzo::print("CCP[P{}A]: grid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i, GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
    for (i = 0; i < NumberOfSubgrids; i++)
      enzo::print("CCP[P{}A]: subgrid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i,
                  SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

#ifdef DEBUG_AP
    for (i = 0; i < NumberOfGrids; i++)
      GridHierarchyPointer[i]->GridData->DebugActiveParticles(level);
    for (i = 0; i < NumberOfSubgrids; i++)
      SubgridHierarchyPointer[i]->GridData->DebugActiveParticles(level + 1);
#endif /* DEBUG_AP */

    /* Cleanup. */

    if (SendList != SharedList && !shared_pooled)
      delete[] SharedList;
    if (!send_pooled)
      delete[] SendList;
    if (StarSendList != StarSharedList)
      delete[] StarSendList;
    delete[] StarSharedList;
    delete[] SubgridPointers;

    SendList = NULL;
    SharedList = NULL;
    StarSendList = NULL;
    StarSharedList = NULL;

  }  // ENDIF subgrid mode

  /*********************************************************************/
  //  Send all leftover particles and stars on the grids to their home
  //  processors.

  /* Create a list of particle moves and delete the particles not on
     the right processor. */

  if ((CollectMode == SIBLINGS_ONLY || CollectMode == ALLGRIDS) && NumberOfProcessors > 1) {
    int StartGrid, EndGrid, StartNum, TotalNumberToMove;
    int TotalStarsToMove;
#ifdef DEBUG_CCP
    int TotalActiveParticlesToMove, AllMovedParticles;
#ifdef USE_MPI
    int AllMovedStars, AllMovedActiveParticles;
#endif
#endif
    StartGrid = 0;
    EndGrid = 0;
    //for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
    while (EndGrid < NumberOfGrids) {
      // Make a cumulative sum of particles until we're above
      // PARTICLES_PER_LOOP, then the EndGrid will be the minimum grid
      // number on all processors.  Remember that NumberOfParticles is
      // still the number of particles stored on this processor
      // because we're going to collect all of the particles onto the
      // host processor in this routine.

      StartGrid = EndGrid;
      TotalNumberToMove = 0;
      while (TotalNumberToMove < PARTICLES_PER_LOOP && EndGrid < NumberOfGrids) {
        if (GridHierarchyPointer[EndGrid]->GridData->ReturnProcessorNumber() != MyProcessorNumber)
          TotalNumberToMove += GridHierarchyPointer[EndGrid]->GridData->ReturnNumberOfParticles();
        EndGrid++;
      }

#ifdef USE_MPI
      CommunicationAllReduceValues(&EndGrid, 1, MPI_MIN);
#endif

      /* Count particles and stars to move */

      TotalNumberToMove = 0;
      TotalStarsToMove = 0;
#ifdef DEBUG_CCP
      TotalActiveParticlesToMove = 0;
#endif
      for (i = StartGrid; i < EndGrid; i++)
        if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
          TotalNumberToMove += GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles();
          TotalStarsToMove += GridHierarchyPointer[i]->GridData->ReturnNumberOfStars();
#ifdef DEBUG_CCP
          TotalActiveParticlesToMove +=
              GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles();
#endif
        }

#ifdef DEBUG_CCP
      AllMovedParticles = TotalNumberToMove;
#ifdef USE_MPI
      AllMovedStars = TotalStarsToMove;
      AllMovedActiveParticles = TotalActiveParticlesToMove;
      int ibuffer[3];
      if (NumberOfProcessors > 1) {
        ibuffer[0] = AllMovedParticles;
        ibuffer[1] = AllMovedStars;
        ibuffer[2] = AllMovedActiveParticles;
        CommunicationAllReduceValues(ibuffer, 3, MPI_SUM);
        AllMovedParticles = ibuffer[0];
        AllMovedStars = ibuffer[1];
        AllMovedActiveParticles = ibuffer[2];
      }
#endif
      enzo::print(
          "CCP[{}]: Collecting a total of {} ({} local) particles and {} active particles over "
          "grids {}->{}.\n",
          MyProcessorNumber, AllMovedParticles, TotalNumberToMove, TotalActiveParticlesToMove,
          StartGrid, EndGrid - 1);

      for (i = StartGrid; i < EndGrid; i++)
        enzo::print("CCP[P{}BB]: grid {}, {} proc, {} particles, {} active particles\n",
                    MyProcessorNumber, i,
                    GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

      /* Count the number of particles needed to move */

      SendList = new particle_data[TotalNumberToMove];
      StarSendList = new star_data[TotalStarsToMove];

      for (i = 0; i < NumberOfProcessors; i++) {
        NumberToMove[i] = 0;
        StarsToMove[i] = 0;
        APNumberToMove[i] = 0;
      }

      StartNum = 0;
      for (j = StartGrid; j < EndGrid; j++)
        GridHierarchyPointer[j]->GridData->CollectParticles(j, NumberToMove, StartNum, Zero,
                                                            SendList, COPY_OUT);

      if (MoveStars) {
        StartNum = 0;
        for (j = StartGrid; j < EndGrid; j++)
          GridHierarchyPointer[j]->GridData->CollectStars(j, StarsToMove, StartNum, Zero,
                                                          StarSendList, COPY_OUT);
      }  // ENDIF MoveStars

      StartNum = 0;
      for (j = StartGrid; j < EndGrid; j++)
        GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, APNumberToMove, StartNum, Zero,
                                                                  APSendList, COPY_OUT);

      /* Share the particle move list */

      NumberOfReceives = 0;
      StarNumberOfReceives = 0;
      APNumberOfReceives = 0;
      CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList);
      if (MoveStars)
        CommunicationShareStars(StarsToMove, StarSendList, StarNumberOfReceives, StarSharedList);
      CommunicationShareActiveParticles(APNumberToMove, APSendList, APNumberOfReceives,
                                        APSharedList, GridHierarchyPointer, NumberOfGrids);
      /*******************************************************************/
      /****************** Copy particles back to grids. ******************/
      /*******************************************************************/

      jstart = 0;
      jend = 0;

      // Copy shared particles to grids, if any
      if (NumberOfReceives > 0)
        for (j = StartGrid; j < EndGrid && jend < NumberOfReceives; j++) {
          while (SharedList[jend].grid <= j) {
            jend++;
            if (jend == NumberOfReceives)
              break;
          }

          GridHierarchyPointer[j]->GridData->CollectParticles(j, NumberToMove, jstart, jend,
                                                              SharedList, COPY_IN);

          jstart = jend;
        }  // ENDFOR grids

#ifdef DEBUG_CCP
      for (i = StartGrid; i < EndGrid; i++)
        enzo::print("CCP[P{}CC]: grid {}, {} proc, {} particles, {} active particles\n",
                    MyProcessorNumber, i,
                    GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

      /*******************************************************************/
      /******************** Copy stars back to grids. ********************/
      /*******************************************************************/

      jstart = 0;
      jend = 0;

      if (MoveStars) {
        // Copy shared stars to grids, if any
        if (StarNumberOfReceives > 0)
          for (j = StartGrid; j < EndGrid && jend < StarNumberOfReceives; j++) {
            while (StarSharedList[jend].grid <= j) {
              jend++;
              if (jend == StarNumberOfReceives)
                break;
            }

            GridHierarchyPointer[j]->GridData->CollectStars(j, StarsToMove, jstart, jend,
                                                            StarSharedList, COPY_IN);

            jstart = jend;
          }  // ENDFOR grids

      }  // ENDIF MoveStars

      /*******************************************************************/
      /************* Copy active particles back to grids. ****************/
      /*******************************************************************/

      jstart = 0;
      jend = 0;

      // Copy shared stars to grids, if any
      if (APNumberOfReceives > 0)
        for (j = StartGrid; j < EndGrid && jend < APNumberOfReceives; j++) {
          while (APSharedList[jend]->ReturnGridID() <= j) {
            jend++;
            if (jend == APNumberOfReceives)
              break;
          }

          GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, APNumberToMove, jstart, jend,
                                                                    APSharedList, COPY_IN);

          jstart = jend;
        }  // ENDFOR grids

#ifdef DEBUG_CCP
      for (i = StartGrid; i < EndGrid; i++)
        enzo::print("CCP[P{}DD]: grid {}, {} proc, {} particles, {} active particles\n",
                    MyProcessorNumber, i,
                    GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

      /* Cleanup. */

      if (SendList != SharedList)
        delete[] SendList;
      delete[] SharedList;

      if (StarSendList != StarSharedList)
        delete[] StarSendList;
      delete[] StarSharedList;

    }  // ENDFOR grid batches

    /************************************************************************
       If the particles and stars are only on the grid's host
       processor, set number of particles so everybody agrees. 
    ************************************************************************/

    if (SyncNumberOfParticles)
      CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids);
    else {
      for (i = 0; i < NumberOfGrids; i++)
        if (MyProcessorNumber != GridHierarchyPointer[i]->GridData->ReturnProcessorNumber()) {
          GridHierarchyPointer[i]->GridData->SetNumberOfParticles(0);
          if (MoveStars)
            GridHierarchyPointer[i]->GridData->SetNumberOfStars(0);
          GridHierarchyPointer[i]->GridData->SetNumberOfActiveParticles(0);
        }
    }

#ifdef DEBUG_AP
    for (i = 0; i < NumberOfGrids; i++)
      GridHierarchyPointer[i]->GridData->DebugActiveParticles(level);
#endif /* DEBUG_AP */

  }  // ENDIF sibling grids and multi-processor

  delete[] NumberToMove;
  delete[] StarsToMove;
  delete[] APNumberToMove;

  return SUCCESS;
}
