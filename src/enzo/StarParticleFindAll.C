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
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <utility>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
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

#ifdef USE_MPI
static Eint FirstTimeCalled = TRUE;
static MPI_Datatype MPI_STAR;
#endif

/* Global communication buffers to avoid reallocations and 
   this memory fragmentation */

StarBuffer *recvBuffer = NULL, *sendBuffer = NULL;
Eint recvBufferSize = 0, sendBufferSize = 0;

void InsertStarAfter(Star *&Node, Star *&NewNode);
void DeleteStarList(Star *&Node);
Star *StarBufferToList(StarBuffer *buffer, Eint n);
Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);

Eint StarParticleFindAll(LevelHierarchyEntry *LevelArray[], Star *&AllStars) {
  Eint level, TotalNumberOfStars, LocalNumberOfStars;
  Star *LocalStars = NULL, *GridStars = NULL, *cstar = NULL;

  minStarLifetime = 1e20;
  TotalNumberOfStars = 0;
  LocalNumberOfStars = 0;

  if (AllStars != NULL)
    DeleteStarList(AllStars);

  std::vector<std::pair<Eint, grid *>> all_local_grids;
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

  /* Skip scanning all grids' particle arrays when no Star-object creation method
     is active and no Star objects exist locally (e.g., standard Cen & Ostriker
     NORMAL_STAR runs without StarParticleRadiativeFeedback). */
  const Eint star_obj_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER) | (1 << MBH_PARTICLE) |
                             (1 << COLORED_POP3_STAR) | (1 << SINK_PARTICLE);
  const bool can_create_star_objs = ((StarParticleCreation & star_obj_mask) != 0 ||
                                     BigStarFormation > 0 || StarParticleRadiativeFeedback == TRUE);
  if (!any_existing_stars && !can_create_star_objs) {
    if (NumberOfProcessors == 1) {
      AllStars = NULL;
      return SUCCESS;
    }
  } else {
    const Eint nloc_all = static_cast<Eint>(all_local_grids.size());
    std::vector<std::uint8_t> gpu_cand_status(static_cast<std::size_t>(nloc_all), 2);
    if (enzo::level::LevelPipeline::DeviceOffloadActive() && nloc_all > 0) {
      std::vector<grid *> gptrs(static_cast<std::size_t>(nloc_all));
      for (Eint idx = 0; idx < nloc_all; ++idx) {
        gptrs[static_cast<std::size_t>(idx)] = all_local_grids[idx].second;
      }
      enzo::level::LevelPipeline::ScanNewStarParticleCandidatesDevice(gptrs.data(), nloc_all,
                                                                      gpu_cand_status.data());
    }
    const Eint sf_max_t = static_cast<Eint>(enzo_omp::max_threads());
    Eint tot_p = 0;
    for (Eint idx = 0; idx < nloc_all; idx++) {
      if (gpu_cand_status[static_cast<std::size_t>(idx)] != 0 ||
          all_local_grids[idx].second->ReturnNumberOfStars() > 0) {
        tot_p += all_local_grids[idx].second->ReturnNumberOfParticles();
      }
    }
    std::vector<Eint> heavy_idx;
    std::vector<Eint> light_idx;
    heavy_idx.reserve(nloc_all);
    light_idx.reserve(nloc_all);
    for (Eint idx = 0; idx < nloc_all; idx++) {
      const bool need_find = (gpu_cand_status[static_cast<std::size_t>(idx)] != 0);
      const bool need_upd = (all_local_grids[idx].second->ReturnNumberOfStars() > 0);
      if (!need_find && !need_upd) {
        continue;
      }
      const Eint np = all_local_grids[idx].second->ReturnNumberOfParticles();
      if (sf_max_t > 1 && (nloc_all == 1 || (np >= 8192 && np * 5 >= tot_p * 2))) {
        heavy_idx.push_back(idx);
      } else {
        light_idx.push_back(idx);
      }
    }
    Eint star_err = 0;
    if (!heavy_idx.empty()) {
      enzo_omp::ScopedNestedGuard sf_hguard(1, sf_max_t);
      for (Eint idx : heavy_idx) {
        const Eint lv = all_local_grids[idx].first;
        grid *g = all_local_grids[idx].second;
        if (g->UpdateStarParticles(lv) == FAIL)
          star_err = 1;
        if (gpu_cand_status[static_cast<std::size_t>(idx)] != 0 &&
            g->FindNewStarParticles(lv) == FAIL)
          star_err = 2;
      }
    }
    if (!light_idx.empty() && star_err == 0) {
      const Eint nlight = static_cast<Eint>(light_idx.size());
      enzo_omp::ScopedNestedGuard sf_lguard((nlight < sf_max_t) ? nlight : sf_max_t, 1);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nlight > 1) schedule(dynamic, 1)
#endif
      for (Eint li = 0; li < nlight; li++) {
        if (exc_guard.failed()) {
          continue;
        }
        exc_guard.run([&]() -> Eint {
          const Eint idx = light_idx[li];
          const Eint lv = all_local_grids[idx].first;
          grid *g = all_local_grids[idx].second;
          if (g->UpdateStarParticles(lv) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            star_err = 1;
          }
          if (gpu_cand_status[static_cast<std::size_t>(idx)] != 0 &&
              g->FindNewStarParticles(lv) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            star_err = 2;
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

    for (Eint idx = 0; idx < nloc_all; idx++) {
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
    Eint i;
    if (FirstTimeCalled) {
      MPI_Type_contiguous(sizeof(StarBuffer), MPI_BYTE, &MPI_STAR);
      MPI_Type_commit(&MPI_STAR);
      FirstTimeCalled = FALSE;
    }

    /* Gather a list of particle counts on each processor */

    std::int32_t *nCount = new std::int32_t[NumberOfProcessors];
    std::int32_t *displace = new std::int32_t[NumberOfProcessors];

    const std::int32_t local_stars_i32 = static_cast<std::int32_t>(LocalNumberOfStars);
    MPI_Allgather(&local_stars_i32, 1, MPI_INT, nCount, 1, MPI_INT, MPI_COMM_WORLD);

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
        recvBufferSize = static_cast<Eint>(recv_cap);
        recvBuffer = new StarBuffer[recvBufferSize];
      }
      if (LocalNumberOfStars > 0) {
        const std::size_t send_cap = enzo_ceil_pow2(static_cast<std::size_t>(LocalNumberOfStars));
        if (static_cast<std::size_t>(sendBufferSize) > 2 * send_cap) {
          // Avoiding sendBuffer occurs memories which exceed 2 times of the powers of buffer space
          // which has minimum space to contain LocalNumberOfStars.
          delete[] sendBuffer;
          sendBufferSize = 0;
        }
        if (LocalNumberOfStars > sendBufferSize) {
          if (sendBufferSize > 0) {
            delete[] sendBuffer;
          }
          sendBufferSize = static_cast<Eint>(send_cap);
          sendBuffer = new StarBuffer[sendBufferSize];
        }
      }
      if (LocalNumberOfStars > 0) {
        LocalStars->StarListToBuffer(sendBuffer, LocalNumberOfStars);
      } else {
        // Due to No local star, reinitialise sendbuffer.
        // release memories and reset sendBufferSize.
        if (sendBufferSize > 0) {
          delete[] sendBuffer;
          sendBufferSize = 0;
        }
        sendBuffer = NULL;
      }

      /* Share all data with all processors */

      MPI_Allgatherv(sendBuffer, LocalNumberOfStars, MPI_STAR, recvBuffer, nCount, displace,
                     MPI_STAR, MPI_COMM_WORLD);

      AllStars = StarBufferToList(recvBuffer, TotalNumberOfStars);

      /* Re-assign CurrentGrid pointers to local particles */

      Eint i0, i1;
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

  return SUCCESS;
}
