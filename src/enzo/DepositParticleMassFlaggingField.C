/***********************************************************************
/
/  COMMUNICATION ROUTINE: SUM PARTICLE MASS FLAGGING FIELD
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   
/
/  PURPOSE:
/
************************************************************************/
#define NO_TIMING

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <cmath>
#include <map>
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
#include "StarParticleData.h"
#include "StarTypeDescriptors.h"
#include "communication.h"
#include "SortCompareFunctions.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"

void my_exit(int status);
double ReturnWallTime(void);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int CommunicationBufferPurge(void);
std::int32_t compare_proc1(const void *a, const void *b);
std::int32_t compare_grid1(const void *a, const void *b);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace {

struct IndivMustRefineBoxPOD {
  Coord pos[3];
  Coord half_width;
};

void DepositIndividualStarMustRefineFlagging(LevelHierarchyEntry *LevelArray[], int level,
                                             int ParticleMassMethod, int MustRefineMethod,
                                             bool AllLocal) {
  if (MustRefineMethod == INT_UNDEFINED || LevelArray[level] == NULL) {
    return;
  }
  // Collective gate: globally identical parameter check across all MPI ranks.
  const bool nsm_enabled = (enzo::star::GlobalPopIIINSMParams().enabled != 0);
  if (!(STARMAKE_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(INDIVIDUAL_STAR) ||
        (nsm_enabled && STARFEED_METHOD(POP3_STAR)))) {
    return;
  }

  auto &params = enzo::star::GlobalIndividualStarParams();
  const int target_level =
      (params.refine_to_level >= 0) ? params.refine_to_level : MustRefineParticlesRefineToLevel;
  if (target_level <= 0 || level >= target_level || level >= MaximumRefinementLevel) {
    return;
  }

  const FLOAT time_now = LevelArray[level]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               time_now) == FAIL) {
    return;
  }

  const Coord level_dx = LevelArray[level]->GridData->GetCellWidthSafe(0);
  if (!(level_dx > static_cast<Coord>(0))) {
    return;
  }
  Coord half_width = static_cast<Coord>(std::max(1, params.refine_buffer_size)) * level_dx;
  if (params.refine_to_physical_radius_pc > static_cast<Real>(0)) {
    const Coord phys_hw =
        static_cast<Coord>(1.0001 * static_cast<double>(params.refine_to_physical_radius_pc) *
                           pc_cm / static_cast<double>(LengthUnits));
    half_width = std::max(level_dx, phys_hw);
  }
  const double refine_lead_code = std::max(
      0.0, static_cast<double>(params.refine_time_myr) * Myr_s / static_cast<double>(TimeUnits));

  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, level, level);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const auto &lvl_leaves = aabb.level_leaves(level);
  if (lvl_leaves.empty()) {
    return;
  }

  const auto &table = enzo::particles::RankStarTable::instance();
  const auto &recs = table.records();
  std::vector<IndivMustRefineBoxPOD> local_boxes;
  std::map<int, std::vector<IndivMustRefineBoxPOD>> peer_sends;
  std::vector<int> hit_leaves;
  std::vector<int> remote_ranks;

  for (int i = 0; i < static_cast<int>(recs.size()); ++i) {
    const auto &r = recs[static_cast<std::size_t>(i)];
    const int abs_t = enzo::abs(r.type);
    const auto *sc = table.indiv_sidecar_for_record(i);
    const bool is_nsb = (abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY);
    const bool is_pop3_binary =
        nsm_enabled && (abs_t == PARTICLE_TYPE_SINGLE_STAR) && (sc != nullptr) &&
        (sc->binary_stage != 0U || sc->secondary_birth_mass_msun > static_cast<Real>(0));
    if (!enzo::star::IsIndividualStarFamilyType(r.type) && !is_nsb && !is_pop3_binary) {
      continue;
    }
    double mproj = (sc != nullptr && sc->birth_mass_msun > static_cast<Real>(0))
                       ? static_cast<double>(sc->birth_mass_msun)
                       : static_cast<double>(r.mass_msun);
    if (sc != nullptr &&
        sc->binary_stage ==
            static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive) &&
        sc->secondary_birth_mass_msun > static_cast<Real>(0)) {
      mproj = static_cast<double>(sc->secondary_birth_mass_msun);
    }

    bool need_refine = false;
    if (enzo::star::IsMultiElementStarFeedbackFlag(r.feedback_flag) ||
        (is_pop3_binary && r.feedback_flag == SUPERNOVA)) {
      need_refine = true;
    }
    if (!need_refine && params.refine_for_radiation != 0 &&
        (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR || abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
         is_pop3_binary) &&
        mproj >= static_cast<double>(params.radiation_min_mass) &&
        time_now <= r.birth_time + static_cast<Coord>(r.lifetime)) {
      need_refine = true;
    }
    if (!need_refine) {
      bool will_sn = false;
      if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR) {
        will_sn = (mproj >= static_cast<double>(params.snii_mass_cutoff) &&
                   mproj < static_cast<double>(params.direct_collapse_threshold));
      } else if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII &&
                 PopIIISupernovaExplosions == TRUE) {
        will_sn = ((mproj >= static_cast<double>(params.type2_lower_mass) &&
                    mproj <= static_cast<double>(params.type2_upper_mass)) ||
                   (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                    mproj <= static_cast<double>(params.pisn_upper_mass)));
      } else if (is_pop3_binary) {
        will_sn = enzo::star::WillPopIIIExplode(mproj, PopIIISupernovaExplosions == TRUE);
      } else if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_WD && sc != nullptr &&
                 sc->snia_channel >= 0) {
        will_sn = true;
      } else if (is_nsb) {
        will_sn = true;
      }
      if (will_sn) {
        const double time_to_sn =
            static_cast<double>((r.birth_time + static_cast<Coord>(r.lifetime)) - time_now);
        if (time_to_sn <= refine_lead_code) {
          need_refine = true;
        }
      }
    }
    if (!need_refine) {
      continue;
    }

    IndivMustRefineBoxPOD box{};
    for (int d = 0; d < 3; ++d) {
      box.pos[d] = r.pos[d];
    }
    box.half_width = half_width;

    aabb.query_overlapping_grids(level, box.pos, box.half_width, /*include_ghost_reach=*/false,
                                 hit_leaves);
    bool hits_local = false;
    remote_ranks.clear();
    for (int li : hit_leaves) {
      const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
      if (owner == MyProcessorNumber) {
        hits_local = true;
      } else if (!AllLocal && owner >= 0 && owner < NumberOfProcessors) {
        remote_ranks.push_back(owner);
      }
    }
    if (hits_local) {
      local_boxes.push_back(box);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      for (int dst : remote_ranks) {
        peer_sends[dst].push_back(box);
      }
    }
  }

#ifdef USE_MPI
  if (!AllLocal && NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<IndivMustRefineBoxPOD>(
        peer_sends, enzo::mpi::Tag::kIndivStarMustRefineNbx, MPI_COMM_WORLD, local_boxes);
  }
#endif

  if (local_boxes.empty()) {
    return;
  }

  const int ref_method =
      (ParticleMassMethod != INT_UNDEFINED) ? ParticleMassMethod : MustRefineMethod;
  Real base_min_mass = MinimumMassForRefinement[ref_method];
  if (!(base_min_mass > static_cast<Real>(0))) {
    base_min_mass = static_cast<Real>(1.0);
  }
  const Real mrp_mass =
      (ProblemType == 28)
          ? static_cast<Real>(0)
          : (static_cast<Real>(1.001) * base_min_mass *
             enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[ref_method]));

  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < ndim; ++d) {
    dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
    per[d] =
        (DomainRightEdge[d] > DomainLeftEdge[d]) &&
        (DomainLeftBoundaryCondition[d] == periodic || DomainRightBoundaryCondition[d] == periodic);
  }

  for (const auto &box : local_boxes) {
    aabb.query_overlapping_grids(level, box.pos, box.half_width, /*include_ghost_reach=*/false,
                                 hit_leaves);
    for (int li : hit_leaves) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
      if (lf.owner_proc != MyProcessorNumber || lf.grid_ptr == nullptr) {
        continue;
      }
      grid *g = lf.grid_ptr;
      if (g->GetParticleMassFlaggingFieldHost() == nullptr) {
        g->ClearParticleMassFlaggingField();
      }
      Real *pmff = g->GetParticleMassFlaggingFieldHost();
      if (pmff == nullptr) {
        continue;
      }

      for (int k = lf.start_index[2]; k <= ((ndim > 2) ? lf.end_index[2] : lf.start_index[2]);
           ++k) {
        if (ndim > 2) {
          const Coord cz =
              lf.left_edge[2] +
              (static_cast<Coord>(k - lf.start_index[2]) + static_cast<Coord>(0.5)) * lf.dx[2];
          Coord dz = std::fabs(cz - box.pos[2]);
          if (per[2] && dom_w[2] - dz < dz) {
            dz = dom_w[2] - dz;
          }
          if (dz > box.half_width) {
            continue;
          }
        }
        for (int j = lf.start_index[1]; j <= ((ndim > 1) ? lf.end_index[1] : lf.start_index[1]);
             ++j) {
          if (ndim > 1) {
            const Coord cy =
                lf.left_edge[1] +
                (static_cast<Coord>(j - lf.start_index[1]) + static_cast<Coord>(0.5)) * lf.dx[1];
            Coord dy = std::fabs(cy - box.pos[1]);
            if (per[1] && dom_w[1] - dy < dy) {
              dy = dom_w[1] - dy;
            }
            if (dy > box.half_width) {
              continue;
            }
          }
          for (int i = lf.start_index[0]; i <= lf.end_index[0]; ++i) {
            const Coord cx =
                lf.left_edge[0] +
                (static_cast<Coord>(i - lf.start_index[0]) + static_cast<Coord>(0.5)) * lf.dx[0];
            Coord dx_c = std::fabs(cx - box.pos[0]);
            if (per[0] && dom_w[0] - dx_c < dx_c) {
              dx_c = dom_w[0] - dx_c;
            }
            if (dx_c <= box.half_width) {
              const int idx = (k * lf.dims[1] + j) * lf.dims[0] + i;
              if (pmff[idx] < mrp_mass) {
                pmff[idx] = mrp_mass;
              }
            }
          }
        }
      }
    }
  }
}

}  // namespace

int DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], int level, bool AllLocal) {
  /* Check if there are any grids on this level, and if we're already
     at the maximum refinement level. */

  if (LevelArray[level] == NULL)
    return SUCCESS;

  if (level >= MaximumRefinementLevel)
    return SUCCESS;

  /* Check if there's we're refining by particle mass or must-refine
     particles. */

  int method, ParticleMassMethod = INT_UNDEFINED, MustRefineMethod = INT_UNDEFINED;
  bool ParticleFlaggingOn = false;

  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    ParticleFlaggingOn |= (CellFlaggingMethod[method] == 4 || CellFlaggingMethod[method] == 8);
    if (CellFlaggingMethod[method] == 4)
      ParticleMassMethod = method;
    if (CellFlaggingMethod[method] == 8)
      MustRefineMethod = method;
  }

  if (!ParticleFlaggingOn) {
    //fprintf(stdout, "DepositParticleMassFlaggingField not needed!\n");
    return SUCCESS;
  }

  if (enzo::particles::DepositRankParticleFlaggingLevel(LevelArray, level, ParticleMassMethod,
                                                        MustRefineMethod,
                                                        AllLocal || NumberOfProcessors == 1)) {
    DepositIndividualStarMustRefineFlagging(LevelArray, level, ParticleMassMethod, MustRefineMethod,
                                            AllLocal || NumberOfProcessors == 1);
    return SUCCESS;
  }

  LevelHierarchyEntry *Temp;

  if (NumberOfProcessors == 1 || AllLocal) {
    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<grid *> local_grids;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
        local_grids.push_back(Temp->GridData);
    }
    const int nloc = static_cast<int>(local_grids.size());
    const int max_t = static_cast<int>(enzo_omp::max_threads());
    int total_p = 0;
    for (int gi = 0; gi < nloc; gi++)
      total_p += local_grids[gi]->ReturnNumberOfParticles();
    std::vector<grid *> heavy_grids;
    std::vector<grid *> light_grids;
    heavy_grids.reserve(nloc);
    light_grids.reserve(nloc);
    for (int gi = 0; gi < nloc; gi++) {
      const int np = local_grids[gi]->ReturnNumberOfParticles();
      if (max_t > 1 && (nloc == 1 || (np >= 4096 && np * 2 >= total_p))) {
        heavy_grids.push_back(local_grids[gi]);
      } else {
        light_grids.push_back(local_grids[gi]);
      }
    }
    int failed = FALSE;
    if (!heavy_grids.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, max_t);
      for (grid *g : heavy_grids) {
        if (g->SetParticleMassFlaggingField(level, ParticleMassMethod, MustRefineMethod) == FAIL) {
          failed = TRUE;
        }
      }
    }
    if (!light_grids.empty() && !failed) {
      const int nlight = static_cast<int>(light_grids.size());
      const int light_outer = (nlight < max_t) ? nlight : max_t;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, 1);
      enzo_omp::ParallelExceptionGuard light_exc;
#ifdef _OPENMP
#pragma omp parallel for if (light_outer > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < nlight; gi++) {
        if (light_exc.run([&]() {
              return light_grids[gi]->SetParticleMassFlaggingField(level, ParticleMassMethod,
                                                                   MustRefineMethod);
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          failed = TRUE;
        }
      }
      if (light_exc.check_or_rethrow() == FAIL) {
        failed = TRUE;
      }
    }
    if (failed) {
      ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
    }

    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  }  // ENDIF serial

  else {
#ifdef USE_MPI

    HierarchyEntry **Grids;
    int i, proc, grid1, NumberOfGrids;
    int TotalNumberOfRecv;
#ifdef TIMING
    int TotalNumberOfSends = 0;
#endif
    two_int *SendList = NULL;
    two_int *SharedList = NULL;

    /* Make a grid array */

    NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

    /* Determine which processors will be sending flagging fields to
       this processor, bucketed per destination rank for MPI-3 NBX. */

    std::map<int, std::vector<two_int>> peer_sends;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      proc = Grids[grid1]->GridData->ReturnProcessorNumber();
      if (Grids[grid1]->GridData->ReturnNumberOfParticles() > 0 && proc != MyProcessorNumber) {
        // Destination processor needs the sending processor number.
        peer_sends[proc].push_back({grid1, MyProcessorNumber});
#ifdef TIMING
        TotalNumberOfSends++;
#endif
      }
    }

#ifdef TIMING
    double t0 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: Before NBX, TotalNumberOfSends = {}\n", TotalNumberOfSends);
#endif

    std::vector<two_int> recv_vec;
    enzo::mpi::SparseExchangeNBXCollect<two_int>(peer_sends, enzo::mpi::Tag::kDepositPmFlagNbx,
                                                 MPI_COMM_WORLD, recv_vec);

    TotalNumberOfRecv = static_cast<int>(recv_vec.size());
    SharedList = new two_int[TotalNumberOfRecv];
    if (TotalNumberOfRecv > 0) {
      std::copy(recv_vec.begin(), recv_vec.end(), SharedList);
    }

#ifdef TIMING
    double t1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: After NBX, TotalNumberOfRecv = {} :: {:g} seconds\n",
                  TotalNumberOfRecv, t1 - t0);
#endif

    std::sort(SharedList, SharedList + TotalNumberOfRecv, cmp_grid1());

    int *SendProcs;
    int nSends;
    int count = 0;

#ifdef TIMING
    tt0 = ReturnWallTime();
#endif

    /* Post receives across all grids in one pass */

    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;

    if (TotalNumberOfRecv > 0) {
      for (grid1 = 0; grid1 < NumberOfGrids && count < TotalNumberOfRecv; grid1++) {
        nSends = 0;
        while (SharedList[count].grid <= grid1) {
          count++;
          nSends++;
          if (count == TotalNumberOfRecv)
            break;
        }

        if (nSends > 0) {
          SendProcs = new int[nSends];
          for (i = 0; i < nSends; i++)
            SendProcs[i] = SharedList[count - i - 1].proc;
          if (Grids[grid1]->GridData->SetParticleMassFlaggingField(
                  level, ParticleMassMethod, MustRefineMethod, SendProcs, nSends) == FAIL) {
            ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(receive).\n");
          }
          delete[] SendProcs;
        }  // ENDIF nSends > 0
      }  // ENDFOR grids
    }  // ENDIF TotalNumberOfRecv > 0

    /* Calculate and send field: issue remote MPI sends on master thread,
       then process local grids concurrently with OpenMP. */

    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<int> local_pmf_grids;
    local_pmf_grids.reserve(NumberOfGrids);
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_pmf_grids.push_back(grid1);
      } else {
        if (Grids[grid1]->GridData->SetParticleMassFlaggingField(level, ParticleMassMethod,
                                                                 MustRefineMethod) == FAIL) {
          ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
        }
      }
    }
    const int nloc_pmf = static_cast<int>(local_pmf_grids.size());
    int pmf_failed = FALSE;
    enzo_omp::ParallelExceptionGuard pmf_exc;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_pmf > 1) schedule(dynamic, 1)
#endif
    for (int idx = 0; idx < nloc_pmf; idx++) {
      if (pmf_exc.run([&]() {
            return Grids[local_pmf_grids[idx]]->GridData->SetParticleMassFlaggingField(
                level, ParticleMassMethod, MustRefineMethod);
          }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        pmf_failed = TRUE;
      }
    }
    if (pmf_exc.check_or_rethrow() == FAIL || pmf_failed) {
      ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(local send).\n");
    }

    /* Wait for the receives and sum field */

    if (CommunicationReceiveHandler() == FAIL)
      ENZO_FAIL("CommunicationReceiveHandler() failed!\n");

#ifdef TIMING
    tt1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("DPMFlag: Finished comm. pass over {} grids in {:g} seconds.\n", NumberOfGrids,
                  tt1 - tt0);
#endif

    CommunicationBufferPurge();

    // Set communication direction back to its default
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

    delete[] SendList;
    delete[] SharedList;
    delete[] Grids;

#endif /* USE_MPI */

  }  // ENDELSE serial

  DepositIndividualStarMustRefineFlagging(LevelArray, level, ParticleMassMethod, MustRefineMethod,
                                          AllLocal || NumberOfProcessors == 1);

  return SUCCESS;
}

/***********************************************************************/

std::int32_t compare_grid1(const void *a, const void *b) {
  struct two_int *ia = (struct two_int *)a;
  struct two_int *ib = (struct two_int *)b;
  if (ia->grid - ib->grid < 0)
    return -1;
  else if (ia->grid - ib->grid > 0)
    return 1;
  return 0;
}
/***********************************************************************/

std::int32_t compare_proc1(const void *a, const void *b) {
  struct two_int *ia = (struct two_int *)a;
  struct two_int *ib = (struct two_int *)b;
  if (ia->proc - ib->proc < 0)
    return -1;
  else if (ia->proc - ib->proc > 0)

    return 1;
  return 0;
}
