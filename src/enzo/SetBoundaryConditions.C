/***********************************************************************
/
/  SET BOUNDARY CONDITIONS (CALLED BY EVOLVE LEVEL)
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modifiedN:  Robert Harkness
/  date:       February, 2008
/
/  PURPOSE:
/=======================================================================
/  This routine sets all the boundary conditions for Grids by either
/   interpolating from their parents or copying from sibling grids.
/
/   This is part of a collection of routines called by EvolveLevel.
/   These have been optimized for enhanced message passing
/   performance by performing two passes -- one which generates
/   sends and the second which receives them.
/
/  modified: Robert Harkness, December 2007
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "EnzoLevelPipeline.h"
#include "BrickBatch.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"

/* function prototypes */

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

namespace enzo::amr {
bool ExchangeAndInterpolateParentBoundariesHost(HierarchyEntry *Grids[], int NumberOfGrids,
                                                int level, BoundaryFieldTarget target);
bool ExchangeAndInterpolateParentBoundariesDevice(HierarchyEntry *Grids[], int NumberOfGrids,
                                                  int level, BoundaryFieldTarget target);
}  // namespace enzo::amr

/*
 * SetBoundaryConditionsImpl
 *
 * Purpose & Pipeline Role:
 *   Populates ghost zones for all grids on `level` from external boundaries
 *   (level 0) or parent prolongation (`level > 0`), exchanges overlapping
 *   sibling zones, and applies external reflecting boundaries. Invoked via
 *   `SetBoundaryConditions` or `SetBoundaryConditionsDeferred` during
 *   `EvolveLevel` for either baryon fields or gravitational accelerations.
 *
 * Mechanics & Target Dispatch:
 *   - Runs two iterations when `ShearingBoundaryDirection != -1` (shearing box
 *     passes), otherwise one. Selects `CopyAccelerationZonesFromGrid` vs.
 *     `CopyZonesFromGrid` via `copy_fn` based on `target`.
 *   - Uses `ExchangeAndInterpolateParentBoundariesHost` on `level > 0` when
 *     available; otherwise falls back to three-pass non-blocking MPI
 *     (`POST_RECEIVE`, `SEND` overlapped with local work, and
 *     `CommunicationReceiveHandler`).
 *   - When `defer_sibling_session != nullptr` (non-shearing, and either accel
 *     mode or non-MHD-CT), starts an asynchronous `SiblingHaloSession` instead
 *     of completing sibling copies synchronously and skips reflecting BCs.
 *
 * Algorithm Steps (matching inline markers):
 *   - Step 1 (Parent/External BCs): Coalesced host path or three-pass MPI
 *     external BC fill (`level == 0`) / parent interpolation (`level > 0`).
 *   - Step 2 (Sibling Overlaps): Deferred `SiblingHaloSession::begin`, fast
 *     `TryExchangeSiblingHalos`, or three-pass MPI sibling overlap copies.
 *   - Step 3 (External Reflections): Applies `CheckForExternalReflections`
 *     when not deferring sibling halos and any face is reflecting.
 *
 * MPI / OpenMP / GPU Residency & Invariants:
 *   - Cross-rank passes execute across all ranks with
 *     `CommunicationDirection` restored to `COMMUNICATION_SEND_RECEIVE` at the
 *     end of each loop iteration. Local CPU loops balance work with LPT
 *     sorting, `ScopedNestedGuard`, and `ParallelExceptionGuard`; GPU offload
 *     dispatches batched parent interpolation via
 *     `InterpolateBoundaryFromParentBatch`.
 */
static int SetBoundaryConditionsImpl(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList SiblingList[], int level,
                                     TopGridData *MetaData, ExternalBoundary *Exterior,
                                     [[maybe_unused]] LevelHierarchyEntry *Level,
                                     enzo::amr::SiblingHaloSession *defer_sibling_session,
                                     enzo::amr::BoundaryFieldTarget target) {
  int loopEnd = (ShearingBoundaryDirection != -1) ? 2 : 1;
  const bool accel_mode = enzo::amr::is_accel_target(target);
  using CopyOverlapFn = int (grid::*)(grid *, FLOAT[]);
  const CopyOverlapFn copy_fn =
      accel_mode ? static_cast<CopyOverlapFn>(&grid::CopyAccelerationZonesFromGrid)
                 : static_cast<CopyOverlapFn>(&grid::CopyZonesFromGrid);

  int grid1, grid2, loop;

  LCAPERF_START("SetBoundaryConditions");
  TIMER_START("SetBoundaryConditions");

  auto apply_level0_external_bcs = [&]() -> int {
    /* Skip external BCs in accel mode. ProblemTypes 2/3/4/9/31/201 and
       OOC_BOUNDARY remain serial because they touch shared/OOC state. */
    if (accel_mode || Exterior == nullptr) {
      return SUCCESS;
    }
    bool safe_parallel_ext = (ProblemType != 2 && ProblemType != 3 && ProblemType != 4 &&
                              ProblemType != 9 && ProblemType != 31 && ProblemType != 201);
#ifdef OOC_BOUNDARY
    safe_parallel_ext = false;
#endif
    if (safe_parallel_ext && !enzo::level::LevelPipeline::DeviceOffloadActive()) {
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1) schedule(dynamic, 1)
#endif
      for (int g_ext = 0; g_ext < NumberOfGrids; g_ext++) {
        exc_guard.run(
            [&]() -> int { return Grids[g_ext]->GridData->SetExternalBoundaryValues(Exterior); });
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        return FAIL;
      }
    } else {
      for (int g_ext = 0; g_ext < NumberOfGrids; g_ext++) {
        CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
        Grids[g_ext]->GridData->SetExternalBoundaryValues(Exterior);
      }
    }
    return SUCCESS;
  };

  for (loop = 0; loop < loopEnd; loop++) {
#ifdef FORCE_MSG_PROGRESS
    CommunicationBarrier();
#endif

    if (loop == 0) {
      enzo_omp::ScopedProfile prof_sbc(enzo_omp::PROF_EL_SBC_PARENT, level);
      TIME_MSG("Interpolating boundaries from parent");

      if (traceMPI)
        enzo::print(tracePtr, "SBC loop\n");

      /* Step 1 (Parent/External BCs) - FIRST PASS: post receive buffers for
         cross-rank parent exchanges without copying data yet. */

      LCAPERF_START("SetBC_Parent");

      const bool used_coalesced_parent =
          (level > 0) &&
          ((enzo::target::gpu_active() && enzo::amr::ExchangeAndInterpolateParentBoundariesDevice(
                                              Grids, NumberOfGrids, level, target)) ||
           enzo::amr::ExchangeAndInterpolateParentBoundariesHost(Grids, NumberOfGrids, level,
                                                                 target));

      if (!used_coalesced_parent) {
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;

        if (level == 0) {
          if (apply_level0_external_bcs() == FAIL) {
            return FAIL;
          }
        } else if (NumberOfProcessors > 1) {
          /* Post receives only for owned children whose parent is remote. */
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            const int child_proc = Grids[grid1]->GridData->ReturnProcessorNumber();
            const int parent_proc = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
            if (child_proc == MyProcessorNumber && parent_proc != MyProcessorNumber) {
              CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
              Grids[grid1]->GridData->InterpolateBoundaryFromParent(
                  Grids[grid1]->ParentGrid->GridData, target);
            }
          }
        }

        /* -------------- SECOND PASS ----------------- */
        /* Now we generate all the sends, and do all the computation
         for grids which are on the same processor as well. */

        CommunicationDirection = COMMUNICATION_SEND;
        if (level > 0) {
          std::vector<int> local_parent_grids;
          local_parent_grids.reserve(NumberOfGrids);
          double tot_w = 0.0;
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            const int child_proc = Grids[grid1]->GridData->ReturnProcessorNumber();
            const int parent_proc = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
            if (child_proc == MyProcessorNumber && parent_proc == MyProcessorNumber) {
              local_parent_grids.push_back(grid1);
              tot_w += static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
            } else if (child_proc == MyProcessorNumber || parent_proc == MyProcessorNumber) {
              Grids[grid1]->GridData->InterpolateBoundaryFromParent(
                  Grids[grid1]->ParentGrid->GridData, target);
            }
          }
          const int nlocal = static_cast<int>(local_parent_grids.size());
          /* Offload strictly local pairs in one GPU batch; on CPU sort by
             active size (LPT) to balance nested vs. outer OpenMP work. */
          if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
            if (nlocal > 0) {
              if (grid::InterpolateBoundaryFromParentBatch(Grids, local_parent_grids.data(), nlocal,
                                                           target) == FAIL) {
                ENZO_FAIL("Error in grid::InterpolateBoundaryFromParentBatch.");
              }
            }
          } else {
            if (nlocal > 1) {
              std::sort(local_parent_grids.begin(), local_parent_grids.end(), [&](int a, int b) {
                return Grids[a]->GridData->GetActiveSize() > Grids[b]->GridData->GetActiveSize();
              });
            }
            const int sbc_max_t = static_cast<int>(enzo_omp::max_threads());
            std::vector<int> heavy_sbc;
            std::vector<int> light_sbc;
            heavy_sbc.reserve(nlocal);
            light_sbc.reserve(nlocal);
            const double sbc_heavy_cut = (sbc_max_t > 1) ? (tot_w * 0.45) : 1.0e30;
            for (int idx = 0; idx < nlocal; idx++) {
              const int g1 = local_parent_grids[idx];
              const double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
              if (sbc_max_t > 1 && (nlocal == 1 || (w >= 32768.0 && w > sbc_heavy_cut))) {
                heavy_sbc.push_back(g1);
              } else {
                light_sbc.push_back(g1);
              }
            }
            /* Run dominant grids (>= 32768 cells and > 45% of local work)
               serially with full inner threads before dispatching smaller
               grids to an outer dynamic pool via `ScopedNestedGuard`. */
            if (!heavy_sbc.empty()) {
              enzo_omp::ScopedNestedGuard heavy_sbc_guard(1, sbc_max_t);
              for (int g1 : heavy_sbc)
                Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData,
                                                                   target);
            }
            const int nlight_sbc = static_cast<int>(light_sbc.size());
            if (nlight_sbc == 1) {
              enzo_omp::ScopedNestedGuard single_sbc_guard(1, sbc_max_t);
              const int g1 = light_sbc[0];
              Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData,
                                                                 target);
            } else if (nlight_sbc > 1) {
              /* Outer-only dynamic pool with exception capture across threads. */
              const int sbc_outer = (nlight_sbc < sbc_max_t) ? nlight_sbc : sbc_max_t;
              enzo_omp::ScopedNestedGuard sbc_guard(sbc_outer, 1);
              enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (sbc_outer > 1) schedule(dynamic, 1)
#endif
              for (int idx = 0; idx < nlight_sbc; idx++) {
                const int g1 = light_sbc[idx];
                exc_guard.run([&]() -> int {
                  return Grids[g1]->GridData->InterpolateBoundaryFromParent(
                      Grids[g1]->ParentGrid->GridData, target);
                });
              }
              if (exc_guard.check_or_rethrow() == FAIL) {
                return FAIL;
              }
            }
          }
        }

        /* -------------- THIRD PASS ----------------- */
        /* In this final step, we get the messages as they come in and
         then match them to the methods which generate the receive
         handle. */

        if (NumberOfProcessors > 1) {
          if (CommunicationReceiveHandler() == FAIL)
            ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
        }
      }  // if (!used_coalesced_parent_host)

      LCAPERF_STOP("SetBC_Parent");
    }
    TIME_MSG("Copying zones in SetBoundaryConditions");
    LCAPERF_START("SetBC_Siblings");
    {
      enzo_omp::ScopedProfile prof_sib(enzo_omp::PROF_EL_SBC_SIB, level);
      if (defer_sibling_session != nullptr && ShearingBoundaryDirection == -1 &&
          (accel_mode || !enzo::hydro::is_mhd_ct(HydroMethod))) {
        if (defer_sibling_session->begin(Grids, 0, NumberOfGrids, SiblingList, MetaData, level,
                                         /*async_local_d2d=*/true, target) == FAIL) {
          ENZO_FAIL("SiblingHaloSession::begin failed!\n");
        }
      } else if (!enzo::level::LevelPipeline::TryExchangeSiblingHalos(
                     Grids, 0, NumberOfGrids, SiblingList, MetaData, level, target)) {
        /* Step 2 (Sibling Overlaps) - FIRST PASS: post cross-rank receives. */

        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;

        if (NumberOfProcessors > 1) {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            if (Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              continue;
            }
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              if (sib->ReturnProcessorNumber() != MyProcessorNumber) {
                Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                        MetaData->RightFaceBoundaryCondition,
                                                        copy_fn);
              }
            }
          }
        }

        /* -------------- SECOND PASS ----------------- */
        /* b) Copy any overlapping zones for sibling grids.  */

        CommunicationDirection = COMMUNICATION_SEND;
        if (NumberOfProcessors > 1) {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            const int p1 = Grids[grid1]->GridData->ReturnProcessorNumber();
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              const int p2 = sib->ReturnProcessorNumber();
              if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
                Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                        MetaData->RightFaceBoundaryCondition,
                                                        copy_fn);
              }
            }
          }
        }
        /* Gather local grids with siblings and weight by sibling count times
           active size for longest-processing-time OpenMP scheduling. */
        [[maybe_unused]] int total_local_sib_pairs = 0;
        std::vector<int> local_sib_grids;
        local_sib_grids.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
              SiblingList[grid1].NumberOfSiblings > 0) {
            total_local_sib_pairs += SiblingList[grid1].NumberOfSiblings;
            local_sib_grids.push_back(grid1);
          }
        }
        const int nloc_sib = static_cast<int>(local_sib_grids.size());
        if (nloc_sib > 1) {
          std::sort(local_sib_grids.begin(), local_sib_grids.end(), [&](int a, int b) {
            const std::int64_t wa = static_cast<std::int64_t>(SiblingList[a].NumberOfSiblings) *
                                    static_cast<std::int64_t>(Grids[a]->GridData->GetActiveSize());
            const std::int64_t wb = static_cast<std::int64_t>(SiblingList[b].NumberOfSiblings) *
                                    static_cast<std::int64_t>(Grids[b]->GridData->GetActiveSize());
            return wa > wb;
          });
        }
        /* Parallelize local overlap copies once >= 6 sibling pairs exist;
           trap failures/exceptions until after the OpenMP region exits. */
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_sib > 1 && total_local_sib_pairs >= 6) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc_sib; idx++) {
          const int g1 = local_sib_grids[idx];
          exc_guard.run([&]() -> int {
            for (int g2 = 0; g2 < SiblingList[g1].NumberOfSiblings; g2++) {
              grid *sib = SiblingList[g1].GridList[g2];
              if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                if (Grids[g1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                         MetaData->RightFaceBoundaryCondition,
                                                         copy_fn) == FAIL) {
                  return FAIL;
                }
              }
            }
            return SUCCESS;
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }

        /* -------------- THIRD PASS ----------------- */

        if (NumberOfProcessors > 1) {
          if (CommunicationReceiveHandler() == FAIL)
            ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
        }
      }
    }
    LCAPERF_STOP("SetBC_Siblings");

    // ENDFOR loop (for ShearingBox)

    /* Step 3 (External Reflections): apply when not deferring sibling halos. */

    bool has_reflecting_bc = false;
    bool has_nonperiodic_bc = false;
    for (int dim = 0; dim < MetaData->TopGridRank; dim++) {
      if (MetaData->LeftFaceBoundaryCondition[dim] == reflecting ||
          MetaData->RightFaceBoundaryCondition[dim] == reflecting) {
        has_reflecting_bc = true;
      }
      if (MetaData->LeftFaceBoundaryCondition[dim] != periodic ||
          MetaData->RightFaceBoundaryCondition[dim] != periodic) {
        has_nonperiodic_bc = true;
      }
    }
    if (defer_sibling_session == nullptr) {
      // Re-apply non-periodic external BCs on multi-grid level 0 after sibling copies so
      // corner/edge ghost tubes overhanging sibling ghost slabs match single-rank execution.
      if (level == 0 && !accel_mode && Exterior != nullptr && NumberOfGrids > 1 &&
          has_nonperiodic_bc) {
        CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
        if (apply_level0_external_bcs() == FAIL) {
          return FAIL;
        }
      }
      if (has_reflecting_bc) {
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
        const bool use_gpu = enzo::level::LevelPipeline::DeviceOffloadActive();
#pragma omp parallel for if (NumberOfGrids > 1 && !use_gpu) schedule(static)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run([&]() -> int {
            return Grids[grid1]->GridData->CheckForExternalReflections(
                MetaData->LeftFaceBoundaryCondition, MetaData->RightFaceBoundaryCondition, target);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }
    }

#ifdef FORCE_MSG_PROGRESS
    CommunicationBarrier();
#endif

    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  }

  // Re-center BaryonField[B1..B3] once MagneticField ghost zones have been refreshed so both
  // active boundary cells and parent+sibling perimeter ghost cells match across 1-rank and MPI
  // seams for all RK-UCT / 4th-order CT methods. For CT_FourthOrder, restrict to
  // [g_lo + 1, g_hi - 1] on active axes so the outermost ghost ring retains the symmetric
  // 4th-order values copied from neighbor interior cells rather than falling back to 2nd order.
  // For 2nd-order CT_UCT_HLL/HLLD, re-center all [g_lo, g_hi] cells (faces [g_lo, g_hi + 1]
  // are all valid).
  if (!accel_mode && defer_sibling_session == nullptr &&
      enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method)) {
    const bool is_ct4 = (MHD_CT_Method == CT_FourthOrder);
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      grid *g = Grids[grid1]->GridData;
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        const int rank = g->GetGridRank();
        const int eff_g =
            (g->GetEffectiveGhostZones() > 0) ? g->GetEffectiveGhostZones() : NumberOfGhostZones;
        int rec_start[3] = {0, 0, 0};
        int rec_end[3] = {g->GetGridDimension(0) - 1, g->GetGridDimension(1) - 1,
                          g->GetGridDimension(2) - 1};
        for (int d = 0; d < rank; ++d) {
          const int g_lo = std::max(0, g->GetGridStartIndex(d) - eff_g);
          const int g_hi = std::min(g->GetGridDimension(d) - 1, g->GetGridEndIndex(d) + eff_g);
          if (is_ct4 && g_lo + 1 <= g_hi - 1) {
            rec_start[d] = g_lo + 1;
            rec_end[d] = g_hi - 1;
          } else {
            rec_start[d] = g_lo;
            rec_end[d] = g_hi;
          }
        }
        if (level > 0 && !DualEnergyFormalism && !is_ct4) {
          int act_start[3] = {g->GetGridStartIndex(0), g->GetGridStartIndex(1),
                              g->GetGridStartIndex(2)};
          int act_end[3] = {g->GetGridEndIndex(0), g->GetGridEndIndex(1), g->GetGridEndIndex(2)};
          if (g->CenterMagneticFieldGhostOnly(/*preserve_thermal_energy=*/true) == FAIL ||
              g->CenterMagneticField(act_start, act_end, /*preserve_thermal_energy=*/false) ==
                  FAIL) {
            ENZO_FAIL("SetBoundaryConditions: CenterMagneticField failed for RK-UCT/CT MHD.\n");
          }
        } else {
          if (g->CenterMagneticField(rec_start, rec_end) == FAIL) {
            ENZO_FAIL("SetBoundaryConditions: CenterMagneticField failed for RK-UCT/CT MHD.\n");
          }
        }
        if (level > 0 && DualEnergyFormalism) {
          if (g->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
            ENZO_FAIL(
                "SetBoundaryConditions: RestoreEnergyConsistency failed for RK-UCT/CT MHD.\n");
          }
        }
      }
    }
  }

  TIMER_STOP("SetBoundaryConditions");
  LCAPERF_STOP("SetBoundaryConditions");

  return SUCCESS;
}

int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[],
                          int level, TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level, enzo::amr::BoundaryFieldTarget target) {
  return SetBoundaryConditionsImpl(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                   Level, nullptr, target);
}

/*
 * Wrapper that optionally defers sibling halo exchanges into
 * `defer_sibling_session` for overlap with compute. Rejects reflecting domain
 * faces and non-periodic multi-grid level-0 external boundaries when deferral
 * is active because post-sibling external BCs/reflections require completed halos.
 */
int SetBoundaryConditionsDeferred(HierarchyEntry *Grids[], int NumberOfGrids,
                                  SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                                  ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                                  enzo::amr::SiblingHaloSession *defer_sibling_session,
                                  enzo::amr::BoundaryFieldTarget target) {
  if (defer_sibling_session != nullptr) {
    for (int dim = 0; dim < MetaData->TopGridRank; ++dim) {
      if (MetaData->LeftFaceBoundaryCondition[dim] == reflecting ||
          MetaData->RightFaceBoundaryCondition[dim] == reflecting) {
        ENZO_FAIL(
            "SetBoundaryConditionsDeferred does not support reflecting boundaries when deferring "
            "sibling halo exchange.\n");
      }
      if (level == 0 && NumberOfGrids > 1 && !enzo::amr::is_accel_target(target) &&
          Exterior != nullptr &&
          (MetaData->LeftFaceBoundaryCondition[dim] != periodic ||
           MetaData->RightFaceBoundaryCondition[dim] != periodic)) {
        ENZO_FAIL(
            "SetBoundaryConditionsDeferred does not support non-periodic multi-grid level-0 "
            "external boundaries when deferring sibling halo exchange.\n");
      }
    }
  }
  return SetBoundaryConditionsImpl(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                   Level, defer_sibling_session, target);
}
