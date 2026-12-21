/***********************************************************************
/
/  LEVEL-WIDE AMR EXECUTION PIPELINE & WORK PARTITIONING (LAYER 4)
/
************************************************************************/

#include "preincludes.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "EnzoTiming.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoHydroStageCommon.h"
#include "EnzoLevelPipeline.h"
#include "EnzoScratchPool.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ppm/PpmTypes.h"
#include "rk/RkTypes.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "BrickBatch.h"

extern int RK2SecondStepBaryonDeposit;

int CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, int GridNum,
                                Real *norm, Real TopGridTimeStep, int level, int LevelCycleCount[]);
int SetBoundaryConditionsDeferred(HierarchyEntry *Grids[], int NumberOfGrids,
                                  SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                                  ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                                  enzo::amr::SiblingHaloSession *defer_sibling_session);
#ifdef FAST_SIB
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[],
                          int level, TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level);
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage);
#else
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                          TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level);
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When);
#endif
#ifdef SAB
#ifdef FAST_SIB
int SetAccelerationBoundary(HierarchyEntry *Grids[], int NumberOfGrids,
                            SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                            ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                            int CycleNumber);
#else
int SetAccelerationBoundary(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                            TopGridData *MetaData, ExternalBoundary *Exterior,
                            LevelHierarchyEntry *Level, int CycleNumber);
#endif
#endif
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep);
bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], int NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out);
bool EnzoComputeLevelGravityAccelBatch(grid **Grids, int NumberOfGrids, int level);

namespace enzo::level {

WorkPartition WorkPartition::PartitionByWork(HierarchyEntry *Grids[],
                                             const std::vector<int> &grid_order, int local_grids,
                                             double particle_weight, double heavy_frac,
                                             double min_heavy_work, double alt_active_min,
                                             double alt_heavy_frac) {
  WorkPartition part;
  const int num_grids = static_cast<int>(grid_order.size());
  const int max_t = static_cast<int>(enzo_omp::max_threads());

  double total_work = 0.0;
  for (int idx = 0; idx < num_grids; ++idx) {
    const int g1 = grid_order[idx];
    if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      total_work +=
          static_cast<double>(Grids[g1]->GridData->GetActiveSize()) +
          particle_weight * static_cast<double>(Grids[g1]->GridData->ReturnNumberOfParticles());
    }
  }

  part.heavy_grids.reserve(static_cast<std::size_t>(local_grids));
  part.light_grids.reserve(static_cast<std::size_t>(num_grids));
  const double main_thresh = (max_t > 1) ? (total_work * heavy_frac) : 1.0e30;
  const double alt_thresh =
      (max_t > 1 && alt_heavy_frac > 0.0) ? (total_work * alt_heavy_frac) : 1.0e30;

  for (int idx = 0; idx < num_grids; ++idx) {
    const int g1 = grid_order[idx];
    if (Grids[g1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
      part.light_grids.push_back(g1);
      continue;
    }
    const double asz = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
    const double w =
        asz + particle_weight * static_cast<double>(Grids[g1]->GridData->ReturnNumberOfParticles());
    const bool is_heavy =
        (max_t > 1) && (local_grids == 1 || (w >= min_heavy_work && w > main_thresh) ||
                        (alt_active_min > 0.0 && asz >= alt_active_min && w > alt_thresh));
    if (is_heavy) {
      part.heavy_grids.push_back(g1);
    } else {
      part.light_grids.push_back(g1);
    }
  }
  return part;
}

void LevelPipeline::EnsureGridsOnHost(HierarchyEntry *Grids[], int NumberOfGrids,
                                      std::uint32_t field_mask, enzo::target::AccessMode mode) {
  if (!enzo::target::gpu_active() || Grids == nullptr || NumberOfGrids <= 0) {
    return;
  }
  for (int i = 0; i < NumberOfGrids; ++i) {
    if (Grids[i] != nullptr && Grids[i]->GridData != nullptr &&
        Grids[i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Grids[i]->GridData->RequireOnHost(field_mask, mode);
    }
  }
}

void LevelPipeline::EnsureGridListOnHost(grid *const *grids, int ngrids, std::uint32_t field_mask,
                                         enzo::target::AccessMode mode) {
  if (!enzo::target::gpu_active() || grids == nullptr || ngrids <= 0) {
    return;
  }
  for (int i = 0; i < ngrids; ++i) {
    if (grids[i] != nullptr && grids[i]->ReturnProcessorNumber() == MyProcessorNumber) {
      grids[i]->RequireOnHost(field_mask, mode);
    }
  }
}

void LevelPipeline::ClearLevelBoundaryFluxes(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                             [[maybe_unused]] bool thread_grid_loop) {
  [[maybe_unused]] const bool use_gpu_clear = enzo::target::gpu_active();
  enzo::device_pool::ScopedBatchZero batch_zero_fluxes;
  enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop && !use_gpu_clear) schedule(dynamic)
#endif
  for (int grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
    exc_guard.run([&]() -> int {
      Grids[grid1]->GridData->ClearBoundaryFluxes();
      if (level > 0) {
        Grids[grid1]->GridData->ClearAvgElectricField();
      }
      return SUCCESS;
    });
  }
  exc_guard.check_or_rethrow();
  batch_zero_fluxes.flush();
}

void LevelPipeline::ComputeLevelGravity(HierarchyEntry *Grids[],
                                        const std::vector<int> &hydro_order, int NumberOfGrids,
                                        int local_grids, int level, TopGridData *MetaData,
                                        Real *norm, Real top_grid_dt, int LevelCycleCount[],
                                        bool copy_potential_to_baryon, bool call_problem_specific) {
  enzo_omp::ScopedProfile prof_grav(enzo_omp::PROF_EL_GRAV, level);
  const int grav_max_t = static_cast<int>(enzo_omp::max_threads());
  const WorkPartition grav_part =
      WorkPartition::PartitionByWork(Grids, hydro_order, local_grids, 8.0, 0.45, 8192.0);

  const bool use_gpu_grav = enzo::target::gpu_active();
  const bool use_grav_pot_batch =
      ((use_gpu_grav && local_grids >= 1) ||
       (grav_max_t > 1 && local_grids >= 2 && local_grids < grav_max_t)) &&
      SelfGravity && level > 0 && level <= MaximumGravityRefinementLevel &&
      MetaData->TopGridRank == 3;
  bool batched_grav_accel = false;
  if (use_grav_pot_batch) {
    std::vector<grid *> gbatch;
    gbatch.reserve(static_cast<std::size_t>(local_grids));
    for (int idx = 0; idx < NumberOfGrids; ++idx) {
      const int g1 = hydro_order[idx];
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        if (call_problem_specific) {
          CallProblemSpecificRoutines(MetaData, Grids[g1], g1, norm, top_grid_dt, level,
                                      LevelCycleCount);
        }
        gbatch.push_back(Grids[g1]->GridData);
      }
    }
    grid::SolveForPotentialBatch(gbatch.data(), static_cast<int>(gbatch.size()), level);
    if (use_gpu_grav && !gbatch.empty()) {
      batched_grav_accel =
          EnzoComputeLevelGravityAccelBatch(gbatch.data(), static_cast<int>(gbatch.size()), level);
    }
  }

  auto run_grav_grid = [&](int g1) {
    START_LOAD_TIMER;
    const bool is_loc_g = (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
    if (call_problem_specific && (!use_grav_pot_batch || !is_loc_g)) {
      CallProblemSpecificRoutines(MetaData, Grids[g1], g1, norm, top_grid_dt, level,
                                  LevelCycleCount);
    }
    if (SelfGravity && level <= MaximumGravityRefinementLevel) {
      if (level > 0 && (!use_grav_pot_batch || !is_loc_g)) {
        Grids[g1]->GridData->SolveForPotential(level);
      }
      if (!batched_grav_accel || !is_loc_g) {
        Grids[g1]->GridData->ComputeAccelerations(level);
      }
      if (copy_potential_to_baryon) {
        Grids[g1]->GridData->CopyPotentialToBaryonField();
      }
    }
    Grids[g1]->GridData->ComputeAccelerationFieldExternal();
#ifdef TRANSFER
    if (!batched_grav_accel || !is_loc_g) {
      Grids[g1]->GridData->AddRadiationPressureAcceleration();
    }
#endif
#ifdef SAB
    END_LOAD_TIMER(Grids[g1]->GridData, 0);
#endif
  };

  grav_part.Execute(run_grav_grid, false);
}

bool LevelPipeline::AdvanceLevelFlatPPM(HierarchyEntry *Grids[],
                                        const std::vector<int> &hydro_order, int NumberOfGrids,
                                        int local_grids, int level, int LevelCycleCount[],
                                        int NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                                        TopGridData *MetaData,
                                        std::vector<int> &remaining_grids_out) {
  remaining_grids_out.clear();
  const int max_t = enzo_omp::max_threads();
  const bool use_gpu_ppm = enzo::target::gpu_active();
  const bool use_ss_ppm = !enzo::ppm::ForceLegacyFortranPPM();
  const bool ppm_flat_eligible =
      ((use_gpu_ppm || max_t > 1) && local_grids >= 1 && enzo::hydro::is_active(HydroMethod) &&
       HydroMethod == PPM_DirectEuler && !enzo::hydro::is_mhd_ct(HydroMethod) &&
       ReconstructionMethod == PPM && QuantumPressure == 0 && !UseMagneticSupernovaFeedback &&
       TestProblemData.GloverChemistryModel == 0 && OutputOnDensity == 0 &&
       StopFirstTimeAtDensity <= 0.0 && StopFirstTimeAtMetalEnrichedDensity <= 0.0 &&
       MetaData->TopGridRank == 3);
  const bool use_flat_ppm = (ppm_flat_eligible && (use_gpu_ppm || local_grids < 4 * max_t));

  std::vector<int> heavy_ppm_grids;
  if (ppm_flat_eligible && !use_flat_ppm) {
    double tot_hydro_act = 0.0;
    for (int li = 0; li < local_grids; ++li) {
      tot_hydro_act += static_cast<double>(Grids[hydro_order[li]]->GridData->GetActiveSize());
    }
    const double heavy_hydro_cut = tot_hydro_act / static_cast<double>(2 * max_t);
    for (int idx = 0; idx < NumberOfGrids; ++idx) {
      const int g1 = hydro_order[idx];
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        const double asz = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
        if (asz >= 32768.0 && asz > heavy_hydro_cut) {
          heavy_ppm_grids.push_back(g1);
          continue;
        }
      }
      remaining_grids_out.push_back(g1);
    }
  }

  const bool run_flat_subset = use_flat_ppm || !heavy_ppm_grids.empty();
  if (!run_flat_subset) {
    return false;
  }

  const int n_flat_grids = use_flat_ppm ? local_grids : static_cast<int>(heavy_ppm_grids.size());

  struct FlatPPMGrid {
    int g1;
    grid *g;
    int dims[MAX_DIMENSION];
    int nxz, nyz, nzz;
    std::int64_t GridGlobalStart[MAX_DIMENSION];
    Real *CellWidthTemp[MAX_DIMENSION];
    int GravityOn;
    int NumberOfColours;
    int colnum[MAX_NUMBER_OF_BARYON_FIELDS];
    Real MinimumSupportEnergyCoefficient;
    Real *Pressure;
    int size;
    bool prepped;
  };

  std::vector<FlatPPMGrid> fgrids(static_cast<std::size_t>(n_flat_grids));
  std::size_t tot_p = 0;
  std::size_t tot_cw = 0;
  int n_tasks[3] = {0, 0, 0};
  for (int li = 0; li < n_flat_grids; ++li) {
    const int g1 = use_flat_ppm ? hydro_order[li] : heavy_ppm_grids[li];
    grid *g = Grids[g1]->GridData;
    fgrids[li].g1 = g1;
    fgrids[li].g = g;
    int sz = 1;
    for (int d = 0; d < 3; ++d) {
      fgrids[li].dims[d] = g->GetGridDimension(d);
      sz *= fgrids[li].dims[d];
      tot_cw += static_cast<std::size_t>(fgrids[li].dims[d]);
    }
    fgrids[li].nxz = g->GetGridEndIndex(0) - g->GetGridStartIndex(0) + 1;
    fgrids[li].nyz = g->GetGridEndIndex(1) - g->GetGridStartIndex(1) + 1;
    fgrids[li].nzz = g->GetGridEndIndex(2) - g->GetGridStartIndex(2) + 1;
    fgrids[li].size = sz;
    fgrids[li].prepped = false;
    tot_p += static_cast<std::size_t>(sz);
    if (fgrids[li].nxz > 1) {
      n_tasks[0] += fgrids[li].dims[2];
    }
    if (fgrids[li].nyz > 1) {
      n_tasks[1] += fgrids[li].dims[0];
    }
    if (fgrids[li].nzz > 1) {
      n_tasks[2] += fgrids[li].dims[1];
    }
  }

  enzo::ScratchScope flat_scratch;
  Real *p_ptr = use_ss_ppm ? nullptr : flat_scratch.alloc<Real>(tot_p);
  Real *cw_ptr = flat_scratch.alloc<Real>(tot_cw);
  std::vector<std::pair<int, int>> tasks[3];
  if (!use_ss_ppm) {
    for (int d = 0; d < 3; ++d) {
      tasks[d].reserve(static_cast<std::size_t>(n_tasks[d]));
    }
  }
  for (int li = 0; li < n_flat_grids; ++li) {
    if (!use_ss_ppm) {
      fgrids[li].Pressure = p_ptr;
      p_ptr += fgrids[li].size;
    }
    for (int d = 0; d < 3; ++d) {
      fgrids[li].CellWidthTemp[d] = cw_ptr;
      cw_ptr += fgrids[li].dims[d];
    }
    if (!use_ss_ppm) {
      if (fgrids[li].nxz > 1) {
        for (int k = 0; k < fgrids[li].dims[2]; ++k) {
          tasks[0].emplace_back(li, k);
        }
      }
      if (fgrids[li].nyz > 1) {
        for (int i = 0; i < fgrids[li].dims[0]; ++i) {
          tasks[1].emplace_back(li, i);
        }
      }
      if (fgrids[li].nzz > 1) {
        for (int j = 0; j < fgrids[li].dims[1]; ++j) {
          tasks[2].emplace_back(li, j);
        }
      }
    }
  }

  TIMER_START("SolveHydroEquations");
  const int ixyz = LevelCycleCount[level] % 3;
  int prep_fail = FALSE;
  int failed_dir = -1;
  int failed_slice = -1;

  if (use_ss_ppm) {
    std::vector<grid *> b_grids(static_cast<std::size_t>(n_flat_grids));
    for (int li = 0; li < n_flat_grids; ++li) {
      b_grids[li] = fgrids[li].g;
    }
    if (grid::CopyBaryonFieldToOldBaryonFieldBatch(b_grids.data(), n_flat_grids) == FAIL) {
      prep_fail = TRUE;
    }
    if (!prep_fail) {
      enzo::device_pool::ScopedBatchZero batch_zero_subflux;
      for (int li = 0; li < n_flat_grids; ++li) {
        FlatPPMGrid &fg = fgrids[li];
        if (fg.g->PreparePPM_DE_Context(NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                        level, fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                        fg.NumberOfColours, fg.colnum,
                                        fg.MinimumSupportEnergyCoefficient) == FAIL) {
          prep_fail = TRUE;
          break;
        }
      }
      batch_zero_subflux.flush();
    }
    if (!prep_fail) {
      std::vector<int> b_nsub(static_cast<std::size_t>(n_flat_grids));
      std::vector<fluxes *const *> b_sflux(static_cast<std::size_t>(n_flat_grids));
      std::vector<const std::int64_t *> b_ggs(static_cast<std::size_t>(n_flat_grids));
      std::vector<const Real *const *> b_cw(static_cast<std::size_t>(n_flat_grids));
      std::vector<int> b_grav(static_cast<std::size_t>(n_flat_grids));
      std::vector<int> b_ncol(static_cast<std::size_t>(n_flat_grids));
      std::vector<const int *> b_colnum(static_cast<std::size_t>(n_flat_grids));
      std::vector<Real> b_minsup(static_cast<std::size_t>(n_flat_grids));
      for (int li = 0; li < n_flat_grids; ++li) {
        FlatPPMGrid &fg = fgrids[li];
        b_nsub[li] = NumberOfSubgrids[fg.g1];
        b_sflux[li] = SubgridFluxesEstimate[fg.g1];
        b_ggs[li] = fg.GridGlobalStart;
        b_cw[li] = fg.CellWidthTemp;
        b_grav[li] = fg.GravityOn;
        b_ncol[li] = fg.NumberOfColours;
        b_colnum[li] = fg.colnum;
        b_minsup[li] = fg.MinimumSupportEnergyCoefficient;
      }
      grid::SolvePPM_DE_Batch(b_grids.data(), n_flat_grids, LevelCycleCount[level], b_nsub.data(),
                              b_sflux.data(), b_ggs.data(), b_cw.data(), b_grav.data(),
                              b_ncol.data(), b_colnum.data(), b_minsup.data());
    }
  } else {
    auto prep_host_ppm_grid = [&](FlatPPMGrid &fg) -> bool {
      fg.g->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                          enzo::target::AccessMode::kReadWrite);
      fg.g->CopyBaryonFieldToOldBaryonField();
      if (fg.g->PreparePPM_DE_Context(NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1], level,
                                      fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                      fg.NumberOfColours, fg.colnum,
                                      fg.MinimumSupportEnergyCoefficient) == FAIL) {
        return false;
      }
      if (fg.g->ComputePressure(fg.g->ReturnTime(), fg.Pressure,
                                fg.MinimumSupportEnergyCoefficient) == FAIL) {
        return false;
      }
      return true;
    };

    auto run_sweep_slice = [&](int dir, int ti) {
      const int li = tasks[dir][ti].first;
      const int sl = tasks[dir][ti].second;
      FlatPPMGrid &fg = fgrids[li];
      int rc = SUCCESS;
      if (dir == 0) {
        rc = fg.g->xEulerSweep(sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                               fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                               fg.NumberOfColours, fg.colnum, fg.Pressure);
      } else if (dir == 1) {
        rc = fg.g->yEulerSweep(sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                               fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                               fg.NumberOfColours, fg.colnum, fg.Pressure);
      } else {
        rc = fg.g->zEulerSweep(sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                               fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                               fg.NumberOfColours, fg.colnum, fg.Pressure);
      }
      if (rc == FAIL) {
#ifdef _OPENMP
#pragma omp critical(flat_ppm_err)
#endif
        {
          if (failed_dir < 0 || (failed_dir == dir && sl < failed_slice)) {
            failed_dir = dir;
            failed_slice = sl;
          }
        }
      }
    };

    {
      enzo_omp::ScopedNestedGuard single_guard(1, max_t);
      for (int li = 0; li < n_flat_grids; ++li) {
        FlatPPMGrid &fg = fgrids[li];
        if (n_flat_grids == 1 || fg.size >= 32768) {
          if (!prep_host_ppm_grid(fg)) {
            prep_fail = TRUE;
            break;
          }
          fg.prepped = true;
        }
      }
    }

    if (!prep_fail) {
      enzo_omp::ScopedNestedGuard flat_guard(max_t, 1);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel num_threads(max_t)
#endif
      {
        if (n_flat_grids > 1) {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
          for (int li = 0; li < n_flat_grids; ++li) {
            FlatPPMGrid &fg = fgrids[li];
            if (fg.prepped) {
              continue;
            }
            const int rc =
                exc_guard.run([&]() -> int { return prep_host_ppm_grid(fg) ? SUCCESS : FAIL; });
            if (rc == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              prep_fail = TRUE;
            }
          }
        }

        if (!prep_fail && !exc_guard.failed()) {
          for (int step = 0; step < 3; ++step) {
            const int dir = (ixyz + step) % 3;
            const int nt = static_cast<int>(tasks[dir].size());
            if (n_flat_grids == 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
              for (int ti = 0; ti < nt; ++ti) {
                exc_guard.run([&]() -> int {
                  run_sweep_slice(dir, ti);
                  return SUCCESS;
                });
              }
            } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
              for (int ti = 0; ti < nt; ++ti) {
                exc_guard.run([&]() -> int {
                  run_sweep_slice(dir, ti);
                  return SUCCESS;
                });
              }
            }
            if (failed_dir >= 0 || exc_guard.failed()) {
              break;
            }
          }
          if (EOSType > 0 && failed_dir < 0 && !exc_guard.failed()) {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
            for (int li = 0; li < n_flat_grids; ++li) {
              exc_guard.run([&]() -> int {
                return fgrids[li].g->ComputePressure(fgrids[li].g->ReturnTime(),
                                                     fgrids[li].Pressure);
              });
            }
          }
        }
      }
      if (exc_guard.check_or_rethrow() == FAIL && !prep_fail && failed_dir < 0) {
        ENZO_FAIL("Error in ComputePressure in AdvanceLevelFlatPPM.\n");
      }
    }
  }

  TIMER_STOP("SolveHydroEquations");
  if (prep_fail) {
    ENZO_FAIL("Error in PreparePPM_DE_Context.\n");
  }
  if (failed_dir == 0) {
    ENZO_VFAIL("Error in xEulerSweep.  k = {}\n", failed_slice)
  } else if (failed_dir == 1) {
    ENZO_VFAIL("Error in yEulerSweep.  i = {}\n", failed_slice)
  } else if (failed_dir == 2) {
    ENZO_VFAIL("Error in zEulerSweep.  j = {}\n", failed_slice)
  }

  return use_flat_ppm;
}

int LevelPipeline::AdvanceLevelRK2Stage(int stage, HierarchyEntry *Grids[],
                                        const std::vector<int> &hydro_order, int NumberOfGrids,
                                        int local_grids, int level, int LevelCycleCount[],
                                        int NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                                        TopGridData *MetaData, ExternalBoundary *Exterior,
                                        SiblingGridList *SiblingList, LevelHierarchyEntry *Level,
                                        LevelHierarchyEntry *LevelArray[],
                                        [[maybe_unused]] SiblingGridList **SiblingGridListStorage,
                                        Real *norm, Real top_grid_dt, bool allow_halo_overlap) {
  if (!enzo::hydro::is_active(HydroMethod)) {
    return SUCCESS;
  }

  std::vector<grid *> loc_grids;
  std::vector<int> loc_nsub;
  std::vector<fluxes *const *> loc_sflux;
  loc_grids.reserve(static_cast<std::size_t>(local_grids));
  loc_nsub.reserve(static_cast<std::size_t>(local_grids));
  loc_sflux.reserve(static_cast<std::size_t>(local_grids));
  for (int idx = 0; idx < NumberOfGrids; ++idx) {
    const int g1 = hydro_order[idx];
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    loc_grids.push_back(g);
    loc_nsub.push_back(NumberOfSubgrids[g1]);
    loc_sflux.push_back(SubgridFluxesEstimate[g1]);
  }
  const int nloc = static_cast<int>(loc_grids.size());
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  auto apply_final_stage_diffusion = [&]() -> int {
    if (nloc <= 0 || stage != final_stage) {
      return SUCCESS;
    }
    if (HydroMethod == MHD_RK) {
      if (UseAmbipolarDiffusion &&
          grid::AddAmbipolarDiffusionBatch(loc_grids.data(), nloc) == FAIL) {
        return FAIL;
      }
      if (UseResistivity && grid::AddResistivityBatch(loc_grids.data(), nloc) == FAIL) {
        return FAIL;
      }
    }
    if (UseViscosity && grid::AddViscosityBatch(loc_grids.data(), nloc) == FAIL) {
      return FAIL;
    }
    return SUCCESS;
  };

  if (stage == 0) {
    if (nloc > 0) {
      if (HPParams.enabled != 0) {
        for (int i = 0; i < nloc; ++i) {
          if (loc_grids[i]->GetLocalReconstructionOrder() < 0) {
            if (loc_grids[i]->ComputeHPSmoothnessAndOrder() == FAIL) {
              return FAIL;
            }
          }
        }
      }
      if (grid::CopyBaryonFieldToOldBaryonFieldBatch(loc_grids.data(), nloc) == FAIL) {
        return FAIL;
      }
      if (UseMagneticSupernovaFeedback && level == MaximumRefinementLevel) {
        for (int i = 0; i < nloc; ++i) {
          loc_grids[i]->AddMagneticSupernovaeToList();
        }
      }
      enzo::device_pool::ScopedBatchZero batch_zero_sflux;
      const bool force_cpu_stage0 =
          (UseSGSModel != 0) || (HydroMethod == MHD_RK && UseMagneticSupernovaFeedback != 0);
      const bool prefer_dev = enzo::target::gpu_active() && !force_cpu_stage0;
      for (int i = 0; i < nloc; ++i) {
        loc_grids[i]->SubgridFluxStorage = const_cast<fluxes **>(loc_sflux[i]);
        loc_grids[i]->NumberOfSubgrids = loc_nsub[i];
        enzo::hydro::AllocateAndZeroSubgridFluxes(
            const_cast<fluxes **>(loc_sflux[i]), loc_nsub[i], loc_grids[i]->GetGridRank(),
            loc_grids[i]->ReturnNumberOfBaryonFields(), prefer_dev);
      }
      batch_zero_sflux.flush();
      if (grid::SolveRK2_Batch(loc_grids.data(), nloc, /*stage=*/0, level, loc_nsub.data(),
                               loc_sflux.data(), static_cast<int>(enzo::rk::RkRegionMode::kFull),
                               nullptr, nullptr) == FAIL) {
        return FAIL;
      }
    }
    return apply_final_stage_diffusion();
  }

  /* Stage > 0: check eligibility for solver-agnostic target nowait halo overlap.
     Only RK2 stage 1 uses OldBaryonField midpoint averaging in DepositBaryons; reset on exit. */
  struct RK2DepositGuard {
    RK2DepositGuard(int ts, int st) { RK2SecondStepBaryonDeposit = (ts == 2 && st == 1) ? 1 : 0; }
    ~RK2DepositGuard() { RK2SecondStepBaryonDeposit = 0; }
  } rk2_deposit_guard(TimeStepping, stage);
  bool has_reflecting_bc = false;
  for (int dim = 0; dim < MetaData->TopGridRank; ++dim) {
    if (MetaData->LeftFaceBoundaryCondition[dim] == reflecting ||
        MetaData->RightFaceBoundaryCondition[dim] == reflecting) {
      has_reflecting_bc = true;
      break;
    }
  }
  const bool need_stage1_grav = (SelfGravity != 0 && enzo::hydro::is_active(HydroMethod) != 0);
  bool vram_fits_overlap = true;
  if (enzo::target::gpu_active() && nloc > 0) {
    std::size_t free_b = 0, total_b = 0;
    if (enzo::device_pool::query_vram_info(&free_b, &total_b) && free_b > 0) {
      const std::size_t usable = free_b / 2u;
      const std::size_t floor_b = std::size_t(64) * 1024u * 1024u;
      const std::size_t budget_b = (usable > floor_b) ? usable : floor_b;
      const std::size_t ntot = static_cast<std::size_t>(
          enzo::hydro::core_conserved_field_count(HydroMethod, DualEnergyFormalism != 0,
                                                  HydroMethod == MHD_RK && CRModel != 0) +
          NSpecies + NColor);
      std::size_t est_b = 0;
      for (int i = 0; i < nloc; ++i) {
        est_b += static_cast<std::size_t>(loc_grids[i]->GetGridSize()) * ntot * std::size_t(2) *
                 sizeof(Real);
      }
      vram_fits_overlap = (est_b <= budget_b);
    }
  }
  const bool can_overlap =
      allow_halo_overlap && enzo::target::gpu_active() && vram_fits_overlap && !HPParams.enabled &&
      NumberOfProcessors > 1 && enzo::rk::HaloOverlapEnabled() && ShearingBoundaryDirection == -1 &&
      !enzo::hydro::is_mhd_ct(HydroMethod) && !has_reflecting_bc && !need_stage1_grav &&
      !UseSGSModel &&
      !(HydroMethod == MHD_RK && (UseMagneticSupernovaFeedback || StellarWindFeedback)) && nloc > 0;

  if (can_overlap) {
    enzo::amr::SiblingHaloSession halo_sess;
    if (SetBoundaryConditionsDeferred(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                      Level, &halo_sess) == FAIL) {
      return FAIL;
    }
    enzo::rk::RkOverlapSession rk_sess;
    std::uint8_t interior_dep_tok = 0;
    if (grid::SolveRK2_Batch(loc_grids.data(), nloc, stage, level, loc_nsub.data(),
                             loc_sflux.data(),
                             static_cast<int>(enzo::rk::RkRegionMode::kInteriorOnly),
                             &interior_dep_tok, &rk_sess) == FAIL) {
      halo_sess.finish();
      return FAIL;
    }
    if (halo_sess.finish() == FAIL) {
      return FAIL;
    }
    if (grid::SolveRK2_Batch(loc_grids.data(), nloc, stage, level, loc_nsub.data(),
                             loc_sflux.data(),
                             static_cast<int>(enzo::rk::RkRegionMode::kBoundaryAndUpdate),
                             &interior_dep_tok, &rk_sess) == FAIL) {
      return FAIL;
    }
  } else {
#ifdef FAST_SIB
    if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              Level) == FAIL) {
      return FAIL;
    }
#else
    if (SetBoundaryConditions(Grids, NumberOfGrids, level, MetaData, Exterior, Level) == FAIL) {
      return FAIL;
    }
#endif
    if (need_stage1_grav) {
      const FLOAT When = enzo::rk::rk_stage_weights(TimeStepping, stage).when;
#ifdef FAST_SIB
      if (PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage) == FAIL) {
        return FAIL;
      }
#else
      if (PrepareDensityField(LevelArray, level, MetaData, When) == FAIL) {
        return FAIL;
      }
#endif
      ComputeLevelGravity(Grids, hydro_order, NumberOfGrids, local_grids, level, MetaData, norm,
                          top_grid_dt, LevelCycleCount, /*copy_potential_to_baryon=*/false,
                          /*call_problem_specific=*/false);
#ifdef SAB
#ifdef FAST_SIB
      if (SetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                  Level, LevelCycleCount[level]) == FAIL) {
        return FAIL;
      }
#else
      if (SetAccelerationBoundary(Grids, NumberOfGrids, level, MetaData, Exterior, Level,
                                  LevelCycleCount[level]) == FAIL) {
        return FAIL;
      }
#endif
#endif
    }
    if (nloc > 0) {
      if (grid::SolveRK2_Batch(loc_grids.data(), nloc, stage, level, loc_nsub.data(),
                               loc_sflux.data(), static_cast<int>(enzo::rk::RkRegionMode::kFull),
                               nullptr, nullptr) == FAIL) {
        return FAIL;
      }
    }
  }

  return apply_final_stage_diffusion();
}

int LevelPipeline::RunLevelPhysicsPreBatch(HierarchyEntry *Grids[], int NumberOfGrids,
                                           PhysicsBatchState &state_out) {
  state_out.batched_rate_cool = false;
  state_out.batched_update_particles = false;
  state_out.skip_star_handler.clear();

  if (!enzo::target::gpu_active()) {
    return SUCCESS;
  }

  bool use_grackle_flag = false;
#ifdef USE_GRACKLE
  use_grackle_flag = (grackle_data->use_grackle == TRUE);
#endif
  if (!use_grackle_flag && MultiSpecies && RadiativeCooling && GadgetEquilibriumCooling == 0 &&
      ProblemType != 62) {
    std::vector<grid *> phys_grids;
    phys_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        phys_grids.push_back(Grids[g1]->GridData);
      }
    }
    if (!phys_grids.empty()) {
      if (EnzoSolveRateAndCoolEquationsBatch(phys_grids.data(), static_cast<int>(phys_grids.size()),
                                             FALSE) == FAIL) {
        return FAIL;
      }
    }
    state_out.batched_rate_cool = true;
  }

  state_out.batched_update_particles = UpdateParticlePositionsLevelDevice(Grids, NumberOfGrids);
  EnzoBatchPreFilterPop3Cluster(Grids, NumberOfGrids, state_out.skip_star_handler);
  return SUCCESS;
}

void LevelPipeline::ApplyLevelComovingExpansion(HierarchyEntry *Grids[], int NumberOfGrids) {
  if (!ComovingCoordinates || !enzo::target::gpu_active() || EOSType != 0) {
    return;
  }
  if (!ComovingExpansionTermsLevelDevice(Grids, NumberOfGrids)) {
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      Grids[g1]->GridData->ComovingExpansionTerms();
    }
  }
}

bool LevelPipeline::TryExchangeSiblingHalos(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                            SiblingGridList SiblingList[], int NumberOfGrids,
                                            TopGridData *MetaData, bool use_fast_sib, int level) {
#ifdef BITWISE_IDENTICALITY
  if (!enzo::target::gpu_active() || ShearingBoundaryDirection != -1 ||
      enzo::hydro::is_mhd_ct(HydroMethod)) {
    return false;
  }
#else
  if (ShearingBoundaryDirection != -1 || enzo::hydro::is_mhd_ct(HydroMethod)) {
    return false;
  }
#endif
  if (enzo::amr::ExchangeSiblingHalosCoalesced(Grids, StartGrid, EndGrid,
                                               use_fast_sib ? SiblingList : nullptr, NumberOfGrids,
                                               MetaData, use_fast_sib, level) == FAIL) {
    ENZO_FAIL("ExchangeSiblingHalosCoalesced failed!\n");
  }
  return true;
}

}  // namespace enzo::level
