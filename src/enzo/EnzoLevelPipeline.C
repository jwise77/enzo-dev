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
#include "EnzoLevelPipeline.h"
#include "EnzoScratchPool.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ppm/PpmKernels.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "BrickBatch.h"

Eint CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, Eint GridNum,
                                 Real *norm, Real TopGridTimeStep, Eint level,
                                 Eint LevelCycleCount[]);
Eint EnzoSolveRateAndCoolEquationsBatch(grid **Grids, Eint NumberOfGrids,
                                        Eint RTCoupledSolverIntermediateStep);
bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out);
bool EnzoComputeLevelGravityAccelBatch(grid **Grids, Eint NumberOfGrids, Eint level);

namespace enzo::level {

WorkPartition WorkPartition::PartitionByWork(HierarchyEntry *Grids[],
                                             const std::vector<Eint> &grid_order, Eint local_grids,
                                             double particle_weight, double heavy_frac,
                                             double min_heavy_work, double alt_active_min,
                                             double alt_heavy_frac) {
  WorkPartition part;
  const Eint num_grids = static_cast<Eint>(grid_order.size());
  const Eint max_t = static_cast<Eint>(enzo_omp::max_threads());

  double total_work = 0.0;
  for (Eint idx = 0; idx < num_grids; ++idx) {
    const Eint g1 = grid_order[idx];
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

  for (Eint idx = 0; idx < num_grids; ++idx) {
    const Eint g1 = grid_order[idx];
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

void LevelPipeline::EnsureGridsOnHost(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                      std::uint32_t field_mask, enzo::target::AccessMode mode) {
  if (!enzo::target::gpu_active() || Grids == nullptr || NumberOfGrids <= 0) {
    return;
  }
  for (Eint i = 0; i < NumberOfGrids; ++i) {
    if (Grids[i] != nullptr && Grids[i]->GridData != nullptr &&
        Grids[i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Grids[i]->GridData->RequireOnHost(field_mask, mode);
    }
  }
}

void LevelPipeline::EnsureGridListOnHost(grid *const *grids, Eint ngrids, std::uint32_t field_mask,
                                         enzo::target::AccessMode mode) {
  if (!enzo::target::gpu_active() || grids == nullptr || ngrids <= 0) {
    return;
  }
  for (Eint i = 0; i < ngrids; ++i) {
    if (grids[i] != nullptr && grids[i]->ReturnProcessorNumber() == MyProcessorNumber) {
      grids[i]->RequireOnHost(field_mask, mode);
    }
  }
}

void LevelPipeline::ClearLevelBoundaryFluxes(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                             Eint level, [[maybe_unused]] bool thread_grid_loop) {
  [[maybe_unused]] const bool use_gpu_clear = enzo::target::gpu_active();
  enzo::device_pool::ScopedBatchZero batch_zero_fluxes;
  enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop && !use_gpu_clear) schedule(dynamic)
#endif
  for (Eint grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
    exc_guard.run([&]() -> Eint {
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
                                        const std::vector<Eint> &hydro_order, Eint NumberOfGrids,
                                        Eint local_grids, Eint level, TopGridData *MetaData,
                                        Real *norm, Real top_grid_dt, Eint LevelCycleCount[]) {
  enzo_omp::ScopedProfile prof_grav(enzo_omp::PROF_EL_GRAV, level);
  const Eint grav_max_t = static_cast<Eint>(enzo_omp::max_threads());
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
    for (Eint idx = 0; idx < NumberOfGrids; ++idx) {
      const Eint g1 = hydro_order[idx];
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        CallProblemSpecificRoutines(MetaData, Grids[g1], g1, norm, top_grid_dt, level,
                                    LevelCycleCount);
        gbatch.push_back(Grids[g1]->GridData);
      }
    }
    grid::SolveForPotentialBatch(gbatch.data(), static_cast<Eint>(gbatch.size()), level);
    if (use_gpu_grav && !gbatch.empty()) {
      batched_grav_accel =
          EnzoComputeLevelGravityAccelBatch(gbatch.data(), static_cast<Eint>(gbatch.size()), level);
    }
  }

  auto run_grav_grid = [&](Eint g1) {
    START_LOAD_TIMER;
    const bool is_loc_g = (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
    if (!use_grav_pot_batch || !is_loc_g) {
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
      Grids[g1]->GridData->CopyPotentialToBaryonField();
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
                                        const std::vector<Eint> &hydro_order, Eint NumberOfGrids,
                                        Eint local_grids, Eint level, Eint LevelCycleCount[],
                                        Eint NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                                        TopGridData *MetaData,
                                        std::vector<Eint> &remaining_grids_out) {
  remaining_grids_out.clear();
  const int max_t = enzo_omp::max_threads();
  const bool use_gpu_ppm = enzo::target::gpu_active();
  const bool use_ss_ppm = !enzo::ppm::ForceLegacyFortranPPM();
  const bool ppm_flat_eligible =
      ((use_gpu_ppm || max_t > 1) && local_grids >= 1 && UseHydro &&
       HydroMethod == PPM_DirectEuler && !UseMHDCT && ReconstructionMethod == PPM &&
       QuantumPressure == 0 && !UseMagneticSupernovaFeedback &&
       TestProblemData.GloverChemistryModel == 0 && OutputOnDensity == 0 &&
       StopFirstTimeAtDensity <= 0.0 && StopFirstTimeAtMetalEnrichedDensity <= 0.0 &&
       MetaData->TopGridRank == 3);
  const bool use_flat_ppm = (ppm_flat_eligible && (use_gpu_ppm || local_grids < 4 * max_t));

  std::vector<Eint> heavy_ppm_grids;
  if (ppm_flat_eligible && !use_flat_ppm) {
    double tot_hydro_act = 0.0;
    for (Eint li = 0; li < local_grids; ++li) {
      tot_hydro_act += static_cast<double>(Grids[hydro_order[li]]->GridData->GetActiveSize());
    }
    const double heavy_hydro_cut = tot_hydro_act / static_cast<double>(2 * max_t);
    for (Eint idx = 0; idx < NumberOfGrids; ++idx) {
      const Eint g1 = hydro_order[idx];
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

  const Eint n_flat_grids = use_flat_ppm ? local_grids : static_cast<Eint>(heavy_ppm_grids.size());

  struct FlatPPMGrid {
    Eint g1;
    grid *g;
    Eint dims[MAX_DIMENSION];
    Eint nxz, nyz, nzz;
    std::int64_t GridGlobalStart[MAX_DIMENSION];
    Real *CellWidthTemp[MAX_DIMENSION];
    Eint GravityOn;
    Eint NumberOfColours;
    Eint colnum[MAX_NUMBER_OF_BARYON_FIELDS];
    Real MinimumSupportEnergyCoefficient;
    Real *Pressure;
    Eint size;
    bool prepped;
  };

  std::vector<FlatPPMGrid> fgrids(static_cast<std::size_t>(n_flat_grids));
  std::size_t tot_p = 0;
  std::size_t tot_cw = 0;
  Eint n_tasks[3] = {0, 0, 0};
  for (Eint li = 0; li < n_flat_grids; ++li) {
    const Eint g1 = use_flat_ppm ? hydro_order[li] : heavy_ppm_grids[li];
    grid *g = Grids[g1]->GridData;
    fgrids[li].g1 = g1;
    fgrids[li].g = g;
    Eint sz = 1;
    for (Eint d = 0; d < 3; ++d) {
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
  std::vector<std::pair<Eint, Eint>> tasks[3];
  if (!use_ss_ppm) {
    for (Eint d = 0; d < 3; ++d) {
      tasks[d].reserve(static_cast<std::size_t>(n_tasks[d]));
    }
  }
  for (Eint li = 0; li < n_flat_grids; ++li) {
    if (!use_ss_ppm) {
      fgrids[li].Pressure = p_ptr;
      p_ptr += fgrids[li].size;
    }
    for (Eint d = 0; d < 3; ++d) {
      fgrids[li].CellWidthTemp[d] = cw_ptr;
      cw_ptr += fgrids[li].dims[d];
    }
    if (!use_ss_ppm) {
      if (fgrids[li].nxz > 1) {
        for (Eint k = 0; k < fgrids[li].dims[2]; ++k) {
          tasks[0].emplace_back(li, k);
        }
      }
      if (fgrids[li].nyz > 1) {
        for (Eint i = 0; i < fgrids[li].dims[0]; ++i) {
          tasks[1].emplace_back(li, i);
        }
      }
      if (fgrids[li].nzz > 1) {
        for (Eint j = 0; j < fgrids[li].dims[1]; ++j) {
          tasks[2].emplace_back(li, j);
        }
      }
    }
  }

  TIMER_START("SolveHydroEquations");
  const Eint ixyz = LevelCycleCount[level] % 3;
  Eint prep_fail = FALSE;
  Eint failed_dir = -1;
  Eint failed_slice = -1;

  if (use_ss_ppm) {
    std::vector<grid *> b_grids(static_cast<std::size_t>(n_flat_grids));
    for (Eint li = 0; li < n_flat_grids; ++li) {
      b_grids[li] = fgrids[li].g;
    }
    if (grid::CopyBaryonFieldToOldBaryonFieldBatch(b_grids.data(), n_flat_grids) == FAIL) {
      prep_fail = TRUE;
    }
    if (!prep_fail) {
      enzo::device_pool::ScopedBatchZero batch_zero_subflux;
      for (Eint li = 0; li < n_flat_grids; ++li) {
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
      std::vector<Eint> b_nsub(static_cast<std::size_t>(n_flat_grids));
      std::vector<fluxes *const *> b_sflux(static_cast<std::size_t>(n_flat_grids));
      std::vector<const std::int64_t *> b_ggs(static_cast<std::size_t>(n_flat_grids));
      std::vector<const Real *const *> b_cw(static_cast<std::size_t>(n_flat_grids));
      std::vector<Eint> b_grav(static_cast<std::size_t>(n_flat_grids));
      std::vector<Eint> b_ncol(static_cast<std::size_t>(n_flat_grids));
      std::vector<const Eint *> b_colnum(static_cast<std::size_t>(n_flat_grids));
      std::vector<Real> b_minsup(static_cast<std::size_t>(n_flat_grids));
      for (Eint li = 0; li < n_flat_grids; ++li) {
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

    auto run_sweep_slice = [&](Eint dir, Eint ti) {
      const Eint li = tasks[dir][ti].first;
      const Eint sl = tasks[dir][ti].second;
      FlatPPMGrid &fg = fgrids[li];
      Eint rc = SUCCESS;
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
      for (Eint li = 0; li < n_flat_grids; ++li) {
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
          for (Eint li = 0; li < n_flat_grids; ++li) {
            FlatPPMGrid &fg = fgrids[li];
            if (fg.prepped) {
              continue;
            }
            const Eint rc =
                exc_guard.run([&]() -> Eint { return prep_host_ppm_grid(fg) ? SUCCESS : FAIL; });
            if (rc == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              prep_fail = TRUE;
            }
          }
        }

        if (!prep_fail && !exc_guard.failed()) {
          for (Eint step = 0; step < 3; ++step) {
            const Eint dir = (ixyz + step) % 3;
            const Eint nt = static_cast<Eint>(tasks[dir].size());
            if (n_flat_grids == 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
              for (Eint ti = 0; ti < nt; ++ti) {
                exc_guard.run([&]() -> Eint {
                  run_sweep_slice(dir, ti);
                  return SUCCESS;
                });
              }
            } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
              for (Eint ti = 0; ti < nt; ++ti) {
                exc_guard.run([&]() -> Eint {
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
            for (Eint li = 0; li < n_flat_grids; ++li) {
              exc_guard.run([&]() -> Eint {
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

Eint LevelPipeline::RunLevelPhysicsPreBatch(HierarchyEntry *Grids[], Eint NumberOfGrids,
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
    for (Eint g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        phys_grids.push_back(Grids[g1]->GridData);
      }
    }
    if (!phys_grids.empty()) {
      if (EnzoSolveRateAndCoolEquationsBatch(phys_grids.data(),
                                             static_cast<Eint>(phys_grids.size()), FALSE) == FAIL) {
        return FAIL;
      }
    }
    state_out.batched_rate_cool = true;
  }

  state_out.batched_update_particles = UpdateParticlePositionsLevelDevice(Grids, NumberOfGrids);
  EnzoBatchPreFilterPop3Cluster(Grids, NumberOfGrids, state_out.skip_star_handler);
  return SUCCESS;
}

void LevelPipeline::ApplyLevelComovingExpansion(HierarchyEntry *Grids[], Eint NumberOfGrids) {
  if (!ComovingCoordinates || !enzo::target::gpu_active() || EOSType != 0) {
    return;
  }
  if (!ComovingExpansionTermsLevelDevice(Grids, NumberOfGrids)) {
    for (Eint g1 = 0; g1 < NumberOfGrids; ++g1) {
      Grids[g1]->GridData->ComovingExpansionTerms();
    }
  }
}

bool LevelPipeline::TryExchangeSiblingHalos(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                            SiblingGridList SiblingList[], Eint NumberOfGrids,
                                            TopGridData *MetaData, bool use_fast_sib) {
  if (!enzo::target::gpu_active() || ShearingBoundaryDirection != -1 || UseMHDCT) {
    return false;
  }
  if (enzo::amr::ExchangeSiblingHalosCoalesced(Grids, StartGrid, EndGrid,
                                               use_fast_sib ? SiblingList : nullptr, NumberOfGrids,
                                               MetaData, use_fast_sib) == FAIL) {
    ENZO_FAIL("ExchangeSiblingHalosCoalesced failed!\n");
  }
  return true;
}

}  // namespace enzo::level
