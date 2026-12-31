/***********************************************************************
/
/  LEVEL-WIDE AMR EXECUTION PIPELINE & WORK PARTITIONING
/
************************************************************************/

#include "preincludes.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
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
#include "HPRefinementParameters.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "mctp/RankMCTracerStore.h"
#include "ppm/PpmTypes.h"
#include "rk/RkTypes.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "BrickBatch.h"
#include "PotentialBatchTypes.h"
#include "cooling/RateCoolTypes.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankParticleStore.h"
#ifdef TRANSFER
#include "rt/DistributedSourceLET.h"
#endif
#include "particles/RankStarTable.h"
#include "graph/GpuGraphBackend.h"
#include "graph/PpmLevelGraphCache.h"

extern int RK2SecondStepBaryonDeposit;
extern FLOAT RK4BaryonDepositStageWhen;

int CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, int GridNum,
                                Real *norm, Real TopGridTimeStep, int level, int LevelCycleCount[]);
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage);
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep,
                                       Real dt_factor = Real(1.0),
                                       Real time_offset_frac = Real(0.5));
int RadiationFieldCalculateRates(FLOAT Time);
bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], int NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out);
bool EnzoComputeLevelGravityAccelBatch(grid **Grids, int NumberOfGrids, int level);

namespace enzo::level {

// Partitions grid_order into heavy grids (run sequentially with inner OpenMP parallelism)
// and light grids (run across outer OpenMP threads on CPU). Each local grid's work score is
// active_cells + particle_weight * particle_count; remote grids are appended to light_grids.
// A local grid is classified heavy when max_t > 1 and it is the sole local grid, exceeds
// min_heavy_work and heavy_frac of total_work, or matches the optional alt_* thresholds.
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

  // Convert fractional thresholds to absolute cutoffs; disable split on single-thread runs.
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

// Synchronizes field_mask slabs back to host memory for every local HierarchyEntry grid when
// GPU offload is active; no-op on CPU-only builds or when gpu_active() is false.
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

// Synchronizes field_mask slabs back to host memory for every local grid pointer in grids
// when GPU offload is active; no-op on CPU-only builds or when gpu_active() is false.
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

// Clears boundary flux arrays (and averaged electric fields on refined levels > 0) for all
// grids at level. Batches device zero kernels through ScopedBatchZero on GPU and keeps the
// outer loop single-threaded on device; on CPU uses dynamic OpenMP when requested.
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

// Computes self-gravity potentials/accelerations, optional problem-specific source setup,
// external accelerations, and radiative-transfer pressure accelerations for a level.
// Runs batched multigrid potential solves (and batched GPU accelerations) when eligible,
// falling back per grid through WorkPartition::Execute for external terms, potential copy,
// non-local entries, or CPU runs. Attributes wall time (scaled by inner threads on CPU)
// back to each grid's cost bucket 0 weighted by total grid cell count.
void LevelPipeline::ComputeLevelGravity(HierarchyEntry *Grids[],
                                        const std::vector<int> &hydro_order, int NumberOfGrids,
                                        int local_grids, int level, TopGridData *MetaData,
                                        Real *norm, Real top_grid_dt, int LevelCycleCount[],
                                        bool copy_potential_to_baryon, bool call_problem_specific) {
  enzo_omp::ScopedProfile prof_grav(enzo_omp::PROF_EL_GRAV, level);
  const int grav_max_t = static_cast<int>(enzo_omp::max_threads());

  // Batch potential solves on GPU (always for local_grids >= 1) or CPU when grid count is below
  // max threads so all threads collaborate inside SolveForPotentialBatch instead of starving.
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
    double tot_batch_cells = 0.0;
    for (int idx = 0; idx < NumberOfGrids; ++idx) {
      const int g1 = hydro_order[idx];
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        if (call_problem_specific) {
          CallProblemSpecificRoutines(MetaData, Grids[g1], g1, norm, top_grid_dt, level,
                                      LevelCycleCount);
        }
        gbatch.push_back(Grids[g1]->GridData);
        tot_batch_cells += std::max(1.0, static_cast<double>(Grids[g1]->GridData->GetGridSize()));
      }
    }
    const double t_gb0 = ReturnWallTime();
    if (!enzo::grav::ConsumePreSolvedLevelPotential(level, gbatch.data(),
                                                    static_cast<int>(gbatch.size()))) {
      grid::SolveForPotentialBatch(gbatch.data(), static_cast<int>(gbatch.size()), level);
    }
    if (use_gpu_grav && !gbatch.empty()) {
      batched_grav_accel =
          EnzoComputeLevelGravityAccelBatch(gbatch.data(), static_cast<int>(gbatch.size()), level);
    }
    const double dt_gb =
        std::max(0.0, ReturnWallTime() - t_gb0) * (use_gpu_grav ? 1.0 : std::max(1, grav_max_t));
    if (dt_gb > 0.0 && tot_batch_cells > 0.0) {
      for (grid *gb : gbatch) {
        const double frac = std::max(1.0, static_cast<double>(gb->GetGridSize())) / tot_batch_cells;
        gb->AddToCost(0, dt_gb * frac);
      }
    }
  }

  // Per-grid callback fills unbatched solves, external gravity, pot copy, and RT pressure.
  auto run_grav_grid = [&](int g1) {
    const double t_g0 = ReturnWallTime();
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
    if (is_loc_g) {
      const double t_mult =
          use_gpu_grav ? 1.0 : static_cast<double>(std::max<int>(1, enzo_omp::inner_threads()));
      Grids[g1]->GridData->AddToCost(0, std::max(0.0, ReturnWallTime() - t_g0) * t_mult);
    }
  };

  // Skip the per-grid pass only when GPU batching already covered every local grid completely.
  const bool any_ext_grav =
      (UniformGravity || PointSourceGravity || DiskGravity || ExternalGravity);
  if (!(use_grav_pot_batch && batched_grav_accel && !copy_potential_to_baryon && !any_ext_grav &&
        local_grids == NumberOfGrids)) {
    const WorkPartition grav_part =
        WorkPartition::PartitionByWork(Grids, hydro_order, local_grids, 8.0, 0.45, 8192.0);
    grav_part.Execute(run_grav_grid, false);
  }
}

// Purpose:
//   Level-wide flat-batched driver for 3D PPM DirectEuler hydrodynamics in EvolveLevel.
//   Executes either the single-source batched solver (SolvePPM_DE_Batch, supporting GPU
//   offload and CPU) or the legacy Fortran slice-sweep fallback under flat OpenMP teams.
//
// Governing Discretization:
//   Applies Strang-like cyclic directional splitting starting at ixyz = LevelCycleCount[level]
//   modulo 3 across the three Cartesian axes. Returns true only when all local grids complete
//   in this call; otherwise populates remaining_grids_out with grids needing per-grid dispatch
//   (empty means the caller runs all NumberOfGrids).
//
// Algorithm Steps:
//   Step 1: Check solver eligibility and split off oversized grids when local_grids >= 4*max_t.
//   Step 2: Gather per-grid metadata and allocate cell-width/pressure buffers in ScratchScope.
//   Step 3: Dispatch single-source SolvePPM_DE_Batch (3a) or legacy Fortran host setup (3b).
//   Step 4: Run legacy parallel prep, cyclic directional Euler sweeps, and EOSType pressure.
//   Step 5: Record cell-weighted hydro cost and raise any deferred prep or sweep failures.
//
// Residency & Conservation Invariants:
//   Remote grids still sync OldBaryonField via CopyBaryonFieldToOldBaryonField(false) when
//   use_flat_ppm is true so flux-correction timestamps remain consistent. Legacy host sweeps
//   force kBaryons | kOldBaryons | kAccel onto host before touching raw pointers and capture
//   failures via ParallelExceptionGuard / critical(flat_ppm_err) outside OpenMP regions.
bool LevelPipeline::AdvanceLevelFlatPPM(HierarchyEntry *Grids[],
                                        const std::vector<int> &hydro_order, int NumberOfGrids,
                                        int local_grids, int level, int LevelCycleCount[],
                                        int NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                                        TopGridData *MetaData,
                                        std::vector<int> &remaining_grids_out) {
  // Step 1: Check 3D PPM DirectEuler eligibility; skip batching for unsupported options.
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
  // Route all single-source PPM_DE levels through SolvePPM_DE_Batch (which already dispatches
  // L2-resident fused per-grid OpenMP for balanced levels and flat slice-parallel for skewed
  // levels) so transverse ghost-plane pruning (`can_prune_transverse`) and shared cosmology/
  // units setup apply to coarse levels with local_grids >= 4*max_t as well.
  const bool use_flat_ppm =
      (ppm_flat_eligible && (use_gpu_ppm || use_ss_ppm || local_grids < 4 * max_t));

  // When CPU runs have many local grids (>= 4*max_t), peel off dominant grids (>= 32^3 active
  // cells and above average share / 2) for flat slice parallelism and return the rest.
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

  // Step 2: Cache per-grid dimensions, context pointers, and legacy sweep slice counts.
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
  // Accumulate contiguous scratch totals and per-axis (grid, slice) task counts.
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

  // Carve cell-width and legacy pressure arrays out of the thread-local scratch pool.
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

  // Rotate starting sweep direction modulo 3 each cycle to cancel splitting bias.
  const double t_flat_ppm0 = ReturnWallTime();
  TIMER_START("SolveHydroEquations");
  const int ixyz = LevelCycleCount[level] % 3;
  int prep_fail = FALSE;
  int failed_dir = -1;
  int failed_slice = -1;

  if (use_flat_ppm) {
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (Grids[g1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
        Grids[g1]->GridData->CopyBaryonFieldToOldBaryonField(false);
      }
    }
  }
  // Step 3a: Single-source batched PPM_DE path (saves OldBaryonField, zeroes subgrid fluxes).
  if (use_ss_ppm) {
    std::vector<grid *> b_grids(static_cast<std::size_t>(n_flat_grids));
    std::size_t lvl_act_cells = 0;
    std::size_t lvl_tot_cells = 0;
    for (int li = 0; li < n_flat_grids; ++li) {
      grid *g = fgrids[li].g;
      b_grids[li] = g;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber &&
          g->ReturnNumberOfBaryonFields() > 0) {
        const int rk = g->GetGridRank();
        std::size_t ga = 1;
        std::size_t gt = 1;
        for (int d = 0; d < rk; ++d) {
          const int dn = g->GetGridDimension(d);
          const int an = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
          gt *= static_cast<std::size_t>(dn > 0 ? dn : 0);
          ga *= static_cast<std::size_t>(an > 0 ? an : 0);
        }
        lvl_act_cells += ga;
        lvl_tot_cells += gt;
      }
    }
    const bool copy_old_accel = (level < MaximumRefinementLevel);
    // Only defer CopyOld into the PPM GPU graph on levels that actually pass
    // the PPM graph eligibility gate; coarse levels (L0/L1) must allocate
    // OldBaryonSlab before SolvePPM_DE_Batch computes VRAM chunk caps.
    const bool defer_copy_old =
        enzo::target::gpu_active() && enzo::graph::graphs_enabled() &&
        !enzo::hydro::is_mhd_ct(HydroMethod) &&
        enzo::graph::ppm_graph_eligible(lvl_act_cells, lvl_tot_cells, 0, false);
    if (!defer_copy_old) {
      if (grid::CopyBaryonFieldToOldBaryonFieldBatch(b_grids.data(), n_flat_grids,
                                                     copy_old_accel) == FAIL) {
        prep_fail = TRUE;
      }
    }
    if (!prep_fail) {
      // Coalesce subgrid-flux zeroing kernels across all grids in the batch.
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
    // Flatten prepared per-grid context structs into parallel arrays for SolvePPM_DE_Batch.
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
                              b_ncol.data(), b_colnum.data(), b_minsup.data(),
                              defer_copy_old ? (copy_old_accel ? 1 : 0) : -1);
    }
  } else {
    // Step 3b: Legacy Fortran host slice-sweep path; stage required slabs back to host first.
    auto prep_host_ppm_grid = [&](FlatPPMGrid &fg) -> bool {
      fg.g->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                          enzo::target::AccessMode::kReadWrite);
      if (MCTracerParams.Enabled) {
        for (int d = 0; d < fg.g->GetGridRank(); ++d) {
          if (fg.g->GetGridEndIndex(d) > fg.g->GetGridStartIndex(d)) {
            enzo::mctp::RankMCTracerStore::instance().prepare_grid_mass_flux_host(
                fg.g, d, /*zero_init=*/false);
          }
        }
      }
      fg.g->CopyBaryonFieldToOldBaryonField(level < MaximumRefinementLevel);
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

    // Execute one 2D Euler sweep slice and deterministically record the lowest failing slice.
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

    // Step 4: Pre-prepare large grids (>= 32^3) with inner threads before flat OpenMP.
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

    // Single flat OpenMP team prepares remaining small grids and runs all 3 directional sweeps.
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

        // Sweep axes sequentially (barrier between axes); static schedule for 1 grid.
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
          // Non-ideal EOS modes update pressure once all three directional sweeps succeed.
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

  // Step 5: Attribute hydro wall time (scaled by max_t on CPU) by cells and report errors.
  TIMER_STOP("SolveHydroEquations");
  const double dt_flat_ppm =
      std::max(0.0, ReturnWallTime() - t_flat_ppm0) * (use_gpu_ppm ? 1.0 : std::max(1, max_t));
  if (dt_flat_ppm > 0.0 && tot_p > 0) {
    const double inv_tot_p = 1.0 / static_cast<double>(tot_p);
    for (int li = 0; li < n_flat_grids; ++li) {
      fgrids[li].g->AddToCost(0, dt_flat_ppm * static_cast<double>(fgrids[li].size) * inv_tot_p);
    }
  }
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

namespace {

// Transient per-level snapshot of `(AccelerationField, PotentialField, ParticleAcceleration,
// ActiveParticleAcceleration)` for `TimeStepping = 4` self-gravity schedules.
// - Default 2-solve (`RK4GravityPerStage == 0`): captures `t^n` (stage 0) and `t^{n+1}` (stage 1),
//   blends `(AccelerationField, PotentialField)` to `c_s` on stages 1..4, and after stage 4
//   restores `(AccelerationField, PotentialField)` to `t^{n+1}` and centers particle accelerations
//   at exact leapfrog midpoint `t^{n+1/2} = 0.5*(F^n + F^{pred})`.
// - Opt-in 5-solve (`RK4GravityPerStage == 1`): captures particle accelerations at `c_2` (stage 2)
//   and `c_3` (stage 3) plus `(AccelerationField, PotentialField)` at `c_3` (stage 3), then after
//   stage 4 (`c_4`) interpolates particle accelerations to `t^{n+1/2}` and extrapolates
//   `(AccelerationField, PotentialField)` linearly from `(c_3, c_4)` to `t^{n+1}`.
// Released immediately after stage 4 (0 B idle).
struct Rk4GridGravSnap {
  grid *g = nullptr;
  Real *acc0 = nullptr;
  Real *acc1 = nullptr;
  std::size_t acc_elems = 0;
  Real *pot0 = nullptr;
  Real *pot1 = nullptr;
  std::size_t pot_elems = 0;
  Real *pacc0 = nullptr;
  Real *pacc1 = nullptr;
  int pacc_npart = 0;
  int pacc_ncomp = 0;
  std::vector<Real> apacc0;
  std::vector<Real> apacc1;
  int apacc_npart = 0;
  int apacc_ncomp = 0;
  bool on_dev = false;
};

struct Rk4LevelGravSnap {
  std::vector<Rk4GridGravSnap> grids;

  // Releases all pooled device and host gravity snapshot buffers held for this level.
  void release() noexcept {
    for (auto &s : grids) {
      const std::size_t ab = s.acc_elems * sizeof(Real);
      const std::size_t pb = s.pot_elems * sizeof(Real);
      const std::size_t pab = static_cast<std::size_t>(s.pacc_npart) *
                              static_cast<std::size_t>(s.pacc_ncomp) * sizeof(Real);
      if (s.on_dev) {
        if (s.acc0 != nullptr) {
          enzo::device_pool::free_device_slab(s.acc0, ab);
        }
        if (s.acc1 != nullptr) {
          enzo::device_pool::free_device_slab(s.acc1, ab);
        }
        if (s.pot0 != nullptr) {
          enzo::device_pool::free_device_slab(s.pot0, pb);
        }
        if (s.pot1 != nullptr) {
          enzo::device_pool::free_device_slab(s.pot1, pb);
        }
        if (s.pacc0 != nullptr) {
          enzo::device_pool::free_device_slab(s.pacc0, pab);
        }
        if (s.pacc1 != nullptr) {
          enzo::device_pool::free_device_slab(s.pacc1, pab);
        }
      } else {
        // Free host-pooled gravity snapshot slabs.
        if (s.acc0 != nullptr) {
          enzo::device_pool::free_host_slab(s.acc0, ab);
        }
        if (s.acc1 != nullptr) {
          enzo::device_pool::free_host_slab(s.acc1, ab);
        }
        if (s.pot0 != nullptr) {
          enzo::device_pool::free_host_slab(s.pot0, pb);
        }
        if (s.pot1 != nullptr) {
          enzo::device_pool::free_host_slab(s.pot1, pb);
        }
        if (s.pacc0 != nullptr) {
          enzo::device_pool::free_host_slab(s.pacc0, pab);
        }
        if (s.pacc1 != nullptr) {
          enzo::device_pool::free_host_slab(s.pacc1, pab);
        }
      }
    }
    grids.clear();
  }

  ~Rk4LevelGravSnap() noexcept { release(); }
};

Rk4LevelGravSnap &rk4_level_grav_cache(int level) noexcept {
  static Rk4LevelGravSnap cache[MAX_DEPTH_OF_HIERARCHY];
  const int cl = (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) ? level : 0;
  return cache[cl];
}

// Captures selected gravity fields (`acc/pot` and/or `ParticleAcceleration`/active-particle
// accelerations) into slot 0 (`slot = 0`) or slot 1 (`slot = 1`) of `snap`.
void snapshot_rk4_gravity_level(Rk4LevelGravSnap &snap, grid *const *loc_grids, int nloc,
                                bool reset_snap, int baryon_slot, int part_slot) {
  const bool gpu_on = enzo::target::gpu_active();
  const bool unified = enzo::target::unified_memory_compiled();
  const bool dev_pool = gpu_on && !unified;
  if (reset_snap) {
    snap.release();
    snap.grids.resize(static_cast<std::size_t>(nloc));
  } else if (static_cast<int>(snap.grids.size()) != nloc) {
    return;
  }

  for (int i = 0; i < nloc; ++i) {
    grid *g = loc_grids[i];
    auto &s = snap.grids[static_cast<std::size_t>(i)];
    if (reset_snap) {
      s.g = g;
      s.on_dev = dev_pool;
    } else if (s.g != g) {
      continue;
    }

    if (baryon_slot == 0 || baryon_slot == 1) {
      const bool is_slot1 = (baryon_slot == 1);
      // Snapshot cell-centered AccelerationField when allocated for this grid.
      const int rank = g->GetGridRank();
      const int acc_stride = g->GetAccelFieldStride();
      const bool has_acc =
          (rank > 0 && acc_stride > 0 &&
           (g->GetAccelSlabHost() != nullptr || g->GetDeviceAccelSlab() != nullptr));
      if (has_acc) {
        const std::size_t ne =
            static_cast<std::size_t>(rank) * static_cast<std::size_t>(acc_stride);
        const std::size_t nb = ne * sizeof(Real);
        if (gpu_on) {
          g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        } else {
          g->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        }
        const Real *src = gpu_on ? g->GetDeviceAccelSlab() : g->GetAccelSlabHost();
        if (src != nullptr && (!is_slot1 || s.acc_elems == ne)) {
          Real *&dst = is_slot1 ? s.acc1 : s.acc0;
          if (dst != nullptr) {
            if (dev_pool) {
              enzo::device_pool::free_device_slab(dst, s.acc_elems * sizeof(Real));
            } else {
              enzo::device_pool::free_host_slab(dst, s.acc_elems * sizeof(Real));
            }
            dst = nullptr;
          }
          dst = static_cast<Real *>(dev_pool ? enzo::device_pool::alloc_device_slab(nb)
                                             : enzo::device_pool::alloc_host_slab(nb));
          if (dst != nullptr) {
            if (dev_pool) {
              enzo::device_pool::memcpy_d2d(dst, src, nb);
            } else {
              std::memcpy(dst, src, nb);
            }
            if (!is_slot1) {
              s.acc_elems = ne;
            }
          }
        }
      }

      // Snapshot PotentialField coherently alongside AccelerationField for g_res = 0.
      const int pot_sz = g->GetPotentialSlabSize();
      const bool has_pot = (pot_sz > 0 && (g->GetPotentialFieldHost() != nullptr ||
                                           g->GetDevicePotentialField() != nullptr));
      if (has_pot) {
        const std::size_t ne = static_cast<std::size_t>(pot_sz);
        const std::size_t nb = ne * sizeof(Real);
        if (gpu_on) {
          g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
        } else {
          g->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
        }
        const Real *src = gpu_on ? g->GetDevicePotentialField() : g->GetPotentialFieldHost();
        if (src != nullptr && (!is_slot1 || s.pot_elems == ne)) {
          Real *&dst = is_slot1 ? s.pot1 : s.pot0;
          if (dst != nullptr) {
            if (dev_pool) {
              enzo::device_pool::free_device_slab(dst, s.pot_elems * sizeof(Real));
            } else {
              enzo::device_pool::free_host_slab(dst, s.pot_elems * sizeof(Real));
            }
            dst = nullptr;
          }
          dst = static_cast<Real *>(dev_pool ? enzo::device_pool::alloc_device_slab(nb)
                                             : enzo::device_pool::alloc_host_slab(nb));
          if (dst != nullptr) {
            if (dev_pool) {
              enzo::device_pool::memcpy_d2d(dst, src, nb);
            } else {
              std::memcpy(dst, src, nb);
            }
            if (!is_slot1) {
              s.pot_elems = ne;
            }
          }
        }
      }
    }

    if (part_slot == 0 || part_slot == 1) {
      const bool is_slot1 = (part_slot == 1);
      // Snapshot regular ParticleAcceleration component-wise (supports standalone & store slices).
      const int npart = g->ReturnNumberOfParticles();
      if (npart > 0) {
        const int ncomp_cfg = g->GetParticleAccelNumComponents();
        const int ncomp =
            (ncomp_cfg > 0) ? ncomp_cfg : (g->GetGridRank() + (ComputePotential ? 1 : 0));
        if (gpu_on) {
          g->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
        } else {
          g->RequireOnHost(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
        }
        bool any_comp = false;
        for (int d = 0; d < ncomp; ++d) {
          const Real *sd =
              gpu_on ? g->GetDeviceParticleAcceleration(d) : g->GetParticleAccelerationHost(d);
          if (sd != nullptr) {
            any_comp = true;
            break;
          }
        }
        if (any_comp && (!is_slot1 || (s.pacc_npart == npart && s.pacc_ncomp == ncomp))) {
          const std::size_t comp_bytes = static_cast<std::size_t>(npart) * sizeof(Real);
          const std::size_t tot_bytes = static_cast<std::size_t>(ncomp) * comp_bytes;
          Real *&dst = is_slot1 ? s.pacc1 : s.pacc0;
          if (dst != nullptr) {
            const std::size_t prev_b = static_cast<std::size_t>(s.pacc_npart) *
                                       static_cast<std::size_t>(s.pacc_ncomp) * sizeof(Real);
            if (dev_pool) {
              enzo::device_pool::free_device_slab(dst, prev_b);
            } else {
              enzo::device_pool::free_host_slab(dst, prev_b);
            }
            dst = nullptr;
          }
          dst = static_cast<Real *>(dev_pool ? enzo::device_pool::alloc_device_slab(tot_bytes)
                                             : enzo::device_pool::alloc_host_slab(tot_bytes));
          if (dst != nullptr) {
            // Copy each particle acceleration component into the packed contiguous snapshot buffer.
            for (int d = 0; d < ncomp; ++d) {
              const Real *sd =
                  gpu_on ? g->GetDeviceParticleAcceleration(d) : g->GetParticleAccelerationHost(d);
              Real *dd = dst + static_cast<std::size_t>(d) * static_cast<std::size_t>(npart);
              if (sd != nullptr) {
                if (dev_pool) {
                  enzo::device_pool::memcpy_d2d(dd, sd, comp_bytes);
                } else {
                  std::memcpy(dd, sd, comp_bytes);
                }
              } else if (dev_pool) {
                enzo::device_pool::zero_device_slab(dd, comp_bytes);
              } else {
                std::memset(dd, 0, comp_bytes);
              }
            }
            if (!is_slot1) {
              s.pacc_npart = npart;
              s.pacc_ncomp = ncomp;
            }
          }
        }
      }

      // Snapshot host ActiveParticleAcceleration when active particles are present.
      const int nap = g->ReturnNumberOfActiveParticles();
      if (nap > 0) {
        const int ap_ncomp = g->GetGridRank() + (ComputePotential ? 1 : 0);
        bool any_ap = false;
        for (int d = 0; d < ap_ncomp; ++d) {
          if (g->GetActiveParticleAccelerationHost(d) != nullptr) {
            any_ap = true;
            break;
          }
        }
        if (any_ap && (!is_slot1 || (s.apacc_npart == nap && s.apacc_ncomp == ap_ncomp))) {
          auto &vec = is_slot1 ? s.apacc1 : s.apacc0;
          vec.assign(static_cast<std::size_t>(ap_ncomp) * static_cast<std::size_t>(nap), Real(0.0));
          for (int d = 0; d < ap_ncomp; ++d) {
            const Real *src_ap = g->GetActiveParticleAccelerationHost(d);
            if (src_ap != nullptr) {
              std::memcpy(vec.data() + static_cast<std::size_t>(d) * static_cast<std::size_t>(nap),
                          src_ap, static_cast<std::size_t>(nap) * sizeof(Real));
            }
          }
          if (!is_slot1) {
            s.apacc_npart = nap;
            s.apacc_ncomp = ap_ncomp;
          }
        }
      }
    }
  }
}

// Linearly combines `(AccelerationField, PotentialField)` using `w0 * slot0 + w1 * slot1`
// (or `w0 * slot0 + w1 * current` when `use_current_as_slot1` is true).
void blend_rk4_gravity_level(const Rk4LevelGravSnap &snap, Real w0, Real w1,
                             bool use_current_as_slot1 = false) {
  const bool gpu_on = enzo::target::gpu_active();
  const auto acc_mode = use_current_as_slot1 ? enzo::target::AccessMode::kReadWrite
                                             : enzo::target::AccessMode::kWriteOverwrite;
  for (const auto &s : snap.grids) {
    if (s.g == nullptr) {
      continue;
    }
    if (s.acc0 != nullptr && (use_current_as_slot1 || s.acc1 != nullptr) && s.acc_elems > 0) {
      if (gpu_on) {
        s.g->RequireOnDevice(enzo::target::kAccel, acc_mode);
      } else {
        s.g->RequireOnHost(enzo::target::kAccel, acc_mode);
      }
      Real *dst = gpu_on ? s.g->GetDeviceAccelSlab() : s.g->GetAccelSlabHost();
      const Real *b_src = use_current_as_slot1 ? dst : s.acc1;
      if (dst != nullptr && b_src != nullptr) {
        enzo::amr::BlendLinearFieldPair(dst, s.acc0, b_src, w0, w1, s.acc_elems, gpu_on);
      }
    }
    if (s.pot0 != nullptr && (use_current_as_slot1 || s.pot1 != nullptr) && s.pot_elems > 0) {
      if (gpu_on) {
        s.g->RequireOnDevice(enzo::target::kPotential, acc_mode);
      } else {
        s.g->RequireOnHost(enzo::target::kPotential, acc_mode);
      }
      Real *dst = gpu_on ? s.g->GetDevicePotentialField() : s.g->GetPotentialFieldHost();
      const Real *b_src = use_current_as_slot1 ? dst : s.pot1;
      if (dst != nullptr && b_src != nullptr) {
        enzo::amr::BlendLinearFieldPair(dst, s.pot0, b_src, w0, w1, s.pot_elems, gpu_on);
      }
    }
  }
}

// Linearly combines `ParticleAcceleration` and `ActiveParticleAcceleration` to `w0 * slot0 + w1 *
// slot1` so `UpdateParticlePositions` receives an exact midpoint `t^{n+1/2}` leapfrog kick.
void blend_rk4_particle_accel_level(const Rk4LevelGravSnap &snap, Real w0, Real w1) {
  const bool gpu_on = enzo::target::gpu_active();
  for (const auto &s : snap.grids) {
    if (s.g == nullptr) {
      continue;
    }
    if (s.pacc0 != nullptr && s.pacc1 != nullptr && s.pacc_npart > 0 && s.pacc_ncomp > 0 &&
        s.g->ReturnNumberOfParticles() == s.pacc_npart) {
      if (gpu_on) {
        s.g->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadWrite);
      } else {
        s.g->RequireOnHost(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadWrite);
      }
      const std::size_t np = static_cast<std::size_t>(s.pacc_npart);
      for (int d = 0; d < s.pacc_ncomp; ++d) {
        Real *dst =
            gpu_on ? s.g->GetDeviceParticleAcceleration(d) : s.g->GetParticleAccelerationHost(d);
        if (dst == nullptr) {
          continue;
        }
        const Real *a0 = s.pacc0 + static_cast<std::size_t>(d) * np;
        const Real *a1 = s.pacc1 + static_cast<std::size_t>(d) * np;
        enzo::amr::BlendLinearFieldPair(dst, a0, a1, w0, w1, np, gpu_on);
      }
    }
    if (!s.apacc0.empty() && !s.apacc1.empty() && s.apacc_npart > 0 && s.apacc_ncomp > 0 &&
        s.g->ReturnNumberOfActiveParticles() == s.apacc_npart) {
      const std::size_t nap = static_cast<std::size_t>(s.apacc_npart);
      for (int d = 0; d < s.apacc_ncomp; ++d) {
        Real *dst = s.g->GetActiveParticleAccelerationHost(d);
        if (dst == nullptr) {
          continue;
        }
        const Real *a0 = s.apacc0.data() + static_cast<std::size_t>(d) * nap;
        const Real *a1 = s.apacc1.data() + static_cast<std::size_t>(d) * nap;
        for (std::size_t p = 0; p < nap; ++p) {
          dst[p] = w0 * a0[p] + w1 * a1[p];
        }
      }
    }
  }
}

}  // namespace

// Purpose:
//   Unified single-source CPU/GPU Runge-Kutta stage driver for HD_RK, MHD_RK, and RK-UCT MHD_Li
//   solvers within EvolveLevel, handling stage-0 snapshot/flux setup, later-stage boundary
//   synchronization, optional GPU-MPI halo overlap, stage/predictor self-gravity, dense-output
//   slope halo exchange, and final-stage non-ideal diffusion terms.
//
// Governing Discretization:
//   Queries stage count and fractional evaluation time When via enzo::rk::rk_stage_weights
//   for TimeStepping = 1..4 (RK1, RK2, SSP-RK3, and SSP-RK(5,4)). Under RK2 stage 1,
//   RK2SecondStepBaryonDeposit directs baryon deposition to average BaryonField and
//   OldBaryonField at the midpoint epoch.
//
// Algorithm Steps:
//   Step 1: Collect local grids/subgrid-flux tables, bind synchronized CT positivity-fallback
//           stage solver (`kDefer` -> MPI consensus -> `ExpandTouchingGridMask` ->
//           `kRevertAndRetry` -> `FinalizeRK2_BatchStage`), and bind final-stage diffusion.
//   Step 2: On stage 0, snapshot OldBaryonField, run lazy level-wide HP order + CT consensus
//           when any grid has unset order (< 0), update SN list, zero subgrid fluxes in batch,
//           execute the synchronized stage-0 RK solve, and run diffusion if final stage.
//   Step 3: On stage > 0, guard RK2SecondStepBaryonDeposit and check reflecting BCs,
//           stage gravity, and VRAM headroom (<= 50% free VRAM, 64 MiB floor) for overlap.
//   Step 4: Run overlapped kInteriorOnly + SiblingHaloSession + kBoundaryAndUpdate, or
//           synchronous SetBoundaryConditions + optional midpoint gravity + kFull solve.
//   Step 5: Apply final-stage diffusion and attribute HP-weighted wall cost to local grids.
//
// Residency & Conservation Invariants:
//   Stage 0 forces CPU subgrid-flux allocation when SGS or MHD magnetic supernova feedback
//   is active so host-only mutations stay coherent. On stage > 0, halo overlap is disabled
//   for reflecting BCs, shearing boxes, self-gravity, MHD_Li, HP adaptive order, SGS, or
//   magnetic SN/stellar-wind feedback; RK2DepositGuard restores the global flag on every exit.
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

  // Step 1: Gather all level grid pointers and processor-local grids/fluxes in hydro_order.
  std::vector<grid *> all_grids(static_cast<std::size_t>(NumberOfGrids), nullptr);
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    all_grids[static_cast<std::size_t>(g1)] = Grids[g1]->GridData;
  }
  std::vector<grid *> loc_grids;
  std::vector<int> loc_nsub;
  std::vector<fluxes *const *> loc_sflux;
  std::vector<int> loc_g1;
  loc_grids.reserve(static_cast<std::size_t>(local_grids));
  loc_nsub.reserve(static_cast<std::size_t>(local_grids));
  loc_sflux.reserve(static_cast<std::size_t>(local_grids));
  loc_g1.reserve(static_cast<std::size_t>(local_grids));
  for (int idx = 0; idx < NumberOfGrids; ++idx) {
    const int g1 = hydro_order[idx];
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    loc_grids.push_back(g);
    loc_nsub.push_back(NumberOfSubgrids[g1]);
    loc_sflux.push_back(SubgridFluxesEstimate[g1]);
    loc_g1.push_back(g1);
  }
  const int nloc = static_cast<int>(loc_grids.size());
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  const bool sync_ct_fallback =
      enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) && (NumberOfGrids > 1);

  // Execute one full-region RK stage, synchronizing positivity fallback across all touching
  // same-level MHD-CT sibling components and MPI ranks so shared-edge EMFs stay single-valued.
  // Collective across all MPI ranks (even ranks with nloc == 0 on this level).
  auto run_rk_stage_solve = [&](int cur_stage) -> int {
    if (!sync_ct_fallback) {
      if (nloc <= 0) {
        return SUCCESS;
      }
      return grid::SolveRK2_Batch(loc_grids.data(), nloc, cur_stage, level, loc_nsub.data(),
                                  loc_sflux.data(), static_cast<int>(enzo::rk::RkRegionMode::kFull),
                                  nullptr, nullptr);
    }

    std::vector<int> loc_fail(static_cast<std::size_t>(nloc), 0);
    int local_rc = SUCCESS;
    if (nloc > 0) {
      local_rc = grid::SolveRK2_Batch(
          loc_grids.data(), nloc, cur_stage, level, loc_nsub.data(), loc_sflux.data(),
          static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr,
          static_cast<int>(enzo::rk::RkFallbackMode::kDefer), loc_fail.data());
    }
    int any_fail = (local_rc == FAIL) ? 2 : 0;
    if (any_fail == 0) {
      for (int i = 0; i < nloc; ++i) {
        if (loc_fail[static_cast<std::size_t>(i)] != 0) {
          any_fail = 1;
          break;
        }
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      int global_any = any_fail;
      MPI_Allreduce(&any_fail, &global_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      any_fail = global_any;
    }
#endif
    if (any_fail >= 2) {
      return FAIL;
    }
    if (any_fail == 0) {
      if (nloc > 0) {
        grid::FinalizeRK2_BatchStage(loc_grids.data(), nloc, cur_stage);
      }
      return SUCCESS;
    }

    std::vector<int> level_fail(static_cast<std::size_t>(NumberOfGrids), 0);
    for (int i = 0; i < nloc; ++i) {
      if (loc_fail[static_cast<std::size_t>(i)] != 0) {
        level_fail[static_cast<std::size_t>(loc_g1[static_cast<std::size_t>(i)])] = 1;
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, level_fail.data(), NumberOfGrids, MPI_INT, MPI_MAX,
                    MPI_COMM_WORLD);
    }
#endif
    enzo::amr::ExpandTouchingGridMask(all_grids.data(), NumberOfGrids, MetaData, level_fail.data());
    int n_fb_total = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (level_fail[static_cast<std::size_t>(g1)] != 0) {
        ++n_fb_total;
      }
    }
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr,
                  "SolveRK2_Batch (stage={}): Falling back to zero order ({} grid(s) in CT "
                  "component)\n",
                  cur_stage, n_fb_total);
    }
    std::vector<grid *> fb_grids;
    std::vector<int> fb_nsub;
    std::vector<fluxes *const *> fb_sflux;
    for (int i = 0; i < nloc; ++i) {
      if (level_fail[static_cast<std::size_t>(loc_g1[static_cast<std::size_t>(i)])] != 0) {
        fb_grids.push_back(loc_grids[static_cast<std::size_t>(i)]);
        fb_nsub.push_back(loc_nsub[static_cast<std::size_t>(i)]);
        fb_sflux.push_back(loc_sflux[static_cast<std::size_t>(i)]);
      }
    }
    auto reduce_global_fb_rc = [](int local_rc) -> int {
      int rc = local_rc;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        int fb_err = (rc == FAIL) ? 1 : 0;
        int global_fb_err = fb_err;
        MPI_Allreduce(&fb_err, &global_fb_err, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (global_fb_err != 0) {
          rc = FAIL;
        }
      }
#endif
      return rc;
    };

    int fb_rc = SUCCESS;
    if (!fb_grids.empty()) {
      fb_rc = grid::SolveRK2_Batch(
          fb_grids.data(), static_cast<int>(fb_grids.size()), cur_stage, level, fb_nsub.data(),
          fb_sflux.data(), static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr,
          static_cast<int>(enzo::rk::RkFallbackMode::kRevertAndRetry), nullptr, 1, 0);
    }
    fb_rc = reduce_global_fb_rc(fb_rc);
    if (fb_rc == FAIL) {
      // Escalate rank-symmetrically through 2/4/8x conservative LLF substeps across the entire
      // synchronized touching CT component, refreshing sibling ghost zones between substeps so
      // shared-edge EMFs remain single-valued and div(B) = 0 holds to machine precision.
      constexpr int kSubstepLadder[3] = {2, 4, 8};
      for (int n_try : kSubstepLadder) {
        bool all_ok = true;
        for (int s = 0; s < n_try; ++s) {
          if (s > 0) {
            if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                      Level) == FAIL) {
              return FAIL;
            }
          }
          int sub_rc = SUCCESS;
          if (!fb_grids.empty()) {
            sub_rc = grid::SolveRK2_Batch(
                fb_grids.data(), static_cast<int>(fb_grids.size()), cur_stage, level,
                fb_nsub.data(), fb_sflux.data(), static_cast<int>(enzo::rk::RkRegionMode::kFull),
                nullptr, nullptr, static_cast<int>(enzo::rk::RkFallbackMode::kRevertAndRetry),
                nullptr, n_try, s);
          }
          if (reduce_global_fb_rc(sub_rc) == FAIL) {
            all_ok = false;
            break;
          }
        }
        if (all_ok) {
          if (MyProcessorNumber == ROOT_PROCESSOR) {
            enzo::print(stderr,
                        "SolveRK2_Batch (level={}, stage={}): Recovered {} CT grid(s) via "
                        "{}-substepped zero-order LLF fallback\n",
                        level, cur_stage, n_fb_total, n_try);
          }
          fb_rc = SUCCESS;
          break;
        }
      }
      if (fb_rc == FAIL && MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr,
                    "SolveRK2_Batch (level={}, stage={}): CT LLF fallback failed on {} grid(s) "
                    "even after 8x substepping\n",
                    level, cur_stage, n_fb_total);
      }
    }
    if (fb_rc == SUCCESS && nloc > 0) {
      grid::FinalizeRK2_BatchStage(loc_grids.data(), nloc, cur_stage);
    }
    return fb_rc;
  };
  // Append ambipolar diffusion, resistivity, and viscosity only after the final RK stage.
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

  // Step 2: Stage 0 copies OldBaryonField (remote grids too), updates HP/SN state, and solves.
  if (stage == 0) {
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (Grids[g1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
        Grids[g1]->GridData->CopyBaryonFieldToOldBaryonField(false);
      }
    }
    if (HPParams.enabled != 0) {
      bool any_hp_unset = false;
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        if (all_grids[static_cast<std::size_t>(g1)] != nullptr &&
            all_grids[static_cast<std::size_t>(g1)]->GetLocalReconstructionOrder() < 0) {
          any_hp_unset = true;
          break;
        }
      }
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        int loc_unset = any_hp_unset ? 1 : 0;
        int glob_unset = loc_unset;
        MPI_Allreduce(&loc_unset, &glob_unset, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        any_hp_unset = (glob_unset != 0);
      }
#endif
      if (any_hp_unset) {
        LevelHierarchyEntry *fine_level =
            (LevelArray != nullptr && level >= 0 && level < MaximumRefinementLevel)
                ? LevelArray[level + 1]
                : nullptr;
        if (ComputeHPOrderAndCTConsensusForLevel(all_grids.data(), NumberOfGrids, MetaData,
                                                 fine_level) == FAIL) {
          return FAIL;
        }
      }
    }
    if (nloc > 0) {
      if (grid::CopyBaryonFieldToOldBaryonFieldBatch(loc_grids.data(), nloc,
                                                     level < MaximumRefinementLevel) == FAIL) {
        return FAIL;
      }
      if (UseMagneticSupernovaFeedback && level == MaximumRefinementLevel) {
        for (int i = 0; i < nloc; ++i) {
          loc_grids[i]->AddMagneticSupernovaeToList();
        }
      }
      // Keep subgrid fluxes on host when host-only SGS or MHD magnetic SN feedback is enabled.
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
      if (TimeStepping == 4 && SelfGravity != 0 && HighOrderParams.rk4_gravity_per_stage == 0) {
        snapshot_rk4_gravity_level(rk4_level_grav_cache(level), loc_grids.data(), nloc,
                                   /*reset_snap=*/true, /*baryon_slot=*/0, /*part_slot=*/0);
      }
    }
    if (run_rk_stage_solve(/*cur_stage=*/0) == FAIL) {
      return FAIL;
    }
    return apply_final_stage_diffusion();
  }

  /* Step 3: Stage > 0 checks eligibility for solver-agnostic target nowait halo overlap.
     Only RK2 stage 1 uses OldBaryonField midpoint averaging in DepositBaryons; reset on exit. */
  struct RK2DepositGuard {
    RK2DepositGuard(int ts, int st) { RK2SecondStepBaryonDeposit = (ts == 2 && st == 1) ? 1 : 0; }
    ~RK2DepositGuard() { RK2SecondStepBaryonDeposit = 0; }
  } rk2_deposit_guard(TimeStepping, stage);
  struct RK4DepositStageGuard {
    explicit RK4DepositStageGuard(FLOAT w) { RK4BaryonDepositStageWhen = w; }
    ~RK4DepositStageGuard() { RK4BaryonDepositStageWhen = FLOAT(0.0); }
  };
  bool has_reflecting_bc = false;
  bool has_nonperiodic_bc = false;
  for (int dim = 0; dim < MetaData->TopGridRank; ++dim) {
    if (MetaData->LeftFaceBoundaryCondition[dim] == reflecting ||
        MetaData->RightFaceBoundaryCondition[dim] == reflecting) {
      has_reflecting_bc = true;
    }
    if (MetaData->LeftFaceBoundaryCondition[dim] != periodic ||
        MetaData->RightFaceBoundaryCondition[dim] != periodic) {
      has_nonperiodic_bc = true;
    }
  }
  const bool need_l0_post_sib_ext_bc = (level == 0 && NumberOfGrids > 1 && has_nonperiodic_bc);
  // Require estimated 2x conserved-field scratch to fit in max(free_vram / 2, 64 MiB).
  const bool need_stage1_grav = (SelfGravity != 0 && enzo::hydro::is_active(HydroMethod) != 0);
  bool vram_fits_overlap = true;
  if (enzo::target::gpu_active() && nloc > 0) {
    std::size_t free_b = 0, total_b = 0;
    if (enzo::device_pool::query_vram_info_cached(0, &free_b, &total_b) && free_b > 0) {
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
      !enzo::hydro::is_mhd_ct(HydroMethod) && !has_reflecting_bc && !need_l0_post_sib_ext_bc &&
      !need_stage1_grav && !UseSGSModel &&
      !(HydroMethod == MHD_RK && (UseMagneticSupernovaFeedback || StellarWindFeedback)) && nloc > 0;

  // Step 4: Overlap interior RK fluxes with deferred MPI halo exchange when eligible.
  const double t_rk_stage0 = ReturnWallTime();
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
    // Synchronous path: finish BCs and optional midpoint gravity before full RK stage solve.
    if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              Level) == FAIL) {
      return FAIL;
    }
    if (need_stage1_grav) {
      const bool rk4_2solve = (TimeStepping == 4 && HighOrderParams.rk4_gravity_per_stage == 0);
      if (rk4_2solve) {
        // Default SSP-RK(5,4) 2-solve predictor/interpolated self-gravity schedule: solve once at
        // t^{n+1} on stage 1 (accounting for stage-1 baryon time offset c_1*dt) and linearly
        // blend (AccelerationField, PotentialField) to (1 - c_s) * F^n + c_s * F^{pred}.
        if (stage == 1) {
          RK4DepositStageGuard rk4_dep_guard(enzo::rk::rk_stage_weights(4, 1).when);
          if (PrepareDensityField(LevelArray, level, MetaData, FLOAT(1.0),
                                  SiblingGridListStorage) == FAIL) {
            return FAIL;
          }
          ComputeLevelGravity(Grids, hydro_order, NumberOfGrids, local_grids, level, MetaData, norm,
                              top_grid_dt, LevelCycleCount, /*copy_potential_to_baryon=*/false,
                              /*call_problem_specific=*/false);
          if (SetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                      Level, LevelCycleCount[level]) == FAIL) {
            return FAIL;
          }
          if (nloc > 0) {
            snapshot_rk4_gravity_level(rk4_level_grav_cache(level), loc_grids.data(), nloc,
                                       /*reset_snap=*/false, /*baryon_slot=*/1, /*part_slot=*/1);
          }
        }
        if (nloc > 0) {
          const Real c_s = static_cast<Real>(enzo::rk::rk_stage_weights(4, stage).when);
          blend_rk4_gravity_level(rk4_level_grav_cache(level), Real(1.0) - c_s, c_s);
        }
      } else {
        const FLOAT When = enzo::rk::rk_stage_weights(TimeStepping, stage).when;
        RK4DepositStageGuard rk4_dep_guard((TimeStepping == 4) ? When : FLOAT(0.0));
        if (PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage) ==
            FAIL) {
          if (TimeStepping == 4) {
            rk4_level_grav_cache(level).release();
          }
          return FAIL;
        }
        ComputeLevelGravity(Grids, hydro_order, NumberOfGrids, local_grids, level, MetaData, norm,
                            top_grid_dt, LevelCycleCount, /*copy_potential_to_baryon=*/false,
                            /*call_problem_specific=*/false);
        if (SetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                    Level, LevelCycleCount[level]) == FAIL) {
          if (TimeStepping == 4) {
            rk4_level_grav_cache(level).release();
          }
          return FAIL;
        }
        if (TimeStepping == 4 && nloc > 0) {
          if (stage == 2) {
            // Capture c_2 particle accelerations to bracket exact t^{n+1/2} with stage 3 (c_3).
            snapshot_rk4_gravity_level(rk4_level_grav_cache(level), loc_grids.data(), nloc,
                                       /*reset_snap=*/true, /*baryon_slot=*/-1, /*part_slot=*/0);
          } else if (stage == 3) {
            // Capture c_3 (AccelerationField, PotentialField) for t^{n+1} extrapolation and
            // c_3 particle accelerations for exact t^{n+1/2} midpoint interpolation.
            snapshot_rk4_gravity_level(rk4_level_grav_cache(level), loc_grids.data(), nloc,
                                       /*reset_snap=*/false, /*baryon_slot=*/0, /*part_slot=*/1);
          }
        }
      }
    }
    if (run_rk_stage_solve(stage) == FAIL) {
      if (TimeStepping == 4 && need_stage1_grav) {
        rk4_level_grav_cache(level).release();
      }
      return FAIL;
    }
    if (stage == final_stage && TimeStepping == 4 && need_stage1_grav) {
      if (nloc > 0) {
        if (HighOrderParams.rk4_gravity_per_stage == 0) {
          // Restore parent (AccelerationField, PotentialField) to t^{n+1} and center particle
          // accelerations at exact leapfrog midpoint 0.5 * (F^n + F^{pred}).
          blend_rk4_gravity_level(rk4_level_grav_cache(level), Real(0.0), Real(1.0));
          blend_rk4_particle_accel_level(rk4_level_grav_cache(level), Real(0.5), Real(0.5));
        } else {
          // Extrapolate (AccelerationField, PotentialField) linearly from (c_3, c_4) to t^{n+1}
          // and interpolate particle accelerations between (c_2, c_3) to exact t^{n+1/2}.
          const double c2 = static_cast<double>(enzo::rk::rk_stage_weights(4, 2).when);
          const double c3 = static_cast<double>(enzo::rk::rk_stage_weights(4, 3).when);
          const double c4 = static_cast<double>(enzo::rk::rk_stage_weights(4, 4).when);
          const Real w4_ext = static_cast<Real>((1.0 - c3) / (c4 - c3));
          const Real w3_ext = Real(1.0) - w4_ext;
          blend_rk4_gravity_level(rk4_level_grav_cache(level), w3_ext, w4_ext,
                                  /*use_current_as_slot1=*/true);
          const Real w3_mid = static_cast<Real>((c2 - 0.5) / (c2 - c3));
          const Real w2_mid = Real(1.0) - w3_mid;
          blend_rk4_particle_accel_level(rk4_level_grav_cache(level), w2_mid, w3_mid);
        }
      }
      rk4_level_grav_cache(level).release();
    }
  }

  // Step 5: Apply final-stage diffusion and attribute wall cost.
  const int rk_rc = apply_final_stage_diffusion();
  if (rk_rc != FAIL && nloc > 0) {
    const double dt_rk = std::max(0.0, ReturnWallTime() - t_rk_stage0) *
                         (enzo::target::gpu_active()
                              ? 1.0
                              : static_cast<double>(std::max<int>(1, enzo_omp::max_threads())));
    double tot_rk_work = 0.0;
    for (int k = 0; k < nloc; ++k) {
      const double hpf =
          HPParams.enabled ? static_cast<double>(loc_grids[k]->ComputeHPGridWorkFactor()) : 1.0;
      tot_rk_work += std::max(1.0, static_cast<double>(loc_grids[k]->GetActiveSize()) * hpf);
    }
    if (dt_rk > 0.0 && tot_rk_work > 0.0) {
      for (int k = 0; k < nloc; ++k) {
        const double hpf =
            HPParams.enabled ? static_cast<double>(loc_grids[k]->ComputeHPGridWorkFactor()) : 1.0;
        const double w = std::max(1.0, static_cast<double>(loc_grids[k]->GetActiveSize()) * hpf);
        loc_grids[k]->AddToCost(0, dt_rk * (w / tot_rk_work));
      }
    }
  }
  return rk_rc;
}

// Runs level-wide pre-loop physics batches into state_out: rank-slice particle advance on
// both GPU and OpenMP CPU, plus (when GPU offload is active and Grackle/Gadget cooling are
// off) batched non-equilibrium chemistry/cooling and Pop III cluster candidate pre-filtering.
// Records wall timings and distributes cooling cost across local grids by active cell count.
int LevelPipeline::RunLevelPhysicsPreBatch(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                           PhysicsBatchState &state_out, Real dt_factor,
                                           Real time_offset_frac) {
  state_out.batched_rate_cool = false;
  state_out.batched_update_particles = false;
  state_out.t_part_sec = 0.0;
  state_out.t_cool_batch_sec = 0.0;
  state_out.skip_star_handler.clear();

  // Direct rank-slice kick-drift-kick particle advance (executes on both GPU and OpenMP CPU).
  const double t_p0 = ReturnWallTime();
  state_out.batched_update_particles =
      enzo::particles::AdvanceRankParticlesLevel(Grids, NumberOfGrids, level);
  state_out.t_part_sec = std::max(0.0, ReturnWallTime() - t_p0);

  bool use_grackle_flag = false;
#ifdef USE_GRACKLE
  use_grackle_flag = (grackle_data != nullptr && grackle_data->use_grackle == TRUE);
#endif
  // Batch non-equilibrium rate/cool solves on GPU and CPU (skip ProblemType 62, Grackle, Gadget).
  if (!use_grackle_flag && MultiSpecies && RadiativeCooling && GadgetEquilibriumCooling == 0 &&
      ProblemType != 62 &&
      (enzo::target::gpu_active() ||
       (!enzo::cooling::ForceLegacyFortranCooling() && MetalCooling != CEN_METAL_COOLING))) {
    std::vector<grid *> phys_grids;
    phys_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
    double tot_cool_cells = 0.0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        phys_grids.push_back(Grids[g1]->GridData);
        tot_cool_cells += std::max(1.0, static_cast<double>(Grids[g1]->GridData->GetActiveSize()));
      }
    }
    if (!phys_grids.empty()) {
      const double t_c0 = ReturnWallTime();
      if (EnzoSolveRateAndCoolEquationsBatch(phys_grids.data(), static_cast<int>(phys_grids.size()),
                                             FALSE, dt_factor, time_offset_frac) == FAIL) {
        return FAIL;
      }
      state_out.t_cool_batch_sec = std::max(0.0, ReturnWallTime() - t_c0);
      if (state_out.t_cool_batch_sec > 0.0 && tot_cool_cells > 0.0) {
        for (grid *pg : phys_grids) {
          const double ac = std::max(1.0, static_cast<double>(pg->GetActiveSize()));
          pg->AddToCost(0, state_out.t_cool_batch_sec * (ac / tot_cool_cells));
        }
      }
    }
    state_out.batched_rate_cool = true;
  }

  if (!enzo::target::gpu_active()) {
    return SUCCESS;
  }

  // Enqueue async special-star SoA gather BEFORE EnzoBatchPreFilterPop3Cluster's
  // stream sync so StarParticleFinalize consumes the updated star kinematics with
  // zero extra stream synchronization whenever no new stars are formed.
  if (StarParticleCreation || StarParticleFeedback) {
    enzo::particles::RankStarTable::instance().prefetch_local_kinematics_async(level);
  }

  EnzoBatchPreFilterPop3Cluster(Grids, NumberOfGrids, state_out.skip_star_handler);
  return SUCCESS;
}

PreStrangBaryonSnapshot::~PreStrangBaryonSnapshot() noexcept {
  clear();
}

void PreStrangBaryonSnapshot::clear() noexcept {
  for (Entry &e : entries) {
    if (e.d_buf != nullptr) {
      enzo::device_pool::free_device_slab(e.d_buf, e.d_bytes);
      e.d_buf = nullptr;
      e.d_bytes = 0;
    }
    e.h_buf.clear();
  }
  entries.clear();
}

// Snapshots all local grids' active BaryonField[0..nbf) state at start of step t_n into out
// before the leading Strang chemistry half-step mutates BaryonField. Stays device-resident via
// D2D copy of active nbf*stride*sizeof(Real) bytes (after RequireOnDevice kReadOnly to flush
// pending device zeros) when kBaryons is device-valid; otherwise captures host arrays. MPI-local.
void LevelPipeline::SavePreStrangBaryonSnapshot(HierarchyEntry *Grids[], int NumberOfGrids,
                                                PreStrangBaryonSnapshot &out) {
  out.clear();
  out.entries.reserve(static_cast<std::size_t>(NumberOfGrids));
  const bool on_dev = enzo::target::gpu_active();
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() <= 0) {
      continue;
    }
    PreStrangBaryonSnapshot::Entry e{};
    e.g = g;
    e.nbf = g->ReturnNumberOfBaryonFields();
    e.size = g->GetGridSize();
    e.stride = g->GetBaryonFieldStride();
    const int padded_stride = grid::ComputePaddedFieldStride(e.size);
    bool captured_on_dev = false;
    if (on_dev && g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons) &&
        e.stride == padded_stride && e.size > 0) {
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      e.stride = g->GetBaryonFieldStride();
      const std::size_t active_bytes =
          static_cast<std::size_t>(e.nbf) * static_cast<std::size_t>(e.stride) * sizeof(Real);
      if (active_bytes > 0 && g->GetDeviceBaryonSlab() != nullptr &&
          g->GetDeviceState().device_bytes(enzo::target::FieldGroupIndex::kBaryons) >=
              active_bytes) {
        e.d_bytes = active_bytes;
        e.d_buf = static_cast<Real *>(enzo::device_pool::alloc_device_slab(active_bytes));
        enzo::device_pool::memcpy_d2d(e.d_buf, g->GetDeviceBaryonSlab(), active_bytes);
        captured_on_dev = true;
      }
    }
    if (!captured_on_dev) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const std::size_t n_elems =
          static_cast<std::size_t>(e.nbf) * static_cast<std::size_t>(e.size);
      e.h_buf.resize(n_elems);
      for (int f = 0; f < e.nbf; ++f) {
        const Real *src = g->AccessBaryonField(f);
        if (src != nullptr) {
          std::memcpy(
              e.h_buf.data() + static_cast<std::size_t>(f) * static_cast<std::size_t>(e.size), src,
              static_cast<std::size_t>(e.size) * sizeof(Real));
        }
      }
    }
    out.entries.push_back(std::move(e));
  }
}

// Restores each snapshotted local grid's OldBaryonField[0..nbf) to the pre-Strang t_n state so
// AMR fine-grid temporal interpolation remains 2nd-order accurate after hydro overwrites
// OldBaryonField with post-half-step baryons. Uses D2D copy when kOldBaryons matches stride on
// GPU, else bounded per-field D2H or host memcpy, and releases snap buffers. MPI-local.
void LevelPipeline::RestorePreStrangOldBaryons(PreStrangBaryonSnapshot &snap) {
  for (PreStrangBaryonSnapshot::Entry &e : snap.entries) {
    grid *g = e.g;
    if (g == nullptr) {
      continue;
    }
    g->EnsureOldBaryonSlab(e.nbf, e.size);
    if (e.d_buf != nullptr && e.d_bytes > 0) {
      if (enzo::target::gpu_active() && g->GetOldBaryonFieldStride() == e.stride) {
        g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
      }
      if (g->GetOldBaryonFieldStride() == e.stride && g->GetDeviceOldBaryonSlab() != nullptr &&
          g->GetDeviceState().device_bytes(enzo::target::FieldGroupIndex::kOldBaryons) >=
              e.d_bytes) {
        enzo::device_pool::memcpy_d2d(g->GetDeviceOldBaryonSlab(), e.d_buf, e.d_bytes);
        g->MarkDeviceDirty(enzo::target::FieldGroupIndex::kOldBaryons);
      } else {
        g->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
        const std::size_t field_bytes = static_cast<std::size_t>(e.size) * sizeof(Real);
        for (int f = 0; f < e.nbf; ++f) {
          Real *dst = g->AccessOldBaryonField(f);
          if (dst != nullptr) {
            const Real *d_src =
                e.d_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(e.stride);
            enzo::device_pool::memcpy_d2h(dst, d_src, field_bytes, 0,
                                          enzo::target::FieldGroupIndex::kOldBaryons);
          }
        }
      }
    } else if (!e.h_buf.empty()) {
      g->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
      for (int f = 0; f < e.nbf; ++f) {
        Real *dst = g->AccessOldBaryonField(f);
        if (dst != nullptr) {
          std::memcpy(
              dst, e.h_buf.data() + static_cast<std::size_t>(f) * static_cast<std::size_t>(e.size),
              static_cast<std::size_t>(e.size) * sizeof(Real));
        }
      }
    }
  }
  snap.clear();
}

// Executes one outer Strang chemistry/cooling/dust half-step of duration dt_factor*dt_level
// (code time units) evaluated at Grids[0]->Time + time_offset_frac*dt_level across all grids on
// the level. Participates collectively in standalone optically thin LET builds across all MPI
// ranks (including empty ranks), routes native solver through EnzoSolveRateAndCoolEquationsBatch
// (GPU/CPU) or OpenMP MultiSpeciesHandler fallback, and outputs wall time [s] in t_cool_sec_out.
int LevelPipeline::RunLevelChemistryHalfStep(HierarchyEntry *Grids[], int NumberOfGrids,
                                             [[maybe_unused]] int level, Real dt_level,
                                             Real dt_factor, Real time_offset_frac,
                                             double &t_cool_sec_out) {
  t_cool_sec_out = 0.0;
  if (NumberOfGrids <= 0 || Grids == nullptr) {
    return SUCCESS;
  }

  if (RadiativeCooling && !GadgetEquilibriumCooling && RadiationFieldType != 0) {
    if (RadiationFieldCalculateRates(Grids[0]->GridData->ReturnTime() +
                                     time_offset_frac * dt_level) == FAIL) {
      ENZO_FAIL("Error in RadiationFieldCalculateRates (Strang half-step).");
    }
  }

  std::vector<grid *> phys_grids;
  phys_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  double tot_cool_cells = 0.0;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1]->GridData != nullptr &&
        Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      phys_grids.push_back(Grids[g1]->GridData);
      tot_cool_cells += std::max(1.0, static_cast<double>(Grids[g1]->GridData->GetActiveSize()));
    }
  }

#ifdef TRANSFER
  if (enzo::rt::IsStandaloneOpticallyThinActive()) {
    const FLOAT ot_eval_time = Grids[0]->GridData->ReturnTime() + time_offset_frac * dt_level;
    enzo::rt::DistributedSourceLET::instance().ensure_built(
        phys_grids.empty() ? nullptr : phys_grids.data(), static_cast<int>(phys_grids.size()),
        ot_eval_time);
    if (!phys_grids.empty()) {
      if (grid::EvaluateOpticallyThinRadiationBatch(
              phys_grids.data(), static_cast<int>(phys_grids.size()), ot_eval_time,
              enzo::rt::DistributedSourceLET::instance().global_source_count()) == FAIL) {
        ENZO_FAIL("Error in grid::EvaluateOpticallyThinRadiationBatch (Strang half-step).\n");
      }
    }
  }
#endif

  if (phys_grids.empty()) {
    return SUCCESS;
  }

  bool use_grackle_flag = false;
#ifdef USE_GRACKLE
  use_grackle_flag = (grackle_data != nullptr && grackle_data->use_grackle == TRUE);
#endif

  const double t_c0 = ReturnWallTime();
  if (!use_grackle_flag && MultiSpecies && RadiativeCooling && GadgetEquilibriumCooling == 0 &&
      ProblemType != 62 &&
      (enzo::target::gpu_active() ||
       (!enzo::cooling::ForceLegacyFortranCooling() && MetalCooling != CEN_METAL_COOLING))) {
    if (EnzoSolveRateAndCoolEquationsBatch(phys_grids.data(), static_cast<int>(phys_grids.size()),
                                           FALSE, dt_factor, time_offset_frac) == FAIL) {
      return FAIL;
    }
  } else {
    enzo_omp::ParallelExceptionGuard exc_guard;
    const int nloc = static_cast<int>(phys_grids.size());
#ifdef _OPENMP
    const bool par_loop = !enzo::target::gpu_active() && (nloc > 1);
#pragma omp parallel for if (par_loop) schedule(dynamic, 1)
#endif
    for (int i = 0; i < nloc; ++i) {
      exc_guard.run([&]() -> int {
        return phys_grids[static_cast<std::size_t>(i)]->MultiSpeciesHandler(dt_factor,
                                                                            time_offset_frac);
      });
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      return FAIL;
    }
  }
  t_cool_sec_out = std::max(0.0, ReturnWallTime() - t_c0);
  if (t_cool_sec_out > 0.0 && tot_cool_cells > 0.0) {
    for (grid *pg : phys_grids) {
      const double ac = std::max(1.0, static_cast<double>(pg->GetActiveSize()));
      pg->AddToCost(0, t_cool_sec_out * (ac / tot_cool_cells));
    }
  }
  return SUCCESS;
}

void LevelPipeline::FlushLevelParticleMutations(int level) {
  auto &store = enzo::particles::RankParticleStore::instance();
  if (store.is_initialized()) {
    store.flush_mutations(level);
  }
}

bool LevelPipeline::DepositRankParticlesLevel(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                              int level, FLOAT EvaluateTime) {
  return enzo::particles::DepositRankParticlesToLevel(Grids, StartGrid, EndGrid, level,
                                                      EvaluateTime);
}

// Applies comoving expansion source terms across the level via the batched GPU kernel when
// ComovingCoordinates, GPU offload, and ideal EOS (EOSType == 0) are on; else per grid.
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

// Dispatches coalesced sibling ghost-zone exchange for target over [StartGrid, EndGrid) when
// eligible; excludes shearing boxes, non-acceleration MHD_Li faces, and (under
// BITWISE_IDENTICALITY) CPU runs so legacy reduction ordering is preserved.
// Raises ENZO_FAIL on error.
bool LevelPipeline::TryExchangeSiblingHalos(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                            SiblingGridList SiblingList[], TopGridData *MetaData,
                                            int level, enzo::amr::BoundaryFieldTarget target) {
  const bool block_mhd_ct =
      !enzo::amr::is_accel_target(target) && enzo::hydro::is_mhd_ct(HydroMethod);
#ifdef BITWISE_IDENTICALITY
  if (!enzo::target::gpu_active() || ShearingBoundaryDirection != -1 || block_mhd_ct) {
    return false;
  }
#else
  if (ShearingBoundaryDirection != -1 || block_mhd_ct) {
    return false;
  }
#endif
  if (enzo::amr::ExchangeSiblingHalosCoalesced(Grids, StartGrid, EndGrid, SiblingList, MetaData,
                                               level, target) == FAIL) {
    ENZO_FAIL("ExchangeSiblingHalosCoalesced failed!\n");
  }
  return true;
}

}  // namespace enzo::level
