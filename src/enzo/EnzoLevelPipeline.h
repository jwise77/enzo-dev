/***********************************************************************
/
/  LEVEL-WIDE AMR EXECUTION PIPELINE & WORK PARTITIONING (LAYER 4)
/
/  PURPOSE:
/    Encapsulates level-wide GPU/OpenMP batch orchestration, Heavy/Light
/    OpenMP grid partitioning, residency synchronization, flat PPM hydro
/    dispatch, gravity/physics/particle/flux/RT/rebuild-hierarchy batch
/    facades so high-level AMR drivers (EvolveLevel, RebuildHierarchy,
/    PrepareDensityField, UpdateFromFinerGrids, SetBoundaryConditions,
/    EvolvePhotons, etc.) contain zero raw GPU staging or residency
/    plumbing.
/
************************************************************************/

#ifndef ENZO_LEVEL_PIPELINE_H_
#define ENZO_LEVEL_PIPELINE_H_

#include <cstdint>
#include <vector>

#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

struct HierarchyEntry;
struct LevelHierarchyEntry;
struct SiblingGridList;
struct TopGridData;
struct fluxes;
class grid;
class ProtoSubgrid;

namespace enzo::level {

// Partitions a level's grid list into "heavy" grids (executed sequentially with
// inner OpenMP parallelism) and "light" grids (executed across outer OpenMP
// threads on CPU, or sequentially on host when offloading to GPU).
struct WorkPartition {
  std::vector<Eint> heavy_grids;
  std::vector<Eint> light_grids;

  static WorkPartition PartitionByWork(HierarchyEntry *Grids[], const std::vector<Eint> &grid_order,
                                       Eint local_grids, double particle_weight, double heavy_frac,
                                       double min_heavy_work, double alt_active_min = 0.0,
                                       double alt_heavy_frac = 0.0);

  template <typename Fn>
  void Execute(Fn &&run_grid, bool allow_inner_on_single_light = false) const {
    const Eint max_t = static_cast<Eint>(enzo_omp::max_threads());
    if (!heavy_grids.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, max_t);
      for (Eint g1 : heavy_grids) {
        run_grid(g1);
      }
    }
    if (!light_grids.empty()) {
      const Eint nlight = static_cast<Eint>(light_grids.size());
      const Eint light_outer = (nlight < max_t) ? nlight : max_t;
      const Eint light_inner =
          (allow_inner_on_single_light && nlight == 1 && max_t > 1) ? max_t : 1;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, light_inner);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
      const bool use_gpu = enzo::target::gpu_active();
#pragma omp parallel for if (light_outer > 1 && !use_gpu) schedule(dynamic, 1)
#endif
      for (Eint idx = 0; idx < nlight; ++idx) {
        exc_guard.run([&]() -> Eint {
          run_grid(light_grids[idx]);
          return SUCCESS;
        });
      }
      exc_guard.check_or_rethrow();
    }
  }
};

struct PhysicsBatchState {
  bool batched_rate_cool = false;
  bool batched_update_particles = false;
  std::vector<std::uint8_t> skip_star_handler;
};

struct LevelPipeline {
  // ---- General residency & level execution queries ----
  static bool DeviceOffloadActive() noexcept { return enzo::target::gpu_active(); }

  static void EnsureGridsOnHost(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                std::uint32_t field_mask, enzo::target::AccessMode mode);

  static void EnsureGridListOnHost(grid *const *grids, Eint ngrids, std::uint32_t field_mask,
                                   enzo::target::AccessMode mode);

  // ---- EvolveLevel stage orchestrators ----
  static void ClearLevelBoundaryFluxes(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                                       bool thread_grid_loop);

  static void ComputeLevelGravity(HierarchyEntry *Grids[], const std::vector<Eint> &hydro_order,
                                  Eint NumberOfGrids, Eint local_grids, Eint level,
                                  TopGridData *MetaData, Real *norm, Real top_grid_dt,
                                  Eint LevelCycleCount[]);

  // Attempts flat-batched PPM DirectEuler evolution (GPU single-source or CPU
  // flat OpenMP). Returns true if ALL local grids were solved; otherwise returns
  // false and populates `remaining_grids_out` with any grids still needing
  // per-grid AdvanceGridHydroStage (empty means run all `NumberOfGrids`).
  static bool AdvanceLevelFlatPPM(HierarchyEntry *Grids[], const std::vector<Eint> &hydro_order,
                                  Eint NumberOfGrids, Eint local_grids, Eint level,
                                  Eint LevelCycleCount[], Eint NumberOfSubgrids[],
                                  fluxes **SubgridFluxesEstimate[], TopGridData *MetaData,
                                  std::vector<Eint> &remaining_grids_out);

  static Eint RunLevelPhysicsPreBatch(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                      PhysicsBatchState &state_out);

  static void ApplyLevelComovingExpansion(HierarchyEntry *Grids[], Eint NumberOfGrids);

  // ---- Halo exchange facade (SetBoundaryConditions) ----
  static bool TryExchangeSiblingHalos(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                      SiblingGridList SiblingList[], Eint NumberOfGrids,
                                      TopGridData *MetaData, bool use_fast_sib);

  // ---- Low-level device batch operations (implemented in Grid_*.C) ----
  static bool FindSubgridsLevelDevice(HierarchyEntry *Grids[], Eint count, Eint level,
                                      std::int64_t &TotalFlaggedCells, Eint &FlaggedGrids);
  static void InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g, const std::uint8_t *mask);

  static bool DepositParticleMassFieldLevelDevice(HierarchyEntry *Grids[], Eint StartGrid,
                                                  Eint EndGrid, FLOAT EvaluateTime);
  static bool PrepareGMF1LevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid);
  static bool PrepareGMF2aLevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                      SiblingGridList SiblingList[], TopGridData *MetaData,
                                      Eint level, FLOAT When);
  static bool PrepareGMF2bLevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                      Eint level);
  static bool CopyOverlappingMassFieldLevelDevice(HierarchyEntry *Grids[], Eint StartGrid,
                                                  Eint EndGrid, SiblingGridList SiblingList[],
                                                  TopGridData *MetaData);

  static bool UpdateFromFinerGridsFluxLevelDevice(HierarchyEntry *Grids[],
                                                  const Eint *local_flux_grids, Eint nloc_flux,
                                                  Eint NumberOfSubgrids[],
                                                  fluxes **SubgridFluxesEstimate[],
                                                  LevelHierarchyEntry *SUBlingList[],
                                                  TopGridData *MetaData);

  static void ScanNewStarParticleCandidatesDevice(grid *const *grids, Eint ngrids,
                                                  std::uint8_t *out_status);

  static bool UpdateParticlePositionsLevelDevice(HierarchyEntry *Grids[], Eint NumberOfGrids);
  static bool ComovingExpansionTermsLevelDevice(HierarchyEntry *Grids[], Eint NumberOfGrids);
  static bool AddToBoundaryFluxesLevelDevice(HierarchyEntry *Grids[],
                                             fluxes **SubgridFluxesEstimate[], Eint NumberOfGrids,
                                             Eint NumberOfSubgrids[]);

  static bool DepositParticleMassFlaggingFieldLevelDevice(LevelHierarchyEntry *LevelArray[],
                                                          Eint level, Eint ParticleMassMethod,
                                                          Eint MustRefineMethod);
  static bool TryConsumeDevicePMFFBitmask(Eint level, grid *const *grids, Eint ngrids,
                                          const std::uint32_t *&d_bits_out,
                                          std::int64_t *per_grid_word_off_out);
  static void ReleaseDevicePMFFBitmask() noexcept;

  static bool MoveAllParticlesLevelDevice(grid *const *parents, const Eint *child_offsets,
                                          const Eint *child_counts, grid *const *children,
                                          Eint ngroups);

  static void ScanSiblingParticleCrossersDevice(grid *const *grids, Eint ngrids,
                                                std::uint8_t *out_status);

  static bool DistributeSubgridParticlesLocalDevice(HierarchyEntry *GridHierarchyPointer[],
                                                    Eint NumberOfGrids, grid *SubgridPointers[],
                                                    Eint NumberOfSubgrids);
};

}  // namespace enzo::level

#endif  // ENZO_LEVEL_PIPELINE_H_
