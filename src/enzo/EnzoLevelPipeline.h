/***********************************************************************
/
/  LEVEL-WIDE AMR EXECUTION PIPELINE & WORK PARTITIONING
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

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoBoundaryTarget.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"

struct HierarchyEntry;
struct LevelHierarchyEntry;
struct SiblingGridList;
struct TopGridData;
struct fluxes;
class grid;
class ExternalBoundary;
class ProtoSubgrid;

namespace enzo::amr {
struct LevelFlaggingAndNestingPlan;

bool GridBoxesTouchOrOverlap(grid *a, grid *b, int rank, const TopGridData *meta) noexcept;
void ExpandTouchingGridMask(grid *const *grids, int num_grids, const TopGridData *meta, int *mask);
}  // namespace enzo::amr

int ComputeHPOrderAndCTConsensusForLevel(grid *const *grids, int num_grids,
                                         const TopGridData *MetaData,
                                         LevelHierarchyEntry *fine_level = nullptr);

namespace enzo::level {

// Partitions a level's grid list into "heavy" grids (executed sequentially with
// inner OpenMP parallelism) and "light" grids (executed across outer OpenMP
// threads on CPU, or sequentially on host when offloading to GPU).
struct WorkPartition {
  std::vector<int> heavy_grids;
  std::vector<int> light_grids;

  static WorkPartition PartitionByWork(HierarchyEntry *Grids[], const std::vector<int> &grid_order,
                                       int local_grids, double particle_weight, double heavy_frac,
                                       double min_heavy_work, double alt_active_min = 0.0,
                                       double alt_heavy_frac = 0.0);

  // Runs run_grid sequentially with inner OpenMP on heavy_grids, then across outer OpenMP
  // threads on light_grids (or sequentially on host under GPU offload). Re-throws captured
  // exceptions after the parallel region exits via ParallelExceptionGuard.
  template <typename Fn>
  void Execute(Fn &&run_grid, bool allow_inner_on_single_light = false) const {
    const int max_t = static_cast<int>(enzo_omp::max_threads());
    if (!heavy_grids.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, max_t);
      for (int g1 : heavy_grids) {
        run_grid(g1);
      }
    }
    if (!light_grids.empty()) {
      const int nlight = static_cast<int>(light_grids.size());
      const int light_outer = (nlight < max_t) ? nlight : max_t;
      const int light_inner = (allow_inner_on_single_light && nlight == 1 && max_t > 1) ? max_t : 1;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, light_inner);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
      const bool use_gpu = enzo::target::gpu_active();
#pragma omp parallel for if (light_outer > 1 && !use_gpu) schedule(dynamic, 1)
#endif
      for (int idx = 0; idx < nlight; ++idx) {
        exc_guard.run([&]() -> int {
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
  double t_part_sec = 0.0;
  double t_cool_batch_sec = 0.0;
  std::vector<std::uint8_t> skip_star_handler;
};

struct PreStrangBaryonSnapshot {
  struct Entry {
    grid *g = nullptr;
    Real *d_buf = nullptr;
    std::size_t d_bytes = 0;
    std::vector<Real> h_buf;
    int nbf = 0;
    int size = 0;
    int stride = 0;
  };
  std::vector<Entry> entries;

  PreStrangBaryonSnapshot() = default;
  PreStrangBaryonSnapshot(const PreStrangBaryonSnapshot &) = delete;
  PreStrangBaryonSnapshot &operator=(const PreStrangBaryonSnapshot &) = delete;
  ~PreStrangBaryonSnapshot() noexcept;
  void clear() noexcept;
};

struct LevelPipeline {
  // ---- General residency & level execution queries ----
  static bool DeviceOffloadActive() noexcept { return enzo::target::gpu_active(); }

  static void EnsureGridsOnHost(HierarchyEntry *Grids[], int NumberOfGrids,
                                std::uint32_t field_mask, enzo::target::AccessMode mode);

  static void EnsureGridListOnHost(grid *const *grids, int ngrids, std::uint32_t field_mask,
                                   enzo::target::AccessMode mode);

  // ---- EvolveLevel stage orchestrators ----
  static void ClearLevelBoundaryFluxes(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                       bool thread_grid_loop);

  static void ComputeLevelGravity(HierarchyEntry *Grids[], const std::vector<int> &hydro_order,
                                  int NumberOfGrids, int local_grids, int level,
                                  TopGridData *MetaData, Real *norm, Real top_grid_dt,
                                  int LevelCycleCount[], bool copy_potential_to_baryon = true,
                                  bool call_problem_specific = true);

  // Attempts flat-batched PPM DirectEuler evolution (GPU single-source or CPU
  // flat OpenMP). Returns true if ALL local grids were solved; otherwise returns
  // false and populates `remaining_grids_out` with any grids still needing
  // per-grid AdvanceGridHydroStage (empty means run all `NumberOfGrids`).
  static bool AdvanceLevelFlatPPM(HierarchyEntry *Grids[], const std::vector<int> &hydro_order,
                                  int NumberOfGrids, int local_grids, int level,
                                  int LevelCycleCount[], int NumberOfSubgrids[],
                                  fluxes **SubgridFluxesEstimate[], TopGridData *MetaData,
                                  std::vector<int> &remaining_grids_out);

  // Unified single-source CPU/GPU RK2 stage driver for HD_RK and MHD_RK.
  // Stage 1 optionally overlaps interior face/cell computation with
  // SiblingHaloSession cross-rank MPI halo exchange when eligible.
  static int AdvanceLevelRK2Stage(int stage, HierarchyEntry *Grids[],
                                  const std::vector<int> &hydro_order, int NumberOfGrids,
                                  int local_grids, int level, int LevelCycleCount[],
                                  int NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                                  TopGridData *MetaData, ExternalBoundary *Exterior,
                                  SiblingGridList *SiblingList, LevelHierarchyEntry *Level,
                                  LevelHierarchyEntry *LevelArray[],
                                  SiblingGridList **SiblingGridListStorage, Real *norm,
                                  Real top_grid_dt, bool allow_halo_overlap = true);

  static int RunLevelPhysicsPreBatch(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                     PhysicsBatchState &state_out, Real dt_factor = Real(1.0),
                                     Real time_offset_frac = Real(0.5));

  static void SavePreStrangBaryonSnapshot(HierarchyEntry *Grids[], int NumberOfGrids,
                                          PreStrangBaryonSnapshot &out);

  static void RestorePreStrangOldBaryons(PreStrangBaryonSnapshot &snap);

  static int RunLevelChemistryHalfStep(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                       Real dt_level, Real dt_factor, Real time_offset_frac,
                                       double &t_cool_sec_out);

  static void FlushLevelParticleMutations(int level);

  static void ApplyLevelComovingExpansion(HierarchyEntry *Grids[], int NumberOfGrids);

  // ---- Halo exchange facade (SetBoundaryConditions) ----
  static bool TryExchangeSiblingHalos(
      HierarchyEntry *Grids[], int StartGrid, int EndGrid, SiblingGridList SiblingList[],
      TopGridData *MetaData, int level = 0,
      enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

  // ---- Low-level device batch operations (implemented in Grid_*.C) ----
  static bool FindSubgridsLevelDevice(HierarchyEntry *Grids[], int count, int level,
                                      const TopGridData *MetaData,
                                      const enzo::amr::LevelFlaggingAndNestingPlan &plan,
                                      std::int64_t &TotalFlaggedCells, int &FlaggedGrids);
  static void InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g, const std::uint8_t *mask);

  static bool DepositRankParticlesLevel(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                        int level, FLOAT EvaluateTime);
  static bool DepositParticleMassFieldLevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                  int EndGrid, FLOAT EvaluateTime);
  static bool PrepareGMF1LevelDevice(HierarchyEntry *Grids[], int StartGrid, int EndGrid);
  static bool PrepareGMF2aLevelDevice(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                      SiblingGridList SiblingList[], TopGridData *MetaData,
                                      int level, FLOAT When, bool build_cache_only = false);
  static bool PrepareGMF2bLevelDevice(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                      int level);
  static bool CopyOverlappingMassFieldLevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                  int EndGrid, SiblingGridList SiblingList[],
                                                  TopGridData *MetaData, int level = 0);

  static bool UpdateFromFinerGridsFluxLevelDevice(
      HierarchyEntry *Grids[], const int *local_flux_grids, int nloc_flux, int NumberOfSubgrids[],
      fluxes **SubgridFluxesEstimate[], LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData);
  static bool UpdateFromFinerGridsFluxLevelDeviceAllRanks(int level, HierarchyEntry *Grids[],
                                                          int NumberOfGrids, int NumberOfSubgrids[],
                                                          fluxes **SubgridFluxesEstimate[],
                                                          LevelHierarchyEntry *SUBlingList[],
                                                          TopGridData *MetaData);

  static void ScanNewStarParticleCandidatesDevice(grid *const *grids, int ngrids,
                                                  std::uint8_t *out_status);

  static bool ComovingExpansionTermsLevelDevice(HierarchyEntry *Grids[], int NumberOfGrids);
  static bool AddToBoundaryFluxesLevelDevice(HierarchyEntry *Grids[],
                                             fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                                             int NumberOfSubgrids[]);

  static bool TryConsumeDevicePMFFBitmask(int level, grid *const *grids, int ngrids,
                                          const std::uint32_t *&d_bits_out,
                                          std::int64_t *per_grid_word_off_out);
  static void ReleaseDevicePMFFBitmask() noexcept;

  static bool ExchangeSubgridMarkerFromParentLevel(HierarchyEntry **Grids[],
                                                   const int *NumberOfGrids, const char *UpdateMask,
                                                   int level);
};

}  // namespace enzo::level

#endif  // ENZO_LEVEL_PIPELINE_H_
