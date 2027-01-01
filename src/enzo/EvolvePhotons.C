/***********************************************************************
/
/  EVOLVE PHOTONS FUNCTION
/
/  written by: Tom Abel
/  date:       May 2004
/  modified1:  November 2005 by John Wise (parallelized it)
/
/
/  PURPOSE:
/    This routine is the main photon evolution function.
/    From here we call first the routines that control the emission:
/    grid::Shine
/  while (stil_photons_to_update)
/    transport all photon packages local to a grid
/    communicate all surviving photon packages to their new parent grids.
/  endwhile
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <memory>
#include <vector>
#include "preincludes.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "macros_and_parameters.h"
#include "EnzoDebugFlag.h"
#include "EnzoOpenMP.h"
#include "EnzoDevicePool.h"
#include "EnzoLevelPipeline.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "PhotonPackage.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "GroupPhotonList.h"
#include "CommunicationUtilities.h"
#include "cooling/RateCoolTypes.h"
#include "mpi/EnzoMpiCollectives.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "rt/DistributedSourceLET.h"
#include "rt/EnzoLWPhysics.h"
#include "rt/EnzoRTCostModel.h"
#include "rt/RTLoadBalanceOverlay.h"
#include "lb/EnzoLB5Diag.h"
#include "lb/EnzoLBTimer.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"
#include "rt/SuperSourceBuilder.h"
#include "star/IndividualStarParams.h"

/* function prototypes */
void my_exit(int status);
void CommunicationZeroNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
void *CommunicationBeginSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
int CommunicationFinishSyncNumberOfPhotons(void *handle, LevelHierarchyEntry *LevelArray[]);
int RadiationFieldCalculateRates(FLOAT Time);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
int CreateSourceClusteringTree(int nShine, SuperSourceData *SourceList,
                               LevelHierarchyEntry *LevelArray[]);
int CommunicationSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
int RadiativeTransferComputeTimestep(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                     Real dtLevelAbove, int level);
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);
int EnsureSubgridMarkerValid(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[]);
void PrintMemoryUsage(const char *str);
void fpcol(double *x, int n, int m, FILE *log_fptr);
double ReturnWallTime();
void EnzoSetGrackleRTIntermediateStep(int step);
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep,
                                       Real dt_factor = Real(1.0),
                                       Real time_offset_frac = Real(0.5));
extern bool MorayCanComputeTempOnDevice() noexcept;

#define REPORT_PERF

#ifdef REPORT_PERF
#define START_PERF() tt0 = ReturnWallTime();
#else
#define START_PERF() ;
#endif
#ifdef REPORT_PERF
#define END_PERF(A)       \
  tt1 = ReturnWallTime(); \
  PerfCounter[A] += tt1 - tt0;
#else
#define END_PERF(A) ;
#endif

namespace {

// Persistent per-level HierarchyEntry* pointer cache keyed by per-level topology epoch,
// RankParticleStore per-level layout epoch, head identity, and local witness grid.
// Eliminates 37k-node linked-list traversal and heap alloc/free on unchanged coarse levels
// across consecutive RT substeps while remaining exact under any hierarchy mutation.
struct CachedRTLevelGrids {
  std::vector<HierarchyEntry *> entries;
  std::uint64_t topo_ep = 0u;
  std::uint64_t lvl_store_ep = 0u;
  std::uint64_t epoch_gen = 0u;
  LevelHierarchyEntry *head = nullptr;
  grid *head_grid = nullptr;
  std::uint64_t head_inst = 0u;
  grid *witness_grid = nullptr;
  std::uint64_t witness_inst = 0u;
  bool has_no_local_grids = false;
  bool valid = false;
};

// Refreshes persistent per-level HierarchyEntry* arrays for EvolvePhotons and returns
// the lowest AMR level whose grid list changed since the previous call.
int refresh_cached_rt_level_grids(LevelHierarchyEntry *LevelArray[],
                                  HierarchyEntry **Grids[MAX_DEPTH_OF_HIERARCHY],
                                  int nGrids[MAX_DEPTH_OF_HIERARCHY]) {
  static CachedRTLevelGrids s_rt_lvl_cache[MAX_DEPTH_OF_HIERARCHY];
  const auto &pstore_rt = enzo::particles::RankParticleStore::instance();
  const bool pstore_rt_init = pstore_rt.is_initialized();
  int first_changed_lvl = MAX_DEPTH_OF_HIERARCHY;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    CachedRTLevelGrids &lc = s_rt_lvl_cache[lvl];
    LevelHierarchyEntry *head = LevelArray[lvl];
    if (head == NULL) {
      if (lc.valid || !lc.entries.empty()) {
        lc.entries.clear();
        lc.valid = false;
        lc.epoch_gen = 0u;
        lc.head = nullptr;
        lc.head_grid = nullptr;
        lc.head_inst = 0u;
        lc.witness_grid = nullptr;
        lc.witness_inst = 0u;
        lc.has_no_local_grids = false;
        if (lvl < first_changed_lvl) {
          first_changed_lvl = lvl;
        }
      }
      Grids[lvl] = NULL;
      nGrids[lvl] = 0;
      continue;
    }
    const std::uint64_t topo_ep = enzo::mpi::level_topology_epoch(lvl);
    const std::uint64_t lvl_store_ep =
        pstore_rt_init ? (pstore_rt.level_layout_epoch(lvl) + 1u) : 0u;
    const std::uint64_t epoch_gen = enzo::device_pool::level_epoch_cache_generation(lvl);
    const std::uint64_t head_inst =
        (head->GridData != nullptr) ? head->GridData->GetGridInstanceID() : 0u;
    // Validate all non-dereferencing epochs (including per-level destruction generation)
    // and head identity BEFORE dereferencing cached lc.witness_grid to prevent UAF after
    // RebuildHierarchy destroys grids on level lvl.
    const bool meta_ok =
        (lvl_store_ep > 0u && lc.valid && lc.epoch_gen == epoch_gen && lc.topo_ep == topo_ep &&
         lc.lvl_store_ep == lvl_store_ep && lc.head == head && lc.head_grid == head->GridData &&
         lc.head_inst == head_inst);
    bool witness_ok = false;
    if (meta_ok) {
      if (lc.witness_grid != nullptr) {
        witness_ok = (lc.witness_grid->GetParticleStoreLocalGridIdx() >= 0 &&
                      lc.witness_grid->GetGridInstanceID() == lc.witness_inst);
      } else if (lc.has_no_local_grids && s_rt_lvl_cache[0].witness_grid != nullptr &&
                 s_rt_lvl_cache[0].epoch_gen ==
                     enzo::device_pool::level_epoch_cache_generation(0)) {
        witness_ok =
            (!pstore_rt.local_grids().empty() &&
             s_rt_lvl_cache[0].witness_grid->GetParticleStoreLocalGridIdx() >= 0 &&
             s_rt_lvl_cache[0].witness_grid->GetGridInstanceID() == s_rt_lvl_cache[0].witness_inst);
      }
    }
    if (witness_ok) {
      nGrids[lvl] = static_cast<int>(lc.entries.size());
      Grids[lvl] = (nGrids[lvl] > 0) ? lc.entries.data() : NULL;
      continue;
    }
    if (lvl < first_changed_lvl) {
      first_changed_lvl = lvl;
    }
    lc.entries.clear();
    grid *w_grid = nullptr;
    std::uint64_t w_inst = 0u;
    bool any_local = false;
    for (LevelHierarchyEntry *tmp = head; tmp != NULL; tmp = tmp->NextGridThisLevel) {
      lc.entries.push_back(tmp->GridHierarchyEntry);
      if (tmp->GridData != nullptr) {
        if (tmp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          any_local = true;
        }
        if (w_grid == nullptr && tmp->GridData->GetParticleStoreLocalGridIdx() >= 0) {
          w_grid = tmp->GridData;
          w_inst = tmp->GridData->GetGridInstanceID();
        }
      }
    }
    lc.topo_ep = topo_ep;
    lc.epoch_gen = epoch_gen;
    lc.head = head;
    lc.head_grid = head->GridData;
    lc.head_inst = head_inst;
    lc.witness_grid = w_grid;
    lc.witness_inst = w_inst;
    lc.has_no_local_grids = (!any_local && lvl > 0 && s_rt_lvl_cache[0].witness_grid != nullptr);
    lc.valid = (w_grid != nullptr) || lc.has_no_local_grids;
    lc.lvl_store_ep = lc.valid ? lvl_store_ep : 0u;
    nGrids[lvl] = static_cast<int>(lc.entries.size());
    Grids[lvl] = (nGrids[lvl] > 0) ? lc.entries.data() : NULL;
  }
  return first_changed_lvl;
}

}  // namespace

// Main radiative-transfer and coupled photo-chemistry driver for Enzo's adaptive
// ray-tracing pipeline. Called at the finest active AMR level after hydro (or from
// RadiativeTransferPrepare), it advances PhotonTime up to GridTime in dtPhoton substeps
// until the RT clock catches up to the hydro clock.
//
// Governing physics and discretization:
//   - Adaptive or fixed dtPhoton subcycling with optional background updates evaluated at
//     the substep midpoint PhotonTime + 0.5 * dtPhoton.
//   - Sub-cell coalesced HEALPix ray emission with optional binary/Morton source clustering,
//     transported across AMR levels by the SoA Amanatides-Woo 3D DDA engine.
//   - Optically thin 1/r^2 H2 Lyman-Werner (and optional FUV/IR) fields plus coupled
//     photo-ionization and photo-heating chemistry (Grackle or Enzo native solver).
//
// Algorithm steps:
//   Step 1: Check RT entry guards, lazily rebuild SubgridMarker, update background rates,
//           and map each radiation source to its finest rank-local host grid via AABB index.
//   Step 2: Run the PhotonTime < GridTime substep loop, recomputing dtPhoton, pruning
//           expired sources, and handling the zero-source cleanup/background branch.
//   Step 3: Collect rank-local emitters, establish or refresh the Two-Tier ATPHR load-
//           balancing overlay, and initialize RT and optional temperature work fields.
//   Step 4: Broadcast Tier-2 read-only absorbers, build/reuse the Morton/LBVH super-source
//           table, emit HEALPix rays, and march them via grid::EvolvePhotonsSoADDA.
//   Step 5: Retire finished packages, advance PhotonTime, and overlap non-blocking photon
//           count and MaximumkphIfront reductions with rate finalization, optically thin
//           LW/FUV/IR evaluation, coupled chemistry, and temperature-field cleanup.
//   Step 6: Complete overlapped reductions, update the RLS/Kalman cost predictor (with
//           optional breakout re-tiering), tear down the overlay, prune expired sources,
//           and free temporary grid lists.
//
// MPI / OpenMP / GPU invariants:
//   - Collectives cover source-count/bin-count allreduces and symmetric DistributedSourceLET
//     construction (empty ranks still participate).
//   - Host OpenMP grid loops guard exceptions via ParallelExceptionGuard; heavy vs. light
//     coupled-chemistry grids adjust nested thread budgets via ScopedNestedGuard.
//   - Device-offload paths invoke batched grid entry points when DeviceOffloadActive() holds.
//   - Tier-1 thin-proxy primary ownership stays active through FinalizeRadiationFields,
//     AddH2Dissociation, and coupled chemistry before the one-shot overlay teardown.
int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime) {
  struct ThinGridList {
    grid *ThisGrid;
    ThinGridList *NextGrid;
  };

  bool FirstTime = true;
  bool lw_retained_this_call = false;
  bool lw_populated_this_call = false;
  int prev_lw_num_sources = -1;
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_ot_fuv_rt = (RadiativeTransfer != FALSE) && enzo::rt::IsOpticallyThinFUVActive();
  const bool want_ot_ir_rt =
      (RadiativeTransfer != FALSE) && enzo::rt::IsOpticallyThinIRActive() && (MultiSpecies > 1);
  const bool can_retain_lw =
      enzo::rt::can_retain_optically_thin_lw(
          RadiativeTransferOpticallyThinH2, ProblemType, EnabledActiveParticlesCount,
          enzo::rt::NeedsH2IIRadiationField(), enzo::rt::NeedsHMRadiationField()) &&
      !want_ot_fuv_rt && !want_ot_ir_rt;

#ifdef REPORT_PERF
  double ep0, tt0, tt1, PerfCounter[14];
  ep0 = ReturnWallTime();
  for (int i = 0; i < 14; i++)
    PerfCounter[i] = 0;
#endif

  if (!RadiativeTransfer)
    return SUCCESS;

  /* Only call on the finest level */

  if (LevelArray[level + 1] != NULL && LoopTime)
    return SUCCESS;

  if (dtPhoton < 0)
    return SUCCESS;

  if (GridTime <= PhotonTime)
    return SUCCESS;

  enzo::rt::reset_evolve_photons_lw_step_state();
  LCAPERF_START("EvolvePhotons");
  TIMER_START("EvolvePhotons");
  enzo_omp::ScopedProfile prof_rt_total(enzo_omp::PROF_RT_TOTAL, level);

  // Step 1: Lazily materialize SubgridMarker only when EvolvePhotons executes (coalescing
  // dozens of intermediate RebuildHierarchy invalidations into one pass), then update
  // background rates at the substep midpoint.
  {
    enzo_omp::ScopedProfile prof_rt_sgm(enzo_omp::PROF_RT_SGM, level);
    if (EnsureSubgridMarkerValid(*MetaData, LevelArray) == FAIL) {
      ENZO_FAIL("Error in EnsureSubgridMarkerValid.\n");
    }
  }

  /* Declarations */

  /* For early termination with a background, calculate background
     intensities */

  RadiationFieldCalculateRates(PhotonTime + 0.5 * dtPhoton);

  int i, lvl;
  RadiationSourceEntry *RS;

  /* Find the finest grid that hosts each radiation source, and store
     them in a GridList */

  ThinGridList *RS_GridList, *NewNode, *TempGridList, *TailNode, *LastNode, *Destroyer;
  HierarchyEntry **Grids[MAX_DEPTH_OF_HIERARCHY];
  int nGrids[MAX_DEPTH_OF_HIERARCHY];

  static int s_rt_prev_flat_base[MAX_DEPTH_OF_HIERARCHY] = {};
  static bool s_rt_flat_ids_valid = false;
  static int s_rt_all_prefix[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  static int s_rt_nottop_prefix[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  static bool s_rt_local_lists_cached = false;
  static bool s_rt_prev_overlay_active = false;

  const int first_changed_lvl = refresh_cached_rt_level_grids(LevelArray, Grids, nGrids);

  // Lazily build epoch-cached HierarchyAABBIndex only if any radiation source actually needs
  // a finer or missing host lookup (avoids scanning levels when all RS hosts are already valid
  // at max_pop_lvl).
  int max_pop_lvl = -1;
  for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; --lvl) {
    if (nGrids[lvl] > 0) {
      max_pop_lvl = lvl;
      break;
    }
  }
  auto &aabb_idx = enzo::particles::HierarchyAABBIndex::instance();
  bool aabb_idx_ready = false;
  std::vector<int> aabb_hits;
  aabb_hits.reserve(16);

  auto find_finest_local_host = [&](const FLOAT pos[MAX_DIMENSION], int min_lvl, int &out_lvl,
                                    int &out_gid) -> bool {
    if (min_lvl > max_pop_lvl) {
      return false;
    }
    if (!aabb_idx_ready) {
      aabb_idx.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
      aabb_idx_ready = true;
    }
    for (int l = max_pop_lvl; l >= min_lvl; --l) {
      if (nGrids[l] <= 0) {
        continue;
      }
      aabb_idx.query_overlapping_grids(l, pos, static_cast<Coord>(0),
                                       /*include_ghost_reach=*/false, aabb_hits);
      if (aabb_hits.empty()) {
        continue;
      }
      const auto &leaves = aabb_idx.level_leaves(l);
      int best_gid = INT_UNDEFINED;
      for (int li : aabb_hits) {
        const auto &lf = leaves[static_cast<std::size_t>(li)];
        if (lf.owner_proc == MyProcessorNumber && lf.level_order_idx >= 0 &&
            lf.level_order_idx < nGrids[l] && lf.grid_ptr != NULL &&
            lf.grid_ptr->PointInGrid(const_cast<FLOAT *>(pos))) {
          if (best_gid == INT_UNDEFINED || lf.level_order_idx < best_gid) {
            best_gid = lf.level_order_idx;
          }
        }
      }
      if (best_gid != INT_UNDEFINED) {
        out_lvl = l;
        out_gid = best_gid;
        return true;
      }
    }
    return false;
  };

  RS_GridList = new ThinGridList;
  RS_GridList->NextGrid = NULL;
  TailNode = RS_GridList;
  for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
    // Resolve finest rank-local covering grid in Grids[lvl][0..nGrids[lvl]-1].
    // Verify any pre-populated (GridLevel, GridID) is in-bounds and covers RS->Position.
    bool valid_host = false;
    if (RS->GridLevel >= 0 && RS->GridLevel < MAX_DEPTH_OF_HIERARCHY && RS->GridID >= 0 &&
        RS->GridID < nGrids[RS->GridLevel]) {
      grid *cand = Grids[RS->GridLevel][RS->GridID]->GridData;
      if (cand != NULL && cand->ReturnProcessorNumber() == MyProcessorNumber &&
          cand->PointInGrid(RS->Position)) {
        valid_host = true;
        int finer_lvl = INT_UNDEFINED;
        int finer_gid = INT_UNDEFINED;
        if (find_finest_local_host(RS->Position, RS->GridLevel + 1, finer_lvl, finer_gid)) {
          RS->GridLevel = finer_lvl;
          RS->GridID = finer_gid;
        }
      }
    }
    if (!valid_host) {
      RS->GridID = INT_UNDEFINED;
      RS->GridLevel = INT_UNDEFINED;
      if (!(RS->CreationTime > static_cast<Real>(PhotonTime) && ProblemType == 50)) {
        int found_lvl = INT_UNDEFINED;
        int found_gid = INT_UNDEFINED;
        if (find_finest_local_host(RS->Position, 0, found_lvl, found_gid)) {
          RS->GridLevel = found_lvl;
          RS->GridID = found_gid;
        }
      }
    }

    NewNode = new ThinGridList;
    if (RS->GridLevel != INT_UNDEFINED && RS->GridID >= 0 && RS->GridID < nGrids[RS->GridLevel])
      NewNode->ThisGrid = Grids[RS->GridLevel][RS->GridID]->GridData;
    else
      NewNode->ThisGrid = NULL;
    NewNode->NextGrid = NULL;
    TailNode->NextGrid = NewNode;
    TailNode = NewNode;

  }  // ENDFOR RS

  /* Clear ray tracing timers and assign stable global FlatIDs across Grids[lvl][gi] */
  int level_flat_base[MAX_DEPTH_OF_HIERARCHY] = {};
  int total_flat_grids = 0;
  for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    level_flat_base[lvl] = total_flat_grids;
    total_flat_grids += nGrids[lvl];
  }
  // Only reset ObservedCost[2] when legacy Hilbert cost load balancing (LoadBalancing != 5)
  // consumes ObservedCost[2]; LB=5 uses Kalman timers and ATPHR uses RTRaySegmentsLastStep,
  // avoiding a 37k-grid walk on every RT substep when coarse levels are unchanged.
  const bool reset_rt_cost = (RadiativeTransferLoadBalance != FALSE && LoadBalancing != 5);
  const int flat_id_start_lvl = (reset_rt_cost || !s_rt_flat_ids_valid) ? 0 : first_changed_lvl;
  for (lvl = flat_id_start_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    const int n_l = nGrids[lvl];
    const int base_l = level_flat_base[lvl];
    if (!reset_rt_cost && s_rt_flat_ids_valid && lvl < first_changed_lvl &&
        base_l == s_rt_prev_flat_base[lvl]) {
      continue;
    }
#ifdef _OPENMP
#pragma omp parallel for if (n_l >= 256) schedule(static)
#endif
    for (int gi = 0; gi < n_l; gi++) {
      grid *g = Grids[lvl][gi]->GridData;
      g->SetRTGridFlatID(base_l + gi);
      if (reset_rt_cost) {
        g->ResetCost(2);
      }
    }
  }
  for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    s_rt_prev_flat_base[lvl] = level_flat_base[lvl];
  }
  s_rt_flat_ids_valid = true;

  // RAII fallback guaranteeing the ATPHR load-balance overlay tears down on exception exit.
  struct RTOverlayScopeGuard {
    ~RTOverlayScopeGuard() noexcept {
      enzo::rt::RTLoadBalanceOverlay::instance().TeardownIfActive();
    }
  } rt_overlay_guard;

  auto &rt_overlay = enzo::rt::RTLoadBalanceOverlay::instance();
  auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
  bool overlay_initialized = false;
  bool force_ss_rebuild_next_substep = false;
  bool allow_breakout_retier = true;
  std::vector<enzo::rt::RawEmitterInput> local_raw_sources;
  std::vector<enzo::rt::CoalescedEmitter> local_emitters;
  std::vector<std::uint8_t> grid_replicated_mask;

  // Pack rank-local active emitters for the current substep and flag wide-SED sources
  // (EnergyBins > kMaxInlineEmitterBins) that bypass the fixed-bin ATPHR overlay path.
  auto collect_local_raw_sources = [&](bool &out_has_many_bins) {
    local_raw_sources.clear();
    out_has_many_bins = false;
    RadiationSourceEntry *cur_rs = GlobalRadiationSources->NextSource;
    ThinGridList *cur_gl = RS_GridList->NextGrid;
    while (cur_rs != NULL && cur_gl != NULL) {
      grid *host_g = cur_gl->ThisGrid;
      if (host_g != NULL &&
          !(ProblemType != 50 && cur_rs->CreationTime > static_cast<Real>(PhotonTime))) {
        if (cur_rs->EnergyBins > enzo::rt::kMaxInlineEmitterBins) {
          out_has_many_bins = true;
        }
        local_raw_sources.push_back(enzo::rt::BuildRawEmitterFromRadiationSource(
            cur_rs, host_g, PhotonTime, dtPhoton, MyProcessorNumber));
      }
      cur_rs = cur_rs->NextSource;
      cur_gl = cur_gl->NextGrid;
    }
  };

  /**********************************************************************
                       MAIN RADIATION TRANSPORT LOOP
   **********************************************************************/

  int NumberOfSources = 0;
  bool DeleteSources = FALSE;

  /* Hoist flat local grid lists across RT substeps within this EvolvePhotons call and
     rebuild only when the ATPHR overlay mutates grid ownership. Skip LPT sorting when
     GPU offload handles RT batches (tiled GPU kernels are order-independent). Use static
     storage (not thread_local) because OpenMP worker threads read AllLocalGrids inside
     parallel loops below. */
  static std::vector<grid *> AllLocalGrids;
  static std::vector<grid *> AllLocalGridsNotTop;
  bool local_lists_dirty = true;
  auto rebuild_local_grid_lists = [&]() {
    if (!local_lists_dirty) {
      return;
    }
    // On GPU offload, tiled RT batches are order-independent: populate coarse-to-fine
    // (L0 -> Lmax) so fine-level RebuildHierarchy mutations only perturb the tiny tail of
    // AllLocalGridsNotTop, keeping >97% of LWGpuGridGeomCache prefix-resident in VRAM.
    const bool gpu_order = enzo::level::LevelPipeline::DeviceOffloadActive();
    const bool ov_active_now = rt_overlay.is_active();
    const bool can_incremental =
        (gpu_order && !ov_active_now && !s_rt_prev_overlay_active && s_rt_local_lists_cached &&
         first_changed_lvl > 0 && first_changed_lvl <= MAX_DEPTH_OF_HIERARCHY);
    if (can_incremental) {
      const int start_l = first_changed_lvl;
      if (start_l < MAX_DEPTH_OF_HIERARCHY) {
        AllLocalGrids.resize(static_cast<std::size_t>(s_rt_all_prefix[start_l]));
        AllLocalGridsNotTop.resize(static_cast<std::size_t>(s_rt_nottop_prefix[start_l]));
        for (int l = start_l; l < MAX_DEPTH_OF_HIERARCHY; l++) {
          const bool keep_lw = enzo::rt::is_evolve_photons_lw_level(l);
          for (int gi = 0; gi < nGrids[l]; gi++) {
            grid *g = Grids[l][gi]->GridData;
            if (g->ReturnProcessorNumber() == MyProcessorNumber) {
              AllLocalGrids.push_back(g);
              if (keep_lw)
                AllLocalGridsNotTop.push_back(g);
            }
          }
          s_rt_all_prefix[l + 1] = static_cast<int>(AllLocalGrids.size());
          s_rt_nottop_prefix[l + 1] = static_cast<int>(AllLocalGridsNotTop.size());
        }
      }
      local_lists_dirty = false;
      return;
    }
    AllLocalGrids.clear();
    AllLocalGridsNotTop.clear();
    int tot_n = 0;
    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      tot_n += nGrids[lvl];
    AllLocalGrids.reserve(static_cast<std::size_t>(tot_n));
    AllLocalGridsNotTop.reserve(static_cast<std::size_t>(tot_n));
    s_rt_all_prefix[0] = 0;
    s_rt_nottop_prefix[0] = 0;
    for (int step_l = 0; step_l < MAX_DEPTH_OF_HIERARCHY; step_l++) {
      lvl = gpu_order ? step_l : (MAX_DEPTH_OF_HIERARCHY - 1 - step_l);
      const bool keep_lw = enzo::rt::is_evolve_photons_lw_level(lvl);
      for (i = 0; i < nGrids[lvl]; i++) {
        grid *g = Grids[lvl][i]->GridData;
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          AllLocalGrids.push_back(g);
          if (keep_lw)
            AllLocalGridsNotTop.push_back(g);
        }
      }
      if (gpu_order) {
        s_rt_all_prefix[step_l + 1] = static_cast<int>(AllLocalGrids.size());
        s_rt_nottop_prefix[step_l + 1] = static_cast<int>(AllLocalGridsNotTop.size());
      }
    }
    if (!gpu_order) {
      auto cmp_desc = [](grid *a, grid *b) { return a->GetActiveSize() > b->GetActiveSize(); };
      std::sort(AllLocalGrids.begin(), AllLocalGrids.end(), cmp_desc);
      std::sort(AllLocalGridsNotTop.begin(), AllLocalGridsNotTop.end(), cmp_desc);
    }
    s_rt_prev_overlay_active = ov_active_now;
    s_rt_local_lists_cached = (gpu_order && !ov_active_now);
    local_lists_dirty = false;
  };

  // Step 2: Advance the RT clock in dtPhoton substeps until it reaches GridTime.
  while (GridTime > PhotonTime) {
    /* Recalculate timestep if this isn't the first loop.  We already
       did this in RadiativeTransferPrepare */

    FLOAT dtLevelAbove = FLOAT(0.0);
    if (!FirstTime) {
      dtLevelAbove = LevelArray[level]->GridData->ReturnTimeStep();
      RadiativeTransferComputeTimestep(LevelArray, MetaData, dtLevelAbove, level);
    }

    if (debug && LoopTime == TRUE)
      enzo::print("EvolvePhotons[{}]: dt = {:g}, Time = {:f}, ", level, dtPhoton, PhotonTime);

    if (!(dtPhoton > 0.0) && LoopTime == TRUE) {
      const char *cause =
          (dtPhoton != dtPhoton)
              ? "NaN dtPhoton (check grid cell dt, units, or HII/tau timestep kernel)"
          : (dtPhoton < 0.0)
              ? "negative dtPhoton (check HydroTime < PhotonTime or negative grid dt)"
          : (RadiativeTransferAdaptiveTimestep == FALSE)
              ? "dtPhoton is 0 with RadiativeTransferAdaptiveTimestep=0 (restart "
                "parameter dtPhoton may be 0 or ComputePhotonTimestep returned 0)"
              : "dtPhoton is 0 from adaptive RT timestep kernel (check HII/tau "
                "timescale, empty radiation grid, or HydroTime == PhotonTime)";
      ENZO_VFAIL(
          "EvolvePhotons[{}]: non-positive RT timestep dtPhoton={:g} at PhotonTime={} "
          "(GridTime={}, dtLevelAbove={:g}, AdaptiveTimestep={}, HIIRestricted={}, "
          "dtPhoton_eq_undef={}). Likely cause: {}",
          level, dtPhoton, enzo::full_prec(PhotonTime), enzo::full_prec(GridTime), dtLevelAbove,
          RadiativeTransferAdaptiveTimestep, RadiativeTransferHIIRestrictedTimestep,
          (dtPhoton == FLOAT_UNDEFINED) ? 1 : 0, cause);
    }

    /* delete source if we are passed (or before) their lifetime (only
       if not restarting).  We must remove the host grid from the grid
       list as well. */

    RS = GlobalRadiationSources->NextSource;
    LastNode = RS_GridList;
    TempGridList = RS_GridList->NextGrid;
    NumberOfSources = 0;
    DeleteSources = (FirstTime || !(RadiativeTransferAdaptiveTimestep == FALSE &&
                                    RadiativeTransferSourceClustering == TRUE));

    bool sources_changed_this_step = false;
    while (RS != NULL) {
      if (((RS->CreationTime + RS->LifeTime) < PhotonTime) && LoopTime == TRUE && DeleteSources) {
        if (debug) {
          enzo::print(stdout, "\nEvolvePhotons: Deleted Source on lifetime limit \n");
          enzo::print(stdout, "EvolvePhotons:  {:g} {:g} {} \n", RS->CreationTime, RS->LifeTime,
                      enzo::full_prec(PhotonTime));
        }
        RS = DeleteRadiationSource(RS);
        sources_changed_this_step = true;

        // Remove the grid from the list
        LastNode->NextGrid = TempGridList->NextGrid;
        Destroyer = TempGridList;
        TempGridList = TempGridList->NextGrid;
        delete Destroyer;

      } else {
        if (RS->CreationTime < PhotonTime)
          NumberOfSources++;  // count local sources (or static ProblemType 50 sources)
        RS = RS->NextSource;
        LastNode = TempGridList;
        TempGridList = TempGridList->NextGrid;
      }
    }

#ifdef USE_MPI
    if (ProblemType != 50 && NumberOfProcessors > 1) {
      int loc_src_info[2] = {NumberOfSources, sources_changed_this_step ? 1 : 0};
      int glb_src_info[2] = {0, 0};
      MPI_Allreduce(loc_src_info, glb_src_info, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      NumberOfSources = glb_src_info[0];
      sources_changed_this_step = (glb_src_info[1] > 0);
    }
#endif

    if (prev_lw_num_sources != NumberOfSources || sources_changed_this_step) {
      lw_retained_this_call = false;
    }
    prev_lw_num_sources = NumberOfSources;

    if (debug)
      enzo::print(stdout, "{} SRC(s)\n", NumberOfSources);

    if (NumberOfSources == 0) {
      rebuild_local_grid_lists();
      const int n_all_bg = static_cast<int>(AllLocalGrids.size());
      const int n_nottop_bg = static_cast<int>(AllLocalGridsNotTop.size());

      // Clear any dirty RT / LW / ray-FUV fields left over from a previous step where sources
      // were alive so stale photo-rates or PE heating never persist after the last source dies.
      if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
        if (grid::InitializeRadiativeTransferFieldsBatch(AllLocalGrids.data(), n_all_bg,
                                                         /*skip_kdiss_h2i=*/false) == FAIL) {
          ENZO_FAIL("Error in InitializeRadiativeTransferFieldsBatch (0 sources).\n");
        }
      } else {
        for (int gi = 0; gi < n_all_bg; gi++) {
          if (AllLocalGrids[gi]->InitializeRadiativeTransferFields(/*skip_kdiss_h2i=*/false) ==
              FAIL) {
            ENZO_FAIL("Error in InitializeRadiativeTransferFields (0 sources).\n");
          }
        }
      }

      if (want_ot_fuv_rt || want_ot_ir_rt) {
        // Collective LET build across all MPI ranks + batch evaluation writes either the
        // HM2012 FUV background floor (when want_ot_fuv_rt && use_fuv_background != 0) or
        // exact zeros for optically-thin FUV / IR rate fields.
        enzo::rt::DistributedSourceLET::instance().ensure_built(
            n_nottop_bg > 0 ? AllLocalGridsNotTop.data() : nullptr, n_nottop_bg, PhotonTime);
        if (n_nottop_bg > 0) {
          grid::EvaluateOpticallyThinRadiationBatch(AllLocalGridsNotTop.data(), n_nottop_bg,
                                                    PhotonTime, 0);
        }
      } else if (indiv_p.fuv_heating != 0) {
        if (indiv_p.use_fuv_background != 0) {
          if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
            grid::FinalizeRadiationFieldsBatch(AllLocalGridsNotTop.data(), n_nottop_bg);
          } else {
            for (int gi = 0; gi < n_nottop_bg; gi++) {
              AllLocalGridsNotTop[gi]->FinalizeRadiationFields();
            }
          }
        } else {
          // Ray-traced FUV mode with no background: explicitly zero FUVRate & PeHeatingRate even
          // if RTFieldsDirty was not set on a grid.
          for (int gi = 0; gi < n_nottop_bg; gi++) {
            grid *g = AllLocalGridsNotTop[gi];
            const int f_fuv = g->FindBaryonFieldIndex(FUVRate);
            const int f_pe = g->FindBaryonFieldIndex(PeHeatingRate);
            if (f_fuv >= 0 || f_pe >= 0) {
              g->MarkRTFieldsDirty();
              if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
                grid::InitializeRadiativeTransferFieldsBatch(&g, 1, /*skip_kdiss_h2i=*/true);
              } else {
                g->InitializeRadiativeTransferFields(/*skip_kdiss_h2i=*/true);
              }
            }
          }
        }
      }

      PhotonTime += dtPhoton;
      if (!LoopTime)
        break;
      FirstTime = false;
      continue;
    }

    // Step 3: Collect rank-local raw emitters (with instantaneous source ramping), set up
    // or refresh the hoisted Two-Tier ATPHR overlay (keeping parked home BaryonSlabs intact
    // and preserving persistent MPI neighborhood plans), and initialize RT/temperature
    // fields while retaining optically thin 1/r^2 LW across unchanged substeps 2+.
    bool local_many_bins = false;
    collect_local_raw_sources(local_many_bins);
    int global_many_bins = local_many_bins ? 1 : 0;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &global_many_bins, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    if (overlay_initialized && global_many_bins != 0 && rt_overlay.is_active()) {
      enzo_omp::ScopedProfile prof_rt_tear(enzo_omp::PROF_RT_OV_TEAR, level);
      if (rt_overlay.Teardown(Grids, nGrids) == FAIL) {
        ENZO_FAIL("Error in RTLoadBalanceOverlay::Teardown (many_bins).\n");
      }
      overlay_initialized = false;
      local_lists_dirty = true;
    }
    if (!overlay_initialized) {
      enzo_omp::ScopedProfile prof_rt_ov(enzo_omp::PROF_RT_OV_SETUP, level);
      if (RadiativeTransferLoadBalance > 0 && global_many_bins == 0) {
        {
          enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_SETUP, level);
          if (rt_overlay.SetupForEvolvePhotons(Grids, nGrids, MetaData, local_raw_sources, GridTime,
                                               LoopTime, local_emitters) == FAIL) {
            ENZO_FAIL("Error in RTLoadBalanceOverlay::SetupForEvolvePhotons.\n");
          }
        }
        if (rt_overlay.has_tier1_moves()) {
          lw_retained_this_call = false;
          local_lists_dirty = true;
        }
      } else {
        enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_REFRESH, level);
        if (rt_overlay.RefreshSubstepEmitters(Grids, nGrids, local_raw_sources, true,
                                              local_emitters) == FAIL) {
          ENZO_FAIL("Error in RTLoadBalanceOverlay::RefreshSubstepEmitters.\n");
        }
      }
      overlay_initialized = true;
    } else {
      enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_REFRESH, level);
      if (rt_overlay.RefreshSubstepEmitters(Grids, nGrids, local_raw_sources,
                                            sources_changed_this_step, local_emitters) == FAIL) {
        ENZO_FAIL("Error in RTLoadBalanceOverlay::RefreshSubstepEmitters.\n");
      }
    }

    rebuild_local_grid_lists();

    /* Initialize radiation fields */

    /* Retain optically thin 1/r^2 LW field across RT substeps 2+ within a
       single EvolvePhotons call whenever sources, AMR grids, and LW ownership
       are unchanged. Reset if any grid's kdissH2I was dirtied by ray tracing. */
    if (lw_retained_this_call) {
      for (grid *g_chk : AllLocalGridsNotTop) {
        if (g_chk->ReturnKdissH2IDirty() == TRUE) {
          lw_retained_this_call = false;
          break;
        }
      }
    }
    const bool retain_lw_step = can_retain_lw && lw_retained_this_call;

    START_PERF();
    int rt_status = SUCCESS;
    const int n_all_loc = static_cast<int>(AllLocalGrids.size());
    {
      enzo_omp::ScopedProfile prof_rt_init(enzo_omp::PROF_RT_INIT, level);
      if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
        rt_status = grid::InitializeRadiativeTransferFieldsBatch(AllLocalGrids.data(), n_all_loc,
                                                                 retain_lw_step);
      } else {
        enzo_omp::ParallelExceptionGuard rt_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
        for (int gi = 0; gi < n_all_loc; gi++) {
          if (rt_exc.run([&]() {
                return AllLocalGrids[gi]->InitializeRadiativeTransferFields(retain_lw_step);
              }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
        }
        if (rt_exc.check_or_rethrow() == FAIL) {
          rt_status = FAIL;
        }
      }
    }
    if (rt_status == FAIL) {
      ENZO_FAIL("Error in InitializeRadiativeTransferFields.\n");
    }
    END_PERF(0);

    /* create temporary temperature fields in parallel over AllLocalGrids */

    const bool dev_moray_temp = MorayCanComputeTempOnDevice();
    {
      enzo_omp::ScopedProfile prof_rt_temp(enzo_omp::PROF_RT_TEMP, level);
      if (RadiationXRayComptonHeating && !dev_moray_temp) {
        rt_status = SUCCESS;
        enzo_omp::ParallelExceptionGuard comp_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
        for (int gi = 0; gi < n_all_loc; gi++) {
          if (comp_exc.run([&]() {
                return AllLocalGrids[gi]->InitializeTemperatureFieldForComptonHeating();
              }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
        }
        if (comp_exc.check_or_rethrow() == FAIL || rt_status == FAIL) {
          ENZO_FAIL("Error in InitializeTemperatureFieldForComptonHeating.\n");
        }
      }
      /* Initialize Temperature Field for H2 shielding approximation */
      if ((RadiativeTransferH2ShieldType == 1 || ProblemType == 50) && !dev_moray_temp) {
        rt_status = SUCCESS;
        enzo_omp::ParallelExceptionGuard h2s_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
        for (int gi = 0; gi < n_all_loc; gi++) {
          if (h2s_exc.run([&]() {
                return AllLocalGrids[gi]->InitializeTemperatureFieldForH2Shield();
              }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
        }
        if (h2s_exc.check_or_rethrow() == FAIL || rt_status == FAIL) {
          ENZO_FAIL("Error in InitializeTemperatureFieldForH2Shield.\n");
        }
      }

#if USE_H2II_LOOKUP
      /* Initialize Temperature Field for H2II cross section approximation */
      if (enzo::rt::NeedsH2IIRadiationField()) {
        rt_status = SUCCESS;
        enzo_omp::ParallelExceptionGuard h2ii_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
        for (int gi = 0; gi < n_all_loc; gi++) {
          if (h2ii_exc.run([&]() {
                return AllLocalGrids[gi]->InitializeTemperatureFieldForH2IICrossSection();
              }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
        }
        if (h2ii_exc.check_or_rethrow() == FAIL || rt_status == FAIL) {
          ENZO_FAIL("Error in InitializeTemperatureFieldForH2II.\n");
        }
      }
#endif
    }

    // Step 4: Broadcast thin read-only interior absorbers to any active Tier-2 secondary
    // replicas before building the super-source clustering tree and emitting rays.
    if (rt_overlay.is_active() && rt_overlay.has_tier2_replicas()) {
      enzo_omp::ScopedProfile prof_rt_bcast(enzo_omp::PROF_RT_OV_BCAST, level);
      enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_BCAST, level);
      if (rt_overlay.BroadcastTier2AbsorbersForSubstep(Grids, nGrids) == FAIL) {
        ENZO_FAIL("Error in RTLoadBalanceOverlay::BroadcastTier2AbsorbersForSubstep.\n");
      }
    }

    /* Build (or reuse substep-cached) flat Morton/LBVH SuperSourceTable */
    START_PERF();
    if (RadiativeTransferSourceClustering == TRUE) {
      enzo_omp::ScopedProfile prof_rt_ss(enzo_omp::PROF_RT_SS, level);
      grid_replicated_mask.assign(static_cast<std::size_t>(std::max(1, total_flat_grids)), 0);
      if (rt_overlay.is_active() && rt_overlay.has_tier2_replicas()) {
        for (int fid = 0; fid < total_flat_grids; ++fid) {
          if (rt_overlay.ReplicaCount(fid) > 1) {
            grid_replicated_mask[static_cast<std::size_t>(fid)] = 1;
          }
        }
      }
      const bool force_ss_rebuild =
          sources_changed_this_step || force_ss_rebuild_next_substep ||
          (FirstTime && (ProblemType == 50 || !RadiativeTransferAdaptiveTimestep));
      if (ss_mgr.EnsureBuiltForSubstep(local_emitters, &local_raw_sources,
                                       grid_replicated_mask.data(), total_flat_grids, LevelArray,
                                       force_ss_rebuild) == FAIL) {
        ENZO_FAIL("Error in SuperSourceManager::EnsureBuiltForSubstep.\n");
      }
      force_ss_rebuild_next_substep = false;
    }
    END_PERF(1);

    /* Emit initial HEALPix rays (sub-cell coalesced + parallax-aware 48-cone Tier-2 sharded) */
    START_PERF();
    if (global_many_bins != 0 && !rt_overlay.is_active()) {
      RS = GlobalRadiationSources->NextSource;
      TempGridList = RS_GridList->NextGrid;
      while (RS != NULL) {
        if (TempGridList->ThisGrid != NULL)
          TempGridList->ThisGrid->Shine(RS);
        TempGridList = TempGridList->NextGrid;
        RS = RS->NextSource;
      }
    } else {
      const enzo_rt::SuperSourceTable *ss_ptr =
          (RadiativeTransferSourceClustering == TRUE && ss_mgr.valid()) ? &ss_mgr.current_table()
                                                                        : nullptr;
      enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_EMIT, level);
      if (rt_overlay.EmitSubstepPhotons(Grids, nGrids, local_emitters, ss_ptr) == FAIL) {
        ENZO_FAIL("Error in RTLoadBalanceOverlay::EmitSubstepPhotons.\n");
      }
    }
    END_PERF(2);

    /* Evolve all photons via unified SoA + Amanatides-Woo 3D DDA engine. */

    PrintMemoryUsage("EvolvePhotons -- before loop");

    START_PERF();
    TIMER_START("RayTracing");
    const double t_trans_start = ReturnWallTime();
    {
      enzo_omp::ScopedProfile prof_rt_tr(enzo_omp::PROF_RT_TRANSPORT, level);
      if (grid::EvolvePhotonsSoADDA(Grids, nGrids) == FAIL) {
        ENZO_FAIL("Error in grid::EvolvePhotonsSoADDA.\n");
      }
    }
    const double t_transport_substep = ReturnWallTime() - t_trans_start;
    const double t_walk_compute = grid::GetLastRTWalkComputeSec();
    TIMER_STOP("RayTracing");
    END_PERF(4);

    /* Move all finished photon packages back to their original place,
       PhotonPackages.  For the adaptive timestep, we don't carryover
       any photons to the next timestep. */

    START_PERF();
    static bool s_adaptive_counts_zeroed = false;
    if (RadiativeTransferAdaptiveTimestep) {
      // On GPU adaptive transport without overlay, EvolvePhotonsSoADDA already
      // drained and cleared PhotonPackages and zeroed NumberOfPhotonPackages on every local
      // grid (and FinishedPhotonPackages is skipped in adaptive mode).
      const bool already_cleared_on_gpu = (LoopTime == TRUE && !rt_overlay.is_active() &&
                                           enzo::level::LevelPipeline::DeviceOffloadActive());
      if (!already_cleared_on_gpu) {
        s_adaptive_counts_zeroed = false;
        enzo_omp::ParallelExceptionGuard del_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(static)
#endif
        for (int gi = 0; gi < n_all_loc; gi++) {
          grid *g_del = AllLocalGrids[gi];
          if (g_del->ReturnNumberOfPhotonPackages() != 0 ||
              !g_del->ReturnPhotonPackages().empty() ||
              !g_del->ReturnFinishedPhotonPackages().empty()) {
            del_exc.run([&]() { return g_del->DeletePhotonPackages(); });
            g_del->SetNumberOfPhotonPackages(0);
          }
        }
        if (del_exc.check_or_rethrow() == FAIL) {
          ENZO_FAIL("Error in DeletePhotonPackages.\n");
        }
      }
    } else {
      s_adaptive_counts_zeroed = false;
      enzo_omp::ParallelExceptionGuard move_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++)
        move_exc.run([&]() { return AllLocalGrids[gi]->MoveFinishedPhotonsBack(); });
      if (move_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in MoveFinishedPhotonsBack.\n");
      }
    }
    END_PERF(7);
    PrintMemoryUsage("EvolvePhotons -- deleted photons");

    PhotonTime += dtPhoton;

    /* Sync photon counts after ray tracing (zero MPI when adaptive timestep zeroed all counts;
       on GPU adaptive transport without overlay, once all remote counts have been zeroed once
       no remote grid ever receives a nonzero count, avoiding a 37k-grid linked-list walk). */

    void *photon_sync_handle = nullptr;
    START_PERF();
    if (RadiativeTransferAdaptiveTimestep) {
      if (NumberOfProcessors > 1) {
        const bool skip_full_zero =
            (s_adaptive_counts_zeroed && LoopTime == TRUE && !rt_overlay.is_active() &&
             enzo::level::LevelPipeline::DeviceOffloadActive());
        if (!skip_full_zero) {
          CommunicationZeroNumberOfPhotons(LevelArray);
          if (LoopTime == TRUE && !rt_overlay.is_active() &&
              enzo::level::LevelPipeline::DeviceOffloadActive()) {
            s_adaptive_counts_zeroed = true;
          }
        }
      }
    } else if (NumberOfProcessors > 1) {
      photon_sync_handle = CommunicationBeginSyncNumberOfPhotons(LevelArray);
    }
    END_PERF(11);

    // Step 5: Keep Tier-1 thin-proxy ownership active across FinalizeRadiationFields,
    // AddH2Dissociation (preserving lw_retained_this_call across substeps), and coupled
    // photo-chemistry so stiff H II rate/energy solves run on balanced primary_proc[g] ranks.

    /************************************************************************/
    /********************* Coupled rate & energy solver *********************/
    /************************************************************************/

    int debug_store = debug;
    const bool debug_all_store = enzo::debug_all_ranks();
    debug = FALSE;
    enzo::set_debug_all_ranks(false);

    // Divide the photo-ionization and photo-heating rates by the
    // number of particles (rho * dx^3)
    const int n_nottop = static_cast<int>(AllLocalGridsNotTop.size());
    const bool want_fuv_ray_bg = (indiv_p.fuv_heating != 0 && indiv_p.rt_optically_thin_fuv == 0 &&
                                  indiv_p.use_fuv_background != 0);
    START_PERF();
    if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
      grid::FinalizeRadiationFieldsBatch(AllLocalGridsNotTop.data(), n_nottop);
    } else {
      enzo_omp::ParallelExceptionGuard fin_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_nottop; gi++)
        if (AllLocalGridsNotTop[gi]->RadiationPresent() == TRUE || want_fuv_ray_bg)
          fin_exc.run([&]() { return AllLocalGridsNotTop[gi]->FinalizeRadiationFields(); });
      if (fin_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in FinalizeRadiationFields.\n");
      }
    }
    END_PERF(8);

    /* Launch MaximumkphIfront MPI_Iallreduce immediately after FinalizeRadiationFields
       (which scales MaximumkphIfront by n_H * V) to overlap with LW, coupled chemistry,
       and temperature field cleanup. */
    enzo::mpi::AsyncReduction<Real> max_kph_red;
    if (RadiativeTransferHIIRestrictedTimestep) {
      Real LocalMaximumkph = -1e20;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(static) reduction(max : LocalMaximumkph)
#endif
      for (int gi = 0; gi < n_nottop; gi++)
        LocalMaximumkph =
            enzo::max(LocalMaximumkph, AllLocalGridsNotTop[gi]->ReturnMaximumkphIfront());
#ifdef USE_MPI
      max_kph_red.start_allreduce_scalar(LocalMaximumkph, MPI_MAX, MPI_COMM_WORLD);
#else
      MetaData->GlobalMaximumkphIfront = LocalMaximumkph;
#endif
    }

    /* Set the optically-thin H2 dissociation and/or FUV/IR radiation rates */

    START_PERF();
    if (enzo::rt::should_eval_optically_thin_lw_substep(RadiativeTransferOpticallyThinH2,
                                                        retain_lw_step) ||
        want_ot_fuv_rt || want_ot_ir_rt) {
      enzo_omp::ScopedProfile prof_rt_lw(enzo_omp::PROF_RT_LW, level);
      const bool use_cluster_tree =
          (RadiativeTransferOpticallyThinSourceClustering == TRUE && NumberOfSources >= 10 &&
           SourceClusteringTree != NULL && !want_ot_fuv_rt && !want_ot_ir_rt);
      if (ProblemType != 50 && !use_cluster_tree) {
        // Build DistributedSourceLET collectively across all MPI ranks before the grid loop
        // so empty ranks (n_nottop == 0) participate symmetrically and OpenMP grid threads
        // read an immutable LET concurrently.
        enzo::rt::DistributedSourceLET::instance().ensure_built(
            n_nottop > 0 ? AllLocalGridsNotTop.data() : nullptr, n_nottop, PhotonTime);
      }
      if (want_ot_fuv_rt || want_ot_ir_rt || enzo::level::LevelPipeline::DeviceOffloadActive()) {
        grid::AddH2DissociationBatch(AllLocalGridsNotTop.data(), n_nottop, NumberOfSources);
      } else {
        enzo_omp::ParallelExceptionGuard h2_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(dynamic, 1)
#endif
        for (int gi = 0; gi < n_nottop; gi++)
          h2_exc.run([&]() { return AllLocalGridsNotTop[gi]->AddH2Dissociation(NumberOfSources); });
        if (h2_exc.check_or_rethrow() == FAIL) {
          ENZO_FAIL("Error in AddH2Dissociation.\n");
        }
      }
      lw_populated_this_call = true;
      if (can_retain_lw) {
        lw_retained_this_call = true;
      }
    } else if (retain_lw_step) {
      lw_populated_this_call = true;
    }
    END_PERF(10);

    // Coupled photo-ionization/heating solve restricted to grids with RadiationPresent()
    // == TRUE; total_rad_active guides heavy-vs-light grid OpenMP thread partitioning below.
    START_PERF();
    const double t_cpl_start = ReturnWallTime();
    if (RadiativeTransferCoupledRateSolver) {
      enzo_omp::ScopedProfile prof_rt_cpl(enzo_omp::PROF_RT_COUPLED, level);
      std::vector<grid *> rad_grids;
      rad_grids.reserve(static_cast<std::size_t>(n_nottop));
      double total_rad_active = 0.0;
      for (int gi = 0; gi < n_nottop; gi++) {
        if (AllLocalGridsNotTop[gi]->RadiationPresent() == TRUE) {
          rad_grids.push_back(AllLocalGridsNotTop[gi]);
          total_rad_active += static_cast<double>(AllLocalGridsNotTop[gi]->GetActiveSize());
        }
      }
      const int nrad = static_cast<int>(rad_grids.size());
      int cpl_status = SUCCESS;
#ifdef USE_GRACKLE
      if (grackle_data != NULL && grackle_data->use_grackle == TRUE) {
        if (nrad > 0) {
          if (grid::GrackleWrapperCoupledBatch(rad_grids.data(), nrad) == FAIL)
            cpl_status = FAIL;
        }
      } else
#endif  // USE_GRACKLE
      {
        // Prefer unified batched solver on both GPU and CPU (flat 32-cell OpenMP segments
        // eliminate stiff I-front thread starvation and per-grid cosmology/units overhead).
        const bool use_ss_cpl_batch =
            enzo::level::LevelPipeline::DeviceOffloadActive() ||
            (MultiSpecies && RadiativeCooling && !enzo::cooling::ForceLegacyFortranCooling() &&
             MetalCooling != CEN_METAL_COOLING);
        if (use_ss_cpl_batch) {
          if (nrad > 0) {
            if (EnzoSolveRateAndCoolEquationsBatch(rad_grids.data(), nrad, TRUE) == FAIL)
              cpl_status = FAIL;
          }
        } else {
          // Split large grids (>= 16384 active cells) when they dominate total work or under-fill
          // cpl_max_t so heavy grids receive inner OpenMP threads (1, cpl_max_t) while smaller
          // grids run concurrently across outer threads (cpl_max_t, 1).
          const int cpl_max_t = enzo_omp::max_threads();
          std::vector<grid *> heavy_rad;
          std::vector<grid *> light_rad;
          heavy_rad.reserve(static_cast<std::size_t>(nrad));
          light_rad.reserve(static_cast<std::size_t>(nrad));
          for (grid *g : rad_grids) {
            const double asz = static_cast<double>(g->GetActiveSize());
            if (cpl_max_t > 1 && asz >= 16384.0 &&
                (nrad < cpl_max_t || asz * static_cast<double>(cpl_max_t) > total_rad_active)) {
              heavy_rad.push_back(g);
            } else {
              light_rad.push_back(g);
            }
          }
          // Capture intermediate chemistry failures atomically so OpenMP regions never throw.
          auto run_coupled = [&](grid *g) -> int {
            if (cpl_status == FAIL)
              return FAIL;
            int RTCoupledSolverIntermediateStep = TRUE;
            if (g->SolveRateAndCoolEquations(RTCoupledSolverIntermediateStep) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              cpl_status = FAIL;
              return FAIL;
            }
            return SUCCESS;
          };
          if (!heavy_rad.empty()) {
            enzo_omp::ScopedNestedGuard heavy_cpl_guard(1, cpl_max_t);
            for (grid *g : heavy_rad)
              run_coupled(g);
          }
          const int n_lrad = static_cast<int>(light_rad.size());
          if (n_lrad == 1) {
            enzo_omp::ScopedNestedGuard single_cpl_guard(1, cpl_max_t);
            run_coupled(light_rad[0]);
          } else if (n_lrad > 1) {
            enzo_omp::ScopedNestedGuard light_cpl_guard(cpl_max_t, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (cpl_max_t > 1) schedule(dynamic, 1)
#endif
            for (int gi = 0; gi < n_lrad; gi++)
              exc_guard.run([&]() -> int { return run_coupled(light_rad[gi]); });
            if (exc_guard.check_or_rethrow() == FAIL)
              cpl_status = FAIL;
          }
        }
      }
      if (cpl_status == FAIL) {
        ENZO_FAIL("Error in coupled rate/chemistry solver.\n");
      }
    }
    const double t_coupled_substep = ReturnWallTime() - t_cpl_start;
    END_PERF(9);

    /* Clean up temporary temperature fields in parallel over AllLocalGrids */

    if (RadiationXRayComptonHeating && !dev_moray_temp) {
      rt_status = SUCCESS;
      enzo_omp::ParallelExceptionGuard fin_comp_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++) {
        if (fin_comp_exc.run([&]() {
              return AllLocalGrids[gi]->FinalizeTemperatureFieldForComptonHeating();
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          rt_status = FAIL;
        }
      }
      if (fin_comp_exc.check_or_rethrow() == FAIL || rt_status == FAIL) {
        ENZO_FAIL("Error in FinalizeTemperatureFieldForComptonHeating.\n");
      }
    }
    // Release temporary H2-shielding temperature buffers allocated before ray tracing.
    if ((RadiativeTransferH2ShieldType == 1 || ProblemType == 50) && !dev_moray_temp) {
      rt_status = SUCCESS;
      enzo_omp::ParallelExceptionGuard fin_h2s_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++) {
        if (fin_h2s_exc.run([&]() {
              return AllLocalGrids[gi]->FinalizeTemperatureFieldForH2Shield();
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          rt_status = FAIL;
        }
      }
      if (fin_h2s_exc.check_or_rethrow() == FAIL || rt_status == FAIL) {
        ENZO_FAIL("Error in FinalizeTemperatureFieldForH2Shield.\n");
      }
    }
#if USE_H2II_LOOKUP
    // Release temporary H2II cross-section temperature buffers allocated before ray tracing.
    if (enzo::rt::NeedsH2IIRadiationField()) {
      rt_status = SUCCESS;
      enzo_omp::ParallelExceptionGuard fin_h2ii_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++) {
        if (fin_h2ii_exc.run([&]() {
              return AllLocalGrids[gi]->FinalizeTemperatureFieldForH2IICrossSection();
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          rt_status = FAIL;
        }
      }
      if (fin_h2ii_exc.check_or_rethrow() == FAIL || rt_status == FAIL) {
        ENZO_FAIL("Error in FinalizeTemperatureFieldForH2Shield.\n");
      }
    }
#endif
    debug = debug_store;
    enzo::set_debug_all_ranks(debug_all_store);

    // Step 6: Complete overlapped photon-count sync and HII-restricted MaximumkphIfront
    // reductions, then update the RT cost predictor and check mid-loop breakout re-tiering.

    if (photon_sync_handle != nullptr) {
      CommunicationFinishSyncNumberOfPhotons(photon_sync_handle, LevelArray);
      photon_sync_handle = nullptr;
    }

    START_PERF();
    if (RadiativeTransferHIIRestrictedTimestep) {
#ifdef USE_MPI
      MetaData->GlobalMaximumkphIfront = max_kph_red.value();
#endif
    }
    END_PERF(12);

    /* Update 2-state RLS/Kalman RT cost predictor and check mid-loop breakout re-tiering */
    if (RadiativeTransferLoadBalance > 0 && global_many_bins == 0) {
      enzo_omp::ScopedProfile prof_rt_tear(enzo_omp::PROF_RT_OV_TEAR, level);
      bool retiered = false;
      {
        enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_RECORD, level);
        if (rt_overlay.RecordSubstepTimingsAndMaybeRetier(
                Grids, nGrids, MetaData, local_raw_sources, t_transport_substep, t_coupled_substep,
                GridTime, LoopTime, local_emitters, retiered, t_walk_compute,
                allow_breakout_retier) == FAIL) {
          ENZO_FAIL("Error in RTLoadBalanceOverlay::RecordSubstepTimingsAndMaybeRetier.\n");
        }
      }
      if (retiered) {
        allow_breakout_retier = false;
        lw_retained_this_call = false;
        force_ss_rebuild_next_substep = true;
        local_lists_dirty = true;
      }
    }

#ifdef DEBUG
    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      for (LevelHierarchyEntry *Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
        Temp->GridData->ErrorCheckPhotonNumber(lvl);
#endif

    if (!LoopTime)
      break;

    FirstTime = false;

  }  // ENDWHILE GridTime >= PhotonTime

  /* 1-shot Tier-1 / Tier-2 overlay teardown once at EvolvePhotons exit */
  if (rt_overlay.is_active()) {
    enzo_omp::ScopedProfile prof_rt_tear(enzo_omp::PROF_RT_OV_TEAR, level);
    enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_RT_OVERLAY_TEARDOWN, level);
    if (rt_overlay.Teardown(Grids, nGrids) == FAIL) {
      ENZO_FAIL("Error in RTLoadBalanceOverlay::Teardown.\n");
    }
  }

#ifdef REPORT_PERF
  if (debug)
    enzo::print("EvolvePhotons: total time = {:g}\n", ReturnWallTime() - ep0);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("P{}:", MyProcessorNumber);
    fpcol(PerfCounter, 14, 14, stdout);
    fflush(stdout);
  }
#endif

  /* Double check and clean up local photon sources that have expired */

  if (GlobalRadiationSources != NULL && GlobalRadiationSources->NextSource != NULL) {
    RS = GlobalRadiationSources->NextSource;

    /* Clean up photon sources if time is up */
    while (RS != NULL) {
      if (((RS->CreationTime + RS->LifeTime) < PhotonTime) && LoopTime == TRUE && DeleteSources) {
        if (debug) {
          enzo::print(stdout, "\nEvolvePhotons: Deleted Source on lifetime limit \n");
          enzo::print(stdout, "EvolvePhotons:  {:g} {:g} {} \n", RS->CreationTime, RS->LifeTime,
                      enzo::full_prec(PhotonTime));
        }

        RS = DeleteRadiationSource(RS);
        NumberOfSources--;

      } else {
        RS = RS->NextSource;
      }

    }  // end while RS loop
  }  // end source clean up

  /* Delete GridList and Reset Grid IDs in static sources */

  ThinGridList *Orphan;
  TempGridList = RS_GridList;
  while (TempGridList != NULL) {
    Orphan = TempGridList;
    TempGridList = TempGridList->NextGrid;
    if (Orphan != NULL)
      delete Orphan;
  }

  if (ProblemType == 50) {
    for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
      RS->GridID = INT_UNDEFINED;
      RS->GridLevel = INT_UNDEFINED;
    }
  }

  /* Grids[lvl] points into persistent s_rt_lvl_cache[lvl].entries (no per-step delete[]). */

  enzo::rt::notify_evolve_photons_lw_completed(lw_populated_this_call, ProblemType,
                                               LevelArray[MAX_DEPTH_OF_HIERARCHY - 1] != NULL);

  LCAPERF_STOP("EvolvePhotons");
  TIMER_STOP("EvolvePhotons");
  return SUCCESS;
}
