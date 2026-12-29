/***********************************************************************
/
/  OPT-IN HOST-FREE FINE-LEVEL AMR SUBTREE INTEGRATION IMPLEMENTATION
/
************************************************************************/

#include "preincludes.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CosmologyDevice.h"
#include "CosmologyParameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "Grid.h"
#include "GridList.h"
#include "Hierarchy.h"
#include "LevelAdjacencyCache.h"
#include "LevelHierarchy.h"
#include "RadiativeTransferParameters.h"
#include "StarParticleData.h"
#include "StarTypeDescriptors.h"
#include "TopGridData.h"
#include "cooling/RateCoolKernels.h"
#include "cooling/RateCoolTypes.h"
#include "global_data.h"
#include "graph/AdaptiveHostFreeController.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/EvolveLevelHostFree.h"
#include "graph/GpuGraphBackend.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/HostFreeSubtreeEngine.h"
#include "graph/SbcGraphRuntime.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "ppm/PpmStageHelpers.h"
#include "rk/RkTypes.h"
#include "star/IndividualStarParams.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int RadiationFieldCalculateRates(FLOAT Time);
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids,
                          SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                          ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                          enzo::amr::BoundaryFieldTarget target);
int StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                         LevelHierarchyEntry *LevelArray[], int level,
                         int TotalStarParticleCountPrevious[], int &OutputNow);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]);
extern double LevelZoneCycleCount[MAX_DEPTH_OF_HIERARCHY];
extern double LevelZoneCycleCountPerProc[MAX_DEPTH_OF_HIERARCHY];

namespace enzo::stars {
void InvalidateStarCache() noexcept;
}  // namespace enzo::stars

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_sbc_blob[];
extern const std::size_t enzo_sbc_blob_size;
extern const unsigned char enzo_mg_blob[];
extern const std::size_t enzo_mg_blob_size;
extern const unsigned char enzo_ppm_blob[];
extern const std::size_t enzo_ppm_blob_size;
extern const unsigned char enzo_cool_blob[];
extern const std::size_t enzo_cool_blob_size;
extern const unsigned char enzo_sched_blob[];
extern const std::size_t enzo_sched_blob_size;
}  // namespace blobs
#endif

namespace {

std::mutex &hf_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

int parse_env_int(const char *name, int fallback) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return fallback;
  }
  char *end = nullptr;
  const long v = std::strtol(env, &end, 10);
  if (end == env) {
    return fallback;
  }
  return static_cast<int>(v);
}

double parse_env_double(const char *name, double fallback) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return fallback;
  }
  char *end = nullptr;
  const double v = std::strtod(env, &end);
  if (end == env) {
    return fallback;
  }
  return v;
}

HostFreeConfig query_host_free_config() noexcept {
  HostFreeConfig cfg{};
  // Default mode=1 (adaptive) when GPU graphs are active so eligible pure-PPM
  // subtrees activate automatically and full-physics runs still report exact
  // hardware-optimal L_cut + blocker diagnostics. Override with
  // ENZO_HOST_FREE_SUBTREE_MODE=0 (off), 1 (adaptive), or 2 (fixed).
  cfg.mode = parse_env_int("ENZO_HOST_FREE_SUBTREE_MODE", 1);
  if (cfg.mode < 0 || cfg.mode > 2) {
    cfg.mode = 1;
  }
  cfg.min_level = std::max(1, parse_env_int("ENZO_HOST_FREE_MIN_LEVEL", 1));
  cfg.vram_budget_frac = parse_env_double("ENZO_HOST_FREE_VRAM_FRAC", 0.25);
  cfg.launch_bound_cells_per_sm =
      static_cast<std::size_t>(std::max(1024, parse_env_int("ENZO_HOST_FREE_CELLS_PER_SM", 65536)));
  cfg.tune_interval = std::max(1, parse_env_int("ENZO_HOST_FREE_TUNE_INTERVAL", 1));
  return cfg;
}

std::string format_blocker_mask(std::uint32_t mask) {
  if (mask == kHfBlockNone) {
    return "NONE";
  }
  std::string out;
  auto add = [&](std::uint32_t bit, const char *label) {
    if ((mask & bit) != 0u) {
      if (!out.empty()) {
        out += ",";
      }
      out += label;
    }
  };
  add(kHfBlockMultiRankMpi, "MultiRankMPI");
  add(kHfBlockSelfGravity, "SelfGravity");
  add(kHfBlockCooling, "Cooling");
  add(kHfBlockParticles, "Particles");
  add(kHfBlockStars, "Stars");
  add(kHfBlockRT, "RT");
  add(kHfBlockNonPpmHydro, "NonPpmHydro");
  add(kHfBlockBoundarySync, "SBC_Parent/Sib");
  add(kHfBlockBackend, "NoTierA/B+Backend");
  return out;
}

struct LevelGpuStage {
  std::optional<enzo::staging::StagingPack> pack;
  Real *d_ws = nullptr;
  std::size_t ws_bytes = 0;
  LevelStepGraphInputs inputs{};
  std::vector<grid *> grids;

  void release() noexcept {
    if (d_ws != nullptr) {
      enzo::device_pool::free_device_slab(d_ws, ws_bytes);
      d_ws = nullptr;
      ws_bytes = 0;
    }
    pack.reset();
    grids.clear();
  }

  ~LevelGpuStage() { release(); }
};

std::atomic<bool> g_hf_state_alive{false};

#if defined(ENZO_GPU_GRAPHS)
struct HfLeafKernelTable {
  GpuGraphBackend *be = nullptr;
  ModuleHandle mod_sbc{};
  ModuleHandle mod_mg{};
  ModuleHandle mod_ppm{};
  ModuleHandle mod_cool{};
  ModuleHandle mod_sched{};

  // Scheduler / controller kernels (RDC)
  KernelHandle init_cfl{};
  KernelHandle clock_and_patch{};
  KernelHandle star_gate{};
  KernelHandle advance_clock{};

  // SBC / CFL / PDF / Grav / Part / Star / Comov / Flux kernels
  KernelHandle cfl_mesh_ind{};
  KernelHandle cfl_part_ind{};
  KernelHandle part_zero_gmfp{};
  KernelHandle part_dep_rank{};
  KernelHandle pdf_pgm1{};
  KernelHandle pdf_bary_dep{};
  KernelHandle pdf_ovl_add{};
  KernelHandle pdf_ovl_copy{};
  KernelHandle pdf_comov_sub{};
  KernelHandle pdf_pot_prolong{};
  KernelHandle grav_pot_grad_ind{};
  KernelHandle part_acc_gather{};
  KernelHandle grav_rad_pres{};
  KernelHandle sbc_prolong_interp{};
  KernelHandle sbc_restore_de{};
  KernelHandle sbc_sib_d2d{};
  KernelHandle zero_slabs{};
  KernelHandle part_adv_ind{};
  KernelHandle star_filter_ind{};
  KernelHandle comoving_ideal_de_h2{};
  KernelHandle flux_add{};

  // MG kernels (non-RDC)
  KernelHandle mg_zero_flags_ind{};
  KernelHandle mg_light_1024_nowf{};
  KernelHandle mg_light_ind{};
  KernelHandle mg_pot_shell_ind{};
  KernelHandle mg_step_iter_ind{};

  // PPM indirect kernels (non-RDC)
  KernelHandle ppm_copy_old_ind{};
  KernelHandle ppm_init_p_ind{};
  KernelHandle ppm_s2_unif_ind{};
  KernelHandle ppm_s3_hllc_ind{};
  KernelHandle ppm_s3_ts_ind{};
  KernelHandle ppm_s4_upwind_ind{};
  KernelHandle ppm_s3b_fb_pred_ind{};
  KernelHandle ppm_s4_fb_pred_ind{};
  KernelHandle ppm_clear_fb_ind{};
  KernelHandle ppm_s5_ind{};
  KernelHandle ppm_s6_ind{};
  KernelHandle ppm_s7_sf_ind{};

  // Cool kernels (rank slots: 0->rank0, 1->rank3, 2->rank4, 3->rank5)
  KernelHandle cool_r1[4]{};
  KernelHandle cool_r2_ind[4]{};
  bool loaded = false;

  void release() noexcept {
    if (be == nullptr) {
      return;
    }
    auto dk = [&](KernelHandle &k) noexcept {
      if (k) {
        be->destroy_kernel(k);
        k = KernelHandle{};
      }
    };
    dk(init_cfl);
    dk(clock_and_patch);
    dk(star_gate);
    dk(advance_clock);
    dk(cfl_mesh_ind);
    dk(cfl_part_ind);
    dk(part_zero_gmfp);
    dk(part_dep_rank);
    dk(pdf_pgm1);
    dk(pdf_bary_dep);
    dk(pdf_ovl_add);
    dk(pdf_ovl_copy);
    dk(pdf_comov_sub);
    dk(pdf_pot_prolong);
    dk(grav_pot_grad_ind);
    dk(part_acc_gather);
    dk(grav_rad_pres);
    dk(sbc_prolong_interp);
    dk(sbc_restore_de);
    dk(sbc_sib_d2d);
    dk(zero_slabs);
    dk(part_adv_ind);
    dk(star_filter_ind);
    dk(comoving_ideal_de_h2);
    dk(flux_add);
    dk(mg_zero_flags_ind);
    dk(mg_light_1024_nowf);
    dk(mg_light_ind);
    dk(mg_pot_shell_ind);
    dk(mg_step_iter_ind);
    dk(ppm_copy_old_ind);
    dk(ppm_init_p_ind);
    dk(ppm_s2_unif_ind);
    dk(ppm_s3_hllc_ind);
    dk(ppm_s3_ts_ind);
    dk(ppm_s4_upwind_ind);
    dk(ppm_s3b_fb_pred_ind);
    dk(ppm_s4_fb_pred_ind);
    dk(ppm_clear_fb_ind);
    dk(ppm_s5_ind);
    dk(ppm_s6_ind);
    dk(ppm_s7_sf_ind);
    for (int i = 0; i < 4; ++i) {
      dk(cool_r1[i]);
      dk(cool_r2_ind[i]);
    }
    auto um = [&](ModuleHandle &m) noexcept {
      if (m) {
        be->unload_module(m);
        m = ModuleHandle{};
      }
    };
    um(mod_sched);
    um(mod_cool);
    um(mod_ppm);
    um(mod_mg);
    um(mod_sbc);
    be = nullptr;
    loaded = false;
  }

  bool ensure_loaded(GpuGraphBackend *backend) {
    if (loaded && be == backend) {
      return true;
    }
    release();
    if (backend == nullptr || !backend->is_available() || !backend->supports_conditional_nodes() ||
        blobs::enzo_sbc_blob_size == 0 || blobs::enzo_mg_blob_size == 0 ||
        blobs::enzo_ppm_blob_size == 0 || blobs::enzo_cool_blob_size == 0 ||
        blobs::enzo_sched_blob_size == 0) {
      return false;
    }
    be = backend;
    bool ok = true;
    ok &= be->load_module(blobs::enzo_sbc_blob, blobs::enzo_sbc_blob_size, mod_sbc);
    ok &= be->load_module(blobs::enzo_mg_blob, blobs::enzo_mg_blob_size, mod_mg);
    ok &= be->load_module(blobs::enzo_ppm_blob, blobs::enzo_ppm_blob_size, mod_ppm);
    ok &= be->load_module(blobs::enzo_cool_blob, blobs::enzo_cool_blob_size, mod_cool);
    ok &= be->load_module(blobs::enzo_sched_blob, blobs::enzo_sched_blob_size, mod_sched);
    if (!ok) {
      release();
      return false;
    }
    ok &= be->get_kernel(mod_sched, "enzo_hf_leaf_init_cfl", init_cfl);
    ok &= be->get_kernel(mod_sched, "enzo_hf_leaf_clock_and_patch", clock_and_patch);
    ok &= be->get_kernel(mod_sched, "enzo_hf_leaf_star_gate", star_gate);
    ok &= be->get_kernel(mod_sched, "enzo_hf_leaf_advance_clock", advance_clock);

    ok &= be->get_kernel(mod_sbc, "enzo_cfl_mesh_min_ind", cfl_mesh_ind);
    ok &= be->get_kernel(mod_sbc, "enzo_cfl_part_uniform_min_ind", cfl_part_ind);
    ok &= be->get_kernel(mod_sbc, "enzo_part_zero_gmfp", part_zero_gmfp);
    ok &= be->get_kernel(mod_sbc, "enzo_part_dep_rank", part_dep_rank);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_pgm1", pdf_pgm1);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_baryon_dep", pdf_bary_dep);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_overlap_add", pdf_ovl_add);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_overlap_copy", pdf_ovl_copy);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_comov_sub", pdf_comov_sub);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_pot_prolong", pdf_pot_prolong);
    ok &= be->get_kernel(mod_sbc, "enzo_grav_pot_grad_ind", grav_pot_grad_ind);
    ok &= be->get_kernel(mod_sbc, "enzo_part_acc_gather", part_acc_gather);
    ok &= be->get_kernel(mod_sbc, "enzo_grav_rad_pres", grav_rad_pres);
    ok &= be->get_kernel(mod_sbc, "enzo_sbc_prolong_r2_interp", sbc_prolong_interp);
    ok &= be->get_kernel(mod_sbc, "enzo_sbc_restore_de", sbc_restore_de);
    ok &= be->get_kernel(mod_sbc, "enzo_sbc_sib_d2d", sbc_sib_d2d);
    ok &= be->get_kernel(mod_sbc, "enzo_zero_slabs_batch", zero_slabs);
    ok &= be->get_kernel(mod_sbc, "enzo_part_adv_uniform_ind", part_adv_ind);
    ok &= be->get_kernel(mod_sbc, "enzo_star_filter_batch_ind", star_filter_ind);
    ok &= be->get_kernel(mod_sbc, "enzo_comoving_ideal_de_h2", comoving_ideal_de_h2);
    ok &= be->get_kernel(mod_sbc, "enzo_flux_add", flux_add);

    ok &= be->get_kernel(mod_mg, "enzo_mg_zero_flags_ind", mg_zero_flags_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_light_patches_ind_1024_nowf", mg_light_1024_nowf);
    ok &= be->get_kernel(mod_mg, "enzo_mg_light_patches_ind", mg_light_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_pot_shell_copy_ind", mg_pot_shell_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_step_iter_ind", mg_step_iter_ind);

    ok &= be->get_kernel(mod_ppm, "enzo_ppm_copy_old_ind", ppm_copy_old_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_init_pressure_ind", ppm_init_p_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage2_unif_clean_ind", ppm_s2_unif_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage3_hllc_ind", ppm_s3_hllc_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage3_twoshock_ind", ppm_s3_ts_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage4_unif_upwind_ind", ppm_s4_upwind_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage3b_fallback_pred_ind", ppm_s3b_fb_pred_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage4_unif_fb_pred_ind", ppm_s4_fb_pred_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_clear_fb_flag_ind", ppm_clear_fb_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage5_ind", ppm_s5_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage6_ind", ppm_s6_ind);
    ok &= be->get_kernel(mod_ppm, "enzo_ppm_stage7_subface_ind", ppm_s7_sf_ind);

    const char *r1_names[4] = {"enzo_rc_r1_rank0", "enzo_rc_r1_rank3", "enzo_rc_r1_rank4",
                               "enzo_rc_r1_rank5"};
    const char *r2_names[4] = {"enzo_rc_r2_ind_rank0", "enzo_rc_r2_ind_rank3",
                               "enzo_rc_r2_ind_rank4", "enzo_rc_r2_ind_rank5"};
    for (int i = 0; i < 4; ++i) {
      ok &= be->get_kernel(mod_cool, r1_names[i], cool_r1[i]);
      ok &= be->get_kernel(mod_cool, r2_names[i], cool_r2_ind[i]);
    }
    if (!ok) {
      release();
      return false;
    }
    loaded = true;
    return true;
  }
};

struct HfLeafEpoch {
  bool valid = false;
  int level = -1;
  int ng = 0;
  std::uint64_t lvl_gen = 0;
  std::uint64_t par_gen = 0;
  std::uint64_t sib_ep = 0;
  std::uint64_t part_hier_ep = 0;
  std::uint64_t part_layout_ep = 0;
  const grid *first_grid = nullptr;
  std::uint64_t first_grid_id = 0;
  std::vector<const Real *> bound_flux_dsts;
  std::vector<const Real *> bound_baryon_slabs;
  std::vector<const Real *> bound_parent_new;
  std::vector<const Real *> bound_parent_old;
  std::vector<const Real *> bound_parent_acc_new;
  std::vector<const Real *> bound_parent_acc_old;
  const enzo::grav::MGPersistentCtrl *mg_d_ctrl = nullptr;
  const enzo::ppm::PpmGridDesc *ppm_d_descs = nullptr;
  const enzo::cfl::CflGridDesc *cfl_d_descs = nullptr;
  const enzo::sbc::InterpSubDesc *sbc_d_subs = nullptr;
  const enzo::sbc::InterpSubDesc *sab_d_subs = nullptr;

  GpuGraphBackend *be = nullptr;
  GraphExecHandle exec{};
  std::optional<enzo::staging::StagingPack> pack;
  enzo::staging::Slice<HfLeafLiveState> sl_live{};
  HfLeafLiveState h_live_template{};
  HfLeafLiveState *d_live = nullptr;

  // Persistent flux-add descriptors (reused by mid-step star bailout handler too).
  const enzo::pdf::FluxAddDesc *d_flux_add_descs = nullptr;
  const std::int32_t *d_flux_add_toffs = nullptr;
  std::int32_t n_flux_add = 0;
  std::int32_t flux_add_tiles = 0;
  std::uint8_t *d_star_flags = nullptr;
  std::int32_t n_star_grids = 0;

  void *d_subflux_arena = nullptr;
  std::size_t subflux_arena_bytes = 0;
  void *d_cool_queue = nullptr;
  std::size_t cool_queue_bytes = 0;

  void release() noexcept {
    if (be != nullptr && exec) {
      be->destroy_exec(exec);
      exec = GraphExecHandle{};
    }
    if (d_subflux_arena != nullptr) {
      enzo::device_pool::free_device_slab(d_subflux_arena, subflux_arena_bytes);
      d_subflux_arena = nullptr;
      subflux_arena_bytes = 0;
    }
    if (d_cool_queue != nullptr) {
      enzo::device_pool::free_device_slab(d_cool_queue, cool_queue_bytes);
      d_cool_queue = nullptr;
      cool_queue_bytes = 0;
    }
    pack.reset();
    d_live = nullptr;
    d_flux_add_descs = nullptr;
    d_flux_add_toffs = nullptr;
    n_flux_add = 0;
    flux_add_tiles = 0;
    d_star_flags = nullptr;
    n_star_grids = 0;
    bound_flux_dsts.clear();
    bound_baryon_slabs.clear();
    bound_parent_new.clear();
    bound_parent_old.clear();
    bound_parent_acc_new.clear();
    bound_parent_acc_old.clear();
    valid = false;
  }

  ~HfLeafEpoch() { release(); }
};
#endif

struct HostFreeRuntimeState {
  bool registered = false;
  bool configured = false;
  HostFreeConfig cfg{};
  AdaptiveHostFreeController rec_ctrl{};
  HostFreeEvalSummary summary{};
  int pure_ppm_active_l_crit = -1;
  bool full_physics_leaf_eligible = false;
  std::uint32_t level_blockers[kMaxGraphHierarchyDepth] = {};
  std::size_t level_active_cells[kMaxGraphHierarchyDepth] = {};
  std::size_t level_est_vram[kMaxGraphHierarchyDepth] = {};
  int level_ng[kMaxGraphHierarchyDepth] = {};
  int last_num_sms = 1;
  std::size_t last_free_vram = 0;
  std::uint64_t topology_epoch = 1;

  HostFreeSubtreeEngine engine;
  bool engine_init = false;
  std::vector<std::unique_ptr<LevelGpuStage>> level_stages;
#if defined(ENZO_GPU_GRAPHS)
  HfLeafKernelTable leaf_kt;
  HfLeafEpoch leaf_epoch;
#endif

  HostFreeRuntimeState() noexcept { g_hf_state_alive.store(true, std::memory_order_release); }

  void release_epoch() noexcept {
    engine.invalidate_epoch();
#if defined(ENZO_GPU_GRAPHS)
    leaf_epoch.release();
#endif
    for (auto &ls : level_stages) {
      if (ls) {
        ls->release();
      }
    }
    level_stages.clear();
  }

  ~HostFreeRuntimeState() {
    g_hf_state_alive.store(false, std::memory_order_release);
    release_epoch();
#if defined(ENZO_GPU_GRAPHS)
    leaf_kt.release();
#endif
    engine.shutdown();
    engine_init = false;
  }
};

HostFreeRuntimeState &hf_state() noexcept {
  static HostFreeRuntimeState st;
  return st;
}

void print_host_free_profile() noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  const auto &st = hf_state();
  if (!st.summary.evaluated) {
    return;
  }
  const std::string blk = format_blocker_mask(st.summary.global_blockers);
  const std::uint64_t tot_sc = st.summary.subcycles_total_all + st.summary.subcycles_gpu;
  const double hf_pct =
      (tot_sc > 0) ? (100.0 * static_cast<double>(st.summary.subcycles_gpu) /
                      static_cast<double>(tot_sc))
                   : 0.0;
  std::printf(
      "[OMP_GPU_GRAPH_HF] mode=%d l_max=%d active_l_crit=%d rec_l_cut=%d "
      "free_vram=%.1fMiB SMs=%d evals=%llu epochs=%llu done=%llu bailed=%llu "
      "gpu_subcyc=%llu tot_subcyc=%llu hf_pct=%.2f%% bursts=%llu rt_bail=%llu star_bail=%llu "
      "blockers=[%s]\n",
      st.summary.mode, st.summary.l_max, st.summary.active_l_crit, st.summary.rec_l_cut,
      static_cast<double>(st.last_free_vram) / (1024.0 * 1024.0), st.last_num_sms,
      static_cast<unsigned long long>(st.summary.eval_count),
      static_cast<unsigned long long>(st.summary.epochs_built),
      static_cast<unsigned long long>(st.summary.subtrees_completed),
      static_cast<unsigned long long>(st.summary.subtrees_bailed),
      static_cast<unsigned long long>(st.summary.subcycles_gpu),
      static_cast<unsigned long long>(tot_sc), hf_pct,
      static_cast<unsigned long long>(st.summary.leaf_burst_launches),
      static_cast<unsigned long long>(st.summary.leaf_rt_bailouts),
      static_cast<unsigned long long>(st.summary.leaf_star_bailouts), blk.c_str());
  std::printf(
      "[OMP_GPU_GRAPH_HF_REJ] gate=%llu star=%llu(0x%x) cfl=%llu ppm=%llu sbc=%llu dep=%llu "
      "pdf=%llu mg=%llu grav=%llu sab=%llu sf=%llu bld=%llu\n",
      static_cast<unsigned long long>(st.summary.leaf_rej[0]),
      static_cast<unsigned long long>(st.summary.leaf_rej[1]), st.summary.star_rej_mask,
      static_cast<unsigned long long>(st.summary.leaf_rej[2]),
      static_cast<unsigned long long>(st.summary.leaf_rej[3]),
      static_cast<unsigned long long>(st.summary.leaf_rej[4]),
      static_cast<unsigned long long>(st.summary.leaf_rej[5]),
      static_cast<unsigned long long>(st.summary.leaf_rej[6]),
      static_cast<unsigned long long>(st.summary.leaf_rej[7]),
      static_cast<unsigned long long>(st.summary.leaf_rej[8]),
      static_cast<unsigned long long>(st.summary.leaf_rej[9]),
      static_cast<unsigned long long>(st.summary.leaf_rej[10]),
      static_cast<unsigned long long>(st.summary.leaf_rej[11]));
  for (int l = 0; l <= st.summary.l_max && l < kMaxGraphHierarchyDepth; ++l) {
    if (st.level_ng[l] <= 0) {
      continue;
    }
    const std::string lblk = format_blocker_mask(st.level_blockers[l]);
    const bool in_rec = (st.summary.rec_l_cut >= 0 && l >= st.summary.rec_l_cut);
    const bool in_act = (st.summary.active_l_crit >= 0 && l >= st.summary.active_l_crit);
    std::printf(
        "[OMP_GPU_GRAPH_HF_LVL] L%d: grids=%d active_cells=%zu est_vram=%.1fMiB "
        "host_free=%s rec_cut=%s blockers=[%s]\n",
        l, st.level_ng[l], st.level_active_cells[l],
        static_cast<double>(st.level_est_vram[l]) / (1024.0 * 1024.0), in_act ? "ACTIVE" : "HOST",
        in_rec ? "YES" : "NO", lblk.c_str());
  }
}

void invalidate_hf_from_level(int min_level) noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = hf_state();
  ++st.topology_epoch;
  const int cur_lc = global_host_free_controller().current_l_crit();
  if (cur_lc < 0 || min_level <= st.summary.l_max) {
    st.release_epoch();
  }
}

void evict_hf_vram_cache() noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::unique_lock<std::mutex> lock(hf_mutex(), std::try_to_lock);
  if (!lock.owns_lock() || !g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  hf_state().release_epoch();
}

std::uint32_t detect_global_physics_blockers(GpuGraphBackend *be) noexcept {
  std::uint32_t mask = kHfBlockNone;
  if (be == nullptr || !be->is_available() ||
      (!be->supports_conditional_nodes() && !be->supports_indirect_dispatch())) {
    mask |= kHfBlockBackend;
  }
  if (SelfGravity != 0) {
    mask |= kHfBlockSelfGravity;
  }
  if (RadiativeCooling != 0 || MultiSpecies > 0) {
    mask |= kHfBlockCooling;
  }
  if (StarParticleCreation != 0 || StarParticleFeedback != 0 || G_TotalNumberOfStars > 0) {
    mask |= kHfBlockStars;
  }
#ifdef TRANSFER
  if (RadiativeTransfer != 0) {
    mask |= kHfBlockRT;
  }
#endif
  if (HydroMethod != PPM_DirectEuler || EOSType != 0 || enzo::hydro::is_mhd_ct(HydroMethod) ||
      CRModel != 0 || ShockMethod != 0 || MCTracerParams.Enabled != 0 ||
      UseMinimumPressureSupport != 0) {
    mask |= kHfBlockNonPpmHydro;
  }
  return mask;
}

}  // namespace

void invalidate_host_free_subtree_cache() noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = hf_state();
  ++st.topology_epoch;
  st.release_epoch();
#if defined(ENZO_GPU_GRAPHS)
  st.leaf_kt.release();
#endif
  st.engine.shutdown();
  st.engine_init = false;
  global_host_free_controller().reset();
  st.rec_ctrl.reset();
}

void record_host_subcycle_executed([[maybe_unused]] int level) noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  ++hf_state().summary.subcycles_total_all;
}

HostFreeEvalSummary get_host_free_eval_summary() noexcept {
  std::lock_guard<std::mutex> lock(hf_mutex());
  return hf_state().summary;
}

void evaluate_host_free_subtree_controller([[maybe_unused]] LevelHierarchyEntry *LevelArray[],
                                           [[maybe_unused]] const TopGridData *MetaData) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return;
#else
  if (!graphs_enabled() || LevelArray == nullptr || MetaData == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  if (!st.registered) {
    st.registered = true;
    register_cache_invalidator(&invalidate_host_free_subtree_cache);
    register_level_cache_invalidator(&invalidate_hf_from_level);
    enzo::device_pool::register_vram_cache_evictor(&evict_hf_vram_cache);
    enzo_omp::register_profile_reporter(&print_host_free_profile);
  }
  if (!st.configured) {
    st.cfg = query_host_free_config();
    global_host_free_controller().configure(st.cfg);
    HostFreeConfig rec_cfg = st.cfg;
    if (rec_cfg.mode == 0) {
      rec_cfg.mode = 1;
    }
    st.rec_ctrl.configure(rec_cfg);
    st.configured = true;
  }

  int l_max = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY && l < kMaxGraphHierarchyDepth; ++l) {
    if (LevelArray[l] != nullptr) {
      l_max = l;
    } else {
      break;
    }
  }

  GpuGraphBackend *be = active_backend();
  const std::uint32_t g_block = detect_global_physics_blockers(be);
  const bool allow_uncoupled_bc = (parse_env_int("ENZO_HOST_FREE_ALLOW_UNCOUPLED_BC", 0) != 0);

  const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  std::size_t free_b = 0;
  std::size_t total_b = 0;
  if (!enzo::device_pool::query_vram_info_cached(0u, &free_b, &total_b) || free_b == 0) {
    free_b = std::size_t(1024) * 1024u * 1024u;
  }
  st.last_num_sms = num_sms;
  st.last_free_vram = free_b;

  LevelTelemetry act_lvls[kMaxGraphHierarchyDepth]{};
  LevelTelemetry rec_lvls[kMaxGraphHierarchyDepth]{};
  std::uint32_t any_lvl_block = g_block;

  for (int l = 0; l <= l_max; ++l) {
    int ng = 0;
    bool rank_local = true;
    bool any_particles = false;
    bool all_device_valid = true;
    std::size_t active_cells = 0;
    std::size_t total_cells = 0;
    int max_nfields = 0;

    for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      ++ng;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        rank_local = false;
        continue;
      }
      if (g->ReturnNumberOfParticles() > 0) {
        any_particles = true;
      }
      const int rank = g->GetGridRank();
      std::size_t act = 1;
      std::size_t tot = 1;
      for (int d = 0; d < rank; ++d) {
        const int dim_n = g->GetGridDimension(d);
        const int act_n = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
        tot *= static_cast<std::size_t>(std::max(0, dim_n));
        act *= static_cast<std::size_t>(std::max(0, act_n));
      }
      active_cells += act;
      total_cells += tot;
      max_nfields = std::max(max_nfields, g->ReturnNumberOfBaryonFields());
      if (g->GetDeviceBaryonSlab() == nullptr) {
        all_device_valid = false;
      }
    }

    std::uint32_t lblk = g_block;
    if (!rank_local || NumberOfProcessors > 1) {
      lblk |= kHfBlockMultiRankMpi;
    }
    if (any_particles) {
      lblk |= kHfBlockParticles;
    }
    if (!allow_uncoupled_bc && (ng > 1 || l > 0)) {
      // Multi-grid levels require sibling halo exchange (`SBC_Sib`) and child
      // levels require parent time-interpolated ghost fills (`SBC_Parent`) plus
      // conservative refluxing (`UFG_Flux`).
      lblk |= kHfBlockBoundarySync;
    }
    if (!all_device_valid) {
      lblk |= kHfBlockBackend;
    }
    // Full-physics Tier A leaf burst clears SelfGravity, Cooling, Particles, Stars,
    // RT (via pre-step bailout), and SBC_Parent/Sib on single-rank leaf level L_max
    // (opt-in via ENZO_HOST_FREE_FULL_PHYSICS=1 while 1-subcycle parity is finalized).
    const bool fp_leaf_opt_in = (parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS", 0) != 0);
    const bool fp_leaf_ok =
        (fp_leaf_opt_in && l == l_max && l > 0 && st.cfg.mode != 0 && NumberOfProcessors <= 1 &&
         rank_local && all_device_valid && be != nullptr && be->supports_conditional_nodes() &&
         !enzo::target::unified_memory_compiled() && (g_block & kHfBlockNonPpmHydro) == 0u &&
         (g_block & kHfBlockBackend) == 0u && MetaData->TopGridRank == 3 &&
         !StarFormationOncePerRootGridTimeStep && !GadgetEquilibriumCooling &&
         !IsotropicConduction && !AnisotropicConduction && EnabledActiveParticlesCount == 0 &&
         !UsePoissonDivergenceCleaning && !UseGasDrag &&
         (MetalCooling != CEN_METAL_COOLING) && (ProblemType != 62) &&
         (RadiationFieldType == 0 || RadiationFieldType == 14));
    if (fp_leaf_ok) {
      lblk = kHfBlockNone;
    }
    if (l >= 1) {
      any_lvl_block |= lblk;
    }

    // Estimated per-level host-free graph VRAM footprint:
    //   PPM scratch workspace (`kWsTotalFields`) + Baryon/Old slabs if staged.
    const std::size_t ppm_ws_bytes =
        static_cast<std::size_t>(enzo::ppm::kWsTotalFields) * total_cells * sizeof(Real);
    const std::size_t ctrl_overhead =
        static_cast<std::size_t>(ng) * 1024u + std::size_t(64) * 1024u;
    const std::size_t est_vram = ppm_ws_bytes + ctrl_overhead;

    st.level_blockers[l] = lblk;
    st.level_active_cells[l] = active_cells;
    st.level_est_vram[l] = est_vram;
    st.level_ng[l] = ng;

    // Conservative AMR subcycle burst count: ~2^l steps per root cycle (capped at 64).
    const int burst = (l <= 0) ? 1 : std::min(64, 1 << std::min(l, 6));

    LevelTelemetry lt{};
    lt.level = l;
    lt.rank_local = rank_local;
    lt.physics_eligible = (lblk == kHfBlockNone);
    lt.total_active_cells = active_cells;
    lt.est_vram_bytes = est_vram;
    lt.expected_burst_steps = burst;
    act_lvls[l] = lt;

    LevelTelemetry rlt = lt;
    rlt.physics_eligible = true;
    rec_lvls[l] = rlt;
  }

  SubtreeSystemTelemetry act_sys{l_max, num_sms, free_b, MetaData->CycleNumber, act_lvls};
  const AdaptiveDecision act_dec = global_host_free_controller().evaluate(act_sys);

  SubtreeSystemTelemetry rec_sys{l_max, num_sms, free_b, MetaData->CycleNumber, rec_lvls};
  const AdaptiveDecision rec_dec = st.rec_ctrl.evaluate(rec_sys);

  st.summary.evaluated = true;
  st.summary.mode = st.cfg.mode;
  st.summary.l_max = l_max;
  st.summary.active_l_crit = act_dec.active ? act_dec.l_crit : -1;
  st.summary.rec_l_cut = rec_dec.active ? rec_dec.l_crit : -1;
  st.summary.global_blockers = any_lvl_block;
  st.pure_ppm_active_l_crit = (g_block == kHfBlockNone && act_dec.active) ? act_dec.l_crit : -1;
  st.full_physics_leaf_eligible =
      (st.cfg.mode != 0 && l_max > 0 && st.level_blockers[l_max] == kHfBlockNone &&
       g_block != kHfBlockNone);
  ++st.summary.eval_count;
#endif
}

bool try_evolve_level_host_free([[maybe_unused]] TopGridData *MetaData,
                                [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
                                [[maybe_unused]] int level, [[maybe_unused]] Real dtLevelAbove) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!graphs_enabled() || MetaData == nullptr || LevelArray == nullptr || level <= 0 ||
      CheckpointRestart == TRUE || dtLevelAbove <= Real(0.0)) {
    return false;
  }
  if (!global_host_free_controller().is_active_at(level)) {
    return false;
  }

  std::lock_guard<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  if (st.pure_ppm_active_l_crit != level) {
    return false;
  }
  const int l_crit = global_host_free_controller().current_l_crit();
  const int l_max = global_host_free_controller().current_l_max();
  if (l_crit != level || l_max < l_crit || l_max >= kMaxGraphHierarchyDepth) {
    return false;
  }
  // Re-verify zero blockers across `[l_crit..l_max]` before launching.
  for (int l = l_crit; l <= l_max; ++l) {
    if (st.level_blockers[l] != kHfBlockNone || LevelArray[l] == nullptr) {
      return false;
    }
  }

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }
  if (!st.engine_init) {
    st.engine_init = st.engine.init(be, /*load_ppm=*/true);
    if (!st.engine_init) {
      return false;
    }
  }

  const int n_levels = l_max - l_crit + 1;
  if (!st.engine.is_epoch_valid(l_crit, l_max, st.topology_epoch)) {
    st.release_epoch();
    SubtreeEpochBuildSpec spec{};
    spec.l_crit = l_crit;
    spec.l_max = l_max;
    spec.burst_ticks = std::max(1, parse_env_int("ENZO_HOST_FREE_BURST_TICKS", 16));
    spec.topology_epoch = st.topology_epoch;
    spec.levels.resize(static_cast<std::size_t>(n_levels));
    st.level_stages.resize(static_cast<std::size_t>(n_levels));

    for (int s = 0; s < n_levels; ++s) {
      const int l = l_crit + s;
      auto stage = std::make_unique<LevelGpuStage>();
      std::vector<LevelGridDeviceDesc> h_lg;
      std::vector<enzo::ppm::PpmGridDesc> h_pgd;
      std::vector<std::size_t> h_offs;
      std::vector<Real> h_cw;
      h_offs.push_back(0);
      std::size_t total_cells = 0;

      for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
        grid *g = tmp->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          st.release_epoch();
          return false;
        }
        const int rank = g->GetGridRank();
        const int nf = g->ReturnNumberOfBaryonFields();
        int sz = 1;
        for (int d = 0; d < rank; ++d) {
          sz *= g->GetGridDimension(d);
        }
        g->EnsureOldBaryonSlab(nf, sz);
        g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
        Real *d_b = g->GetDeviceBaryonSlab();
        Real *d_ob = g->GetDeviceOldBaryonSlab();
        if (d_b == nullptr || d_ob == nullptr) {
          st.release_epoch();
          return false;
        }

        int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
        if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
            FAIL) {
          st.release_epoch();
          return false;
        }

        LevelGridDeviceDesc lg{};
        lg.baryon_slab = d_b;
        lg.old_baryon_slab = d_ob;
        lg.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
        lg.old_baryon_stride = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
        lg.rank = rank;
        lg.nfields = nf;
        lg.fb.dens = DensNum;
        lg.fb.te = TENum;
        lg.fb.ge = GENum;
        lg.fb.vel1 = Vel1Num;
        lg.fb.vel2 = Vel2Num;
        lg.fb.vel3 = Vel3Num;
        lg.eos_p.rank = rank;
        lg.eos_p.hydro_method = HydroMethod;
        lg.eos_p.dual_energy = DualEnergyFormalism;
        lg.eos_p.gamma = Gamma;
        lg.eos_p.tiny_val = tiny_number;
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          lg.dims[d] = (d < rank) ? g->GetGridDimension(d) : 1;
          lg.start[d] = (d < rank) ? g->GetGridStartIndex(d) : 0;
          lg.end[d] = (d < rank) ? g->GetGridEndIndex(d) : 0;
          lg.dx[d] = (d < rank) ? static_cast<Real>(g->GetCellWidthSafe(d)) : Real(1.0);
        }
        h_lg.push_back(lg);

        enzo::ppm::PpmGridDesc pgd{};
        pgd.baryon_slab = d_b;
        pgd.baryon_stride = lg.baryon_stride;
        pgd.cell_offset = total_cells;
        pgd.total_cells = static_cast<std::size_t>(sz);
        pgd.rank = rank;
        pgd.gravity_on = 0;
        pgd.ncolors = 0;
        pgd.fb = lg.fb;
        pgd.eos_p = lg.eos_p;
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          pgd.dims[d] = lg.dims[d];
          pgd.start[d] = lg.start[d];
          pgd.end[d] = lg.end[d];
          pgd.active[d] = (d < rank && lg.end[d] > lg.start[d]) ? 1 : 0;
          pgd.uniform_dx[d] = 1;
          pgd.cw_offset[d] = h_cw.size();
          h_cw.insert(h_cw.end(), static_cast<std::size_t>(std::max(1, lg.dims[d])), lg.dx[d]);
        }
        h_pgd.push_back(pgd);
        total_cells += static_cast<std::size_t>(sz);
        h_offs.push_back(total_cells);
        stage->grids.push_back(g);
      }

      if (h_lg.empty() || total_cells == 0) {
        st.release_epoch();
        return false;
      }

      enzo::ppm::PpmSweepParams bsp{};
      bsp.gamma = Gamma;
      bsp.eta1 = DualEnergyFormalismEta1;
      bsp.eta2 = DualEnergyFormalismEta2;
      bsp.small_rho = tiny_number;
      bsp.tiny_val = tiny_number;
      bsp.min_pressure = tiny_number;
      bsp.rank = h_lg[0].rank;
      bsp.dual_energy = DualEnergyFormalism;
      bsp.gravity_on = 0;
      bsp.pressure_free = PressureFree;
      bsp.ppm_diffusion = MetaData->PPMDiffusionParameter;
      bsp.ppm_flattening = MetaData->PPMFlatteningParameter;
      bsp.ppm_steepening = MetaData->PPMSteepeningParameter;
      bsp.riemann_solver = RiemannSolver;
      bsp.riemann_fallback = RiemannSolverFallback;
      bsp.reconstruction_method = ReconstructionMethod;
      bsp.problem_type = ProblemType;

      auto build_toffs = [&](int dir, int lo, int hi, int tile) {
        return enzo::batch::build_tile_offsets(
            h_pgd.size(),
            [&](std::size_t gi) -> std::int32_t {
              const auto b = enzo::ppm::ppm_sweep_subbox(h_pgd[gi], dir, -1, -1, lo, hi);
              return b.sz[0] * b.sz[1] * b.sz[2];
            },
            tile);
      };

      std::vector<std::int32_t> h_pad1[MAX_DIMENSION], h_if128[MAX_DIMENSION],
          h_s5[MAX_DIMENSION], h_s6[MAX_DIMENSION];
      for (int d = 0; d < bsp.rank; ++d) {
        h_pad1[d] = build_toffs(d, -1, 1, 256);
        h_if128[d] = build_toffs(d, 0, 1, 128);
        h_s5[d] = build_toffs(d, -3, 3, 128);
        if (bsp.dual_energy == 1) {
          h_s6[d] = build_toffs(d, -3, 3, 256);
        }
      }

      stage->ws_bytes =
          static_cast<std::size_t>(enzo::ppm::kWsTotalFields) * total_cells * sizeof(Real);
      stage->d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(stage->ws_bytes));
      if (stage->d_ws == nullptr) {
        st.release_epoch();
        return false;
      }

      auto &pk = stage->pack.emplace();
      const auto sl_lg = pk.reserve(h_lg);
      const auto sl_wg = pk.reserve<Real>(h_lg.size() * 256u);
      const auto sl_gdt = pk.reserve<Real>(h_lg.size());
      const auto sl_pgd = pk.reserve(h_pgd);
      const auto sl_offs = pk.reserve(h_offs);
      const auto sl_cw = pk.reserve(h_cw);
      const auto sl_bsp = pk.reserve<enzo::ppm::PpmSweepParams>(1);
      enzo::staging::Slice<std::int32_t> sl_pad1[MAX_DIMENSION]{}, sl_if128[MAX_DIMENSION]{},
          sl_s5[MAX_DIMENSION]{}, sl_s6[MAX_DIMENSION]{};
      for (int d = 0; d < bsp.rank; ++d) {
        sl_pad1[d] = pk.reserve(h_pad1[d]);
        sl_if128[d] = pk.reserve(h_if128[d]);
        sl_s5[d] = pk.reserve(h_s5[d]);
        if (!h_s6[d].empty()) {
          sl_s6[d] = pk.reserve(h_s6[d]);
        }
      }
      pk.allocate();
      pk.copy_in(sl_lg, h_lg);
      pk.zero_in(sl_wg);
      pk.zero_in(sl_gdt);
      pk.copy_in(sl_pgd, h_pgd);
      pk.copy_in(sl_offs, h_offs);
      pk.copy_in(sl_cw, h_cw);
      pk.copy_in_scalar(sl_bsp, bsp);
      for (int d = 0; d < bsp.rank; ++d) {
        pk.copy_in(sl_pad1[d], h_pad1[d]);
        pk.copy_in(sl_if128[d], h_if128[d]);
        pk.copy_in(sl_s5[d], h_s5[d]);
        if (!sl_s6[d].empty()) {
          pk.copy_in(sl_s6[d], h_s6[d]);
        }
      }
      pk.upload(0, enzo::target::FieldGroupIndex::kCount);

      LevelStepGraphInputs lin{};
      lin.level = l;
      lin.d_grids = pk.device_ptr(sl_lg);
      lin.ng = static_cast<int>(h_lg.size());
      lin.d_wg_scr = pk.device_ptr(sl_wg);
      lin.d_grid_dt = pk.device_ptr(sl_gdt);
      lin.enable_copy_old = true;
      lin.enable_accel = false;
      lin.enable_comoving = false;
      lin.ppm.enabled = true;
      lin.ppm.base_sp = bsp;
      lin.ppm.d_descs = pk.device_ptr(sl_pgd);
      lin.ppm.d_offs = pk.device_ptr(sl_offs);
      lin.ppm.d_cw = pk.device_ptr(sl_cw);
      lin.ppm.d_ws = stage->d_ws;
      lin.ppm.d_base_sp = pk.device_ptr(sl_bsp);
      lin.ppm.ng = lin.ng;
      lin.ppm.total_cells = total_cells;
      lin.ppm.max_rank = bsp.rank;
      lin.ppm.ixyz = LevelCycleCount[l] % std::max(1, bsp.rank);
      for (int d = 0; d < bsp.rank; ++d) {
        lin.ppm.d_pad1_256[d] = pk.device_ptr(sl_pad1[d]);
        lin.ppm.n_pad1_256[d] = h_pad1[d].back();
        lin.ppm.d_iface_128[d] = pk.device_ptr(sl_if128[d]);
        lin.ppm.n_iface_128[d] = h_if128[d].back();
        lin.ppm.d_s5_128[d] = pk.device_ptr(sl_s5[d]);
        lin.ppm.n_s5_128[d] = h_s5[d].back();
        if (!sl_s6[d].empty()) {
          lin.ppm.d_s6_256[d] = pk.device_ptr(sl_s6[d]);
          lin.ppm.n_s6_256[d] = h_s6[d].back();
        }
        lin.ppm.all_unif_dir[d] = true;
        lin.ppm.any_active_dir[d] = true;
      }

      stage->inputs = lin;
      spec.levels[static_cast<std::size_t>(s)] = lin;
      st.level_stages[static_cast<std::size_t>(s)] = std::move(stage);
    }

    if (!st.engine.build_epoch(spec)) {
      st.release_epoch();
      return false;
    }
    ++st.summary.epochs_built;
  }

  const Coord t0 = LevelArray[l_crit]->GridData->ReturnTime();
  DeviceSubtreeState io_state{};
  init_subtree_state(io_state, l_crit, l_max, t0, static_cast<Coord>(dtLevelAbove),
                     MetaData->CourantSafetyNumber, Gamma, DualEnergyFormalism);
  io_state.hydro_method = HydroMethod;
  io_state.stop_time = MetaData->StopTime;
  for (int l = l_crit; l <= l_max; ++l) {
    io_state.level_cycle_count[l] = LevelCycleCount[l];
    io_state.steps_since_rebuild[l] = StepsSinceRebuildHierarchy[l];
    io_state.rebuild_cycle_skip[l] = std::max(1, RebuildHierarchyCycleSkip[l]);
    io_state.ppm_ixyz[l] = LevelCycleCount[l] % 3;
    io_state.grid_count[l] = st.level_ng[l];
    io_state.has_finer[l] = (l < l_max) ? 1 : 0;
  }

  const SubtreeRunResult res = st.engine.run_until_bailout(io_state, /*max_launches=*/64);
  st.summary.last_bailout_mask = res.bailout_mask;
  if (!res.ok || (res.bailout_mask != kBailoutDone)) {
    ++st.summary.subtrees_bailed;
    return false;
  }

  // Synchronize updated level clocks & cycle counters back to host Grid objects.
  for (int s = 0; s < n_levels; ++s) {
    const int l = l_crit + s;
    LevelCycleCount[l] = io_state.level_cycle_count[l];
    StepsSinceRebuildHierarchy[l] = io_state.steps_since_rebuild[l];
    for (grid *g : st.level_stages[static_cast<std::size_t>(s)]->grids) {
      g->SetTime(io_state.time[l]);
      g->SetTimeStep(static_cast<Real>(io_state.dt[l]));
    }
  }
  MetaData->SubcycleNumber += res.subcycles_executed;
  dtThisLevelSoFar[level] = dtLevelAbove;
  ++st.summary.subtrees_completed;
  st.summary.subcycles_gpu += static_cast<std::uint64_t>(res.subcycles_executed);
  return true;
#endif
}

#if defined(ENZO_GPU_GRAPHS)
namespace {

bool can_skip_star_feedback_on_level(LevelHierarchyEntry *LevelArray[], int level, Coord t_start,
                                     Coord t_end, std::uint32_t &mask_out) {
  if (!(StarParticleCreation || StarParticleFeedback) || G_TotalNumberOfStars <= 0) {
    return true;
  }
  if (STARMAKE_METHOD(SINK_PARTICLE) || STARMAKE_METHOD(MBH_PARTICLE) || MBHFeedback != 0 ||
      MBHAccretion > 0 || StarFormationOncePerRootGridTimeStep) {
    mask_out |= 1u << 0;
    return false;
  }
  auto &table = enzo::particles::RankStarTable::instance();
  if (table.global_summary_dirty()) {
    if (enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false) ==
        FAIL) {
      mask_out |= 1u << 1;
      return false;
    }
  }
  if (NextParticleID != table.last_merge_checked_next_id()) {
    mask_out |= 1u << 1;
    return false;
  }
  const auto &fs = table.ensure_fast_summary();
  if (fs.any_accrete_any_level || fs.any_accrete_finest || fs.any_finalize_step6 ||
      fs.any_dirty_to_particle) {
    if (fs.any_accrete_any_level) mask_out |= 1u << 3;
    if (fs.any_accrete_finest) mask_out |= 1u << 4;
    if (fs.any_finalize_step6) mask_out |= 1u << 5;
    if (fs.any_dirty_to_particle) mask_out |= 1u << 6;
    return false;
  }
  if (level >= 0 && level < 64 &&
      ((fs.normal_star_level_mask & (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u)) {
    mask_out |= 1u << 8;
    return false;
  }

  Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
  if (GetUnits(&du, &lu, &tu, &time_u, &vu, t_start) == FAIL) {
    mask_out |= 1u << 9;
    return false;
  }
  const double inv_myr_d = static_cast<double>(time_u) / Myr_s;
  const double sn_start_dt = static_cast<double>(enzo::star::kStarClusterSNeStartMyr) / inv_myr_d;
  const double sn_end_dt = static_cast<double>(enzo::star::kStarClusterSNeEndMyr) / inv_myr_d;
  const double inv_lu = (static_cast<double>(lu) > 0.0) ? (1.0 / static_cast<double>(lu)) : 1.0;
  const double r_cl = static_cast<double>(StarClusterSNRadius) * pc_cm * inv_lu;
  const double r_sn = static_cast<double>(PopIIISupernovaRadius) * pc_cm * inv_lu;
  const Coord check_r = static_cast<Coord>(std::max({r_cl, r_sn, 1.0e-7}));
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  bool aabb_ready = false;

  for (const auto &rec : table.records()) {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (rec.indiv_sidecar_idx >= 0 ||
        !(abs_t == PopII || abs_t == PopIII || abs_t == BlackHole || abs_t == SimpleSource ||
          abs_t == PopIII_CF)) {
      mask_out |= 1u << 2;
      return false;
    }
    // Any star living directly on `level` needs host star lifecycle checks.
    if (rec.level == level) {
      if (rec.type < 0) {
        mask_out |= 1u << 10;
        return false;
      }
      const Coord t_dead = static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime);
      if (t_end >= t_dead) {
        mask_out |= 1u << 7;
        return false;
      }
      if (rec.feedback_flag != NO_FEEDBACK && rec.feedback_flag != DEATH &&
          rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
        mask_out |= 1u << 10;
        return false;
      }
      if (abs_t == PopII && !StarClusterUnresolvedModel) {
        const Coord t_s = static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt);
        const Coord t_e = static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt);
        if ((t_end > t_s && t_start < t_e)) {
          mask_out |= 1u << 10;
          return false;
        }
      }
      continue;
    }
    // Stars on coarser levels only affect `level` if their feedback/formation sphere is
    // contained in `level` (SphereContained(level) in StarParticleAddFeedback).
    const bool may_have_fb =
        (rec.type < 0) ||
        (rec.feedback_flag != NO_FEEDBACK && rec.feedback_flag != DEATH &&
         rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) ||
        (abs_t == PopII && !StarClusterUnresolvedModel &&
         t_end > static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt) &&
         t_start < static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt)) ||
        (abs_t == PopIII && rec.feedback_flag != DEATH &&
         rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE &&
         t_end >= static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime));
    if (may_have_fb) {
      if (!aabb_ready) {
        aabb.ensure_built(LevelArray, level, level);
        aabb_ready = true;
      }
      if (aabb.sphere_contained(level, rec.pos, static_cast<Real>(check_r))) {
        mask_out |= 1u << 11;
        return false;
      }
    }
  }
  return true;
}

bool leaf_epoch_pointers_match(const HfLeafEpoch &ep, HierarchyEntry *Grids[],
                               const std::vector<int> &hydro_order, int ng, int level,
                               const CflCacheSnap &cfl, const MgCacheSnap &mg,
                               const PpmCacheSnap &ppm, const SbcParentCacheSnap &sbc_par,
                               const SbcParentCacheSnap &sab_par) noexcept {
  if (!ep.valid || ep.level != level || ep.ng != ng) {
    return false;
  }
  const std::uint64_t lg = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t pg = enzo::device_pool::level_epoch_cache_generation(level - 1);
  const std::uint64_t se = GetLevelSiblingEpoch(level);
  auto &pstore = enzo::particles::RankParticleStore::instance();
  const std::uint64_t ph = GetHierarchySiblingEpoch();
  const std::uint64_t pl = pstore.is_initialized() ? pstore.grid_layout_epoch() : 0u;
  if (ep.lvl_gen != lg || ep.par_gen != pg || ep.sib_ep != se || ep.part_hier_ep != ph ||
      ep.part_layout_ep != pl || ep.first_grid != Grids[0]->GridData ||
      ep.first_grid_id != Grids[0]->GridData->GetGridInstanceID() ||
      ep.cfl_d_descs != cfl.d_descs || ep.mg_d_ctrl != mg.d_ctrl ||
      ep.ppm_d_descs != ppm.d_descs || ep.sbc_d_subs != sbc_par.d_subs ||
      ep.sab_d_subs != sab_par.d_subs) {
    return false;
  }
  if (static_cast<int>(ep.bound_baryon_slabs.size()) != ng) {
    return false;
  }
  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    grid *g = Grids[g1]->GridData;
    grid *par = (Grids[g1]->ParentGrid != nullptr) ? Grids[g1]->ParentGrid->GridData : nullptr;
    if (g == nullptr || par == nullptr) {
      return false;
    }
    if (g->GetDeviceBaryonSlab() != ep.bound_baryon_slabs[static_cast<std::size_t>(li)]) {
      return false;
    }
    const fluxes *bf = g->ReturnBoundaryFluxesPtr();
    const Real *bf_d = (bf != nullptr) ? bf->FluxDeviceSlab : nullptr;
    if (bf_d != ep.bound_flux_dsts[static_cast<std::size_t>(li)]) {
      return false;
    }
    if (par->GetDeviceBaryonSlab() != ep.bound_parent_new[static_cast<std::size_t>(li)] ||
        par->GetDeviceOldBaryonSlab() != ep.bound_parent_old[static_cast<std::size_t>(li)]) {
      return false;
    }
    if (SelfGravity &&
        (par->GetDeviceAccelSlab() != ep.bound_parent_acc_new[static_cast<std::size_t>(li)] ||
         (ep.bound_parent_acc_old[static_cast<std::size_t>(li)] != nullptr &&
          par->GetDeviceOldAccelSlab() != ep.bound_parent_acc_old[static_cast<std::size_t>(li)]))) {
      return false;
    }
  }
  return true;
}

bool build_full_physics_leaf_epoch(GpuGraphBackend *be, const HfLeafKernelTable &kt,
                                   HfLeafEpoch &ep, TopGridData *MetaData, HierarchyEntry *Grids[],
                                   const std::vector<int> &hydro_order, int ng, int level,
                                   const CflCacheSnap &cfl, const DepPartCacheSnap &dep,
                                   const PdfCachesSnap &pdf, const MgCacheSnap &mg,
                                   const GravAccelCacheSnap &grav,
                                   const SbcParentCacheSnap &sab_par,
                                   const SibHaloCacheSnap &sab_sib, const PpmCacheSnap &ppm,
                                   const StarFilterCacheSnap &star_filt,
                                   const SbcParentCacheSnap &sbc_par,
                                   const SibHaloCacheSnap &sbc_sib) {
  ep.release();
  ep.be = be;

  grid *fg = Grids[0]->GridData;
  grid *fg_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg == nullptr || fg_par == nullptr) {
    return false;
  }

  // Validate required physics modes for the full-physics leaf burst.
  const bool use_cool = (MultiSpecies && RadiativeCooling && !GadgetEquilibriumCooling);
  const enzo::cooling::RateCoolTableView *d_cool_tv =
      use_cool ? get_cached_rate_cool_device_tv() : nullptr;
  if (use_cool && d_cool_tv == nullptr) {
    return false;
  }
  if (ComovingCoordinates &&
      (CosmologyTableLoga == nullptr || CosmologyTableLogt == nullptr ||
       CosmologyTableNumberOfBins < 2)) {
    return false;
  }

  // Particle store slice info for this level.
  auto &pstore = enzo::particles::RankParticleStore::instance();
  int part_lvl_beg = 0;
  int part_lvl_cnt = 0;
  int part_g_first = 0;
  int part_num_lvl_grids = 0;
  enzo::particles::RankParticleSoAView pview{};
  if (pstore.is_initialized()) {
    const auto hv = pstore.host_view();
    part_lvl_beg = hv.level_offsets[level];
    part_lvl_cnt = hv.level_offsets[level + 1] - part_lvl_beg;
    part_g_first = pstore.level_first_grid(level);
    part_num_lvl_grids = std::max(0, pstore.level_first_grid(level + 1) - part_g_first);
    if (part_lvl_cnt > 0) {
      pstore.require_level_on_device(level, enzo::target::AccessMode::kReadWrite);
      if (SelfGravity) {
        pstore.ensure_accel_capacity(/*include_pot=*/false, /*on_device=*/true);
        pstore.require_accel_level_on_device(level, enzo::target::AccessMode::kReadWrite);
      }
      pview = pstore.device_view();
      if (pview.pos[0] == nullptr || pview.vel[0] == nullptr || pview.mass == nullptr ||
          pview.type == nullptr || pview.local_grid_idx == nullptr ||
          (SelfGravity &&
           (pview.acc[0] == nullptr || pview.acc[1] == nullptr || pview.acc[2] == nullptr))) {
        ep.release();
        return false;
      }
    } else if (dep.valid && dep.n_dep_particles > 0) {
      ep.release();
      return false;
    }
  }

  // 1. Build CflScalarParams matching Grid_ComputeTimeStep.C identically.
  const FLOAT t0 = fg->ReturnTime();
  Real du0 = 1, lu0 = 1, tu0 = 1, timeu0 = 1, vu0 = 1;
  if (GetUnits(&du0, &lu0, &tu0, &timeu0, &vu0, t0) == FAIL) {
    return false;
  }
  int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
  int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
  if (fg->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                     B2Num, B3Num, PhiNum, CRNum) == FAIL) {
    return false;
  }
  int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
  int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
  if (MultiSpecies > 1) {
    if (fg->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                  H2IINum, DINum, DIINum, HDINum) == FAIL) {
      return false;
    }
  }
  int rp0 = -1, rp1 = -1, rp2 = -1;
  bool check_rpres = false;
#ifdef TRANSFER
  if (RadiationPressure && RadiativeTransfer) {
    if (fg->IdentifyRadiationPressureFields(rp0, rp1, rp2) == FAIL) {
      return false;
    }
    check_rpres = (rp0 >= 0);
  }
#endif
  enzo::cfl::CflScalarParams cfl_sp{};
  cfl_sp.dens_f = DensNum;
  cfl_sp.ge_f = GENum;
  cfl_sp.v1_f = Vel1Num;
  cfl_sp.v2_f = Vel2Num;
  cfl_sp.v3_f = Vel3Num;
  cfl_sp.te_f = TENum;
  cfl_sp.de_f = DeNum;
  cfl_sp.hi_f = HINum;
  cfl_sp.hii_f = HIINum;
  cfl_sp.hei_f = HeINum;
  cfl_sp.heii_f = HeIINum;
  cfl_sp.heiii_f = HeIIINum;
  cfl_sp.h2i_f = H2INum;
  cfl_sp.h2ii_f = H2IINum;
  cfl_sp.rp0 = rp0;
  cfl_sp.rp1 = rp1;
  cfl_sp.rp2 = rp2;
  cfl_sp.max_vi = 3;
  cfl_sp.is_hd_rk = 0;
  cfl_sp.use_de = (DualEnergyFormalism != 0) ? 1 : 0;
  cfl_sp.use_h2_gamma =
      (MultiSpecies > 1 && enzo::abs(Gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon) ? 1 : 0;
  cfl_sp.have_h2_fields = (DeNum >= 0 && HINum >= 0 && HIINum >= 0 && HeINum >= 0 &&
                           HeIINum >= 0 && HeIIINum >= 0 && H2INum >= 0 && H2IINum >= 0)
                              ? 1
                              : 0;
  cfl_sp.check_rpres = check_rpres ? 1 : 0;
  cfl_sp.temp_units_v = tu0;
  cfl_sp.min_sup_v = Real(0.0);
  cfl_sp.gamma_v = Gamma;
  cfl_sp.gm1_v = Gamma - Real(1.0);
  cfl_sp.gm1_rk = enzo::max(Gamma - Real(1.0), static_cast<Real>(tiny_number));
  cfl_sp.afloat = Real(1.0);
  cfl_sp.vgx = GridVelocity[0];
  cfl_sp.vgy = GridVelocity[1];
  cfl_sp.vgz = GridVelocity[2];
  cfl_sp.cfl = enzo::rk::effective_rk_cfl(MetaData->CourantSafetyNumber, false, TimeStepping);
  cfl_sp.tiny_v = static_cast<Real>(tiny_number);
  cfl_sp.huge_v = static_cast<Real>(huge_number);

  // 2. Build MG unscaled RHS constants (GravitationalConstant * inv_vol * gmf_cs^2) in HydroOrder.
  std::vector<Real> h_mg_rhs_base;
  if (SelfGravity && mg.has_rhs_scales && mg.num_patches == ng) {
    h_mg_rhs_base.resize(static_cast<std::size_t>(ng), Real(0.0));
    for (int li = 0; li < ng; ++li) {
      grid *g = Grids[hydro_order[static_cast<std::size_t>(li)]]->GridData;
      const FLOAT gcs = g->ReturnGravitatingMassFieldCellSize();
      const int rank = g->GetGridRank();
      double inv_vol = 1.0;
      for (int d = 0; d < rank; ++d) {
        inv_vol *= static_cast<double>(g->ReturnGravitatingMassFieldDimension(d) - 1);
      }
      h_mg_rhs_base[static_cast<std::size_t>(li)] =
          static_cast<Real>(static_cast<double>(GravitationalConstant) * inv_vol *
                            static_cast<double>(gcs) * static_cast<double>(gcs));
    }
  }

  // 3. Build particle acceleration CIC gather descriptors (indexed by local_grid_idx - g_first).
  std::vector<enzo::part_dev::AccGatherGridDescPOD> h_acc_gather;
  if (SelfGravity && part_lvl_cnt > 0 && part_num_lvl_grids > 0) {
    h_acc_gather.resize(static_cast<std::size_t>(part_num_lvl_grids));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const int rel = g->GetParticleStoreLocalGridIdx() - part_g_first;
      if (rel < 0 || rel >= part_num_lvl_grids) {
        return false;
      }
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      auto &gd = h_acc_gather[static_cast<std::size_t>(rel)];
      gd.ax_f = g->GetDeviceAccelerationField(0);
      gd.ay_f = g->GetDeviceAccelerationField(1);
      gd.az_f = g->GetDeviceAccelerationField(2);
      if (gd.ax_f == nullptr || gd.ay_f == nullptr || gd.az_f == nullptr) {
        return false;
      }
      gd.le0 = g->GetCellLeftEdge(0, 0);
      gd.le1 = g->GetCellLeftEdge(1, 0);
      gd.le2 = g->GetCellLeftEdge(2, 0);
      gd.inv_dx = FLOAT(1.0) / g->ReturnGravitatingMassFieldCellSize();
      gd.half_coef = Real(0.0);
      gd.dim0 = g->GetGridDimension(0);
      gd.dim1 = g->GetGridDimension(1);
      gd.dim2 = g->GetGridDimension(2);
      gd.rank = 3;
      gd.valid = 1;
    }
  }

  // 4. Build PPM unscaled cell widths (in HydroOrder) & persistent exterior subflux arena.
  std::vector<Real> h_cw_base;
  h_cw_base.reserve(static_cast<std::size_t>(ppm.cw_count));
  std::vector<std::size_t> sf_elem_offsets(static_cast<std::size_t>(ng), 0u);
  std::vector<std::size_t> sf_elem_counts(static_cast<std::size_t>(ng), 0u);
  std::size_t total_sf_elems = 0;

  ep.bound_baryon_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_flux_dsts.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_new.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_old.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_acc_new.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_acc_old.resize(static_cast<std::size_t>(ng), nullptr);

  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    grid *g = Grids[g1]->GridData;
    grid *par = Grids[g1]->ParentGrid->GridData;
    ep.bound_baryon_slabs[static_cast<std::size_t>(li)] = g->GetDeviceBaryonSlab();
    ep.bound_parent_new[static_cast<std::size_t>(li)] = par->GetDeviceBaryonSlab();
    ep.bound_parent_old[static_cast<std::size_t>(li)] = par->GetDeviceOldBaryonSlab();
    if (SelfGravity) {
      ep.bound_parent_acc_new[static_cast<std::size_t>(li)] = par->GetDeviceAccelSlab();
      ep.bound_parent_acc_old[static_cast<std::size_t>(li)] = par->GetDeviceOldAccelSlab();
    }
    for (int d = 0; d < 3; ++d) {
      const int dn = g->GetGridDimension(d);
      const Real cw = static_cast<Real>(g->GetCellWidthSafe(d));
      for (int i = 0; i < dn; ++i) {
        h_cw_base.push_back(cw);
      }
    }
    fluxes *bf = g->ReturnBoundaryFluxesPtr();
    if (FluxCorrection && bf != nullptr) {
      RequireFluxesOnDevice(bf, g->GetGridRank(), g->ReturnNumberOfBaryonFields(),
                            enzo::target::AccessMode::kReadWrite);
      if (bf->FluxDeviceSlab == nullptr || bf->FluxTotalElems == 0) {
        return false;
      }
      ep.bound_flux_dsts[static_cast<std::size_t>(li)] = bf->FluxDeviceSlab;
      sf_elem_offsets[static_cast<std::size_t>(li)] = total_sf_elems;
      sf_elem_counts[static_cast<std::size_t>(li)] = bf->FluxTotalElems;
      total_sf_elems += enzo::target::align_up_elements(bf->FluxTotalElems, sizeof(Real));
    }
  }
  if (static_cast<std::int32_t>(h_cw_base.size()) != ppm.cw_count) {
    return false;
  }

  if (total_sf_elems > 0) {
    ep.subflux_arena_bytes = enzo::target::align_up_bytes(total_sf_elems * sizeof(Real));
    ep.d_subflux_arena = enzo::device_pool::alloc_device_slab(ep.subflux_arena_bytes);
    if (ep.d_subflux_arena == nullptr) {
      ep.release();
      return false;
    }
  }
  auto *d_sf_base = static_cast<Real *>(ep.d_subflux_arena);

  std::vector<enzo::pdf::ZeroSlabDesc> h_sf_zero;
  std::vector<std::size_t> h_sf_zero_offs;
  std::vector<enzo::pdf::FluxAddDesc> h_flux_add;
  std::vector<std::int32_t> h_flux_add_toffs;
  h_sf_zero_offs.push_back(0);
  h_flux_add_toffs.push_back(0);
  if (total_sf_elems > 0) {
    for (int li = 0; li < ng; ++li) {
      const std::size_t cnt = sf_elem_counts[static_cast<std::size_t>(li)];
      if (cnt == 0) {
        continue;
      }
      Real *d_src = d_sf_base + sf_elem_offsets[static_cast<std::size_t>(li)];
      const int g1 = hydro_order[static_cast<std::size_t>(li)];
      Real *d_dst = Grids[g1]->GridData->ReturnBoundaryFluxesPtr()->FluxDeviceSlab;
      h_sf_zero.push_back(enzo::pdf::ZeroSlabDesc{d_src, cnt});
      h_sf_zero_offs.push_back(h_sf_zero_offs.back() + cnt);
      h_flux_add.push_back(enzo::pdf::FluxAddDesc{d_dst, d_src, static_cast<int>(cnt)});
      enzo::batch::append_tile_offset(h_flux_add_toffs, static_cast<std::int64_t>(cnt), 256);
    }
  }

  // Clone PPM subfaces with d_flux_slab redirected to our persistent d_subflux_arena.
  std::vector<enzo::ppm::PpmSubgridFaceDesc> h_sf[3];
  bool has_subfaces = false;
  for (int d = 0; d < 3; ++d) {
    h_sf[d] = ppm.h_subfaces[d];
    for (auto &sf : h_sf[d]) {
      if (sf.grid_idx < 0 || sf.grid_idx >= ng || d_sf_base == nullptr) {
        ep.release();
        return false;
      }
      sf.d_flux_slab = d_sf_base + sf_elem_offsets[static_cast<std::size_t>(sf.grid_idx)];
      has_subfaces = true;
    }
  }

  // 5. Build RateCoolBatchItems + CloudyGridCache + tile offsets + stiff queue.
  std::vector<enzo::cooling::RateCoolBatchItem> h_cool_items;
  std::vector<std::int32_t> h_cool_toffs;
  enzo::cooling::CloudyGridCache h_cool_gc{};
  int cool_rslot = 0;
  std::size_t cool_tot_act = 0;
  if (use_cool) {
    const enzo::cooling::RateCoolTableView tv_host = enzo::cooling::get_table_view(false);
    if (tv_host.cl_rank == 3) {
      cool_rslot = 1;
    } else if (tv_host.cl_rank == 4) {
      cool_rslot = 2;
    } else if (tv_host.cl_rank == 5) {
      cool_rslot = 3;
    }
    FLOAT a_init = 1.0, dadt_init = 0.0;
    Real a_units = Real(1.0);
    if (ComovingCoordinates) {
      CosmologyComputeExpansionFactor(t0, &a_init, &dadt_init);
      a_units = Real(1.0) / Real(1.0 + InitialRedshift);
    }
    if (RadiationFieldType != 0) {
      RadiationFieldCalculateRates(t0);
    }
    const int addRT = (RadiativeTransfer || RadiativeTransferFLD) ? 1 : 0;
    const int rt_coupled = (RadiativeTransferFLD && !RadiativeTransfer)
                               ? 0
                               : RadiativeTransferCoupledRateSolver;
    int kphHI = -1, gammaN = -1, kphHeI = -1, kphHeII = -1, kdissH2I_n = -1, kphHM = -1,
        kdissH2II_n = -1;
    fg->IdentifyRadiativeTransferFields(kphHI, gammaN, kphHeI, kphHeII, kdissH2I_n, kphHM,
                                        kdissH2II_n);
    int sn_c = -1, met_n = -1, met_ia = -1, met_ii = -1, mbh_c = -1, g1_c = -1, g2_c = -1;
    fg->IdentifyColourFields(sn_c, met_n, met_ia, met_ii, mbh_c, g1_c, g2_c);
    const int use_mhd_i = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
    const double hi_sh_b =
        static_cast<double>(RadiationData.HIAveragePhotoHeatingCrossSection) * static_cast<double>(lu0);
    const double hei_sh_b =
        static_cast<double>(RadiationData.HeIAveragePhotoHeatingCrossSection) * static_cast<double>(lu0);
    const double heii_sh_b =
        static_cast<double>(RadiationData.HeIIAveragePhotoHeatingCrossSection) * static_cast<double>(lu0);
    h_cool_toffs.push_back(0);
    h_cool_items.reserve(static_cast<std::size_t>(ng));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      int dims[3] = {g->GetGridDimension(0), g->GetGridDimension(1), g->GetGridDimension(2)};
      int st_i[3] = {g->GetGridStartIndex(0), g->GetGridStartIndex(1), g->GetGridStartIndex(2)};
      int en_i[3] = {g->GetGridEndIndex(0), g->GetGridEndIndex(1), g->GetGridEndIndex(2)};
      const Real dx_c = static_cast<Real>(g->GetCellWidthSafe(0));
      enzo::cooling::RateCoolBatchItem it{};
      it.bslab = g->GetDeviceBaryonSlab();
      it.fstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      it.fidx.dens = DensNum;
      it.fidx.te = TENum;
      it.fidx.ge = GENum;
      it.fidx.vel1 = Vel1Num;
      it.fidx.vel2 = Vel2Num;
      it.fidx.vel3 = Vel3Num;
      it.fidx.de = DeNum;
      it.fidx.hi = HINum;
      it.fidx.hii = HIINum;
      it.fidx.hei = HeINum;
      it.fidx.heii = HeIINum;
      it.fidx.heiii = HeIIINum;
      it.fidx.hm = HMNum;
      it.fidx.h2i = H2INum;
      it.fidx.h2ii = H2IINum;
      it.fidx.di = DINum;
      it.fidx.dii = DIINum;
      it.fidx.hdi = HDINum;
      it.fidx.metal = met_n;
      it.fidx.sn_colour = sn_c;
      it.fidx.kphHI = kphHI;
      it.fidx.kphHeI = kphHeI;
      it.fidx.kphHeII = kphHeII;
      it.fidx.kdissH2I = kdissH2I_n;
      it.fidx.photogamma = gammaN;
      it.fidx.pe_heating = -1;
      it.params = enzo::cooling::build_rate_cool_params(
          dims, st_i, en_i, 3, Real(1.0e-6), dx_c, static_cast<Real>(a_init), a_units, du0, lu0,
          tu0, timeu0, MultiSpecies, (met_n >= 0) ? TRUE : FALSE, MetalCooling, H2FormationOnDust,
          DualEnergyFormalism, static_cast<int>(HydroMethod), use_mhd_i, addRT, rt_coupled, FALSE,
          static_cast<Real>(hi_sh_b * static_cast<double>(dx_c)),
          static_cast<Real>(hei_sh_b * static_cast<double>(dx_c)),
          static_cast<Real>(heii_sh_b * static_cast<double>(dx_c)), RadiativeCoolingModel);
      const std::size_t nact = static_cast<std::size_t>(en_i[0] - st_i[0] + 1) *
                               static_cast<std::size_t>(en_i[1] - st_i[1] + 1) *
                               static_cast<std::size_t>(en_i[2] - st_i[2] + 1);
      cool_tot_act += nact;
      enzo::batch::append_tile_offset(h_cool_toffs, static_cast<std::int64_t>(nact), 128);
      h_cool_items.push_back(it);
    }
    if (!h_cool_items.empty()) {
      h_cool_gc = enzo::cooling::rc_init_cloudy_grid_cache(tv_host, h_cool_items[0].params);
    }
    ep.cool_queue_bytes = enzo::target::align_up_bytes(
        std::max<std::size_t>(cool_tot_act, 1u) * sizeof(enzo::cooling::StiffBatchWorkItem));
    ep.d_cool_queue = enzo::device_pool::alloc_device_slab(ep.cool_queue_bytes);
    if (ep.d_cool_queue == nullptr) {
      ep.release();
      return false;
    }
  }

  // 6. Build ComovingGridDesc + tile offsets (ideal EOS + DualEnergy + H2).
  std::vector<enzo::pdf::ComovingGridDesc> h_comov;
  std::vector<std::int32_t> h_comov_toffs;
  if (ComovingCoordinates) {
    h_comov_toffs.push_back(0);
    h_comov.reserve(static_cast<std::size_t>(ng));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const int sz = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
      enzo::pdf::ComovingGridDesc gd{};
      gd.d_b = g->GetDeviceBaryonSlab();
      gd.d_ob = g->GetDeviceOldBaryonSlab();
      gd.fs = static_cast<std::size_t>(g->GetBaryonFieldStride());
      gd.ofs = (gd.d_ob != nullptr) ? static_cast<std::size_t>(g->GetOldBaryonFieldStride()) : 0u;
      gd.ncells = sz;
      gd.rank = 3;
      gd.dens = DensNum;
      gd.te = TENum;
      gd.ge = GENum;
      gd.v1 = Vel1Num;
      gd.v2 = Vel2Num;
      gd.v3 = Vel3Num;
      gd.de = DeNum;
      gd.hi = HINum;
      gd.hii = HIINum;
      gd.hei = HeINum;
      gd.heii = HeIINum;
      gd.heiii = HeIIINum;
      gd.h2i = H2INum;
      gd.h2ii = H2IINum;
      h_comov.push_back(gd);
      enzo::batch::append_tile_offset(h_comov_toffs, static_cast<std::int64_t>(sz), 256);
    }
  }

  // 7. Pack all metadata into ONE persistent StagingPack.
  auto &pk = ep.pack.emplace();
  ep.sl_live = pk.reserve<HfLeafLiveState>(1);
  enzo::staging::Slice<Coord> sl_loga{}, sl_logt{};
  if (ComovingCoordinates) {
    sl_loga = pk.reserve<Coord>(static_cast<std::size_t>(CosmologyTableNumberOfBins));
    sl_logt = pk.reserve<Coord>(static_cast<std::size_t>(CosmologyTableNumberOfBins));
  }
  enzo::staging::Slice<enzo::grav::MgGraphLiveBind> sl_mg_bind{};
  enzo::staging::Slice<Real> sl_mg_rhs_base{};
  if (SelfGravity && mg.valid) {
    sl_mg_bind = pk.reserve<enzo::grav::MgGraphLiveBind>(1);
    if (!h_mg_rhs_base.empty()) {
      sl_mg_rhs_base = pk.reserve(h_mg_rhs_base);
    }
  }
  enzo::staging::Slice<enzo::part_dev::AccGatherGridDescPOD> sl_acc_g{};
  if (!h_acc_gather.empty()) {
    sl_acc_g = pk.reserve(h_acc_gather);
  }
  const auto sl_ppm_bind = pk.reserve<enzo::ppm::PpmGraphLiveBind>(1);
  const auto sl_ppm_perms = pk.reserve<enzo::ppm::PpmGraphLiveBind>(3);
  const auto sl_cw_base = pk.reserve(h_cw_base);
  enzo::staging::Slice<enzo::ppm::PpmSubgridFaceDesc> sl_sf[3]{};
  for (int d = 0; d < 3; ++d) {
    if (!h_sf[d].empty()) {
      sl_sf[d] = pk.reserve(h_sf[d]);
    }
  }
  enzo::staging::Slice<enzo::pdf::ZeroSlabDesc> sl_sf_z{};
  enzo::staging::Slice<std::size_t> sl_sf_zo{};
  enzo::staging::Slice<enzo::pdf::FluxAddDesc> sl_fa{};
  enzo::staging::Slice<std::int32_t> sl_fat{};
  if (!h_sf_zero.empty()) {
    sl_sf_z = pk.reserve(h_sf_zero);
    sl_sf_zo = pk.reserve(h_sf_zero_offs);
    sl_fa = pk.reserve(h_flux_add);
    sl_fat = pk.reserve(h_flux_add_toffs);
  }
  enzo::staging::Slice<enzo::cooling::RateCoolBatchItem> sl_ci{};
  enzo::staging::Slice<enzo::cooling::CloudyGridCache> sl_cgc{};
  enzo::staging::Slice<std::int32_t> sl_ct{};
  enzo::staging::Slice<std::int32_t> sl_scnt{};
  if (use_cool) {
    sl_ci = pk.reserve(h_cool_items);
    sl_cgc = pk.reserve<enzo::cooling::CloudyGridCache>(1);
    sl_ct = pk.reserve(h_cool_toffs);
    sl_scnt = pk.reserve<std::int32_t>(1);
  }
  enzo::staging::Slice<enzo::pdf::ComovingGridDesc> sl_cm{};
  enzo::staging::Slice<std::int32_t> sl_cmt{};
  if (!h_comov.empty()) {
    sl_cm = pk.reserve(h_comov);
    sl_cmt = pk.reserve(h_comov_toffs);
  }

  pk.allocate();

  // Populate slices and build HfLeafLiveState template.
  HfLeafLiveState h_live{};
  if (ComovingCoordinates) {
    pk.copy_in(sl_loga, CosmologyTableLoga, static_cast<std::size_t>(CosmologyTableNumberOfBins));
    pk.copy_in(sl_logt, CosmologyTableLogt, static_cast<std::size_t>(CosmologyTableNumberOfBins));
    h_live.cosmo.d_loga = pk.device_ptr(sl_loga);
    h_live.cosmo.d_logt = pk.device_ptr(sl_logt);
    h_live.cosmo.num_bins = CosmologyTableNumberOfBins;
    h_live.cosmo.comoving_coordinates = 1;
    h_live.cosmo.loga_initial = CosmologyTableLogaInitial;
    h_live.cosmo.loga_final = CosmologyTableLogaFinal;
    h_live.cosmo.omega_matter = OmegaMatterNow;
    h_live.cosmo.omega_lambda = OmegaLambdaNow;
    h_live.cosmo.omega_radiation = OmegaRadiationNow;
    h_live.cosmo.hubble_now = HubbleConstantNow;
    h_live.cosmo.initial_redshift = static_cast<Real>(InitialRedshift);
    h_live.cosmo.box_size = ComovingBoxSize;
    h_live.cosmo.max_expansion_rate = MaxExpansionRate;
    h_live.initial_redshift = static_cast<Real>(InitialRedshift);
    h_live.uaye = Real(1.0) / Real(1.0 + InitialRedshift);
  }
  h_live.cool_comp_coeff = CoolData.comp;
  h_live.time_units_cgs = timeu0;
  h_live.cool_f3 = CoolData.f3;
  h_live.rad_field_redshift = RadiationFieldRedshift;
  h_live.rad_field_type = RadiationFieldType;
  h_live.pop3_od_thresh = PopIIIOverDensityThreshold;
  h_live.sm_od_thresh = StarMakerOverDensityThreshold;
  h_live.has_indiv_star = (STARMAKE_METHOD(INDIVIDUAL_STAR) != 0) ? 1 : 0;
  h_live.has_pop3_or_cl =
      ((STARMAKE_METHOD(POP3_STAR) != 0) || (STARMAKE_METHOD(STAR_CLUSTER) != 0)) ? 1 : 0;
  {
    const bool indiv_div = (enzo::star::GlobalIndividualStarParams().check_velocity_div != 0);
    const bool pop3_div = (StarMakerVelDivCrit != 0);
    const bool req_div = (h_live.has_indiv_star && h_live.has_pop3_or_cl)
                             ? (indiv_div && pop3_div)
                             : (h_live.has_indiv_star ? indiv_div : pop3_div);
    h_live.star_check_div = req_div ? 1 : 0;
  }
  h_live.part_cfl_safety = ParticleCourantSafetyNumber;
  h_live.dx_part[0] = static_cast<Real>(fg->GetCellWidthSafe(0));
  h_live.dx_part[1] = static_cast<Real>(fg->GetCellWidthSafe(1));
  h_live.dx_part[2] = static_cast<Real>(fg->GetCellWidthSafe(2));
  h_live.huge_val = static_cast<Real>(huge_number);
  h_live.tiny_val = static_cast<Real>(tiny_number);

  if (SelfGravity && dep.valid && dep.d_sd != nullptr && dep.num_src_grids > 0) {
    h_live.d_dep_sd = dep.d_sd;
    h_live.n_dep_sd = dep.num_src_grids;
  }
  enzo::grav::MgGraphLiveBind *d_mg_bind = nullptr;
  if (SelfGravity && mg.valid) {
    enzo::grav::MgGraphLiveBind h_mb{};
    h_mb.d_ctrl = mg.d_ctrl;
    h_mb.d_pot_dests = mg.d_pot_dests;
    h_mb.d_pot_overlaps = mg.d_pot_overlaps;
    h_mb.d_shell_tiles = mg.d_shell_tiles;
    h_mb.d_dest_to_patch = mg.d_dest_to_patch;
    h_mb.num_light = mg.num_light;
    h_mb.num_light_shell = mg.num_light_shell;
    h_mb.num_shell_tiles = mg.num_shell_tiles;
    h_mb.skip_final_shell_copy = mg.skip_final_shell_copy ? 1 : 0;
    pk.copy_in_scalar(sl_mg_bind, h_mb);
    d_mg_bind = pk.device_ptr(sl_mg_bind);
    h_live.d_mg_ctrl = mg.d_ctrl;
    if (!sl_mg_rhs_base.empty() && mg.d_rhs_c != nullptr) {
      pk.copy_in(sl_mg_rhs_base, h_mg_rhs_base);
      h_live.d_mg_rhs_c = mg.d_rhs_c;
      h_live.d_mg_rhs_c_base = pk.device_ptr(sl_mg_rhs_base);
      h_live.n_mg_patches = mg.num_patches;
    }
  }
  if (!sl_acc_g.empty()) {
    pk.copy_in(sl_acc_g, h_acc_gather);
    h_live.d_acc_gather = pk.device_ptr(sl_acc_g);
    h_live.n_acc_gather = static_cast<std::int32_t>(h_acc_gather.size());
  }

  // Redirect PPM perm_binds subfaces to our private d_sf[dir].
  enzo::ppm::PpmGraphLiveBind h_perms[3];
  for (int d = 0; d < 3; ++d) {
    if (!sl_sf[d].empty()) {
      pk.copy_in(sl_sf[d], h_sf[d]);
    }
  }
  for (int ixyz = 0; ixyz < 3; ++ixyz) {
    h_perms[ixyz] = ppm.perm_binds[ixyz];
    for (int step = 0; step < 3; ++step) {
      const int dir = h_perms[ixyz].step_dir[step];
      if (dir >= 0 && dir < 3 && !sl_sf[dir].empty()) {
        h_perms[ixyz].d_subfaces[step] = pk.device_ptr(sl_sf[dir]);
      }
    }
  }
  pk.copy_in_scalar(sl_ppm_bind, h_perms[0]);
  pk.copy_in(sl_ppm_perms, h_perms, 3);
  pk.copy_in(sl_cw_base, h_cw_base);
  h_live.d_ppm_bind = pk.device_ptr(sl_ppm_bind);
  h_live.d_ppm_perm_binds = pk.device_ptr(sl_ppm_perms);
  h_live.d_ppm_ctrl = ppm.d_ctrl;
  h_live.d_ppm_cw = ppm.d_cw;
  h_live.d_ppm_cw_base = pk.device_ptr(sl_cw_base);
  h_live.n_ppm_cw = ppm.cw_count;

  if (!sl_sf_z.empty()) {
    pk.copy_in(sl_sf_z, h_sf_zero);
    pk.copy_in(sl_sf_zo, h_sf_zero_offs);
    pk.copy_in(sl_fa, h_flux_add);
    pk.copy_in(sl_fat, h_flux_add_toffs);
    ep.d_flux_add_descs = pk.device_ptr(sl_fa);
    ep.d_flux_add_toffs = pk.device_ptr(sl_fat);
    ep.n_flux_add = static_cast<std::int32_t>(h_flux_add.size());
    ep.flux_add_tiles = h_flux_add_toffs.back();
  }
  if (use_cool) {
    pk.copy_in(sl_ci, h_cool_items);
    pk.copy_in_scalar(sl_cgc, h_cool_gc);
    pk.copy_in(sl_ct, h_cool_toffs);
    pk.zero_in(sl_scnt);
    h_live.d_cool_tv = d_cool_tv;
    h_live.d_cool_items = pk.device_ptr(sl_ci);
    h_live.d_cool_gc = pk.device_ptr(sl_cgc);
    h_live.d_cool_stiff_cnt = pk.device_ptr(sl_scnt);
    h_live.n_cool_items = static_cast<std::int32_t>(h_cool_items.size());
  }
  if (star_filt.valid && star_filt.ntiles > 0) {
    h_live.d_star_flags = star_filt.d_flags;
    h_live.n_star_grids = star_filt.nb;
    ep.d_star_flags = star_filt.d_flags;
    ep.n_star_grids = star_filt.nb;
  }
  if (!sl_cm.empty()) {
    pk.copy_in(sl_cm, h_comov);
    pk.copy_in(sl_cmt, h_comov_toffs);
    h_live.d_comov_descs = pk.device_ptr(sl_cm);
    h_live.n_comov_descs = static_cast<std::int32_t>(h_comov.size());
  }
  if (sab_par.valid) {
    h_live.d_sab_ov_coefs = sab_par.d_ov_coefs;
    h_live.d_sab_err = sab_par.d_err;
  }
  if (sbc_par.valid) {
    h_live.d_sbc_ov_coefs = sbc_par.d_ov_coefs;
    h_live.d_sbc_err = sbc_par.d_err;
  }
  pk.copy_in_scalar(ep.sl_live, h_live);
  pk.upload(0, enzo::target::FieldGroupIndex::kCount);
  ep.h_live_template = h_live;
  ep.d_live = pk.device_ptr(ep.sl_live);

  // 8. Build ONE Tier A CUDA WHILE + sibling IF(step) + IF(tail) command graph.
  GraphHandle root{};
  if (!be->create_graph(root)) {
    ep.release();
    return false;
  }
  CondHandle wh{}, sh{}, th{};
  bool ok = true;
  ok &= be->create_conditional_handle(root, 1u, wh);
  ok &= be->create_conditional_handle(root, 0u, sh);
  ok &= be->create_conditional_handle(root, 0u, th);

  NodeHandle n_while{};
  GraphHandle wbody{};
  if (ok) {
    ok &= be->add_while_node(root, wh, nullptr, 0, n_while, wbody);
  }

  auto add_node = [&](GraphHandle g, const KernelHandle &k, std::uint32_t gx, std::uint32_t bx,
                      const KernelArg *args, std::size_t nargs, NodeHandle &tail) -> bool {
    NodeHandle nn{};
    const bool r = be->add_kernel_node(g, k, Dim3{gx, 1u, 1u}, Dim3{bx, 1u, 1u}, 0u, args, nargs,
                                       tail ? &tail : nullptr, tail ? 1u : 0u, nn);
    if (r) {
      tail = nn;
    }
    return r;
  };

  NodeHandle w_tail{};
  // 8a. Pre-step CFL + clock_and_patch inside WHILE body.
  if (ok) {
    const KernelArg a0[] = {KernelArg::from(ep.d_live)};
    ok &= add_node(wbody, kt.init_cfl, 1u, 1u, a0, 1u, w_tail);
  }
  if (ok && cfl.total_tiles > 0) {
    const std::uint32_t gx = static_cast<std::uint32_t>(std::min<std::int32_t>(cfl.total_tiles, 512));
    const KernelArg a1[] = {
        KernelArg::from(cfl.d_descs),     KernelArg::from(cfl.d_toffs),
        KernelArg::from(ep.d_live),       KernelArg::from(cfl.n_descs),
        KernelArg::from(cfl.total_tiles), KernelArg::from(cfl_sp),
    };
    ok &= add_node(wbody, kt.cfl_mesh_ind, gx, 256u, a1, 6u, w_tail);
  }
  if (ok && part_lvl_cnt > 0) {
    const std::uint32_t gx = static_cast<std::uint32_t>(
        std::min<int>((part_lvl_cnt + 255) / 256, 256));
    const std::int32_t lb32 = static_cast<std::int32_t>(part_lvl_beg);
    const std::int32_t nl32 = static_cast<std::int32_t>(part_lvl_cnt);
    const std::int32_t nd32 = 3;
    const std::int32_t del32 = static_cast<std::int32_t>(enzo::particles::kDeletedParticleType);
    const KernelArg a2[] = {
        KernelArg::from(pview.vel[0]), KernelArg::from(pview.vel[1]),
        KernelArg::from(pview.vel[2]), KernelArg::from(pview.type),
        KernelArg::from(ep.d_live),    KernelArg::from(lb32),
        KernelArg::from(nl32),         KernelArg::from(nd32),
        KernelArg::from(del32),
    };
    ok &= add_node(wbody, kt.cfl_part_ind, gx, 256u, a2, 9u, w_tail);
  }
  if (ok) {
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t sh_v = sh.value;
    const std::uint64_t th_v = th.value;
    const KernelArg a3[] = {KernelArg::from(ep.d_live), KernelArg::from(wh_v),
                            KernelArg::from(sh_v), KernelArg::from(th_v)};
    ok &= add_node(wbody, kt.clock_and_patch, 1u, 1u, a3, 4u, w_tail);
  }

  // 8b. Sibling IF(step_handle): PDF -> MG -> Grav/SAB -> PPM -> PartAdv -> Cool -> StarFilter -> Gate.
  NodeHandle n_step_if{};
  GraphHandle sbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, sh, &w_tail, 1u, n_step_if, sbody);
    w_tail = n_step_if;
  }
  NodeHandle s_tail{};

  // PDF + MG + Gravity + SAB
  if (ok && SelfGravity) {
    if (dep.zero_total_tiles > 0 && dep.d_zd != nullptr) {
      const KernelArg az[] = {KernelArg::from(dep.d_zd), KernelArg::from(dep.d_ztoffs),
                              KernelArg::from(dep.n_zero_descs),
                              KernelArg::from(dep.zero_total_tiles)};
      ok &= add_node(sbody, kt.part_zero_gmfp, static_cast<std::uint32_t>(dep.zero_total_tiles),
                     256u, az, 4u, s_tail);
    }
    if (ok && dep.n_dep_particles > 0 && dep.d_sd != nullptr && dep.num_src_grids > 0) {
      const std::uint32_t gx = static_cast<std::uint32_t>((dep.n_dep_particles + 255) / 256);
      const std::int32_t del32 = static_cast<std::int32_t>(enzo::particles::kDeletedParticleType);
      const KernelArg ad[] = {
          KernelArg::from(pview.pos[0]),       KernelArg::from(pview.pos[1]),
          KernelArg::from(pview.pos[2]),       KernelArg::from(pview.vel[0]),
          KernelArg::from(pview.vel[1]),       KernelArg::from(pview.vel[2]),
          KernelArg::from(pview.mass),         KernelArg::from(pview.type),
          KernelArg::from(pview.local_grid_idx), KernelArg::from(dep.d_sd),
          KernelArg::from(dep.p_begin),        KernelArg::from(dep.n_dep_particles),
          KernelArg::from(dep.g_first),        KernelArg::from(dep.num_src_grids),
          KernelArg::from(del32),
      };
      ok &= add_node(sbody, kt.part_dep_rank, gx, 256u, ad, 15u, s_tail);
    }
    if (ok && pdf.pgm1_tiles > 0) {
      const KernelArg ap1[] = {KernelArg::from(pdf.d_pgm1_descs), KernelArg::from(pdf.d_pgm1_toffs),
                               KernelArg::from(pdf.n_pgm1), KernelArg::from(pdf.pgm1_tiles)};
      ok &= add_node(sbody, kt.pdf_pgm1, static_cast<std::uint32_t>(pdf.pgm1_tiles), 256u, ap1, 4u,
                     s_tail);
    }
    if (ok && pdf.run_bary && pdf.bt_tiles > 0) {
      const KernelArg ab[] = {KernelArg::from(pdf.d_bd), KernelArg::from(pdf.d_bt),
                              KernelArg::from(pdf.d_bx), KernelArg::from(pdf.n_bd),
                              KernelArg::from(pdf.bt_tiles)};
      ok &= add_node(sbody, kt.pdf_bary_dep, static_cast<std::uint32_t>(pdf.bt_tiles), 256u, ab, 5u,
                     s_tail);
    }
    if (ok && pdf.run_ovl && pdf.ot_tiles > 0) {
      const KernelArg ao[] = {KernelArg::from(pdf.d_ov), KernelArg::from(pdf.d_ot),
                              KernelArg::from(pdf.n_ov), KernelArg::from(pdf.ot_tiles)};
      ok &= add_node(sbody, kt.pdf_ovl_add, static_cast<std::uint32_t>(pdf.ot_tiles), 256u, ao, 4u,
                     s_tail);
    }
    if (ok && pdf.run_comov && pdf.ct_tiles > 0) {
      const KernelArg ac[] = {KernelArg::from(pdf.d_cm), KernelArg::from(pdf.d_ct),
                              KernelArg::from(pdf.n_cm), KernelArg::from(pdf.ct_tiles),
                              KernelArg::from(pdf.avg_dens)};
      ok &= add_node(sbody, kt.pdf_comov_sub, static_cast<std::uint32_t>(pdf.ct_tiles), 256u, ac,
                     5u, s_tail);
    }
    if (ok && pdf.pgm2b_tiles > 0) {
      const KernelArg ap2[] = {
          KernelArg::from(pdf.d_pgm2b_descs), KernelArg::from(pdf.d_pgm2b_toffs),
          KernelArg::from(pdf.n_pgm2b), KernelArg::from(pdf.pgm2b_tiles)};
      ok &= add_node(sbody, kt.pdf_pot_prolong, static_cast<std::uint32_t>(pdf.pgm2b_tiles), 256u,
                     ap2, 4u, s_tail);
    }
    if (ok && pdf.comf_tiles > 0) {
      const KernelArg acf[] = {KernelArg::from(pdf.d_comf_boxes), KernelArg::from(pdf.d_comf_toffs),
                               KernelArg::from(pdf.n_comf), KernelArg::from(pdf.comf_tiles)};
      ok &= add_node(sbody, kt.pdf_ovl_copy, static_cast<std::uint32_t>(pdf.comf_tiles), 256u, acf,
                     4u, s_tail);
    }

    // Unrolled MG Schwarz with 1-check early-exit on converged iterations (depth-2 safe!).
    if (ok && d_mg_bind != nullptr && mg.num_light > 0) {
      const KernelArg amz[] = {KernelArg::from(d_mg_bind)};
      ok &= add_node(sbody, kt.mg_zero_flags_ind, 1u, 1u, amz, 1u, s_tail);
      const KernelHandle &mg_lp_k =
          (mg.max_patch_size < 131072) ? kt.mg_light_1024_nowf : kt.mg_light_ind;
      const std::int32_t scr_st = 1024;
      for (int it = 0; ok && it < mg.outer_launches; ++it) {
        const std::int32_t it_arg = (it == 0) ? 0 : -1;
        const std::int32_t use_sh = (it == 0) ? 0 : 1;
        const std::uint32_t gx_lp = static_cast<std::uint32_t>(
            (it == 0) ? mg.num_light : std::max(1, mg.num_light_shell));
        if (it == 0 || mg.num_light_shell > 0) {
          const KernelArg alp[] = {KernelArg::from(d_mg_bind), KernelArg::from(it_arg),
                                   KernelArg::from(use_sh), KernelArg::from(scr_st)};
          ok &= add_node(sbody, mg_lp_k, gx_lp, 1024u, alp, 4u, s_tail);
        }
        if (ok && mg.has_pot_shell && mg.num_shell_tiles > 0 &&
            !(it == mg.outer_launches - 1 && mg.skip_final_shell_copy)) {
          const std::int32_t wp = (it == 0) ? 0 : 1;
          const KernelArg ash[] = {KernelArg::from(d_mg_bind), KernelArg::from(wp)};
          ok &= add_node(sbody, kt.mg_pot_shell_ind,
                         static_cast<std::uint32_t>(mg.num_shell_tiles), 256u, ash, 2u, s_tail);
        }
        if (ok && mg.has_pot_shell && it + 1 < mg.outer_launches) {
          const KernelArg ast[] = {KernelArg::from(d_mg_bind)};
          ok &= add_node(sbody, kt.mg_step_iter_ind, 1u, 1u, ast, 1u, s_tail);
        }
      }
    }

    // Gravity potential gradient + particle accel gather + rad pressure + SAB
    if (ok && grav.pt_tiles > 0) {
      const KernelArg ag[] = {KernelArg::from(grav.d_pg), KernelArg::from(grav.d_pt),
                              KernelArg::from(ep.d_live), KernelArg::from(grav.n_pg),
                              KernelArg::from(grav.pt_tiles)};
      ok &= add_node(sbody, kt.grav_pot_grad_ind, static_cast<std::uint32_t>(grav.pt_tiles), 256u,
                     ag, 5u, s_tail);
    }
    if (ok && part_lvl_cnt > 0 && h_live.d_acc_gather != nullptr) {
      const std::uint32_t gx = static_cast<std::uint32_t>((part_lvl_cnt + 255) / 256);
      const std::int32_t lb32 = static_cast<std::int32_t>(part_lvl_beg);
      const std::int32_t nl32 = static_cast<std::int32_t>(part_lvl_cnt);
      const std::int32_t gf32 = static_cast<std::int32_t>(part_g_first);
      const std::int32_t ng32 = static_cast<std::int32_t>(part_num_lvl_grids);
      const std::int32_t del32 = static_cast<std::int32_t>(enzo::particles::kDeletedParticleType);
      const KernelArg aag[] = {
          KernelArg::from(pview.pos[0]), KernelArg::from(pview.pos[1]),
          KernelArg::from(pview.pos[2]), KernelArg::from(pview.vel[0]),
          KernelArg::from(pview.vel[1]), KernelArg::from(pview.vel[2]),
          KernelArg::from(pview.acc[0]), KernelArg::from(pview.acc[1]),
          KernelArg::from(pview.acc[2]), KernelArg::from(pview.type),
          KernelArg::from(pview.local_grid_idx), KernelArg::from(h_live.d_acc_gather),
          KernelArg::from(lb32),         KernelArg::from(nl32),
          KernelArg::from(gf32),         KernelArg::from(ng32),
          KernelArg::from(del32),
      };
      ok &= add_node(sbody, kt.part_acc_gather, gx, 256u, aag, 17u, s_tail);
    }
    if (ok && grav.do_rpres && grav.rt_tiles > 0) {
      const KernelArg arp[] = {KernelArg::from(grav.d_rg), KernelArg::from(grav.d_rt),
                               KernelArg::from(grav.n_rg), KernelArg::from(grav.rt_tiles)};
      ok &= add_node(sbody, kt.grav_rad_pres, static_cast<std::uint32_t>(grav.rt_tiles), 256u, arp,
                     4u, s_tail);
    }
    if (ok && sab_par.valid && sab_par.ntiles_f > 0) {
      const Real tiny_v = static_cast<Real>(tiny_number);
      const Real eps_v = static_cast<Real>(1.0e-35);
      const KernelArg asab[] = {
          KernelArg::from(sab_par.d_subs),     KernelArg::from(sab_par.d_metas),
          KernelArg::from(sab_par.d_toffs_f),  KernelArg::from(sab_par.d_err),
          KernelArg::from(sab_par.d_ov_coefs), KernelArg::from(sab_par.count),
          KernelArg::from(sab_par.ntiles_f),   KernelArg::from(tiny_v),
          KernelArg::from(eps_v),
      };
      ok &= add_node(sbody, kt.sbc_prolong_interp, static_cast<std::uint32_t>(sab_par.ntiles_f),
                     128u, asab, 9u, s_tail);
    }
    if (ok && sab_sib.valid && sab_sib.total_tiles > 0) {
      const KernelArg ass[] = {KernelArg::from(sab_sib.d_blocks), KernelArg::from(sab_sib.d_toffs),
                               KernelArg::from(sab_sib.nblk), KernelArg::from(sab_sib.total_tiles)};
      ok &= add_node(sbody, kt.sbc_sib_d2d, static_cast<std::uint32_t>(sab_sib.total_tiles), 256u,
                     ass, 4u, s_tail);
    }
  }

  // Zero persistent exterior subflux arena before PPM.
  if (ok && !sl_sf_z.empty() && h_sf_zero_offs.back() > 0) {
    const std::size_t n_sl = h_sf_zero.size();
    const std::size_t tot_it = h_sf_zero_offs.back();
    const std::uint32_t gx = static_cast<std::uint32_t>(
        std::min<std::size_t>((tot_it + 255u) / 256u, 512u));
    const auto *d_sf_z = pk.device_ptr(sl_sf_z);
    const auto *d_sf_zo = pk.device_ptr(sl_sf_zo);
    const KernelArg azf[] = {KernelArg::from(d_sf_z), KernelArg::from(d_sf_zo),
                             KernelArg::from(n_sl), KernelArg::from(tot_it)};
    ok &= add_node(sbody, kt.zero_slabs, gx, 256u, azf, 4u, s_tail);
  }

  // PPM_DE full 3-axis sweep using indirect PpmGraphLiveBind (handles all 3 Strang permutations!).
  if (ok) {
    std::uint32_t g_256 = static_cast<std::uint32_t>((ppm.total_cells + 255u) / 256u);
    if (ppm.n_copy_old_tiles > 0 && static_cast<std::uint32_t>(ppm.n_copy_old_tiles) > g_256) {
      g_256 = static_cast<std::uint32_t>(ppm.n_copy_old_tiles);
    }
    std::uint32_t g_128 = 1u;
    for (int ixyz = 0; ixyz < 3; ++ixyz) {
      const auto &b = h_perms[ixyz];
      for (int step = 0; step < 3; ++step) {
        g_256 = std::max<std::uint32_t>(g_256, static_cast<std::uint32_t>(b.n_pad1_256[step]));
        g_256 = std::max<std::uint32_t>(g_256, static_cast<std::uint32_t>(b.n_iface_256[step]));
        g_256 = std::max<std::uint32_t>(g_256, static_cast<std::uint32_t>(b.n_s6_256[step]));
        g_128 = std::max<std::uint32_t>(g_128, static_cast<std::uint32_t>(b.n_iface_128[step]));
        g_128 = std::max<std::uint32_t>(g_128, static_cast<std::uint32_t>(b.n_s5_128[step]));
        if (b.total_face_elems[step] > 0) {
          g_256 = std::max<std::uint32_t>(
              g_256, static_cast<std::uint32_t>((b.total_face_elems[step] + 255u) / 256u));
        }
      }
    }
    g_256 = std::max<std::uint32_t>(1u, g_256);
    g_128 = std::max<std::uint32_t>(1u, g_128);
    const KernelArg apb[] = {KernelArg::from(h_live.d_ppm_bind)};
    if (ppm.n_copy_old > 0 && ppm.n_copy_old_tiles > 0) {
      ok &= add_node(sbody, kt.ppm_copy_old_ind, g_256, 256u, apb, 1u, s_tail);
    }
    if (ok) {
      ok &= add_node(sbody, kt.ppm_init_p_ind, g_256, 256u, apb, 1u, s_tail);
    }
    const KernelHandle &k_s3 = (ppm.riemann_solver == enzo::ppm::kPpmRiemannHLLC)
                                   ? kt.ppm_s3_hllc_ind
                                   : kt.ppm_s3_ts_ind;
    for (std::int32_t step = 0; ok && step < 3; ++step) {
      const KernelArg ast[] = {KernelArg::from(h_live.d_ppm_bind), KernelArg::from(step)};
      ok &= add_node(sbody, kt.ppm_s2_unif_ind, g_256, 256u, ast, 2u, s_tail);
      if (ok) {
        ok &= add_node(sbody, k_s3, g_128, 128u, ast, 2u, s_tail);
      }
      if (ok && ppm.max_ncolors > 0) {
        ok &= add_node(sbody, kt.ppm_s4_upwind_ind, g_256, 256u, ast, 2u, s_tail);
      }
      if (ok && ppm.do_fb) {
        ok &= add_node(sbody, kt.ppm_s3b_fb_pred_ind, g_128, 128u, ast, 2u, s_tail);
        if (ok && ppm.max_ncolors > 0) {
          ok &= add_node(sbody, kt.ppm_s4_fb_pred_ind, g_256, 256u, ast, 2u, s_tail);
        }
        if (ok) {
          ok &= add_node(sbody, kt.ppm_clear_fb_ind, 1u, 1u, apb, 1u, s_tail);
        }
      }
      if (ok) {
        ok &= add_node(sbody, kt.ppm_s5_ind, g_128, 128u, ast, 2u, s_tail);
      }
      if (ok && ppm.dual_energy) {
        ok &= add_node(sbody, kt.ppm_s6_ind, g_256, 256u, ast, 2u, s_tail);
      }
      if (ok && has_subfaces) {
        ok &= add_node(sbody, kt.ppm_s7_sf_ind, g_256, 256u, ast, 2u, s_tail);
      }
    }
  }

  // Particle KDK advance
  if (ok && part_lvl_cnt > 0) {
    const std::uint32_t gx = static_cast<std::uint32_t>((part_lvl_cnt + 255) / 256);
    const std::int32_t lb32 = static_cast<std::int32_t>(part_lvl_beg);
    const std::int32_t nl32 = static_cast<std::int32_t>(part_lvl_cnt);
    const std::int32_t nd32 = 3;
    const std::int32_t del32 = static_cast<std::int32_t>(enzo::particles::kDeletedParticleType);
    const std::int32_t ha32 = SelfGravity ? 1 : 0;
    const std::int32_t cm32 = ComovingCoordinates ? 1 : 0;
    const KernelArg apa[] = {
        KernelArg::from(pview.pos[0]), KernelArg::from(pview.pos[1]),
        KernelArg::from(pview.pos[2]), KernelArg::from(pview.vel[0]),
        KernelArg::from(pview.vel[1]), KernelArg::from(pview.vel[2]),
        KernelArg::from(pview.acc[0]), KernelArg::from(pview.acc[1]),
        KernelArg::from(pview.acc[2]), KernelArg::from(pview.type),
        KernelArg::from(ep.d_live),    KernelArg::from(lb32),
        KernelArg::from(nl32),         KernelArg::from(nd32),
        KernelArg::from(del32),        KernelArg::from(ha32),
        KernelArg::from(cm32),
    };
    ok &= add_node(sbody, kt.part_adv_ind, gx, 256u, apa, 17u, s_tail);
  }

  // RateCool (Regime 1 + indirect Regime 2, zero host sync)
  if (ok && use_cool && h_cool_toffs.back() > 0) {
    const std::int32_t ntiles = h_cool_toffs.back();
    const std::int32_t gc_u = 1;
    std::uint32_t *null_wsub = nullptr;
    auto *d_q = static_cast<enzo::cooling::StiffBatchWorkItem *>(ep.d_cool_queue);
    const auto *d_ct = pk.device_ptr(sl_ct);
    const KernelArg ar1[] = {
        KernelArg::from(d_cool_tv),        KernelArg::from(h_live.d_cool_items),
        KernelArg::from(h_live.d_cool_gc), KernelArg::from(gc_u),
        KernelArg::from(d_ct),             KernelArg::from(h_live.n_cool_items),
        KernelArg::from(ntiles),           KernelArg::from(d_q),
        KernelArg::from(h_live.d_cool_stiff_cnt), KernelArg::from(null_wsub),
    };
    ok &= add_node(sbody, kt.cool_r1[cool_rslot], static_cast<std::uint32_t>(ntiles), 128u, ar1,
                   10u, s_tail);
    if (ok) {
      const std::uint32_t r2_gx = static_cast<std::uint32_t>(std::min<std::int32_t>(ntiles, 512));
      const KernelArg ar2[] = {
          KernelArg::from(d_cool_tv),        KernelArg::from(h_live.d_cool_items),
          KernelArg::from(h_live.d_cool_gc), KernelArg::from(gc_u),
          KernelArg::from(d_q),              KernelArg::from(null_wsub),
          KernelArg::from(h_live.d_cool_stiff_cnt),
      };
      ok &= add_node(sbody, kt.cool_r2_ind[cool_rslot], r2_gx, 128u, ar2, 7u, s_tail);
    }
  }

  // StarCandidateFilter
  if (ok && star_filt.valid && star_filt.ntiles > 0) {
    const KernelArg asf[] = {
        KernelArg::from(star_filt.d_tiles), KernelArg::from(star_filt.ntiles),
        KernelArg::from(star_filt.d_grids), KernelArg::from(star_filt.d_subs),
        KernelArg::from(star_filt.d_flags), KernelArg::from(ep.d_live),
    };
    ok &= add_node(sbody, kt.star_filter_ind, static_cast<std::uint32_t>(star_filt.ntiles), 256u,
                   asf, 6u, s_tail);
  }

  // Star & error gate -> enables sibling IF(tail_handle) or bails out cleanly.
  if (ok) {
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t th_v = th.value;
    const KernelArg asg[] = {KernelArg::from(ep.d_live), KernelArg::from(wh_v),
                             KernelArg::from(th_v)};
    ok &= add_node(sbody, kt.star_gate, 1u, 1u, asg, 3u, s_tail);
  }

  // 8c. Sibling IF(tail_handle): Comoving -> SBC_Parent -> SBC_RestoreDE -> SBC_Sib -> FluxAdd -> AdvanceClock.
  NodeHandle n_tail_if{};
  GraphHandle tbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, th, &w_tail, 1u, n_tail_if, tbody);
    w_tail = n_tail_if;
  }
  NodeHandle t_tail{};

  if (ok && !sl_cm.empty() && h_comov_toffs.back() > 0) {
    const Real gm1 = Gamma - Real(1.0);
    const Real gterm = (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon)
                           ? (Real(3.0) - Real(2.0) / gm1)
                           : Real(0.0);
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real msup_v = Real(0.0);
    const std::int32_t c_tiles = h_comov_toffs.back();
    const auto *d_cmt = pk.device_ptr(sl_cmt);
    const KernelArg acm[] = {
        KernelArg::from(h_live.d_comov_descs), KernelArg::from(d_cmt),
        KernelArg::from(h_live.n_comov_descs), KernelArg::from(c_tiles),
        KernelArg::from(Gamma),                KernelArg::from(tiny_v),
        KernelArg::from(msup_v),               KernelArg::from(tu0),
        KernelArg::from(gterm),
    };
    ok &= add_node(tbody, kt.comoving_ideal_de_h2, static_cast<std::uint32_t>(c_tiles), 256u, acm,
                   9u, t_tail);
  }
  if (ok && sbc_par.valid && sbc_par.ntiles_f > 0) {
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real eps_v = static_cast<Real>(1.0e-35);
    const KernelArg asbc[] = {
        KernelArg::from(sbc_par.d_subs),     KernelArg::from(sbc_par.d_metas),
        KernelArg::from(sbc_par.d_toffs_f),  KernelArg::from(sbc_par.d_err),
        KernelArg::from(sbc_par.d_ov_coefs), KernelArg::from(sbc_par.count),
        KernelArg::from(sbc_par.ntiles_f),   KernelArg::from(tiny_v),
        KernelArg::from(eps_v),
    };
    ok &= add_node(tbody, kt.sbc_prolong_interp, static_cast<std::uint32_t>(sbc_par.ntiles_f), 128u,
                   asbc, 9u, t_tail);
    if (ok && sbc_par.any_de && sbc_par.ntiles_de > 0) {
      const KernelArg ade[] = {
          KernelArg::from(sbc_par.d_subs),
          KernelArg::from(sbc_par.d_toffs),
          KernelArg::from(sbc_par.count),
          KernelArg::from(sbc_par.ntiles_de),
      };
      ok &= add_node(tbody, kt.sbc_restore_de, static_cast<std::uint32_t>(sbc_par.ntiles_de), 256u,
                     ade, 4u, t_tail);
    }
  }
  if (ok && sbc_sib.valid && sbc_sib.total_tiles > 0) {
    const KernelArg asb[] = {KernelArg::from(sbc_sib.d_blocks), KernelArg::from(sbc_sib.d_toffs),
                             KernelArg::from(sbc_sib.nblk), KernelArg::from(sbc_sib.total_tiles)};
    ok &= add_node(tbody, kt.sbc_sib_d2d, static_cast<std::uint32_t>(sbc_sib.total_tiles), 256u,
                   asb, 4u, t_tail);
  }
  if (ok && ep.flux_add_tiles > 0 && ep.d_flux_add_descs != nullptr) {
    const KernelArg afa[] = {
        KernelArg::from(ep.d_flux_add_descs),
        KernelArg::from(ep.d_flux_add_toffs),
        KernelArg::from(ep.n_flux_add),
        KernelArg::from(ep.flux_add_tiles),
    };
    ok &= add_node(tbody, kt.flux_add, static_cast<std::uint32_t>(ep.flux_add_tiles), 256u, afa, 4u,
                   t_tail);
  }
  if (ok) {
    const std::uint64_t wh_v = wh.value;
    const KernelArg aac[] = {KernelArg::from(ep.d_live), KernelArg::from(wh_v)};
    ok &= add_node(tbody, kt.advance_clock, 1u, 1u, aac, 2u, t_tail);
  }

  if (ok) {
    ok = be->instantiate(root, ep.exec);
  }
  be->destroy_graph(root);
  if (!ok) {
    ep.release();
    return false;
  }

  ep.valid = true;
  ep.level = level;
  ep.ng = ng;
  ep.lvl_gen = enzo::device_pool::level_epoch_cache_generation(level);
  ep.par_gen = enzo::device_pool::level_epoch_cache_generation(level - 1);
  ep.sib_ep = GetLevelSiblingEpoch(level);
  ep.part_hier_ep = GetHierarchySiblingEpoch();
  ep.part_layout_ep = pstore.is_initialized() ? pstore.grid_layout_epoch() : 0u;
  ep.first_grid = fg;
  ep.first_grid_id = fg->GetGridInstanceID();
  ep.cfl_d_descs = cfl.d_descs;
  ep.mg_d_ctrl = mg.d_ctrl;
  ep.ppm_d_descs = ppm.d_descs;
  ep.sbc_d_subs = sbc_par.d_subs;
  ep.sab_d_subs = sab_par.d_subs;
  return true;
}

}  // namespace
#endif  // ENZO_GPU_GRAPHS

HfLeafBurstOutcome try_evolve_leaf_level_full_physics_host_free(
    [[maybe_unused]] TopGridData *MetaData, [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] const std::vector<int> &hydro_order,
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] SiblingGridList SiblingList[],
    [[maybe_unused]] int level, [[maybe_unused]] Real dtLevelAbove,
    [[maybe_unused]] ExternalBoundary *Exterior, [[maybe_unused]] Real *dtThisLevelSoFar,
    [[maybe_unused]] Real *dtThisLevel, [[maybe_unused]] int &cycle_io,
    [[maybe_unused]] int &output_now_io) {
#if !defined(ENZO_GPU_GRAPHS)
  return HfLeafBurstOutcome::kNotEligible;
#else
  if (!graphs_enabled() || MetaData == nullptr || LevelArray == nullptr || Grids == nullptr ||
      NumberOfGrids <= 0 || NumberOfGrids > kHfLeafMaxGrids || level <= 0 ||
      LevelArray[level + 1] != nullptr || dtLevelAbove <= Real(0.0) ||
      *dtThisLevelSoFar >= dtLevelAbove || NumberOfProcessors > 1 || LoadBalancing != 0 ||
      OutputOnDensity != 0 || StopFirstTimeAtDensity > 0.0 ||
      StopFirstTimeAtMetalEnrichedDensity > 0.0 || DrivenFlowProfile != 0 ||
      MetaData->FirstTimestepAfterRestart != FALSE) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  std::lock_guard<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  if (!st.full_physics_leaf_eligible || st.summary.l_max != level) {
    ++st.summary.leaf_rej[0];
    return HfLeafBurstOutcome::kNotEligible;
  }

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available() || !be->supports_conditional_nodes()) {
    ++st.summary.leaf_rej[0];
    return HfLeafBurstOutcome::kNotEligible;
  }

  grid *fg = Grids[0]->GridData;
  grid *fg_hydro =
      (!hydro_order.empty() && Grids[hydro_order[0]] != nullptr)
          ? Grids[hydro_order[0]]->GridData
          : fg;
  grid *fg_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg == nullptr || fg_par == nullptr) {
    ++st.summary.leaf_rej[0];
    return HfLeafBurstOutcome::kNotEligible;
  }

  const Coord t_start = fg->ReturnTime();
  const Coord dt_rem = static_cast<Coord>(dtLevelAbove) - static_cast<Coord>(*dtThisLevelSoFar);
  if (dt_rem <= Coord(0.0)) {
    return HfLeafBurstOutcome::kCompleted;
  }
  const Coord t_window_end = t_start + dt_rem;

  // Verify uniform parent time window across all leaf grids and zero star feedback events.
  const Coord p_time = fg_par->ReturnTime();
  const Coord p_old_time = fg_par->ReturnOldTime();
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    grid *par = (Grids[g1]->ParentGrid != nullptr) ? Grids[g1]->ParentGrid->GridData : nullptr;
    if (g == nullptr || par == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnTime() != t_start || par->ReturnTime() != p_time ||
        par->ReturnOldTime() != p_old_time) {
      ++st.summary.leaf_rej[0];
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  if (!can_skip_star_feedback_on_level(LevelArray, level, t_start, t_window_end,
                                       st.summary.star_rej_mask)) {
    ++st.summary.leaf_rej[1];
    return HfLeafBurstOutcome::kNotEligible;
  }

  // Acquire snapshots from already-warmed per-level VRAM caches (Subcycle 0 warms them).
  CflCacheSnap cfl{};
  DepPartCacheSnap dep{};
  PdfCachesSnap pdf{};
  MgCacheSnap mg{};
  GravAccelCacheSnap grav{};
  SbcParentCacheSnap sab_par{};
  SibHaloCacheSnap sab_sib{};
  PpmCacheSnap ppm{};
  StarFilterCacheSnap star_filt{};
  SbcParentCacheSnap sbc_par{};
  SibHaloCacheSnap sbc_sib{};

  if (!get_cached_cfl_level(level, NumberOfGrids, fg, cfl)) {
    ++st.summary.leaf_rej[2];
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (!get_cached_ppm_level(level, NumberOfGrids, GetLevelSiblingEpoch(level), ppm)) {
    ++st.summary.leaf_rej[3];
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (!get_cached_sbc_parent_level(level, NumberOfGrids, fg, /*accel=*/false, sbc_par) ||
      (NumberOfGrids > 1 &&
       !get_cached_sib_halo_level(level, NumberOfGrids, fg, /*accel=*/false, sbc_sib))) {
    ++st.summary.leaf_rej[4];
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (SelfGravity) {
    if (!get_cached_dep_part_level(level, NumberOfGrids, fg, dep)) {
      ++st.summary.leaf_rej[5];
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_pdf_levels(level, NumberOfGrids, fg, pdf)) {
      ++st.summary.leaf_rej[6];
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_mg_level(level, NumberOfGrids, GetLevelSiblingEpoch(level), mg)) {
      ++st.summary.leaf_rej[7];
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_grav_accel_level(level, NumberOfGrids, fg_hydro, grav)) {
      ++st.summary.leaf_rej[8];
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_sbc_parent_level(level, NumberOfGrids, fg, /*accel=*/true, sab_par) ||
        (NumberOfGrids > 1 &&
         !get_cached_sib_halo_level(level, NumberOfGrids, fg, /*accel=*/true, sab_sib))) {
      ++st.summary.leaf_rej[9];
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  if (StarParticleCreation != 0) {
    if (!get_cached_star_filter_level(level, NumberOfGrids, fg, star_filt)) {
      ++st.summary.leaf_rej[10];
      return HfLeafBurstOutcome::kNotEligible;
    }
  }

  if (!st.leaf_kt.ensure_loaded(be)) {
    ++st.summary.leaf_rej[11];
    return HfLeafBurstOutcome::kNotEligible;
  }

  // Ensure all required device slabs are marked device-valid before replay.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    grid *par = Grids[g1]->ParentGrid->GridData;
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (g->GetDeviceOldBaryonSlab() != nullptr) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadWrite);
    }
    par->RequireOnDevice(enzo::target::kBaryons | enzo::target::kOldBaryons,
                         enzo::target::AccessMode::kReadOnly);
    if (SelfGravity) {
      g->RequireOnDevice(enzo::target::kPotential | enzo::target::kGravMass |
                             enzo::target::kGravMassParticles | enzo::target::kAccel,
                         enzo::target::AccessMode::kReadWrite);
      par->RequireOnDevice(enzo::target::kPotential | enzo::target::kGravMass | enzo::target::kAccel,
                           enzo::target::AccessMode::kReadOnly);
      if (par->GetDeviceOldAccelSlab() != nullptr) {
        par->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kReadOnly);
      }
    }
    if (FluxCorrection && g->ReturnBoundaryFluxesPtr() != nullptr) {
      RequireFluxesOnDevice(g->ReturnBoundaryFluxesPtr(), g->GetGridRank(),
                            g->ReturnNumberOfBaryonFields(), enzo::target::AccessMode::kReadWrite);
    }
  }

  if (!leaf_epoch_pointers_match(st.leaf_epoch, Grids, hydro_order, NumberOfGrids, level, cfl, mg,
                                 ppm, sbc_par, sab_par)) {
    if (!build_full_physics_leaf_epoch(be, st.leaf_kt, st.leaf_epoch, MetaData, Grids, hydro_order,
                                       NumberOfGrids, level, cfl, dep, pdf, mg, grav, sab_par,
                                       sab_sib, ppm, star_filt, sbc_par, sbc_sib)) {
      ++st.summary.leaf_rej[11];
      return HfLeafBurstOutcome::kNotEligible;
    }
    ++st.summary.epochs_built;
  }

  auto &ep = st.leaf_epoch;
  HfLeafLiveState h_live = ep.h_live_template;
  h_live.t_cur = t_start;
  h_live.old_time = fg->ReturnOldTime();
  h_live.dt_so_far = static_cast<Coord>(*dtThisLevelSoFar);
  h_live.next_dt_so_far = h_live.dt_so_far;
  h_live.dt_parent = static_cast<Coord>(dtLevelAbove);
  h_live.parent_time = p_time;
  h_live.parent_old_time = p_old_time;
#ifdef TRANSFER
  h_live.rt_enabled = (RadiativeTransfer != 0) ? 1 : 0;
  h_live.photon_time = PhotonTime;
#else
  h_live.rt_enabled = 0;
  h_live.photon_time = Coord(1.0e20);
#endif
  h_live.stop_time = MetaData->StopTime;
  h_live.level_cycle_count = LevelCycleCount[level];
  h_live.steps_since_rebuild = StepsSinceRebuildHierarchy[level];
  h_live.subcycles_done = 0;
  h_live.max_burst_steps = std::max(1, parse_env_int("ENZO_HOST_FREE_BURST_TICKS", 64));
  h_live.bailout_mask = kBailoutNone;

  // Upload compact HfLeafLiveState (~600B) async on graph stream, launch WHILE burst, sync ONCE!
  *ep.pack->host_ptr(ep.sl_live) = h_live;
  const bool ok_h2d =
      be->memcpy_h2d_async(ep.d_live, ep.pack->host_ptr(ep.sl_live), sizeof(HfLeafLiveState));
  const bool ok_lch = ok_h2d && be->launch(ep.exec);
  const bool ok_d2h = ok_lch && be->memcpy_d2h_async(ep.pack->host_ptr(ep.sl_live), ep.d_live,
                                                     sizeof(HfLeafLiveState));
  const bool ok_syn = ok_d2h && be->sync();
  if (!ok_syn) {
    std::fprintf(stderr,
                 "[HF_SYNC_ERR] lvl=%d ng=%d ok_h2d=%d ok_lch=%d ok_d2h=%d ok_syn=%d\n", level,
                 NumberOfGrids, ok_h2d ? 1 : 0, ok_lch ? 1 : 0, ok_d2h ? 1 : 0, ok_syn ? 1 : 0);
    return HfLeafBurstOutcome::kNotEligible;
  }
  const HfLeafLiveState out = *ep.pack->host_ptr(ep.sl_live);
  ++st.summary.leaf_burst_launches;
  st.summary.last_bailout_mask = out.bailout_mask;

  // Sync clocks, counters, and accounting for all `k = out.subcycles_done` completed GPU subcycles.
  const int k_done = out.subcycles_done;
  if (k_done > 0) {
    const Coord dt_elapsed = out.t_cur - t_start;
    *dtThisLevelSoFar = static_cast<Real>(out.dt_so_far);
    *dtThisLevel = out.dt_last_completed;
    TimeSinceRebuildHierarchy[level] += static_cast<Real>(dt_elapsed);
    StepsSinceRebuildHierarchy[level] = out.steps_since_rebuild;
    LevelCycleCount[level] = out.level_cycle_count;
    LevelSubCycleCount[level] += k_done;
    MetaData->SubcycleNumber += k_done;
    MetaData->MovieTimestepCounter += k_done;
    cycle_io += k_done;
    st.summary.subcycles_gpu += static_cast<std::uint64_t>(k_done);
    if (G_TotalNumberOfStars > 0) {
      LastSupernovaTime = out.t_cur;
    }

    int tot_act_cells = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *g = Grids[g1]->GridData;
      g->SetOldTime(out.old_time);
      g->SetTime(out.t_cur);
      g->SetTimeStep(out.dt_last_completed);
      if (g->ReturnNumberOfStars() > 0) {
        g->MarkStarParticlesDirty();
      }
      tot_act_cells += g->GetActiveSize();
    }
    LevelZoneCycleCount[level] += static_cast<double>(tot_act_cells) * static_cast<double>(k_done);
    LevelZoneCycleCountPerProc[level] +=
        static_cast<double>(tot_act_cells) * static_cast<double>(k_done);
  }

  if ((out.bailout_mask & kBailoutNumeric) != 0u) {
    ++st.summary.subtrees_bailed;
    return HfLeafBurstOutcome::kBailoutContinueHost;
  }

  if ((out.bailout_mask & kBailoutDone) != 0u) {
    ++st.summary.subtrees_completed;
    return HfLeafBurstOutcome::kCompleted;
  }

  if ((out.bailout_mask & kBailoutRT) != 0u) {
    ++st.summary.leaf_rt_bailouts;
    return HfLeafBurstOutcome::kBailoutContinueHost;
  }

  // Handle mid-step StarFilter candidate bailout: PDF + Grav + PPM + PartAdv + Cool already
  // finished on GPU for the `(k_done + 1)`-th subcycle; finish StarParticleHandler + tail on host.
  if ((out.bailout_mask & kBailoutStarEvent) != 0u) {
    ++st.summary.leaf_star_bailouts;
    std::vector<std::uint8_t> h_sflags(static_cast<std::size_t>(std::max(1, ep.n_star_grids)), 1u);
    if (ep.d_star_flags != nullptr && ep.n_star_grids > 0) {
      enzo::device_pool::memcpy_d2h(h_sflags.data(), ep.d_star_flags,
                                    static_cast<std::size_t>(ep.n_star_grids), 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    *dtThisLevel = out.dt_cur;
    *dtThisLevelSoFar = static_cast<Real>(out.next_dt_so_far);
    TimeSinceRebuildHierarchy[level] += out.dt_cur;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *g = Grids[g1]->GridData;
      g->SetTime(out.t_cur);
      g->SetTimeStep(out.dt_cur);
    }

    std::vector<int> prev_star_cnt(static_cast<std::size_t>(NumberOfGrids), 0);
    RecordTotalStarParticleCount(Grids, NumberOfGrids, prev_star_cnt.data());

    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      if (g1 < static_cast<int>(h_sflags.size()) && h_sflags[static_cast<std::size_t>(g1)] == 0u) {
        continue;
      }
      Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level, dtLevelAbove,
                                               Real(0.0));
    }
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      Grids[g1]->GridData->DeleteParticleAcceleration();
      Grids[g1]->GridData->SetTimeNextTimestep();
    }
    enzo::level::LevelPipeline::FlushLevelParticleMutations(level);
    if (G_TotalNumberOfStars > 0) {
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        if (Grids[g1]->GridData->ReturnNumberOfStars() > 0) {
          enzo::stars::InvalidateStarCache();
          break;
        }
      }
    }
    if (ComovingCoordinates && EOSType == 0) {
      enzo::level::LevelPipeline::ApplyLevelComovingExpansion(Grids, NumberOfGrids);
    }
    StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, prev_star_cnt.data(),
                         output_now_io);
    SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                          LevelArray[level], enzo::amr::BoundaryFieldTarget::Baryons);

    // Accumulate the mid-step's GPU exterior subfluxes into BoundaryFluxes.
    if (ep.flux_add_tiles > 0 && ep.d_flux_add_descs != nullptr) {
      const KernelArg afa[] = {
          KernelArg::from(ep.d_flux_add_descs),
          KernelArg::from(ep.d_flux_add_toffs),
          KernelArg::from(ep.n_flux_add),
          KernelArg::from(ep.flux_add_tiles),
      };
      be->launch_kernel(st.leaf_kt.flux_add,
                        Dim3{static_cast<std::uint32_t>(ep.flux_add_tiles), 1u, 1u},
                        Dim3{256u, 1u, 1u}, 0u, afa, 4u);
    }

    int tot_act = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      tot_act += Grids[g1]->GridData->GetActiveSize();
    }
    LevelZoneCycleCount[level] += static_cast<double>(tot_act);
    LevelZoneCycleCountPerProc[level] += static_cast<double>(tot_act);
    MetaData->SubcycleNumber++;
    MetaData->MovieTimestepCounter++;
    StepsSinceRebuildHierarchy[level]++;
    LevelCycleCount[level]++;
    LevelSubCycleCount[level]++;
    cycle_io++;
    st.summary.subcycles_total_all++;
    return HfLeafBurstOutcome::kStarMidStepHandled;
  }

  return HfLeafBurstOutcome::kBailoutContinueHost;
#endif
}

}  // namespace enzo::graph
