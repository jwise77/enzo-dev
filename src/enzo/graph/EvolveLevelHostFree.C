/***********************************************************************
/
/  OPT-IN HOST-FREE FINE-LEVEL AMR SUBTREE INTEGRATION IMPLEMENTATION
/
************************************************************************/

#include "preincludes.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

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
#include <unordered_map>
#include <utility>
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
#include "graph/PpmLevelGraphCache.h"
#include "graph/SbcGraphRuntime.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "ppm/PpmStageHelpers.h"
#include "rk/RkTypes.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"

int CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                 int NumberOfSubgrids[]);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
bool ReleaseLevelFluxArena(fluxes ***SubgridFluxesEstimate);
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
std::atomic<std::uint64_t> g_hf_eligible_mask{0u};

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
  KernelHandle wcycle_dispatch{};
  KernelHandle wcycle_after_tail{};
  KernelHandle wcycle_after_ufg{};

  // Topology-independent SharedHfGraph indirect wrappers (zero cuGraphInstantiate rebuilds)
  KernelHandle cfl_mesh_hf{};
  KernelHandle cfl_part_hf{};
  KernelHandle pdf_zero_gmfp_hf{};
  KernelHandle pdf_dep_part_hf{};
  KernelHandle pdf_pgm1_hf{};
  KernelHandle pdf_bary_dep_hf{};
  KernelHandle pdf_ovl_add_hf{};
  KernelHandle pdf_comov_sub_hf{};
  KernelHandle pdf_pot_prolong_hf{};
  KernelHandle pdf_comf_copy_hf{};
  KernelHandle grav_pot_grad_hf{};
  KernelHandle part_acc_gather_hf{};
  KernelHandle grav_rad_pres_hf{};
  KernelHandle sbc_prolong_hf{};
  KernelHandle sbc_restore_de_hf{};
  KernelHandle sbc_sib_hf{};
  KernelHandle zero_slabs_hf{};
  KernelHandle part_adv_hf{};
  KernelHandle star_filter_hf{};
  KernelHandle comoving_h2_hf{};
  KernelHandle comoving_h2_hf_step{};
  KernelHandle flux_add_hf{};
  KernelHandle zero_bf_hf{};
  KernelHandle ufg_bf_pass_hf{};
  KernelHandle ufg_cell_wave_hf{};
  KernelHandle ufg_proj_restrict_hf{};
  KernelHandle ufg_proj_post_hf{};
  KernelHandle flux_add{};

  // MG kernels (non-RDC)
  KernelHandle mg_zero_flags_ind{};
  KernelHandle mg_light_1024_nowf{};
  KernelHandle mg_light_ind{};
  KernelHandle mg_pot_shell_ind{};
  KernelHandle mg_step_iter_ind{};
  KernelHandle mg_persist_1024_ind{};
  KernelHandle mg_persist_1024_nowf_ind{};
  KernelHandle mg_persist_1024_static_nowf_ind{};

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

  // Cool HF indirect kernels (rank slots: 0->rank0, 1->rank3, 2->rank4, 3->rank5)
  KernelHandle cool_r1_hf[4]{};
  KernelHandle cool_r2_hf[4]{};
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
    dk(wcycle_dispatch);
    dk(wcycle_after_tail);
    dk(wcycle_after_ufg);
    dk(cfl_mesh_hf);
    dk(cfl_part_hf);
    dk(pdf_zero_gmfp_hf);
    dk(pdf_dep_part_hf);
    dk(pdf_pgm1_hf);
    dk(pdf_bary_dep_hf);
    dk(pdf_ovl_add_hf);
    dk(pdf_comov_sub_hf);
    dk(pdf_pot_prolong_hf);
    dk(pdf_comf_copy_hf);
    dk(grav_pot_grad_hf);
    dk(part_acc_gather_hf);
    dk(grav_rad_pres_hf);
    dk(sbc_prolong_hf);
    dk(sbc_restore_de_hf);
    dk(sbc_sib_hf);
    dk(zero_slabs_hf);
    dk(part_adv_hf);
    dk(star_filter_hf);
    dk(comoving_h2_hf);
    dk(comoving_h2_hf_step);
    dk(flux_add_hf);
    dk(zero_bf_hf);
    dk(ufg_bf_pass_hf);
    dk(ufg_cell_wave_hf);
    dk(ufg_proj_restrict_hf);
    dk(ufg_proj_post_hf);
    dk(flux_add);
    dk(mg_zero_flags_ind);
    dk(mg_light_1024_nowf);
    dk(mg_light_ind);
    dk(mg_pot_shell_ind);
    dk(mg_step_iter_ind);
    dk(mg_persist_1024_ind);
    dk(mg_persist_1024_nowf_ind);
    dk(mg_persist_1024_static_nowf_ind);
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
      dk(cool_r1_hf[i]);
      dk(cool_r2_hf[i]);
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
    ok &= be->get_kernel(mod_sched, "enzo_hf_wcycle_dispatch", wcycle_dispatch);
    ok &= be->get_kernel(mod_sched, "enzo_hf_wcycle_after_tail", wcycle_after_tail);
    ok &= be->get_kernel(mod_sched, "enzo_hf_wcycle_after_ufg", wcycle_after_ufg);

    ok &= be->get_kernel(mod_sbc, "enzo_cfl_mesh_hf", cfl_mesh_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_cfl_part_hf", cfl_part_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_zero_gmfp_hf", pdf_zero_gmfp_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_dep_part_hf", pdf_dep_part_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_pgm1_hf", pdf_pgm1_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_bary_dep_hf", pdf_bary_dep_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_ovl_add_hf", pdf_ovl_add_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_comov_sub_hf", pdf_comov_sub_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_pot_prolong_hf", pdf_pot_prolong_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_pdf_comf_copy_hf", pdf_comf_copy_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_grav_pot_grad_hf", grav_pot_grad_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_part_acc_gather_hf", part_acc_gather_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_grav_rad_pres_hf", grav_rad_pres_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_sbc_prolong_hf", sbc_prolong_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_sbc_restore_de_hf", sbc_restore_de_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_sbc_sib_hf", sbc_sib_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_zero_slabs_hf", zero_slabs_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_part_adv_hf", part_adv_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_star_filter_hf", star_filter_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_comoving_h2_hf", comoving_h2_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_comoving_h2_hf_step", comoving_h2_hf_step);
    ok &= be->get_kernel(mod_sbc, "enzo_flux_add_hf", flux_add_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_zero_bf_hf", zero_bf_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_ufg_bf_pass_hf", ufg_bf_pass_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_ufg_cell_wave_hf", ufg_cell_wave_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_ufg_proj_restrict_hf", ufg_proj_restrict_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_ufg_proj_post_hf", ufg_proj_post_hf);
    ok &= be->get_kernel(mod_sbc, "enzo_flux_add", flux_add);

    ok &= be->get_kernel(mod_mg, "enzo_mg_zero_flags_ind", mg_zero_flags_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_light_patches_ind_1024_nowf", mg_light_1024_nowf);
    ok &= be->get_kernel(mod_mg, "enzo_mg_light_patches_ind", mg_light_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_pot_shell_copy_ind", mg_pot_shell_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_step_iter_ind", mg_step_iter_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_persistent_schwarz_1024_ind", mg_persist_1024_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_persistent_schwarz_1024_nowf_ind",
                         mg_persist_1024_nowf_ind);
    ok &= be->get_kernel(mod_mg, "enzo_mg_persistent_schwarz_1024_static_nowf_ind",
                         mg_persist_1024_static_nowf_ind);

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

    const char *r1_names[4] = {"enzo_rc_r1_hf_rank0", "enzo_rc_r1_hf_rank3", "enzo_rc_r1_hf_rank4",
                               "enzo_rc_r1_hf_rank5"};
    const char *r2_names[4] = {"enzo_rc_r2_hf_rank0", "enzo_rc_r2_hf_rank3", "enzo_rc_r2_hf_rank4",
                               "enzo_rc_r2_hf_rank5"};
    for (int i = 0; i < 4; ++i) {
      ok &= be->get_kernel(mod_cool, r1_names[i], cool_r1_hf[i]);
      ok &= be->get_kernel(mod_cool, r2_names[i], cool_r2_hf[i]);
    }
    if (!ok) {
      release();
      return false;
    }
    loaded = true;
    return true;
  }
};

struct SharedHfGraphKey {
  int cool_rslot = 0;
  int riemann_solver = 0;
  int mg_outer_launches = 0;
  int mg_bucket_patches = 32;
  int mg_persist_teams = 0;
  int mg_static_teams = 0;
  bool mg_use_persistent = false;
  bool mg_use_static_persistent = false;
  bool mg_all_persistent = false;
  bool mg_use_nowf = true;
  bool self_grav = false;
  bool use_cool = false;
  bool use_star_filt = false;
  bool use_comov = false;
  bool ppm_colors = false;
  bool ppm_de = false;
  bool ppm_fb = false;

  bool operator==(const SharedHfGraphKey &o) const noexcept {
    return cool_rslot == o.cool_rslot && riemann_solver == o.riemann_solver &&
           mg_outer_launches == o.mg_outer_launches && mg_bucket_patches == o.mg_bucket_patches &&
           mg_persist_teams == o.mg_persist_teams && mg_static_teams == o.mg_static_teams &&
           mg_use_persistent == o.mg_use_persistent &&
           mg_use_static_persistent == o.mg_use_static_persistent &&
           mg_all_persistent == o.mg_all_persistent && mg_use_nowf == o.mg_use_nowf &&
           self_grav == o.self_grav && use_cool == o.use_cool &&
           use_star_filt == o.use_star_filt && use_comov == o.use_comov &&
           ppm_colors == o.ppm_colors && ppm_de == o.ppm_de && ppm_fb == o.ppm_fb;
  }
};

// Topology-independent Tier A CUDA WHILE + IF(step) + IF(tail) executable graph
// instantiated ONCE per physics configuration and reused across all RebuildHierarchy
// epochs and AMR levels by updating the compact ~3 KiB fixed-address binding pack.
struct SharedHfGraph {
  bool valid = false;
  SharedHfGraphKey key{};
  GpuGraphBackend *be = nullptr;
  GraphExecHandle exec{};
  std::optional<enzo::staging::StagingPack> bind_pack;
  enzo::staging::Slice<HfLeafLiveState> sl_live{};
  enzo::staging::Slice<HfStepBind> sl_bind{};
  enzo::staging::Slice<enzo::grav::MgGraphLiveBind> sl_mg_bind{};
  enzo::staging::Slice<enzo::ppm::PpmGraphLiveBind> sl_ppm_bind{};
  enzo::staging::Slice<enzo::cooling::HfCoolBind> sl_cool_bind{};
  HfLeafLiveState *d_live = nullptr;
  HfStepBind *d_bind = nullptr;
  enzo::grav::MgGraphLiveBind *d_mg_bind = nullptr;
  enzo::ppm::PpmGraphLiveBind *d_ppm_bind = nullptr;
  enzo::cooling::HfCoolBind *d_cool_bind = nullptr;

  void release() noexcept {
    if (be != nullptr && exec) {
      be->destroy_exec(exec);
      exec = GraphExecHandle{};
    }
    bind_pack.reset();
    d_live = nullptr;
    d_bind = nullptr;
    d_mg_bind = nullptr;
    d_ppm_bind = nullptr;
    d_cool_bind = nullptr;
    be = nullptr;
    valid = false;
  }

  ~SharedHfGraph() { release(); }
};

// Multi-level Tier A CUDA WHILE + 5 sibling IFs (`init`, `cfl`, `step`, `tail`, `ufg`)
// executable graph executing an entire Berger-Colella W-cycle `[l_top..l_max]` in ONE
// GPU launch with on-device Step-2 SBC, full physics, UFG Flux+Proj, and FluxAdd.
struct SharedHfWCycleGraph {
  bool valid = false;
  SharedHfGraphKey key{};
  GpuGraphBackend *be = nullptr;
  GraphExecHandle exec{};
  std::optional<enzo::staging::StagingPack> bind_pack;
  enzo::staging::Slice<HfWCycleState> sl_wstate{};
  enzo::staging::Slice<HfLeafLiveState> sl_live{};
  enzo::staging::Slice<HfStepBind> sl_bind{};
  enzo::staging::Slice<enzo::grav::MgGraphLiveBind> sl_mg_bind{};
  enzo::staging::Slice<enzo::ppm::PpmGraphLiveBind> sl_ppm_bind{};
  enzo::staging::Slice<enzo::cooling::HfCoolBind> sl_cool_bind{};
  enzo::staging::Slice<HfLeafLiveState> sl_lvl_live{};
  enzo::staging::Slice<HfStepBind> sl_lvl_bind{};
  enzo::staging::Slice<enzo::grav::MgGraphLiveBind> sl_lvl_mg_bind{};
  enzo::staging::Slice<enzo::cooling::HfCoolBind> sl_lvl_cool_bind{};
  HfWCycleState *d_wstate = nullptr;
  HfLeafLiveState *d_live = nullptr;
  HfStepBind *d_bind = nullptr;
  enzo::grav::MgGraphLiveBind *d_mg_bind = nullptr;
  enzo::ppm::PpmGraphLiveBind *d_ppm_bind = nullptr;
  enzo::cooling::HfCoolBind *d_cool_bind = nullptr;
  HfLeafLiveState *d_lvl_live = nullptr;
  HfStepBind *d_lvl_bind = nullptr;
  enzo::grav::MgGraphLiveBind *d_lvl_mg_bind = nullptr;
  enzo::cooling::HfCoolBind *d_lvl_cool_bind = nullptr;

  void release() noexcept {
    if (be != nullptr && exec) {
      be->destroy_exec(exec);
      exec = GraphExecHandle{};
    }
    bind_pack.reset();
    d_wstate = nullptr;
    d_live = nullptr;
    d_bind = nullptr;
    d_mg_bind = nullptr;
    d_ppm_bind = nullptr;
    d_cool_bind = nullptr;
    d_lvl_live = nullptr;
    d_lvl_bind = nullptr;
    d_lvl_mg_bind = nullptr;
    d_lvl_cool_bind = nullptr;
    be = nullptr;
    valid = false;
  }

  ~SharedHfWCycleGraph() { release(); }
};

struct HfLeafEpoch {
  bool valid = false;
  bool is_leaf = true;
  bool wcycle_mode = false;
  int level = -1;
  int ng = 0;
  std::uint64_t lvl_gen = 0;
  std::uint64_t par_gen = 0;
  std::uint64_t sib_ep = 0;
  std::uint64_t child_sib_ep = 0;
  std::uint64_t part_hier_ep = 0;
  std::uint64_t part_layout_ep = 0;
  const grid *first_grid = nullptr;
  std::uint64_t first_grid_id = 0;
  std::vector<const Real *> bound_flux_dsts;
  std::vector<const Real *> bound_baryon_slabs;
  std::vector<const Real *> bound_old_baryon_slabs;
  std::vector<const Real *> bound_old_accel_slabs;
  std::vector<const Real *> bound_pot_slabs;
  std::vector<const Real *> bound_subflux_slabs;
  std::vector<const Real *> bound_parent_new;
  std::vector<const Real *> bound_parent_old;
  std::vector<const Real *> bound_parent_acc_new;
  std::vector<const Real *> bound_parent_acc_old;
  std::vector<int> bound_pstore_rel;
  const enzo::grav::MGPersistentCtrl *mg_d_ctrl = nullptr;
  const enzo::ppm::PpmGridDesc *ppm_d_descs = nullptr;
  const enzo::cfl::CflGridDesc *cfl_d_descs = nullptr;
  const enzo::part_dev::DepSourceGridDescPOD *dep_d_sd = nullptr;
  std::int32_t dep_p_begin = 0;
  std::int32_t dep_n_particles = 0;
  const enzo::pdf::Pgm1Desc *pdf_d_pgm1 = nullptr;
  const enzo::pdf::BaryDepDesc *pdf_d_bd = nullptr;
  const enzo::pdf::GravOverlapBoxDesc *pdf_d_ov = nullptr;
  const enzo::pdf::GravOverlapBoxDesc *pdf_d_comf = nullptr;
  const enzo::accel::GravPotAccelGridDesc *grav_d_pg = nullptr;
  const enzo::sbc::InterpSubDesc *sbc_d_subs = nullptr;
  const enzo::sbc::InterpSubDesc *sab_d_subs = nullptr;
  const enzo::amr::HaloCopyBlock *sbc_sib_d_blocks = nullptr;
  const enzo::amr::HaloCopyBlock *sab_sib_d_blocks = nullptr;
  const enzo::part_dev::StarFilterTilePOD *sf_d_tiles = nullptr;
  const enzo::ufg::FluxCorrectMeta *ufg_d_meta = nullptr;
  const enzo::ufg::ProjPairDesc *ufg_proj_d_pairs = nullptr;

  std::optional<enzo::staging::StagingPack> pack;
  enzo::staging::Slice<enzo::ppm::PpmSubgridFaceDesc> sl_sf[3]{};
  HfLeafLiveState h_live_template{};
  HfStepBind h_bind_template{};
  enzo::grav::MgGraphLiveBind h_mg_bind_template{};
  enzo::ppm::PpmGraphLiveBind h_ppm_bind_template{};
  enzo::cooling::HfCoolBind h_cool_bind_template{};
  SharedHfGraphKey graph_key{};

  // Persistent flux-add descriptors (reused by mid-step star bailout handler too).
  const enzo::pdf::FluxAddDesc *d_flux_add_descs = nullptr;
  const std::int32_t *d_flux_add_toffs = nullptr;
  std::int32_t n_flux_add = 0;
  std::int32_t flux_add_tiles = 0;
  std::uint8_t *d_star_flags = nullptr;
  std::int32_t n_star_grids = 0;

  // Grow-only pooled device scratch reused across RebuildHierarchy epochs (zero churn).
  void *d_subflux_arena = nullptr;
  std::size_t subflux_arena_bytes = 0;
  void *d_cool_queue = nullptr;
  std::size_t cool_queue_bytes = 0;

  void invalidate_meta() noexcept {
    valid = false;
    pack.reset();
    for (int d = 0; d < 3; ++d) {
      sl_sf[d] = enzo::staging::Slice<enzo::ppm::PpmSubgridFaceDesc>{};
    }
    d_flux_add_descs = nullptr;
    d_flux_add_toffs = nullptr;
    n_flux_add = 0;
    flux_add_tiles = 0;
    d_star_flags = nullptr;
    n_star_grids = 0;
    bound_flux_dsts.clear();
    bound_baryon_slabs.clear();
    bound_old_baryon_slabs.clear();
    bound_old_accel_slabs.clear();
    bound_pot_slabs.clear();
    bound_subflux_slabs.clear();
    bound_parent_new.clear();
    bound_parent_old.clear();
    bound_parent_acc_new.clear();
    bound_parent_acc_old.clear();
  }

  void release() noexcept {
    invalidate_meta();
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
  bool full_physics_level_eligible[kMaxGraphHierarchyDepth] = {};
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
  HfLeafEpoch level_epochs[kMaxGraphHierarchyDepth];
  HfLeafEpoch wcycle_epochs[kMaxGraphHierarchyDepth];
  std::vector<std::unique_ptr<SharedHfGraph>> shared_graphs;
  std::vector<std::unique_ptr<SharedHfWCycleGraph>> shared_wcycle_graphs;
#endif

  HostFreeRuntimeState() noexcept { g_hf_state_alive.store(true, std::memory_order_release); }

  void invalidate_levels(int min_level) noexcept {
    engine.invalidate_epoch();
#if defined(ENZO_GPU_GRAPHS)
    const int lo = std::max(0, min_level);
    for (int l = lo; l < kMaxGraphHierarchyDepth; ++l) {
      level_epochs[l].invalidate_meta();
      wcycle_epochs[l].invalidate_meta();
    }
    // Rebuilding level `min_level` can also alter parent-level (`min_level - 1`) subgrid
    // fluxes, child overlap descriptors, and star-filter coverage boxes.
    if (min_level > 0 && min_level - 1 < kMaxGraphHierarchyDepth) {
      level_epochs[min_level - 1].invalidate_meta();
      wcycle_epochs[min_level - 1].invalidate_meta();
    }
#endif
    for (auto &ls : level_stages) {
      if (ls) {
        ls->release();
      }
    }
    level_stages.clear();
  }

  void release_epoch() noexcept {
    engine.invalidate_epoch();
#if defined(ENZO_GPU_GRAPHS)
    for (int l = 0; l < kMaxGraphHierarchyDepth; ++l) {
      level_epochs[l].release();
      wcycle_epochs[l].release();
    }
    shared_graphs.clear();
    shared_wcycle_graphs.clear();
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
  HostFreeEvalSummary sum = st.summary;
#ifdef USE_MPI
  int mpi_inited = 0;
  MPI_Initialized(&mpi_inited);
  if (mpi_inited && NumberOfProcessors > 1) {
    std::uint64_t loc_u64[28 + kHfSummaryMaxDepth * 13] = {};
    std::uint64_t red_u64[28 + kHfSummaryMaxDepth * 13] = {};
    int idx = 0;
    loc_u64[idx++] = sum.epochs_built;
    loc_u64[idx++] = sum.epoch_rebuilds;
    for (int k = 0; k < 6; ++k) loc_u64[idx++] = sum.ep_reb_rsn[k];
    loc_u64[idx++] = sum.subflux_patches;
    loc_u64[idx++] = sum.subtrees_completed;
    loc_u64[idx++] = sum.subtrees_bailed;
    loc_u64[idx++] = sum.subcycles_gpu;
    loc_u64[idx++] = sum.leaf_burst_launches;
    loc_u64[idx++] = sum.wcycle_launches;
    loc_u64[idx++] = sum.wcycle_subcycles_gpu;
    loc_u64[idx++] = sum.leaf_rt_bailouts;
    loc_u64[idx++] = sum.leaf_star_bailouts;
    for (int k = 0; k < 12; ++k) loc_u64[idx++] = sum.leaf_rej[k];
    for (int l = 0; l < kHfSummaryMaxDepth; ++l) {
      loc_u64[idx++] = sum.subcycles_gpu_lvl[l];
      for (int k = 0; k < 12; ++k) loc_u64[idx++] = sum.leaf_rej_lvl[l][k];
    }
    MPI_Reduce(loc_u64, red_u64, idx, MPI_UINT64_T, MPI_SUM, ROOT_PROCESSOR, MPI_COMM_WORLD);
    std::uint32_t loc_masks[2] = {sum.star_rej_mask, sum.pdf_rej_mask};
    std::uint32_t red_masks[2] = {0u, 0u};
    MPI_Reduce(loc_masks, red_masks, 2, MPI_UINT32_T, MPI_BOR, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (MyProcessorNumber != ROOT_PROCESSOR) {
      return;
    }
    idx = 0;
    sum.epochs_built = red_u64[idx++];
    sum.epoch_rebuilds = red_u64[idx++];
    for (int k = 0; k < 6; ++k) sum.ep_reb_rsn[k] = red_u64[idx++];
    sum.subflux_patches = red_u64[idx++];
    sum.subtrees_completed = red_u64[idx++];
    sum.subtrees_bailed = red_u64[idx++];
    sum.subcycles_gpu = red_u64[idx++];
    sum.leaf_burst_launches = red_u64[idx++];
    sum.wcycle_launches = red_u64[idx++];
    sum.wcycle_subcycles_gpu = red_u64[idx++];
    sum.leaf_rt_bailouts = red_u64[idx++];
    sum.leaf_star_bailouts = red_u64[idx++];
    for (int k = 0; k < 12; ++k) sum.leaf_rej[k] = red_u64[idx++];
    for (int l = 0; l < kHfSummaryMaxDepth; ++l) {
      sum.subcycles_gpu_lvl[l] = red_u64[idx++];
      for (int k = 0; k < 12; ++k) sum.leaf_rej_lvl[l][k] = red_u64[idx++];
    }
    sum.star_rej_mask = red_masks[0];
    sum.pdf_rej_mask = red_masks[1];
  } else if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
#endif
  if (!sum.evaluated) {
    return;
  }
  const std::string blk = format_blocker_mask(sum.global_blockers);
  const std::uint64_t tot_sc = sum.subcycles_total_all + sum.subcycles_gpu;
  const double hf_pct =
      (tot_sc > 0) ? (100.0 * static_cast<double>(sum.subcycles_gpu) /
                      static_cast<double>(tot_sc))
                   : 0.0;
  std::printf(
      "[OMP_GPU_GRAPH_HF] mode=%d l_max=%d active_l_crit=%d rec_l_cut=%d "
      "free_vram=%.1fMiB SMs=%d evals=%llu epochs=%llu ep_reb=%llu(v=%llu,g=%llu,c=%llu,p=%llu,s=%llu,b=%llu) "
      "sf_patch=%llu done=%llu "
      "bailed=%llu gpu_subcyc=%llu tot_subcyc=%llu hf_pct=%.2f%% bursts=%llu wcycle=%llu(sc=%llu) "
      "rt_bail=%llu star_bail=%llu blockers=[%s]\n",
      sum.mode, sum.l_max, sum.active_l_crit, sum.rec_l_cut,
      static_cast<double>(st.last_free_vram) / (1024.0 * 1024.0), st.last_num_sms,
      static_cast<unsigned long long>(sum.eval_count),
      static_cast<unsigned long long>(sum.epochs_built),
      static_cast<unsigned long long>(sum.epoch_rebuilds),
      static_cast<unsigned long long>(sum.ep_reb_rsn[0]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[1]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[2]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[3]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[4]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[5]),
      static_cast<unsigned long long>(sum.subflux_patches),
      static_cast<unsigned long long>(sum.subtrees_completed),
      static_cast<unsigned long long>(sum.subtrees_bailed),
      static_cast<unsigned long long>(sum.subcycles_gpu),
      static_cast<unsigned long long>(tot_sc), hf_pct,
      static_cast<unsigned long long>(sum.leaf_burst_launches),
      static_cast<unsigned long long>(sum.wcycle_launches),
      static_cast<unsigned long long>(sum.wcycle_subcycles_gpu),
      static_cast<unsigned long long>(sum.leaf_rt_bailouts),
      static_cast<unsigned long long>(sum.leaf_star_bailouts), blk.c_str());
  std::printf(
      "[OMP_GPU_GRAPH_HF_REJ] gate=%llu star=%llu(0x%x) cfl=%llu ppm=%llu sbc=%llu dep=%llu "
      "pdf=%llu(0x%x) mg=%llu grav=%llu sab=%llu sf=%llu bld=%llu\n",
      static_cast<unsigned long long>(sum.leaf_rej[0]),
      static_cast<unsigned long long>(sum.leaf_rej[1]), sum.star_rej_mask,
      static_cast<unsigned long long>(sum.leaf_rej[2]),
      static_cast<unsigned long long>(sum.leaf_rej[3]),
      static_cast<unsigned long long>(sum.leaf_rej[4]),
      static_cast<unsigned long long>(sum.leaf_rej[5]),
      static_cast<unsigned long long>(sum.leaf_rej[6]), sum.pdf_rej_mask,
      static_cast<unsigned long long>(sum.leaf_rej[7]),
      static_cast<unsigned long long>(sum.leaf_rej[8]),
      static_cast<unsigned long long>(sum.leaf_rej[9]),
      static_cast<unsigned long long>(sum.leaf_rej[10]),
      static_cast<unsigned long long>(sum.leaf_rej[11]));
  for (int l = 0; l <= sum.l_max && l < kMaxGraphHierarchyDepth; ++l) {
    if (st.level_ng[l] <= 0) {
      continue;
    }
    const std::string lblk = format_blocker_mask(st.level_blockers[l]);
    const bool in_rec = (sum.rec_l_cut >= 0 && l >= sum.rec_l_cut);
    const bool in_act = (sum.active_l_crit >= 0 && l >= sum.active_l_crit);
    const std::uint64_t gsc = (l < kHfSummaryMaxDepth) ? sum.subcycles_gpu_lvl[l] : 0u;
    const std::uint64_t hsc = (l < kHfSummaryMaxDepth) ? sum.subcycles_host_lvl[l] : 0u;
    std::printf(
        "[OMP_GPU_GRAPH_HF_LVL] L%d: grids=%d active_cells=%zu est_vram=%.1fMiB "
        "host_free=%s rec_cut=%s gpu_sc=%llu host_sc=%llu blockers=[%s]",
        l, st.level_ng[l], st.level_active_cells[l],
        static_cast<double>(st.level_est_vram[l]) / (1024.0 * 1024.0), in_act ? "ACTIVE" : "HOST",
        in_rec ? "YES" : "NO", static_cast<unsigned long long>(gsc),
        static_cast<unsigned long long>(hsc), lblk.c_str());
    if (in_act && l < kHfSummaryMaxDepth) {
      const auto &rl = sum.leaf_rej_lvl[l];
      std::printf(
          " rej(g=%llu,st=%llu,cfl=%llu,ppm=%llu,sbc=%llu,dep=%llu,pdf=%llu,mg=%llu,gr=%llu,sab=%llu,sf=%llu,bld=%llu)",
          static_cast<unsigned long long>(rl[0]), static_cast<unsigned long long>(rl[1]),
          static_cast<unsigned long long>(rl[2]), static_cast<unsigned long long>(rl[3]),
          static_cast<unsigned long long>(rl[4]), static_cast<unsigned long long>(rl[5]),
          static_cast<unsigned long long>(rl[6]), static_cast<unsigned long long>(rl[7]),
          static_cast<unsigned long long>(rl[8]), static_cast<unsigned long long>(rl[9]),
          static_cast<unsigned long long>(rl[10]), static_cast<unsigned long long>(rl[11]));
    }
    std::printf("\n");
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
    st.invalidate_levels(min_level);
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

void record_host_subcycle_executed(int level) noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &sum = hf_state().summary;
  ++sum.subcycles_total_all;
  if (level >= 0 && level < kHfSummaryMaxDepth) {
    ++sum.subcycles_host_lvl[level];
  }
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
  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  if (!st.registered) {
    st.registered = true;
    register_cache_invalidator(&invalidate_host_free_subtree_cache);
    register_level_cache_invalidator(&invalidate_hf_from_level);
    enzo::device_pool::register_vram_cache_evictor(&evict_hf_vram_cache);
    enzo_omp::register_collective_profile_reporter(&print_host_free_profile);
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
      const bool owned_here = (g->ReturnProcessorNumber() == MyProcessorNumber);
      if (!owned_here) {
        rank_local = false;
      }
      if (owned_here && g->ReturnNumberOfParticles() > 0) {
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
      if (owned_here && g->GetDeviceBaryonSlab() == nullptr) {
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
    // Full-physics Tier A SharedHfGraph clears SelfGravity, Cooling, Particles, Stars,
    // RT (via pre-step bailout), and SBC_Parent/Sib on fine levels (L_min..L_max)
    // whenever grids <= fp_max_grids and AdaptiveHostFreeController's hardware SM/VRAM gates pass.
    // On multi-rank MPI runs, live single-owner consolidation (all grids + parents on 1 rank) is
    // verified dynamically at burst entry and synchronized via one compact MPI_Bcast.
    const bool fp_opt_in = (parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS", 1) != 0);
    const int fp_min_level = std::max(1, parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS_MIN_LEVEL", 1));
    const int fp_max_grids =
        std::min(kHfLeafMaxGrids, std::max(1, parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS_MAX_GRIDS",
                                                            kHfLeafMaxGrids)));
    const std::size_t max_fp_cells =
        st.cfg.launch_bound_cells_per_sm * static_cast<std::size_t>(num_sms);
    const bool allow_multirank_fp =
        (NumberOfProcessors <= 1 && rank_local) ||
        (NumberOfProcessors > 1 && parse_env_int("ENZO_HOST_FREE_MULTIRANK_SINGLE_OWNER", 1) != 0);
    const bool fp_lvl_ok =
        (fp_opt_in && l >= fp_min_level && l <= l_max && ng > 0 && ng <= fp_max_grids &&
         active_cells < max_fp_cells && st.cfg.mode != 0 && allow_multirank_fp &&
         all_device_valid && be != nullptr && be->supports_conditional_nodes() &&
         !enzo::target::unified_memory_compiled() && (g_block & kHfBlockNonPpmHydro) == 0u &&
         (g_block & kHfBlockBackend) == 0u && MetaData->TopGridRank == 3 &&
         !StarFormationOncePerRootGridTimeStep && !GadgetEquilibriumCooling &&
         !IsotropicConduction && !AnisotropicConduction && EnabledActiveParticlesCount == 0 &&
         !UsePoissonDivergenceCleaning && !UseGasDrag &&
         (MetalCooling != CEN_METAL_COOLING) && (ProblemType != 62) &&
         (RadiationFieldType == 0 || RadiationFieldType == 14));
    if (fp_lvl_ok) {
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
    lt.rank_local = (rank_local || fp_lvl_ok);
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
  std::uint64_t elig_mask = 0u;
  for (int l = 0; l < kMaxGraphHierarchyDepth; ++l) {
    const bool ok_l = (st.cfg.mode != 0 && g_block != kHfBlockNone && act_dec.active &&
                       l >= act_dec.l_crit && l <= l_max && st.level_blockers[l] == kHfBlockNone);
    st.full_physics_level_eligible[l] = ok_l;
    if (ok_l && l < 64) {
      elig_mask |= (std::uint64_t(1) << static_cast<unsigned>(l));
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::uint64_t global_elig_mask = elig_mask;
    MPI_Allreduce(&elig_mask, &global_elig_mask, 1, MPI_UINT64_T, MPI_BAND, MPI_COMM_WORLD);
    elig_mask = global_elig_mask;
    for (int l = 0; l < kMaxGraphHierarchyDepth; ++l) {
      st.full_physics_level_eligible[l] =
          (l < 64) && ((elig_mask & (std::uint64_t(1) << static_cast<unsigned>(l))) != 0u);
    }
  }
#endif
  g_hf_eligible_mask.store(elig_mask, std::memory_order_release);
  ++st.summary.eval_count;
#endif
}

bool is_level_host_free_eligible(int level) noexcept {
  if (level <= 0 || level >= 64) {
    return false;
  }
  return (g_hf_eligible_mask.load(std::memory_order_acquire) &
          (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u;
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

  std::unique_lock<std::mutex> lock(hf_mutex());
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

enum class StarQuietMode : std::uint8_t {
  kBlocked = 0,
  kHostStarTail = 1,
  kCompletelyQuiet = 2,
};

StarQuietMode classify_star_feedback_on_level(LevelHierarchyEntry *LevelArray[], int level,
                                              Coord t_start, Coord t_end,
                                              std::uint32_t &mask_out,
                                              bool post_rt_step = false) {
  if (!(StarParticleCreation || StarParticleFeedback) || G_TotalNumberOfStars <= 0) {
    return StarQuietMode::kCompletelyQuiet;
  }
  if (STARMAKE_METHOD(SINK_PARTICLE) || STARMAKE_METHOD(MBH_PARTICLE) || MBHFeedback != 0 ||
      MBHAccretion > 0 || StarFormationOncePerRootGridTimeStep) {
    mask_out |= 1u << 0;
    return StarQuietMode::kBlocked;
  }
  auto &table = enzo::particles::RankStarTable::instance();
  if (table.global_summary_dirty()) {
    if (enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false) ==
        FAIL) {
      mask_out |= 1u << 1;
      return StarQuietMode::kBlocked;
    }
  }
  if (!post_rt_step &&
      (NextParticleID != table.last_merge_checked_next_id() ||
       (MBHCombineRadius > static_cast<Real>(0) && table.global_mbh_count() > 1))) {
    mask_out |= 1u << 1;
    return StarQuietMode::kBlocked;
  }
  const auto &fs = table.ensure_fast_summary();
  if (!post_rt_step && fs.any_dirty_to_particle) {
    mask_out |= 1u << 6;
    return StarQuietMode::kBlocked;
  }
  if (level >= 0 && level < 64 &&
      ((fs.normal_star_level_mask & (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u)) {
    mask_out |= 1u << 8;
    return StarQuietMode::kBlocked;
  }

  Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
  if (GetUnits(&du, &lu, &tu, &time_u, &vu, t_start) == FAIL) {
    mask_out |= 1u << 9;
    return StarQuietMode::kBlocked;
  }
  const Real inv_myr_code = time_u / static_cast<Real>(Myr_s);
  const double inv_myr_d = static_cast<double>(time_u) / Myr_s;
  const double sn_start_dt = static_cast<double>(enzo::star::kStarClusterSNeStartMyr) / inv_myr_d;
  const double sn_end_dt = static_cast<double>(enzo::star::kStarClusterSNeEndMyr) / inv_myr_d;
  const double inv_lu = (static_cast<double>(lu) > 0.0) ? (1.0 / static_cast<double>(lu)) : 1.0;
  const double r_cl = static_cast<double>(StarClusterSNRadius) * pc_cm * inv_lu;
  const double r_sn = static_cast<double>(PopIIISupernovaRadius) * pc_cm * inv_lu;
  const Coord check_r = static_cast<Coord>(std::max({r_cl, r_sn, 1.0e-7}));
  const double star_dx_lvl =
      (LevelArray[level] != nullptr && LevelArray[level]->GridData != nullptr)
          ? static_cast<double>(LevelArray[level]->GridData->GetCellWidthSafe(0))
          : 0.0;
  const bool cl_sphere_check = (star_dx_lvl > 0.0 && r_cl >= 2.0 * star_dx_lvl);
  const double dt_win = (t_end > t_start) ? static_cast<double>(t_end - t_start) : 0.0;
  const bool has_child_lvl =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY && LevelArray[level + 1] != nullptr);
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  bool aabb_ready = false;
  auto ensure_aabb = [&]() {
    if (!aabb_ready) {
      aabb.ensure_built(LevelArray, level, has_child_lvl ? (level + 1) : level);
      aabb_ready = true;
    }
  };
  auto star_disp_bound = [&](const enzo::particles::StarRecordPOD &r) noexcept -> double {
    const double v_l1 = std::fabs(static_cast<double>(r.vel[0])) +
                        std::fabs(static_cast<double>(r.vel[1])) +
                        std::fabs(static_cast<double>(r.vel[2]));
    return v_l1 * dt_win + 1.0e-9;
  };
  // Exact match to StarParticleInitialize.C Step 4 classic-POD feedback-flag update at t_start.
  auto expected_init_flag = [&](const enzo::particles::StarRecordPOD &rec) noexcept -> int {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (abs_t == PopII) {
      if (rec.type > 0) {
        const Real age_myr = static_cast<Real>(t_start - rec.birth_time) * inv_myr_code;
        return ((age_myr > enzo::star::kStarClusterSNeStartMyr &&
                 age_myr < enzo::star::kStarClusterSNeEndMyr) ||
                StarClusterUnresolvedModel)
                   ? CONT_SUPERNOVA
                   : NO_FEEDBACK;
      }
      return FORMATION;
    }
    if (abs_t == PopIII) {
      if (rec.feedback_flag != DEATH && rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
        if (rec.type < 0) {
          return FORMATION;
        }
        if (t_start > static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime)) {
          return enzo::star::WillPopIIIExplode(static_cast<double>(rec.mass_msun),
                                               PopIIISupernovaExplosions == TRUE)
                     ? SUPERNOVA
                     : NO_FEEDBACK;
        }
        return NO_FEEDBACK;
      }
      return rec.feedback_flag;
    }
    if (abs_t == BlackHole) {
      return NO_FEEDBACK;
    }
    if (abs_t == SimpleSource) {
      return (rec.type < 0) ? FORMATION : NO_FEEDBACK;
    }
    if (abs_t == PopIII_CF) {
      return (rec.type < 0) ? COLOR_FIELD : NO_FEEDBACK;
    }
    return rec.feedback_flag;
  };

  bool need_host_star_tail =
      (fs.any_accrete_any_level || (!has_child_lvl && fs.any_accrete_finest) ||
       fs.any_finalize_step6);
  for (const auto &rec : table.records()) {
    const int abs_t = enzo::abs(static_cast<int>(rec.type));
    if (rec.indiv_sidecar_idx >= 0 ||
        !(abs_t == PopII || abs_t == PopIII || abs_t == BlackHole || abs_t == SimpleSource ||
          abs_t == PopIII_CF)) {
      mask_out |= 1u << 2;
      return StarQuietMode::kBlocked;
    }
    if (!post_rt_step && expected_init_flag(rec) != rec.feedback_flag) {
      mask_out |= 1u << 10;
      return StarQuietMode::kBlocked;
    }
    const bool is_steady_cont_sn =
        (abs_t == PopII && !StarClusterUnresolvedModel && rec.type > 0 &&
         rec.feedback_flag == CONT_SUPERNOVA &&
         t_start > static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt) &&
         t_end < static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt) &&
         t_end < static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime));
    if (rec.level == level) {
      if (rec.type < 0) {
        need_host_star_tail = true;
        continue;
      }
      const Coord t_dead = static_cast<Coord>(rec.birth_time) + static_cast<Coord>(rec.lifetime);
      if (t_end >= t_dead) {
        need_host_star_tail = true;
        continue;
      }
      if (is_steady_cont_sn) {
        if (cl_sphere_check) {
          ensure_aabb();
          const double disp = star_disp_bound(rec);
          const bool outside_lvl =
              (r_cl > disp) &&
              !aabb.sphere_contained(level, rec.pos, static_cast<Real>(r_cl - disp));
          const bool inside_child =
              has_child_lvl &&
              aabb.sphere_contained(level + 1, rec.pos, static_cast<Real>(r_cl + disp));
          if (outside_lvl || inside_child) {
            continue;
          }
        }
        need_host_star_tail = true;
        continue;
      }
      if (rec.feedback_flag != NO_FEEDBACK && rec.feedback_flag != DEATH &&
          rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
        need_host_star_tail = true;
        continue;
      }
      if (abs_t == PopII && !StarClusterUnresolvedModel) {
        const Coord t_s = static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_start_dt);
        const Coord t_e = static_cast<Coord>(static_cast<double>(rec.birth_time) + sn_end_dt);
        if ((t_end > t_s && t_start < t_e)) {
          need_host_star_tail = true;
          continue;
        }
      }
      continue;
    }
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
      ensure_aabb();
      if (aabb.sphere_contained(level, rec.pos, static_cast<Real>(check_r))) {
        if (is_steady_cont_sn) {
          if (has_child_lvl) {
            const double disp = star_disp_bound(rec);
            if (aabb.sphere_contained(level + 1, rec.pos, static_cast<Real>(r_cl + disp))) {
              continue;
            }
          }
          need_host_star_tail = true;
          continue;
        }
        need_host_star_tail = true;
        continue;
      }
    }
  }
  return need_host_star_tail ? StarQuietMode::kHostStarTail : StarQuietMode::kCompletelyQuiet;
}

bool leaf_epoch_pointers_match(const HfLeafEpoch &ep, bool is_leaf, bool wcycle_mode,
                               HierarchyEntry *Grids[], const std::vector<int> &hydro_order, int ng,
                               int level, const CflCacheSnap &cfl, const DepPartCacheSnap &dep,
                               const PdfCachesSnap &pdf, const MgCacheSnap &mg,
                               const GravAccelCacheSnap &grav, const PpmCacheSnap &ppm,
                               const SbcParentCacheSnap &sbc_par, const SibHaloCacheSnap &sbc_sib,
                               const SbcParentCacheSnap &sab_par, const SibHaloCacheSnap &sab_sib,
                               const StarFilterCacheSnap &star_filt,
                               const std::vector<Real *> &flat_sf_slabs,
                               const UfgFluxCacheSnap *ufg_flux = nullptr,
                               const UfgProjCacheSnap *ufg_proj = nullptr,
                               bool *only_subflux_changed_out = nullptr,
                               int *fail_rsn_out = nullptr) noexcept {
  auto fail_r = [&](int r) noexcept -> bool {
    if (fail_rsn_out != nullptr) {
      *fail_rsn_out = r;
    }
    return false;
  };
  if (only_subflux_changed_out != nullptr) {
    *only_subflux_changed_out = false;
  }
  if (!ep.valid || ep.is_leaf != is_leaf || ep.wcycle_mode != wcycle_mode || ep.level != level ||
      ep.ng != ng) {
    return fail_r(0);
  }
  const std::uint64_t lg = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t pg = enzo::device_pool::level_epoch_cache_generation(level - 1);
  const std::uint64_t se = GetLevelSiblingEpoch(level);
  const std::uint64_t cse =
      (!is_leaf && level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  auto &pstore = enzo::particles::RankParticleStore::instance();
  const enzo::ufg::FluxCorrectMeta *u_meta = (ufg_flux != nullptr) ? ufg_flux->d_meta : nullptr;
  const enzo::ufg::ProjPairDesc *u_proj = (ufg_proj != nullptr) ? ufg_proj->d_pairs : nullptr;
  if (ep.lvl_gen != lg || ep.par_gen != pg || ep.sib_ep != se || ep.child_sib_ep != cse ||
      ep.first_grid != Grids[0]->GridData ||
      ep.first_grid_id != Grids[0]->GridData->GetGridInstanceID()) {
    return fail_r(1);
  }
  if (ep.cfl_d_descs != cfl.d_descs || ep.dep_d_sd != dep.d_sd ||
      ep.dep_p_begin != dep.p_begin || ep.dep_n_particles != dep.n_dep_particles ||
      ep.pdf_d_pgm1 != pdf.d_pgm1_descs || ep.pdf_d_bd != pdf.d_bd || ep.pdf_d_ov != pdf.d_ov ||
      ep.pdf_d_comf != pdf.d_comf_boxes || ep.mg_d_ctrl != mg.d_ctrl ||
      ep.grav_d_pg != grav.d_pg || ep.ppm_d_descs != ppm.d_descs ||
      ep.sbc_d_subs != sbc_par.d_subs || ep.sab_d_subs != sab_par.d_subs ||
      ep.sbc_sib_d_blocks != sbc_sib.d_blocks || ep.sab_sib_d_blocks != sab_sib.d_blocks ||
      ep.sf_d_tiles != star_filt.d_tiles || ep.ufg_d_meta != u_meta ||
      ep.ufg_proj_d_pairs != u_proj) {
    return fail_r(2);
  }
  // Verify exact live RankParticleStore slice & device pointers for `level` instead of
  // invalidating on global GetHierarchySiblingEpoch()/grid_layout_epoch() bumps from finer levels.
  if (pstore.is_initialized()) {
    const auto hv = pstore.host_view();
    const int pbeg = hv.level_offsets[level];
    const int pcnt = hv.level_offsets[level + 1] - pbeg;
    const int pgf = pstore.level_first_grid(level);
    const int png = std::max(0, pstore.level_first_grid(level + 1) - pgf);
    if (ep.h_bind_template.part_lvl_beg != static_cast<std::int32_t>(pbeg) ||
        ep.h_bind_template.part_lvl_cnt != static_cast<std::int32_t>(pcnt) ||
        ep.h_bind_template.part_g_first != static_cast<std::int32_t>(pgf) ||
        ep.h_bind_template.part_num_lvl_grids != static_cast<std::int32_t>(png)) {
      return fail_r(3);
    }
    const bool need_dep_p = (dep.valid && dep.n_dep_particles > 0);
    if (pcnt > 0 || need_dep_p) {
      const auto pv = pstore.device_view();
      if (ep.h_bind_template.p_pos[0] != pv.pos[0] || ep.h_bind_template.p_pos[1] != pv.pos[1] ||
          ep.h_bind_template.p_pos[2] != pv.pos[2] || ep.h_bind_template.p_vel[0] != pv.vel[0] ||
          ep.h_bind_template.p_vel[1] != pv.vel[1] || ep.h_bind_template.p_vel[2] != pv.vel[2] ||
          ep.h_bind_template.p_mass != pv.mass || ep.h_bind_template.p_type != pv.type ||
          ep.h_bind_template.p_gidx != pv.local_grid_idx) {
        return fail_r(3);
      }
      if (pcnt > 0 && SelfGravity &&
          (ep.h_bind_template.p_acc[0] != pv.acc[0] || ep.h_bind_template.p_acc[1] != pv.acc[1] ||
           ep.h_bind_template.p_acc[2] != pv.acc[2])) {
        return fail_r(3);
      }
    }
    if (pcnt > 0 && SelfGravity &&
        static_cast<int>(ep.bound_pstore_rel.size()) != ng) {
      return fail_r(3);
    }
  } else if (ep.h_bind_template.part_lvl_cnt != 0) {
    return fail_r(3);
  }
  if (static_cast<int>(ep.bound_baryon_slabs.size()) != ng) {
    return fail_r(5);
  }
  bool subflux_changed = false;
  if (!is_leaf && !wcycle_mode) {
    if (ep.bound_subflux_slabs.size() != flat_sf_slabs.size()) {
      return fail_r(4);
    }
    for (std::size_t i = 0; i < flat_sf_slabs.size(); ++i) {
      if (ep.bound_subflux_slabs[i] != flat_sf_slabs[i]) {
        if (only_subflux_changed_out == nullptr || ppm.subfaces_stale || !ep.pack.has_value()) {
          return fail_r(4);
        }
        subflux_changed = true;
        break;
      }
    }
  }
  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    grid *g = Grids[g1]->GridData;
    grid *par = (Grids[g1]->ParentGrid != nullptr) ? Grids[g1]->ParentGrid->GridData : nullptr;
    if (g == nullptr || par == nullptr) {
      return fail_r(5);
    }
    if (g->GetDeviceBaryonSlab() != ep.bound_baryon_slabs[static_cast<std::size_t>(li)]) {
      return fail_r(5);
    }
    if (!is_leaf) {
      if (g->GetDeviceOldBaryonSlab() != ep.bound_old_baryon_slabs[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
      if (SelfGravity &&
          g->GetDeviceOldAccelSlab() != ep.bound_old_accel_slabs[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
      if (wcycle_mode && SelfGravity &&
          g->GetDevicePotentialField() != ep.bound_pot_slabs[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
    }
    if (is_leaf || wcycle_mode) {
      const fluxes *bf = g->ReturnBoundaryFluxesPtr();
      const Real *bf_d = (bf != nullptr) ? bf->FluxDeviceSlab : nullptr;
      if (bf_d != ep.bound_flux_dsts[static_cast<std::size_t>(li)]) {
        return fail_r(5);
      }
    }
    if (par->GetDeviceBaryonSlab() != ep.bound_parent_new[static_cast<std::size_t>(li)] ||
        par->GetDeviceOldBaryonSlab() != ep.bound_parent_old[static_cast<std::size_t>(li)]) {
      return fail_r(5);
    }
    if (SelfGravity &&
        (par->GetDeviceAccelSlab() != ep.bound_parent_acc_new[static_cast<std::size_t>(li)] ||
         (ep.bound_parent_acc_old[static_cast<std::size_t>(li)] != nullptr &&
          par->GetDeviceOldAccelSlab() != ep.bound_parent_acc_old[static_cast<std::size_t>(li)]))) {
      return fail_r(5);
    }
    if (!ep.bound_pstore_rel.empty() &&
        (g->GetParticleStoreLocalGridIdx() - ep.h_bind_template.part_g_first) !=
            ep.bound_pstore_rel[static_cast<std::size_t>(li)]) {
      return fail_r(3);
    }
  }
  if (subflux_changed && only_subflux_changed_out != nullptr) {
    *only_subflux_changed_out = true;
  }
  return true;
}

bool build_full_physics_leaf_epoch(GpuGraphBackend *be, HfLeafEpoch &ep, bool is_leaf,
                                   bool wcycle_mode, TopGridData *MetaData,
                                   HierarchyEntry *Grids[], const std::vector<int> &hydro_order,
                                   int ng, int level, const CflCacheSnap &cfl,
                                   const DepPartCacheSnap &dep, const PdfCachesSnap &pdf,
                                   const MgCacheSnap &mg, const GravAccelCacheSnap &grav,
                                   const SbcParentCacheSnap &sab_par,
                                   const SibHaloCacheSnap &sab_sib, const PpmCacheSnap &ppm,
                                   const StarFilterCacheSnap &star_filt,
                                   const SbcParentCacheSnap &sbc_par,
                                   const SibHaloCacheSnap &sbc_sib,
                                   const std::vector<Real *> &flat_sf_slabs,
                                   const std::vector<int> &flat_sf_grid_idx,
                                   const std::vector<int> &flat_sf_nfields,
                                   const UfgFluxCacheSnap *ufg_flux = nullptr,
                                   const UfgProjCacheSnap *ufg_proj = nullptr) {
  ep.invalidate_meta();

  grid *fg = Grids[0]->GridData;
  grid *fg_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg == nullptr || fg_par == nullptr) {
    return false;
  }
  if (SelfGravity && mg.valid && mg.num_light != mg.num_patches) {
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
    const bool need_dep_p = (dep.valid && dep.n_dep_particles > 0);
    if (part_lvl_cnt > 0 || need_dep_p) {
      if (part_lvl_cnt > 0) {
        pstore.require_level_on_device(level, enzo::target::AccessMode::kReadWrite);
        if (SelfGravity) {
          pstore.ensure_accel_capacity(/*include_pot=*/false, /*on_device=*/true);
          pstore.require_accel_level_on_device(level, enzo::target::AccessMode::kReadWrite);
        }
      }
      if (need_dep_p && dep.n_dep_particles > part_lvl_cnt) {
        for (int ls = level + 1; ls < MAX_DEPTH_OF_HIERARCHY; ++ls) {
          if (hv.level_offsets[ls + 1] > hv.level_offsets[ls]) {
            pstore.require_level_on_device(ls, enzo::target::AccessMode::kReadOnly);
          }
        }
      }
      pview = pstore.device_view();
      if (pview.pos[0] == nullptr || pview.vel[0] == nullptr || pview.mass == nullptr ||
          pview.type == nullptr || pview.local_grid_idx == nullptr ||
          (part_lvl_cnt > 0 && SelfGravity &&
           (pview.acc[0] == nullptr || pview.acc[1] == nullptr || pview.acc[2] == nullptr))) {
        ep.release();
        return false;
      }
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

  // 2. Build MG unscaled RHS constants (GravitationalConstant * inv_vol * gmf_cs^2)
  // in Grids[0..ng-1] order (matching PrepareDensityField's unsorted GPU local_pot_grids).
  std::vector<Real> h_mg_rhs_base;
  if (SelfGravity && mg.has_rhs_scales && mg.num_patches == ng) {
    h_mg_rhs_base.resize(static_cast<std::size_t>(ng), Real(0.0));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const FLOAT gcs = g->ReturnGravitatingMassFieldCellSize();
      const int rank = g->GetGridRank();
      double inv_vol = 1.0;
      for (int d = 0; d < rank; ++d) {
        inv_vol *= static_cast<double>(g->ReturnGravitatingMassFieldDimension(d) - 1);
      }
      h_mg_rhs_base[static_cast<std::size_t>(g1)] =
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
  ep.bound_old_baryon_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_old_accel_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_pot_slabs.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_flux_dsts.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_new.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_old.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_acc_new.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_parent_acc_old.resize(static_cast<std::size_t>(ng), nullptr);
  ep.bound_pstore_rel.clear();
  if (SelfGravity && part_lvl_cnt > 0 && part_num_lvl_grids > 0) {
    ep.bound_pstore_rel.resize(static_cast<std::size_t>(ng), -1);
    for (int li = 0; li < ng; ++li) {
      const int g1 = hydro_order[static_cast<std::size_t>(li)];
      ep.bound_pstore_rel[static_cast<std::size_t>(li)] =
          Grids[g1]->GridData->GetParticleStoreLocalGridIdx() - part_g_first;
    }
  }

  struct WcSubfluxSlot {
    grid *parent = nullptr;
    grid *child = nullptr;  // nullptr for exterior boundary slot
    std::size_t elem_off = 0;
    std::size_t elems = 0;
    int li = 0;
    int nbf = 0;
  };
  std::vector<WcSubfluxSlot> wc_slots;
  std::vector<enzo::ppm::PpmSubgridFaceDesc> wc_rebuilt_sf[3];
  auto append_wc_sf = [&](const fluxes &tmp_f, int rank, int nbf, int li,
                          const std::int64_t ggs[3]) {
    if (!ppm.subfaces_stale) {
      return;
    }
    std::size_t dim_off = 0u;
    for (int d = 0; d < rank; ++d) {
      int fsz = 1;
      for (int j = 0; j < rank; ++j) {
        const int len = static_cast<int>(tmp_f.LeftFluxEndGlobalIndex[d][j] -
                                         tmp_f.LeftFluxStartGlobalIndex[d][j] + 1);
        fsz *= (len > 0) ? len : 0;
      }
      const int idim = (d == 0) ? 1 : 0;
      const int jdim = (d == 2) ? 1 : 2;
      enzo::ppm::PpmSubgridFaceDesc fd{};
      fd.d_flux_slab = nullptr;
      fd.h_flux_slab = nullptr;
      fd.dim_offset = dim_off;
      fd.face_size = static_cast<std::size_t>(fsz);
      fd.nfields = nbf;
      fd.fistart = static_cast<int>(tmp_f.RightFluxStartGlobalIndex[d][idim] - ggs[idim]);
      fd.fiend = static_cast<int>(tmp_f.RightFluxEndGlobalIndex[d][idim] - ggs[idim]);
      fd.fjstart = static_cast<int>(tmp_f.RightFluxStartGlobalIndex[d][jdim] - ggs[jdim]);
      fd.fjend = static_cast<int>(tmp_f.RightFluxEndGlobalIndex[d][jdim] - ggs[jdim]);
      fd.lface = static_cast<int>(tmp_f.LeftFluxStartGlobalIndex[d][d] - ggs[d]);
      fd.rface = static_cast<int>(tmp_f.RightFluxStartGlobalIndex[d][d] - ggs[d] + 1);
      fd.grid_idx = li;
      fd.dim = d;
      wc_rebuilt_sf[d].push_back(fd);
      dim_off += 2u * static_cast<std::size_t>(nbf) * static_cast<std::size_t>(fsz);
    }
  };
  auto calc_flux_elems = [](const fluxes &f, int rank, int nbf) -> std::size_t {
    std::size_t tot = 0;
    for (int d = 0; d < rank; ++d) {
      int fsz = 1;
      for (int j = 0; j < rank; ++j) {
        const int len = static_cast<int>(f.LeftFluxEndGlobalIndex[d][j] -
                                         f.LeftFluxStartGlobalIndex[d][j] + 1);
        fsz *= (len > 0) ? len : 0;
      }
      tot += 2u * static_cast<std::size_t>(nbf) * static_cast<std::size_t>(fsz);
    }
    return tot;
  };

  for (int li = 0; li < ng; ++li) {
    const int g1 = hydro_order[static_cast<std::size_t>(li)];
    grid *g = Grids[g1]->GridData;
    grid *par = Grids[g1]->ParentGrid->GridData;
    ep.bound_baryon_slabs[static_cast<std::size_t>(li)] = g->GetDeviceBaryonSlab();
    ep.bound_old_baryon_slabs[static_cast<std::size_t>(li)] = g->GetDeviceOldBaryonSlab();
    ep.bound_old_accel_slabs[static_cast<std::size_t>(li)] =
        SelfGravity ? g->GetDeviceOldAccelSlab() : nullptr;
    ep.bound_pot_slabs[static_cast<std::size_t>(li)] =
        SelfGravity ? g->GetDevicePotentialField() : nullptr;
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
    if (is_leaf || wcycle_mode) {
      fluxes *bf = g->ReturnBoundaryFluxesPtr();
      if (FluxCorrection && bf != nullptr) {
        RequireFluxesOnDevice(bf, g->GetGridRank(), g->ReturnNumberOfBaryonFields(),
                              enzo::target::AccessMode::kReadWrite);
        if (bf->FluxDeviceSlab == nullptr || bf->FluxTotalElems == 0) {
          return false;
        }
        ep.bound_flux_dsts[static_cast<std::size_t>(li)] = bf->FluxDeviceSlab;
        if (is_leaf) {
          sf_elem_offsets[static_cast<std::size_t>(li)] = total_sf_elems;
          sf_elem_counts[static_cast<std::size_t>(li)] = bf->FluxTotalElems;
          total_sf_elems += enzo::target::align_up_elements(bf->FluxTotalElems, sizeof(Real));
        }
      }
    }
    if (wcycle_mode && !is_leaf) {
      const int rank = g->GetGridRank();
      const int nbf = g->ReturnNumberOfBaryonFields();
      std::int64_t ggs[3] = {0, 0, 0};
      if (ppm.subfaces_stale) {
        for (int d = 0; d < rank; ++d) {
          ggs[d] = enzo::nint<std::int64_t>((g->GetGridLeftEdge(d) - DomainLeftEdge[d]) /
                                            g->GetCellWidthSafe(d)) -
                   g->GetGridStartIndex(d);
        }
      }
      int rf[MAX_DIMENSION] = {1, 1, 1};
      for (HierarchyEntry *ch = Grids[g1]->NextGridNextLevel; ch != nullptr;
           ch = ch->NextGridThisLevel) {
        fluxes tmp_f{};
        g->ComputeRefinementFactors(ch->GridData, rf);
        ch->GridData->ReturnFluxDims(tmp_f, rf);
        const std::size_t elems = calc_flux_elems(tmp_f, rank, nbf);
        append_wc_sf(tmp_f, rank, nbf, li, ggs);
        wc_slots.push_back(WcSubfluxSlot{g, ch->GridData, total_sf_elems, elems, li, nbf});
        total_sf_elems += enzo::target::align_up_elements(elems, sizeof(Real));
      }
      {
        fluxes tmp_f{};
        g->ComputeRefinementFactors(g, rf);
        g->ReturnFluxDims(tmp_f, rf);
        const std::size_t elems = calc_flux_elems(tmp_f, rank, nbf);
        append_wc_sf(tmp_f, rank, nbf, li, ggs);
        sf_elem_offsets[static_cast<std::size_t>(li)] = total_sf_elems;
        sf_elem_counts[static_cast<std::size_t>(li)] = elems;
        wc_slots.push_back(WcSubfluxSlot{g, nullptr, total_sf_elems, elems, li, nbf});
        total_sf_elems += enzo::target::align_up_elements(elems, sizeof(Real));
      }
    }
  }
  if (static_cast<std::int32_t>(h_cw_base.size()) != ppm.cw_count) {
    return false;
  }

  if ((is_leaf || wcycle_mode) && total_sf_elems > 0) {
    const std::size_t need_sf = enzo::target::align_up_bytes(total_sf_elems * sizeof(Real));
    if (ep.d_subflux_arena == nullptr || ep.subflux_arena_bytes < need_sf) {
      if (ep.d_subflux_arena != nullptr) {
        enzo::device_pool::free_device_slab(ep.d_subflux_arena, ep.subflux_arena_bytes);
        ep.d_subflux_arena = nullptr;
        ep.subflux_arena_bytes = 0;
      }
      ep.d_subflux_arena = enzo::device_pool::alloc_device_slab(need_sf);
      if (ep.d_subflux_arena == nullptr) {
        ep.invalidate_meta();
        return false;
      }
      ep.subflux_arena_bytes = need_sf;
    }
  }
  auto *d_sf_base = static_cast<Real *>(ep.d_subflux_arena);

  std::vector<enzo::pdf::ZeroSlabDesc> h_sf_zero;
  std::vector<std::size_t> h_sf_zero_offs;
  std::vector<enzo::pdf::ZeroSlabDesc> h_bf_zero;
  std::vector<std::size_t> h_bf_zero_offs;
  std::vector<enzo::pdf::FluxAddDesc> h_flux_add;
  std::vector<std::int32_t> h_flux_add_toffs;
  h_sf_zero_offs.push_back(0);
  h_bf_zero_offs.push_back(0);
  h_flux_add_toffs.push_back(0);
  auto push_zero_slab = [](std::vector<enzo::pdf::ZeroSlabDesc> &descs,
                           std::vector<std::size_t> &offs, void *ptr, std::size_t n_elems) {
    if (ptr == nullptr || n_elems == 0) {
      return;
    }
    const std::size_t b = n_elems * sizeof(Real);
    const bool aligned8 = ((reinterpret_cast<std::uintptr_t>(ptr) & 7u) == 0);
    const std::size_t nw = aligned8 ? (b / sizeof(std::uint64_t)) : 0;
    const std::size_t items =
        aligned8 ? ((b + sizeof(std::uint64_t) - 1) / sizeof(std::uint64_t)) : b;
    const std::size_t off = offs.back();
    descs.push_back(enzo::pdf::ZeroSlabDesc{ptr, b, off, nw});
    offs.push_back(off + items);
  };
  if ((is_leaf || wcycle_mode) && total_sf_elems > 0) {
    if (wcycle_mode && !is_leaf) {
      push_zero_slab(h_sf_zero, h_sf_zero_offs, d_sf_base, total_sf_elems);
    }
    for (int li = 0; li < ng; ++li) {
      const std::size_t cnt = sf_elem_counts[static_cast<std::size_t>(li)];
      const int g1 = hydro_order[static_cast<std::size_t>(li)];
      fluxes *bf = Grids[g1]->GridData->ReturnBoundaryFluxesPtr();
      if (wcycle_mode && FluxCorrection && bf != nullptr && bf->FluxDeviceSlab != nullptr &&
          bf->FluxTotalElems > 0) {
        push_zero_slab(h_bf_zero, h_bf_zero_offs, bf->FluxDeviceSlab, bf->FluxTotalElems);
      }
      if (cnt == 0 || bf == nullptr || bf->FluxDeviceSlab == nullptr) {
        continue;
      }
      if (bf->FluxTotalElems != cnt) {
        ep.invalidate_meta();
        return false;
      }
      Real *d_src = d_sf_base + sf_elem_offsets[static_cast<std::size_t>(li)];
      Real *d_dst = bf->FluxDeviceSlab;
      if (is_leaf) {
        push_zero_slab(h_sf_zero, h_sf_zero_offs, d_src, cnt);
      }
      h_flux_add.push_back(enzo::pdf::FluxAddDesc{d_dst, d_src, static_cast<int>(cnt)});
      enzo::batch::append_tile_offset(h_flux_add_toffs, static_cast<std::int64_t>(cnt), 256);
    }
  }

  // Clone PPM subfaces with d_flux_slab redirected to our private arena (leaf or W-cycle)
  // or to CreateFluxes' pooled GPU SubgridFluxesEstimate slabs (single-level non-leaf).
  std::vector<enzo::ppm::PpmSubgridFaceDesc> h_sf[3];
  bool has_subfaces = false;
  for (int d = 0; d < 3; ++d) {
    h_sf[d] = (wcycle_mode && !is_leaf && ppm.subfaces_stale) ? wc_rebuilt_sf[d] : ppm.h_subfaces[d];
    if (is_leaf) {
      for (auto &sf : h_sf[d]) {
        if (sf.grid_idx < 0 || sf.grid_idx >= ng || d_sf_base == nullptr) {
          ep.invalidate_meta();
          return false;
        }
        sf.d_flux_slab = d_sf_base + sf_elem_offsets[static_cast<std::size_t>(sf.grid_idx)];
        has_subfaces = true;
      }
    } else if (wcycle_mode) {
      if (h_sf[d].size() != wc_slots.size() || d_sf_base == nullptr) {
        ep.invalidate_meta();
        return false;
      }
      for (std::size_t k = 0; k < h_sf[d].size(); ++k) {
        if (h_sf[d][k].grid_idx != wc_slots[k].li || h_sf[d][k].nfields != wc_slots[k].nbf) {
          ep.invalidate_meta();
          return false;
        }
        h_sf[d][k].d_flux_slab = d_sf_base + wc_slots[k].elem_off;
        has_subfaces = true;
      }
    } else {
      if (h_sf[d].size() != flat_sf_slabs.size()) {
        ep.invalidate_meta();
        return false;
      }
      for (std::size_t k = 0; k < h_sf[d].size(); ++k) {
        if (h_sf[d][k].grid_idx != flat_sf_grid_idx[k] ||
            h_sf[d][k].nfields != flat_sf_nfields[k] || flat_sf_slabs[k] == nullptr) {
          ep.invalidate_meta();
          return false;
        }
        h_sf[d][k].d_flux_slab = flat_sf_slabs[k];
        has_subfaces = true;
      }
    }
  }
  if (!is_leaf && !wcycle_mode) {
    ep.bound_subflux_slabs.assign(flat_sf_slabs.begin(), flat_sf_slabs.end());
  }

  // Clone and redirect UFG Flux descriptors into our private d_subflux_arena (W-cycle non-leaf).
  std::vector<enzo::ufg::UfgBfTask> h_ufg_bft;
  std::vector<enzo::ufg::UfgCellTask> h_ufg_ct;
  if (wcycle_mode && !is_leaf) {
    if (ufg_flux == nullptr || !ufg_flux->valid || ufg_proj == nullptr || !ufg_proj->valid ||
        ufg_flux->wave_t_beg.size() > 12u || d_sf_base == nullptr) {
      ep.invalidate_meta();
      return false;
    }
    std::unordered_map<const grid *, Real *> ext_flux_map;
    std::unordered_map<const grid *, std::unordered_map<const grid *, Real *>> sub_flux_map;
    ext_flux_map.reserve(static_cast<std::size_t>(ng) * 2u);
    for (const auto &sl : wc_slots) {
      Real *ptr = d_sf_base + sl.elem_off;
      if (sl.child == nullptr) {
        ext_flux_map[sl.parent] = ptr;
      } else {
        sub_flux_map[sl.parent][sl.child] = ptr;
      }
    }
    h_ufg_bft = ufg_flux->h_bf_tasks;
    for (std::size_t k = 0; k < h_ufg_bft.size(); ++k) {
      const int pi = ufg_flux->bf_pair_idx[k];
      const grid *par = ufg_flux->pair_parents[static_cast<std::size_t>(pi)];
      auto it = ext_flux_map.find(par);
      if (it == ext_flux_map.end()) {
        ep.invalidate_meta();
        return false;
      }
      h_ufg_bft[k].d_bf = it->second;
    }
    h_ufg_ct = ufg_flux->h_cell_tasks;
    for (std::size_t k = 0; k < h_ufg_ct.size(); ++k) {
      const int pi = ufg_flux->cell_pair_idx[k];
      grid *par = ufg_flux->pair_parents[static_cast<std::size_t>(pi)];
      const grid *ch = ufg_flux->pair_children[static_cast<std::size_t>(pi)];
      const bool is_sub = (ufg_flux->pair_is_subling[static_cast<std::size_t>(pi)] != 0u);
      if (is_sub) {
        auto it = ext_flux_map.find(par);
        if (it == ext_flux_map.end()) {
          ep.invalidate_meta();
          return false;
        }
        h_ufg_ct[k].d_init = it->second;
      } else {
        auto itp = sub_flux_map.find(par);
        if (itp == sub_flux_map.end()) {
          ep.invalidate_meta();
          return false;
        }
        auto itc = itp->second.find(ch);
        if (itc == itp->second.end()) {
          ep.invalidate_meta();
          return false;
        }
        h_ufg_ct[k].d_init = itc->second;
      }
      if (h_ufg_ct[k].d_pot != nullptr) {
        Real *dp = par->GetDevicePotentialField();
        if (dp == nullptr) {
          ep.invalidate_meta();
          return false;
        }
        h_ufg_ct[k].d_pot = dp;
      }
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
    const std::size_t need_cq = enzo::target::align_up_bytes(
        std::max<std::size_t>(cool_tot_act, 1u) * sizeof(enzo::cooling::StiffBatchWorkItem));
    if (ep.d_cool_queue == nullptr || ep.cool_queue_bytes < need_cq) {
      if (ep.d_cool_queue != nullptr) {
        enzo::device_pool::free_device_slab(ep.d_cool_queue, ep.cool_queue_bytes);
        ep.d_cool_queue = nullptr;
        ep.cool_queue_bytes = 0;
      }
      ep.d_cool_queue = enzo::device_pool::alloc_device_slab(need_cq);
      if (ep.d_cool_queue == nullptr) {
        ep.invalidate_meta();
        return false;
      }
      ep.cool_queue_bytes = need_cq;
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

  // Build live CopyOld descriptors directly from Grids[0..ng-1] on non-leaf levels so
  // ppm_copy_old_ind is guaranteed to copy current Baryon/Accel slabs into current Old* slabs.
  std::vector<PpmCopyOldDesc> h_copy_old;
  std::vector<std::int32_t> h_copy_toffs;
  if (!is_leaf) {
    h_copy_old.reserve(static_cast<std::size_t>(ng) * (SelfGravity ? 2u : 1u));
    for (int g1 = 0; g1 < ng; ++g1) {
      grid *g = Grids[g1]->GridData;
      const int nf = g->ReturnNumberOfBaryonFields();
      const std::size_t bstr = static_cast<std::size_t>(g->GetBaryonFieldStride());
      const std::size_t obstr = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
      Real *d_b = g->GetDeviceBaryonSlab();
      Real *d_ob = g->GetDeviceOldBaryonSlab();
      if (d_b == nullptr || d_ob == nullptr || bstr == 0 || bstr != obstr) {
        ep.invalidate_meta();
        return false;
      }
      h_copy_old.push_back(PpmCopyOldDesc{d_ob, d_b, static_cast<std::size_t>(nf) * bstr});
      if (SelfGravity && nf > 0) {
        const std::size_t astr = static_cast<std::size_t>(g->GetAccelFieldStride());
        const std::size_t oastr = static_cast<std::size_t>(g->GetOldAccelFieldStride());
        Real *d_a = g->GetDeviceAccelSlab();
        Real *d_oa = g->GetDeviceOldAccelSlab();
        if (d_a == nullptr || d_oa == nullptr || astr == 0 || astr != oastr) {
          ep.invalidate_meta();
          return false;
        }
        h_copy_old.push_back(
            PpmCopyOldDesc{d_oa, d_a, static_cast<std::size_t>(g->GetGridRank()) * oastr});
      }
    }
    h_copy_toffs = enzo::batch::build_tile_offsets(
        h_copy_old.size(),
        [&](std::size_t i) -> std::int32_t { return static_cast<std::int32_t>(h_copy_old[i].count); },
        4096);
  }

  // 7. Pack all per-level epoch metadata into ONE StagingPack (zero cuGraphInstantiate!).
  auto &pk = ep.pack.emplace();
  enzo::staging::Slice<PpmCopyOldDesc> sl_copy_old{};
  enzo::staging::Slice<std::int32_t> sl_copy_toffs{};
  if (!h_copy_old.empty() && !h_copy_toffs.empty()) {
    sl_copy_old = pk.reserve(h_copy_old);
    sl_copy_toffs = pk.reserve(h_copy_toffs);
  }
  enzo::staging::Slice<Coord> sl_loga{}, sl_logt{};
  if (ComovingCoordinates) {
    sl_loga = pk.reserve<Coord>(static_cast<std::size_t>(CosmologyTableNumberOfBins));
    sl_logt = pk.reserve<Coord>(static_cast<std::size_t>(CosmologyTableNumberOfBins));
  }
  enzo::staging::Slice<Real> sl_mg_rhs_base{};
  if (SelfGravity && mg.valid && !mg.is_persistent && !h_mg_rhs_base.empty()) {
    sl_mg_rhs_base = pk.reserve(h_mg_rhs_base);
  }
  enzo::staging::Slice<enzo::part_dev::AccGatherGridDescPOD> sl_acc_g{};
  if (!h_acc_gather.empty()) {
    sl_acc_g = pk.reserve(h_acc_gather);
  }
  const auto sl_ppm_perms = pk.reserve<enzo::ppm::PpmGraphLiveBind>(3);
  const auto sl_cw_base = pk.reserve(h_cw_base);
  enzo::staging::Slice<enzo::ppm::PpmSubgridFaceDesc> sl_sf[3]{};
  std::vector<std::size_t> h_sfo[3];
  std::uint64_t sf_total_elems[3] = {0u, 0u, 0u};
  enzo::staging::Slice<std::size_t> sl_sfo[3]{};
  for (int d = 0; d < 3; ++d) {
    if (!h_sf[d].empty()) {
      sl_sf[d] = pk.reserve(h_sf[d]);
      if (ppm.subfaces_stale) {
        h_sfo[d].reserve(h_sf[d].size() + 1u);
        h_sfo[d].push_back(0u);
        std::size_t tot = 0u;
        for (const auto &fd : h_sf[d]) {
          const std::size_t nfi = static_cast<std::size_t>(fd.fiend - fd.fistart + 1);
          const std::size_t nfj = static_cast<std::size_t>(fd.fjend - fd.fjstart + 1);
          tot += nfi * nfj;
          h_sfo[d].push_back(tot);
        }
        sf_total_elems[d] = static_cast<std::uint64_t>(tot);
        sl_sfo[d] = pk.reserve(h_sfo[d]);
      }
    }
  }
  enzo::staging::Slice<enzo::pdf::ZeroSlabDesc> sl_sf_z{};
  enzo::staging::Slice<std::size_t> sl_sf_zo{};
  enzo::staging::Slice<enzo::pdf::ZeroSlabDesc> sl_bf_z{};
  enzo::staging::Slice<std::size_t> sl_bf_zo{};
  enzo::staging::Slice<enzo::pdf::FluxAddDesc> sl_fa{};
  enzo::staging::Slice<std::int32_t> sl_fat{};
  enzo::staging::Slice<enzo::ufg::UfgBfTask> sl_ufg_bft{};
  enzo::staging::Slice<enzo::ufg::UfgCellTask> sl_ufg_ct{};
  if (!h_sf_zero.empty()) {
    sl_sf_z = pk.reserve(h_sf_zero);
    sl_sf_zo = pk.reserve(h_sf_zero_offs);
  }
  if (!h_bf_zero.empty()) {
    sl_bf_z = pk.reserve(h_bf_zero);
    sl_bf_zo = pk.reserve(h_bf_zero_offs);
  }
  if (!h_flux_add.empty()) {
    sl_fa = pk.reserve(h_flux_add);
    sl_fat = pk.reserve(h_flux_add_toffs);
  }
  if (!h_ufg_bft.empty()) {
    sl_ufg_bft = pk.reserve(h_ufg_bft);
  }
  if (!h_ufg_ct.empty()) {
    sl_ufg_ct = pk.reserve(h_ufg_ct);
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

  // Populate slices and build templates for SharedHfGraph's fixed-address binding pack.
  HfLeafLiveState h_live{};
  HfStepBind h_bind{};
  enzo::grav::MgGraphLiveBind h_mb{};
  enzo::cooling::HfCoolBind h_cb{};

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

  // CFL & Particle SoA bindings
  h_bind.cfl_descs = cfl.d_descs;
  h_bind.cfl_toffs = cfl.d_toffs;
  h_bind.cfl_n_descs = cfl.n_descs;
  h_bind.cfl_total_tiles = cfl.total_tiles;
  h_bind.cfl_sp = cfl_sp;

  for (int d = 0; d < 3; ++d) {
    h_bind.p_pos[d] = pview.pos[d];
    h_bind.p_vel[d] = pview.vel[d];
    h_bind.p_acc[d] = pview.acc[d];
  }
  h_bind.p_mass = pview.mass;
  h_bind.p_type = pview.type;
  h_bind.p_gidx = pview.local_grid_idx;
  h_bind.part_lvl_beg = static_cast<std::int32_t>(part_lvl_beg);
  h_bind.part_lvl_cnt = static_cast<std::int32_t>(part_lvl_cnt);
  h_bind.part_g_first = static_cast<std::int32_t>(part_g_first);
  h_bind.part_num_lvl_grids = static_cast<std::int32_t>(part_num_lvl_grids);
  h_bind.part_deleted_type = static_cast<std::int32_t>(enzo::particles::kDeletedParticleType);
  h_bind.part_has_acc = SelfGravity ? 1 : 0;
  h_bind.part_comov = ComovingCoordinates ? 1 : 0;

  if (SelfGravity) {
    if (dep.valid) {
      h_bind.dep_zd = dep.d_zd;
      h_bind.dep_ztoffs = dep.d_ztoffs;
      h_bind.dep_n_zero = dep.n_zero_descs;
      h_bind.dep_zero_tiles = dep.zero_total_tiles;
      h_bind.dep_sd = dep.d_sd;
      h_bind.dep_p_begin = dep.p_begin;
      h_bind.dep_n_particles = dep.n_dep_particles;
      h_bind.dep_g_first = dep.g_first;
      h_bind.dep_num_src_grids = dep.num_src_grids;
      if (dep.d_sd != nullptr && dep.num_src_grids > 0) {
        h_live.d_dep_sd = dep.d_sd;
        h_live.n_dep_sd = dep.num_src_grids;
      }
    }
    if (pdf.valid) {
      h_bind.pgm1_descs = pdf.d_pgm1_descs;
      h_bind.pgm1_toffs = pdf.d_pgm1_toffs;
      h_bind.n_pgm1 = pdf.n_pgm1;
      h_bind.pgm1_tiles = pdf.pgm1_tiles;
      if (pdf.run_bary) {
        h_bind.bary_bd = pdf.d_bd;
        h_bind.bary_bt = pdf.d_bt;
        h_bind.bary_bx = pdf.d_bx;
        h_bind.n_bary = pdf.n_bd;
        h_bind.bary_tiles = pdf.bt_tiles;
      }
      if (pdf.run_ovl) {
        h_bind.ovl_ov = pdf.d_ov;
        h_bind.ovl_ot = pdf.d_ot;
        h_bind.n_ovl = pdf.n_ov;
        h_bind.ovl_tiles = pdf.ot_tiles;
      }
      if (pdf.run_comov) {
        h_bind.comov_cm = pdf.d_cm;
        h_bind.comov_ct = pdf.d_ct;
        h_bind.n_comov_sub = pdf.n_cm;
        h_bind.comov_sub_tiles = pdf.ct_tiles;
        h_bind.pdf_avg_dens = pdf.avg_dens;
      }
      h_bind.pgm2b_descs = pdf.d_pgm2b_descs;
      h_bind.pgm2b_toffs = pdf.d_pgm2b_toffs;
      h_bind.n_pgm2b = pdf.n_pgm2b;
      h_bind.pgm2b_tiles = pdf.pgm2b_tiles;
      h_bind.comf_boxes = pdf.d_comf_boxes;
      h_bind.comf_toffs = pdf.d_comf_toffs;
      h_bind.n_comf = pdf.n_comf;
      h_bind.comf_tiles = pdf.comf_tiles;
    }
    if (mg.valid) {
      h_mb.d_ctrl = mg.d_ctrl;
      h_mb.d_pot_dests = mg.d_pot_dests;
      h_mb.d_pot_overlaps = mg.d_pot_overlaps;
      h_mb.d_shell_tiles = mg.d_shell_tiles;
      h_mb.d_dest_to_patch = mg.d_dest_to_patch;
      h_mb.num_light = mg.num_light;
      h_mb.num_light_shell = mg.num_light_shell;
      h_mb.num_shell_tiles = mg.has_pot_shell ? mg.num_shell_tiles : 0;
      h_mb.skip_final_shell_copy = mg.skip_final_shell_copy ? 1 : 0;
      const bool use_stat_p = (!mg.is_persistent && mg.is_static_persistent);
      h_mb.use_persistent = mg.is_persistent ? 1 : (use_stat_p ? 2 : 0);
      h_mb.n_persist = mg.is_persistent ? mg.n_persist : (use_stat_p ? mg.num_light : 0);
      h_mb.persist_outer_launches = (mg.is_persistent || use_stat_p) ? mg.outer_launches : 1;
      h_mb.persist_skip_last_shell =
          ((mg.is_persistent || use_stat_p) && mg.skip_final_shell_copy) ? 1 : 0;
      h_mb.rhs_scale_mult = Real(1.0);
      h_live.d_mg_ctrl = mg.d_ctrl;
      if (mg.is_persistent) {
        if (!h_mg_rhs_base.empty() && mg.rhs_base_c0 != Real(0.0)) {
          h_live.mg_persist_rhs_raw_c0 = h_mg_rhs_base[0];
          h_live.mg_persist_rhs_base_c0 = mg.rhs_base_c0;
        }
      } else if (!sl_mg_rhs_base.empty() && mg.d_rhs_c != nullptr) {
        pk.copy_in(sl_mg_rhs_base, h_mg_rhs_base);
        h_live.d_mg_rhs_c = mg.d_rhs_c;
        h_live.d_mg_rhs_c_base = pk.device_ptr(sl_mg_rhs_base);
        h_live.n_mg_patches = mg.num_patches;
      }
    }
    if (grav.valid) {
      h_bind.grav_pg = grav.d_pg;
      h_bind.grav_pt = grav.d_pt;
      h_bind.n_grav_pg = grav.n_pg;
      h_bind.grav_pt_tiles = grav.pt_tiles;
      if (grav.do_rpres) {
        h_bind.grav_rg = grav.d_rg;
        h_bind.grav_rt = grav.d_rt;
        h_bind.n_grav_rg = grav.n_rg;
        h_bind.grav_rt_tiles = grav.rt_tiles;
      }
    }
    if (!sl_acc_g.empty()) {
      pk.copy_in(sl_acc_g, h_acc_gather);
      h_live.d_acc_gather = pk.device_ptr(sl_acc_g);
      h_live.n_acc_gather = static_cast<std::int32_t>(h_acc_gather.size());
      h_bind.acc_gather = h_live.d_acc_gather;
    }
    if (sab_par.valid) {
      h_live.d_sab_ov_coefs = sab_par.d_ov_coefs;
      h_live.d_sab_err = sab_par.d_err;
      h_bind.sab_subs = sab_par.d_subs;
      h_bind.sab_metas = sab_par.d_metas;
      h_bind.sab_toffs_f = sab_par.d_toffs_f;
      h_bind.sab_err = sab_par.d_err;
      h_bind.sab_ov_coefs = sab_par.d_ov_coefs;
      h_bind.sab_count = sab_par.count;
      h_bind.sab_ntiles_f = sab_par.ntiles_f;
    }
    if (sab_sib.valid) {
      h_bind.sab_sib_blocks = sab_sib.d_blocks;
      h_bind.sab_sib_toffs = sab_sib.d_toffs;
      h_bind.sab_sib_nblk = sab_sib.nblk;
      h_bind.sab_sib_tiles = sab_sib.total_tiles;
    }
  }

  // Redirect PPM perm_binds subfaces (and live CopyOld descriptors on non-leaf levels).
  enzo::ppm::PpmGraphLiveBind h_perms[3];
  for (int d = 0; d < 3; ++d) {
    ep.sl_sf[d] = sl_sf[d];
    if (!sl_sf[d].empty()) {
      pk.copy_in(sl_sf[d], h_sf[d]);
    }
    if (!sl_sfo[d].empty()) {
      pk.copy_in(sl_sfo[d], h_sfo[d]);
    }
  }
  if (!sl_copy_old.empty()) {
    pk.copy_in(sl_copy_old, h_copy_old);
    pk.copy_in(sl_copy_toffs, h_copy_toffs);
  }
  for (int ixyz = 0; ixyz < 3; ++ixyz) {
    h_perms[ixyz] = ppm.perm_binds[ixyz];
    if (!sl_copy_old.empty()) {
      h_perms[ixyz].d_copy_old = pk.device_ptr(sl_copy_old);
      h_perms[ixyz].d_copy_old_toffs = pk.device_ptr(sl_copy_toffs);
      h_perms[ixyz].n_copy_old = static_cast<std::int32_t>(h_copy_old.size());
      h_perms[ixyz].n_copy_old_tiles = h_copy_toffs.back();
    } else if (is_leaf) {
      h_perms[ixyz].d_copy_old = nullptr;
      h_perms[ixyz].d_copy_old_toffs = nullptr;
      h_perms[ixyz].n_copy_old = 0;
      h_perms[ixyz].n_copy_old_tiles = 0;
    }
    for (int step = 0; step < 3; ++step) {
      const int dir = h_perms[ixyz].step_dir[step];
      if (dir >= 0 && dir < 3 && !sl_sf[dir].empty()) {
        h_perms[ixyz].d_subfaces[step] = pk.device_ptr(sl_sf[dir]);
        if (ppm.subfaces_stale) {
          h_perms[ixyz].d_subface_offs[step] = pk.device_ptr(sl_sfo[dir]);
          h_perms[ixyz].subface_counts[step] = static_cast<std::int32_t>(h_sf[dir].size());
          h_perms[ixyz].total_face_elems[step] = sf_total_elems[dir];
        }
      } else if (!has_subfaces || ppm.subfaces_stale) {
        h_perms[ixyz].d_subfaces[step] = nullptr;
        h_perms[ixyz].d_subface_offs[step] = nullptr;
        h_perms[ixyz].subface_counts[step] = 0;
        h_perms[ixyz].total_face_elems[step] = 0;
      }
    }
  }
  pk.copy_in(sl_ppm_perms, h_perms, 3);
  pk.copy_in(sl_cw_base, h_cw_base);
  h_live.d_ppm_perm_binds = pk.device_ptr(sl_ppm_perms);
  h_live.d_ppm_ctrl = ppm.d_ctrl;
  h_live.d_ppm_cw = ppm.d_cw;
  h_live.d_ppm_cw_base = pk.device_ptr(sl_cw_base);
  h_live.n_ppm_cw = ppm.cw_count;

  if (!sl_sf_z.empty()) {
    pk.copy_in(sl_sf_z, h_sf_zero);
    pk.copy_in(sl_sf_zo, h_sf_zero_offs);
    h_bind.sf_zero_descs = pk.device_ptr(sl_sf_z);
    h_bind.sf_zero_offs = pk.device_ptr(sl_sf_zo);
    h_bind.sf_zero_nslabs = h_sf_zero.size();
    h_bind.sf_zero_total = h_sf_zero_offs.back();
  }
  if (!sl_bf_z.empty()) {
    pk.copy_in(sl_bf_z, h_bf_zero);
    pk.copy_in(sl_bf_zo, h_bf_zero_offs);
    h_bind.bf_zero_descs = pk.device_ptr(sl_bf_z);
    h_bind.bf_zero_offs = pk.device_ptr(sl_bf_zo);
    h_bind.bf_zero_nslabs = h_bf_zero.size();
    h_bind.bf_zero_total = h_bf_zero_offs.back();
  }
  if (!sl_fa.empty()) {
    pk.copy_in(sl_fa, h_flux_add);
    pk.copy_in(sl_fat, h_flux_add_toffs);
    ep.d_flux_add_descs = pk.device_ptr(sl_fa);
    ep.d_flux_add_toffs = pk.device_ptr(sl_fat);
    ep.n_flux_add = static_cast<std::int32_t>(h_flux_add.size());
    ep.flux_add_tiles = h_flux_add_toffs.back();
    h_bind.flux_add_descs = ep.d_flux_add_descs;
    h_bind.flux_add_toffs = ep.d_flux_add_toffs;
    h_bind.n_flux_add = ep.n_flux_add;
    h_bind.flux_add_tiles = ep.flux_add_tiles;
  }
  h_bind.flux_add_in_ufg = (wcycle_mode && !is_leaf) ? 1 : 0;
  if (wcycle_mode && !is_leaf && ufg_flux != nullptr && ufg_proj != nullptr) {
    if (!sl_ufg_bft.empty()) {
      pk.copy_in(sl_ufg_bft, h_ufg_bft);
      h_bind.ufg_bft = pk.device_ptr(sl_ufg_bft);
      h_bind.ufg_n_bf = static_cast<std::int32_t>(h_ufg_bft.size());
      h_bind.ufg_bf_tiles = ufg_flux->total_bf_tiles;
    }
    if (!sl_ufg_ct.empty()) {
      pk.copy_in(sl_ufg_ct, h_ufg_ct);
      h_bind.ufg_ct = pk.device_ptr(sl_ufg_ct);
    }
    h_bind.ufg_meta = ufg_flux->d_meta;
    h_bind.ufg_bfo = ufg_flux->d_bfo;
    h_bind.ufg_co = ufg_flux->d_co;
    h_bind.ufg_n_waves = static_cast<std::int32_t>(ufg_flux->wave_t_beg.size());
    for (int w = 0; w < h_bind.ufg_n_waves && w < 12; ++w) {
      h_bind.ufg_wave_t_beg[w] = ufg_flux->wave_t_beg[static_cast<std::size_t>(w)];
      h_bind.ufg_wave_t_end[w] = ufg_flux->wave_t_end[static_cast<std::size_t>(w)];
      h_bind.ufg_wave_off_beg[w] = ufg_flux->wave_off_beg[static_cast<std::size_t>(w)];
      h_bind.ufg_wave_tiles[w] = ufg_flux->wave_tiles[static_cast<std::size_t>(w)];
    }
    h_bind.ufg_sp.dual_e = (DualEnergyFormalism == TRUE) ? 1 : 0;
    h_bind.ufg_sp.use_mhd = 0;
    h_bind.ufg_sp.rank = 3;
    h_bind.ufg_sp.dens_f = DensNum;
    h_bind.ufg_sp.ge_f = GENum;
    h_bind.ufg_sp.te_f = TENum;
    h_bind.ufg_sp.v1_f = Vel1Num;
    h_bind.ufg_sp.v2_f = Vel2Num;
    h_bind.ufg_sp.v3_f = Vel3Num;
    h_bind.ufg_sp.b1_f = B1Num;
    h_bind.ufg_sp.b2_f = B2Num;
    h_bind.ufg_sp.b3_f = B3Num;
    h_bind.ufg_sp.tiny_v = static_cast<Real>(tiny_number);
    h_bind.ufg_sp.min_col = enzo::chem::passive_scalar_floor(h_bind.ufg_sp.tiny_v);
    h_bind.ufg_sp.de_eta1 = static_cast<Real>(DualEnergyFormalismEta1);
    h_bind.ufg_sp.eos_p = enzo::eos::make_params_at_time(EOSType, t0);

    h_bind.ufg_proj_pairs = ufg_proj->d_pairs;
    h_bind.ufg_proj_metas = ufg_proj->d_metas;
    h_bind.ufg_proj_nbf_offs = ufg_proj->d_nbf_offs;
    h_bind.ufg_proj_cell_offs = ufg_proj->d_cell_offs;
    h_bind.ufg_proj_nb = ufg_proj->npairs;
    h_bind.ufg_proj_nbf_tiles = ufg_proj->total_nbf_tiles;
    h_bind.ufg_proj_cell_tiles = ufg_proj->total_cell_tiles;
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
    h_cb.d_tv = d_cool_tv;
    h_cb.d_items = h_live.d_cool_items;
    h_cb.d_gc = h_live.d_cool_gc;
    h_cb.d_toffs = pk.device_ptr(sl_ct);
    h_cb.d_queue = static_cast<enzo::cooling::StiffBatchWorkItem *>(ep.d_cool_queue);
    h_cb.d_stiff_cnt = h_live.d_cool_stiff_cnt;
    h_cb.n_items = h_live.n_cool_items;
    h_cb.ntiles = h_cool_toffs.back();
  }
  if (star_filt.valid && star_filt.ntiles > 0) {
    h_live.d_star_flags = star_filt.d_flags;
    h_live.n_star_grids = star_filt.nb;
    ep.d_star_flags = star_filt.d_flags;
    ep.n_star_grids = star_filt.nb;
    h_bind.sf_tiles = star_filt.d_tiles;
    h_bind.sf_grids = star_filt.d_grids;
    h_bind.sf_subs = star_filt.d_subs;
    h_bind.sf_flags = star_filt.d_flags;
    h_bind.sf_ntiles = star_filt.ntiles;
  }
  if (!sl_cm.empty()) {
    pk.copy_in(sl_cm, h_comov);
    pk.copy_in(sl_cmt, h_comov_toffs);
    h_live.d_comov_descs = pk.device_ptr(sl_cm);
    h_live.n_comov_descs = static_cast<std::int32_t>(h_comov.size());
    const Real gm1 = Gamma - Real(1.0);
    h_bind.comov_descs = h_live.d_comov_descs;
    h_bind.comov_toffs = pk.device_ptr(sl_cmt);
    h_bind.n_comov_descs = h_live.n_comov_descs;
    h_bind.comov_tiles = h_comov_toffs.back();
    h_bind.comov_gamma = Gamma;
    h_bind.comov_tiny = static_cast<Real>(tiny_number);
    h_bind.comov_msup = Real(0.0);
    h_bind.comov_temp_units = tu0;
    h_bind.comov_gterm = (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon)
                             ? (Real(3.0) - Real(2.0) / gm1)
                             : Real(0.0);
  }
  if (sbc_par.valid) {
    h_live.d_sbc_ov_coefs = sbc_par.d_ov_coefs;
    h_live.d_sbc_err = sbc_par.d_err;
    h_bind.sbc_subs = sbc_par.d_subs;
    h_bind.sbc_metas = sbc_par.d_metas;
    h_bind.sbc_toffs = sbc_par.d_toffs;
    h_bind.sbc_toffs_f = sbc_par.d_toffs_f;
    h_bind.sbc_err = sbc_par.d_err;
    h_bind.sbc_ov_coefs = sbc_par.d_ov_coefs;
    h_bind.sbc_count = sbc_par.count;
    h_bind.sbc_ntiles_f = sbc_par.ntiles_f;
    h_bind.sbc_ntiles_de = sbc_par.any_de ? sbc_par.ntiles_de : 0;
  }
  if (sbc_sib.valid) {
    h_bind.sbc_sib_blocks = sbc_sib.d_blocks;
    h_bind.sbc_sib_toffs = sbc_sib.d_toffs;
    h_bind.sbc_sib_nblk = sbc_sib.nblk;
    h_bind.sbc_sib_tiles = sbc_sib.total_tiles;
  }
  h_bind.sbc_tiny = static_cast<Real>(tiny_number);
  h_bind.sbc_eps = static_cast<Real>(1.0e-35);

  // Async upload of per-level metadata pack on the graph stream (zero stream sync!).
  if (!be->memcpy_h2d_async(pk.device_base(), pk.host_base(), pk.total_bytes())) {
    pk.upload(0, enzo::target::FieldGroupIndex::kCount);
  }

  // Compute SharedHfGraph bucket key (instantiated ONCE per physics config!).
  SharedHfGraphKey gkey{};
  gkey.cool_rslot = cool_rslot;
  gkey.riemann_solver = ppm.riemann_solver;
  gkey.mg_outer_launches = (SelfGravity && mg.valid) ? mg.outer_launches : 0;
  gkey.mg_use_persistent = (SelfGravity && mg.valid && mg.is_persistent);
  gkey.mg_use_static_persistent =
      (SelfGravity && mg.valid && !mg.is_persistent && mg.is_static_persistent);
  gkey.mg_all_persistent = (gkey.mg_use_persistent || gkey.mg_use_static_persistent);
  gkey.mg_persist_teams = gkey.mg_use_persistent ? mg.n_persist : 0;
  int mg_st_bkt = 0;
  if (gkey.mg_use_static_persistent && mg.num_light > 0) {
    const int sm_cap =
        std::min(64, std::max(1, enzo::device_pool::query_device_multiprocessor_count()));
    mg_st_bkt = 16;
    while (mg_st_bkt < mg.num_light && mg_st_bkt < sm_cap) {
      mg_st_bkt <<= 1;
    }
    if (mg_st_bkt > sm_cap) {
      mg_st_bkt = sm_cap;
    }
  }
  gkey.mg_static_teams = mg_st_bkt;
  int mg_bkt = 32;
  if (SelfGravity && mg.valid && !mg.is_persistent && !mg.is_static_persistent) {
    while (mg_bkt < mg.num_light && mg_bkt < 1024) {
      mg_bkt <<= 1;
    }
    if (mg_bkt < mg.num_light) {
      mg_bkt = mg.num_light;
    }
  }
  gkey.mg_bucket_patches = mg_bkt;
  gkey.mg_use_nowf =
      (!SelfGravity || !mg.valid)
          ? true
          : (mg.is_persistent ? !mg.allow_wavefront
                              : (mg.max_patch_size < enzo::grav::kMgWavefrontMinCells));
  gkey.self_grav = (SelfGravity != 0 && mg.valid);
  gkey.use_cool = use_cool;
  gkey.use_star_filt = (StarParticleCreation != 0);
  gkey.use_comov = (ComovingCoordinates != 0);
  gkey.ppm_colors = (ppm.max_ncolors > 0);
  gkey.ppm_de = ppm.dual_energy;
  gkey.ppm_fb = ppm.do_fb;

  ep.h_live_template = h_live;
  ep.h_bind_template = h_bind;
  ep.h_mg_bind_template = h_mb;
  ep.h_ppm_bind_template = h_perms[0];
  ep.h_cool_bind_template = h_cb;
  ep.graph_key = gkey;
  ep.valid = true;
  ep.is_leaf = is_leaf;
  ep.wcycle_mode = wcycle_mode;
  ep.level = level;
  ep.ng = ng;
  ep.lvl_gen = enzo::device_pool::level_epoch_cache_generation(level);
  ep.par_gen = enzo::device_pool::level_epoch_cache_generation(level - 1);
  ep.sib_ep = GetLevelSiblingEpoch(level);
  ep.child_sib_ep =
      (!is_leaf && level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  ep.part_hier_ep = GetHierarchySiblingEpoch();
  ep.part_layout_ep = pstore.is_initialized() ? pstore.grid_layout_epoch() : 0u;
  ep.first_grid = fg;
  ep.first_grid_id = fg->GetGridInstanceID();
  ep.cfl_d_descs = cfl.d_descs;
  ep.dep_d_sd = dep.d_sd;
  ep.dep_p_begin = dep.p_begin;
  ep.dep_n_particles = dep.n_dep_particles;
  ep.pdf_d_pgm1 = pdf.d_pgm1_descs;
  ep.pdf_d_bd = pdf.d_bd;
  ep.pdf_d_ov = pdf.d_ov;
  ep.pdf_d_comf = pdf.d_comf_boxes;
  ep.mg_d_ctrl = mg.d_ctrl;
  ep.grav_d_pg = grav.d_pg;
  ep.ppm_d_descs = ppm.d_descs;
  ep.sbc_d_subs = sbc_par.d_subs;
  ep.sab_d_subs = sab_par.d_subs;
  ep.sbc_sib_d_blocks = sbc_sib.d_blocks;
  ep.sab_sib_d_blocks = sab_sib.d_blocks;
  ep.sf_d_tiles = star_filt.d_tiles;
  ep.ufg_d_meta = (ufg_flux != nullptr) ? ufg_flux->d_meta : nullptr;
  ep.ufg_proj_d_pairs = (ufg_proj != nullptr) ? ufg_proj->d_pairs : nullptr;
  return true;
}

SharedHfGraph *ensure_shared_hf_graph(GpuGraphBackend *be, const HfLeafKernelTable &kt,
                                      std::vector<std::unique_ptr<SharedHfGraph>> &cache,
                                      const SharedHfGraphKey &key,
                                      std::uint64_t &epochs_built_out) {
  for (auto &up : cache) {
    if (up && up->valid && up->be == be && up->key == key) {
      return up.get();
    }
  }
  auto sg = std::make_unique<SharedHfGraph>();
  sg->be = be;
  sg->key = key;
  auto &bp = sg->bind_pack.emplace();
  sg->sl_live = bp.reserve<HfLeafLiveState>(1);
  sg->sl_bind = bp.reserve<HfStepBind>(1);
  sg->sl_mg_bind = bp.reserve<enzo::grav::MgGraphLiveBind>(1);
  sg->sl_ppm_bind = bp.reserve<enzo::ppm::PpmGraphLiveBind>(1);
  sg->sl_cool_bind = bp.reserve<enzo::cooling::HfCoolBind>(1);
  bp.allocate();
  sg->d_live = bp.device_ptr(sg->sl_live);
  sg->d_bind = bp.device_ptr(sg->sl_bind);
  sg->d_mg_bind = bp.device_ptr(sg->sl_mg_bind);
  sg->d_ppm_bind = bp.device_ptr(sg->sl_ppm_bind);
  sg->d_cool_bind = bp.device_ptr(sg->sl_cool_bind);

  GraphHandle root{};
  if (!be->create_graph(root)) {
    return nullptr;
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

  const int hw_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  const std::uint32_t kGrid256 =
      static_cast<std::uint32_t>(std::max(128, std::min(1024, 4 * hw_sms)));
  const std::uint32_t kGrid128 =
      static_cast<std::uint32_t>(std::max(256, std::min(2048, 8 * hw_sms)));
  const KernelArg abind[] = {KernelArg::from(sg->d_bind)};
  const std::int32_t is_sab_1 = 1;
  const std::int32_t is_sab_0 = 0;
  const KernelArg asab_arg[] = {KernelArg::from(sg->d_bind), KernelArg::from(is_sab_1)};
  const KernelArg asbc_arg[] = {KernelArg::from(sg->d_bind), KernelArg::from(is_sab_0)};

  NodeHandle w_tail{};
  if (ok) {
    const KernelArg a0[] = {KernelArg::from(sg->d_live)};
    ok &= add_node(wbody, kt.init_cfl, 1u, 1u, a0, 1u, w_tail);
  }
  if (ok) {
    ok &= add_node(wbody, kt.cfl_mesh_hf, kGrid256, 256u, abind, 1u, w_tail);
    ok &= add_node(wbody, kt.cfl_part_hf, kGrid256, 256u, abind, 1u, w_tail);
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t sh_v = sh.value;
    const std::uint64_t th_v = th.value;
    const KernelArg a3[] = {KernelArg::from(sg->d_live), KernelArg::from(wh_v),
                            KernelArg::from(sh_v), KernelArg::from(th_v)};
    ok &= add_node(wbody, kt.clock_and_patch, 1u, 256u, a3, 4u, w_tail);
  }

  // Sibling IF(step_handle): PDF -> MG -> Grav/SAB -> PPM -> PartAdv -> Cool -> StarFilter -> Gate.
  NodeHandle n_step_if{};
  GraphHandle sbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, sh, &w_tail, 1u, n_step_if, sbody);
    w_tail = n_step_if;
  }
  NodeHandle s_tail{};

  if (ok && key.self_grav) {
    ok &= add_node(sbody, kt.pdf_zero_gmfp_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_dep_part_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_pgm1_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_bary_dep_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_ovl_add_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_comov_sub_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_pot_prolong_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_comf_copy_hf, kGrid256, 256u, abind, 1u, s_tail);

    if (ok && key.mg_outer_launches > 0) {
      const std::int32_t scr_st = 1024;
      if (!key.mg_use_static_persistent || key.mg_use_persistent || !key.mg_all_persistent) {
        const KernelArg amz[] = {KernelArg::from(sg->d_mg_bind)};
        ok &= add_node(sbody, kt.mg_zero_flags_ind, 1u, 1u, amz, 1u, s_tail);
      }
      if (ok && key.mg_use_persistent && key.mg_persist_teams > 0) {
        const KernelHandle &mg_pk =
            key.mg_use_nowf ? kt.mg_persist_1024_nowf_ind : kt.mg_persist_1024_ind;
        const KernelArg aps[] = {KernelArg::from(sg->d_mg_bind), KernelArg::from(scr_st)};
        ok &= add_node(sbody, mg_pk, static_cast<std::uint32_t>(key.mg_persist_teams), 1024u, aps,
                       2u, s_tail);
      } else if (ok && key.mg_use_static_persistent && key.mg_static_teams > 0) {
        const KernelArg aps[] = {KernelArg::from(sg->d_mg_bind), KernelArg::from(scr_st)};
        ok &= add_node(sbody, kt.mg_persist_1024_static_nowf_ind,
                       static_cast<std::uint32_t>(key.mg_static_teams), 1024u, aps, 2u, s_tail);
      } else if (ok) {
        const KernelHandle &mg_lp_k = key.mg_use_nowf ? kt.mg_light_1024_nowf : kt.mg_light_ind;
        const std::uint32_t mg_gx = static_cast<std::uint32_t>(key.mg_bucket_patches);
        for (int it = 0; ok && it < key.mg_outer_launches; ++it) {
          const std::int32_t it_arg = (it == 0) ? 0 : -1;
          const std::int32_t use_sh = (it == 0) ? 0 : 1;
          const KernelArg alp[] = {KernelArg::from(sg->d_mg_bind), KernelArg::from(it_arg),
                                   KernelArg::from(use_sh), KernelArg::from(scr_st)};
          ok &= add_node(sbody, mg_lp_k, mg_gx, 1024u, alp, 4u, s_tail);
          if (ok) {
            const std::int32_t wp = (it == 0) ? 0 : 1;
            const KernelArg ash[] = {KernelArg::from(sg->d_mg_bind), KernelArg::from(wp)};
            ok &= add_node(sbody, kt.mg_pot_shell_ind, kGrid256, 256u, ash, 2u, s_tail);
          }
          if (ok && it + 1 < key.mg_outer_launches) {
            const KernelArg ast[] = {KernelArg::from(sg->d_mg_bind)};
            ok &= add_node(sbody, kt.mg_step_iter_ind, 1u, 1u, ast, 1u, s_tail);
          }
        }
      }
    }

    if (ok) {
      ok &= add_node(sbody, kt.grav_pot_grad_hf, kGrid256, 256u, abind, 1u, s_tail);
      ok &= add_node(sbody, kt.part_acc_gather_hf, kGrid256, 256u, abind, 1u, s_tail);
      ok &= add_node(sbody, kt.grav_rad_pres_hf, kGrid256, 256u, abind, 1u, s_tail);
      ok &= add_node(sbody, kt.sbc_prolong_hf, kGrid128, 128u, asab_arg, 2u, s_tail);
      ok &= add_node(sbody, kt.sbc_sib_hf, kGrid256, 256u, asab_arg, 2u, s_tail);
    }
  }

  // Zero subflux arena + PPM_DE full 3-axis sweep
  if (ok) {
    ok &= add_node(sbody, kt.zero_slabs_hf, kGrid256, 256u, abind, 1u, s_tail);
    const KernelArg apb[] = {KernelArg::from(sg->d_ppm_bind)};
    ok &= add_node(sbody, kt.ppm_copy_old_ind, kGrid256, 256u, apb, 1u, s_tail);
    ok &= add_node(sbody, kt.ppm_init_p_ind, kGrid256, 256u, apb, 1u, s_tail);
    const KernelHandle &k_s3 = (key.riemann_solver == enzo::ppm::kPpmRiemannHLLC)
                                   ? kt.ppm_s3_hllc_ind
                                   : kt.ppm_s3_ts_ind;
    for (std::int32_t step = 0; ok && step < 3; ++step) {
      const KernelArg ast[] = {KernelArg::from(sg->d_ppm_bind), KernelArg::from(step)};
      ok &= add_node(sbody, kt.ppm_s2_unif_ind, kGrid256, 256u, ast, 2u, s_tail);
      ok &= add_node(sbody, k_s3, kGrid128, 128u, ast, 2u, s_tail);
      if (ok && key.ppm_colors) {
        ok &= add_node(sbody, kt.ppm_s4_upwind_ind, kGrid256, 256u, ast, 2u, s_tail);
      }
      if (ok && key.ppm_fb) {
        ok &= add_node(sbody, kt.ppm_s3b_fb_pred_ind, kGrid128, 128u, ast, 2u, s_tail);
        if (ok && key.ppm_colors) {
          ok &= add_node(sbody, kt.ppm_s4_fb_pred_ind, kGrid256, 256u, ast, 2u, s_tail);
        }
        if (ok) {
          ok &= add_node(sbody, kt.ppm_clear_fb_ind, 1u, 1u, apb, 1u, s_tail);
        }
      }
      if (ok) {
        ok &= add_node(sbody, kt.ppm_s5_ind, kGrid128, 128u, ast, 2u, s_tail);
      }
      if (ok && key.ppm_de) {
        ok &= add_node(sbody, kt.ppm_s6_ind, kGrid256, 256u, ast, 2u, s_tail);
      }
      if (ok) {
        ok &= add_node(sbody, kt.ppm_s7_sf_ind, kGrid256, 256u, ast, 2u, s_tail);
      }
    }
  }

  // Particle KDK advance + RateCool + StarFilter + StarGate
  if (ok) {
    ok &= add_node(sbody, kt.part_adv_hf, kGrid256, 256u, abind, 1u, s_tail);
  }
  if (ok && key.use_cool) {
    const KernelArg acb[] = {KernelArg::from(sg->d_cool_bind)};
    ok &= add_node(sbody, kt.cool_r1_hf[key.cool_rslot], kGrid128, 128u, acb, 1u, s_tail);
    ok &= add_node(sbody, kt.cool_r2_hf[key.cool_rslot], kGrid128, 128u, acb, 1u, s_tail);
  }
  if (ok && key.use_star_filt) {
    ok &= add_node(sbody, kt.star_filter_hf, kGrid256, 256u, abind, 1u, s_tail);
  }
  if (ok) {
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t th_v = th.value;
    const KernelArg asg[] = {KernelArg::from(sg->d_live), KernelArg::from(wh_v),
                             KernelArg::from(th_v)};
    ok &= add_node(sbody, kt.star_gate, 1u, 1u, asg, 3u, s_tail);
    if (ok && key.use_comov) {
      ok &= add_node(sbody, kt.comoving_h2_hf_step, kGrid256, 256u, abind, 1u, s_tail);
    }
  }

  // Sibling IF(tail_handle): Comoving -> SBC_Parent -> RestoreDE -> SBC_Sib -> FluxAdd -> AdvanceClock.
  NodeHandle n_tail_if{};
  GraphHandle tbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, th, &w_tail, 1u, n_tail_if, tbody);
    w_tail = n_tail_if;
  }
  NodeHandle t_tail{};
  if (ok && key.use_comov) {
    ok &= add_node(tbody, kt.comoving_h2_hf, kGrid256, 256u, abind, 1u, t_tail);
  }
  if (ok) {
    const std::int32_t is_ufg_0 = 0;
    const KernelArg afa_0[] = {KernelArg::from(sg->d_bind), KernelArg::from(is_ufg_0)};
    ok &= add_node(tbody, kt.sbc_prolong_hf, kGrid128, 128u, asbc_arg, 2u, t_tail);
    ok &= add_node(tbody, kt.sbc_restore_de_hf, kGrid256, 256u, abind, 1u, t_tail);
    ok &= add_node(tbody, kt.sbc_sib_hf, kGrid256, 256u, asbc_arg, 2u, t_tail);
    ok &= add_node(tbody, kt.flux_add_hf, kGrid256, 256u, afa_0, 2u, t_tail);
    const std::uint64_t wh_v = wh.value;
    const KernelArg aac[] = {KernelArg::from(sg->d_live), KernelArg::from(wh_v)};
    ok &= add_node(tbody, kt.advance_clock, 1u, 1u, aac, 2u, t_tail);
  }

  if (ok) {
    ok = be->instantiate(root, sg->exec);
  }
  be->destroy_graph(root);
  if (!ok) {
    return nullptr;
  }
  sg->valid = true;
  ++epochs_built_out;
  SharedHfGraph *raw = sg.get();
  cache.push_back(std::move(sg));
  return raw;
}

SharedHfWCycleGraph *ensure_shared_hf_wcycle_graph(
    GpuGraphBackend *be, const HfLeafKernelTable &kt,
    std::vector<std::unique_ptr<SharedHfWCycleGraph>> &cache, const SharedHfGraphKey &key,
    std::uint64_t &epochs_built_out) {
  for (auto &up : cache) {
    if (up && up->valid && up->be == be && up->key == key) {
      return up.get();
    }
  }
  auto wg = std::make_unique<SharedHfWCycleGraph>();
  wg->be = be;
  wg->key = key;
  auto &bp = wg->bind_pack.emplace();
  wg->sl_wstate = bp.reserve<HfWCycleState>(1);
  wg->sl_live = bp.reserve<HfLeafLiveState>(1);
  wg->sl_bind = bp.reserve<HfStepBind>(1);
  wg->sl_mg_bind = bp.reserve<enzo::grav::MgGraphLiveBind>(1);
  wg->sl_ppm_bind = bp.reserve<enzo::ppm::PpmGraphLiveBind>(1);
  wg->sl_cool_bind = bp.reserve<enzo::cooling::HfCoolBind>(1);
  wg->sl_lvl_live = bp.reserve<HfLeafLiveState>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  wg->sl_lvl_bind = bp.reserve<HfStepBind>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  wg->sl_lvl_mg_bind =
      bp.reserve<enzo::grav::MgGraphLiveBind>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  wg->sl_lvl_cool_bind =
      bp.reserve<enzo::cooling::HfCoolBind>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  bp.allocate();
  wg->d_wstate = bp.device_ptr(wg->sl_wstate);
  wg->d_live = bp.device_ptr(wg->sl_live);
  wg->d_bind = bp.device_ptr(wg->sl_bind);
  wg->d_mg_bind = bp.device_ptr(wg->sl_mg_bind);
  wg->d_ppm_bind = bp.device_ptr(wg->sl_ppm_bind);
  wg->d_cool_bind = bp.device_ptr(wg->sl_cool_bind);
  wg->d_lvl_live = bp.device_ptr(wg->sl_lvl_live);
  wg->d_lvl_bind = bp.device_ptr(wg->sl_lvl_bind);
  wg->d_lvl_mg_bind = bp.device_ptr(wg->sl_lvl_mg_bind);
  wg->d_lvl_cool_bind = bp.device_ptr(wg->sl_lvl_cool_bind);

  GraphHandle root{};
  if (!be->create_graph(root)) {
    return nullptr;
  }
  CondHandle wh{}, init_h{}, cfl_h{}, step_h{}, tail_h{}, ufg_h{};
  bool ok = true;
  ok &= be->create_conditional_handle(root, 1u, wh);
  ok &= be->create_conditional_handle(root, 0u, init_h);
  ok &= be->create_conditional_handle(root, 0u, cfl_h);
  ok &= be->create_conditional_handle(root, 0u, step_h);
  ok &= be->create_conditional_handle(root, 0u, tail_h);
  ok &= be->create_conditional_handle(root, 0u, ufg_h);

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

  const int hw_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  const std::uint32_t kGrid256 =
      static_cast<std::uint32_t>(std::max(128, std::min(1024, 4 * hw_sms)));
  const std::uint32_t kGrid128 =
      static_cast<std::uint32_t>(std::max(256, std::min(2048, 8 * hw_sms)));
  const KernelArg abind[] = {KernelArg::from(wg->d_bind)};
  const std::int32_t is_sab_1 = 1;
  const std::int32_t is_sab_0 = 0;
  const std::int32_t is_ufg_0 = 0;
  const std::int32_t is_ufg_1 = 1;
  const KernelArg asab_arg[] = {KernelArg::from(wg->d_bind), KernelArg::from(is_sab_1)};
  const KernelArg asbc_arg[] = {KernelArg::from(wg->d_bind), KernelArg::from(is_sab_0)};
  const KernelArg afa_0[] = {KernelArg::from(wg->d_bind), KernelArg::from(is_ufg_0)};
  const KernelArg afa_1[] = {KernelArg::from(wg->d_bind), KernelArg::from(is_ufg_1)};

  NodeHandle w_tail{};
  if (ok) {
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t ih_v = init_h.value;
    const std::uint64_t ch_v = cfl_h.value;
    const std::uint64_t sh_v = step_h.value;
    const std::uint64_t th_v = tail_h.value;
    const std::uint64_t uh_v = ufg_h.value;
    const KernelArg adisp[] = {KernelArg::from(wg->d_wstate), KernelArg::from(wh_v),
                               KernelArg::from(ih_v),         KernelArg::from(ch_v),
                               KernelArg::from(sh_v),         KernelArg::from(th_v),
                               KernelArg::from(uh_v)};
    ok &= add_node(wbody, kt.wcycle_dispatch, 1u, 128u, adisp, 7u, w_tail);
  }

  // Sibling 1: IF(init_h) -> Phase 0 Step-2 ClearBoundaryFluxes + SetBoundaryConditions.
  NodeHandle n_init_if{};
  GraphHandle ibody{};
  if (ok) {
    ok &= be->add_if_node(wbody, init_h, &w_tail, 1u, n_init_if, ibody);
    w_tail = n_init_if;
  }
  NodeHandle i_tail{};
  if (ok) {
    ok &= add_node(ibody, kt.zero_bf_hf, kGrid256, 256u, abind, 1u, i_tail);
    ok &= add_node(ibody, kt.sbc_prolong_hf, kGrid128, 128u, asbc_arg, 2u, i_tail);
    ok &= add_node(ibody, kt.sbc_restore_de_hf, kGrid256, 256u, abind, 1u, i_tail);
    ok &= add_node(ibody, kt.sbc_sib_hf, kGrid256, 256u, asbc_arg, 2u, i_tail);
  }

  // Sibling 2: IF(cfl_h) -> Phase 1 CFL + clock_and_patch.
  NodeHandle n_cfl_if{};
  GraphHandle cbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, cfl_h, &w_tail, 1u, n_cfl_if, cbody);
    w_tail = n_cfl_if;
  }
  NodeHandle c_tail{};
  if (ok) {
    const KernelArg a0[] = {KernelArg::from(wg->d_live)};
    ok &= add_node(cbody, kt.init_cfl, 1u, 1u, a0, 1u, c_tail);
    ok &= add_node(cbody, kt.cfl_mesh_hf, kGrid256, 256u, abind, 1u, c_tail);
    ok &= add_node(cbody, kt.cfl_part_hf, kGrid256, 256u, abind, 1u, c_tail);
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t sh_v = step_h.value;
    const std::uint64_t th_v = tail_h.value;
    const KernelArg a3[] = {KernelArg::from(wg->d_live), KernelArg::from(wh_v),
                            KernelArg::from(sh_v), KernelArg::from(th_v)};
    ok &= add_node(cbody, kt.clock_and_patch, 1u, 256u, a3, 4u, c_tail);
  }

  // Sibling 3: IF(step_h) -> PDF -> MG -> Grav/SAB -> ZeroSF -> PPM -> PartAdv -> Cool -> StarFilter -> Gate.
  NodeHandle n_step_if{};
  GraphHandle sbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, step_h, &w_tail, 1u, n_step_if, sbody);
    w_tail = n_step_if;
  }
  NodeHandle s_tail{};
  if (ok && key.self_grav) {
    ok &= add_node(sbody, kt.pdf_zero_gmfp_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_dep_part_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_pgm1_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_bary_dep_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_ovl_add_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_comov_sub_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_pot_prolong_hf, kGrid256, 256u, abind, 1u, s_tail);
    ok &= add_node(sbody, kt.pdf_comf_copy_hf, kGrid256, 256u, abind, 1u, s_tail);

    if (ok && key.mg_outer_launches > 0) {
      const std::int32_t scr_st = 1024;
      if (!key.mg_all_persistent || key.mg_use_persistent) {
        const KernelArg amz[] = {KernelArg::from(wg->d_mg_bind)};
        ok &= add_node(sbody, kt.mg_zero_flags_ind, 1u, 1u, amz, 1u, s_tail);
      }
      if (ok && key.mg_use_persistent && key.mg_persist_teams > 0) {
        const KernelHandle &mg_pk =
            key.mg_use_nowf ? kt.mg_persist_1024_nowf_ind : kt.mg_persist_1024_ind;
        const KernelArg aps[] = {KernelArg::from(wg->d_mg_bind), KernelArg::from(scr_st)};
        ok &= add_node(sbody, mg_pk, static_cast<std::uint32_t>(key.mg_persist_teams), 1024u, aps,
                       2u, s_tail);
      }
      if (ok && key.mg_use_static_persistent && key.mg_static_teams > 0) {
        const KernelArg aps[] = {KernelArg::from(wg->d_mg_bind), KernelArg::from(scr_st)};
        ok &= add_node(sbody, kt.mg_persist_1024_static_nowf_ind,
                       static_cast<std::uint32_t>(key.mg_static_teams), 1024u, aps, 2u, s_tail);
      }
      if (ok && !key.mg_all_persistent) {
        const KernelHandle &mg_lp_k = key.mg_use_nowf ? kt.mg_light_1024_nowf : kt.mg_light_ind;
        const std::uint32_t mg_gx = static_cast<std::uint32_t>(key.mg_bucket_patches);
        for (int it = 0; ok && it < key.mg_outer_launches; ++it) {
          const std::int32_t it_arg = (it == 0) ? 0 : -1;
          const std::int32_t use_sh = (it == 0) ? 0 : 1;
          const KernelArg alp[] = {KernelArg::from(wg->d_mg_bind), KernelArg::from(it_arg),
                                   KernelArg::from(use_sh), KernelArg::from(scr_st)};
          ok &= add_node(sbody, mg_lp_k, mg_gx, 1024u, alp, 4u, s_tail);
          if (ok) {
            const std::int32_t wp = (it == 0) ? 0 : 1;
            const KernelArg ash[] = {KernelArg::from(wg->d_mg_bind), KernelArg::from(wp)};
            ok &= add_node(sbody, kt.mg_pot_shell_ind, kGrid256, 256u, ash, 2u, s_tail);
          }
          if (ok && it + 1 < key.mg_outer_launches) {
            const KernelArg ast[] = {KernelArg::from(wg->d_mg_bind)};
            ok &= add_node(sbody, kt.mg_step_iter_ind, 1u, 1u, ast, 1u, s_tail);
          }
        }
      }
    }

    if (ok) {
      ok &= add_node(sbody, kt.grav_pot_grad_hf, kGrid256, 256u, abind, 1u, s_tail);
      ok &= add_node(sbody, kt.part_acc_gather_hf, kGrid256, 256u, abind, 1u, s_tail);
      ok &= add_node(sbody, kt.grav_rad_pres_hf, kGrid256, 256u, abind, 1u, s_tail);
      ok &= add_node(sbody, kt.sbc_prolong_hf, kGrid128, 128u, asab_arg, 2u, s_tail);
      ok &= add_node(sbody, kt.sbc_sib_hf, kGrid256, 256u, asab_arg, 2u, s_tail);
    }
  }
  if (ok) {
    ok &= add_node(sbody, kt.zero_slabs_hf, kGrid256, 256u, abind, 1u, s_tail);
    const KernelArg apb[] = {KernelArg::from(wg->d_ppm_bind)};
    ok &= add_node(sbody, kt.ppm_copy_old_ind, kGrid256, 256u, apb, 1u, s_tail);
    ok &= add_node(sbody, kt.ppm_init_p_ind, kGrid256, 256u, apb, 1u, s_tail);
    const KernelHandle &k_s3 = (key.riemann_solver == enzo::ppm::kPpmRiemannHLLC)
                                   ? kt.ppm_s3_hllc_ind
                                   : kt.ppm_s3_ts_ind;
    for (std::int32_t step = 0; ok && step < 3; ++step) {
      const KernelArg ast[] = {KernelArg::from(wg->d_ppm_bind), KernelArg::from(step)};
      ok &= add_node(sbody, kt.ppm_s2_unif_ind, kGrid256, 256u, ast, 2u, s_tail);
      ok &= add_node(sbody, k_s3, kGrid128, 128u, ast, 2u, s_tail);
      if (ok && key.ppm_colors) {
        ok &= add_node(sbody, kt.ppm_s4_upwind_ind, kGrid256, 256u, ast, 2u, s_tail);
      }
      if (ok && key.ppm_fb) {
        ok &= add_node(sbody, kt.ppm_s3b_fb_pred_ind, kGrid128, 128u, ast, 2u, s_tail);
        if (ok && key.ppm_colors) {
          ok &= add_node(sbody, kt.ppm_s4_fb_pred_ind, kGrid256, 256u, ast, 2u, s_tail);
        }
        if (ok) {
          ok &= add_node(sbody, kt.ppm_clear_fb_ind, 1u, 1u, apb, 1u, s_tail);
        }
      }
      if (ok) {
        ok &= add_node(sbody, kt.ppm_s5_ind, kGrid128, 128u, ast, 2u, s_tail);
      }
      if (ok && key.ppm_de) {
        ok &= add_node(sbody, kt.ppm_s6_ind, kGrid256, 256u, ast, 2u, s_tail);
      }
      if (ok) {
        ok &= add_node(sbody, kt.ppm_s7_sf_ind, kGrid256, 256u, ast, 2u, s_tail);
      }
    }
  }
  if (ok) {
    ok &= add_node(sbody, kt.part_adv_hf, kGrid256, 256u, abind, 1u, s_tail);
  }
  if (ok && key.use_cool) {
    const KernelArg acb[] = {KernelArg::from(wg->d_cool_bind)};
    ok &= add_node(sbody, kt.cool_r1_hf[key.cool_rslot], kGrid128, 128u, acb, 1u, s_tail);
    ok &= add_node(sbody, kt.cool_r2_hf[key.cool_rslot], kGrid128, 128u, acb, 1u, s_tail);
  }
  if (ok && key.use_star_filt) {
    ok &= add_node(sbody, kt.star_filter_hf, kGrid256, 256u, abind, 1u, s_tail);
  }
  if (ok) {
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t th_v = tail_h.value;
    const KernelArg asg[] = {KernelArg::from(wg->d_live), KernelArg::from(wh_v),
                             KernelArg::from(th_v)};
    ok &= add_node(sbody, kt.star_gate, 1u, 1u, asg, 3u, s_tail);
  }

  // Sibling 4: IF(tail_h) -> Comov -> SBC -> FluxAdd(is_ufg=0) -> wcycle_after_tail.
  NodeHandle n_tail_if{};
  GraphHandle tbody{};
  if (ok) {
    ok &= be->add_if_node(wbody, tail_h, &w_tail, 1u, n_tail_if, tbody);
    w_tail = n_tail_if;
  }
  NodeHandle t_tail{};
  if (ok && key.use_comov) {
    ok &= add_node(tbody, kt.comoving_h2_hf, kGrid256, 256u, abind, 1u, t_tail);
  }
  if (ok) {
    ok &= add_node(tbody, kt.sbc_prolong_hf, kGrid128, 128u, asbc_arg, 2u, t_tail);
    ok &= add_node(tbody, kt.sbc_restore_de_hf, kGrid256, 256u, abind, 1u, t_tail);
    ok &= add_node(tbody, kt.sbc_sib_hf, kGrid256, 256u, asbc_arg, 2u, t_tail);
    ok &= add_node(tbody, kt.flux_add_hf, kGrid256, 256u, afa_0, 2u, t_tail);
    const std::uint64_t wh_v = wh.value;
    const KernelArg aat[] = {KernelArg::from(wg->d_wstate), KernelArg::from(wh_v)};
    ok &= add_node(tbody, kt.wcycle_after_tail, 1u, 1u, aat, 2u, t_tail);
  }

  // Sibling 5: IF(ufg_h) -> Phase 2 UFG_Flux (BF + 12 waves) -> UFG_Proj -> FluxAdd(is_ufg=1) -> after_ufg.
  NodeHandle n_ufg_if{};
  GraphHandle ubody{};
  if (ok) {
    ok &= be->add_if_node(wbody, ufg_h, &w_tail, 1u, n_ufg_if, ubody);
    w_tail = n_ufg_if;
  }
  NodeHandle u_tail{};
  if (ok) {
    ok &= add_node(ubody, kt.ufg_bf_pass_hf, kGrid256, 64u, abind, 1u, u_tail);
    for (std::int32_t w = 0; ok && w < 12; ++w) {
      const KernelArg aw[] = {KernelArg::from(wg->d_bind), KernelArg::from(w)};
      ok &= add_node(ubody, kt.ufg_cell_wave_hf, kGrid256, 64u, aw, 2u, u_tail);
    }
    ok &= add_node(ubody, kt.ufg_proj_restrict_hf, kGrid256, 256u, abind, 1u, u_tail);
    ok &= add_node(ubody, kt.ufg_proj_post_hf, kGrid256, 256u, abind, 1u, u_tail);
    ok &= add_node(ubody, kt.flux_add_hf, kGrid256, 256u, afa_1, 2u, u_tail);
    const std::uint64_t wh_v = wh.value;
    const KernelArg aau[] = {KernelArg::from(wg->d_wstate), KernelArg::from(wh_v)};
    ok &= add_node(ubody, kt.wcycle_after_ufg, 1u, 1u, aau, 2u, u_tail);
  }

  if (ok) {
    ok = be->instantiate(root, wg->exec);
  }
  be->destroy_graph(root);
  if (!ok) {
    return nullptr;
  }
  wg->valid = true;
  ++epochs_built_out;
  SharedHfWCycleGraph *raw = wg.get();
  cache.push_back(std::move(wg));
  return raw;
}

// Returns the unique owning MPI rank if every grid on `level` AND every parent grid on `level-1`
// resides on that same rank; otherwise returns -1 (zero MPI communication).
int find_single_owner_for_level(HierarchyEntry *Grids[], int NumberOfGrids) noexcept {
  if (Grids == nullptr || NumberOfGrids <= 0 || Grids[0] == nullptr ||
      Grids[0]->GridData == nullptr || Grids[0]->ParentGrid == nullptr ||
      Grids[0]->ParentGrid->GridData == nullptr) {
    return -1;
  }
  const int owner = Grids[0]->GridData->ReturnProcessorNumber();
  if (owner < 0 || owner >= NumberOfProcessors) {
    return -1;
  }
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == nullptr || Grids[g1]->GridData == nullptr ||
        Grids[g1]->ParentGrid == nullptr || Grids[g1]->ParentGrid->GridData == nullptr) {
      return -1;
    }
    if (Grids[g1]->GridData->ReturnProcessorNumber() != owner ||
        Grids[g1]->ParentGrid->GridData->ReturnProcessorNumber() != owner) {
      return -1;
    }
  }
  return owner;
}

// Returns the unique owning MPI rank if every grid across `[level .. l_max]` AND every parent of
// `level` on `level-1` resides on that same rank; otherwise returns -1 (zero MPI communication).
int find_single_owner_for_subtree(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
                                  int NumberOfGrids, int level, int l_max) noexcept {
  const int owner = find_single_owner_for_level(Grids, NumberOfGrids);
  if (owner < 0) {
    return -1;
  }
  for (int l = level + 1; l <= l_max; ++l) {
    int count_l = 0;
    for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      if (tmp->GridData == nullptr || tmp->GridData->ReturnProcessorNumber() != owner) {
        return -1;
      }
      ++count_l;
    }
    if (count_l == 0) {
      return -1;
    }
  }
  return owner;
}

struct HfLeafSyncMsg {
  int outcome = static_cast<int>(HfLeafBurstOutcome::kNotEligible);
  int k_done = 0;
  int star_mid_step = 0;
  int steps_since_rebuild = 0;
  int level_cycle_count = 0;
  Coord t_start = Coord(0.0);
  Coord t_cur = Coord(0.0);
  Coord old_time = Coord(0.0);
  Coord dt_so_far = Coord(0.0);
  Coord next_dt_so_far = Coord(0.0);
  Real dt_last_completed = Real(0.0);
  Real dt_cur = Real(0.0);
};

struct HfWCycleSyncMsg {
  int outcome = static_cast<int>(HfLeafBurstOutcome::kNotEligible);
  int l_max = 0;
  int rebuild_lvl = -1;
  Coord t_start = Coord(0.0);
  HfWCycleState out_w{};
};

HfLeafBurstOutcome try_evolve_level_full_physics_host_free_impl(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], SiblingGridList SiblingList[], int level, Real dtLevelAbove,
    ExternalBoundary *Exterior, Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io,
    int &output_now_io, bool post_rt_step, HfLeafSyncMsg *sync_out,
    std::vector<int> *star_prev_cnt_out) {
  const bool is_leaf = (LevelArray[level + 1] == nullptr);
  if (!is_leaf && (NumberOfSubgrids == nullptr || SubgridFluxesEstimate == nullptr)) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  auto rec_rej = [&](int slot) noexcept {
    ++st.summary.leaf_rej[slot];
    if (level >= 0 && level < kHfSummaryMaxDepth) {
      ++st.summary.leaf_rej_lvl[level][slot];
    }
  };
  if (!st.full_physics_level_eligible[level]) {
    rec_rej(0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available() || !be->supports_conditional_nodes()) {
    rec_rej(0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  grid *fg = Grids[0]->GridData;
  grid *fg_hydro =
      (!hydro_order.empty() && Grids[hydro_order[0]] != nullptr)
          ? Grids[hydro_order[0]]->GridData
          : fg;
  grid *fg_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg == nullptr || fg_par == nullptr) {
    rec_rej(0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  const Coord t_start = fg->ReturnTime();
  const Coord dt_rem = post_rt_step
                           ? static_cast<Coord>(*dtThisLevel)
                           : (static_cast<Coord>(dtLevelAbove) - static_cast<Coord>(*dtThisLevelSoFar));
  if (dt_rem <= Coord(0.0)) {
    return (is_leaf && !post_rt_step) ? HfLeafBurstOutcome::kCompleted
                                      : HfLeafBurstOutcome::kNotEligible;
  }
#ifdef TRANSFER
  // Fast O(1) RT pre-check: if PhotonTime is already reached at t_start, OR the next step
  // will clearly cross PhotonTime, skip CreateFluxes + doomed 0-subcycle SharedHfGraph launch.
  if (!post_rt_step && RadiativeTransfer != 0) {
    if (t_start >= PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    const Coord prev_dt = static_cast<Coord>(fg->ReturnTimeStep());
    const Coord est_dt = (prev_dt > Coord(0.0) && prev_dt < dt_rem) ? prev_dt : dt_rem;
    if (t_start + est_dt * Coord(0.95) > PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
#endif
  const Coord t_window_end = t_start + dt_rem;

  // Verify uniform parent time window across all grids on `level` and zero star feedback events.
  const Coord p_time = fg_par->ReturnTime();
  const Coord p_old_time = fg_par->ReturnOldTime();
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    grid *par = (Grids[g1]->ParentGrid != nullptr) ? Grids[g1]->ParentGrid->GridData : nullptr;
    if (g == nullptr || par == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnTime() != t_start || par->ReturnTime() != p_time ||
        par->ReturnOldTime() != p_old_time) {
      rec_rej(0);
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  const StarQuietMode star_mode = classify_star_feedback_on_level(
      LevelArray, level, t_start, t_window_end, st.summary.star_rej_mask, post_rt_step);
  const bool need_host_star_tail =
      ((!is_leaf || post_rt_step) && star_mode == StarQuietMode::kHostStarTail);
  if (star_mode == StarQuietMode::kBlocked ||
      (is_leaf && !post_rt_step && star_mode != StarQuietMode::kCompletelyQuiet)) {
    rec_rej(1);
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
    rec_rej(2);
    return HfLeafBurstOutcome::kNotEligible;
  }
  const std::uint64_t child_ep =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  if (!get_cached_ppm_level(level, NumberOfGrids, GetLevelSiblingEpoch(level), child_ep, ppm,
                            /*allow_stale_subfaces=*/!is_leaf)) {
    rec_rej(3);
    return HfLeafBurstOutcome::kNotEligible;
  }
  // Note: non-leaf CopyOld descriptors are built directly from live Grids[0..ng-1] in
  // build_full_physics_leaf_epoch, so we do not depend on PpmLevelGraphCache's d_copy_old.
  if (!get_cached_sbc_parent_level(level, NumberOfGrids, fg, /*accel=*/false, sbc_par) ||
      (NumberOfGrids > 1 &&
       !get_cached_sib_halo_level(level, NumberOfGrids, fg, /*accel=*/false, sbc_sib))) {
    rec_rej(4);
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (SelfGravity) {
    if (!get_cached_dep_part_level(level, NumberOfGrids, fg, dep, Grids)) {
      rec_rej(5);
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_pdf_levels(level, NumberOfGrids, fg, pdf, &st.summary.pdf_rej_mask, Grids,
                               SiblingList, MetaData)) {
      rec_rej(6);
      return HfLeafBurstOutcome::kNotEligible;
    }
    const std::uint64_t mg_ep = GetLevelSiblingEpoch(level);
    if ((!get_cached_mg_level(level, NumberOfGrids, mg_ep, mg) &&
         !get_cached_persistent_mg_level(level, NumberOfGrids, mg_ep, mg)) ||
        mg.num_light != mg.num_patches) {
      rec_rej(7);
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_grav_accel_level(level, NumberOfGrids, fg_hydro, grav)) {
      rec_rej(8);
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!get_cached_sbc_parent_level(level, NumberOfGrids, fg, /*accel=*/true, sab_par) ||
        (NumberOfGrids > 1 &&
         !get_cached_sib_halo_level(level, NumberOfGrids, fg, /*accel=*/true, sab_sib))) {
      rec_rej(9);
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  if (StarParticleCreation != 0) {
    if (!get_cached_star_filter_level(level, NumberOfGrids, fg, star_filt)) {
      rec_rej(10);
      return HfLeafBurstOutcome::kNotEligible;
    }
  }

  if (!st.leaf_kt.ensure_loaded(be)) {
    rec_rej(11);
    return HfLeafBurstOutcome::kNotEligible;
  }

  // On non-leaf levels, allocate & zero pooled GPU SubgridFluxesEstimate now (only after
  // all cheap gates and 10 cache snapshots have succeeded), and bind their exact slabs.
  std::vector<Real *> flat_sf_slabs;
  std::vector<int> flat_sf_grid_idx;
  std::vector<int> flat_sf_nfields;
  bool created_nonleaf_fluxes = false;
  auto release_nonleaf_fluxes = [&]() noexcept {
    if (!created_nonleaf_fluxes) {
      return;
    }
    if (ReleaseLevelFluxArena(SubgridFluxesEstimate)) {
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        SubgridFluxesEstimate[g1] = nullptr;
      }
    }
    created_nonleaf_fluxes = false;
  };
  if (!is_leaf) {
    if (CreateFluxes(Grids, SubgridFluxesEstimate, NumberOfGrids, NumberOfSubgrids) == FAIL) {
      rec_rej(11);
      return HfLeafBurstOutcome::kNotEligible;
    }
    created_nonleaf_fluxes = true;
    const bool rebuild_sf = ppm.subfaces_stale;
    if (rebuild_sf) {
      for (int d = 0; d < 3; ++d) {
        ppm.h_subfaces[d].clear();
        ppm.d_subface_offs[d] = nullptr;
        ppm.total_face_elems[d] = 0u;
      }
    } else {
      flat_sf_slabs.reserve(ppm.h_subfaces[0].size());
      flat_sf_grid_idx.reserve(ppm.h_subfaces[0].size());
      flat_sf_nfields.reserve(ppm.h_subfaces[0].size());
    }
    for (int li = 0; li < NumberOfGrids; ++li) {
      const int g1 = hydro_order[static_cast<std::size_t>(li)];
      const int nsub = NumberOfSubgrids[g1];
      grid *g = Grids[g1]->GridData;
      const int rank = g->GetGridRank();
      std::int64_t ggs[3] = {0, 0, 0};
      if (rebuild_sf) {
        for (int d = 0; d < rank; ++d) {
          ggs[d] = enzo::nint<std::int64_t>((g->GetGridLeftEdge(d) - DomainLeftEdge[d]) /
                                            g->GetCellWidthSafe(d)) -
                   g->GetGridStartIndex(d);
        }
      }
      for (int s = 0; s < nsub; ++s) {
        fluxes *sf = SubgridFluxesEstimate[g1][s];
        if (sf == nullptr) {
          continue;
        }
        if (sf->FluxDeviceSlab == nullptr || !sf->FluxDeviceValid) {
          release_nonleaf_fluxes();
          rec_rej(11);
          return HfLeafBurstOutcome::kNotEligible;
        }
        flat_sf_slabs.push_back(sf->FluxDeviceSlab);
        flat_sf_grid_idx.push_back(li);
        flat_sf_nfields.push_back(sf->FluxNumFields);
        if (rebuild_sf) {
          for (int d = 0; d < rank; ++d) {
            const int idim = (d == 0) ? 1 : 0;
            const int jdim = (d == 2) ? 1 : 2;
            enzo::ppm::PpmSubgridFaceDesc fd{};
            fd.d_flux_slab = sf->FluxDeviceSlab;
            fd.h_flux_slab = sf->FluxHostSlab;
            fd.dim_offset = sf->FluxDimOffset[d];
            fd.face_size = sf->FluxFaceSize[d];
            fd.nfields = sf->FluxNumFields;
            fd.fistart = static_cast<int>(sf->RightFluxStartGlobalIndex[d][idim] - ggs[idim]);
            fd.fiend = static_cast<int>(sf->RightFluxEndGlobalIndex[d][idim] - ggs[idim]);
            fd.fjstart = static_cast<int>(sf->RightFluxStartGlobalIndex[d][jdim] - ggs[jdim]);
            fd.fjend = static_cast<int>(sf->RightFluxEndGlobalIndex[d][jdim] - ggs[jdim]);
            fd.lface = static_cast<int>(sf->LeftFluxStartGlobalIndex[d][d] - ggs[d]);
            fd.rface = static_cast<int>(sf->RightFluxStartGlobalIndex[d][d] - ggs[d] + 1);
            fd.grid_idx = li;
            fd.dim = d;
            ppm.h_subfaces[d].push_back(fd);
            ppm.total_face_elems[d] += static_cast<std::uint64_t>(fd.fiend - fd.fistart + 1) *
                                       static_cast<std::uint64_t>(fd.fjend - fd.fjstart + 1);
          }
        }
      }
    }
    const int rank0 = fg_hydro->GetGridRank();
    bool sf_size_ok = true;
    for (int d = 0; d < rank0; ++d) {
      if (flat_sf_slabs.size() != ppm.h_subfaces[d].size()) {
        sf_size_ok = false;
      }
    }
    if (!sf_size_ok) {
      release_nonleaf_fluxes();
      rec_rej(11);
      return HfLeafBurstOutcome::kNotEligible;
    }
  }

  // Ensure all required device slabs are marked device-valid before replay.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    grid *par = Grids[g1]->ParentGrid->GridData;
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (!is_leaf) {
      const int nf = g->ReturnNumberOfBaryonFields();
      const int sz = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
      g->EnsureOldBaryonSlab(nf, sz);
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
      if (SelfGravity) {
        g->EnsureOldAccelSlab(sz, false);
        g->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
      }
    } else if (g->GetDeviceOldBaryonSlab() != nullptr) {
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
    if (is_leaf && FluxCorrection && g->ReturnBoundaryFluxesPtr() != nullptr) {
      RequireFluxesOnDevice(g->ReturnBoundaryFluxesPtr(), g->GetGridRank(),
                            g->ReturnNumberOfBaryonFields(), enzo::target::AccessMode::kReadWrite);
    }
  }
  {
    auto &pstore = enzo::particles::RankParticleStore::instance();
    if (pstore.is_initialized()) {
      const auto hv = pstore.host_view();
      const int pcnt = hv.level_offsets[level + 1] - hv.level_offsets[level];
      if (pcnt > 0) {
        pstore.require_level_on_device(level, enzo::target::AccessMode::kReadWrite);
        if (SelfGravity) {
          pstore.ensure_accel_capacity(/*include_pot=*/false, /*on_device=*/true);
          pstore.require_accel_level_on_device(level, enzo::target::AccessMode::kReadWrite);
        }
      }
      if (SelfGravity && dep.valid && dep.n_dep_particles > pcnt) {
        for (int ls = level + 1; ls < MAX_DEPTH_OF_HIERARCHY; ++ls) {
          if (hv.level_offsets[ls + 1] > hv.level_offsets[ls]) {
            pstore.require_level_on_device(ls, enzo::target::AccessMode::kReadOnly);
          }
        }
      }
    }
  }

  auto &ep = st.level_epochs[level];
  bool only_sf_changed = false;
  int ep_fail_rsn = 0;
  if (!leaf_epoch_pointers_match(ep, is_leaf, /*wcycle_mode=*/false, Grids, hydro_order,
                                 NumberOfGrids, level, cfl, dep, pdf, mg, grav, ppm, sbc_par,
                                 sbc_sib, sab_par, sab_sib, star_filt, flat_sf_slabs, nullptr,
                                 nullptr, &only_sf_changed, &ep_fail_rsn)) {
    ++st.summary.epoch_rebuilds;
    if (ep_fail_rsn >= 0 && ep_fail_rsn < 8) {
      ++st.summary.ep_reb_rsn[ep_fail_rsn];
    }
    if (!build_full_physics_leaf_epoch(be, ep, is_leaf, /*wcycle_mode=*/false, MetaData, Grids,
                                       hydro_order, NumberOfGrids, level, cfl, dep, pdf, mg, grav,
                                       sab_par, sab_sib, ppm, star_filt, sbc_par, sbc_sib,
                                       flat_sf_slabs, flat_sf_grid_idx, flat_sf_nfields)) {
      release_nonleaf_fluxes();
      rec_rej(11);
      return HfLeafBurstOutcome::kNotEligible;
    }
  } else if (only_sf_changed && ep.pack.has_value()) {
    // Fast in-place subface flux-slab pointer refresh (zero StagingPack realloc or CPU rebuild!).
    auto &pk = *ep.pack;
    bool patch_ok = true;
    for (int d = 0; d < 3 && patch_ok; ++d) {
      if (ep.sl_sf[d].empty()) {
        continue;
      }
      if (ep.sl_sf[d].count != flat_sf_slabs.size()) {
        patch_ok = false;
        break;
      }
      auto *h_arr = pk.host_ptr(ep.sl_sf[d]);
      for (std::size_t k = 0; k < flat_sf_slabs.size(); ++k) {
        h_arr[k].d_flux_slab = flat_sf_slabs[k];
      }
      patch_ok &= be->memcpy_h2d_async(pk.device_ptr(ep.sl_sf[d]), h_arr, ep.sl_sf[d].bytes);
    }
    if (!patch_ok) {
      release_nonleaf_fluxes();
      rec_rej(11);
      return HfLeafBurstOutcome::kNotEligible;
    }
    ep.bound_subflux_slabs.assign(flat_sf_slabs.begin(), flat_sf_slabs.end());
    ++st.summary.subflux_patches;
  }

  SharedHfGraph *sg = ensure_shared_hf_graph(be, st.leaf_kt, st.shared_graphs, ep.graph_key,
                                             st.summary.epochs_built);
  if (sg == nullptr) {
    release_nonleaf_fluxes();
    rec_rej(11);
    return HfLeafBurstOutcome::kNotEligible;
  }

  HfLeafLiveState h_live = ep.h_live_template;
  h_live.d_ppm_bind = sg->d_ppm_bind;
  h_live.d_mg_bind = sg->d_mg_bind;
  h_live.t_cur = t_start;
  h_live.old_time = fg->ReturnOldTime();
  if (post_rt_step) {
    h_live.fixed_dt_mode = 1;
    h_live.dt_cur = *dtThisLevel;
    h_live.next_dt_so_far = static_cast<Coord>(*dtThisLevelSoFar);
    h_live.dt_so_far = h_live.next_dt_so_far - static_cast<Coord>(*dtThisLevel);
    h_live.rt_enabled = 0;
    h_live.photon_time = Coord(1.0e20);
  } else {
    h_live.fixed_dt_mode = 0;
    h_live.dt_so_far = static_cast<Coord>(*dtThisLevelSoFar);
    h_live.next_dt_so_far = h_live.dt_so_far;
#ifdef TRANSFER
    h_live.rt_enabled = (RadiativeTransfer != 0) ? 1 : 0;
    h_live.photon_time = PhotonTime;
#else
    h_live.rt_enabled = 0;
    h_live.photon_time = Coord(1.0e20);
#endif
  }
  h_live.dt_parent = static_cast<Coord>(dtLevelAbove);
  h_live.parent_time = p_time;
  h_live.parent_old_time = p_old_time;
  h_live.stop_time = MetaData->StopTime;
  h_live.level_cycle_count = LevelCycleCount[level];
  h_live.steps_since_rebuild = StepsSinceRebuildHierarchy[level];
  h_live.subcycles_done = 0;
  h_live.max_burst_steps =
      (is_leaf && !post_rt_step) ? std::max(1, parse_env_int("ENZO_HOST_FREE_BURST_TICKS", 64)) : 1;
  h_live.force_star_tail = need_host_star_tail ? 1 : 0;
  h_live.bailout_mask = kBailoutNone;

  HfStepBind h_bind = ep.h_bind_template;
  h_bind.d_live = sg->d_live;

  // Upload compact fixed-address binding pack (~3 KiB) async on graph stream, launch SharedHfGraph,
  // and sync ONCE for the entire burst (leaf) or pre-recursion step (non-leaf)!
  auto &bp = *sg->bind_pack;
  *bp.host_ptr(sg->sl_live) = h_live;
  *bp.host_ptr(sg->sl_bind) = h_bind;
  *bp.host_ptr(sg->sl_mg_bind) = ep.h_mg_bind_template;
  *bp.host_ptr(sg->sl_ppm_bind) = ep.h_ppm_bind_template;
  *bp.host_ptr(sg->sl_cool_bind) = ep.h_cool_bind_template;
  const bool ok_h2d = be->memcpy_h2d_async(bp.device_base(), bp.host_base(), bp.total_bytes());
  const bool ok_lch = ok_h2d && be->launch(sg->exec);
  const bool ok_d2h = ok_lch && be->memcpy_d2h_async(bp.host_ptr(sg->sl_live), sg->d_live,
                                                     sizeof(HfLeafLiveState));
  const bool ok_syn = ok_d2h && be->sync();
  if (!ok_syn) {
    release_nonleaf_fluxes();
    std::fprintf(stderr,
                 "[HF_SYNC_ERR] lvl=%d ng=%d ok_h2d=%d ok_lch=%d ok_d2h=%d ok_syn=%d\n", level,
                 NumberOfGrids, ok_h2d ? 1 : 0, ok_lch ? 1 : 0, ok_d2h ? 1 : 0, ok_syn ? 1 : 0);
    return HfLeafBurstOutcome::kNotEligible;
  }
  const HfLeafLiveState out = *bp.host_ptr(sg->sl_live);
  ++st.summary.leaf_burst_launches;
  st.summary.last_bailout_mask = out.bailout_mask;

  const int k_done = out.subcycles_done;
  if (is_leaf) {
    // Sync clocks, counters, and accounting for all `k = out.subcycles_done` completed leaf steps.
    if (k_done > 0) {
      const Coord dt_elapsed = out.t_cur - t_start;
      if (!post_rt_step) {
        *dtThisLevelSoFar = static_cast<Real>(out.dt_so_far);
        *dtThisLevel = out.dt_last_completed;
        TimeSinceRebuildHierarchy[level] += static_cast<Real>(dt_elapsed);
      }
      StepsSinceRebuildHierarchy[level] = out.steps_since_rebuild;
      LevelCycleCount[level] = out.level_cycle_count;
      LevelSubCycleCount[level] += k_done;
      MetaData->SubcycleNumber += k_done;
      MetaData->MovieTimestepCounter += k_done;
      cycle_io += k_done;
      st.summary.subcycles_gpu += static_cast<std::uint64_t>(k_done);
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_gpu_lvl[level] += static_cast<std::uint64_t>(k_done);
      }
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
      if (sync_out != nullptr) {
        sync_out->k_done = k_done;
        sync_out->steps_since_rebuild = out.steps_since_rebuild;
        sync_out->level_cycle_count = out.level_cycle_count;
        sync_out->t_start = t_start;
        sync_out->t_cur = out.t_cur;
        sync_out->old_time = out.old_time;
        sync_out->dt_so_far = out.dt_so_far;
        sync_out->dt_last_completed = out.dt_last_completed;
      }
    }

    if ((out.bailout_mask & kBailoutNumeric) != 0u) {
      ++st.summary.subtrees_bailed;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
    if (post_rt_step && k_done == 1 && (out.bailout_mask & kBailoutStarEvent) == 0u) {
      if ((out.bailout_mask & kBailoutDone) != 0u) {
        ++st.summary.subtrees_completed;
      }
      return HfLeafBurstOutcome::kStarMidStepHandled;
    }
    if ((out.bailout_mask & kBailoutDone) != 0u) {
      ++st.summary.subtrees_completed;
      return HfLeafBurstOutcome::kCompleted;
    }
    if ((out.bailout_mask & kBailoutRT) != 0u) {
      ++st.summary.leaf_rt_bailouts;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
  } else {
    // Non-leaf level (`max_burst_steps == 1`): either 1 pre-recursion step finished cleanly,
    // RT/numeric bailed cleanly before modifying state (`k_done == 0`), or StarFilter fired.
    if ((out.bailout_mask & kBailoutNumeric) != 0u) {
      release_nonleaf_fluxes();
      ++st.summary.subtrees_bailed;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
    if ((out.bailout_mask & kBailoutRT) != 0u) {
      release_nonleaf_fluxes();
      ++st.summary.leaf_rt_bailouts;
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
    if (k_done == 1 && (out.bailout_mask & kBailoutStarEvent) == 0u) {
      if (!post_rt_step) {
        *dtThisLevelSoFar = static_cast<Real>(out.dt_so_far);
        *dtThisLevel = out.dt_last_completed;
        TimeSinceRebuildHierarchy[level] += out.dt_last_completed;
      }
      st.summary.subcycles_gpu += 1u;
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_gpu_lvl[level] += 1u;
      }
      if (G_TotalNumberOfStars > 0) {
        LastSupernovaTime = out.t_cur;
      }
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        grid *g = Grids[g1]->GridData;
        g->SetOldTime(out.old_time);
        g->SetTime(out.t_cur);
        g->SetTimeStep(out.dt_last_completed);
        if (g->ReturnNumberOfStars() > 0) {
          g->MarkStarParticlesDirty();
        }
      }
      if ((out.bailout_mask & kBailoutDone) != 0u) {
        ++st.summary.subtrees_completed;
      }
      return HfLeafBurstOutcome::kNonLeafPreStepDone;
    }
    if ((out.bailout_mask & kBailoutStarEvent) == 0u) {
      release_nonleaf_fluxes();
      return HfLeafBurstOutcome::kBailoutContinueHost;
    }
  }

  // Handle mid-step StarFilter candidate bailout or planned non-leaf CONT_SUPERNOVA tail:
  // CFL + PDF + MG + Grav/SAB + PPM + PartAdv + Cool + StarFilter already finished on GPU
  // inside SharedHfGraph; finish any candidate StarParticleHandler + Comov + StarFinalize + SBC.
  if ((out.bailout_mask & kBailoutStarEvent) != 0u) {
    bool any_star_cand = false;
    std::vector<std::uint8_t> h_sflags;
    if (out.comov_done_in_step == 0) {
      h_sflags.assign(static_cast<std::size_t>(std::max(1, ep.n_star_grids)), 1u);
      if (ep.d_star_flags != nullptr && ep.n_star_grids > 0) {
        enzo::device_pool::memcpy_d2h(h_sflags.data(), ep.d_star_flags,
                                      static_cast<std::size_t>(ep.n_star_grids), 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        if (g1 >= static_cast<int>(h_sflags.size()) ||
            h_sflags[static_cast<std::size_t>(g1)] != 0u) {
          any_star_cand = true;
          break;
        }
      }
    }
    if (!need_host_star_tail || any_star_cand) {
      ++st.summary.leaf_star_bailouts;
    }

    if (!post_rt_step) {
      *dtThisLevel = out.dt_cur;
      *dtThisLevelSoFar = static_cast<Real>(out.next_dt_so_far);
      TimeSinceRebuildHierarchy[level] += out.dt_cur;
    }
    enzo::particles::RankParticleStore::instance().mark_level_device_dirty(level);
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *g = Grids[g1]->GridData;
      g->SetOldTime(out.t_cur);
      g->SetTime(out.t_cur);
      g->SetTimeStep(out.dt_cur);
      if (g->ReturnNumberOfStars() > 0) {
        g->MarkStarParticlesDirty();
      }
    }

    std::vector<int> prev_star_cnt(static_cast<std::size_t>(NumberOfGrids), 0);
    RecordTotalStarParticleCount(Grids, NumberOfGrids, prev_star_cnt.data());

    if (any_star_cand) {
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        if (g1 < static_cast<int>(h_sflags.size()) &&
            h_sflags[static_cast<std::size_t>(g1)] == 0u) {
          continue;
        }
        Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level, dtLevelAbove,
                                                 Real(0.0));
      }
    }
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      Grids[g1]->GridData->DeleteParticleAcceleration();
      Grids[g1]->GridData->SetTimeNextTimestep();
    }
    enzo::level::LevelPipeline::FlushLevelParticleMutations(level);
    if (G_TotalNumberOfStars > 0 && (any_star_cand || need_host_star_tail)) {
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        if (Grids[g1]->GridData->ReturnNumberOfStars() > 0) {
          enzo::stars::InvalidateStarCache();
          break;
        }
      }
    }
    if (ComovingCoordinates && EOSType == 0 && out.comov_done_in_step == 0) {
      enzo::level::LevelPipeline::ApplyLevelComovingExpansion(Grids, NumberOfGrids);
    }
    if (is_leaf && sync_out != nullptr) {
      // Accumulate GPU exterior subfluxes before collective StarParticleFinalize + SBC in wrapper.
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
      sync_out->star_mid_step = 1;
      sync_out->t_cur = out.t_cur;
      sync_out->dt_cur = out.dt_cur;
      sync_out->next_dt_so_far = out.next_dt_so_far;
      if (star_prev_cnt_out != nullptr) {
        *star_prev_cnt_out = std::move(prev_star_cnt);
      }
      return HfLeafBurstOutcome::kStarMidStepHandled;
    }
    StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, prev_star_cnt.data(),
                         output_now_io);
    SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                          LevelArray[level], enzo::amr::BoundaryFieldTarget::Baryons);

    if (is_leaf) {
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
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_host_lvl[level]++;
      }
      return HfLeafBurstOutcome::kStarMidStepHandled;
    }

    if (need_host_star_tail && !any_star_cand) {
      st.summary.subcycles_gpu += 1u;
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_gpu_lvl[level] += 1u;
      }
    } else {
      st.summary.subcycles_total_all++;
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_host_lvl[level]++;
      }
    }
    return HfLeafBurstOutcome::kNonLeafPreStepDone;
  }

  release_nonleaf_fluxes();
  return HfLeafBurstOutcome::kBailoutContinueHost;
}

HfLeafBurstOutcome try_evolve_subtree_full_physics_host_free_impl(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int level, int l_max, Real dtLevelAbove,
    Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io, HfWCycleSyncMsg *sync_out) {
  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  for (int l = level; l <= l_max; ++l) {
    if (!st.full_physics_level_eligible[l]) {
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
  // Ensure intermediate levels `[level+1 .. l_max-1]` do not need a RebuildHierarchy
  // on their very next subcycle, and compute safe multi-top-step W-cycle burst count.
  int min_inter_rem = std::max(1, RebuildHierarchyCycleSkip[level]) - StepsSinceRebuildHierarchy[level];
  for (int l = level + 1; l < l_max; ++l) {
    const int rskip = std::max(1, RebuildHierarchyCycleSkip[l]);
    const int rem = rskip - StepsSinceRebuildHierarchy[l];
    if (rem <= 1) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (rem - 1 < min_inter_rem) {
      min_inter_rem = rem - 1;
    }
  }
  const int safe_max_top_steps = std::max(1, std::min(4, min_inter_rem));

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available() || !be->supports_conditional_nodes()) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  grid *fg_top = Grids[0]->GridData;
  grid *fg_top_par = (Grids[0]->ParentGrid != nullptr) ? Grids[0]->ParentGrid->GridData : nullptr;
  if (fg_top == nullptr || fg_top_par == nullptr) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  const Coord t_start = fg_top->ReturnTime();
  const Coord dt_rem = static_cast<Coord>(dtLevelAbove) - static_cast<Coord>(*dtThisLevelSoFar);
  if (dt_rem <= Coord(0.0)) {
    return HfLeafBurstOutcome::kCompleted;
  }
#ifdef TRANSFER
  if (RadiativeTransfer != 0) {
    if (t_start >= PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    const Coord prev_dt = static_cast<Coord>(fg_top->ReturnTimeStep());
    const Coord est_dt = (prev_dt > Coord(0.0) && prev_dt < dt_rem) ? prev_dt : dt_rem;
    if (t_start + est_dt * Coord(0.95) > PhotonTime) {
      return HfLeafBurstOutcome::kNotEligible;
    }
  }
#endif
  const Coord t_window_end = t_start + dt_rem;
  const Coord top_p_time = fg_top_par->ReturnTime();
  const Coord top_p_old_time = fg_top_par->ReturnOldTime();

  // RAII holder for per-level HierarchyEntry** arrays allocated for l > level.
  struct LevelGridsGuard {
    HierarchyEntry **arr[kHfWCycleMaxLevels] = {};
    int ng[kHfWCycleMaxLevels] = {};
    std::vector<int> horder[kHfWCycleMaxLevels];
    bool owned[kHfWCycleMaxLevels] = {};
    ~LevelGridsGuard() {
      for (int l = 0; l < kHfWCycleMaxLevels; ++l) {
        if (owned[l] && arr[l] != nullptr) {
          delete[] arr[l];
        }
      }
    }
  } lg;

  lg.arr[level] = Grids;
  lg.ng[level] = NumberOfGrids;
  lg.horder[level] = hydro_order;

  for (int l = level + 1; l <= l_max; ++l) {
    HierarchyEntry **gl = nullptr;
    const int ngl = GenerateGridArray(LevelArray, l, &gl);
    lg.arr[l] = gl;
    lg.ng[l] = ngl;
    lg.owned[l] = true;
    if (ngl <= 0 || ngl > kHfLeafMaxGrids || gl == nullptr) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    lg.horder[l].resize(static_cast<std::size_t>(ngl));
    for (int g1 = 0; g1 < ngl; ++g1) {
      lg.horder[l][static_cast<std::size_t>(g1)] = g1;
    }
    if (ngl > 1) {
      std::sort(lg.horder[l].begin(), lg.horder[l].end(), [&](int a, int b) {
        const bool la = (gl[a]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
        const bool lb = (gl[b]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
        if (la != lb) {
          return la;
        }
        if (!la) {
          return a < b;
        }
        return gl[a]->GridData->GetActiveSize() > gl[b]->GridData->GetActiveSize();
      });
    }
  }

  // Validate uniform clocks, star-feedback quiet window, and warmed caches across [level..l_max].
  if (!st.leaf_kt.ensure_loaded(be)) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  static const std::vector<Real *> kEmptyRealPtrs;
  static const std::vector<int> kEmptyInts;
  SharedHfGraphKey shared_key{};
  bool have_key = false;

  for (int l = level; l <= l_max; ++l) {
    HierarchyEntry **Gl = lg.arr[l];
    const int ngl = lg.ng[l];
    const auto &hol = lg.horder[l];
    const bool is_leaf_l = (l == l_max);
    grid *fg = Gl[0]->GridData;
    grid *fg_hydro = Gl[hol[0]]->GridData;
    for (int g1 = 0; g1 < ngl; ++g1) {
      grid *g = Gl[g1]->GridData;
      grid *par = (Gl[g1]->ParentGrid != nullptr) ? Gl[g1]->ParentGrid->GridData : nullptr;
      if (g == nullptr || par == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          g->ReturnTime() != t_start) {
        return HfLeafBurstOutcome::kNotEligible;
      }
      if (l == level && (par->ReturnTime() != top_p_time || par->ReturnOldTime() != top_p_old_time)) {
        return HfLeafBurstOutcome::kNotEligible;
      }
    }
    if (classify_star_feedback_on_level(LevelArray, l, t_start, t_window_end,
                                        st.summary.star_rej_mask) !=
        StarQuietMode::kCompletelyQuiet) {
      return HfLeafBurstOutcome::kNotEligible;
    }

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
    UfgFluxCacheSnap ufg_flux{};
    UfgProjCacheSnap ufg_proj{};

    const std::uint64_t child_ep_l =
        (l + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(l + 1) : 0u;
    if (!get_cached_cfl_level(l, ngl, fg, cfl) ||
        !get_cached_ppm_level(l, ngl, GetLevelSiblingEpoch(l), child_ep_l, ppm,
                              /*allow_stale_subfaces=*/!is_leaf_l) ||
        !get_cached_sbc_parent_level(l, ngl, fg, /*accel=*/false, sbc_par) ||
        (ngl > 1 && !get_cached_sib_halo_level(l, ngl, fg, /*accel=*/false, sbc_sib))) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (SelfGravity) {
      const std::uint64_t mg_ep_l = GetLevelSiblingEpoch(l);
      if (!get_cached_dep_part_level(l, ngl, fg, dep, Gl) ||
          !get_cached_pdf_levels(l, ngl, fg, pdf) ||
          (!get_cached_mg_level(l, ngl, mg_ep_l, mg) &&
           !get_cached_persistent_mg_level(l, ngl, mg_ep_l, mg)) ||
          mg.num_light != mg.num_patches || !get_cached_grav_accel_level(l, ngl, fg_hydro, grav) ||
          !get_cached_sbc_parent_level(l, ngl, fg, /*accel=*/true, sab_par) ||
          (ngl > 1 && !get_cached_sib_halo_level(l, ngl, fg, /*accel=*/true, sab_sib))) {
        return HfLeafBurstOutcome::kNotEligible;
      }
    }
    if (StarParticleCreation != 0 && !get_cached_star_filter_level(l, ngl, fg, star_filt)) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    if (!is_leaf_l) {
      grid *first_child = lg.arr[l + 1][0]->GridData;
      if (!get_cached_ufg_flux_level(l, first_child, ufg_flux) ||
          !get_cached_ufg_proj_level(l, first_child, ufg_proj)) {
        return HfLeafBurstOutcome::kNotEligible;
      }
    }

    // Ensure all required device slabs are device-valid before replay.
    for (int g1 = 0; g1 < ngl; ++g1) {
      grid *g = Gl[g1]->GridData;
      grid *par = Gl[g1]->ParentGrid->GridData;
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (!is_leaf_l) {
        const int nf = g->ReturnNumberOfBaryonFields();
        const int sz = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
        g->EnsureOldBaryonSlab(nf, sz);
        g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
        if (SelfGravity) {
          g->EnsureOldAccelSlab(sz, false);
          g->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
        }
      } else if (g->GetDeviceOldBaryonSlab() != nullptr) {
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
      if (FluxCorrection) {
        if (g->ReturnBoundaryFluxesPtr() == nullptr) {
          g->PrepareBoundaryFluxes();
        }
        fluxes *bf = g->ReturnBoundaryFluxesPtr();
        if (bf == nullptr) {
          return HfLeafBurstOutcome::kNotEligible;
        }
        RequireFluxesOnDevice(bf, g->GetGridRank(), g->ReturnNumberOfBaryonFields(),
                              enzo::target::AccessMode::kReadWrite);
      }
    }

    auto &ep = st.wcycle_epochs[l];
    const UfgFluxCacheSnap *uf_ptr = is_leaf_l ? nullptr : &ufg_flux;
    const UfgProjCacheSnap *up_ptr = is_leaf_l ? nullptr : &ufg_proj;
    if (!leaf_epoch_pointers_match(ep, is_leaf_l, /*wcycle_mode=*/true, Gl, hol, ngl, l, cfl, dep,
                                   pdf, mg, grav, ppm, sbc_par, sbc_sib, sab_par, sab_sib,
                                   star_filt, kEmptyRealPtrs, uf_ptr, up_ptr)) {
      if (!build_full_physics_leaf_epoch(be, ep, is_leaf_l, /*wcycle_mode=*/true, MetaData, Gl, hol,
                                         ngl, l, cfl, dep, pdf, mg, grav, sab_par, sab_sib, ppm,
                                         star_filt, sbc_par, sbc_sib, kEmptyRealPtrs, kEmptyInts,
                                         kEmptyInts, uf_ptr, up_ptr)) {
        return HfLeafBurstOutcome::kNotEligible;
      }
    }

    if (!have_key) {
      shared_key = ep.graph_key;
      have_key = true;
    } else {
      SharedHfGraphKey cmp = ep.graph_key;
      const int max_bkt = std::max(shared_key.mg_bucket_patches, cmp.mg_bucket_patches);
      const int max_ol = std::max(shared_key.mg_outer_launches, cmp.mg_outer_launches);
      const bool any_pers = shared_key.mg_use_persistent || cmp.mg_use_persistent;
      const bool any_stat = shared_key.mg_use_static_persistent || cmp.mg_use_static_persistent;
      const bool all_pers = shared_key.mg_all_persistent && cmp.mg_all_persistent;
      const int max_pt = std::max(shared_key.mg_persist_teams, cmp.mg_persist_teams);
      const int max_st = std::max(shared_key.mg_static_teams, cmp.mg_static_teams);
      const bool all_nowf = shared_key.mg_use_nowf && cmp.mg_use_nowf;
      shared_key.mg_bucket_patches = max_bkt;
      shared_key.mg_outer_launches = max_ol;
      shared_key.mg_use_persistent = any_pers;
      shared_key.mg_use_static_persistent = any_stat;
      shared_key.mg_all_persistent = all_pers;
      shared_key.mg_persist_teams = max_pt;
      shared_key.mg_static_teams = max_st;
      shared_key.mg_use_nowf = all_nowf;
      cmp.mg_bucket_patches = max_bkt;
      cmp.mg_outer_launches = max_ol;
      cmp.mg_use_persistent = any_pers;
      cmp.mg_use_static_persistent = any_stat;
      cmp.mg_all_persistent = all_pers;
      cmp.mg_persist_teams = max_pt;
      cmp.mg_static_teams = max_st;
      cmp.mg_use_nowf = all_nowf;
      if (!(shared_key == cmp)) {
        return HfLeafBurstOutcome::kNotEligible;
      }
    }
  }

  SharedHfWCycleGraph *wg = ensure_shared_hf_wcycle_graph(
      be, st.leaf_kt, st.shared_wcycle_graphs, shared_key, st.summary.epochs_built);
  if (wg == nullptr) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  // Populate W-cycle state and per-level templates into wg->bind_pack (~24 KiB).
  auto &bp = *wg->bind_pack;
  HfWCycleState h_w{};
  h_w.l_top = level;
  h_w.l_max = l_max;
  h_w.cur_lvl = level;
  h_w.phase = 1;  // level's Step-2 SBC/ClearBF already ran on host.
  h_w.top_steps_done = 0;
  const int env_top_cap = parse_env_int("ENZO_HOST_FREE_WCYCLE_TOP_STEPS", 4);
  h_w.max_top_steps = std::max(1, std::min(safe_max_top_steps, env_top_cap));
  h_w.total_ticks = 0;
  h_w.max_ticks = std::max(32, parse_env_int("ENZO_HOST_FREE_WCYCLE_MAX_TICKS", 256));
  h_w.bailout_mask = kBailoutNone;
  h_w.bailout_level = -1;
  h_w.top_parent_time = top_p_time;
  h_w.top_parent_old_time = top_p_old_time;
#ifdef TRANSFER
  h_w.rt_enabled = (RadiativeTransfer != 0) ? 1 : 0;
  h_w.photon_time = PhotonTime;
#else
  h_w.rt_enabled = 0;
  h_w.photon_time = Coord(1.0e20);
#endif
  h_w.stop_time = MetaData->StopTime;
  h_w.d_active_live = wg->d_live;
  h_w.d_active_bind = wg->d_bind;
  h_w.d_active_mg_bind = wg->d_mg_bind;
  h_w.d_active_ppm_bind = wg->d_ppm_bind;
  h_w.d_active_cool_bind = wg->d_cool_bind;

  HfLeafLiveState *h_lvl_live = bp.host_ptr(wg->sl_lvl_live);
  HfStepBind *h_lvl_bind = bp.host_ptr(wg->sl_lvl_bind);
  enzo::grav::MgGraphLiveBind *h_lvl_mg = bp.host_ptr(wg->sl_lvl_mg_bind);
  enzo::cooling::HfCoolBind *h_lvl_cool = bp.host_ptr(wg->sl_lvl_cool_bind);

  for (int l = level; l <= l_max; ++l) {
    const auto &ep = st.wcycle_epochs[l];
    h_w.t_cur[l] = t_start;
    h_w.old_time[l] = lg.arr[l][0]->GridData->ReturnOldTime();
    h_w.dt_so_far[l] = (l == level) ? static_cast<Coord>(*dtThisLevelSoFar) : Coord(0.0);
    h_w.dt_parent[l] = (l == level) ? static_cast<Coord>(dtLevelAbove) : Coord(0.0);
    h_w.dt_last[l] = Real(0.0);
    h_w.level_cycle_count[l] = LevelCycleCount[l];
    h_w.steps_since_rebuild[l] = StepsSinceRebuildHierarchy[l];
    h_w.rebuild_skip[l] = std::max(1, RebuildHierarchyCycleSkip[l]);
    h_w.subcycles_done[l] = 0;

    h_lvl_live[l] = ep.h_live_template;
    h_lvl_bind[l] = ep.h_bind_template;
    h_lvl_mg[l] = ep.h_mg_bind_template;
    h_lvl_cool[l] = ep.h_cool_bind_template;
    h_w.d_lvl_live[l] = wg->d_lvl_live + l;
    h_w.d_lvl_bind[l] = wg->d_lvl_bind + l;
    h_w.d_lvl_mg_bind[l] = wg->d_lvl_mg_bind + l;
    h_w.d_lvl_cool_bind[l] = wg->d_lvl_cool_bind + l;
  }

  *bp.host_ptr(wg->sl_wstate) = h_w;
  *bp.host_ptr(wg->sl_live) = st.wcycle_epochs[level].h_live_template;
  *bp.host_ptr(wg->sl_bind) = st.wcycle_epochs[level].h_bind_template;
  *bp.host_ptr(wg->sl_mg_bind) = st.wcycle_epochs[level].h_mg_bind_template;
  *bp.host_ptr(wg->sl_ppm_bind) = st.wcycle_epochs[level].h_ppm_bind_template;
  *bp.host_ptr(wg->sl_cool_bind) = st.wcycle_epochs[level].h_cool_bind_template;

  // ONE async H2D, ONE W-cycle graph launch across [level..l_max], ONE sync!
  const bool ok_h2d = be->memcpy_h2d_async(bp.device_base(), bp.host_base(), bp.total_bytes());
  const bool ok_lch = ok_h2d && be->launch(wg->exec);
  const bool ok_d2h1 =
      ok_lch && be->memcpy_d2h_async(bp.host_ptr(wg->sl_wstate), wg->d_wstate, sizeof(HfWCycleState));
  const bool ok_d2h2 = ok_d2h1 && be->memcpy_d2h_async(bp.host_ptr(wg->sl_live), wg->d_live,
                                                       sizeof(HfLeafLiveState));
  const bool ok_syn = ok_d2h2 && be->sync();
  if (!ok_syn) {
    std::fprintf(stderr, "[HF_WCYCLE_SYNC_ERR] l_top=%d l_max=%d ok=%d/%d/%d/%d/%d\n", level, l_max,
                 ok_h2d ? 1 : 0, ok_lch ? 1 : 0, ok_d2h1 ? 1 : 0, ok_d2h2 ? 1 : 0, ok_syn ? 1 : 0);
    return HfLeafBurstOutcome::kNotEligible;
  }

  const HfWCycleState out_w = *bp.host_ptr(wg->sl_wstate);
  const HfLeafLiveState out_live = *bp.host_ptr(wg->sl_live);

  // Clean zero-step bailout on Tick 1 (e.g. RT reached on l_top): zero state modified.
  if (out_w.total_ticks == 0) {
    if ((out_live.bailout_mask & kBailoutRT) != 0u) {
      ++st.summary.leaf_rt_bailouts;
    }
    return HfLeafBurstOutcome::kNotEligible;
  }

  // Verify clean W-cycle completion at l_top boundary (including clean RT stop before step k+1).
  const bool clean_top_rt = (out_live.bailout_mask == kBailoutRT && out_w.cur_lvl == level &&
                             out_w.phase == 1 && out_w.top_steps_done > 0 &&
                             (out_w.bailout_mask & kBailoutNumeric) == 0u);
  const bool clean_done =
      clean_top_rt ||
      ((out_live.bailout_mask == kBailoutNone) &&
       ((out_w.bailout_mask & (kBailoutDone | kBailoutRebuild)) != 0u) &&
       ((out_w.bailout_mask & kBailoutNumeric) == 0u) && (out_w.top_steps_done > 0));
  if (clean_top_rt) {
    ++st.summary.leaf_rt_bailouts;
  }
  if (!clean_done) {
    ENZO_VFAIL(
        "Host-free W-cycle mid-subtree bailout: l_top={} l_max={} cur_lvl={} phase={} "
        "ticks={} top_done={} w_mask=0x{:x} live_mask=0x{:x}\n",
        level, l_max, out_w.cur_lvl, out_w.phase, out_w.total_ticks, out_w.top_steps_done,
        out_w.bailout_mask, out_live.bailout_mask);
  }

  // Synchronize ALL level clocks, counters, and accounting across [level..l_max].
  std::uint64_t total_sc = 0;
  for (int l = level; l <= l_max; ++l) {
    const int k_l = out_w.subcycles_done[l];
    if (k_l <= 0) {
      continue;
    }
    total_sc += static_cast<std::uint64_t>(k_l);
    const Coord dt_el = out_w.t_cur[l] - t_start;
    TimeSinceRebuildHierarchy[l] += static_cast<Real>(dt_el);
    StepsSinceRebuildHierarchy[l] = out_w.steps_since_rebuild[l];
    LevelCycleCount[l] = out_w.level_cycle_count[l];
    if (l == level) {
      LevelSubCycleCount[l] += k_l;
    } else if (MetaData->StaticHierarchy == 0) {
      LevelSubCycleCount[l] = 0;
    } else {
      LevelSubCycleCount[l] += k_l;
    }
    if (l < kHfSummaryMaxDepth) {
      st.summary.subcycles_gpu_lvl[l] += static_cast<std::uint64_t>(k_l);
    }

    int tot_act = 0;
    for (int g1 = 0; g1 < lg.ng[l]; ++g1) {
      grid *g = lg.arr[l][g1]->GridData;
      g->SetOldTime(out_w.old_time[l]);
      g->SetTime(out_w.t_cur[l]);
      g->SetTimeStep(out_w.dt_last[l]);
      if (g->ReturnNumberOfStars() > 0) {
        g->MarkStarParticlesDirty();
      }
#ifdef TRANSFER
      if (l < l_max) {
        g->MarkRTFieldsDirty();
        g->MarkKdissH2IDirty();
      }
#endif
      tot_act += g->GetActiveSize();
    }
    LevelZoneCycleCount[l] += static_cast<double>(tot_act) * static_cast<double>(k_l);
    LevelZoneCycleCountPerProc[l] += static_cast<double>(tot_act) * static_cast<double>(k_l);
  }

  *dtThisLevelSoFar = static_cast<Real>(out_w.dt_so_far[level]);
  *dtThisLevel = out_w.dt_last[level];
  cycle_io += out_w.top_steps_done;
  MetaData->SubcycleNumber += out_w.subcycles_done[l_max];
  MetaData->MovieTimestepCounter += out_w.subcycles_done[l_max];
  if (G_TotalNumberOfStars > 0) {
    LastSupernovaTime = out_w.t_cur[level];
  }

  ++st.summary.wcycle_launches;
  st.summary.wcycle_subcycles_gpu += total_sc;
  st.summary.subcycles_gpu += total_sc;
  st.summary.last_bailout_mask = out_w.bailout_mask;

  const HfLeafBurstOutcome ret_rc = ((out_w.bailout_mask & kBailoutDone) != 0u)
                                        ? HfLeafBurstOutcome::kCompleted
                                        : HfLeafBurstOutcome::kWCycleSubtreeStepDone;
  if (ret_rc == HfLeafBurstOutcome::kCompleted) {
    ++st.summary.subtrees_completed;
  }

  // Release hf_mutex BEFORE calling RebuildHierarchy (which invokes invalidate_hf_from_level).
  int rebuild_lvl = -1;
  if (StepsSinceRebuildHierarchy[level] < std::max(1, RebuildHierarchyCycleSkip[level])) {
    for (int l = level + 1; l < l_max; ++l) {
      if (StepsSinceRebuildHierarchy[l] >= std::max(1, RebuildHierarchyCycleSkip[l])) {
        rebuild_lvl = l;
        break;
      }
    }
  }
  if (sync_out != nullptr) {
    sync_out->outcome = static_cast<int>(ret_rc);
    sync_out->l_max = l_max;
    sync_out->rebuild_lvl = rebuild_lvl;
    sync_out->t_start = t_start;
    sync_out->out_w = out_w;
  }
  lock.unlock();
  return ret_rc;
}

}  // namespace
#endif  // ENZO_GPU_GRAPHS

HfLeafBurstOutcome try_evolve_level_full_physics_host_free(
    [[maybe_unused]] TopGridData *MetaData, [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] const std::vector<int> &hydro_order,
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int NumberOfSubgrids[],
    [[maybe_unused]] fluxes **SubgridFluxesEstimate[],
    [[maybe_unused]] SiblingGridList SiblingList[], [[maybe_unused]] int level,
    [[maybe_unused]] Real dtLevelAbove, [[maybe_unused]] ExternalBoundary *Exterior,
    [[maybe_unused]] Real *dtThisLevelSoFar, [[maybe_unused]] Real *dtThisLevel,
    [[maybe_unused]] int &cycle_io, [[maybe_unused]] int &output_now_io,
    [[maybe_unused]] bool post_rt_step) {
#if !defined(ENZO_GPU_GRAPHS)
  return HfLeafBurstOutcome::kNotEligible;
#else
  if (!graphs_enabled() || MetaData == nullptr || LevelArray == nullptr || Grids == nullptr ||
      NumberOfGrids <= 0 || NumberOfGrids > kHfLeafMaxGrids || level <= 0 ||
      level >= kMaxGraphHierarchyDepth || dtLevelAbove <= Real(0.0) ||
      (!post_rt_step && *dtThisLevelSoFar >= dtLevelAbove) ||
      (post_rt_step &&
       (*dtThisLevel <= Real(0.0) ||
        level > parse_env_int("ENZO_HOST_FREE_POST_RT_MAX_LEVEL", 6))) ||
      OutputOnDensity != 0 || StopFirstTimeAtDensity > 0.0 ||
      StopFirstTimeAtMetalEnrichedDensity > 0.0 || DrivenFlowProfile != 0 ||
      MetaData->FirstTimestepAfterRestart != FALSE) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  if (NumberOfProcessors <= 1) {
    if (LoadBalancing != 0) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    return try_evolve_level_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, NumberOfSubgrids,
        SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior, dtThisLevelSoFar,
        dtThisLevel, cycle_io, output_now_io, post_rt_step, nullptr, nullptr);
  }
#ifdef USE_MPI
  const bool is_leaf = (LevelArray[level + 1] == nullptr);
  if (!is_leaf || post_rt_step ||
      parse_env_int("ENZO_HOST_FREE_MULTIRANK_SINGLE_OWNER", 1) == 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  const int owner = find_single_owner_for_level(Grids, NumberOfGrids);
  if (owner < 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  if ((StarParticleCreation || StarParticleFeedback) && G_TotalNumberOfStars > 0 &&
      enzo::particles::RankStarTable::instance().global_summary_dirty()) {
    enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false);
  }
  HfLeafSyncMsg msg{};
  std::vector<int> prev_star_cnt;
  if (MyProcessorNumber == owner) {
    const HfLeafBurstOutcome rc = try_evolve_level_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, NumberOfSubgrids,
        SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior, dtThisLevelSoFar,
        dtThisLevel, cycle_io, output_now_io, post_rt_step, &msg, &prev_star_cnt);
    msg.outcome = static_cast<int>(rc);
  }
  MPI_Bcast(&msg, static_cast<int>(sizeof(msg)), MPI_BYTE, owner, MPI_COMM_WORLD);
  if (MyProcessorNumber != owner && msg.k_done > 0) {
    const Coord dt_elapsed = msg.t_cur - msg.t_start;
    *dtThisLevelSoFar = static_cast<Real>(msg.dt_so_far);
    *dtThisLevel = msg.dt_last_completed;
    TimeSinceRebuildHierarchy[level] += static_cast<Real>(dt_elapsed);
    StepsSinceRebuildHierarchy[level] = msg.steps_since_rebuild;
    LevelCycleCount[level] = msg.level_cycle_count;
    LevelSubCycleCount[level] += msg.k_done;
    MetaData->SubcycleNumber += msg.k_done;
    MetaData->MovieTimestepCounter += msg.k_done;
    cycle_io += msg.k_done;
    if (G_TotalNumberOfStars > 0) {
      LastSupernovaTime = msg.t_cur;
    }
    int tot_act_cells = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *g = Grids[g1]->GridData;
      g->SetOldTime(msg.old_time);
      g->SetTime(msg.t_cur);
      g->SetTimeStep(msg.dt_last_completed);
      tot_act_cells += g->GetActiveSize();
    }
    LevelZoneCycleCount[level] +=
        static_cast<double>(tot_act_cells) * static_cast<double>(msg.k_done);
  }
  if (msg.star_mid_step != 0) {
    if (MyProcessorNumber != owner) {
      prev_star_cnt.assign(static_cast<std::size_t>(NumberOfGrids), 0);
      *dtThisLevel = msg.dt_cur;
      *dtThisLevelSoFar = static_cast<Real>(msg.next_dt_so_far);
      TimeSinceRebuildHierarchy[level] += msg.dt_cur;
      for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
        grid *g = Grids[g1]->GridData;
        g->SetOldTime(msg.t_cur);
        g->SetTime(msg.t_cur);
        g->SetTimeStep(msg.dt_cur);
        g->SetTimeNextTimestep();
      }
    }
    StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, prev_star_cnt.data(),
                         output_now_io);
    SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                          LevelArray[level], enzo::amr::BoundaryFieldTarget::Baryons);
    int tot_act = 0;
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      tot_act += Grids[g1]->GridData->GetActiveSize();
    }
    LevelZoneCycleCount[level] += static_cast<double>(tot_act);
    if (MyProcessorNumber == owner) {
      LevelZoneCycleCountPerProc[level] += static_cast<double>(tot_act);
    }
    MetaData->SubcycleNumber++;
    MetaData->MovieTimestepCounter++;
    StepsSinceRebuildHierarchy[level]++;
    LevelCycleCount[level]++;
    LevelSubCycleCount[level]++;
    cycle_io++;
    if (MyProcessorNumber == owner) {
      std::lock_guard<std::mutex> lock(hf_mutex());
      auto &st = hf_state();
      st.summary.subcycles_total_all++;
      if (level < kHfSummaryMaxDepth) {
        st.summary.subcycles_host_lvl[level]++;
      }
    }
    return HfLeafBurstOutcome::kStarMidStepHandled;
  }
  return static_cast<HfLeafBurstOutcome>(msg.outcome);
#else
  return HfLeafBurstOutcome::kNotEligible;
#endif
#endif
}

HfLeafBurstOutcome try_evolve_subtree_full_physics_host_free(
    [[maybe_unused]] TopGridData *MetaData, [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] const std::vector<int> &hydro_order,
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int level,
    [[maybe_unused]] Real dtLevelAbove, [[maybe_unused]] Real *dtThisLevelSoFar,
    [[maybe_unused]] Real *dtThisLevel, [[maybe_unused]] int &cycle_io) {
#if !defined(ENZO_GPU_GRAPHS)
  return HfLeafBurstOutcome::kNotEligible;
#else
  if (parse_env_int("ENZO_HOST_FREE_WCYCLE", 1) == 0 || !graphs_enabled() || MetaData == nullptr ||
      LevelArray == nullptr || Grids == nullptr || NumberOfGrids <= 0 ||
      NumberOfGrids > kHfLeafMaxGrids || level <= 0 || level + 1 >= kHfWCycleMaxLevels ||
      LevelArray[level + 1] == nullptr || ProperNestingBufferZones != 0 ||
      dtLevelAbove <= Real(0.0) || *dtThisLevelSoFar >= dtLevelAbove ||
      OutputOnDensity != 0 || StopFirstTimeAtDensity > 0.0 ||
      StopFirstTimeAtMetalEnrichedDensity > 0.0 || DrivenFlowProfile != 0 ||
      MetaData->FirstTimestepAfterRestart != FALSE || STARMAKE_METHOD(MBH_PARTICLE)) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  int l_max = level;
  while (l_max + 1 < kHfWCycleMaxLevels && l_max + 1 < MAX_DEPTH_OF_HIERARCHY &&
         LevelArray[l_max + 1] != nullptr) {
    ++l_max;
  }
  if (l_max <= level || l_max >= kHfWCycleMaxLevels) {
    return HfLeafBurstOutcome::kNotEligible;
  }

  HfWCycleSyncMsg msg{};
  if (NumberOfProcessors <= 1) {
    if (LoadBalancing != 0) {
      return HfLeafBurstOutcome::kNotEligible;
    }
    const HfLeafBurstOutcome rc = try_evolve_subtree_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, level, l_max, dtLevelAbove,
        dtThisLevelSoFar, dtThisLevel, cycle_io, &msg);
    if (msg.rebuild_lvl > 0) {
      RebuildHierarchy(MetaData, LevelArray, msg.rebuild_lvl);
    }
    return rc;
  }
#ifdef USE_MPI
  if (parse_env_int("ENZO_HOST_FREE_MULTIRANK_SINGLE_OWNER", 1) == 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  const int owner = find_single_owner_for_subtree(LevelArray, Grids, NumberOfGrids, level, l_max);
  if (owner < 0) {
    return HfLeafBurstOutcome::kNotEligible;
  }
  if ((StarParticleCreation || StarParticleFeedback) && G_TotalNumberOfStars > 0 &&
      enzo::particles::RankStarTable::instance().global_summary_dirty()) {
    enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false);
  }
  if (MyProcessorNumber == owner) {
    const HfLeafBurstOutcome rc = try_evolve_subtree_full_physics_host_free_impl(
        MetaData, LevelArray, Grids, hydro_order, NumberOfGrids, level, l_max, dtLevelAbove,
        dtThisLevelSoFar, dtThisLevel, cycle_io, &msg);
    msg.outcome = static_cast<int>(rc);
  }
  MPI_Bcast(&msg, static_cast<int>(sizeof(msg)), MPI_BYTE, owner, MPI_COMM_WORLD);
  const auto ret_rc = static_cast<HfLeafBurstOutcome>(msg.outcome);
  if (MyProcessorNumber != owner &&
      (ret_rc == HfLeafBurstOutcome::kCompleted ||
       ret_rc == HfLeafBurstOutcome::kWCycleSubtreeStepDone)) {
    const HfWCycleState &out_w = msg.out_w;
    for (int l = level; l <= msg.l_max; ++l) {
      const int k_l = out_w.subcycles_done[l];
      if (k_l <= 0) {
        continue;
      }
      const Coord dt_el = out_w.t_cur[l] - msg.t_start;
      TimeSinceRebuildHierarchy[l] += static_cast<Real>(dt_el);
      StepsSinceRebuildHierarchy[l] = out_w.steps_since_rebuild[l];
      LevelCycleCount[l] = out_w.level_cycle_count[l];
      if (l == level) {
        LevelSubCycleCount[l] += k_l;
      } else if (MetaData->StaticHierarchy == 0) {
        LevelSubCycleCount[l] = 0;
      } else {
        LevelSubCycleCount[l] += k_l;
      }
      int tot_act = 0;
      for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
        grid *g = tmp->GridData;
        if (g == nullptr) {
          continue;
        }
        g->SetOldTime(out_w.old_time[l]);
        g->SetTime(out_w.t_cur[l]);
        g->SetTimeStep(out_w.dt_last[l]);
#ifdef TRANSFER
        if (l < msg.l_max) {
          g->MarkRTFieldsDirty();
          g->MarkKdissH2IDirty();
        }
#endif
        tot_act += g->GetActiveSize();
      }
      LevelZoneCycleCount[l] += static_cast<double>(tot_act) * static_cast<double>(k_l);
    }
    *dtThisLevelSoFar = static_cast<Real>(out_w.dt_so_far[level]);
    *dtThisLevel = out_w.dt_last[level];
    cycle_io += out_w.top_steps_done;
    MetaData->SubcycleNumber += out_w.subcycles_done[msg.l_max];
    MetaData->MovieTimestepCounter += out_w.subcycles_done[msg.l_max];
    if (G_TotalNumberOfStars > 0) {
      LastSupernovaTime = out_w.t_cur[level];
    }
  }
  if (msg.rebuild_lvl > 0) {
    RebuildHierarchy(MetaData, LevelArray, msg.rebuild_lvl);
  }
  return ret_rc;
#else
  return HfLeafBurstOutcome::kNotEligible;
#endif
#endif
}

}  // namespace enzo::graph
