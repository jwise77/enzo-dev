/***********************************************************************
/
/  INTERNAL TYPES & CROSS-TU DECLARATIONS FOR HOST-FREE GPU SUBCYCLING
/
/  PURPOSE:
/    Shared internal state, declarative 5-blob kernel table
/    (`HfLeafKernelTable`), per-level VRAM snapshot bundle
/    (`HfSnapshotBundle`), epoch metadata (`FullPhysicsLevelEpoch`),
/    topology-independent graph containers (`SharedHfGraph`,
/    `SharedHfWCycleGraph`), and internal entry points shared across
/    `HostFreeController.C`, `HostFreeEpochBuilder.C`,
/    `HostFreeGraphBuilder.C`, and `HostFreeExecutor.C`.
/
************************************************************************/

#ifndef ENZO_GRAPH_HOST_FREE_INTERNAL_H_
#define ENZO_GRAPH_HOST_FREE_INTERNAL_H_

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "graph/AdaptiveHostFreeController.h"
#include "graph/EvolveLevelHostFree.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphCacheUtils.h"
#include "graph/GraphLaunchHelpers.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/HostFreeSubtreeEngine.h"
#include "graph/PpmGraphRecorder.h"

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

namespace hf_internal {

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

#if defined(ENZO_GPU_GRAPHS)
// Declarative 5-blob kernel table for topology-independent full-physics host-free
// single-level (`SharedHfGraph`) and W-cycle (`SharedHfWCycleGraph`) execution.
struct HfLeafKernelTable {
  GpuGraphBackend *be = nullptr;
  BlobModuleLoader sbc_loader{};
  BlobModuleLoader mg_loader{};
  BlobModuleLoader ppm_loader{};
  BlobModuleLoader cool_loader{};
  BlobModuleLoader sched_loader{};

  // Scheduler / controller kernels (RDC: enzo_sched_blob)
  KernelHandle init_cfl{};
  KernelHandle clock_and_patch{};
  KernelHandle star_gate{};
  KernelHandle advance_clock{};
  KernelHandle wcycle_dispatch{};
  KernelHandle wcycle_after_tail{};
  KernelHandle wcycle_after_ufg{};

  // Topology-independent SharedHfGraph indirect wrappers (enzo_sbc_blob)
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

  // MG indirect kernels (enzo_mg_blob)
  KernelHandle mg_zero_flags_ind{};
  KernelHandle mg_light_1024_nowf{};
  KernelHandle mg_light_ind{};
  KernelHandle mg_pot_shell_ind{};
  KernelHandle mg_step_iter_ind{};
  KernelHandle mg_persist_1024_ind{};
  KernelHandle mg_persist_1024_nowf_ind{};
  KernelHandle mg_persist_1024_static_nowf_ind{};

  // PPM indirect kernels bound directly into a `PpmGraphKernelTable` so
  // `HostFreeGraphBuilder.C` calls `emit_ppm_shared_indirect_sweep` directly.
  PpmGraphKernelTable ppm_kt{};

  // Cool HF indirect kernels (rank slots: 0->rank0, 1->rank3, 2->rank4, 3->rank5)
  KernelHandle cool_r1_hf[4]{};
  KernelHandle cool_r2_hf[4]{};
  bool loaded = false;

  std::array<KernelBinding, 7> sched_bindings() noexcept {
    return {{
        {"enzo_hf_leaf_init_cfl", &init_cfl, false, false},
        {"enzo_hf_leaf_clock_and_patch", &clock_and_patch, false, false},
        {"enzo_hf_leaf_star_gate", &star_gate, false, false},
        {"enzo_hf_leaf_advance_clock", &advance_clock, false, false},
        {"enzo_hf_wcycle_dispatch", &wcycle_dispatch, false, false},
        {"enzo_hf_wcycle_after_tail", &wcycle_after_tail, false, false},
        {"enzo_hf_wcycle_after_ufg", &wcycle_after_ufg, false, false},
    }};
  }

  std::array<KernelBinding, 28> sbc_bindings() noexcept {
    return {{
        {"enzo_cfl_mesh_hf", &cfl_mesh_hf, false, false},
        {"enzo_cfl_part_hf", &cfl_part_hf, false, false},
        {"enzo_pdf_zero_gmfp_hf", &pdf_zero_gmfp_hf, false, false},
        {"enzo_pdf_dep_part_hf", &pdf_dep_part_hf, false, false},
        {"enzo_pdf_pgm1_hf", &pdf_pgm1_hf, false, false},
        {"enzo_pdf_bary_dep_hf", &pdf_bary_dep_hf, false, false},
        {"enzo_pdf_ovl_add_hf", &pdf_ovl_add_hf, false, false},
        {"enzo_pdf_comov_sub_hf", &pdf_comov_sub_hf, false, false},
        {"enzo_pdf_pot_prolong_hf", &pdf_pot_prolong_hf, false, false},
        {"enzo_pdf_comf_copy_hf", &pdf_comf_copy_hf, false, false},
        {"enzo_grav_pot_grad_hf", &grav_pot_grad_hf, false, false},
        {"enzo_part_acc_gather_hf", &part_acc_gather_hf, false, false},
        {"enzo_grav_rad_pres_hf", &grav_rad_pres_hf, false, false},
        {"enzo_sbc_prolong_hf", &sbc_prolong_hf, false, false},
        {"enzo_sbc_restore_de_hf", &sbc_restore_de_hf, false, false},
        {"enzo_sbc_sib_hf", &sbc_sib_hf, false, false},
        {"enzo_zero_slabs_hf", &zero_slabs_hf, false, false},
        {"enzo_part_adv_hf", &part_adv_hf, false, false},
        {"enzo_star_filter_hf", &star_filter_hf, false, false},
        {"enzo_comoving_h2_hf", &comoving_h2_hf, false, false},
        {"enzo_comoving_h2_hf_step", &comoving_h2_hf_step, false, false},
        {"enzo_flux_add_hf", &flux_add_hf, false, false},
        {"enzo_zero_bf_hf", &zero_bf_hf, false, false},
        {"enzo_ufg_bf_pass_hf", &ufg_bf_pass_hf, false, false},
        {"enzo_ufg_cell_wave_hf", &ufg_cell_wave_hf, false, false},
        {"enzo_ufg_proj_restrict_hf", &ufg_proj_restrict_hf, false, false},
        {"enzo_ufg_proj_post_hf", &ufg_proj_post_hf, false, false},
        {"enzo_flux_add", &flux_add, false, false},
    }};
  }

  std::array<KernelBinding, 8> mg_bindings() noexcept {
    return {{
        {"enzo_mg_zero_flags_ind", &mg_zero_flags_ind, false, false},
        {"enzo_mg_light_patches_ind_1024_nowf", &mg_light_1024_nowf, false, false},
        {"enzo_mg_light_patches_ind", &mg_light_ind, false, false},
        {"enzo_mg_pot_shell_copy_ind", &mg_pot_shell_ind, false, false},
        {"enzo_mg_step_iter_ind", &mg_step_iter_ind, false, false},
        {"enzo_mg_persistent_schwarz_1024_ind", &mg_persist_1024_ind, false, false},
        {"enzo_mg_persistent_schwarz_1024_nowf_ind", &mg_persist_1024_nowf_ind, false, false},
        {"enzo_mg_persistent_schwarz_1024_static_nowf_ind", &mg_persist_1024_static_nowf_ind, true,
         false},
    }};
  }

  std::array<KernelBinding, 12> ppm_bindings() noexcept {
    return {{
        {"enzo_ppm_copy_old_ind", &ppm_kt.copy_old_ind, false, false},
        {"enzo_ppm_init_pressure_ind", &ppm_kt.init_pressure_ind, false, false},
        {"enzo_ppm_stage2_unif_clean_ind", &ppm_kt.stage2_unif_clean_ind, false, false},
        {"enzo_ppm_stage3_hllc_ind", &ppm_kt.stage3_hllc_ind, false, false},
        {"enzo_ppm_stage3_twoshock_ind", &ppm_kt.stage3_twoshock_ind, false, false},
        {"enzo_ppm_stage4_unif_upwind_ind", &ppm_kt.stage4_unif_upwind_ind, false, false},
        {"enzo_ppm_stage3b_fallback_pred_ind", &ppm_kt.stage3b_fb_pred_ind, false, false},
        {"enzo_ppm_stage4_unif_fb_pred_ind", &ppm_kt.stage4_unif_fb_pred_ind, false, false},
        {"enzo_ppm_clear_fb_flag_ind", &ppm_kt.clear_fb_flag_ind, false, false},
        {"enzo_ppm_stage5_ind", &ppm_kt.stage5_ind, false, false},
        {"enzo_ppm_stage6_ind", &ppm_kt.stage6_ind, false, false},
        {"enzo_ppm_stage7_subface_ind", &ppm_kt.stage7_subface_ind, false, false},
    }};
  }

  std::array<KernelBinding, 8> cool_bindings() noexcept {
    return {{
        {"enzo_rc_r1_hf_rank0", &cool_r1_hf[0], false, false},
        {"enzo_rc_r2_hf_rank0", &cool_r2_hf[0], false, false},
        {"enzo_rc_r1_hf_rank3", &cool_r1_hf[1], false, false},
        {"enzo_rc_r2_hf_rank3", &cool_r2_hf[1], false, false},
        {"enzo_rc_r1_hf_rank4", &cool_r1_hf[2], false, false},
        {"enzo_rc_r2_hf_rank4", &cool_r2_hf[2], false, false},
        {"enzo_rc_r1_hf_rank5", &cool_r1_hf[3], false, false},
        {"enzo_rc_r2_hf_rank5", &cool_r2_hf[3], false, false},
    }};
  }

  void release() noexcept {
    if (be == nullptr) {
      return;
    }
    const auto sb = sched_bindings();
    const auto cb = cool_bindings();
    const auto pb = ppm_bindings();
    const auto mb = mg_bindings();
    const auto kb = sbc_bindings();
    sched_loader.unload(be, sb.data(), sb.size());
    cool_loader.unload(be, cb.data(), cb.size());
    ppm_loader.unload(be, pb.data(), pb.size());
    mg_loader.unload(be, mb.data(), mb.size());
    sbc_loader.unload(be, kb.data(), kb.size());
    ppm_kt.loaded = false;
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
    const auto kb = sbc_bindings();
    const auto mb = mg_bindings();
    const auto pb = ppm_bindings();
    const auto cb = cool_bindings();
    const auto sb = sched_bindings();
    const bool ok =
        sbc_loader.load(be, blobs::enzo_sbc_blob, blobs::enzo_sbc_blob_size, kb.data(),
                        kb.size()) &&
        mg_loader.load(be, blobs::enzo_mg_blob, blobs::enzo_mg_blob_size, mb.data(), mb.size()) &&
        ppm_loader.load(be, blobs::enzo_ppm_blob, blobs::enzo_ppm_blob_size, pb.data(),
                        pb.size()) &&
        cool_loader.load(be, blobs::enzo_cool_blob, blobs::enzo_cool_blob_size, cb.data(),
                         cb.size()) &&
        sched_loader.load(be, blobs::enzo_sched_blob, blobs::enzo_sched_blob_size, sb.data(),
                          sb.size());
    if (!ok) {
      release();
      return false;
    }
    ppm_kt.loaded = true;
    loaded = true;
    return true;
  }
};

// Cohesive per-level bundle of read-only snapshots from Enzo's persistent VRAM caches.
struct HfSnapshotBundle {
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
  bool has_ufg = false;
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
           self_grav == o.self_grav && use_cool == o.use_cool && use_star_filt == o.use_star_filt &&
           use_comov == o.use_comov && ppm_colors == o.ppm_colors && ppm_de == o.ppm_de &&
           ppm_fb == o.ppm_fb;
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

struct FullPhysicsLevelEpoch {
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
  std::uint64_t vram_evict_gen = 0;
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

  ~FullPhysicsLevelEpoch() { release(); }
};
#endif  // ENZO_GPU_GRAPHS

std::mutex &hf_mutex() noexcept;
GraphCacheLifecycle &hf_lifecycle() noexcept;
std::atomic<bool> &hf_state_alive() noexcept;
std::atomic<std::uint64_t> &hf_eligible_mask() noexcept;

struct HostFreeRuntimeState {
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
  FullPhysicsLevelEpoch level_epochs[kMaxGraphHierarchyDepth];
  FullPhysicsLevelEpoch wcycle_epochs[kMaxGraphHierarchyDepth];
  std::vector<std::unique_ptr<SharedHfGraph>> shared_graphs;
  std::vector<std::unique_ptr<SharedHfWCycleGraph>> shared_wcycle_graphs;
#endif

  HostFreeRuntimeState() noexcept { hf_state_alive().store(true, std::memory_order_release); }

  void invalidate_levels([[maybe_unused]] int min_level) noexcept {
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
    hf_state_alive().store(false, std::memory_order_release);
    release_epoch();
#if defined(ENZO_GPU_GRAPHS)
    leaf_kt.release();
#endif
    engine.shutdown();
    engine_init = false;
  }
};

HostFreeRuntimeState &hf_state() noexcept;
void ensure_hf_lifecycle_registered() noexcept;

#if defined(ENZO_GPU_GRAPHS)
bool collect_hf_level_snapshots(int level, int ng, HierarchyEntry *Grids[], grid *fg,
                                grid *fg_hydro, bool is_leaf, bool need_ufg, grid *first_child,
                                HfSnapshotBundle &out, int *fail_rej_slot = nullptr,
                                std::uint32_t *pdf_rej_mask = nullptr,
                                SiblingGridList SiblingList[] = nullptr,
                                TopGridData *MetaData = nullptr);

bool leaf_epoch_pointers_match(const FullPhysicsLevelEpoch &ep, bool is_leaf, bool wcycle_mode,
                               HierarchyEntry *Grids[], const std::vector<int> &hydro_order, int ng,
                               int level, const HfSnapshotBundle &snaps,
                               const std::vector<Real *> &flat_sf_slabs,
                               bool *only_subflux_changed_out = nullptr,
                               int *fail_rsn_out = nullptr) noexcept;

bool build_full_physics_leaf_epoch(GpuGraphBackend *be, FullPhysicsLevelEpoch &ep, bool is_leaf,
                                   bool wcycle_mode, TopGridData *MetaData, HierarchyEntry *Grids[],
                                   const std::vector<int> &hydro_order, int ng, int level,
                                   const HfSnapshotBundle &snaps,
                                   const std::vector<Real *> &flat_sf_slabs,
                                   const std::vector<int> &flat_sf_grid_idx,
                                   const std::vector<int> &flat_sf_nfields);

SharedHfGraph *ensure_shared_hf_graph(GpuGraphBackend *be, const HfLeafKernelTable &kt,
                                      std::vector<std::unique_ptr<SharedHfGraph>> &cache,
                                      const SharedHfGraphKey &key, std::uint64_t &epochs_built_out);

SharedHfWCycleGraph *ensure_shared_hf_wcycle_graph(
    GpuGraphBackend *be, const HfLeafKernelTable &kt,
    std::vector<std::unique_ptr<SharedHfWCycleGraph>> &cache, const SharedHfGraphKey &key,
    std::uint64_t &epochs_built_out);
#endif  // ENZO_GPU_GRAPHS

}  // namespace hf_internal

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_HOST_FREE_INTERNAL_H_
