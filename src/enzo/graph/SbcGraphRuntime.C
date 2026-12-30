/***********************************************************************
/
/  SHARED RUNTIME DISPATCHER FOR `enzo_sbc_blob` DIRECT & GRAPH KERNELS
/
************************************************************************/

#include "graph/SbcGraphRuntime.h"

#include <atomic>
#include <cstdio>
#include <cstring>

#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"

#if defined(ENZO_GPU_GRAPHS)
namespace enzo::graph::blobs {
extern const unsigned char enzo_sbc_blob[];
extern const std::size_t enzo_sbc_blob_size;
}  // namespace enzo::graph::blobs
#endif

namespace enzo::sbc::runtime {

namespace {

#if defined(ENZO_GPU_GRAPHS)

struct SbcRuntimeStats {
  std::uint64_t sbc_graph_hits = 0;
  std::uint64_t sbc_graph_builds = 0;
  std::uint64_t sbc_direct = 0;
  std::uint64_t sib_direct = 0;
  std::uint64_t grav_pot_direct = 0;
  std::uint64_t grav_rp_direct = 0;
  std::uint64_t zero_slabs_direct = 0;
  std::uint64_t pdf_direct = 0;
  std::uint64_t ufg_proj_direct = 0;
  std::uint64_t ufg_flux_direct = 0;
  std::uint64_t flux_add_direct = 0;
  std::uint64_t d2d_copy_direct = 0;
  std::uint64_t pot_copy_direct = 0;
  std::uint64_t comoving_direct = 0;
  std::uint64_t cfl_mesh_direct = 0;
  std::uint64_t cfl_part_direct = 0;
  std::uint64_t part_adv_direct = 0;
  std::uint64_t part_acc_direct = 0;
  std::uint64_t part_zero_direct = 0;
  std::uint64_t part_dep_direct = 0;
  std::uint64_t star_flt_direct = 0;
  std::uint64_t star_gth_direct = 0;
  std::uint64_t rh_copy_direct = 0;
  std::uint64_t rh_dilate_direct = 0;
  std::uint64_t rh_ifv_direct = 0;
  std::uint64_t rebin_perm_direct = 0;
  std::uint64_t dse_src_direct = 0;
  std::uint64_t rh_pmff_direct = 0;
  std::uint64_t rh_flag_direct = 0;
  std::uint64_t rh_sub_direct = 0;
  std::uint64_t rh_sig_direct = 0;
  std::uint64_t rebin_cls_direct = 0;
  std::uint64_t rebin_hist_direct = 0;
  std::uint64_t rebin_sort_direct = 0;
};

static SbcRuntimeStats g_stats{};
static std::atomic<bool> g_mod_alive{false};
static void (*g_slot_invalidator)() noexcept = nullptr;

struct SbcRuntimeModule {
  enzo::graph::GpuGraphBackend *backend = nullptr;
  enzo::graph::ModuleHandle mod{};
  enzo::graph::KernelHandle k_prolong_new{};
  enzo::graph::KernelHandle k_prolong_old{};
  enzo::graph::KernelHandle k_prolong_interp_scalar{};
  enzo::graph::KernelHandle k_restore_de{};
  enzo::graph::KernelHandle k_sib_d2d{};
  enzo::graph::KernelHandle k_sib_pack{};
  enzo::graph::KernelHandle k_sib_unpack{};
  enzo::graph::KernelHandle k_ufg_pack_flux{};
  enzo::graph::KernelHandle k_dse_radial_shell{};
  enzo::graph::KernelHandle k_pdf_pack_subboxes{};
  enzo::graph::KernelHandle k_pdf_add_subboxes_copy{};
  enzo::graph::KernelHandle k_pdf_add_subboxes_atomic{};
  enzo::graph::KernelHandle k_part_sparse_scatter{};
  enzo::graph::KernelHandle k_part_apply_mirror_patches{};
  enzo::graph::KernelHandle k_rt_find_max_rad_level{};
  enzo::graph::KernelHandle k_ufg_proj_unpack{};
  enzo::graph::KernelHandle k_grav_pot_grad{};
  enzo::graph::KernelHandle k_grav_rad_pres{};
  enzo::graph::KernelHandle k_zero_slabs_batch{};
  enzo::graph::KernelHandle k_pdf_pgm1{};
  enzo::graph::KernelHandle k_pdf_pot_prolong{};
  enzo::graph::KernelHandle k_pdf_overlap_copy{};
  enzo::graph::KernelHandle k_pdf_overlap_add{};
  enzo::graph::KernelHandle k_pdf_baryon_dep{};
  enzo::graph::KernelHandle k_pdf_comov_sub{};
  enzo::graph::KernelHandle k_ufg_proj_restrict{};
  enzo::graph::KernelHandle k_ufg_proj_post{};
  enzo::graph::KernelHandle k_ufg_bf_pass{};
  enzo::graph::KernelHandle k_ufg_cell_wave{};
  enzo::graph::KernelHandle k_flux_add{};
  enzo::graph::KernelHandle k_d2d_copy_batch{};
  enzo::graph::KernelHandle k_pot_copy_shell{};
  enzo::graph::KernelHandle k_pot_pack_faces{};
  enzo::graph::KernelHandle k_sbc_pack_parent_boxes{};
  enzo::graph::KernelHandle k_comoving_fast{};
  enzo::graph::KernelHandle k_comoving_full{};
  enzo::graph::KernelHandle k_comoving_ideal_de{};
  enzo::graph::KernelHandle k_comoving_ideal_de_h2{};
  enzo::graph::KernelHandle k_cfl_mesh_min{};
  enzo::graph::KernelHandle k_cfl_part_uniform_min{};
  enzo::graph::KernelHandle k_part_adv_uniform{};
  enzo::graph::KernelHandle k_part_adv_hetero{};
  enzo::graph::KernelHandle k_part_acc_gather{};
  enzo::graph::KernelHandle k_part_zero_gmfp{};
  enzo::graph::KernelHandle k_part_dep_rank{};
  enzo::graph::KernelHandle k_star_filter_batch{};
  enzo::graph::KernelHandle k_star_gather_states{};
  enzo::graph::KernelHandle k_rh_copy_zones{};
  enzo::graph::KernelHandle k_rh_pack_xrank{};
  enzo::graph::KernelHandle k_rh_unpack_xrank{};
  enzo::graph::KernelHandle k_rh_dilate_x{};
  enzo::graph::KernelHandle k_rh_dilate_y{};
  enzo::graph::KernelHandle k_rh_dilate_z{};
  enzo::graph::KernelHandle k_ifv_prolong_k1{};
  enzo::graph::KernelHandle k_ifv_prolong_k2{};
  enzo::graph::KernelHandle k_rebin_gather_local{};
  enzo::graph::KernelHandle k_rebin_writeback{};
  enzo::graph::KernelHandle k_dse_source_subbricks{};
  enzo::graph::KernelHandle k_pmff_dep_rank{};
  enzo::graph::KernelHandle k_pmff_thresh_bits{};
  enzo::graph::KernelHandle k_rh_flag_k1{};
  enzo::graph::KernelHandle k_rh_flag_k2{};
  enzo::graph::KernelHandle k_rh_subtree_complete{};
  enzo::graph::KernelHandle k_rh_proto_box_sig{};
  enzo::graph::KernelHandle k_rebin_classify_warp{};
  enzo::graph::KernelHandle k_rebin_inplace_collapse{};
  enzo::graph::KernelHandle k_rebin_hist_fused_1blk{};
  enzo::graph::KernelHandle k_rebin_hist_warp{};
  enzo::graph::KernelHandle k_rebin_col_scan{};
  enzo::graph::KernelHandle k_rebin_stage_a_identity{};
  enzo::graph::KernelHandle k_rebin_stage_a_scatter{};
  enzo::graph::KernelHandle k_rebin_med_radix_sort{};
  enzo::graph::KernelHandle k_rebin_big_pack{};
  enzo::graph::KernelHandle k_rebin_big_hist{};
  enzo::graph::KernelHandle k_rebin_big_scan{};
  enzo::graph::KernelHandle k_rebin_big_scatter{};
  enzo::graph::KernelHandle k_rebin_big_unpack{};
  enzo::device_pool::MappedDeviceErrorFlag ifv_err_flag{};
  void *d_reduce_buf = nullptr;
  std::size_t reduce_buf_bytes = 0;
  bool ready = false;
  bool attempted = false;

  SbcRuntimeModule() noexcept { g_mod_alive.store(true, std::memory_order_release); }
  ~SbcRuntimeModule() {
    g_mod_alive.store(false, std::memory_order_release);
    shutdown();
  }

  void shutdown() noexcept {
    if (backend != nullptr) {
      auto destroy_k = [&](enzo::graph::KernelHandle &k) noexcept {
        if (k) {
          backend->destroy_kernel(k);
          k = enzo::graph::KernelHandle{};
        }
      };
      destroy_k(k_prolong_new);
      destroy_k(k_prolong_old);
      destroy_k(k_prolong_interp_scalar);
      destroy_k(k_restore_de);
      destroy_k(k_sib_d2d);
      destroy_k(k_sib_pack);
      destroy_k(k_sib_unpack);
      destroy_k(k_ufg_pack_flux);
      destroy_k(k_dse_radial_shell);
      destroy_k(k_pdf_pack_subboxes);
      destroy_k(k_pdf_add_subboxes_copy);
      destroy_k(k_pdf_add_subboxes_atomic);
      destroy_k(k_part_sparse_scatter);
      destroy_k(k_part_apply_mirror_patches);
      destroy_k(k_rt_find_max_rad_level);
      destroy_k(k_ufg_proj_unpack);
      destroy_k(k_grav_pot_grad);
      destroy_k(k_grav_rad_pres);
      destroy_k(k_zero_slabs_batch);
      destroy_k(k_pdf_pgm1);
      destroy_k(k_pdf_pot_prolong);
      destroy_k(k_pdf_overlap_copy);
      destroy_k(k_pdf_overlap_add);
      destroy_k(k_pdf_baryon_dep);
      destroy_k(k_pdf_comov_sub);
      destroy_k(k_ufg_proj_restrict);
      destroy_k(k_ufg_proj_post);
      destroy_k(k_ufg_bf_pass);
      destroy_k(k_ufg_cell_wave);
      destroy_k(k_flux_add);
      destroy_k(k_d2d_copy_batch);
      destroy_k(k_pot_copy_shell);
      destroy_k(k_pot_pack_faces);
      destroy_k(k_sbc_pack_parent_boxes);
      destroy_k(k_comoving_fast);
      destroy_k(k_comoving_full);
      destroy_k(k_comoving_ideal_de);
      destroy_k(k_comoving_ideal_de_h2);
      destroy_k(k_cfl_mesh_min);
      destroy_k(k_cfl_part_uniform_min);
      destroy_k(k_part_adv_uniform);
      destroy_k(k_part_adv_hetero);
      destroy_k(k_part_acc_gather);
      destroy_k(k_part_zero_gmfp);
      destroy_k(k_part_dep_rank);
      destroy_k(k_star_filter_batch);
      destroy_k(k_star_gather_states);
      destroy_k(k_rh_copy_zones);
      destroy_k(k_rh_pack_xrank);
      destroy_k(k_rh_unpack_xrank);
      destroy_k(k_rh_dilate_x);
      destroy_k(k_rh_dilate_y);
      destroy_k(k_rh_dilate_z);
      destroy_k(k_ifv_prolong_k1);
      destroy_k(k_ifv_prolong_k2);
      destroy_k(k_rebin_gather_local);
      destroy_k(k_rebin_writeback);
      destroy_k(k_dse_source_subbricks);
      destroy_k(k_pmff_dep_rank);
      destroy_k(k_pmff_thresh_bits);
      destroy_k(k_rh_flag_k1);
      destroy_k(k_rh_flag_k2);
      destroy_k(k_rh_subtree_complete);
      destroy_k(k_rh_proto_box_sig);
      destroy_k(k_rebin_classify_warp);
      destroy_k(k_rebin_inplace_collapse);
      destroy_k(k_rebin_hist_fused_1blk);
      destroy_k(k_rebin_hist_warp);
      destroy_k(k_rebin_col_scan);
      destroy_k(k_rebin_stage_a_identity);
      destroy_k(k_rebin_stage_a_scatter);
      destroy_k(k_rebin_med_radix_sort);
      destroy_k(k_rebin_big_pack);
      destroy_k(k_rebin_big_hist);
      destroy_k(k_rebin_big_scan);
      destroy_k(k_rebin_big_scatter);
      destroy_k(k_rebin_big_unpack);
      ifv_err_flag.release();
      if (d_reduce_buf != nullptr) {
        enzo::device_pool::free_device_slab(d_reduce_buf, reduce_buf_bytes);
        d_reduce_buf = nullptr;
        reduce_buf_bytes = 0;
      }
      if (mod) {
        backend->unload_module(mod);
        mod = enzo::graph::ModuleHandle{};
      }
    }
    backend = nullptr;
    ready = false;
    attempted = false;
  }

  bool ensure_init();
};

static SbcRuntimeModule &runtime_mod() noexcept {
  static SbcRuntimeModule inst;
  return inst;
}

static void print_sbc_runtime_profile() noexcept {
  const std::uint64_t total = g_stats.sbc_graph_hits + g_stats.sbc_direct + g_stats.sib_direct +
                              g_stats.grav_pot_direct + g_stats.grav_rp_direct +
                              g_stats.zero_slabs_direct + g_stats.pdf_direct +
                              g_stats.ufg_proj_direct + g_stats.ufg_flux_direct +
                              g_stats.flux_add_direct + g_stats.d2d_copy_direct +
                              g_stats.pot_copy_direct + g_stats.comoving_direct +
                              g_stats.cfl_mesh_direct + g_stats.cfl_part_direct +
                              g_stats.part_adv_direct + g_stats.part_acc_direct +
                              g_stats.part_zero_direct + g_stats.part_dep_direct +
                              g_stats.star_flt_direct + g_stats.star_gth_direct +
                              g_stats.rh_copy_direct + g_stats.rh_dilate_direct +
                              g_stats.rh_ifv_direct + g_stats.rebin_perm_direct +
                              g_stats.dse_src_direct + g_stats.rh_pmff_direct +
                              g_stats.rh_flag_direct + g_stats.rh_sub_direct +
                              g_stats.rh_sig_direct + g_stats.rebin_cls_direct +
                              g_stats.rebin_hist_direct + g_stats.rebin_sort_direct;
  if (total == 0) {
    return;
  }
  auto *gbe = enzo::graph::active_backend();
  const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
  std::printf(
      "[OMP_GPU_GRAPH] Direct (%s): sbc_graph=%llu(b=%llu) sbc=%llu sib=%llu "
      "grav_pot=%llu grav_rp=%llu zero_batch=%llu pdf=%llu ufg_proj=%llu ufg_flux=%llu "
      "flux_add=%llu d2d_copy=%llu pot_copy=%llu comov=%llu cfl_mesh=%llu cfl_part=%llu "
      "p_adv=%llu p_acc=%llu p_zero=%llu p_dep=%llu s_flt=%llu s_gth=%llu rh_cp=%llu rh_dil=%llu "
      "rh_ifv=%llu rebin=%llu(cls=%llu,h=%llu,ab=%llu) dse=%llu pmff=%llu rflag=%llu rsub=%llu rsig=%llu\n",
      bname, static_cast<unsigned long long>(g_stats.sbc_graph_hits),
      static_cast<unsigned long long>(g_stats.sbc_graph_builds),
      static_cast<unsigned long long>(g_stats.sbc_direct),
      static_cast<unsigned long long>(g_stats.sib_direct),
      static_cast<unsigned long long>(g_stats.grav_pot_direct),
      static_cast<unsigned long long>(g_stats.grav_rp_direct),
      static_cast<unsigned long long>(g_stats.zero_slabs_direct),
      static_cast<unsigned long long>(g_stats.pdf_direct),
      static_cast<unsigned long long>(g_stats.ufg_proj_direct),
      static_cast<unsigned long long>(g_stats.ufg_flux_direct),
      static_cast<unsigned long long>(g_stats.flux_add_direct),
      static_cast<unsigned long long>(g_stats.d2d_copy_direct),
      static_cast<unsigned long long>(g_stats.pot_copy_direct),
      static_cast<unsigned long long>(g_stats.comoving_direct),
      static_cast<unsigned long long>(g_stats.cfl_mesh_direct),
      static_cast<unsigned long long>(g_stats.cfl_part_direct),
      static_cast<unsigned long long>(g_stats.part_adv_direct),
      static_cast<unsigned long long>(g_stats.part_acc_direct),
      static_cast<unsigned long long>(g_stats.part_zero_direct),
      static_cast<unsigned long long>(g_stats.part_dep_direct),
      static_cast<unsigned long long>(g_stats.star_flt_direct),
      static_cast<unsigned long long>(g_stats.star_gth_direct),
      static_cast<unsigned long long>(g_stats.rh_copy_direct),
      static_cast<unsigned long long>(g_stats.rh_dilate_direct),
      static_cast<unsigned long long>(g_stats.rh_ifv_direct),
      static_cast<unsigned long long>(g_stats.rebin_perm_direct),
      static_cast<unsigned long long>(g_stats.rebin_cls_direct),
      static_cast<unsigned long long>(g_stats.rebin_hist_direct),
      static_cast<unsigned long long>(g_stats.rebin_sort_direct),
      static_cast<unsigned long long>(g_stats.dse_src_direct),
      static_cast<unsigned long long>(g_stats.rh_pmff_direct),
      static_cast<unsigned long long>(g_stats.rh_flag_direct),
      static_cast<unsigned long long>(g_stats.rh_sub_direct),
      static_cast<unsigned long long>(g_stats.rh_sig_direct));
}

static void invalidate_all() noexcept {
  if (g_slot_invalidator != nullptr) {
    g_slot_invalidator();
  }
  if (g_mod_alive.load(std::memory_order_acquire)) {
    runtime_mod().shutdown();
  }
}

bool SbcRuntimeModule::ensure_init() {
  if (ready) {
    return true;
  }
  if (attempted) {
    return false;
  }
  attempted = true;
  auto *gbe = enzo::graph::active_backend();
  if (gbe == nullptr || !gbe->is_available() || enzo::graph::blobs::enzo_sbc_blob_size == 0) {
    return false;
  }
  backend = gbe;
  if (!backend->load_module(enzo::graph::blobs::enzo_sbc_blob,
                            enzo::graph::blobs::enzo_sbc_blob_size, mod)) {
    shutdown();
    attempted = true;
    return false;
  }
  bool ok = true;
  ok &= backend->get_kernel(mod, "enzo_sbc_prolong_r2_new", k_prolong_new);
  ok &= backend->get_kernel(mod, "enzo_sbc_prolong_r2_old", k_prolong_old);
  ok &= backend->get_kernel(mod, "enzo_sbc_prolong_r2_interp_scalar", k_prolong_interp_scalar);
  ok &= backend->get_kernel(mod, "enzo_sbc_restore_de", k_restore_de);
  ok &= backend->get_kernel(mod, "enzo_sbc_sib_d2d", k_sib_d2d);
  ok &= backend->get_kernel(mod, "enzo_sbc_sib_pack", k_sib_pack);
  ok &= backend->get_kernel(mod, "enzo_sbc_sib_unpack", k_sib_unpack);
  ok &= backend->get_kernel(mod, "enzo_ufg_pack_flux", k_ufg_pack_flux);
  ok &= backend->get_kernel(mod, "enzo_dse_radial_shell", k_dse_radial_shell);
  ok &= backend->get_kernel(mod, "enzo_pdf_pack_subboxes", k_pdf_pack_subboxes);
  ok &= backend->get_kernel(mod, "enzo_pdf_add_subboxes_copy", k_pdf_add_subboxes_copy);
  ok &= backend->get_kernel(mod, "enzo_pdf_add_subboxes_atomic", k_pdf_add_subboxes_atomic);
  ok &= backend->get_kernel(mod, "enzo_part_sparse_scatter", k_part_sparse_scatter);
  ok &= backend->get_kernel(mod, "enzo_part_apply_mirror_patches", k_part_apply_mirror_patches);
  ok &= backend->get_kernel(mod, "enzo_rt_find_max_rad_level", k_rt_find_max_rad_level);
  ok &= backend->get_kernel(mod, "enzo_ufg_proj_unpack", k_ufg_proj_unpack);
  ok &= backend->get_kernel(mod, "enzo_grav_pot_grad", k_grav_pot_grad);
  ok &= backend->get_kernel(mod, "enzo_grav_rad_pres", k_grav_rad_pres);
  ok &= backend->get_kernel(mod, "enzo_zero_slabs_batch", k_zero_slabs_batch);
  ok &= backend->get_kernel(mod, "enzo_pdf_pgm1", k_pdf_pgm1);
  ok &= backend->get_kernel(mod, "enzo_pdf_pot_prolong", k_pdf_pot_prolong);
  ok &= backend->get_kernel(mod, "enzo_pdf_overlap_copy", k_pdf_overlap_copy);
  ok &= backend->get_kernel(mod, "enzo_pdf_overlap_add", k_pdf_overlap_add);
  ok &= backend->get_kernel(mod, "enzo_pdf_baryon_dep", k_pdf_baryon_dep);
  ok &= backend->get_kernel(mod, "enzo_pdf_comov_sub", k_pdf_comov_sub);
  ok &= backend->get_kernel(mod, "enzo_ufg_proj_restrict", k_ufg_proj_restrict);
  ok &= backend->get_kernel(mod, "enzo_ufg_proj_post", k_ufg_proj_post);
  ok &= backend->get_kernel(mod, "enzo_ufg_bf_pass", k_ufg_bf_pass);
  ok &= backend->get_kernel(mod, "enzo_ufg_cell_wave", k_ufg_cell_wave);
  ok &= backend->get_kernel(mod, "enzo_flux_add", k_flux_add);
  ok &= backend->get_kernel(mod, "enzo_d2d_copy_batch", k_d2d_copy_batch);
  ok &= backend->get_kernel(mod, "enzo_pot_copy_shell", k_pot_copy_shell);
  ok &= backend->get_kernel(mod, "enzo_pot_pack_faces", k_pot_pack_faces);
  ok &= backend->get_kernel(mod, "enzo_sbc_pack_parent_boxes", k_sbc_pack_parent_boxes);
  ok &= backend->get_kernel(mod, "enzo_comoving_fast", k_comoving_fast);
  ok &= backend->get_kernel(mod, "enzo_comoving_full", k_comoving_full);
  (void)backend->get_kernel(mod, "enzo_comoving_ideal_de", k_comoving_ideal_de);
  (void)backend->get_kernel(mod, "enzo_comoving_ideal_de_h2", k_comoving_ideal_de_h2);
  ok &= backend->get_kernel(mod, "enzo_part_adv_uniform", k_part_adv_uniform);
  ok &= backend->get_kernel(mod, "enzo_part_adv_hetero", k_part_adv_hetero);
  ok &= backend->get_kernel(mod, "enzo_part_acc_gather", k_part_acc_gather);
  ok &= backend->get_kernel(mod, "enzo_part_zero_gmfp", k_part_zero_gmfp);
  ok &= backend->get_kernel(mod, "enzo_part_dep_rank", k_part_dep_rank);
  ok &= backend->get_kernel(mod, "enzo_star_filter_batch", k_star_filter_batch);
  ok &= backend->get_kernel(mod, "enzo_star_gather_states", k_star_gather_states);
  ok &= backend->get_kernel(mod, "enzo_rh_copy_zones", k_rh_copy_zones);
  ok &= backend->get_kernel(mod, "enzo_rh_pack_xrank", k_rh_pack_xrank);
  ok &= backend->get_kernel(mod, "enzo_rh_unpack_xrank", k_rh_unpack_xrank);
  ok &= backend->get_kernel(mod, "enzo_rh_dilate_x", k_rh_dilate_x);
  ok &= backend->get_kernel(mod, "enzo_rh_dilate_y", k_rh_dilate_y);
  ok &= backend->get_kernel(mod, "enzo_rh_dilate_z", k_rh_dilate_z);
  ok &= backend->get_kernel(mod, "enzo_ifv_prolong_k1", k_ifv_prolong_k1);
  ok &= backend->get_kernel(mod, "enzo_ifv_prolong_k2", k_ifv_prolong_k2);
  ok &= backend->get_kernel(mod, "enzo_rebin_gather_local", k_rebin_gather_local);
  ok &= backend->get_kernel(mod, "enzo_rebin_writeback", k_rebin_writeback);
  ok &= backend->get_kernel(mod, "enzo_dse_source_subbricks", k_dse_source_subbricks);
  ok &= backend->get_kernel(mod, "enzo_pmff_dep_rank", k_pmff_dep_rank);
  ok &= backend->get_kernel(mod, "enzo_pmff_thresh_bits", k_pmff_thresh_bits);
  ok &= backend->get_kernel(mod, "enzo_rh_flag_k1", k_rh_flag_k1);
  ok &= backend->get_kernel(mod, "enzo_rh_flag_k2", k_rh_flag_k2);
  // Optional CUDA-only atomic-min CFL reduction kernels (fallback cleanly if absent).
  (void)backend->get_kernel(mod, "enzo_cfl_mesh_min", k_cfl_mesh_min);
  (void)backend->get_kernel(mod, "enzo_cfl_part_uniform_min", k_cfl_part_uniform_min);
  (void)backend->get_kernel(mod, "enzo_rh_subtree_complete", k_rh_subtree_complete);
  (void)backend->get_kernel(mod, "enzo_rh_proto_box_sig", k_rh_proto_box_sig);
  (void)backend->get_kernel(mod, "enzo_rebin_classify_warp", k_rebin_classify_warp);
  (void)backend->get_kernel(mod, "enzo_rebin_inplace_collapse", k_rebin_inplace_collapse);
  (void)backend->get_kernel(mod, "enzo_rebin_hist_fused_1blk", k_rebin_hist_fused_1blk);
  (void)backend->get_kernel(mod, "enzo_rebin_hist_warp", k_rebin_hist_warp);
  (void)backend->get_kernel(mod, "enzo_rebin_col_scan", k_rebin_col_scan);
  (void)backend->get_kernel(mod, "enzo_rebin_stage_a_identity", k_rebin_stage_a_identity);
  (void)backend->get_kernel(mod, "enzo_rebin_stage_a_scatter", k_rebin_stage_a_scatter);
  (void)backend->get_kernel(mod, "enzo_rebin_med_radix_sort", k_rebin_med_radix_sort);
  (void)backend->get_kernel(mod, "enzo_rebin_big_pack", k_rebin_big_pack);
  (void)backend->get_kernel(mod, "enzo_rebin_big_hist", k_rebin_big_hist);
  (void)backend->get_kernel(mod, "enzo_rebin_big_scan", k_rebin_big_scan);
  (void)backend->get_kernel(mod, "enzo_rebin_big_scatter", k_rebin_big_scatter);
  (void)backend->get_kernel(mod, "enzo_rebin_big_unpack", k_rebin_big_unpack);
  if (!ok) {
    shutdown();
    attempted = true;
    return false;
  }
  [[maybe_unused]] static const bool s_reg = []() {
    enzo::graph::register_cache_invalidator(&invalidate_all);
    enzo_omp::register_profile_reporter(&print_sbc_runtime_profile);
    return true;
  }();
  ready = true;
  return true;
}

#endif  // ENZO_GPU_GRAPHS

}  // namespace

void register_slot_graph_invalidator(void (*fn)() noexcept) {
#if defined(ENZO_GPU_GRAPHS)
  g_slot_invalidator = fn;
#else
  (void)fn;
#endif
}

enzo::graph::GpuGraphBackend *backend_if_ready() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_mod_alive.load(std::memory_order_acquire)) {
    return nullptr;
  }
  auto &m = runtime_mod();
  return m.ready ? m.backend : nullptr;
#else
  return nullptr;
#endif
}

bool try_upload_staging_async(void *d_dst, const void *h_src, std::size_t bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  if (bytes == 0 || d_dst == nullptr || h_src == nullptr || d_dst == h_src) {
    return true;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  return m.backend->memcpy_h2d_async(d_dst, h_src, bytes);
#else
  (void)d_dst;
  (void)h_src;
  (void)bytes;
  return false;
#endif
}

bool try_download_staging_async(void *h_dst, const void *d_src, std::size_t bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  if (bytes == 0 || h_dst == nullptr || d_src == nullptr || h_dst == d_src) {
    return true;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  return m.backend->memcpy_d2h_async(h_dst, d_src, bytes);
#else
  (void)h_dst;
  (void)d_src;
  (void)bytes;
  return false;
#endif
}

bool sync_direct_stream() {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ready || m.backend == nullptr) {
    return false;
  }
  return m.backend->sync();
#else
  return false;
#endif
}

bool try_launch_sbc_prolong_r2_direct(const enzo::sbc::InterpSubDesc *d_subs,
                                      const enzo::sbc::InterpFieldMeta *d_metas,
                                      const std::int32_t *d_toffs, const std::int32_t *d_toffs_f,
                                      std::int32_t *d_err, std::int32_t nb, std::int32_t ntiles_f,
                                      std::int32_t ntiles_de, bool all_only_new, bool any_de,
                                      bool use_ov_coef, Real ov_c1, Real ov_c2, Real tiny_val,
                                      Real eps_denom) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nb <= 0 || ntiles_f <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const bool eff_only_new =
      all_only_new || (use_ov_coef && ov_c1 == enzo::Real(0.0) && ov_c2 == enzo::Real(1.0));
  const bool eff_only_old =
      !eff_only_new && use_ov_coef && ov_c2 == enzo::Real(0.0) && ov_c1 == enzo::Real(1.0);
  bool ok = false;
  if (eff_only_new || eff_only_old) {
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(d_subs),   enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_toffs_f), enzo::graph::KernelArg::from(d_err),
        enzo::graph::KernelArg::from(nb),       enzo::graph::KernelArg::from(ntiles_f),
        enzo::graph::KernelArg::from(tiny_val), enzo::graph::KernelArg::from(eps_denom),
    };
    ok = m.backend->launch_kernel(
        eff_only_new ? m.k_prolong_new : m.k_prolong_old,
        enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
        enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 8u);
  } else {
    const std::int32_t use_ov_i32 = use_ov_coef ? 1 : 0;
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(d_subs),     enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_toffs_f),  enzo::graph::KernelArg::from(d_err),
        enzo::graph::KernelArg::from(nb),         enzo::graph::KernelArg::from(ntiles_f),
        enzo::graph::KernelArg::from(use_ov_i32), enzo::graph::KernelArg::from(ov_c1),
        enzo::graph::KernelArg::from(ov_c2),      enzo::graph::KernelArg::from(tiny_val),
        enzo::graph::KernelArg::from(eps_denom),
    };
    ok = m.backend->launch_kernel(
        m.k_prolong_interp_scalar, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
        enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 11u);
  }
  if (!ok) {
    return false;
  }
  if (any_de && ntiles_de > 0) {
    const enzo::graph::KernelArg de_args[] = {
        enzo::graph::KernelArg::from(d_subs),
        enzo::graph::KernelArg::from(d_toffs),
        enzo::graph::KernelArg::from(nb),
        enzo::graph::KernelArg::from(ntiles_de),
    };
    if (!m.backend->launch_kernel(
            m.k_restore_de, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_de), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, de_args, 4u)) {
      m.backend->sync();
      return false;
    }
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.sbc_direct;
  return true;
#else
  (void)d_subs;
  (void)d_metas;
  (void)d_toffs;
  (void)d_toffs_f;
  (void)d_err;
  (void)nb;
  (void)ntiles_f;
  (void)ntiles_de;
  (void)all_only_new;
  (void)any_de;
  (void)use_ov_coef;
  (void)ov_c1;
  (void)ov_c2;
  (void)tiny_val;
  (void)eps_denom;
  return false;
#endif
}

bool try_build_sbc_new_graph(const enzo::sbc::InterpSubDesc *d_subs,
                             const enzo::sbc::InterpFieldMeta *d_metas, const std::int32_t *d_toffs,
                             const std::int32_t *d_toffs_f, std::int32_t *d_err, std::int32_t nb,
                             std::int32_t ntiles_f, std::int32_t ntiles_de, Real tiny_val,
                             Real eps_denom, enzo::graph::GraphExecHandle &out_exec) {
  out_exec = enzo::graph::GraphExecHandle{};
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nb <= 0 || ntiles_f <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  enzo::graph::GraphHandle g{};
  if (!m.backend->create_graph(g)) {
    return false;
  }
  enzo::graph::NodeHandle n_prolong{};
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_subs),   enzo::graph::KernelArg::from(d_metas),
      enzo::graph::KernelArg::from(d_toffs_f), enzo::graph::KernelArg::from(d_err),
      enzo::graph::KernelArg::from(nb),       enzo::graph::KernelArg::from(ntiles_f),
      enzo::graph::KernelArg::from(tiny_val), enzo::graph::KernelArg::from(eps_denom),
  };
  bool ok = m.backend->add_kernel_node(
      g, m.k_prolong_new, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
      enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 8u, nullptr, 0u, n_prolong);
  if (ok && ntiles_de > 0) {
    enzo::graph::NodeHandle n_de{};
    const enzo::graph::KernelArg de_args[] = {
        enzo::graph::KernelArg::from(d_subs),
        enzo::graph::KernelArg::from(d_toffs),
        enzo::graph::KernelArg::from(nb),
        enzo::graph::KernelArg::from(ntiles_de),
    };
    ok &= m.backend->add_kernel_node(
        g, m.k_restore_de, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_de), 1u, 1u},
        enzo::graph::Dim3{256u, 1u, 1u}, 0u, de_args, 4u, &n_prolong, 1u, n_de);
  }
  if (ok) {
    ok = m.backend->instantiate(g, out_exec);
  }
  m.backend->destroy_graph(g);
  if (!ok) {
    out_exec = enzo::graph::GraphExecHandle{};
    return false;
  }
  ++g_stats.sbc_graph_builds;
  return true;
#else
  (void)d_subs;
  (void)d_metas;
  (void)d_toffs;
  (void)d_toffs_f;
  (void)d_err;
  (void)nb;
  (void)ntiles_f;
  (void)ntiles_de;
  (void)tiny_val;
  (void)eps_denom;
  return false;
#endif
}

bool try_launch_sbc_graph(enzo::graph::GraphExecHandle exec) {
#if defined(ENZO_GPU_GRAPHS)
  if (!exec || !enzo::graph::graphs_enabled()) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ready || m.backend == nullptr) {
    return false;
  }
  if (!m.backend->launch(exec)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.sbc_graph_hits;
  return true;
#else
  (void)exec;
  return false;
#endif
}

bool try_launch_sib_d2d_direct(const enzo::amr::HaloCopyBlock *d_blocks,
                               const std::int32_t *d_toffs, std::size_t nblk,
                               std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nblk == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_blocks),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_sib_d2d, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.sib_direct;
  return true;
#else
  (void)d_blocks;
  (void)d_toffs;
  (void)nblk;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_sib_pack_direct(const enzo::amr::HaloCopyBlock *d_blocks,
                                const std::int32_t *d_toffs, Real *sbuf, std::size_t nblk,
                                std::int32_t total_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nblk == 0 || total_tiles <= 0 || sbuf == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_sib_pack) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_blocks),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(sbuf),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_sib_pack, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.sib_direct;
  return true;
#else
  (void)d_blocks;
  (void)d_toffs;
  (void)sbuf;
  (void)nblk;
  (void)total_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_sib_unpack_direct(const enzo::amr::HaloCopyBlock *d_blocks,
                                  const std::int32_t *d_toffs, const Real *sbuf, std::size_t nblk,
                                  std::int32_t total_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nblk == 0 || total_tiles <= 0 || sbuf == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_sib_unpack) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_blocks),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(sbuf),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_sib_unpack, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.sib_direct;
  return true;
#else
  (void)d_blocks;
  (void)d_toffs;
  (void)sbuf;
  (void)nblk;
  (void)total_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_ufg_pack_flux_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::ufg::UfgFluxPackTask *d_pt,
                                     const std::int32_t *d_po, std::size_t n_tasks,
                                     std::int32_t total_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_tasks == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_ufg_pack_flux) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(n_tasks);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_pt),
      enzo::graph::KernelArg::from(d_po),
      enzo::graph::KernelArg::from(nt_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_ufg_pack_flux, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    m.backend->sync();
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.ufg_flux_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_pt;
  (void)d_po;
  (void)n_tasks;
  (void)total_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_dse_radial_shell_direct(
    void *d_stage, const void *h_stage, std::size_t h2d_bytes,
    const enzo::particles::GpuRadialTaskPOD *d_tasks,
    const enzo::particles::RadialCoverBoxPOD *d_covers, const std::int32_t *d_toffs,
    enzo::particles::RadialShellHistogram *d_hists, void *h_hists_out, std::size_t dl_bytes,
    std::size_t n_tasks, std::int32_t total_tiles, int ndim, Coord dw0, Coord dw1, Coord dw2,
    int p0, int p1, int p2) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_tasks == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_dse_radial_shell) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(n_tasks);
  const std::int32_t ndim_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t p0_i32 = static_cast<std::int32_t>(p0);
  const std::int32_t p1_i32 = static_cast<std::int32_t>(p1);
  const std::int32_t p2_i32 = static_cast<std::int32_t>(p2);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_tasks), enzo::graph::KernelArg::from(d_covers),
      enzo::graph::KernelArg::from(d_toffs), enzo::graph::KernelArg::from(d_hists),
      enzo::graph::KernelArg::from(nt_i32),  enzo::graph::KernelArg::from(total_tiles),
      enzo::graph::KernelArg::from(ndim_i32), enzo::graph::KernelArg::from(dw0),
      enzo::graph::KernelArg::from(dw1),     enzo::graph::KernelArg::from(dw2),
      enzo::graph::KernelArg::from(p0_i32),  enzo::graph::KernelArg::from(p1_i32),
      enzo::graph::KernelArg::from(p2_i32),
  };
  if (!m.backend->launch_kernel(
          m.k_dse_radial_shell, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 13u)) {
    m.backend->sync();
    return false;
  }
  if (dl_bytes > 0u && h_hists_out != nullptr && d_hists != nullptr &&
      h_hists_out != static_cast<const void *>(d_hists)) {
    if (!m.backend->memcpy_d2h_async(h_hists_out, d_hists, dl_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.dse_src_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_tasks;
  (void)d_covers;
  (void)d_toffs;
  (void)d_hists;
  (void)h_hists_out;
  (void)dl_bytes;
  (void)n_tasks;
  (void)total_tiles;
  (void)ndim;
  (void)dw0;
  (void)dw1;
  (void)dw2;
  (void)p0;
  (void)p1;
  (void)p2;
  return false;
#endif
}

bool try_launch_pdf_pack_subboxes_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                         const enzo::grav_xrank::SubBoxPackDesc *d_p,
                                         const enzo::pdf::SubBoxBatchTilePOD *d_t, Real *d_out,
                                         std::size_t n_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_tiles == 0 || d_out == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_pdf_pack_subboxes) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(n_tiles);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_p),
      enzo::graph::KernelArg::from(d_t),
      enzo::graph::KernelArg::from(d_out),
      enzo::graph::KernelArg::from(nt_i32),
  };
  if (!m.backend->launch_kernel(
          m.k_pdf_pack_subboxes, enzo::graph::Dim3{static_cast<std::uint32_t>(n_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    m.backend->sync();
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_p;
  (void)d_t;
  (void)d_out;
  (void)n_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_pdf_add_subboxes_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                        const enzo::grav_xrank::SubBoxAddDesc *d_a,
                                        const enzo::pdf::SubBoxBatchTilePOD *d_t, const Real *d_in,
                                        std::size_t n_tiles, bool overwrite, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_tiles == 0 || d_in == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_pdf_add_subboxes_copy ||
      !m.k_pdf_add_subboxes_atomic) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(n_tiles);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_a),
      enzo::graph::KernelArg::from(d_t),
      enzo::graph::KernelArg::from(d_in),
      enzo::graph::KernelArg::from(nt_i32),
  };
  auto kern = overwrite ? m.k_pdf_add_subboxes_copy : m.k_pdf_add_subboxes_atomic;
  if (!m.backend->launch_kernel(kern,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(n_tiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    m.backend->sync();
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_a;
  (void)d_t;
  (void)d_in;
  (void)n_tiles;
  (void)overwrite;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_part_sparse_scatter_direct(void *d_stage, const void *h_stage,
                                           std::size_t h2d_bytes,
                                           const enzo::part_dev::SparseScatterEntryPOD *d_entries,
                                           int n_entries, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_entries <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_sparse_scatter) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t n_i32 = static_cast<std::int32_t>(n_entries);
  const std::uint32_t n_blocks = static_cast<std::uint32_t>((n_entries + 255) / 256);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_entries),
      enzo::graph::KernelArg::from(n_i32),
  };
  if (!m.backend->launch_kernel(m.k_part_sparse_scatter, enzo::graph::Dim3{n_blocks, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 2u)) {
    m.backend->sync();
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.part_dep_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_entries;
  (void)n_entries;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_part_apply_mirror_patches_direct(
    void *d_stage, const void *h_stage, std::size_t h2d_bytes,
    const enzo::part_dev::PendingMirrorPatchPOD *d_patches, int num_patches, int ndim, int nattr,
    Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_vx, Real *d_vy, Real *d_vz, Real *d_mass,
    int *d_type, Real *d_a0, Real *d_a1, Real *d_a2, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || num_patches <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_apply_mirror_patches) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t np_i32 = static_cast<std::int32_t>(num_patches);
  const std::int32_t ndim_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t nattr_i32 = static_cast<std::int32_t>(nattr);
  const std::uint32_t n_blocks = static_cast<std::uint32_t>((num_patches + 127) / 128);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_patches), enzo::graph::KernelArg::from(np_i32),
      enzo::graph::KernelArg::from(ndim_i32),  enzo::graph::KernelArg::from(nattr_i32),
      enzo::graph::KernelArg::from(d_px),      enzo::graph::KernelArg::from(d_py),
      enzo::graph::KernelArg::from(d_pz),      enzo::graph::KernelArg::from(d_vx),
      enzo::graph::KernelArg::from(d_vy),      enzo::graph::KernelArg::from(d_vz),
      enzo::graph::KernelArg::from(d_mass),    enzo::graph::KernelArg::from(d_type),
      enzo::graph::KernelArg::from(d_a0),      enzo::graph::KernelArg::from(d_a1),
      enzo::graph::KernelArg::from(d_a2),
  };
  if (!m.backend->launch_kernel(m.k_part_apply_mirror_patches, enzo::graph::Dim3{n_blocks, 1u, 1u},
                                enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 15u)) {
    m.backend->sync();
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.star_gth_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_patches;
  (void)num_patches;
  (void)ndim;
  (void)nattr;
  (void)d_px;
  (void)d_py;
  (void)d_pz;
  (void)d_vx;
  (void)d_vy;
  (void)d_vz;
  (void)d_mass;
  (void)d_type;
  (void)d_a0;
  (void)d_a1;
  (void)d_a2;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_rt_find_max_rad_level_direct(void *d_stage, const void *h_stage,
                                             std::size_t h2d_bytes,
                                             const enzo::pdf::RadCountDescPOD *d_descs,
                                             const std::int32_t *d_toffs, std::int32_t *d_hit,
                                             std::int32_t *h_hit_out, std::size_t n_descs,
                                             std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs == 0 || total_tiles <= 0 || h_hit_out == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rt_find_max_rad_level) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(d_hit),
      enzo::graph::KernelArg::from(nd_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_rt_find_max_rad_level, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    m.backend->sync();
    return false;
  }
  if (d_hit != nullptr && h_hit_out != d_hit) {
    if (!m.backend->memcpy_d2h_async(h_hit_out, d_hit, sizeof(std::int32_t))) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_descs;
  (void)d_toffs;
  (void)d_hit;
  (void)h_hit_out;
  (void)n_descs;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_ufg_proj_unpack_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                       const enzo::ufg::ProjUnpackDesc *d_u,
                                       const enzo::ufg::ProjFieldMeta *d_m,
                                       const std::int32_t *d_o, std::size_t n_unpacks,
                                       std::int32_t total_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_unpacks == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_ufg_proj_unpack) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nu_i32 = static_cast<std::int32_t>(n_unpacks);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_u),
      enzo::graph::KernelArg::from(d_m),
      enzo::graph::KernelArg::from(d_o),
      enzo::graph::KernelArg::from(nu_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_ufg_proj_unpack, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    m.backend->sync();
    return false;
  }
  if ((do_sync || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.ufg_proj_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_u;
  (void)d_m;
  (void)d_o;
  (void)n_unpacks;
  (void)total_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_grav_pot_grad_direct(const enzo::accel::GravPotAccelGridDesc *d_pg,
                                     const std::int32_t *d_pt, std::size_t n_pg,
                                     std::int32_t pt_tiles, Real a_scale, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!enzo::graph::graphs_enabled() || n_pg == 0 || pt_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_pg);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_pg),
      enzo::graph::KernelArg::from(d_pt),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(pt_tiles),
      enzo::graph::KernelArg::from(a_scale),
  };
  if (!m.backend->launch_kernel(
          m.k_grav_pot_grad, enzo::graph::Dim3{static_cast<std::uint32_t>(pt_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.grav_pot_direct;
  return true;
#else
  (void)d_pg;
  (void)d_pt;
  (void)n_pg;
  (void)pt_tiles;
  (void)a_scale;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_grav_rad_pres_direct(const enzo::accel::GravRadPresGridDesc *d_rg,
                                     const std::int32_t *d_rt, std::size_t n_rg,
                                     std::int32_t rt_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_rg == 0 || rt_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_rg);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_rg),
      enzo::graph::KernelArg::from(d_rt),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(rt_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_grav_rad_pres, enzo::graph::Dim3{static_cast<std::uint32_t>(rt_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.grav_rp_direct;
  return true;
#else
  (void)d_rg;
  (void)d_rt;
  (void)n_rg;
  (void)rt_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_zero_slabs_batch_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                        const enzo::pdf::ZeroSlabDesc *d_descs,
                                        const std::size_t *d_offs, std::size_t n_slabs,
                                        std::size_t total_items) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_slabs == 0 || total_items == 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  if (h2d_bytes > 0 && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::size_t blocks_64 = (total_items + 255u) / 256u;
  const std::uint32_t gx =
      (blocks_64 > 65535u) ? 65535u : static_cast<std::uint32_t>(blocks_64);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_offs),
      enzo::graph::KernelArg::from(n_slabs),
      enzo::graph::KernelArg::from(total_items),
  };
  if (!m.backend->launch_kernel(m.k_zero_slabs_batch, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.zero_slabs_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_descs;
  (void)d_offs;
  (void)n_slabs;
  (void)total_items;
  return false;
#endif
}

bool try_launch_pdf_pgm1_direct(const enzo::pdf::Pgm1Desc *d_descs, const std::int32_t *d_toffs,
                                std::int32_t n_descs, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs <= 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(n_descs),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_pdf_pgm1, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_descs;
  (void)d_toffs;
  (void)n_descs;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_pdf_pot_prolong_direct(const enzo::pdf::PotProlongDesc *d_descs,
                                       const std::int32_t *d_toffs, std::int32_t n_descs,
                                       std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs <= 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(n_descs),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_pdf_pot_prolong, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_descs;
  (void)d_toffs;
  (void)n_descs;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_pdf_overlap_direct(const enzo::pdf::GravOverlapBoxDesc *d_ov,
                                   const std::int32_t *d_ot, std::int32_t n_descs,
                                   std::int32_t total_tiles, bool overwrite, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs <= 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_ov),
      enzo::graph::KernelArg::from(d_ot),
      enzo::graph::KernelArg::from(n_descs),
      enzo::graph::KernelArg::from(total_tiles),
  };
  const auto kern = overwrite ? m.k_pdf_overlap_copy : m.k_pdf_overlap_add;
  if (!m.backend->launch_kernel(kern,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_ov;
  (void)d_ot;
  (void)n_descs;
  (void)total_tiles;
  (void)overwrite;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_pdf_baryon_dep_direct(const enzo::pdf::BaryDepDesc *d_bd,
                                      const std::int32_t *d_toffs,
                                      const enzo::pdf::SubCoverBox *d_bx, std::int32_t n_descs,
                                      std::int32_t total_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs <= 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_bd),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(d_bx),
      enzo::graph::KernelArg::from(n_descs),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_pdf_baryon_dep, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_bd;
  (void)d_toffs;
  (void)d_bx;
  (void)n_descs;
  (void)total_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_pdf_comov_sub_direct(const enzo::pdf::ComovSubDesc *d_cm, const std::int32_t *d_ct,
                                     std::int32_t n_descs, std::int32_t total_tiles,
                                     Real avg_dens, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs <= 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_cm),
      enzo::graph::KernelArg::from(d_ct),
      enzo::graph::KernelArg::from(n_descs),
      enzo::graph::KernelArg::from(total_tiles),
      enzo::graph::KernelArg::from(avg_dens),
  };
  if (!m.backend->launch_kernel(
          m.k_pdf_comov_sub, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pdf_direct;
  return true;
#else
  (void)d_cm;
  (void)d_ct;
  (void)n_descs;
  (void)total_tiles;
  (void)avg_dens;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_ufg_proj_direct(const enzo::ufg::ProjPairDesc *d_pairs,
                                const enzo::ufg::ProjFieldMeta *d_metas,
                                const std::int32_t *d_nbf_offs, const std::int32_t *d_cell_offs,
                                std::size_t nb, std::int32_t total_nbf_tiles,
                                std::int32_t total_cell_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nb == 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nb);
  bool launched_any = false;
  if (total_nbf_tiles > 0) {
    const enzo::graph::KernelArg args1[] = {
        enzo::graph::KernelArg::from(d_pairs),
        enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_nbf_offs),
        enzo::graph::KernelArg::from(nb_i32),
        enzo::graph::KernelArg::from(total_nbf_tiles),
    };
    if (!m.backend->launch_kernel(
            m.k_ufg_proj_restrict,
            enzo::graph::Dim3{static_cast<std::uint32_t>(total_nbf_tiles), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, args1, 5u)) {
      return false;
    }
    launched_any = true;
  }
  if (total_cell_tiles > 0) {
    const enzo::graph::KernelArg args2[] = {
        enzo::graph::KernelArg::from(d_pairs),
        enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_cell_offs),
        enzo::graph::KernelArg::from(nb_i32),
        enzo::graph::KernelArg::from(total_cell_tiles),
    };
    if (!m.backend->launch_kernel(
            m.k_ufg_proj_post,
            enzo::graph::Dim3{static_cast<std::uint32_t>(total_cell_tiles), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, args2, 5u)) {
      if (launched_any) {
        m.backend->sync();
      }
      return false;
    }
    launched_any = true;
  }
  if (launched_any && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.ufg_proj_direct;
  return true;
#else
  (void)d_pairs;
  (void)d_metas;
  (void)d_nbf_offs;
  (void)d_cell_offs;
  (void)nb;
  (void)total_nbf_tiles;
  (void)total_cell_tiles;
  return false;
#endif
}

bool try_launch_ufg_flux_direct(const enzo::ufg::FluxCorrectMeta *d_meta,
                                const enzo::ufg::UfgBfTask *d_bft, const std::int32_t *d_bfo,
                                const enzo::ufg::UfgCellTask *d_ct, const std::int32_t *d_co,
                                std::size_t n_bf_tasks, std::int32_t total_bf_tiles,
                                std::size_t n_waves, const int *wave_t_beg, const int *wave_t_end,
                                const std::size_t *wave_off_beg, const std::int32_t *wave_tiles,
                                const enzo::ufg::UfgWaveScalarParams &sp) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  bool launched_any = false;
  if (total_bf_tiles > 0 && n_bf_tasks > 0) {
    const std::int32_t nbf_i32 = static_cast<std::int32_t>(n_bf_tasks);
    const enzo::graph::KernelArg bf_args[] = {
        enzo::graph::KernelArg::from(d_meta),
        enzo::graph::KernelArg::from(d_bft),
        enzo::graph::KernelArg::from(d_bfo),
        enzo::graph::KernelArg::from(nbf_i32),
        enzo::graph::KernelArg::from(total_bf_tiles),
    };
    if (!m.backend->launch_kernel(
            m.k_ufg_bf_pass,
            enzo::graph::Dim3{static_cast<std::uint32_t>(total_bf_tiles), 1u, 1u},
            enzo::graph::Dim3{64u, 1u, 1u}, 0u, bf_args, 5u)) {
      return false;
    }
    launched_any = true;
  }
  for (std::size_t w = 0; w < n_waves; ++w) {
    const std::int32_t ntiles = wave_tiles[w];
    if (ntiles <= 0) {
      continue;
    }
    const std::int32_t n_seg = static_cast<std::int32_t>(wave_t_end[w] - wave_t_beg[w]);
    const enzo::ufg::UfgCellTask *d_ct_b = d_ct + wave_t_beg[w];
    const std::int32_t *d_co_b = d_co + wave_off_beg[w];
    const enzo::graph::KernelArg w_args[] = {
        enzo::graph::KernelArg::from(d_meta),
        enzo::graph::KernelArg::from(d_ct_b),
        enzo::graph::KernelArg::from(d_co_b),
        enzo::graph::KernelArg::from(n_seg),
        enzo::graph::KernelArg::from(ntiles),
        enzo::graph::KernelArg::from(sp),
    };
    if (!m.backend->launch_kernel(
            m.k_ufg_cell_wave, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles), 1u, 1u},
            enzo::graph::Dim3{64u, 1u, 1u}, 0u, w_args, 6u)) {
      if (launched_any) {
        m.backend->sync();
      }
      return false;
    }
    launched_any = true;
  }
  if (launched_any && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.ufg_flux_direct;
  return true;
#else
  (void)d_meta;
  (void)d_bft;
  (void)d_bfo;
  (void)d_ct;
  (void)d_co;
  (void)n_bf_tasks;
  (void)total_bf_tiles;
  (void)n_waves;
  (void)wave_t_beg;
  (void)wave_t_end;
  (void)wave_off_beg;
  (void)wave_tiles;
  (void)sp;
  return false;
#endif
}

bool try_launch_flux_add_direct(void *d_buf, const void *h_buf, std::size_t h2d_bytes,
                                const enzo::pdf::FluxAddDesc *d_descs, const std::int32_t *d_toffs,
                                std::size_t ng, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || ng == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  if (h2d_bytes > 0 && d_buf != nullptr && h_buf != nullptr && d_buf != h_buf) {
    if (!m.backend->memcpy_h2d_async(d_buf, h_buf, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(ng_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_flux_add, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.flux_add_direct;
  return true;
#else
  (void)d_buf;
  (void)h_buf;
  (void)h2d_bytes;
  (void)d_descs;
  (void)d_toffs;
  (void)ng;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_d2d_copy_batch_direct(const enzo::pdf::D2DCopyDesc *d_descs,
                                      const std::int32_t *d_toffs, std::size_t n_descs,
                                      std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(nd_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_d2d_copy_batch, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.d2d_copy_direct;
  return true;
#else
  (void)d_descs;
  (void)d_toffs;
  (void)n_descs;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_pot_copy_shell_direct(const enzo::grav::PotDestDesc *d_dests,
                                      const enzo::grav::PotOverlapDesc *d_overlaps,
                                      const std::int32_t *d_toffs, std::size_t nd,
                                      std::int32_t total_tiles, bool override_do_avg,
                                      bool do_avg_override) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nd == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(nd);
  const std::int32_t ov_i32 = override_do_avg ? 1 : 0;
  const std::int32_t avg_i32 = do_avg_override ? 1 : 0;
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_dests),
      enzo::graph::KernelArg::from(d_overlaps),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(nd_i32),
      enzo::graph::KernelArg::from(total_tiles),
      enzo::graph::KernelArg::from(ov_i32),
      enzo::graph::KernelArg::from(avg_i32),
  };
  if (!m.backend->launch_kernel(
          m.k_pot_copy_shell, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 7u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.pot_copy_direct;
  return true;
#else
  (void)d_dests;
  (void)d_overlaps;
  (void)d_toffs;
  (void)nd;
  (void)total_tiles;
  (void)override_do_avg;
  (void)do_avg_override;
  return false;
#endif
}

bool try_launch_pot_pack_faces_direct(const enzo::grav::PotFacePackDesc *d_faces,
                                      const std::int32_t *d_toffs, enzo::Real *out_buf,
                                      std::size_t n_faces, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_faces == 0 || total_tiles <= 0 || out_buf == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nf_i32 = static_cast<std::int32_t>(n_faces);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_faces),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(out_buf),
      enzo::graph::KernelArg::from(nf_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_pot_pack_faces, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  return true;
#else
  (void)d_faces;
  (void)d_toffs;
  (void)out_buf;
  (void)n_faces;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_sbc_pack_parent_boxes_direct(void *d_stage, const void *h_stage,
                                             std::size_t h2d_bytes,
                                             const enzo::sbc::ParentPackDesc *d_descs,
                                             const std::int32_t *d_toffs, enzo::Real *d_send,
                                             std::size_t n_items, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_items == 0 || total_tiles <= 0 || d_send == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  if (h2d_bytes > 0 && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t ni32 = static_cast<std::int32_t>(n_items);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(d_send),
      enzo::graph::KernelArg::from(ni32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_sbc_pack_parent_boxes,
          enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_descs;
  (void)d_toffs;
  (void)d_send;
  (void)n_items;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_comoving_fast_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::pdf::ComovingFastGridDesc *d_descs,
                                     const std::int32_t *d_toffs, std::size_t ng,
                                     std::int32_t total_tiles, int idual_l, int icr_l) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || ng == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  if (h2d_bytes > 0 && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);
  const std::int32_t idual_i32 = static_cast<std::int32_t>(idual_l);
  const std::int32_t icr_i32 = static_cast<std::int32_t>(icr_l);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(ng_i32),
      enzo::graph::KernelArg::from(total_tiles),
      enzo::graph::KernelArg::from(idual_i32),
      enzo::graph::KernelArg::from(icr_i32),
  };
  if (!m.backend->launch_kernel(
          m.k_comoving_fast, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 6u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.comoving_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_descs;
  (void)d_toffs;
  (void)ng;
  (void)total_tiles;
  (void)idual_l;
  (void)icr_l;
  return false;
#endif
}

bool try_launch_comoving_full_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::pdf::ComovingGridDesc *d_descs,
                                     const std::int32_t *d_toffs, std::size_t ng,
                                     std::int32_t total_tiles, const enzo::eos::EOSParams &ep,
                                     Real gterm, bool need_p, int idual_l, int imethod_l,
                                     int icr_l, bool has_dense) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || ng == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  if (h2d_bytes > 0 && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!enzo::graph::upload_h2d_ring_async(m.backend, d_stage, h_stage, h2d_bytes) &&
        !m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);
  const bool fast_ideal_de =
      (!has_dense && need_p && idual_l == 1 && icr_l == 0 && ep.equation_of_state == 0 &&
       ep.eos_type == 0 && ep.use_mhd == 0 && ep.use_mhd_ct == 0 && ep.pressure_free == 0 &&
       ep.cr_model == 0 && ep.include_crs == 0 &&
       imethod_l != enzo::eos::kHydroMethodZeus &&
       ep.hydro_method != enzo::eos::kHydroMethodMhdRk);
  if (fast_ideal_de) {
    const enzo::graph::KernelHandle k_fast =
        (ep.multi_species > 1) ? m.k_comoving_ideal_de_h2 : m.k_comoving_ideal_de;
    if (k_fast) {
      const enzo::graph::KernelArg fast_args[] = {
          enzo::graph::KernelArg::from(d_descs),
          enzo::graph::KernelArg::from(d_toffs),
          enzo::graph::KernelArg::from(ng_i32),
          enzo::graph::KernelArg::from(total_tiles),
          enzo::graph::KernelArg::from(ep.gamma),
          enzo::graph::KernelArg::from(ep.tiny_val),
          enzo::graph::KernelArg::from(ep.min_support_coeff),
          enzo::graph::KernelArg::from(ep.temp_units),
          enzo::graph::KernelArg::from(gterm),
      };
      if (!m.backend->launch_kernel(
              k_fast, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
              enzo::graph::Dim3{256u, 1u, 1u}, 0u, fast_args, 9u)) {
        return false;
      }
      if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
        return false;
      }
      ++g_stats.comoving_direct;
      return true;
    }
  }
  const std::int32_t need_p_i32 = need_p ? 1 : 0;
  const std::int32_t idual_i32 = static_cast<std::int32_t>(idual_l);
  const std::int32_t imethod_i32 = static_cast<std::int32_t>(imethod_l);
  const std::int32_t icr_i32 = static_cast<std::int32_t>(icr_l);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(ng_i32),
      enzo::graph::KernelArg::from(total_tiles),
      enzo::graph::KernelArg::from(ep),
      enzo::graph::KernelArg::from(gterm),
      enzo::graph::KernelArg::from(need_p_i32),
      enzo::graph::KernelArg::from(idual_i32),
      enzo::graph::KernelArg::from(imethod_i32),
      enzo::graph::KernelArg::from(icr_i32),
  };
  if (!m.backend->launch_kernel(
          m.k_comoving_full, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 10u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.comoving_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)d_descs;
  (void)d_toffs;
  (void)ng;
  (void)total_tiles;
  (void)ep;
  (void)gterm;
  (void)need_p;
  (void)idual_l;
  (void)imethod_l;
  (void)icr_l;
  (void)has_dense;
  return false;
#endif
}

bool try_launch_cfl_mesh_min_direct(const enzo::cfl::CflGridDesc *d_descs,
                                    const std::int32_t *d_toffs, std::size_t n_descs,
                                    std::int32_t total_tiles,
                                    const enzo::cfl::CflScalarParams &sp, Real &out_dt,
                                    bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_descs == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_cfl_mesh_min) {
    return false;
  }
  if (m.d_reduce_buf == nullptr) {
    m.reduce_buf_bytes = 64u;
    m.d_reduce_buf = enzo::device_pool::alloc_device_slab(m.reduce_buf_bytes);
    if (m.d_reduce_buf == nullptr) {
      m.reduce_buf_bytes = 0u;
      return false;
    }
  }
  auto *d_out = static_cast<Real *>(m.d_reduce_buf);
  const Real init_val = sp.huge_v;
  if (enzo::target::unified_memory_compiled()) {
    *d_out = init_val;
  } else if (!m.backend->memcpy_h2d_async(d_out, &init_val, sizeof(Real))) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  const std::uint32_t gx =
      (total_tiles > 4096) ? 4096u : static_cast<std::uint32_t>(total_tiles);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(d_out),
      enzo::graph::KernelArg::from(nd_i32),
      enzo::graph::KernelArg::from(total_tiles),
      enzo::graph::KernelArg::from(sp),
  };
  if (!m.backend->launch_kernel(m.k_cfl_mesh_min, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 6u)) {
    return false;
  }
  if (!do_sync) {
    out_dt = init_val;
    ++g_stats.cfl_mesh_direct;
    return true;
  }
  Real h_out = init_val;
  if (!enzo::target::unified_memory_compiled()) {
    if (!m.backend->memcpy_d2h_async(&h_out, d_out, sizeof(Real))) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    h_out = *d_out;
  }
  out_dt = h_out;
  ++g_stats.cfl_mesh_direct;
  return true;
#else
  (void)d_descs;
  (void)d_toffs;
  (void)n_descs;
  (void)total_tiles;
  (void)sp;
  (void)out_dt;
  (void)do_sync;
  return false;
#endif
}

bool finish_cfl_mesh_min_direct(Real &out_dt) {
#if defined(ENZO_GPU_GRAPHS)
  auto &m = runtime_mod();
  if (m.backend == nullptr || m.d_reduce_buf == nullptr) {
    return false;
  }
  auto *d_out = static_cast<Real *>(m.d_reduce_buf);
  Real h_out = out_dt;
  if (!enzo::target::unified_memory_compiled()) {
    if (!m.backend->memcpy_d2h_async(&h_out, d_out, sizeof(Real))) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    h_out = *d_out;
  }
  out_dt = h_out;
  return true;
#else
  (void)out_dt;
  return false;
#endif
}

bool try_launch_cfl_part_uniform_min_direct(const Real *vx, const Real *vy, const Real *vz,
                                            const int *ptype, int lvl_begin, int n_lvl, int ndim,
                                            int deleted_type, Real dc0, Real dc1, Real dc2,
                                            Real tiny_v, Real huge_v, Real &out_dt,
                                            Real *out_merged_mesh_dt) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || vx == nullptr || ptype == nullptr || n_lvl <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_cfl_part_uniform_min) {
    return false;
  }
  if (m.d_reduce_buf == nullptr) {
    m.reduce_buf_bytes = 64u;
    m.d_reduce_buf = enzo::device_pool::alloc_device_slab(m.reduce_buf_bytes);
    if (m.d_reduce_buf == nullptr) {
      m.reduce_buf_bytes = 0u;
      return false;
    }
  }
  const bool merge_mesh = (out_merged_mesh_dt != nullptr);
  auto *d_base = static_cast<Real *>(m.d_reduce_buf);
  Real *d_out = merge_mesh ? (d_base + 1) : d_base;
  const Real init_val = huge_v;
  if (enzo::target::unified_memory_compiled()) {
    *d_out = init_val;
  } else if (!m.backend->memcpy_h2d_async(d_out, &init_val, sizeof(Real))) {
    return false;
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::uint32_t blocks = static_cast<std::uint32_t>((n_lvl + 255) / 256);
  const std::uint32_t gx = (blocks > 4096u) ? 4096u : ((blocks == 0u) ? 1u : blocks);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(vx),     enzo::graph::KernelArg::from(vy),
      enzo::graph::KernelArg::from(vz),     enzo::graph::KernelArg::from(ptype),
      enzo::graph::KernelArg::from(d_out),  enzo::graph::KernelArg::from(lb_i32),
      enzo::graph::KernelArg::from(nl_i32), enzo::graph::KernelArg::from(nd_i32),
      enzo::graph::KernelArg::from(del_i32), enzo::graph::KernelArg::from(dc0),
      enzo::graph::KernelArg::from(dc1),    enzo::graph::KernelArg::from(dc2),
      enzo::graph::KernelArg::from(tiny_v), enzo::graph::KernelArg::from(huge_v),
  };
  if (!m.backend->launch_kernel(m.k_cfl_part_uniform_min, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 14u)) {
    return false;
  }
  Real h_pair[2] = {init_val, init_val};
  if (!enzo::target::unified_memory_compiled()) {
    const std::size_t d2h_bytes = merge_mesh ? (2u * sizeof(Real)) : sizeof(Real);
    Real *h_dst = merge_mesh ? &h_pair[0] : &h_pair[1];
    if (!m.backend->memcpy_d2h_async(h_dst, merge_mesh ? d_base : d_out, d2h_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    if (merge_mesh) {
      h_pair[0] = d_base[0];
    }
    h_pair[1] = *d_out;
  }
  if (merge_mesh) {
    *out_merged_mesh_dt = h_pair[0];
  }
  out_dt = h_pair[1];
  ++g_stats.cfl_part_direct;
  return true;
#else
  (void)vx;
  (void)vy;
  (void)vz;
  (void)ptype;
  (void)lvl_begin;
  (void)n_lvl;
  (void)ndim;
  (void)deleted_type;
  (void)dc0;
  (void)dc1;
  (void)dc2;
  (void)tiny_v;
  (void)huge_v;
  (void)out_dt;
  (void)out_merged_mesh_dt;
  return false;
#endif
}

bool try_launch_part_adv_uniform_direct(Coord *px, Coord *py, Coord *pz, Real *vx, Real *vy,
                                        Real *vz, const Real *ax, const Real *ay, const Real *az,
                                        const int *ptype, int lvl_begin, int n_lvl, int ndim,
                                        int deleted_type, bool has_acc, bool comov, Real hdt,
                                        Real pcoef, Coord c1, Coord c2) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || px == nullptr || vx == nullptr || ptype == nullptr ||
      n_lvl <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_adv_uniform) {
    return false;
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::int32_t ha_i32 = has_acc ? 1 : 0;
  const std::int32_t cm_i32 = comov ? 1 : 0;
  const std::uint32_t gx = static_cast<std::uint32_t>((n_lvl + 255) / 256);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(px),      enzo::graph::KernelArg::from(py),
      enzo::graph::KernelArg::from(pz),      enzo::graph::KernelArg::from(vx),
      enzo::graph::KernelArg::from(vy),      enzo::graph::KernelArg::from(vz),
      enzo::graph::KernelArg::from(ax),      enzo::graph::KernelArg::from(ay),
      enzo::graph::KernelArg::from(az),      enzo::graph::KernelArg::from(ptype),
      enzo::graph::KernelArg::from(lb_i32),  enzo::graph::KernelArg::from(nl_i32),
      enzo::graph::KernelArg::from(nd_i32),  enzo::graph::KernelArg::from(del_i32),
      enzo::graph::KernelArg::from(ha_i32),  enzo::graph::KernelArg::from(cm_i32),
      enzo::graph::KernelArg::from(hdt),     enzo::graph::KernelArg::from(pcoef),
      enzo::graph::KernelArg::from(c1),      enzo::graph::KernelArg::from(c2),
  };
  if (!m.backend->launch_kernel(m.k_part_adv_uniform, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 20u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.part_adv_direct;
  return true;
#else
  (void)px;
  (void)py;
  (void)pz;
  (void)vx;
  (void)vy;
  (void)vz;
  (void)ax;
  (void)ay;
  (void)az;
  (void)ptype;
  (void)lvl_begin;
  (void)n_lvl;
  (void)ndim;
  (void)deleted_type;
  (void)has_acc;
  (void)comov;
  (void)hdt;
  (void)pcoef;
  (void)c1;
  (void)c2;
  return false;
#endif
}

bool try_launch_part_adv_hetero_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                       Coord *px, Coord *py, Coord *pz, Real *vx, Real *vy,
                                       Real *vz, const Real *ax, const Real *ay, const Real *az,
                                       const int *ptype, const int *pgidx,
                                       const enzo::part_dev::AdvGridParamPOD *d_gp, int lvl_begin,
                                       int n_lvl, int g_first, int num_lvl_grids, int ndim,
                                       int deleted_type) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || px == nullptr || vx == nullptr || ptype == nullptr ||
      pgidx == nullptr || d_gp == nullptr || n_lvl <= 0 || num_lvl_grids <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_adv_hetero) {
    return false;
  }
  if (h2d_bytes > 0 && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!m.backend->memcpy_h2d_async(d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(num_lvl_grids);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::uint32_t gx = static_cast<std::uint32_t>((n_lvl + 255) / 256);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(px),      enzo::graph::KernelArg::from(py),
      enzo::graph::KernelArg::from(pz),      enzo::graph::KernelArg::from(vx),
      enzo::graph::KernelArg::from(vy),      enzo::graph::KernelArg::from(vz),
      enzo::graph::KernelArg::from(ax),      enzo::graph::KernelArg::from(ay),
      enzo::graph::KernelArg::from(az),      enzo::graph::KernelArg::from(ptype),
      enzo::graph::KernelArg::from(pgidx),   enzo::graph::KernelArg::from(d_gp),
      enzo::graph::KernelArg::from(lb_i32),  enzo::graph::KernelArg::from(nl_i32),
      enzo::graph::KernelArg::from(gf_i32),  enzo::graph::KernelArg::from(ng_i32),
      enzo::graph::KernelArg::from(nd_i32),  enzo::graph::KernelArg::from(del_i32),
  };
  if (!m.backend->launch_kernel(m.k_part_adv_hetero, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 18u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.part_adv_direct;
  return true;
#else
  (void)d_stage;
  (void)h_stage;
  (void)h2d_bytes;
  (void)px;
  (void)py;
  (void)pz;
  (void)vx;
  (void)vy;
  (void)vz;
  (void)ax;
  (void)ay;
  (void)az;
  (void)ptype;
  (void)pgidx;
  (void)d_gp;
  (void)lvl_begin;
  (void)n_lvl;
  (void)g_first;
  (void)num_lvl_grids;
  (void)ndim;
  (void)deleted_type;
  return false;
#endif
}

bool try_launch_part_acc_gather_direct(const enzo::part_dev::AccGatherGridDescPOD *h_gd,
                                       int num_lvl_grids, const Coord *px, const Coord *py,
                                       const Coord *pz, const Real *vx, const Real *vy,
                                       const Real *vz, Real *pax, Real *pay, Real *paz,
                                       const int *ptype, const int *pgidx, int lvl_begin,
                                       int n_lvl, int g_first, int deleted_type, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || h_gd == nullptr || num_lvl_grids <= 0 || px == nullptr ||
      vx == nullptr || pax == nullptr || ptype == nullptr || pgidx == nullptr || n_lvl <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_acc_gather) {
    return false;
  }
  const std::size_t gd_bytes =
      static_cast<std::size_t>(num_lvl_grids) * sizeof(enzo::part_dev::AccGatherGridDescPOD);
  enzo::device_pool::ScopedStagingBuffer stg(gd_bytes);
  if (stg.host() == nullptr || stg.device() == nullptr) {
    return false;
  }
  std::memcpy(stg.host(), h_gd, gd_bytes);
  if (enzo::target::unified_memory_compiled()) {
    if (stg.device() != stg.host()) {
      std::memcpy(stg.device(), stg.host(), gd_bytes);
    }
  } else if (!m.backend->memcpy_h2d_async(stg.device(), stg.host(), gd_bytes)) {
    return false;
  }
  const auto *d_gd = reinterpret_cast<const enzo::part_dev::AccGatherGridDescPOD *>(stg.device());
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(num_lvl_grids);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::uint32_t gx = static_cast<std::uint32_t>((n_lvl + 255) / 256);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(px),      enzo::graph::KernelArg::from(py),
      enzo::graph::KernelArg::from(pz),      enzo::graph::KernelArg::from(vx),
      enzo::graph::KernelArg::from(vy),      enzo::graph::KernelArg::from(vz),
      enzo::graph::KernelArg::from(pax),     enzo::graph::KernelArg::from(pay),
      enzo::graph::KernelArg::from(paz),     enzo::graph::KernelArg::from(ptype),
      enzo::graph::KernelArg::from(pgidx),   enzo::graph::KernelArg::from(d_gd),
      enzo::graph::KernelArg::from(lb_i32),  enzo::graph::KernelArg::from(nl_i32),
      enzo::graph::KernelArg::from(gf_i32),  enzo::graph::KernelArg::from(ng_i32),
      enzo::graph::KernelArg::from(del_i32),
  };
  if (!m.backend->launch_kernel(m.k_part_acc_gather, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 17u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.part_acc_direct;
  return true;
#else
  (void)h_gd;
  (void)num_lvl_grids;
  (void)px;
  (void)py;
  (void)pz;
  (void)vx;
  (void)vy;
  (void)vz;
  (void)pax;
  (void)pay;
  (void)paz;
  (void)ptype;
  (void)pgidx;
  (void)lvl_begin;
  (void)n_lvl;
  (void)g_first;
  (void)deleted_type;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_part_zero_gmfp_direct(const enzo::part_dev::ZeroGmfpDescPOD *d_zd,
                                      const std::int32_t *d_toffs, std::int32_t n_descs,
                                      std::int32_t total_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_zd == nullptr || d_toffs == nullptr || n_descs <= 0 ||
      total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_zero_gmfp) {
    return false;
  }
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_zd),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(n_descs),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(m.k_part_zero_gmfp,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.part_zero_direct;
  return true;
#else
  (void)d_zd;
  (void)d_toffs;
  (void)n_descs;
  (void)total_tiles;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_part_dep_rank_direct(void *d_sd_dst, const void *h_sd_src, std::size_t h2d_bytes,
                                     const Coord *px, const Coord *py, const Coord *pz,
                                     const Real *vx, const Real *vy, const Real *vz, const Real *pm,
                                     const int *ptype, const int *pgidx,
                                     const enzo::part_dev::DepSourceGridDescPOD *d_sd, int p_begin,
                                     int n_dep_particles, int g_first, int num_src_grids,
                                     int deleted_type, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || px == nullptr || pm == nullptr || ptype == nullptr ||
      pgidx == nullptr || d_sd == nullptr || n_dep_particles <= 0 || num_src_grids <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_part_dep_rank) {
    return false;
  }
  if (h2d_bytes > 0 && d_sd_dst != nullptr && h_sd_src != nullptr && d_sd_dst != h_sd_src) {
    if (!m.backend->memcpy_h2d_async(d_sd_dst, h_sd_src, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t pb_i32 = static_cast<std::int32_t>(p_begin);
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_dep_particles);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ns_i32 = static_cast<std::int32_t>(num_src_grids);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::uint32_t gx = static_cast<std::uint32_t>((n_dep_particles + 255) / 256);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(px),     enzo::graph::KernelArg::from(py),
      enzo::graph::KernelArg::from(pz),     enzo::graph::KernelArg::from(vx),
      enzo::graph::KernelArg::from(vy),     enzo::graph::KernelArg::from(vz),
      enzo::graph::KernelArg::from(pm),     enzo::graph::KernelArg::from(ptype),
      enzo::graph::KernelArg::from(pgidx),  enzo::graph::KernelArg::from(d_sd),
      enzo::graph::KernelArg::from(pb_i32), enzo::graph::KernelArg::from(np_i32),
      enzo::graph::KernelArg::from(gf_i32), enzo::graph::KernelArg::from(ns_i32),
      enzo::graph::KernelArg::from(del_i32),
  };
  if (!m.backend->launch_kernel(m.k_part_dep_rank, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 15u)) {
    return false;
  }
  if (do_sync && !enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.part_dep_direct;
  return true;
#else
  (void)d_sd_dst;
  (void)h_sd_src;
  (void)h2d_bytes;
  (void)px;
  (void)py;
  (void)pz;
  (void)vx;
  (void)vy;
  (void)vz;
  (void)pm;
  (void)ptype;
  (void)pgidx;
  (void)d_sd;
  (void)p_begin;
  (void)n_dep_particles;
  (void)g_first;
  (void)num_src_grids;
  (void)deleted_type;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_star_filter_batch_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                         const enzo::part_dev::StarFilterTilePOD *d_tiles,
                                         std::size_t ntiles,
                                         const enzo::part_dev::StarCandidateBatchGridPOD *d_grids,
                                         const enzo::part_dev::SubgridBoxPOD *d_subs,
                                         std::uint8_t *d_flags, std::uint8_t *h_flags_out,
                                         std::size_t n_flags, bool zero_flags_async,
                                         Real rho_thresh_override, int check_div_override) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_tiles == nullptr || ntiles == 0 || d_grids == nullptr ||
      d_subs == nullptr || d_flags == nullptr || h_flags_out == nullptr || n_flags == 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_star_filter_batch) {
    return false;
  }
  if (h2d_bytes > 0 && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, h2d_bytes)) {
      return false;
    }
  }
  if (zero_flags_async) {
    if (!m.backend->memset_d8_async(d_flags, 0u, n_flags)) {
      m.backend->sync();
      return false;
    }
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(ntiles);
  const std::int32_t chk_i32 = static_cast<std::int32_t>(check_div_override);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_tiles),
      enzo::graph::KernelArg::from(nt_i32),
      enzo::graph::KernelArg::from(d_grids),
      enzo::graph::KernelArg::from(d_subs),
      enzo::graph::KernelArg::from(d_flags),
      enzo::graph::KernelArg::from(rho_thresh_override),
      enzo::graph::KernelArg::from(chk_i32),
  };
  if (!m.backend->launch_kernel(m.k_star_filter_batch,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 7u)) {
    return false;
  }
  if (h_flags_out != d_flags) {
    if (!m.backend->memcpy_d2h_async(h_flags_out, d_flags, n_flags)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.star_flt_direct;
  return true;
#else
  (void)d_pack;
  (void)h_pack;
  (void)h2d_bytes;
  (void)d_tiles;
  (void)ntiles;
  (void)d_grids;
  (void)d_subs;
  (void)d_flags;
  (void)h_flags_out;
  (void)n_flags;
  (void)zero_flags_async;
  (void)rho_thresh_override;
  (void)check_div_override;
  return false;
#endif
}

bool try_launch_star_gather_states_direct(void *d_slots_dst, const void *h_slots_src,
                                          std::size_t idx_bytes, int num_slots, int nattr,
                                          const Coord *px, const Coord *py, const Coord *pz,
                                          const Real *vx, const Real *vy, const Real *vz,
                                          const Real *d_mass, const Real *a0, const Real *a1,
                                          const Real *a2, enzo::part_dev::SpecialStarStatePOD *d_out,
                                          enzo::part_dev::SpecialStarStatePOD *h_out_stage,
                                          std::size_t out_bytes, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_slots_dst == nullptr || h_slots_src == nullptr ||
      d_out == nullptr || h_out_stage == nullptr || num_slots <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_star_gather_states) {
    return false;
  }
  if (idx_bytes > 0 && d_slots_dst != h_slots_src) {
    if (!m.backend->memcpy_h2d_async(d_slots_dst, h_slots_src, idx_bytes)) {
      return false;
    }
  }
  const auto *d_slots = static_cast<const int *>(d_slots_dst);
  const std::int32_t ns_i32 = static_cast<std::int32_t>(num_slots);
  const std::int32_t na_i32 = static_cast<std::int32_t>(nattr);
  const std::uint32_t gx = static_cast<std::uint32_t>((num_slots + 127) / 128);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_slots), enzo::graph::KernelArg::from(ns_i32),
      enzo::graph::KernelArg::from(na_i32),  enzo::graph::KernelArg::from(px),
      enzo::graph::KernelArg::from(py),      enzo::graph::KernelArg::from(pz),
      enzo::graph::KernelArg::from(vx),      enzo::graph::KernelArg::from(vy),
      enzo::graph::KernelArg::from(vz),      enzo::graph::KernelArg::from(d_mass),
      enzo::graph::KernelArg::from(a0),      enzo::graph::KernelArg::from(a1),
      enzo::graph::KernelArg::from(a2),      enzo::graph::KernelArg::from(d_out),
  };
  if (!m.backend->launch_kernel(m.k_star_gather_states, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 14u)) {
    return false;
  }
  if (out_bytes > 0 && static_cast<void *>(h_out_stage) != static_cast<void *>(d_out)) {
    if (!m.backend->memcpy_d2h_async(h_out_stage, d_out, out_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (do_sync) {
    if (!m.backend->sync()) {
      return false;
    }
  }
  ++g_stats.star_gth_direct;
  return true;
#else
  (void)d_slots_dst;
  (void)h_slots_src;
  (void)idx_bytes;
  (void)num_slots;
  (void)nattr;
  (void)do_sync;
  (void)px;
  (void)py;
  (void)pz;
  (void)vx;
  (void)vy;
  (void)vz;
  (void)d_mass;
  (void)a0;
  (void)a1;
  (void)a2;
  (void)d_out;
  (void)h_out_stage;
  (void)out_bytes;
  return false;
#endif
}

bool try_launch_rh_copy_zones_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                     const enzo::rh_dev::CopyZoneBoxDesc *d_boxes,
                                     const std::int32_t *d_toffs, std::size_t n_boxes,
                                     std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_boxes == nullptr || d_toffs == nullptr || n_boxes == 0 ||
      total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_copy_zones) {
    return false;
  }
  if (h2d_bytes > 0 && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_boxes);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_boxes),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(m.k_rh_copy_zones,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.rh_copy_direct;
  return true;
#else
  (void)d_pack;
  (void)h_pack;
  (void)h2d_bytes;
  (void)d_boxes;
  (void)d_toffs;
  (void)n_boxes;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_rh_pack_xrank_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                     const enzo::rh_dev::XrankPackDesc *d_p,
                                     const std::int32_t *d_toffs, Real *out_buf,
                                     std::size_t n_packs, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_p == nullptr || d_toffs == nullptr ||
      out_buf == nullptr || n_packs == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_pack_xrank) {
    return false;
  }
  if (h2d_bytes > 0 && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_packs);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_p),      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(out_buf),  enzo::graph::KernelArg::from(np_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(m.k_rh_pack_xrank,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  return true;
#else
  (void)d_pack;
  (void)h_pack;
  (void)h2d_bytes;
  (void)d_p;
  (void)d_toffs;
  (void)out_buf;
  (void)n_packs;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_rh_unpack_xrank_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                       const enzo::rh_dev::XrankUnpackDesc *d_u,
                                       const std::int32_t *d_toffs, const Real *in_buf,
                                       std::size_t n_unpacks, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_u == nullptr || d_toffs == nullptr ||
      in_buf == nullptr || n_unpacks == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_unpack_xrank) {
    return false;
  }
  if (h2d_bytes > 0 && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t nu_i32 = static_cast<std::int32_t>(n_unpacks);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_u),      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(in_buf),   enzo::graph::KernelArg::from(nu_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(m.k_rh_unpack_xrank,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  return true;
#else
  (void)d_pack;
  (void)h_pack;
  (void)h2d_bytes;
  (void)d_u;
  (void)d_toffs;
  (void)in_buf;
  (void)n_unpacks;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_rh_dilate_3d_direct(const enzo::rh_dev::FlagGridDesc *d_gp,
                                    const std::int32_t *d_tx_off, const std::int32_t *d_ty_off,
                                    const std::int32_t *d_tz_off, int nloc, int b,
                                    std::int32_t n_tx_tiles, std::int32_t n_ty_tiles,
                                    std::int32_t n_tz_tiles, const std::uint8_t *d_pad,
                                    std::uint8_t *d_tx, std::uint8_t *d_ty,
                                    std::uint8_t *d_dilated) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_gp == nullptr || d_tx_off == nullptr ||
      d_ty_off == nullptr || d_tz_off == nullptr || nloc <= 0 || n_tx_tiles <= 0 ||
      n_ty_tiles <= 0 || n_tz_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_dilate_x || !m.k_rh_dilate_y ||
      !m.k_rh_dilate_z) {
    return false;
  }
  const std::int32_t nl_i32 = static_cast<std::int32_t>(nloc);
  const std::int32_t b_i32 = static_cast<std::int32_t>(b);
  const enzo::graph::KernelArg args_x[] = {
      enzo::graph::KernelArg::from(d_gp),       enzo::graph::KernelArg::from(d_tx_off),
      enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_tx_tiles),
      enzo::graph::KernelArg::from(b_i32),      enzo::graph::KernelArg::from(d_pad),
      enzo::graph::KernelArg::from(d_tx),
  };
  if (!m.backend->launch_kernel(m.k_rh_dilate_x,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(n_tx_tiles), 1u, 1u},
                                enzo::graph::Dim3{64u, 1u, 1u}, 0u, args_x, 7u)) {
    return false;
  }
  const enzo::graph::KernelArg args_y[] = {
      enzo::graph::KernelArg::from(d_gp),       enzo::graph::KernelArg::from(d_ty_off),
      enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_ty_tiles),
      enzo::graph::KernelArg::from(b_i32),      enzo::graph::KernelArg::from(d_tx),
      enzo::graph::KernelArg::from(d_ty),
  };
  if (!m.backend->launch_kernel(m.k_rh_dilate_y,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(n_ty_tiles), 1u, 1u},
                                enzo::graph::Dim3{64u, 1u, 1u}, 0u, args_y, 7u)) {
    m.backend->sync();
    return false;
  }
  const enzo::graph::KernelArg args_z[] = {
      enzo::graph::KernelArg::from(d_gp),       enzo::graph::KernelArg::from(d_tz_off),
      enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_tz_tiles),
      enzo::graph::KernelArg::from(b_i32),      enzo::graph::KernelArg::from(d_ty),
      enzo::graph::KernelArg::from(d_dilated),
  };
  if (!m.backend->launch_kernel(m.k_rh_dilate_z,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(n_tz_tiles), 1u, 1u},
                                enzo::graph::Dim3{64u, 1u, 1u}, 0u, args_z, 7u)) {
    m.backend->sync();
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.rh_dilate_direct;
  return true;
#else
  (void)d_gp;
  (void)d_tx_off;
  (void)d_ty_off;
  (void)d_tz_off;
  (void)nloc;
  (void)b;
  (void)n_tx_tiles;
  (void)n_ty_tiles;
  (void)n_tz_tiles;
  (void)d_pad;
  (void)d_tx;
  (void)d_ty;
  (void)d_dilated;
  return false;
#endif
}

bool try_launch_rh_ifv_prolong_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                      const enzo::rh_dev::IfvSubDesc *d_subs,
                                      const enzo::rh_dev::IfvFieldMeta *d_metas,
                                      const enzo::rh_dev::IfvBatchTilePOD *d_t1,
                                      std::size_t n_t1,
                                      const enzo::rh_dev::IfvBatchTilePOD *d_t2,
                                      std::size_t n_t2, std::int32_t *d_err,
                                      std::int32_t *h_err_pinned, Real tiny_val, Real eps_denom) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || (n_t1 == 0 && n_t2 == 0) || d_subs == nullptr ||
      d_metas == nullptr || d_err == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_ifv_prolong_k1 || !m.k_ifv_prolong_k2) {
    return false;
  }
  if (h2d_bytes > 0 && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, h2d_bytes)) {
      return false;
    }
  }
  const int cur_dev = enzo::target::target_device();
  m.ifv_err_flag.ensure(cur_dev);
  const bool use_zc_err = m.ifv_err_flag.is_zero_copy() && enzo::graph::async_pipeline_enabled();
  std::int32_t *const err_dev = use_zc_err ? m.ifv_err_flag.device_ptr() : d_err;
  if (use_zc_err) {
    if (const std::int32_t prev_err = m.ifv_err_flag.read_and_clear(); prev_err != 0) {
      if (h_err_pinned != nullptr) {
        *h_err_pinned = prev_err;
      }
      m.backend->sync();
      return true;
    }
  }
  if (n_t1 > 0 && d_t1 != nullptr) {
    const std::int32_t nt1_i32 = static_cast<std::int32_t>(n_t1);
    const enzo::graph::KernelArg args1[] = {
        enzo::graph::KernelArg::from(d_subs),   enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_t1),     enzo::graph::KernelArg::from(nt1_i32),
        enzo::graph::KernelArg::from(err_dev),  enzo::graph::KernelArg::from(tiny_val),
        enzo::graph::KernelArg::from(eps_denom),
    };
    if (!m.backend->launch_kernel(m.k_ifv_prolong_k1,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_t1), 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, args1, 7u)) {
      m.backend->sync();
      return false;
    }
  }
  if (n_t2 > 0 && d_t2 != nullptr) {
    const std::int32_t nt2_i32 = static_cast<std::int32_t>(n_t2);
    const enzo::graph::KernelArg args2[] = {
        enzo::graph::KernelArg::from(d_subs),
        enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_t2),
        enzo::graph::KernelArg::from(nt2_i32),
    };
    if (!m.backend->launch_kernel(m.k_ifv_prolong_k2,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_t2), 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, args2, 4u)) {
      m.backend->sync();
      return false;
    }
  }
  if (use_zc_err) {
    if (h_err_pinned != nullptr) {
      *h_err_pinned = m.ifv_err_flag.read_and_clear();
    }
  } else {
    if (h_err_pinned != nullptr &&
        static_cast<const void *>(d_err) != static_cast<const void *>(h_err_pinned)) {
      if (!m.backend->memcpy_d2h_async(h_err_pinned, d_err, sizeof(std::int32_t))) {
        m.backend->sync();
        return false;
      }
    }
    if (!m.backend->sync()) {
      return false;
    }
  }
  ++g_stats.rh_ifv_direct;
  return true;
#else
  (void)d_pack;
  (void)h_pack;
  (void)h2d_bytes;
  (void)d_subs;
  (void)d_metas;
  (void)d_t1;
  (void)n_t1;
  (void)d_t2;
  (void)n_t2;
  (void)d_err;
  (void)h_err_pinned;
  (void)tiny_val;
  (void)eps_denom;
  return false;
#endif
}

bool try_launch_rebin_permute_direct(const enzo::part_dev::RebinPermuteArgs &args, void *h_dl_dst,
                                     const void *d_dl_src, std::size_t dl_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || args.n_new <= 0 || args.d_stage_a == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rebin_gather_local ||
      !m.k_rebin_writeback) {
    return false;
  }
  const std::uint32_t nblk = static_cast<std::uint32_t>((args.n_new + 255) / 256);
  const enzo::graph::KernelArg kargs[] = {enzo::graph::KernelArg::from(args)};
  if (!m.backend->launch_kernel(m.k_rebin_gather_local, enzo::graph::Dim3{nblk, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, kargs, 1u)) {
    m.backend->sync();
    return false;
  }
  if (!m.backend->launch_kernel(m.k_rebin_writeback, enzo::graph::Dim3{nblk, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, kargs, 1u)) {
    m.backend->sync();
    return false;
  }
  const bool need_dl =
      (dl_bytes > 0 && h_dl_dst != nullptr && d_dl_src != nullptr && h_dl_dst != d_dl_src);
  if (need_dl) {
    if (!m.backend->memcpy_d2h_async(h_dl_dst, d_dl_src, dl_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if ((need_dl || !enzo::graph::async_pipeline_enabled()) && !m.backend->sync()) {
    return false;
  }
  ++g_stats.rebin_perm_direct;
  return true;
#else
  (void)args;
  (void)h_dl_dst;
  (void)d_dl_src;
  (void)dl_bytes;
  return false;
#endif
}

bool try_launch_dse_source_subbricks_direct(const enzo::particles::SourceSubBrickTilePOD *d_tiles,
                                            int num_tiles,
                                            const enzo::particles::SourceGridDescriptorPOD *d_grids,
                                            const std::int32_t *d_csr_indices,
                                            const enzo::particles::SphereSourceProxyPOD *d_proxies,
                                            const double *d_proxy_yields, std::int64_t total_cells,
                                            int ndim, Coord dw0, Coord dw1, Coord dw2,
                                            std::uint8_t p0, std::uint8_t p1, std::uint8_t p2,
                                            int overlap_mode) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || total_cells <= 0 || num_tiles <= 0 || d_tiles == nullptr ||
      d_grids == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_dse_source_subbricks) {
    return false;
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(num_tiles);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t ov_i32 = static_cast<std::int32_t>(overlap_mode);
  const std::uint32_t gx = static_cast<std::uint32_t>((total_cells + 255) / 256);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_tiles),        enzo::graph::KernelArg::from(nt_i32),
      enzo::graph::KernelArg::from(d_grids),        enzo::graph::KernelArg::from(d_csr_indices),
      enzo::graph::KernelArg::from(d_proxies),      enzo::graph::KernelArg::from(d_proxy_yields),
      enzo::graph::KernelArg::from(total_cells),    enzo::graph::KernelArg::from(nd_i32),
      enzo::graph::KernelArg::from(dw0),            enzo::graph::KernelArg::from(dw1),
      enzo::graph::KernelArg::from(dw2),            enzo::graph::KernelArg::from(p0),
      enzo::graph::KernelArg::from(p1),             enzo::graph::KernelArg::from(p2),
      enzo::graph::KernelArg::from(ov_i32),
  };
  if (!m.backend->launch_kernel(m.k_dse_source_subbricks, enzo::graph::Dim3{gx, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 15u)) {
    return false;
  }
  if (!enzo::graph::async_pipeline_enabled() && !m.backend->sync()) {
    return false;
  }
  ++g_stats.dse_src_direct;
  return true;
#else
  (void)d_tiles;
  (void)num_tiles;
  (void)d_grids;
  (void)d_csr_indices;
  (void)d_proxies;
  (void)d_proxy_yields;
  (void)total_cells;
  (void)ndim;
  (void)dw0;
  (void)dw1;
  (void)dw2;
  (void)p0;
  (void)p1;
  (void)p2;
  (void)overlap_mode;
  return false;
#endif
}

bool try_launch_rh_pmff_flag_direct(
    void *d_pmff_base, std::size_t pmff_bytes, void *d_pack, const void *h_pack,
    std::size_t pack_bytes, const Coord *px, const Coord *py, const Coord *pz, const Real *pm,
    const int *ptype, const int *pgidx, const enzo::part_dev::PmffRankGridDescPOD *d_descs,
    const enzo::part_dev::StarFilterTilePOD *d_wt, std::size_t n_wtiles, std::int32_t *d_any,
    std::int32_t *h_any_out, std::size_t n_descs, int lvl_begin, int n_lvl, int g_first,
    int num_store_lvl_grids, int deleted_type, Real thresh4, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || d_pmff_base == nullptr || pmff_bytes == 0u ||
      d_descs == nullptr || d_wt == nullptr || n_wtiles == 0u || d_any == nullptr ||
      (do_sync && h_any_out == nullptr) || n_descs == 0u || n_lvl <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_pmff_dep_rank || !m.k_pmff_thresh_bits) {
    return false;
  }
  if (!m.backend->memset_d8_async(d_pmff_base, 0u, pmff_bytes)) {
    return false;
  }
  if (pack_bytes > 0u && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, pack_bytes)) {
      return false;
    }
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(num_store_lvl_grids);
  const std::int32_t dt_i32 = static_cast<std::int32_t>(deleted_type);
  const std::uint32_t gx_dep = static_cast<std::uint32_t>((n_lvl + 255) / 256);
  const enzo::graph::KernelArg dep_args[] = {
      enzo::graph::KernelArg::from(px),     enzo::graph::KernelArg::from(py),
      enzo::graph::KernelArg::from(pz),     enzo::graph::KernelArg::from(pm),
      enzo::graph::KernelArg::from(ptype),  enzo::graph::KernelArg::from(pgidx),
      enzo::graph::KernelArg::from(d_descs), enzo::graph::KernelArg::from(lb_i32),
      enzo::graph::KernelArg::from(nl_i32), enzo::graph::KernelArg::from(gf_i32),
      enzo::graph::KernelArg::from(ng_i32), enzo::graph::KernelArg::from(dt_i32),
  };
  if (!m.backend->launch_kernel(m.k_pmff_dep_rank, enzo::graph::Dim3{gx_dep, 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, dep_args, 12u)) {
    return false;
  }
  const std::int32_t nwt_i32 = static_cast<std::int32_t>(n_wtiles);
  const enzo::graph::KernelArg th_args[] = {
      enzo::graph::KernelArg::from(d_wt),
      enzo::graph::KernelArg::from(nwt_i32),
      enzo::graph::KernelArg::from(d_descs),
      enzo::graph::KernelArg::from(d_any),
      enzo::graph::KernelArg::from(thresh4),
  };
  if (!m.backend->launch_kernel(m.k_pmff_thresh_bits,
                                enzo::graph::Dim3{static_cast<std::uint32_t>(n_wtiles), 1u, 1u},
                                enzo::graph::Dim3{256u, 1u, 1u}, 0u, th_args, 5u)) {
    return false;
  }
  if (do_sync) {
    const std::size_t any_bytes = n_descs * sizeof(std::int32_t);
    if (h_any_out != d_any) {
      if (!m.backend->memcpy_d2h_async(h_any_out, d_any, any_bytes)) {
        m.backend->sync();
        return false;
      }
    }
    if (!m.backend->sync()) {
      return false;
    }
  }
  ++g_stats.rh_pmff_direct;
  return true;
#else
  (void)d_pmff_base;
  (void)pmff_bytes;
  (void)d_pack;
  (void)h_pack;
  (void)pack_bytes;
  (void)px;
  (void)py;
  (void)pz;
  (void)pm;
  (void)ptype;
  (void)pgidx;
  (void)d_descs;
  (void)d_wt;
  (void)n_wtiles;
  (void)d_any;
  (void)h_any_out;
  (void)n_descs;
  (void)lvl_begin;
  (void)n_lvl;
  (void)g_first;
  (void)num_store_lvl_grids;
  (void)deleted_type;
  (void)thresh4;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_rh_flag_chain_direct(
    void *d_pack, const void *h_pack, std::size_t pack_bytes, std::uint8_t *d_act,
    std::size_t total_act_bytes, std::uint8_t *d_act_raw, std::uint8_t *d_leg_tx,
    std::uint8_t *d_leg_ty, const enzo::rh_dev::FlagGridDesc *d_grids, const std::int32_t *d_t1,
    std::int32_t n_t1_tiles, const std::int32_t *d_t2, std::int32_t n_t2_tiles,
    const std::int32_t *d_ltx, std::int32_t n_ltx_tiles, const std::int32_t *d_lty,
    std::int32_t n_lty_tiles, const std::int32_t *d_ltz, std::int32_t n_ltz_tiles, int nloc,
    bool do_legacy_dilate, const std::uint32_t *d_bits,
    const enzo::rh_dev::StaticBoxDesc *d_stboxes, const enzo::rh_dev::GpuFlagForbBoxDesc *d_forb,
    int *d_counts, int *h_counts_out, const enzo::rh_dev::RhFlagK1Params &k1_prm,
    const enzo::rh_dev::RhFlagK2Params &k2_prm) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nloc <= 0 || d_grids == nullptr || d_act == nullptr ||
      d_act_raw == nullptr || d_counts == nullptr || h_counts_out == nullptr) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_flag_k1 || !m.k_rh_flag_k2 ||
      (do_legacy_dilate && (!m.k_rh_dilate_x || !m.k_rh_dilate_y || !m.k_rh_dilate_z))) {
    return false;
  }
  if (total_act_bytes > 0u) {
    if (!m.backend->memset_d8_async(d_act, 0u, total_act_bytes)) {
      return false;
    }
  }
  if (pack_bytes > 0u && d_pack != nullptr && h_pack != nullptr && d_pack != h_pack) {
    if (!m.backend->memcpy_h2d_async(d_pack, h_pack, pack_bytes)) {
      return false;
    }
  }
  const std::int32_t nl_i32 = static_cast<std::int32_t>(nloc);
  if (n_t1_tiles > 0) {
    const enzo::graph::KernelArg k1_args[] = {
        enzo::graph::KernelArg::from(d_grids),    enzo::graph::KernelArg::from(d_t1),
        enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_t1_tiles),
        enzo::graph::KernelArg::from(d_bits),     enzo::graph::KernelArg::from(d_act_raw),
        enzo::graph::KernelArg::from(k1_prm),
    };
    if (!m.backend->launch_kernel(m.k_rh_flag_k1,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_t1_tiles), 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, k1_args, 7u)) {
      return false;
    }
  }
  if (do_legacy_dilate && n_ltz_tiles > 0) {
    const std::int32_t b_i32 = static_cast<std::int32_t>(k1_prm.nbuf);
    const enzo::graph::KernelArg args_x[] = {
        enzo::graph::KernelArg::from(d_grids),    enzo::graph::KernelArg::from(d_ltx),
        enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_ltx_tiles),
        enzo::graph::KernelArg::from(b_i32),      enzo::graph::KernelArg::from(d_act_raw),
        enzo::graph::KernelArg::from(d_leg_tx),
    };
    if (!m.backend->launch_kernel(m.k_rh_dilate_x,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_ltx_tiles), 1u, 1u},
                                  enzo::graph::Dim3{64u, 1u, 1u}, 0u, args_x, 7u)) {
      m.backend->sync();
      return false;
    }
    const enzo::graph::KernelArg args_y[] = {
        enzo::graph::KernelArg::from(d_grids),    enzo::graph::KernelArg::from(d_lty),
        enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_lty_tiles),
        enzo::graph::KernelArg::from(b_i32),      enzo::graph::KernelArg::from(d_leg_tx),
        enzo::graph::KernelArg::from(d_leg_ty),
    };
    if (!m.backend->launch_kernel(m.k_rh_dilate_y,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_lty_tiles), 1u, 1u},
                                  enzo::graph::Dim3{64u, 1u, 1u}, 0u, args_y, 7u)) {
      m.backend->sync();
      return false;
    }
    const enzo::graph::KernelArg args_z[] = {
        enzo::graph::KernelArg::from(d_grids),    enzo::graph::KernelArg::from(d_ltz),
        enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_ltz_tiles),
        enzo::graph::KernelArg::from(b_i32),      enzo::graph::KernelArg::from(d_leg_ty),
        enzo::graph::KernelArg::from(d_act),
    };
    if (!m.backend->launch_kernel(m.k_rh_dilate_z,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_ltz_tiles), 1u, 1u},
                                  enzo::graph::Dim3{64u, 1u, 1u}, 0u, args_z, 7u)) {
      m.backend->sync();
      return false;
    }
  }
  if (n_t2_tiles > 0) {
    const enzo::graph::KernelArg k2_args[] = {
        enzo::graph::KernelArg::from(d_grids),    enzo::graph::KernelArg::from(d_t2),
        enzo::graph::KernelArg::from(nl_i32),     enzo::graph::KernelArg::from(n_t2_tiles),
        enzo::graph::KernelArg::from(d_stboxes),  enzo::graph::KernelArg::from(d_forb),
        enzo::graph::KernelArg::from(d_act),      enzo::graph::KernelArg::from(d_counts),
        enzo::graph::KernelArg::from(k2_prm),
    };
    if (!m.backend->launch_kernel(m.k_rh_flag_k2,
                                  enzo::graph::Dim3{static_cast<std::uint32_t>(n_t2_tiles), 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, k2_args, 9u)) {
      m.backend->sync();
      return false;
    }
  }
  const std::size_t cnt_bytes = static_cast<std::size_t>(nloc) * sizeof(int);
  if (h_counts_out != d_counts) {
    if (!m.backend->memcpy_d2h_async(h_counts_out, d_counts, cnt_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.rh_flag_direct;
  return true;
#else
  (void)d_pack;
  (void)h_pack;
  (void)pack_bytes;
  (void)d_act;
  (void)total_act_bytes;
  (void)d_act_raw;
  (void)d_leg_tx;
  (void)d_leg_ty;
  (void)d_grids;
  (void)d_t1;
  (void)n_t1_tiles;
  (void)d_t2;
  (void)n_t2_tiles;
  (void)d_ltx;
  (void)n_ltx_tiles;
  (void)d_lty;
  (void)n_lty_tiles;
  (void)d_ltz;
  (void)n_ltz_tiles;
  (void)nloc;
  (void)do_legacy_dilate;
  (void)d_bits;
  (void)d_stboxes;
  (void)d_forb;
  (void)d_counts;
  (void)h_counts_out;
  (void)k1_prm;
  (void)k2_prm;
  return false;
#endif
}

bool try_launch_rh_subtree_complete_direct(
    void *d_roots_dst, const void *h_roots_src, std::size_t roots_bytes,
    const std::uint8_t *d_act, const enzo::rh_dev::GpuSubtreeNode *d_roots, int num_boxes,
    const enzo::rh_dev::GpuSubtreeParams &prm, enzo::rh_dev::GpuSubtreeNode *d_q_all,
    int *d_sig_all, int *d_d2_all, int *d_out_cnt, void *h_dl_dst, const void *d_dl_src,
    std::size_t dl_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || num_boxes <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_subtree_complete) {
    return false;
  }
  if (roots_bytes > 0u && d_roots_dst != nullptr && h_roots_src != nullptr &&
      d_roots_dst != h_roots_src) {
    if (!m.backend->memcpy_h2d_async(d_roots_dst, h_roots_src, roots_bytes)) {
      return false;
    }
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(num_boxes);
  const std::uint32_t n_blocks = static_cast<std::uint32_t>((num_boxes + 3) / 4);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_act),     enzo::graph::KernelArg::from(d_roots),
      enzo::graph::KernelArg::from(nb_i32),    enzo::graph::KernelArg::from(prm),
      enzo::graph::KernelArg::from(d_q_all),   enzo::graph::KernelArg::from(d_sig_all),
      enzo::graph::KernelArg::from(d_d2_all),  enzo::graph::KernelArg::from(d_out_cnt),
  };
  if (!m.backend->launch_kernel(m.k_rh_subtree_complete, enzo::graph::Dim3{n_blocks, 1u, 1u},
                                enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 8u)) {
    m.backend->sync();
    return false;
  }
  if (dl_bytes > 0u && h_dl_dst != nullptr && d_dl_src != nullptr && h_dl_dst != d_dl_src) {
    if (!m.backend->memcpy_d2h_async(h_dl_dst, d_dl_src, dl_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.rh_sub_direct;
  return true;
#else
  (void)d_roots_dst;
  (void)h_roots_src;
  (void)roots_bytes;
  (void)d_act;
  (void)d_roots;
  (void)num_boxes;
  (void)prm;
  (void)d_q_all;
  (void)d_sig_all;
  (void)d_d2_all;
  (void)d_out_cnt;
  (void)h_dl_dst;
  (void)d_dl_src;
  (void)dl_bytes;
  return false;
#endif
}

bool try_launch_rh_proto_box_sig_direct(
    void *d_in_dst, const void *h_in_src, std::size_t in_bytes, const std::uint8_t *d_act,
    const enzo::rh_dev::GpuProtoBoxDesc *d_boxes, const std::int32_t *d_team_offs, int num_boxes,
    int total_teams, int *d_sigs, bool need_zero_sigs, void *h_sigs_dst, std::size_t sig_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || num_boxes <= 0 || total_teams <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rh_proto_box_sig) {
    return false;
  }
  if (in_bytes > 0u && d_in_dst != nullptr && h_in_src != nullptr && d_in_dst != h_in_src) {
    if (!m.backend->memcpy_h2d_async(d_in_dst, h_in_src, in_bytes)) {
      return false;
    }
  }
  if (need_zero_sigs && sig_bytes > 0u) {
    if (!m.backend->memset_d8_async(d_sigs, 0u, sig_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(num_boxes);
  const std::int32_t tt_i32 = static_cast<std::int32_t>(total_teams);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_act),       enzo::graph::KernelArg::from(d_boxes),
      enzo::graph::KernelArg::from(d_team_offs), enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(tt_i32),      enzo::graph::KernelArg::from(d_sigs),
  };
  if (!m.backend->launch_kernel(
          m.k_rh_proto_box_sig, enzo::graph::Dim3{static_cast<std::uint32_t>(total_teams), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 6u)) {
    m.backend->sync();
    return false;
  }
  if (sig_bytes > 0u && h_sigs_dst != nullptr && static_cast<const void *>(d_sigs) != h_sigs_dst) {
    if (!m.backend->memcpy_d2h_async(h_sigs_dst, d_sigs, sig_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.rh_sig_direct;
  return true;
#else
  (void)d_in_dst;
  (void)h_in_src;
  (void)in_bytes;
  (void)d_act;
  (void)d_boxes;
  (void)d_team_offs;
  (void)num_boxes;
  (void)total_teams;
  (void)d_sigs;
  (void)need_zero_sigs;
  (void)h_sigs_dst;
  (void)sig_bytes;
  return false;
#endif
}

bool try_launch_rebin_classify_direct(void *d_stage_dst, const void *h_stage_src,
                                      std::size_t stage_bytes,
                                      const enzo::rebin_dev::RebinClassifyArgs &args,
                                      void *h_dl_dst, const void *d_dl_src, std::size_t dl_bytes,
                                      bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || args.n_cls_blocks <= 0 || args.n_suf <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rebin_classify_warp) {
    return false;
  }
  if (stage_bytes > 0u && d_stage_dst != nullptr && h_stage_src != nullptr &&
      d_stage_dst != h_stage_src) {
    if (!m.backend->memcpy_h2d_async(d_stage_dst, h_stage_src, stage_bytes)) {
      return false;
    }
  }
  const enzo::graph::KernelArg kargs[] = {enzo::graph::KernelArg::from(args)};
  if (!m.backend->launch_kernel(
          m.k_rebin_classify_warp,
          enzo::graph::Dim3{static_cast<std::uint32_t>(args.n_cls_blocks), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, kargs, 1u)) {
    m.backend->sync();
    return false;
  }
  if (dl_bytes > 0u && h_dl_dst != nullptr && d_dl_src != nullptr && h_dl_dst != d_dl_src) {
    if (!m.backend->memcpy_d2h_async(h_dl_dst, d_dl_src, dl_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (do_sync && !m.backend->sync()) {
    return false;
  }
  ++g_stats.rebin_cls_direct;
  return true;
#else
  (void)d_stage_dst;
  (void)h_stage_src;
  (void)stage_bytes;
  (void)args;
  (void)h_dl_dst;
  (void)d_dl_src;
  (void)dl_bytes;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_rebin_inplace_collapse_direct(
    void *d_stage_dst, const void *h_stage_src, std::size_t stage_bytes,
    const enzo::rebin_dev::RebinInplaceCollapseArgs &args, void *h_dl_dst, const void *d_dl_src,
    std::size_t dl_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || args.n_cls_blocks <= 0 || args.n_suf <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rebin_inplace_collapse) {
    return false;
  }
  if (stage_bytes > 0u && d_stage_dst != nullptr && h_stage_src != nullptr &&
      d_stage_dst != h_stage_src) {
    if (!m.backend->memcpy_h2d_async(d_stage_dst, h_stage_src, stage_bytes)) {
      return false;
    }
  }
  const enzo::graph::KernelArg kargs[] = {enzo::graph::KernelArg::from(args)};
  if (!m.backend->launch_kernel(
          m.k_rebin_inplace_collapse,
          enzo::graph::Dim3{static_cast<std::uint32_t>(args.n_cls_blocks), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, kargs, 1u)) {
    m.backend->sync();
    return false;
  }
  if (dl_bytes > 0u && h_dl_dst != nullptr && d_dl_src != nullptr && h_dl_dst != d_dl_src) {
    if (!m.backend->memcpy_d2h_async(h_dl_dst, d_dl_src, dl_bytes)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.rebin_cls_direct;
  return true;
#else
  (void)d_stage_dst;
  (void)h_stage_src;
  (void)stage_bytes;
  (void)args;
  (void)h_dl_dst;
  (void)d_dl_src;
  (void)dl_bytes;
  return false;
#endif
}

bool try_launch_rebin_histogram_direct(void *d_gprocs_dst, const void *h_gprocs_src,
                                       std::size_t gprocs_bytes, int beff, int n_in, int clen,
                                       int G, int check_remote, int my_proc, const int *d_dst,
                                       const int *d_gprocs, int *d_bhist, int *d_gcnts, int *d_brem,
                                       int *h_gcnts_out, int *h_brem_out, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || beff <= 0 || G <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rebin_hist_fused_1blk ||
      !m.k_rebin_hist_warp || !m.k_rebin_col_scan) {
    return false;
  }
  if (gprocs_bytes > 0u && d_gprocs_dst != nullptr && h_gprocs_src != nullptr &&
      d_gprocs_dst != h_gprocs_src) {
    if (!m.backend->memcpy_h2d_async(d_gprocs_dst, h_gprocs_src, gprocs_bytes)) {
      return false;
    }
  }
  const std::int32_t beff_i32 = static_cast<std::int32_t>(beff);
  const std::int32_t nin_i32 = static_cast<std::int32_t>(n_in);
  const std::int32_t clen_i32 = static_cast<std::int32_t>(clen);
  const std::int32_t G_i32 = static_cast<std::int32_t>(G);
  const std::int32_t cr_i32 = static_cast<std::int32_t>(check_remote);
  const std::int32_t mp_i32 = static_cast<std::int32_t>(my_proc);
  const int n_hist_blocks = (beff + 7) / 8;
  if (n_hist_blocks == 1) {
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(beff_i32), enzo::graph::KernelArg::from(nin_i32),
        enzo::graph::KernelArg::from(clen_i32), enzo::graph::KernelArg::from(G_i32),
        enzo::graph::KernelArg::from(cr_i32),   enzo::graph::KernelArg::from(mp_i32),
        enzo::graph::KernelArg::from(d_dst),    enzo::graph::KernelArg::from(d_gprocs),
        enzo::graph::KernelArg::from(d_bhist),  enzo::graph::KernelArg::from(d_gcnts),
        enzo::graph::KernelArg::from(d_brem),
    };
    if (!m.backend->launch_kernel(m.k_rebin_hist_fused_1blk, enzo::graph::Dim3{1u, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 11u)) {
      m.backend->sync();
      return false;
    }
  } else {
    const enzo::graph::KernelArg hargs[] = {
        enzo::graph::KernelArg::from(beff_i32), enzo::graph::KernelArg::from(nin_i32),
        enzo::graph::KernelArg::from(clen_i32), enzo::graph::KernelArg::from(G_i32),
        enzo::graph::KernelArg::from(cr_i32),   enzo::graph::KernelArg::from(mp_i32),
        enzo::graph::KernelArg::from(d_dst),    enzo::graph::KernelArg::from(d_gprocs),
        enzo::graph::KernelArg::from(d_bhist),  enzo::graph::KernelArg::from(d_brem),
    };
    if (!m.backend->launch_kernel(
            m.k_rebin_hist_warp, enzo::graph::Dim3{static_cast<std::uint32_t>(n_hist_blocks), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, hargs, 10u)) {
      m.backend->sync();
      return false;
    }
    const std::uint32_t g_blocks = static_cast<std::uint32_t>((G + 255) / 256);
    const enzo::graph::KernelArg sargs[] = {
        enzo::graph::KernelArg::from(G_i32),
        enzo::graph::KernelArg::from(beff_i32),
        enzo::graph::KernelArg::from(d_bhist),
        enzo::graph::KernelArg::from(d_gcnts),
    };
    if (!m.backend->launch_kernel(m.k_rebin_col_scan, enzo::graph::Dim3{g_blocks, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, sargs, 4u)) {
      m.backend->sync();
      return false;
    }
  }
  if (h_gcnts_out != nullptr && h_gcnts_out != d_gcnts) {
    if (!m.backend->memcpy_d2h_async(h_gcnts_out, d_gcnts,
                                     static_cast<std::size_t>(G) * sizeof(int))) {
      m.backend->sync();
      return false;
    }
  }
  if (check_remote != 0 && h_brem_out != nullptr && h_brem_out != d_brem) {
    if (!m.backend->memcpy_d2h_async(h_brem_out, d_brem,
                                     static_cast<std::size_t>(beff) * sizeof(int))) {
      m.backend->sync();
      return false;
    }
  }
  if (do_sync && !m.backend->sync()) {
    return false;
  }
  ++g_stats.rebin_hist_direct;
  return true;
#else
  (void)d_gprocs_dst;
  (void)h_gprocs_src;
  (void)gprocs_bytes;
  (void)beff;
  (void)n_in;
  (void)clen;
  (void)G;
  (void)check_remote;
  (void)my_proc;
  (void)d_dst;
  (void)d_gprocs;
  (void)d_bhist;
  (void)d_gcnts;
  (void)d_brem;
  (void)h_gcnts_out;
  (void)h_brem_out;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_rebin_stage_a_and_sort_direct(
    void *d_cstage_dst, const void *h_cstage_src, std::size_t upload_bytes,
    bool single_grid_no_recv, bool need_stage_a_scatter, int beff, int clen, int n_in, int G,
    int check_remote, int my_proc, const int *d_dst, const int *d_dlbase, const int *d_gprocs,
    int *d_bhist, int *d_stage_a, const std::uint32_t *d_umk, int num_med,
    const enzo::rebin_dev::MedSortGridDescPOD *d_md, std::uint64_t *d_med_pa,
    std::uint64_t *d_med_pb, int *d_mhist, int num_big, int total_big_warps,
    int global_max_big_shift, const enzo::rebin_dev::BigSortGridDescPOD *d_bd, const int *d_bwg,
    std::uint64_t *d_big_pa, std::uint64_t *d_big_pb, int *d_rhist, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr || !m.k_rebin_stage_a_identity ||
      !m.k_rebin_stage_a_scatter || !m.k_rebin_med_radix_sort || !m.k_rebin_big_pack ||
      !m.k_rebin_big_hist || !m.k_rebin_big_scan || !m.k_rebin_big_scatter ||
      !m.k_rebin_big_unpack) {
    return false;
  }
  if (upload_bytes > 0u && d_cstage_dst != nullptr && h_cstage_src != nullptr &&
      d_cstage_dst != h_cstage_src) {
    if (!m.backend->memcpy_h2d_async(d_cstage_dst, h_cstage_src, upload_bytes)) {
      return false;
    }
  }
  if (single_grid_no_recv && n_in > 0) {
    const std::int32_t nin_i32 = static_cast<std::int32_t>(n_in);
    const std::uint32_t blocks = static_cast<std::uint32_t>((n_in + 255) / 256);
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(nin_i32),
        enzo::graph::KernelArg::from(d_stage_a),
    };
    if (!m.backend->launch_kernel(m.k_rebin_stage_a_identity, enzo::graph::Dim3{blocks, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 2u)) {
      m.backend->sync();
      return false;
    }
  } else if (need_stage_a_scatter && beff > 0) {
    const std::int32_t beff_i32 = static_cast<std::int32_t>(beff);
    const std::int32_t clen_i32 = static_cast<std::int32_t>(clen);
    const std::int32_t nin_i32 = static_cast<std::int32_t>(n_in);
    const std::int32_t G_i32 = static_cast<std::int32_t>(G);
    const std::int32_t cr_i32 = static_cast<std::int32_t>(check_remote);
    const std::int32_t mp_i32 = static_cast<std::int32_t>(my_proc);
    const std::uint32_t n_sa_blocks = static_cast<std::uint32_t>((beff + 7) / 8);
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(beff_i32), enzo::graph::KernelArg::from(clen_i32),
        enzo::graph::KernelArg::from(nin_i32),  enzo::graph::KernelArg::from(G_i32),
        enzo::graph::KernelArg::from(cr_i32),   enzo::graph::KernelArg::from(mp_i32),
        enzo::graph::KernelArg::from(d_dst),    enzo::graph::KernelArg::from(d_dlbase),
        enzo::graph::KernelArg::from(d_gprocs), enzo::graph::KernelArg::from(d_bhist),
        enzo::graph::KernelArg::from(d_stage_a),
    };
    if (!m.backend->launch_kernel(m.k_rebin_stage_a_scatter, enzo::graph::Dim3{n_sa_blocks, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 11u)) {
      m.backend->sync();
      return false;
    }
  }
  if (num_med > 0) {
    const std::int32_t nm_i32 = static_cast<std::int32_t>(num_med);
    const std::uint32_t n_med_blocks = static_cast<std::uint32_t>((num_med + 7) / 8);
    const enzo::graph::KernelArg margs[] = {
        enzo::graph::KernelArg::from(nm_i32),    enzo::graph::KernelArg::from(d_md),
        enzo::graph::KernelArg::from(d_stage_a), enzo::graph::KernelArg::from(d_umk),
        enzo::graph::KernelArg::from(d_med_pa),  enzo::graph::KernelArg::from(d_med_pb),
        enzo::graph::KernelArg::from(d_mhist),
    };
    if (!m.backend->launch_kernel(m.k_rebin_med_radix_sort, enzo::graph::Dim3{n_med_blocks, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, margs, 7u)) {
      m.backend->sync();
      return false;
    }
  }
  if (num_big > 0 && total_big_warps > 0) {
    const std::int32_t nb_i32 = static_cast<std::int32_t>(num_big);
    const std::int32_t tbw_i32 = static_cast<std::int32_t>(total_big_warps);
    const std::uint32_t n_bw_blocks = static_cast<std::uint32_t>((total_big_warps + 7) / 8);
    const enzo::graph::KernelArg pargs[] = {
        enzo::graph::KernelArg::from(tbw_i32),   enzo::graph::KernelArg::from(d_bd),
        enzo::graph::KernelArg::from(d_bwg),     enzo::graph::KernelArg::from(d_stage_a),
        enzo::graph::KernelArg::from(d_umk),     enzo::graph::KernelArg::from(d_big_pa),
    };
    if (!m.backend->launch_kernel(m.k_rebin_big_pack, enzo::graph::Dim3{n_bw_blocks, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, pargs, 6u)) {
      m.backend->sync();
      return false;
    }
    std::uint64_t *p_src = d_big_pa;
    std::uint64_t *p_dst = d_big_pb;
    for (int shift = 0; shift <= global_max_big_shift; shift += 10) {
      const std::int32_t sh_i32 = static_cast<std::int32_t>(shift);
      const std::int32_t sh32_i32 = static_cast<std::int32_t>(32 + shift);
      const enzo::graph::KernelArg hargs[] = {
          enzo::graph::KernelArg::from(tbw_i32), enzo::graph::KernelArg::from(sh32_i32),
          enzo::graph::KernelArg::from(d_bd),    enzo::graph::KernelArg::from(d_bwg),
          enzo::graph::KernelArg::from(p_src),   enzo::graph::KernelArg::from(d_rhist),
      };
      if (!m.backend->launch_kernel(m.k_rebin_big_hist, enzo::graph::Dim3{n_bw_blocks, 1u, 1u},
                                    enzo::graph::Dim3{256u, 1u, 1u}, 0u, hargs, 6u)) {
        m.backend->sync();
        return false;
      }
      const enzo::graph::KernelArg sargs[] = {
          enzo::graph::KernelArg::from(nb_i32),
          enzo::graph::KernelArg::from(sh_i32),
          enzo::graph::KernelArg::from(d_bd),
          enzo::graph::KernelArg::from(d_rhist),
      };
      if (!m.backend->launch_kernel(m.k_rebin_big_scan,
                                    enzo::graph::Dim3{static_cast<std::uint32_t>(num_big), 1u, 1u},
                                    enzo::graph::Dim3{256u, 1u, 1u}, 0u, sargs, 4u)) {
        m.backend->sync();
        return false;
      }
      const enzo::graph::KernelArg scargs[] = {
          enzo::graph::KernelArg::from(tbw_i32), enzo::graph::KernelArg::from(sh32_i32),
          enzo::graph::KernelArg::from(d_bd),    enzo::graph::KernelArg::from(d_bwg),
          enzo::graph::KernelArg::from(p_src),   enzo::graph::KernelArg::from(p_dst),
          enzo::graph::KernelArg::from(d_rhist),
      };
      if (!m.backend->launch_kernel(m.k_rebin_big_scatter, enzo::graph::Dim3{n_bw_blocks, 1u, 1u},
                                    enzo::graph::Dim3{256u, 1u, 1u}, 0u, scargs, 7u)) {
        m.backend->sync();
        return false;
      }
      std::uint64_t *tmp = p_src;
      p_src = p_dst;
      p_dst = tmp;
    }
    const enzo::graph::KernelArg uargs[] = {
        enzo::graph::KernelArg::from(tbw_i32),   enzo::graph::KernelArg::from(d_bd),
        enzo::graph::KernelArg::from(d_bwg),     enzo::graph::KernelArg::from(d_big_pa),
        enzo::graph::KernelArg::from(d_big_pb),  enzo::graph::KernelArg::from(d_stage_a),
    };
    if (!m.backend->launch_kernel(m.k_rebin_big_unpack, enzo::graph::Dim3{n_bw_blocks, 1u, 1u},
                                  enzo::graph::Dim3{256u, 1u, 1u}, 0u, uargs, 6u)) {
      m.backend->sync();
      return false;
    }
  }
  if (do_sync && !m.backend->sync()) {
    return false;
  }
  ++g_stats.rebin_sort_direct;
  return true;
#else
  (void)d_cstage_dst;
  (void)h_cstage_src;
  (void)upload_bytes;
  (void)single_grid_no_recv;
  (void)need_stage_a_scatter;
  (void)beff;
  (void)clen;
  (void)n_in;
  (void)G;
  (void)check_remote;
  (void)my_proc;
  (void)d_dst;
  (void)d_dlbase;
  (void)d_gprocs;
  (void)d_bhist;
  (void)d_stage_a;
  (void)d_umk;
  (void)num_med;
  (void)d_md;
  (void)d_med_pa;
  (void)d_med_pb;
  (void)d_mhist;
  (void)num_big;
  (void)total_big_warps;
  (void)global_max_big_shift;
  (void)d_bd;
  (void)d_bwg;
  (void)d_big_pa;
  (void)d_big_pb;
  (void)d_rhist;
  (void)do_sync;
  return false;
#endif
}

#if defined(ENZO_GPU_GRAPHS)
namespace {

bool launch_zero_slabs_erased(void *d_stage, const void *h_stage, std::size_t pack_bytes,
                              const void *d_descs, const std::size_t *d_offs, std::size_t n_slabs,
                              std::size_t total_items) {
  return try_launch_zero_slabs_batch_direct(
      d_stage, h_stage, pack_bytes, static_cast<const enzo::pdf::ZeroSlabDesc *>(d_descs), d_offs,
      n_slabs, total_items);
}

struct RegisterBatchZeroHook {
  RegisterBatchZeroHook() noexcept {
    enzo::device_pool::register_batch_zero_launcher(&launch_zero_slabs_erased);
  }
};

[[maybe_unused]] static const RegisterBatchZeroHook g_register_batch_zero_hook{};

}  // namespace
#endif

}  // namespace enzo::sbc::runtime
