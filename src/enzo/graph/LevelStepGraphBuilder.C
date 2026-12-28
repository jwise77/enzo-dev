/***********************************************************************
/
/  SINGLE-LEVEL SUBCYCLE & UFG GPU COMMAND GRAPH BUILDER (PHASE 2)
/
/  PURPOSE:
/    Loads `enzo_clock_blob` (and optionally `enzo_ppm_blob` via shared
/    `PpmGraphKernelTable`) and records full single-level subcycle & UFG
/    node chains onto any `GpuGraphBackend` `GraphHandle`.
/
************************************************************************/

#include "graph/LevelStepGraphBuilder.h"

#include <cstddef>
#include <cstdint>

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_clock_blob[];
extern const std::size_t enzo_clock_blob_size;
}  // namespace blobs
#endif

bool LevelStepGraphBuilder::init([[maybe_unused]] GpuGraphBackend *backend,
                                 [[maybe_unused]] bool load_ppm_module) {
  shutdown();
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (backend == nullptr || !backend->is_available() || blobs::enzo_clock_blob_size == 0) {
    return false;
  }
  backend_ = backend;
  if (!backend_->load_module(blobs::enzo_clock_blob, blobs::enzo_clock_blob_size, mod_clock_)) {
    shutdown();
    return false;
  }
  bool ok = true;
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_cfl_reduce_level", clock_kernels_.cfl);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_clock_update_level", clock_kernels_.clock_upd);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_copy_baryon_to_old", clock_kernels_.copy_old);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_compute_accel_level", clock_kernels_.accel);
  ok &=
      backend_->get_kernel(mod_clock_, "enzo_graph_comoving_expand_level", clock_kernels_.comoving);
  ok &=
      backend_->get_kernel(mod_clock_, "enzo_graph_advance_clock_level", clock_kernels_.adv_clock);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_ufg_restrict_level",
                             clock_kernels_.ufg_restrict);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_ufg_finalize_level", clock_kernels_.ufg_fin);
  if (!ok) {
    shutdown();
    return false;
  }

  if (load_ppm_module) {
    // Cleanly releases mod_ppm_ and partial handles on any failure inside ensure_loaded().
    if (!ppm_kernels_.ensure_loaded(backend_)) {
      ppm_kernels_.release();
    }
  }
  ready_ = true;
  return true;
#endif
}

void LevelStepGraphBuilder::shutdown() noexcept {
  ppm_kernels_.release();
  if (backend_ != nullptr) {
    auto dk = [&](KernelHandle &k) {
      if (k) {
        backend_->destroy_kernel(k);
        k = KernelHandle{};
      }
    };
    dk(clock_kernels_.cfl);
    dk(clock_kernels_.clock_upd);
    dk(clock_kernels_.copy_old);
    dk(clock_kernels_.accel);
    dk(clock_kernels_.comoving);
    dk(clock_kernels_.adv_clock);
    dk(clock_kernels_.ufg_restrict);
    dk(clock_kernels_.ufg_fin);
    if (mod_clock_) {
      backend_->unload_module(mod_clock_);
      mod_clock_ = ModuleHandle{};
    }
  }
  backend_ = nullptr;
  ready_ = false;
}

bool LevelStepGraphBuilder::append_level_step_nodes(GraphHandle graph,
                                                    const LevelStepGraphInputs &in,
                                                    NodeHandle &io_tail) const {
  if (!ready_ || backend_ == nullptr || !graph || in.d_state == nullptr || in.d_grids == nullptr ||
      in.ng <= 0 || in.level < 0 || in.level >= kMaxGraphHierarchyDepth) {
    return false;
  }
  if (in.ppm.enabled && (!ppm_kernels_.loaded || in.ppm.total_cells == 0)) {
    return false;
  }

  auto append_k = [&](KernelHandle k, Dim3 grid, Dim3 block, const KernelArg *args,
                      std::size_t nargs) -> bool {
    if (grid.x == 0) {
      return true;
    }
    NodeHandle next{};
    if (!backend_->add_kernel_node(graph, k, grid, block, 0, args, nargs,
                                   io_tail ? &io_tail : nullptr, io_tail ? 1u : 0u, next)) {
      return false;
    }
    io_tail = next;
    return true;
  };

  const std::int32_t ng32 = in.ng;
  const std::int32_t lvl32 = in.level;
  bool ok = true;

  // 1. Per-grid hydro CFL reduction.
  {
    const KernelArg args[] = {
        KernelArg::from(in.d_grids),   KernelArg::from(in.d_state), KernelArg::from(in.d_wg_scr),
        KernelArg::from(in.d_grid_dt), KernelArg::from(ng32),       KernelArg::from(lvl32),
    };
    ok &= append_k(clock_kernels_.cfl, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1},
                   Dim3{256, 1, 1}, args, sizeof(args) / sizeof(args[0]));
  }

  // 2. Device clock, cosmology a(t)/da/dt, 1.05x dt snap, and ppm_ctrl[L] update.
  if (ok) {
    const KernelArg args[] = {
        KernelArg::from(in.d_state), KernelArg::from(in.d_cosmo), KernelArg::from(in.d_grid_dt),
        KernelArg::from(ng32),       KernelArg::from(lvl32),
    };
    ok &= append_k(clock_kernels_.clock_upd, Dim3{1, 1, 1}, Dim3{1, 1, 1}, args,
                   sizeof(args) / sizeof(args[0]));
  }

  // 3. Batched CopyBaryonFieldToOldBaryonField (guarded against kBailoutNumeric).
  if (ok && in.enable_copy_old) {
    const KernelArg args[] = {KernelArg::from(in.d_grids), KernelArg::from(in.d_state),
                              KernelArg::from(ng32)};
    ok &= append_k(clock_kernels_.copy_old, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1},
                   Dim3{256, 1, 1}, args, 3);
  }

  // 4. Optional potential-gradient acceleration (`-grad(phi)`, guarded against kBailoutNumeric).
  if (ok && in.enable_accel) {
    const KernelArg args[] = {KernelArg::from(in.d_grids), KernelArg::from(in.d_state),
                              KernelArg::from(ng32)};
    ok &= append_k(clock_kernels_.accel, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1},
                   Dim3{256, 1, 1}, args, 3);
  }

  // 5. Optional full 3-axis PPM_DE sweep via shared single-source recorder.
  if (ok && in.ppm.enabled) {
    const auto &p = in.ppm;
    PpmGraphSweepBindings bind{};
    bind.base_sp = p.base_sp;
    bind.d_descs = p.d_descs;
    bind.d_offs = p.d_offs;
    bind.d_cw = p.d_cw;
    bind.d_colnum = p.d_colnum;
    bind.d_ws = p.d_ws;
    bind.d_col_ws = p.d_col_ws;
    bind.d_base_sp = p.d_base_sp;
    bind.d_ctrl = &in.d_state->ppm_ctrl[in.level];
    bind.d_fb_gc = p.d_fb_gc;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      bind.d_subfaces[d] = p.d_subfaces[d];
      bind.d_subface_offs[d] = p.d_subface_offs[d];
      bind.total_face_elems[d] = p.total_face_elems[d];
      bind.subface_counts[d] = p.subface_counts[d];
      bind.d_pad1_256[d] = p.d_pad1_256[d];
      bind.n_pad1_256[d] = p.n_pad1_256[d];
      bind.d_iface_128[d] = p.d_iface_128[d];
      bind.n_iface_128[d] = p.n_iface_128[d];
      bind.d_iface_256[d] = p.d_iface_256[d];
      bind.n_iface_256[d] = p.n_iface_256[d];
      bind.d_s5_128[d] = p.d_s5_128[d];
      bind.n_s5_128[d] = p.n_s5_128[d];
      bind.d_s6_256[d] = p.d_s6_256[d];
      bind.n_s6_256[d] = p.n_s6_256[d];
      bind.all_unif_dir[d] = p.all_unif_dir[d];
      bind.any_active_dir[d] = p.any_active_dir[d];
    }
    bind.ng = p.ng;
    bind.total_cells = p.total_cells;
    bind.max_rank = p.max_rank;
    bind.max_ncolors = p.max_ncolors;
    bind.color_chunk = p.color_chunk;
    bind.fuse_col_post = p.fuse_col_post;
    bind.can_prune = p.can_prune;
    bind.ixyz = p.ixyz;
    // Avoid nesting a depth-3 CUDA IF conditional inside HostFreeSubtreeEngine's WHILE/IF graph.
    bind.allow_conditional_fallback = false;
    ok &= append_ppm_sweep_nodes(backend_, graph, ppm_kernels_, bind, io_tail);
  }

  // 6. Optional comoving Hubble expansion update.
  if (ok && in.enable_comoving) {
    const KernelArg args[] = {KernelArg::from(in.d_grids), KernelArg::from(in.d_state),
                              KernelArg::from(ng32), KernelArg::from(lvl32)};
    ok &= append_k(clock_kernels_.comoving, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1},
                   Dim3{256, 1, 1}, args, 4);
  }

  // 7. Advance level clock and cycle counters on device.
  if (ok) {
    const KernelArg args[] = {KernelArg::from(in.d_state), KernelArg::from(lvl32)};
    ok &= append_k(clock_kernels_.adv_clock, Dim3{1, 1, 1}, Dim3{1, 1, 1}, args, 2);
  }
  return ok;
}

bool LevelStepGraphBuilder::append_level_ufg_nodes(GraphHandle graph,
                                                   const LevelStepGraphInputs &in,
                                                   NodeHandle &io_tail) const {
  if (!ready_ || backend_ == nullptr || !graph || in.d_state == nullptr || in.level < 0 ||
      in.level >= kMaxGraphHierarchyDepth) {
    return false;
  }
  bool ok = true;
  if (in.n_ufg_ov > 0 && in.d_ufg_ovs != nullptr) {
    const std::int32_t nov32 = in.n_ufg_ov;
    const KernelArg args[] = {KernelArg::from(in.d_ufg_ovs), KernelArg::from(nov32)};
    NodeHandle n_res{};
    ok &= backend_->add_kernel_node(
        graph, clock_kernels_.ufg_restrict, Dim3{static_cast<std::uint32_t>(in.n_ufg_ov), 1, 1},
        Dim3{256, 1, 1}, 0, args, 2, io_tail ? &io_tail : nullptr, io_tail ? 1u : 0u, n_res);
    io_tail = n_res;
  }
  if (ok) {
    const std::int32_t lvl32 = in.level;
    const KernelArg args[] = {KernelArg::from(in.d_state), KernelArg::from(lvl32)};
    NodeHandle n_fin{};
    ok &=
        backend_->add_kernel_node(graph, clock_kernels_.ufg_fin, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                  args, 2, io_tail ? &io_tail : nullptr, io_tail ? 1u : 0u, n_fin);
    io_tail = n_fin;
  }
  return ok;
}

}  // namespace enzo::graph
