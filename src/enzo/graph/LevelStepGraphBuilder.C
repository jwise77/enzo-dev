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

#include <array>
#include <cstddef>
#include <cstdint>

#include "graph/GraphLaunchHelpers.h"

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_clock_blob[];
extern const std::size_t enzo_clock_blob_size;
}  // namespace blobs
#endif

namespace {

std::array<KernelBinding, 8> make_clock_bindings(LevelClockKernelTable &ck) noexcept {
  return {{
      {"enzo_graph_cfl_reduce_level", &ck.cfl, false, false},
      {"enzo_graph_clock_update_level", &ck.clock_upd, false, false},
      {"enzo_graph_copy_baryon_to_old", &ck.copy_old, false, false},
      {"enzo_graph_compute_accel_level", &ck.accel, false, false},
      {"enzo_graph_comoving_expand_level", &ck.comoving, false, false},
      {"enzo_graph_advance_clock_level", &ck.adv_clock, false, false},
      {"enzo_graph_ufg_restrict_level", &ck.ufg_restrict, false, false},
      {"enzo_graph_ufg_finalize_level", &ck.ufg_fin, false, false},
  }};
}

}  // namespace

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
  const auto bindings = make_clock_bindings(clock_kernels_);
  BlobModuleLoader loader;
  if (!loader.load(backend_, blobs::enzo_clock_blob, blobs::enzo_clock_blob_size, bindings.data(),
                   bindings.size())) {
    shutdown();
    return false;
  }
  mod_clock_ = loader.primary_module();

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
    const auto bindings = make_clock_bindings(clock_kernels_);
    for (const auto &b : bindings) {
      if (*b.slot) {
        backend_->destroy_kernel(*b.slot);
        *b.slot = KernelHandle{};
      }
    }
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

  GraphRecorder rec(backend_, graph, io_tail);
  const std::int32_t ng32 = in.ng;
  const std::int32_t lvl32 = in.level;
  const Dim3 grid_ng{static_cast<std::uint32_t>(in.ng), 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kOne{1u, 1u, 1u};

  // 1. Per-grid hydro CFL reduction.
  rec.add_kernel(clock_kernels_.cfl, grid_ng, kBlk256, 0u, in.d_grids, in.d_state, in.d_wg_scr,
                 in.d_grid_dt, ng32, lvl32);

  // 2. Device clock, cosmology a(t)/da/dt, 1.05x dt snap, and ppm_ctrl[L] update.
  rec.add_kernel(clock_kernels_.clock_upd, kOne, kOne, 0u, in.d_state, in.d_cosmo, in.d_grid_dt,
                 ng32, lvl32);

  // 3. Batched CopyBaryonFieldToOldBaryonField (guarded against kBailoutNumeric).
  if (in.enable_copy_old) {
    rec.add_kernel(clock_kernels_.copy_old, grid_ng, kBlk256, 0u, in.d_grids, in.d_state, ng32);
  }

  // 4. Optional potential-gradient acceleration (`-grad(phi)`, guarded against kBailoutNumeric).
  if (in.enable_accel) {
    rec.add_kernel(clock_kernels_.accel, grid_ng, kBlk256, 0u, in.d_grids, in.d_state, ng32);
  }

  // 5. Optional full 3-axis PPM_DE sweep via shared single-source recorder.
  if (rec.ok() && in.ppm.enabled) {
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
    NodeHandle tail = rec.last();
    if (!append_ppm_sweep_nodes(backend_, graph, ppm_kernels_, bind, tail)) {
      rec.fail();
    } else {
      rec.set_last(tail);
    }
  }

  // 6. Optional comoving Hubble expansion update.
  if (in.enable_comoving) {
    rec.add_kernel(clock_kernels_.comoving, grid_ng, kBlk256, 0u, in.d_grids, in.d_state, ng32,
                   lvl32);
  }

  // 7. Advance level clock and cycle counters on device.
  rec.add_kernel(clock_kernels_.adv_clock, kOne, kOne, 0u, in.d_state, lvl32);
  io_tail = rec.last();
  return rec.ok();
}

bool LevelStepGraphBuilder::append_level_ufg_nodes(GraphHandle graph,
                                                   const LevelStepGraphInputs &in,
                                                   NodeHandle &io_tail) const {
  if (!ready_ || backend_ == nullptr || !graph || in.d_state == nullptr || in.level < 0 ||
      in.level >= kMaxGraphHierarchyDepth) {
    return false;
  }
  GraphRecorder rec(backend_, graph, io_tail);
  if (in.n_ufg_ov > 0 && in.d_ufg_ovs != nullptr) {
    const std::int32_t nov32 = in.n_ufg_ov;
    rec.add_kernel(clock_kernels_.ufg_restrict, Dim3{static_cast<std::uint32_t>(in.n_ufg_ov), 1, 1},
                   Dim3{256, 1, 1}, 0u, in.d_ufg_ovs, nov32);
  }
  const std::int32_t lvl32 = in.level;
  rec.add_kernel(clock_kernels_.ufg_fin, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, in.d_state, lvl32);
  io_tail = rec.last();
  return rec.ok();
}

}  // namespace enzo::graph
