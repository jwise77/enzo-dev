/***********************************************************************
/
/  SINGLE-LEVEL SUBCYCLE & UFG GPU COMMAND GRAPH BUILDER (PHASE 2)
/
/  PURPOSE:
/    Loads `enzo_clock_blob` (and optionally `enzo_ppm_blob`) and records
/    full single-level subcycle & UFG node chains onto any `GraphHandle`.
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
extern const unsigned char enzo_ppm_blob[];
extern const std::size_t enzo_ppm_blob_size;
}  // namespace blobs
#endif

namespace {

inline std::uint32_t ceil_div_u32(std::uint64_t n, std::uint32_t blk) noexcept {
  return static_cast<std::uint32_t>((n + static_cast<std::uint64_t>(blk) - 1ULL) /
                                    static_cast<std::uint64_t>(blk));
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
  if (!backend_->load_module(blobs::enzo_clock_blob, blobs::enzo_clock_blob_size, mod_clock_)) {
    shutdown();
    return false;
  }
  bool ok = true;
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_cfl_reduce_level", k_cfl_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_clock_update_level", k_clock_upd_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_copy_baryon_to_old", k_copy_old_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_compute_accel_level", k_accel_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_comoving_expand_level", k_comoving_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_advance_clock_level", k_adv_clock_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_ufg_restrict_level", k_ufg_restrict_);
  ok &= backend_->get_kernel(mod_clock_, "enzo_graph_ufg_finalize_level", k_ufg_fin_);
  if (!ok) {
    shutdown();
    return false;
  }

  if (load_ppm_module && blobs::enzo_ppm_blob_size > 0) {
    if (backend_->load_module(blobs::enzo_ppm_blob, blobs::enzo_ppm_blob_size, mod_ppm_)) {
      bool pok = true;
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_init_pressure", k_ppm_init_p_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage1a", k_ppm_s1a_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage1b", k_ppm_s1b_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage2_unif_clean", k_ppm_s2_unif_clean_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage2_unif_full", k_ppm_s2_unif_full_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage2_general", k_ppm_s2_gen_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage3_twoshock", k_ppm_s3_twoshock_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage3_hllc", k_ppm_s3_hllc_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage3_general", k_ppm_s3_gen_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_gate_fallback_indirect", k_ppm_gate_fb_ind_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage3b_fallback_direct", k_ppm_s3b_dir_);
      pok &=
          backend_->get_kernel(mod_ppm_, "enzo_ppm_stage3b_fallback_predicated", k_ppm_s3b_pred_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_clear_fb_flag", k_ppm_clr_fb_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage4_unif", k_ppm_s4_unif_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage5", k_ppm_s5_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage6", k_ppm_s6_);
      pok &= backend_->get_kernel(mod_ppm_, "enzo_ppm_stage7_subface", k_ppm_s7_);
      ppm_loaded_ = pok;
    }
  }
  ready_ = true;
  return true;
#endif
}

void LevelStepGraphBuilder::shutdown() noexcept {
  if (backend_ != nullptr) {
    auto dk = [&](KernelHandle &k) {
      if (k) {
        backend_->destroy_kernel(k);
        k = KernelHandle{};
      }
    };
    dk(k_cfl_);
    dk(k_clock_upd_);
    dk(k_copy_old_);
    dk(k_accel_);
    dk(k_comoving_);
    dk(k_adv_clock_);
    dk(k_ufg_restrict_);
    dk(k_ufg_fin_);
    dk(k_ppm_init_p_);
    dk(k_ppm_s1a_);
    dk(k_ppm_s1b_);
    dk(k_ppm_s2_unif_clean_);
    dk(k_ppm_s2_unif_full_);
    dk(k_ppm_s2_gen_);
    dk(k_ppm_s3_twoshock_);
    dk(k_ppm_s3_hllc_);
    dk(k_ppm_s3_gen_);
    dk(k_ppm_gate_fb_ind_);
    dk(k_ppm_s3b_dir_);
    dk(k_ppm_s3b_pred_);
    dk(k_ppm_clr_fb_);
    dk(k_ppm_s4_unif_);
    dk(k_ppm_s5_);
    dk(k_ppm_s6_);
    dk(k_ppm_s7_);
    if (mod_ppm_) {
      backend_->unload_module(mod_ppm_);
      mod_ppm_ = ModuleHandle{};
    }
    if (mod_clock_) {
      backend_->unload_module(mod_clock_);
      mod_clock_ = ModuleHandle{};
    }
  }
  backend_ = nullptr;
  ppm_loaded_ = false;
  ready_ = false;
}

bool LevelStepGraphBuilder::append_level_step_nodes(GraphHandle graph,
                                                    const LevelStepGraphInputs &in,
                                                    NodeHandle &io_tail) const {
  if (!ready_ || backend_ == nullptr || !graph || in.d_state == nullptr || in.d_grids == nullptr ||
      in.ng <= 0 || in.level < 0 || in.level >= kMaxGraphHierarchyDepth) {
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
    ok &= append_k(k_cfl_, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1}, Dim3{256, 1, 1}, args,
                   sizeof(args) / sizeof(args[0]));
  }

  // 2. Device clock, cosmology a(t)/da/dt, 1.05x dt snap, and ppm_ctrl[L] update.
  if (ok) {
    const KernelArg args[] = {
        KernelArg::from(in.d_state), KernelArg::from(in.d_cosmo), KernelArg::from(in.d_grid_dt),
        KernelArg::from(ng32),       KernelArg::from(lvl32),
    };
    ok &=
        append_k(k_clock_upd_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, args, sizeof(args) / sizeof(args[0]));
  }

  // 3. Batched CopyBaryonFieldToOldBaryonField.
  if (ok && in.enable_copy_old) {
    const KernelArg args[] = {KernelArg::from(in.d_grids), KernelArg::from(ng32)};
    ok &= append_k(k_copy_old_, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1}, Dim3{256, 1, 1},
                   args, 2);
  }

  // 4. Optional potential-gradient acceleration (`-grad(phi)`).
  if (ok && in.enable_accel) {
    const KernelArg args[] = {KernelArg::from(in.d_grids), KernelArg::from(ng32)};
    ok &=
        append_k(k_accel_, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1}, Dim3{256, 1, 1}, args, 2);
  }

  // 5. Optional full 3-axis PPM_DE sweep reading `&d_state->ppm_ctrl[level]` directly on GPU.
  if (ok && in.ppm.enabled && ppm_loaded_ && in.ppm.total_cells > 0) {
    const auto &p = in.ppm;
    const auto &bsp = p.base_sp;
    enzo::ppm::PpmStepControl *d_ppm_ctrl = &in.d_state->ppm_ctrl[in.level];
    const std::uint64_t tc_u64 = static_cast<std::uint64_t>(p.total_cells);
    const std::int32_t png32 = p.ng;

    // Kernel 0: initial pressure.
    {
      const std::int32_t prob32 = bsp.problem_type;
      const std::int32_t sg32 = bsp.self_gravity;
      const KernelArg args[] = {
          KernelArg::from(p.d_descs), KernelArg::from(p.d_offs), KernelArg::from(p.d_ws),
          KernelArg::from(png32),     KernelArg::from(tc_u64),   KernelArg::from(prob32),
          KernelArg::from(sg32),
      };
      ok &= append_k(k_ppm_init_p_, Dim3{ceil_div_u32(tc_u64, 256u), 1, 1}, Dim3{256, 1, 1}, args,
                     sizeof(args) / sizeof(args[0]));
    }

    for (int step = 0; ok && step < p.max_rank; ++step) {
      const int dir = (p.ixyz + step) % p.max_rank;
      if (!p.any_active_dir[dir]) {
        continue;
      }
      const std::int32_t dir32 = dir;
      const std::int32_t prune0 = (p.can_prune && step >= 1) ? p.ixyz : -1;
      const std::int32_t prune1 = (p.can_prune && step >= 2) ? ((p.ixyz + 1) % p.max_rank) : -1;
      const std::int32_t last_pr = (p.can_prune && step == p.max_rank - 1) ? 1 : 0;

      if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion != 0) {
        if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion == 2) {
          const KernelArg args[] = {
              KernelArg::from(p.d_descs), KernelArg::from(p.d_offs),    KernelArg::from(p.d_cw),
              KernelArg::from(p.d_ws),    KernelArg::from(p.d_base_sp), KernelArg::from(png32),
              KernelArg::from(tc_u64),    KernelArg::from(dir32),
          };
          ok &= append_k(k_ppm_s1a_, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1}, Dim3{128, 1, 1}, args,
                         sizeof(args) / sizeof(args[0]));
        }
        if (ok) {
          const KernelArg args[] = {
              KernelArg::from(p.d_descs), KernelArg::from(p.d_offs),    KernelArg::from(p.d_cw),
              KernelArg::from(p.d_ws),    KernelArg::from(p.d_base_sp), KernelArg::from(d_ppm_ctrl),
              KernelArg::from(png32),     KernelArg::from(tc_u64),      KernelArg::from(dir32),
          };
          ok &= append_k(k_ppm_s1b_, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1}, Dim3{128, 1, 1}, args,
                         sizeof(args) / sizeof(args[0]));
        }
      }

      if (ok && p.all_unif_dir[dir] && bsp.cons_rec == 0) {
        const std::int32_t nt2 = p.n_pad1_256[step];
        const KernelHandle k2 = (bsp.ppm_steepening == 0 && bsp.ppm_flattening == 0)
                                    ? k_ppm_s2_unif_clean_
                                    : k_ppm_s2_unif_full_;
        const KernelArg args[] = {
            KernelArg::from(p.d_descs),   KernelArg::from(p.d_pad1_256[step]),
            KernelArg::from(p.d_cw),      KernelArg::from(p.d_ws),
            KernelArg::from(p.d_base_sp), KernelArg::from(png32),
            KernelArg::from(nt2),         KernelArg::from(tc_u64),
            KernelArg::from(dir32),       KernelArg::from(prune0),
            KernelArg::from(prune1),
        };
        ok &= append_k(k2, Dim3{static_cast<std::uint32_t>(nt2), 1, 1}, Dim3{256, 1, 1}, args,
                       sizeof(args) / sizeof(args[0]));
      } else if (ok) {
        const KernelArg args[] = {
            KernelArg::from(p.d_descs), KernelArg::from(p.d_offs),    KernelArg::from(p.d_cw),
            KernelArg::from(p.d_ws),    KernelArg::from(p.d_base_sp), KernelArg::from(d_ppm_ctrl),
            KernelArg::from(png32),     KernelArg::from(tc_u64),      KernelArg::from(dir32),
        };
        ok &= append_k(k_ppm_s2_gen_, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1}, Dim3{128, 1, 1}, args,
                       sizeof(args) / sizeof(args[0]));
      }

      if (ok) {
        const std::int32_t nt3 = p.n_iface_128[step];
        const bool do_fb =
            (bsp.riemann_fallback != 0 && bsp.riemann_solver != enzo::ppm::kPpmRiemannHLL);
        const std::int32_t do_fb_i32 = do_fb ? 1 : 0;
        const KernelHandle k3 =
            (bsp.riemann_solver == enzo::ppm::kPpmRiemannTwoShock)
                ? k_ppm_s3_twoshock_
                : ((bsp.riemann_solver == enzo::ppm::kPpmRiemannHLLC) ? k_ppm_s3_hllc_
                                                                      : k_ppm_s3_gen_);
        const KernelArg args3[] = {
            KernelArg::from(p.d_descs),   KernelArg::from(p.d_iface_128[step]),
            KernelArg::from(p.d_cw),      KernelArg::from(p.d_ws),
            KernelArg::from(p.d_base_sp), KernelArg::from(d_ppm_ctrl),
            KernelArg::from(png32),       KernelArg::from(nt3),
            KernelArg::from(tc_u64),      KernelArg::from(dir32),
            KernelArg::from(prune0),      KernelArg::from(prune1),
            KernelArg::from(do_fb_i32),
        };
        ok &= append_k(k3, Dim3{static_cast<std::uint32_t>(nt3), 1, 1}, Dim3{128, 1, 1}, args3,
                       sizeof(args3) / sizeof(args3[0]));

        if (ok && do_fb && nt3 > 0) {
          const KernelArg args_fb[] = {
              KernelArg::from(p.d_descs),   KernelArg::from(p.d_iface_128[step]),
              KernelArg::from(p.d_cw),      KernelArg::from(p.d_ws),
              KernelArg::from(p.d_base_sp), KernelArg::from(d_ppm_ctrl),
              KernelArg::from(png32),       KernelArg::from(nt3),
              KernelArg::from(tc_u64),      KernelArg::from(dir32),
              KernelArg::from(prune0),      KernelArg::from(prune1),
          };
          if (backend_->supports_indirect_dispatch() && p.d_fb_gc != nullptr) {
            IndirectGroupCount *d_gc_step = p.d_fb_gc + step;
            const std::uint32_t nt3_u32 = static_cast<std::uint32_t>(nt3);
            const KernelArg gate_args[] = {KernelArg::from(d_ppm_ctrl), KernelArg::from(d_gc_step),
                                           KernelArg::from(nt3_u32)};
            ok &= append_k(k_ppm_gate_fb_ind_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, gate_args, 3);
            if (ok) {
              NodeHandle n_fb{};
              ok &= backend_->add_indirect_kernel_node(
                  graph, k_ppm_s3b_dir_, d_gc_step, Dim3{128, 1, 1}, 0, args_fb,
                  sizeof(args_fb) / sizeof(args_fb[0]), io_tail ? &io_tail : nullptr,
                  io_tail ? 1u : 0u, n_fb);
              io_tail = n_fb;
            }
          } else {
            ok &= append_k(k_ppm_s3b_pred_, Dim3{static_cast<std::uint32_t>(nt3), 1, 1},
                           Dim3{128, 1, 1}, args_fb, sizeof(args_fb) / sizeof(args_fb[0]));
            if (ok) {
              const KernelArg clr_args[] = {KernelArg::from(d_ppm_ctrl)};
              ok &= append_k(k_ppm_clr_fb_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, clr_args, 1);
            }
          }
        }
      }

      const Real *d_fused_col_f = nullptr;
      if (ok && p.max_ncolors > 0 && p.all_unif_dir[dir] && p.fuse_col_post) {
        Real *d_col_f =
            (p.d_col_ws != nullptr) ? p.d_col_ws : (p.d_ws + enzo::ppm::kWsP0 * p.total_cells);
        const std::int32_t nt4 = p.n_iface_256[step];
        const std::int32_t c0_i32 = 0;
        const std::int32_t nc_i32 = p.max_ncolors;
        const KernelArg args4[] = {
            KernelArg::from(p.d_descs),   KernelArg::from(p.d_iface_256[step]),
            KernelArg::from(p.d_cw),      KernelArg::from(p.d_colnum),
            KernelArg::from(p.d_ws),      KernelArg::from(d_col_f),
            KernelArg::from(p.d_base_sp), KernelArg::from(d_ppm_ctrl),
            KernelArg::from(png32),       KernelArg::from(nt4),
            KernelArg::from(tc_u64),      KernelArg::from(dir32),
            KernelArg::from(prune0),      KernelArg::from(prune1),
            KernelArg::from(c0_i32),      KernelArg::from(nc_i32),
        };
        ok &= append_k(k_ppm_s4_unif_, Dim3{static_cast<std::uint32_t>(nt4), 1, 1}, Dim3{256, 1, 1},
                       args4, sizeof(args4) / sizeof(args4[0]));
        d_fused_col_f = d_col_f;
      }

      if (ok) {
        const std::int32_t nt5 = p.n_s5_128[step];
        const KernelArg args5[] = {
            KernelArg::from(p.d_descs),   KernelArg::from(p.d_s5_128[step]),
            KernelArg::from(p.d_cw),      KernelArg::from(p.d_colnum),
            KernelArg::from(p.d_ws),      KernelArg::from(d_fused_col_f),
            KernelArg::from(p.d_base_sp), KernelArg::from(d_ppm_ctrl),
            KernelArg::from(png32),       KernelArg::from(nt5),
            KernelArg::from(tc_u64),      KernelArg::from(dir32),
            KernelArg::from(prune0),      KernelArg::from(prune1),
            KernelArg::from(last_pr),
        };
        ok &= append_k(k_ppm_s5_, Dim3{static_cast<std::uint32_t>(nt5), 1, 1}, Dim3{128, 1, 1},
                       args5, sizeof(args5) / sizeof(args5[0]));
      }

      if (ok && bsp.dual_energy == 1) {
        const std::int32_t nt6 = p.n_s6_256[step];
        const KernelArg args6[] = {
            KernelArg::from(p.d_descs), KernelArg::from(p.d_s6_256[step]),
            KernelArg::from(p.d_ws),    KernelArg::from(p.d_base_sp),
            KernelArg::from(png32),     KernelArg::from(nt6),
            KernelArg::from(tc_u64),    KernelArg::from(dir32),
            KernelArg::from(prune0),    KernelArg::from(prune1),
            KernelArg::from(last_pr),
        };
        ok &= append_k(k_ppm_s6_, Dim3{static_cast<std::uint32_t>(nt6), 1, 1}, Dim3{256, 1, 1},
                       args6, sizeof(args6) / sizeof(args6[0]));
      }

      if (ok && p.total_face_elems[dir] > 0 && p.subface_counts[dir] > 0) {
        const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(p.total_face_elems[dir]);
        const std::int32_t n_sf = p.subface_counts[dir];
        const KernelArg args7[] = {
            KernelArg::from(p.d_descs),
            KernelArg::from(p.d_colnum),
            KernelArg::from(p.d_ws),
            KernelArg::from(d_fused_col_f),
            KernelArg::from(p.d_subfaces[dir]),
            KernelArg::from(p.d_subface_offs[dir]),
            KernelArg::from(p.d_base_sp),
            KernelArg::from(n_sf),
            KernelArg::from(n_fe_u64),
            KernelArg::from(tc_u64),
            KernelArg::from(dir32),
        };
        ok &= append_k(k_ppm_s7_, Dim3{ceil_div_u32(n_fe_u64, 256u), 1, 1}, Dim3{256, 1, 1}, args7,
                       sizeof(args7) / sizeof(args7[0]));
      }
    }
  }

  // 6. Optional comoving Hubble expansion update.
  if (ok && in.enable_comoving) {
    const KernelArg args[] = {KernelArg::from(in.d_grids), KernelArg::from(in.d_state),
                              KernelArg::from(ng32), KernelArg::from(lvl32)};
    ok &= append_k(k_comoving_, Dim3{static_cast<std::uint32_t>(in.ng), 1, 1}, Dim3{256, 1, 1},
                   args, 4);
  }

  // 7. Advance level clock and cycle counters on device.
  if (ok) {
    const KernelArg args[] = {KernelArg::from(in.d_state), KernelArg::from(lvl32)};
    ok &= append_k(k_adv_clock_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, args, 2);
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
        graph, k_ufg_restrict_, Dim3{static_cast<std::uint32_t>(in.n_ufg_ov), 1, 1},
        Dim3{256, 1, 1}, 0, args, 2, io_tail ? &io_tail : nullptr, io_tail ? 1u : 0u, n_res);
    io_tail = n_res;
  }
  if (ok) {
    const std::int32_t lvl32 = in.level;
    const KernelArg args[] = {KernelArg::from(in.d_state), KernelArg::from(lvl32)};
    NodeHandle n_fin{};
    ok &= backend_->add_kernel_node(graph, k_ufg_fin_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0, args, 2,
                                    io_tail ? &io_tail : nullptr, io_tail ? 1u : 0u, n_fin);
    io_tail = n_fin;
  }
  return ok;
}

}  // namespace enzo::graph
