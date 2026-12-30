/***********************************************************************
/
/  SHARED GPU GRAPH KERNEL WRAPPERS FOR 3D MULTIGRID SELF-GRAVITY
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points calling single-source helpers
/    from `graph/MgDeviceKernels.h` and `PotentialBatchTypes.h`.
/    Included by:
/      - `EnzoGraphKernels_MG.clcpp` (Intel Level Zero SPIR-V)
/      - `EnzoGraphKernels_MG.cu`    (NVIDIA CUDA / AMD HIP)
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_MG_IMPL_H_
#define ENZO_GRAPH_KERNELS_MG_IMPL_H_

#include "graph/EnzoGraphKernelCompat.h"
#include "graph/MgDeviceKernels.h"

// Executes all V-cycles (plus optional fused RHS scaling on outer_it == 0) for
// each light patch using 1 workgroup per patch (L1-resident, zero cross-SM spinlock).
// When `outer_it < 0`, reads the live Schwarz iteration index from `d_ctrl->any_shell_changed[1]`
// (used inside Tier A CUDA 12.4+ WHILE graphs).
#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(1024, 1)
#endif
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                             std::int32_t outer_it, std::int32_t n_launch,
                                             std::int32_t use_shell_list, std::int32_t scr_stride) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_launch) {
    return;
  }
  const std::int32_t eff_it = (outer_it < 0) ? d_ctrl->any_shell_changed[1] : outer_it;
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  const int p =
      (use_shell_list != 0) ? d_ctrl->light_shell_patches[bid] : d_ctrl->light_patches[bid];
  if (eff_it >= 1 && d_ctrl->descs[p].active == 0) {
    return;
  }
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  __shared__ enzo::Real sh_red[64];
  enzo::grav::mg_light_patch_team_body<true>(d_ctrl, p, bid, lid, bdim, eff_it, scr_stride,
                                             enzo::Real(1.0), sh_red, sh_red + 32);
#else
  enzo::grav::mg_light_patch_team_body<true>(d_ctrl, p, bid, lid, bdim, eff_it, scr_stride);
#endif
  enzo::grav::mg_team_sync();
  if (lid == 0) {
    d_ctrl->descs[p].active = 0;
  }
}

// Copies or averages overlapping sibling/self potential boundary shells between
// Schwarz multigrid iterations (CoherentL2=false since the GPU command graph barrier
// guarantees full L2 visibility between enzo_mg_light_patches and enzo_mg_pot_shell_copy).
// When `do_avg < 0`, behaves as `do_avg = true` with `skip_final_shell_copy` honoring
// `d_ctrl->any_shell_changed[1] + 1 >= d_ctrl->num_pot_iters`.
ENZO_GRAPH_GLOBAL void enzo_mg_pot_shell_copy(ENZO_GRAPH_CPTR(enzo::grav::PotDestDesc) d_pot_dests,
                                              ENZO_GRAPH_CPTR(enzo::grav::PotOverlapDesc)
                                                  d_pot_overlaps,
                                              ENZO_GRAPH_CPTR(enzo::grav::PotShellTile)
                                                  d_shell_tiles,
                                              ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                              ENZO_GRAPH_CPTR(std::int32_t) d_dest_to_patch,
                                              std::int32_t n_tiles, std::int32_t do_avg) {
  if (do_avg < 0 && d_ctrl != nullptr &&
      d_ctrl->any_shell_changed[1] + 1 >= d_ctrl->num_pot_iters) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const enzo::grav::PotShellTile tile = d_shell_tiles[bid];
  const enzo::grav::PotDestDesc dd = d_pot_dests[tile.dest_idx];
  const int sh = tile.start_sh + ENZO_GRAPH_LID_X();
  if (sh < dd.n_shell) {
    if (enzo::grav::apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true,
                                                         do_avg != 0)) {
      if (d_ctrl != nullptr && d_dest_to_patch != nullptr) {
        const int p = d_dest_to_patch[tile.dest_idx];
        if (p >= 0) {
          d_ctrl->descs[p].active = 1;
          d_ctrl->any_shell_changed[0] = 1;
        }
      }
    }
  }
}

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
#if defined(CUDART_VERSION) && (CUDART_VERSION >= 12040) && !defined(ENZO_GPU_GRAPH_NO_RDC)
// Tier A (NVIDIA CUDA 12.4+) 1-thread Schwarz early-exit controller driving
// `CU_GRAPH_COND_TYPE_WHILE`. Advances `any_shell_changed[1]` (`outer_it`) and
// halts immediately once no boundary shell cell changed or `num_pot_iters` reached.
ENZO_GRAPH_GLOBAL void enzo_mg_schwarz_ctrl_cond(enzo::grav::MGPersistentCtrl *d_ctrl,
                                                 unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const int next_it = d_ctrl->any_shell_changed[1] + 1;
  d_ctrl->any_shell_changed[1] = next_it;
  const unsigned int cont =
      (d_ctrl->any_shell_changed[0] != 0 && next_it < d_ctrl->num_pot_iters) ? 1u : 0u;
  d_ctrl->any_shell_changed[0] = 0;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), cont);
}
#endif

// Zeroes unconverged and any_shell_changed[0..1] through the fixed-address live binding
// so bucketed Tier A WHILE graphs never bake per-entry MGPersistentCtrl device addresses.
ENZO_GRAPH_GLOBAL void enzo_mg_zero_flags_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  if (d_ctrl == nullptr) {
    return;
  }
  d_ctrl->unconverged = 0;
  d_ctrl->any_shell_changed[0] = 0;
  d_ctrl->any_shell_changed[1] = 0;
  d_ctrl->work_idx[0] = 0;
  d_ctrl->work_idx[1] = 0;
}

template <bool AllowWavefront>
[[gnu::always_inline]] __device__ inline void mg_light_patches_ind_body(
    const enzo::grav::MgGraphLiveBind *d_bind, std::int32_t outer_it, std::int32_t use_shell_list,
    std::int32_t scr_stride, enzo::Real *sh_red) noexcept {
  if (d_bind->use_persistent != 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  const std::int32_t n_launch =
      (use_shell_list != 0) ? d_bind->num_light_shell : d_bind->num_light;
  if (bid >= n_launch) {
    return;
  }
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  const std::int32_t eff_it = (outer_it < 0) ? d_ctrl->any_shell_changed[1] : outer_it;
  if (eff_it >= d_ctrl->num_pot_iters) {
    return;
  }
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  const int p =
      (use_shell_list != 0) ? d_ctrl->light_shell_patches[bid] : d_ctrl->light_patches[bid];
  if (eff_it >= 1 && d_ctrl->descs[p].active == 0) {
    return;
  }
  enzo::grav::mg_light_patch_team_body<AllowWavefront>(
      d_ctrl, p, bid, lid, bdim, eff_it, scr_stride, enzo::Real(1.0), sh_red, sh_red + 32);
  enzo::grav::mg_team_sync();
  if (lid == 0) {
    d_ctrl->descs[p].active = 0;
  }
}

// Indirect 1-block-per-patch light-patch Schwarz solver reading live entry pointers and
// counts from `d_bind` (bucket gridDim.x >= num_light, so zero grid-stride loop / zero spill).
__launch_bounds__(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t outer_it,
    std::int32_t use_shell_list, std::int32_t scr_stride) {
  __shared__ enzo::Real sh_red[64];
  mg_light_patches_ind_body<true>(d_bind, outer_it, use_shell_list, scr_stride, sh_red);
}

// Zero-wavefront small-patch (< 131072 cells) specialization eliminating dead wavefront
// register pressure / stack spills (STACK 96 -> 40) with on-chip shared-memory reduction.
__launch_bounds__(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches_ind_1024_nowf(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t outer_it,
    std::int32_t use_shell_list, std::int32_t scr_stride) {
  __shared__ enzo::Real sh_red[64];
  mg_light_patches_ind_body<false>(d_bind, outer_it, use_shell_list, scr_stride, sh_red);
}

// Indirect 1-block-per-tile potential boundary shell copy/average kernel reading live pointers
// and tile count from `d_bind`. `is_while_pass == 0` -> iter 0 (do_avg=false);
// `is_while_pass != 0` -> iter >= 1 (do_avg=true, honoring `d_bind->skip_final_shell_copy`).
ENZO_GRAPH_GLOBAL void enzo_mg_pot_shell_copy_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t is_while_pass) {
  if (d_bind->use_persistent != 0) {
    return;
  }
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  if (is_while_pass != 0 && d_ctrl != nullptr &&
      d_ctrl->any_shell_changed[1] >= d_ctrl->num_pot_iters) {
    return;
  }
  if (is_while_pass != 0 && d_bind->skip_final_shell_copy != 0 && d_ctrl != nullptr &&
      d_ctrl->any_shell_changed[1] + 1 >= d_ctrl->num_pot_iters) {
    return;
  }
  const std::int32_t n_tiles = d_bind->num_shell_tiles;
  const std::int32_t gdim = ENZO_GRAPH_GDIM_X();
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  for (std::int32_t bid = ENZO_GRAPH_BID_X(); bid < n_tiles; bid += gdim) {
    const enzo::grav::PotShellTile tile = d_bind->d_shell_tiles[bid];
    const enzo::grav::PotDestDesc dd = d_bind->d_pot_dests[tile.dest_idx];
    const int sh = tile.start_sh + lid;
    if (sh < dd.n_shell) {
      if (enzo::grav::apply_pot_boundary_shell_cell<false>(dd, d_bind->d_pot_overlaps, sh, true,
                                                           is_while_pass != 0)) {
        if (d_ctrl != nullptr && d_bind->d_dest_to_patch != nullptr) {
          const int p = d_bind->d_dest_to_patch[tile.dest_idx];
          if (p >= 0) {
            d_ctrl->descs[p].active = 1;
            d_ctrl->any_shell_changed[0] = 1;
          }
        }
      }
    }
  }
}

// Non-RDC 1-thread Schwarz iteration advancer for unrolled host-free MG loops
// (avoids depth-3 nested WHILE while early-exiting converged iterations in 1 check).
ENZO_GRAPH_GLOBAL void enzo_mg_step_iter_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind) {
  if (ENZO_GRAPH_GID_X() != 0 || d_bind->use_persistent != 0) {
    return;
  }
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  if (d_ctrl == nullptr || d_ctrl->any_shell_changed[1] >= d_ctrl->num_pot_iters) {
    return;
  }
  const int next_it = d_ctrl->any_shell_changed[1] + 1;
  d_ctrl->any_shell_changed[1] =
      (d_ctrl->any_shell_changed[0] != 0) ? next_it : d_ctrl->num_pot_iters;
  d_ctrl->any_shell_changed[0] = 0;
}

#if defined(CUDART_VERSION) && (CUDART_VERSION >= 12040) && !defined(ENZO_GPU_GRAPH_NO_RDC)
ENZO_GRAPH_GLOBAL void enzo_mg_schwarz_ctrl_cond_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  const int next_it = d_ctrl->any_shell_changed[1] + 1;
  d_ctrl->any_shell_changed[1] = next_it;
  const unsigned int cont =
      (d_ctrl->any_shell_changed[0] != 0 && next_it < d_ctrl->num_pot_iters) ? 1u : 0u;
  d_ctrl->any_shell_changed[0] = 0;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), cont);
}
#endif

// Persistent single-launch cooperative Schwarz multigrid solver (L1..L5) executing
// directly on CudaGraphBackend::stream_ with on-chip shared-memory reductions and
// shared-memory work-stealing index (zero OpenMP offload overhead or cross-stream sync).
template <bool AllowWavefront>
[[gnu::always_inline]] __device__ inline void mg_persistent_schwarz_body(
    enzo::grav::MGPersistentCtrl *d_ctrl, std::int32_t n_persist, std::int32_t outer_launches,
    std::int32_t skip_last_shell, std::int32_t light_tpb_stride, enzo::Real rhs_scale_mult,
    enzo::Real *sh_red, int &sh_cur_k) noexcept {
  const int actual_nth = ENZO_GRAPH_BDIM_X();
  const int team_id = ENZO_GRAPH_BID_X();
  const int tid = ENZO_GRAPH_LID_X();
  if (team_id >= n_persist) {
    return;
  }
  const int beg = d_ctrl->persist_beg[team_id];
  const int sh_end = d_ctrl->persist_shell_end[team_id];
  const int all_end = d_ctrl->persist_all_end[team_id];
  int epoch = enzo::device::load_coherent(&d_ctrl->barrier.bar_epoch);
#pragma clang loop unroll(disable)
  for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
    const int slot = outer_it & 1;
    const bool has_post_barrier = (skip_last_shell == 0 || outer_it + 1 < outer_launches);
    const int active_steal = (outer_it == 0) ? d_ctrl->num_light : d_ctrl->num_light_shell;
    const bool do_steal = (active_steal > n_persist);
    const int *plist = (outer_it == 0) ? d_ctrl->light_patches : d_ctrl->light_shell_patches;
    const int end_k = (outer_it == 0) ? all_end : sh_end;
    int static_k = beg;
#pragma clang loop unroll(disable)
    for (;;) {
      int p = -1;
      if (do_steal) {
        if (tid == 0) {
          sh_cur_k = enzo::device::atomic_fetch_add_i32(&d_ctrl->work_idx[slot], 1);
        }
        enzo::grav::mg_team_sync();
        const int k = sh_cur_k;
        if (k >= active_steal) {
          break;
        }
        p = plist[k];
      } else {
        if (static_k >= end_k) {
          break;
        }
        p = d_ctrl->persist_patches[static_k++];
      }
      if (outer_it >= 1 && d_ctrl->descs[p].active == 0) {
        continue;
      }
      enzo::grav::mg_light_patch_team_body<AllowWavefront>(
          d_ctrl, p, team_id, tid, actual_nth, outer_it, light_tpb_stride, rhs_scale_mult, sh_red,
          sh_red + 32);
      enzo::grav::mg_team_sync();
    }
    if (has_post_barrier) {
      enzo::grav::mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
      if (team_id == 0 && tid == 0) {
        enzo::device::store_coherent(&d_ctrl->any_shell_changed[slot ^ 1], 0);
        enzo::device::store_coherent(&d_ctrl->work_idx[slot], 0);
      }
      bool team_shell_ch = false;
#pragma clang loop unroll(disable)
      for (int k = beg; k < sh_end; ++k) {
        const int p = d_ctrl->persist_patches[k];
        if (tid == 0) {
          d_ctrl->descs[p].active = 0;
        }
        enzo::grav::mg_team_sync();
        const int didx = d_ctrl->descs[p].pot_dest_idx;
        bool patch_ch = false;
        if (didx >= 0) {
          const enzo::grav::PotDestDesc &dd = d_ctrl->pot_dests[didx];
          const int nsh = dd.n_shell;
          for (int sh = tid; sh < nsh; sh += actual_nth) {
            if (enzo::grav::apply_pot_boundary_shell_cell<true>(dd, d_ctrl->pot_overlaps, sh, true,
                                                                outer_it > 0)) {
              patch_ch = true;
            }
          }
        }
        if (patch_ch) {
          d_ctrl->descs[p].active = 1;
          team_shell_ch = true;
        }
        enzo::grav::mg_team_sync();
      }
      if (team_shell_ch) {
        enzo::device::store_coherent(&d_ctrl->any_shell_changed[slot], 1);
      }
      if (outer_it + 1 < outer_launches) {
        enzo::grav::mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
        if (outer_it >= 1 && enzo::device::load_coherent(&d_ctrl->any_shell_changed[slot]) == 0) {
          break;
        }
      }
    } else if (do_steal) {
      enzo::grav::mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
      if (team_id == 0 && tid == 0) {
        enzo::device::store_coherent(&d_ctrl->work_idx[slot], 0);
      }
    }
  }
}

__launch_bounds__(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024(
    ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl, std::int32_t n_persist,
    std::int32_t outer_launches, std::int32_t skip_last_shell, std::int32_t light_tpb_stride,
    enzo::Real rhs_scale_mult) {
  __shared__ enzo::Real sh_red[64];
  __shared__ int sh_cur_k;
  mg_persistent_schwarz_body<true>(d_ctrl, n_persist, outer_launches, skip_last_shell,
                                   light_tpb_stride, rhs_scale_mult, sh_red, sh_cur_k);
}

__launch_bounds__(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_nowf(
    ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl, std::int32_t n_persist,
    std::int32_t outer_launches, std::int32_t skip_last_shell, std::int32_t light_tpb_stride,
    enzo::Real rhs_scale_mult) {
  __shared__ enzo::Real sh_red[64];
  __shared__ int sh_cur_k;
  mg_persistent_schwarz_body<false>(d_ctrl, n_persist, outer_launches, skip_last_shell,
                                    light_tpb_stride, rhs_scale_mult, sh_red, sh_cur_k);
}

// Indirect persistent cooperative Schwarz wrappers for SharedHfGraph / SharedHfWCycleGraph
// (unlocking L5 ~2881-grid host-free execution with zero duplicate pyramid VRAM).
__launch_bounds__(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t light_tpb_stride) {
  if (d_bind->use_persistent == 0 || d_bind->d_ctrl == nullptr || d_bind->n_persist <= 0) {
    return;
  }
  __shared__ enzo::Real sh_red[64];
  __shared__ int sh_cur_k;
  mg_persistent_schwarz_body<true>(d_bind->d_ctrl, d_bind->n_persist,
                                   d_bind->persist_outer_launches,
                                   d_bind->persist_skip_last_shell, light_tpb_stride,
                                   d_bind->rhs_scale_mult, sh_red, sh_cur_k);
}

__launch_bounds__(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_nowf_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t light_tpb_stride) {
  if (d_bind->use_persistent == 0 || d_bind->d_ctrl == nullptr || d_bind->n_persist <= 0) {
    return;
  }
  __shared__ enzo::Real sh_red[64];
  __shared__ int sh_cur_k;
  mg_persistent_schwarz_body<false>(d_bind->d_ctrl, d_bind->n_persist,
                                    d_bind->persist_outer_launches,
                                    d_bind->persist_skip_last_shell, light_tpb_stride,
                                    d_bind->rhs_scale_mult, sh_red, sh_cur_k);
}
#endif

#endif  // ENZO_GRAPH_KERNELS_MG_IMPL_H_
