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
ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                             std::int32_t outer_it, std::int32_t n_launch,
                                             std::int32_t use_shell_list, std::int32_t scr_stride) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  const std::int32_t coop_off = (use_shell_list >> 4);
  const std::int32_t idx = coop_off + bid;
  if (idx >= n_launch) {
    return;
  }
  const std::int32_t eff_it = (outer_it < 0) ? d_ctrl->any_shell_changed[1] : outer_it;
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  const bool use_sh = ((use_shell_list & 1) != 0);
  const bool gate_active = ((use_shell_list & 2) == 0);
  const int p = use_sh ? d_ctrl->light_shell_patches[idx] : d_ctrl->light_patches[idx];
  if (gate_active && eff_it >= 1 && d_ctrl->descs[p].active == 0) {
    return;
  }
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  enzo::grav::mg_light_patch_team_body<true>(d_ctrl, p, idx, lid, bdim, eff_it, scr_stride,
                                             enzo::Real(1.0), sh_red, sh_red + 32);
#else
  enzo::grav::mg_light_patch_team_body<true>(d_ctrl, p, idx, lid, bdim, eff_it, scr_stride);
#endif
  if (gate_active) {
    enzo::grav::mg_team_sync();
    if (lid == 0) {
      d_ctrl->descs[p].active = 0;
    }
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches_nowf(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl)
                                                      d_ctrl,
                                                  std::int32_t outer_it, std::int32_t n_launch,
                                                  std::int32_t use_shell_list,
                                                  std::int32_t scr_stride) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  const std::int32_t coop_off = (use_shell_list >> 4);
  const std::int32_t idx = coop_off + bid;
  if (idx >= n_launch) {
    return;
  }
  const std::int32_t eff_it = (outer_it < 0) ? d_ctrl->any_shell_changed[1] : outer_it;
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  const bool use_sh = ((use_shell_list & 1) != 0);
  const bool gate_active = ((use_shell_list & 2) == 0);
  const int p = use_sh ? d_ctrl->light_shell_patches[idx] : d_ctrl->light_patches[idx];
  if (gate_active && eff_it >= 1 && d_ctrl->descs[p].active == 0) {
    return;
  }
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  enzo::grav::mg_light_patch_team_body<false>(d_ctrl, p, idx, lid, bdim, eff_it, scr_stride,
                                              enzo::Real(1.0), sh_red, sh_red + 32);
#else
  enzo::grav::mg_light_patch_team_body<false>(d_ctrl, p, idx, lid, bdim, eff_it, scr_stride);
#endif
  if (gate_active) {
    enzo::grav::mg_team_sync();
    if (lid == 0) {
      d_ctrl->descs[p].active = 0;
    }
  }
}

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
// Direct multi-SM cooperative straggler patch solver for L1-L5 hybrid/multi-rank solves.
ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_coop_patches(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                            std::int32_t outer_it, std::int32_t n_coop,
                                            std::int32_t use_shell_list, std::int32_t coop_k) {
  if (coop_k <= 1 || n_coop <= 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  const std::int32_t slot = bid / coop_k;
  if (slot >= n_coop || slot >= 16) {
    return;
  }
  const std::int32_t sub_id = bid - slot * coop_k;
  const std::int32_t eff_it = (outer_it < 0) ? d_ctrl->any_shell_changed[1] : outer_it;
  const bool use_sh = ((use_shell_list & 1) != 0);
  const bool gate_active = ((use_shell_list & 2) == 0);
  const std::int32_t patch_off = (use_shell_list >> 4);
  const int p = use_sh ? d_ctrl->light_shell_patches[patch_off + slot]
                       : d_ctrl->light_patches[patch_off + slot];
  if (gate_active && eff_it >= 1 && enzo::device::load_coherent(&d_ctrl->descs[p].active) == 0) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  enzo::grav::mg_coop_patch_body(d_ctrl, p, slot, sub_id, coop_k, lid, bdim, eff_it,
                                 enzo::Real(1.0), sh_red, sh_red + 32);
  if (gate_active && sub_id == 0 && lid == 0) {
    enzo::device::store_coherent(&d_ctrl->descs[p].active, 0);
  }
}
#endif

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
ENZO_GRAPH_GLOBAL void enzo_mg_zero_flags_ind(ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind) {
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
  for (int i = 0; i < 32; ++i) {
    d_ctrl->work_idx[i] = 0;
  }
}

template <bool AllowWavefront>
[[gnu::always_inline]] __device__ inline void mg_light_patches_ind_body(
    const enzo::grav::MgGraphLiveBind *d_bind, std::int32_t outer_it, std::int32_t use_shell_list,
    std::int32_t scr_stride, enzo::Real *sh_red) noexcept {
  if (d_bind->use_persistent != 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  const std::int32_t n_coop = (use_shell_list != 0) ? d_bind->num_coop_shell : d_bind->num_coop;
  const std::int32_t n_launch = (use_shell_list != 0) ? d_bind->num_light_shell : d_bind->num_light;
  const std::int32_t idx = n_coop + bid;
  if (idx >= n_launch) {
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
      (use_shell_list != 0) ? d_ctrl->light_shell_patches[idx] : d_ctrl->light_patches[idx];
  if (eff_it >= 1 && d_ctrl->descs[p].active == 0) {
    return;
  }
  enzo::grav::mg_light_patch_team_body<AllowWavefront>(
      d_ctrl, p, idx, lid, bdim, eff_it, scr_stride, enzo::Real(1.0), sh_red, sh_red + 32);
  enzo::grav::mg_team_sync();
  if (lid == 0) {
    d_ctrl->descs[p].active = 0;
  }
}

// Multi-SM cooperative straggler patch solver for the largest `num_coop` patches
// (`coop_k` co-resident blocks per patch, `num_coop * coop_k <= num_sms`).
ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_coop_patches_ind(ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind,
                                                std::int32_t outer_it,
                                                std::int32_t use_shell_list) {
  if (d_bind->use_persistent != 0) {
    return;
  }
  const std::int32_t coop_k = d_bind->coop_k;
  const std::int32_t n_coop = (use_shell_list != 0) ? d_bind->num_coop_shell : d_bind->num_coop;
  if (coop_k <= 1 || n_coop <= 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  const std::int32_t slot = bid / coop_k;
  if (slot >= n_coop || slot >= 16) {
    return;
  }
  const std::int32_t sub_id = bid - slot * coop_k;
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  const std::int32_t eff_it = (outer_it < 0) ? d_ctrl->any_shell_changed[1] : outer_it;
  if (eff_it >= d_ctrl->num_pot_iters) {
    return;
  }
  const int p =
      (use_shell_list != 0) ? d_ctrl->light_shell_patches[slot] : d_ctrl->light_patches[slot];
  if (eff_it >= 1 && enzo::device::load_coherent(&d_ctrl->descs[p].active) == 0) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  enzo::grav::mg_coop_patch_body(d_ctrl, p, slot, sub_id, coop_k, lid, bdim, eff_it,
                                 d_bind->rhs_scale_mult, sh_red, sh_red + 32);
  if (sub_id == 0 && lid == 0) {
    enzo::device::store_coherent(&d_ctrl->descs[p].active, 0);
  }
}

// Indirect 1-block-per-patch light-patch Schwarz solver reading live entry pointers and
// counts from `d_bind` (bucket gridDim.x >= num_light, so zero grid-stride loop / zero spill).
ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches_ind(ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind)
                                                     d_bind,
                                                 std::int32_t outer_it, std::int32_t use_shell_list,
                                                 std::int32_t scr_stride) {
  __shared__ enzo::Real sh_red[64];
  mg_light_patches_ind_body<true>(d_bind, outer_it, use_shell_list, scr_stride, sh_red);
}

// Zero-wavefront small-patch (< 131072 cells) specialization eliminating dead wavefront
// register pressure / stack spills (STACK 96 -> 40) with on-chip shared-memory reduction.
ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches_ind_1024_nowf(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t outer_it,
    std::int32_t use_shell_list, std::int32_t scr_stride) {
  __shared__ enzo::Real sh_red[64];
  mg_light_patches_ind_body<false>(d_bind, outer_it, use_shell_list, scr_stride, sh_red);
}

// Indirect 1-block-per-tile potential boundary shell copy/average kernel reading live pointers
// and tile count from `d_bind`. `is_while_pass == 0` -> iter 0 (do_avg=false);
// `is_while_pass != 0` -> iter >= 1 (do_avg=true, honoring `d_bind->skip_final_shell_copy`).
ENZO_GRAPH_GLOBAL void enzo_mg_pot_shell_copy_ind(ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind)
                                                      d_bind,
                                                  std::int32_t is_while_pass) {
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
ENZO_GRAPH_GLOBAL void enzo_mg_step_iter_ind(ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind) {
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
ENZO_GRAPH_GLOBAL void enzo_mg_schwarz_ctrl_cond_ind(ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind)
                                                         d_bind,
                                                     unsigned long long while_handle) {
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
      enzo::grav::mg_light_patch_team_body<AllowWavefront>(d_ctrl, p, team_id, tid, actual_nth,
                                                           outer_it, light_tpb_stride,
                                                           rhs_scale_mult, sh_red, sh_red + 32);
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

ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024(
    ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl, std::int32_t n_persist,
    std::int32_t outer_launches, std::int32_t skip_last_shell, std::int32_t light_tpb_stride,
    enzo::Real rhs_scale_mult) {
  __shared__ enzo::Real sh_red[64];
  __shared__ int sh_cur_k;
  mg_persistent_schwarz_body<true>(d_ctrl, n_persist, outer_launches, skip_last_shell,
                                   light_tpb_stride, rhs_scale_mult, sh_red, sh_cur_k);
}

ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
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
ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t light_tpb_stride) {
  if (d_bind->use_persistent != 1 || d_bind->d_ctrl == nullptr || d_bind->n_persist <= 0) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  ENZO_GRAPH_SHARED int sh_cur_k;
  mg_persistent_schwarz_body<true>(d_bind->d_ctrl, d_bind->n_persist,
                                   d_bind->persist_outer_launches, d_bind->persist_skip_last_shell,
                                   light_tpb_stride, d_bind->rhs_scale_mult, sh_red, sh_cur_k);
}

ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_nowf_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t light_tpb_stride) {
  if (d_bind->use_persistent != 1 || d_bind->d_ctrl == nullptr || d_bind->n_persist <= 0) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  ENZO_GRAPH_SHARED int sh_cur_k;
  mg_persistent_schwarz_body<false>(d_bind->d_ctrl, d_bind->n_persist,
                                    d_bind->persist_outer_launches, d_bind->persist_skip_last_shell,
                                    light_tpb_stride, d_bind->rhs_scale_mult, sh_red, sh_cur_k);
}

// Out-of-line boundary shell copy helper for static persistent Schwarz MG so
// `apply_pot_boundary_shell_cell<true>` does not bloat register pressure / stack spills
// inside `mg_light_patch_team_body<false>`.
#if defined(__clang__) || defined(__GNUC__)
__attribute__((noinline))
#endif
ENZO_HD void mg_static_shell_copy_noinline(enzo::grav::MGPersistentCtrl *d_ctrl, int p, int didx,
                                           int tid, int actual_nth, bool do_avg, int slot,
                                           int *sh_ch) noexcept {
  if (tid == 0) {
    d_ctrl->descs[p].active = 0;
    *sh_ch = 0;
  }
  enzo::grav::mg_team_sync();
  bool patch_ch = false;
  if (didx >= 0) {
    const enzo::grav::PotDestDesc &dd = d_ctrl->pot_dests[didx];
    const int nsh = dd.n_shell;
    for (int sh = tid; sh < nsh; sh += actual_nth) {
      if (enzo::grav::apply_pot_boundary_shell_cell<true>(dd, d_ctrl->pot_overlaps, sh, true,
                                                          do_avg)) {
        patch_ch = true;
      }
    }
  }
  if (patch_ch) {
    *sh_ch = 1;
  }
  enzo::grav::mg_team_sync();
  if (tid == 0 && *sh_ch != 0) {
    d_ctrl->descs[p].active = 1;
    enzo::device::store_coherent(&d_ctrl->any_shell_changed[slot], 1);
  }
}

// Ultra-low-latency 1-block-per-patch static co-resident persistent Schwarz solver
// (1024 TPB for full 32-warp/SM MLP on Hopper) for small fine-level batches.
ENZO_HD inline void mg_persistent_schwarz_static_nowf_body(
    enzo::grav::MGPersistentCtrl *d_ctrl, std::int32_t n_patches, std::int32_t outer_launches,
    std::int32_t skip_last_shell, std::int32_t light_tpb_stride, enzo::Real rhs_scale_mult,
    enzo::Real *sh_red, int &sh_ch) noexcept {
  const int actual_nth = ENZO_GRAPH_BDIM_X();
  const int team_id = ENZO_GRAPH_BID_X();
  const int tid = ENZO_GRAPH_LID_X();
  if (team_id >= n_patches) {
    return;
  }
  const int p = d_ctrl->light_patches[team_id];
  const int didx = d_ctrl->descs[p].pot_dest_idx;
  int epoch = enzo::device::load_coherent(&d_ctrl->barrier.bar_epoch);
  if (team_id == 0 && tid == 0) {
    d_ctrl->unconverged = 0;
    enzo::device::store_coherent(&d_ctrl->any_shell_changed[0], 0);
    enzo::device::store_coherent(&d_ctrl->any_shell_changed[1], 0);
  }
  if (tid == 0) {
    d_ctrl->descs[p].active = 1;
  }
  enzo::grav::mg_team_sync();
#if defined(__clang__)
#pragma clang loop unroll(disable)
#endif
  for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
    const int slot = outer_it & 1;
    const bool has_post_barrier = (skip_last_shell == 0 || outer_it + 1 < outer_launches);
    const bool run_patch = (outer_it == 0) || (didx >= 0 && d_ctrl->descs[p].active != 0);
    if (run_patch) {
      enzo::grav::mg_light_patch_team_body<false>(d_ctrl, p, team_id, tid, actual_nth, outer_it,
                                                  light_tpb_stride, rhs_scale_mult, sh_red,
                                                  sh_red + 32);
      enzo::grav::mg_team_sync();
    }
    if (has_post_barrier) {
      enzo::grav::mg_grid_barrier(d_ctrl, n_patches, tid, epoch);
      if (team_id == 0 && tid == 0) {
        enzo::device::store_coherent(&d_ctrl->any_shell_changed[slot ^ 1], 0);
      }
      mg_static_shell_copy_noinline(d_ctrl, p, didx, tid, actual_nth, outer_it > 0, slot, &sh_ch);
      if (outer_it + 1 < outer_launches) {
        enzo::grav::mg_grid_barrier(d_ctrl, n_patches, tid, epoch);
        if (enzo::device::load_coherent(&d_ctrl->any_shell_changed[slot]) == 0) {
          break;
        }
      }
    }
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_static_nowf(
    ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl, std::int32_t n_patches,
    std::int32_t outer_launches, std::int32_t skip_last_shell, std::int32_t light_tpb_stride,
    enzo::Real rhs_scale_mult) {
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  ENZO_GRAPH_SHARED int sh_ch;
  mg_persistent_schwarz_static_nowf_body(d_ctrl, n_patches, outer_launches, skip_last_shell,
                                         light_tpb_stride, rhs_scale_mult, sh_red, sh_ch);
}

ENZO_GRAPH_LAUNCH_BOUNDS(1024, 1)
ENZO_GRAPH_GLOBAL void enzo_mg_persistent_schwarz_1024_static_nowf_ind(
    ENZO_GRAPH_CPTR(enzo::grav::MgGraphLiveBind) d_bind, std::int32_t light_tpb_stride) {
  if (d_bind->use_persistent != 2 || d_bind->d_ctrl == nullptr || d_bind->n_persist <= 0) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real sh_red[64];
  ENZO_GRAPH_SHARED int sh_ch;
  mg_persistent_schwarz_static_nowf_body(
      d_bind->d_ctrl, d_bind->n_persist, d_bind->persist_outer_launches,
      d_bind->persist_skip_last_shell, light_tpb_stride, d_bind->rhs_scale_mult, sh_red, sh_ch);
}

// ---------------------------------------------------------------------------
// Native Async CUDA Heavy-Patch Multigrid Kernels (L1 hybrid heavy+light)
// ---------------------------------------------------------------------------
// Eliminates OpenMP target offload launches, cross-stream syncs, and global
// team_scr reduction traffic for giant L1 grids (>512K cells) on CudaGraphBackend::stream_.

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_rhs_scale(ENZO_GRAPH_CPTR(enzo::grav::MGRhsScaleDesc) d_rhs_scales,
                                 ENZO_GRAPH_CPTR(enzo::grav::MGWorkTile) d_tiles,
                                 std::int32_t n_tiles) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const enzo::grav::MGWorkTile tile = d_tiles[bid];
  const int cell = tile.start_idx + ENZO_GRAPH_LID_X();
  const enzo::grav::MGRhsScaleDesc sl = d_rhs_scales[tile.patch_idx];
  if (cell < static_cast<int>(sl.sz)) {
    sl.rhs[cell] = sl.gmf[cell] * sl.c;
  }
}

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_fine_relax(ENZO_GRAPH_CPTR(enzo::grav::MGDevicePatchDesc) d_descs,
                                  ENZO_GRAPH_CPTR(int) d_active,
                                  ENZO_GRAPH_CPTR(enzo::grav::MGWorkTile) d_tiles,
                                  std::int32_t n_tiles, std::int32_t dep, std::int32_t ipass,
                                  enzo::Real coef3) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const enzo::grav::MGWorkTile tile = d_tiles[bid];
  if (d_active[tile.patch_idx] == 0) {
    return;
  }
  const enzo::grav::MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
  const int c = tile.start_idx + ENZO_GRAPH_LID_X();
  if (c >= pd.nhalf[dep]) {
    return;
  }
  enzo::grav::mg_relax_gs_point_fdiv_3d<false>(pd, static_cast<int>(dep), static_cast<int>(ipass),
                                               c, coef3);
}

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_fine_defect(ENZO_GRAPH_CPTR(enzo::grav::MGDevicePatchDesc) d_descs,
                                   ENZO_GRAPH_CPTR(int) d_active,
                                   ENZO_GRAPH_CPTR(enzo::grav::MGWorkTile) d_tiles,
                                   std::int32_t n_tiles, std::int32_t dep) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const enzo::grav::MGWorkTile tile = d_tiles[bid];
  if (d_active[tile.patch_idx] == 0) {
    return;
  }
  const enzo::grav::MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
  const int idx = tile.start_idx + ENZO_GRAPH_LID_X();
  if (idx >= static_cast<int>(pd.size[dep])) {
    return;
  }
  enzo::grav::mg_defect_cell_fdiv_3d<false>(pd, static_cast<int>(dep), idx);
}

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_fine_restrict(ENZO_GRAPH_CPTR(enzo::grav::MGDevicePatchDesc) d_descs,
                                     ENZO_GRAPH_CPTR(int) d_active,
                                     ENZO_GRAPH_CPTR(enzo::grav::MGWorkTile) d_tiles,
                                     std::int32_t n_tiles, std::int32_t dep) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const enzo::grav::MGWorkTile tile = d_tiles[bid];
  if (d_active[tile.patch_idx] == 0) {
    return;
  }
  const enzo::grav::MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
  const int c = tile.start_idx + ENZO_GRAPH_LID_X();
  if (c >= static_cast<int>(pd.size[dep + 1])) {
    return;
  }
  enzo::grav::mg_restrict_cell_fdiv_3d<false>(pd, static_cast<int>(dep), c);
}

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_fine_prolong_add(ENZO_GRAPH_CPTR(enzo::grav::MGDevicePatchDesc) d_descs,
                                        ENZO_GRAPH_CPTR(int) d_active,
                                        ENZO_GRAPH_CPTR(enzo::grav::MGWorkTile) d_tiles,
                                        std::int32_t n_tiles, std::int32_t dep) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const enzo::grav::MGWorkTile tile = d_tiles[bid];
  if (d_active[tile.patch_idx] == 0) {
    return;
  }
  const enzo::grav::MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
  const int c = tile.start_idx + ENZO_GRAPH_LID_X();
  if (c >= static_cast<int>(pd.size[dep])) {
    return;
  }
  enzo::grav::mg_prolong_add_cell_fdiv_3d<false>(pd, static_cast<int>(dep), c);
}

__launch_bounds__(1024, 1) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_coarse_vcycle(ENZO_GRAPH_CPTR(enzo::grav::MGDevicePatchDesc) d_descs,
                                     ENZO_GRAPH_CPTR(int) d_active,
                                     ENZO_GRAPH_CPTR(int) d_heavy_patches, std::int32_t num_heavy) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= num_heavy) {
    return;
  }
  const int p = d_heavy_patches[bid];
  if (d_active[p] == 0) {
    return;
  }
  const enzo::grav::MGDevicePatchDesc &pd = d_descs[p];
  enzo::Real dummy_sq = enzo::Real(0.0);
  enzo::Real dummy_mn = enzo::Real(0.0);
  (void)enzo::grav::mg_team_sub_vcycle<false, false, false>(
      pd, static_cast<int>(pd.fine_bottom), true, ENZO_GRAPH_LID_X(), ENZO_GRAPH_BDIM_X(), dummy_sq,
      dummy_mn);
}

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_norm_part(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                 ENZO_GRAPH_CPTR(int) d_active, std::int32_t num_heavy,
                                 std::int32_t norm_tpp) {
  const std::int32_t team_id = ENZO_GRAPH_BID_X();
  const std::int32_t nteams = num_heavy * norm_tpp;
  if (team_id >= nteams) {
    return;
  }
  const int hp = static_cast<int>(team_id / norm_tpp);
  const int t = static_cast<int>(team_id - hp * norm_tpp);
  const int p = d_ctrl->heavy_patches[hp];
  if (d_active[p] == 0) {
    return;
  }
  const enzo::grav::MGDevicePatchDesc &pd = d_ctrl->descs[p];
  const std::uint32_t flo = d_ctrl->team_frac[t];
  const std::uint32_t fhi = d_ctrl->team_frac[t + 1];
  const int tid = ENZO_GRAPH_LID_X();
  const int bdim = ENZO_GRAPH_BDIM_X();
  enzo::Real loc_sq = enzo::Real(0.0);
  enzo::Real loc_mn = enzo::Real(0.0);
  enzo::grav::mg_norm_1d_slice<false>(pd, flo, fhi, tid, bdim, loc_sq, loc_mn);
  __shared__ enzo::Real sh_red[64];
  enzo::Real s_sq = enzo::Real(0.0);
  enzo::Real s_mn = enzo::Real(0.0);
  enzo::grav::mg_team_reduce_sq_mn(sh_red, sh_red + 32, loc_sq, loc_mn, tid, bdim, s_sq, s_mn);
  if (tid == 0) {
    enzo::Real *nm_part = d_ctrl->nm_part;
    nm_part[(2 * hp) * norm_tpp + t] = s_sq;
    nm_part[(2 * hp + 1) * norm_tpp + t] = s_mn;
  }
}

__launch_bounds__(256, 1) ENZO_GRAPH_GLOBAL
    void enzo_mg_heavy_norm_finalize(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                     ENZO_GRAPH_PTR(int) d_active, std::int32_t num_heavy,
                                     std::int32_t norm_tpp, ENZO_GRAPH_PTR(int) d_any_active_zc) {
  const int tid = ENZO_GRAPH_LID_X();
  const int bdim = ENZO_GRAPH_BDIM_X();
  __shared__ int sh_any;
  if (tid == 0) {
    sh_any = 0;
  }
  enzo::grav::mg_team_sync();
  int loc_any = 0;
  for (int hp = tid; hp < static_cast<int>(num_heavy); hp += bdim) {
    const int p = d_ctrl->heavy_patches[hp];
    if (d_active[p] == 0) {
      continue;
    }
    const enzo::grav::MGDevicePatchDesc &pd = d_ctrl->descs[p];
    const enzo::Real *sq_base = d_ctrl->nm_part + (2 * hp) * norm_tpp;
    const enzo::Real *mn_base = d_ctrl->nm_part + (2 * hp + 1) * norm_tpp;
    enzo::Real s_sq = enzo::Real(0.0);
    enzo::Real s_mn = enzo::Real(0.0);
    for (int t = 0; t < static_cast<int>(norm_tpp); ++t) {
      s_sq += sq_base[t];
      s_mn += mn_base[t];
    }
    d_ctrl->nm[2 * p] = s_sq;
    d_ctrl->nm[2 * p + 1] = s_mn;
    if (enzo::grav::mg_patch_converged(pd, s_sq, s_mn)) {
      d_active[p] = 0;
    } else {
      d_active[p] = 1;
      loc_any = 1;
    }
  }
  if (loc_any != 0) {
    sh_any = 1;
  }
  enzo::grav::mg_team_sync();
  if (tid == 0) {
    d_ctrl->any_active = sh_any;
    if (d_any_active_zc != nullptr) {
      *d_any_active_zc = sh_any;
    }
  }
}

__launch_bounds__(256, 4) ENZO_GRAPH_GLOBAL void enzo_mg_heavy_pot_shell_track(
    ENZO_GRAPH_CPTR(enzo::grav::PotDestDesc) d_pot_dests,
    ENZO_GRAPH_CPTR(enzo::grav::PotOverlapDesc) d_pot_overlaps,
    ENZO_GRAPH_CPTR(enzo::grav::PotShellTile) d_shell_tiles, ENZO_GRAPH_CPTR(int) d_dest_to_patch,
    ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl, ENZO_GRAPH_PTR(int) d_active,
    std::int32_t n_tiles, std::int32_t do_avg, std::int32_t track_active, std::int32_t heavy_thresh,
    std::int32_t reset_heavy, ENZO_GRAPH_PTR(int) d_shell_flags_zc) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_tiles) {
    return;
  }
  const int tid = ENZO_GRAPH_LID_X();
  __shared__ int sh_ch;
  __shared__ int sh_hch;
  if (tid == 0) {
    sh_ch = 0;
    sh_hch = 0;
  }
  enzo::grav::mg_team_sync();

  const enzo::grav::PotShellTile tile = d_shell_tiles[bid];
  const enzo::grav::PotDestDesc dd = d_pot_dests[tile.dest_idx];
  const int sh = tile.start_sh + tid;
  if (sh < dd.n_shell) {
    if (track_active != 0 && d_dest_to_patch != nullptr) {
      if (enzo::grav::apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true,
                                                           do_avg != 0)) {
        sh_ch = 1;
        const int p = d_dest_to_patch[tile.dest_idx];
        if (p >= 0) {
          d_ctrl->descs[p].active = 1;
          if (d_active != nullptr && d_ctrl->descs[p].size[0] > heavy_thresh &&
              d_ctrl->descs[p].fine_bottom > 0) {
            d_active[p] = 1;
            sh_hch = 1;
          }
        }
      }
    } else {
      enzo::grav::apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true, do_avg != 0);
    }
  }
  if (reset_heavy > 0) {
    const std::int32_t gid = bid * ENZO_GRAPH_BDIM_X() + tid;
    const std::int32_t stride = n_tiles * ENZO_GRAPH_BDIM_X();
    for (std::int32_t hp = gid; hp < reset_heavy; hp += stride) {
      const int p = d_ctrl->heavy_patches[hp];
      d_active[p] = (d_ctrl->descs[p].has_shell_overlap != 0) ? 1 : 0;
    }
  }
  enzo::grav::mg_team_sync();
  if (tid == 0 && track_active != 0) {
    // Deduplicate PCIe zero-copy atomics via L2 device-memory token (`track_active` = outer_it+1):
    // at most 2 blocks per Schwarz iteration touch `d_shell_flags_zc` instead of O(100K) blocks.
    int zc_mask = 0;
    if (sh_ch != 0 && d_ctrl->any_shell_changed[0] != track_active) {
      if (atomicExch(&d_ctrl->any_shell_changed[0], track_active) != track_active) {
        zc_mask |= 1;
      }
    }
    if (sh_hch != 0 && d_ctrl->any_shell_changed[1] != track_active) {
      if (atomicExch(&d_ctrl->any_shell_changed[1], track_active) != track_active) {
        zc_mask |= 2;
      }
    }
    if (zc_mask != 0 && d_shell_flags_zc != nullptr) {
      atomicOr(d_shell_flags_zc, zc_mask);
    }
  }
}
#endif

#endif  // ENZO_GRAPH_KERNELS_MG_IMPL_H_
