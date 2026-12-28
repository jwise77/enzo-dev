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
#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(512, 1)
#endif
ENZO_GRAPH_GLOBAL void enzo_mg_light_patches(ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                             std::int32_t outer_it, std::int32_t n_launch,
                                             std::int32_t use_shell_list, std::int32_t scr_stride) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= n_launch) {
    return;
  }
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  const int p =
      (use_shell_list != 0) ? d_ctrl->light_shell_patches[bid] : d_ctrl->light_patches[bid];
  if (outer_it >= 1 && d_ctrl->descs[p].active == 0) {
    return;
  }
  enzo::grav::mg_light_patch_team_body(d_ctrl, p, bid, lid, bdim, outer_it, scr_stride);
  enzo::grav::mg_team_sync();
  if (lid == 0) {
    d_ctrl->descs[p].active = 0;
  }
}

// Copies or averages overlapping sibling/self potential boundary shells between
// Schwarz multigrid iterations (CoherentL2=false since the GPU command graph barrier
// guarantees full L2 visibility between enzo_mg_light_patches and enzo_mg_pot_shell_copy).
ENZO_GRAPH_GLOBAL void enzo_mg_pot_shell_copy(ENZO_GRAPH_CPTR(enzo::grav::PotDestDesc) d_pot_dests,
                                              ENZO_GRAPH_CPTR(enzo::grav::PotOverlapDesc)
                                                  d_pot_overlaps,
                                              ENZO_GRAPH_CPTR(enzo::grav::PotShellTile)
                                                  d_shell_tiles,
                                              ENZO_GRAPH_PTR(enzo::grav::MGPersistentCtrl) d_ctrl,
                                              ENZO_GRAPH_CPTR(std::int32_t) d_dest_to_patch,
                                              std::int32_t n_tiles, std::int32_t do_avg) {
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
        }
      }
    }
  }
}

#endif  // ENZO_GRAPH_KERNELS_MG_IMPL_H_
