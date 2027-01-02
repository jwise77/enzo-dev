/***********************************************************************
/
/  INTERNAL SHARED HELPERS FOR RT LOAD-BALANCE OVERLAY (TIER-1 & TIER-2)
/
/  Private header shared only by RTLoadBalanceOverlay.C and
/  RTLoadBalanceOverlayTier2.C so Tier-1 and Tier-2 implementations
/  compile in parallel across separate translation units.
/
************************************************************************/

#ifndef ENZO_RT_LOAD_BALANCE_OVERLAY_INTERNAL_H_
#define ENZO_RT_LOAD_BALANCE_OVERLAY_INTERNAL_H_

#include <array>
#include <cstdint>

#include "rt/RTLoadBalanceOverlay.h"

namespace enzo::rt::detail {

struct ShmReplicaRedMeta {
  std::uint8_t ray_touched = 0;
  std::uint8_t kdiss_touched = 0;
  std::uint64_t ray_segments = 0;
};

#ifdef TRANSFER
void select_tier2_fields(const int *ft_arr, int nbf, std::array<int, kMaxTier2SlotCap> &out_abs_ft,
                         int &out_n_abs, std::array<int, kMaxTier2SlotCap> &out_acc_ft,
                         int &out_n_acc);

void get_grid_3d_layout(grid *g, int dims[3], int start_idx[3], int end_idx[3], int act_dims[3],
                        int &grid_size, int &act_cells);
#endif

}  // namespace enzo::rt::detail

#endif  // ENZO_RT_LOAD_BALANCE_OVERLAY_INTERNAL_H_
