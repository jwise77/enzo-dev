/***********************************************************************
/
/  COALESCED CROSS-RANK 3D GRAVITY SUB-BOX HELPERS
/
/  PURPOSE:
/    Lightweight internal POD descriptors for batched cross-rank packing
/    and atomic/overwrite unpacking of GravitatingMassField,
/    GravitatingMassFieldParticles, and PotentialField sub-boxes during
/    multi-rank GPU PrepareDensityField stages.
/
/  NOTE:
/    Not included from Grid.h or global_data.h (header-firewall safe).
/
************************************************************************/

#ifndef ENZO_GRAV_XRANK_H_
#define ENZO_GRAV_XRANK_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoTypes.h"

namespace enzo::grav_xrank {

struct PeerSpan {
  int peer = 0;
  std::size_t offset = 0;
  std::size_t count = 0;
};

struct SubBoxPackDesc {
  const Real *d_src = nullptr;
  int odim0 = 1;
  int odim1 = 1;
  int so0 = 0;
  int so1 = 0;
  int so2 = 0;
  int d0 = 0;
  int d1 = 0;
  int d2 = 0;
  int plane = 1;
  int total = 0;
  std::size_t buf_off = 0;
};

struct SubBoxAddDesc {
  Real *d_dst = nullptr;
  const Real *d_src = nullptr;
  int td0 = 1;
  int td1 = 1;
  int s0 = 0;
  int s1 = 0;
  int s2 = 0;
  int d0 = 0;
  int d1 = 0;
  int d2 = 0;
  int plane = 1;
  int total = 0;
  std::size_t buf_off = 0;
};

}  // namespace enzo::grav_xrank

#endif  // ENZO_GRAV_XRANK_H_
