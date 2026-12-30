/***********************************************************************
/
/  SHARED 30-BIT 3D MORTON (Z-ORDER) ENCODING & SPATIAL BINNING
/
/  PURPOSE:
/    Centralizes 10-bit-per-axis 3D Morton bit-interleaving used by both
/    particle rebinning (RankParticleRebin.C) and the hierarchy LBVH
/    (HierarchyAABBIndex.C), making bit-order conventions explicit:
/      - LSB-first (`encode_morton30_xyz_lsb`): x in bits 0,3,6,...,
/        y in bits 1,4,7,..., z in bits 2,5,8,...
/      - MSB-first (`encode_morton30_xyz_msb`): x in bits 2,5,8,...,
/        y in bits 1,4,7,..., z in bits 0,3,6,...
/
************************************************************************/

#ifndef ENZO_PARTICLES_MORTON_3D_H_
#define ENZO_PARTICLES_MORTON_3D_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstdint>
#endif

#include "EnzoTarget.h"

namespace enzo::particles {

// Host/device target region for branch-free, register-only 30-bit Morton bit-interleaving.
ENZO_BEGIN_DECLARE_TARGET

// Spreads the low 10 bits of `x` across bit positions 0, 3, 6, ..., 27 using five shift-mask
// stages (bits >= 10 are masked off). Pure scalar arithmetic with zero branches or tables,
// keeping host and OpenMP offload calls register-resident.
ENZO_HD inline std::uint32_t dilate_10_to_30(std::uint32_t x) noexcept {
  x &= 0x000003FFu;
  x = (x | (x << 16)) & 0x030000FFu;
  x = (x | (x << 8)) & 0x0300F00Fu;
  x = (x | (x << 4)) & 0x030C30C3u;
  x = (x | (x << 2)) & 0x09249249u;
  return x;
}

// LSB-first Morton code: x at bit 0, y at bit 1, z at bit 2 of each triplet.
// Used for intra-grid particle Z-order sorting in RankParticleRebin.
ENZO_HD inline std::uint32_t encode_morton30_xyz_lsb(std::uint32_t ix, std::uint32_t iy,
                                                     std::uint32_t iz) noexcept {
  return dilate_10_to_30(ix) | (dilate_10_to_30(iy) << 1u) | (dilate_10_to_30(iz) << 2u);
}

// MSB-first Morton code: x at bit 2, y at bit 1, z at bit 0 of each triplet.
// Used for hierarchy LBVH leaf sorting in HierarchyAABBIndex (matches standard
// Karras LBVH spatial splits along X, then Y, then Z at each octree level).
ENZO_HD inline std::uint32_t encode_morton30_xyz_msb(std::uint32_t ix, std::uint32_t iy,
                                                     std::uint32_t iz) noexcept {
  return (dilate_10_to_30(ix) << 2u) | (dilate_10_to_30(iy) << 1u) | dilate_10_to_30(iz);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_MORTON_3D_H_
