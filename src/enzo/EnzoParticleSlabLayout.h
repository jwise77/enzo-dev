/***********************************************************************
/
/  SINGLE-SOURCE 128B-ALIGNED PARTICLE SLAB LAYOUT (HOST & DEVICE)
/
/  PURPOSE:
/    Centralizes the contiguous byte-offset layout of grid::ParticleSlab_
/    and target-offloadable per-particle 3D copy kernels shared between
/    Grid_SlabManagement.C and Grid_DepositParticlePositions.C.
/
************************************************************************/

#ifndef ENZO_PARTICLE_SLAB_LAYOUT_H_
#define ENZO_PARTICLE_SLAB_LAYOUT_H_

#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::slab {

ENZO_BEGIN_DECLARE_TARGET

struct ParticleSlabLayout {
  std::size_t pos_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t vel_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t mass_off = 0;
  std::size_t num_off = 0;
  std::size_t type_off = 0;
  std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {0};
  std::size_t total_bytes = 0;
  Eint rank = 0;
  Eint num_attrs = 0;

  static inline ParticleSlabLayout compute(Eint capacity, Eint grid_rank,
                                           Eint num_attributes) noexcept {
    ParticleSlabLayout lay{};
    if (capacity <= 0) {
      return lay;
    }
    const Eint r = (grid_rank > MAX_DIMENSION) ? MAX_DIMENSION : grid_rank;
    const Eint na = (num_attributes > MAX_NUMBER_OF_PARTICLE_ATTRIBUTES)
                        ? MAX_NUMBER_OF_PARTICLE_ATTRIBUTES
                        : num_attributes;
    lay.rank = r;
    lay.num_attrs = na;

    const std::size_t cap = static_cast<std::size_t>(capacity);
    const std::size_t pos_bytes = enzo::target::align_up_bytes(cap * sizeof(FLOAT));
    const std::size_t real_bytes = enzo::target::align_up_bytes(cap * sizeof(Real));
    const std::size_t pint_bytes = enzo::target::align_up_bytes(cap * sizeof(PINT));
    const std::size_t eint_bytes = enzo::target::align_up_bytes(cap * sizeof(Eint));

    std::size_t off = 0;
    for (Eint d = 0; d < r; ++d) {
      lay.pos_off[d] = off;
      off += pos_bytes;
    }
    for (Eint d = 0; d < r; ++d) {
      lay.vel_off[d] = off;
      off += real_bytes;
    }
    lay.mass_off = off;
    off += real_bytes;
    lay.num_off = off;
    off += pint_bytes;
    lay.type_off = off;
    off += eint_bytes;
    for (Eint a = 0; a < na; ++a) {
      lay.attr_off[a] = off;
      off += real_bytes;
    }
    lay.total_bytes = off;
    return lay;
  }
};

inline void copy_one_particle_3d(const std::uint8_t *src_slab, Eint src_cap, Eint src_idx,
                                 std::uint8_t *dst_slab, Eint dst_cap, Eint dst_idx, Eint nattr,
                                 Real mass_scale, bool apply_scale) noexcept {
  const ParticleSlabLayout sl = ParticleSlabLayout::compute(src_cap, 3, nattr);
  const ParticleSlabLayout dl = ParticleSlabLayout::compute(dst_cap, 3, nattr);

  for (Eint d = 0; d < 3; ++d) {
    reinterpret_cast<FLOAT *>(dst_slab + dl.pos_off[d])[dst_idx] =
        reinterpret_cast<const FLOAT *>(src_slab + sl.pos_off[d])[src_idx];
    reinterpret_cast<Real *>(dst_slab + dl.vel_off[d])[dst_idx] =
        reinterpret_cast<const Real *>(src_slab + sl.vel_off[d])[src_idx];
  }
  const Real m_val = reinterpret_cast<const Real *>(src_slab + sl.mass_off)[src_idx];
  reinterpret_cast<Real *>(dst_slab + dl.mass_off)[dst_idx] =
      apply_scale ? (m_val * mass_scale) : m_val;
  reinterpret_cast<PINT *>(dst_slab + dl.num_off)[dst_idx] =
      reinterpret_cast<const PINT *>(src_slab + sl.num_off)[src_idx];
  reinterpret_cast<Eint *>(dst_slab + dl.type_off)[dst_idx] =
      reinterpret_cast<const Eint *>(src_slab + sl.type_off)[src_idx];
  for (Eint a = 0; a < dl.num_attrs; ++a) {
    reinterpret_cast<Real *>(dst_slab + dl.attr_off[a])[dst_idx] =
        reinterpret_cast<const Real *>(src_slab + sl.attr_off[a])[src_idx];
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::slab

#endif  // ENZO_PARTICLE_SLAB_LAYOUT_H_
