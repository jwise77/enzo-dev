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

// Host/device target region for 128B-aligned particle SoA slab layout and copy kernels.
ENZO_BEGIN_DECLARE_TARGET

struct ParticleSlabLayout {
  std::size_t pos_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t vel_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t mass_off = 0;
  std::size_t num_off = 0;
  std::size_t type_off = 0;
  std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {0};
  std::size_t total_bytes = 0;
  int rank = 0;
  int num_attrs = 0;

  // Computes 128B-aligned byte offsets and total slab size for `capacity` particles across
  // `grid_rank` dimensions and `num_attributes` attributes; safe for host and GPU targets.
  static inline ParticleSlabLayout compute(int capacity, int grid_rank,
                                           int num_attributes) noexcept {
    ParticleSlabLayout lay{};
    if (capacity <= 0) {
      return lay;
    }
    const int r = (grid_rank > MAX_DIMENSION) ? MAX_DIMENSION : grid_rank;
    const int na = (num_attributes > MAX_NUMBER_OF_PARTICLE_ATTRIBUTES)
                       ? MAX_NUMBER_OF_PARTICLE_ATTRIBUTES
                       : num_attributes;
    lay.rank = r;
    lay.num_attrs = na;

    const std::size_t cap = static_cast<std::size_t>(capacity);
    const std::size_t pos_bytes = enzo::target::align_up_bytes(cap * sizeof(FLOAT));
    const std::size_t real_bytes = enzo::target::align_up_bytes(cap * sizeof(Real));
    const std::size_t pint_bytes = enzo::target::align_up_bytes(cap * sizeof(PINT));
    const std::size_t eint_bytes = enzo::target::align_up_bytes(cap * sizeof(int));

    // Accumulate 128B-aligned byte offsets in SoA order: pos, vel, mass, num, type, attr.
    std::size_t off = 0;
    for (int d = 0; d < r; ++d) {
      lay.pos_off[d] = off;
      off += pos_bytes;
    }
    for (int d = 0; d < r; ++d) {
      lay.vel_off[d] = off;
      off += real_bytes;
    }
    lay.mass_off = off;
    off += real_bytes;
    lay.num_off = off;
    off += pint_bytes;
    lay.type_off = off;
    off += eint_bytes;
    for (int a = 0; a < na; ++a) {
      lay.attr_off[a] = off;
      off += real_bytes;
    }
    lay.total_bytes = off;
    return lay;
  }
};

// Copies one 3D particle (`src_idx` -> `dst_idx`) between 128B-aligned SoA slabs (`src_cap`
// and `dst_cap`), optionally scaling particle mass by `mass_scale` when `apply_scale` is true.
// Scalarized (`maxLOCAL = 0`) for register-resident host/GPU execution.
inline void copy_one_particle_3d(const std::uint8_t *src_slab, int src_cap, int src_idx,
                                 std::uint8_t *dst_slab, int dst_cap, int dst_idx, int nattr,
                                 Real mass_scale, bool apply_scale) noexcept {
  if (src_cap <= 0 || dst_cap <= 0) {
    return;
  }
  const int na =
      (nattr > MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) ? MAX_NUMBER_OF_PARTICLE_ATTRIBUTES : nattr;
  const std::size_t scap = static_cast<std::size_t>(src_cap);
  const std::size_t dcap = static_cast<std::size_t>(dst_cap);
  const std::size_t s_pos = enzo::target::align_up_bytes(scap * sizeof(FLOAT));
  const std::size_t s_real = enzo::target::align_up_bytes(scap * sizeof(Real));
  const std::size_t s_pint = enzo::target::align_up_bytes(scap * sizeof(PINT));
  const std::size_t s_int = enzo::target::align_up_bytes(scap * sizeof(int));
  const std::size_t d_pos = enzo::target::align_up_bytes(dcap * sizeof(FLOAT));
  const std::size_t d_real = enzo::target::align_up_bytes(dcap * sizeof(Real));
  const std::size_t d_pint = enzo::target::align_up_bytes(dcap * sizeof(PINT));
  const std::size_t d_int = enzo::target::align_up_bytes(dcap * sizeof(int));

  // Walk matching SoA planes across 3D pos/vel, mass (with optional scale), ID, type, and attrs.
  std::size_t soff = 0;
  std::size_t doff = 0;
  for (int d = 0; d < 3; ++d) {
    reinterpret_cast<FLOAT *>(dst_slab + doff)[dst_idx] =
        reinterpret_cast<const FLOAT *>(src_slab + soff)[src_idx];
    soff += s_pos;
    doff += d_pos;
  }
  for (int d = 0; d < 3; ++d) {
    reinterpret_cast<Real *>(dst_slab + doff)[dst_idx] =
        reinterpret_cast<const Real *>(src_slab + soff)[src_idx];
    soff += s_real;
    doff += d_real;
  }
  const Real m_val = reinterpret_cast<const Real *>(src_slab + soff)[src_idx];
  reinterpret_cast<Real *>(dst_slab + doff)[dst_idx] = apply_scale ? (m_val * mass_scale) : m_val;
  soff += s_real;
  doff += d_real;
  reinterpret_cast<PINT *>(dst_slab + doff)[dst_idx] =
      reinterpret_cast<const PINT *>(src_slab + soff)[src_idx];
  soff += s_pint;
  doff += d_pint;
  reinterpret_cast<int *>(dst_slab + doff)[dst_idx] =
      reinterpret_cast<const int *>(src_slab + soff)[src_idx];
  soff += s_int;
  doff += d_int;
  for (int a = 0; a < na; ++a) {
    reinterpret_cast<Real *>(dst_slab + doff)[dst_idx] =
        reinterpret_cast<const Real *>(src_slab + soff)[src_idx];
    soff += s_real;
    doff += d_real;
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::slab

#endif  // ENZO_PARTICLE_SLAB_LAYOUT_H_
