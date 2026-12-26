/***********************************************************************
/
/  SHARED HELPERS FOR GRID HDF5/CUBE WRITERS & TIME INTERPOLATION
/
/  PURPOSE:
/    Provides slab-safe, ScratchScope-backed RAII time interpolation for
/    WriteGridInterpolate / Group_WriteGridInterpolate / WriteCubeInterpolate
/    without swapping raw new[] pointers into BaryonField[] (which would
/    trigger EnsureBaryonSlabAdopted double-frees), plus shared post-deposit
/    Dark_Matter_Density host-residency synchronization.
/
************************************************************************/

#ifndef ENZO_GRID_WRITE_GRID_COMMON_H_
#define ENZO_GRID_WRITE_GRID_COMMON_H_

#include <cmath>
#include <cstring>

#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

namespace enzo::io {

// Computes linear time-interpolation weights coef1 (for OldTime) and coef2 = 1 - coef1 (for
// Time) at target output epoch WriteTime, clamping coef1 >= 0 and failing via ENZO_FAIL if
// Time <= OldTime when Time != WriteTime. All times are in code units.
inline void ComputeTimeInterpolationCoeffs(FLOAT Time, FLOAT OldTime, FLOAT WriteTime, Real &coef1,
                                           Real &coef2) {
  coef1 = Real(0.0);
  coef2 = Real(1.0);
  if (Time != WriteTime) {
    if (Time <= OldTime) {
      ENZO_FAIL("WGI: fields are at the same time or worse.\n");
    }
    coef1 = enzo::max(static_cast<Real>((Time - WriteTime) / (Time - OldTime)), Real(0.0));
    coef2 = Real(1.0) - coef1;
  }
}

class ScopedTimeInterpolatedFields {
 public:
  ScopedTimeInterpolatedFields() = default;
  ~ScopedTimeInterpolatedFields() { restore(); }

  ScopedTimeInterpolatedFields(const ScopedTimeInterpolatedFields &) = delete;
  ScopedTimeInterpolatedFields &operator=(const ScopedTimeInterpolatedFields &) = delete;

  // Saves baryon_fields[0..nfields-1] (each of length size) into ScratchScope storage and
  // overwrites them in place with coef1 * old_baryon_fields + coef2 * baryon_fields without
  // swapping BaryonField[] pointers (preserving slab ownership). No-op when coef2 == 1.0.
  void apply(Real *const *baryon_fields, Real *const *old_baryon_fields, int nfields, int size,
             Real coef1, Real coef2) {
    if (coef2 == Real(1.0) || nfields <= 0 || size <= 0) {
      return;
    }
    baryon_fields_ = baryon_fields;
    nfields_ = nfields;
    size_ = size;
    const std::size_t n_elems = static_cast<std::size_t>(nfields) * static_cast<std::size_t>(size);
    saved_ = scratch_.alloc<Real>(n_elems);
    const std::size_t field_bytes = static_cast<std::size_t>(size) * sizeof(Real);
    for (int f = 0; f < nfields; ++f) {
      Real *dst_save = saved_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(size);
      if (baryon_fields[f] != nullptr) {
        std::memcpy(dst_save, baryon_fields[f], field_bytes);
        if (old_baryon_fields[f] != nullptr) {
          for (int i = 0; i < size; ++i) {
            baryon_fields[f][i] = coef1 * old_baryon_fields[f][i] + coef2 * dst_save[i];
          }
        }
      }
    }
    active_ = true;
  }

  // Restores original baryon_fields contents from ScratchScope backup (idempotent via active_).
  void restore() noexcept {
    if (!active_) {
      return;
    }
    const std::size_t field_bytes = static_cast<std::size_t>(size_) * sizeof(Real);
    for (int f = 0; f < nfields_; ++f) {
      if (baryon_fields_[f] != nullptr) {
        const Real *src_save =
            saved_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(size_);
        std::memcpy(baryon_fields_[f], src_save, field_bytes);
      }
    }
    active_ = false;
  }

 private:
  Real *const *baryon_fields_ = nullptr;
  int nfields_ = 0;
  int size_ = 0;
  enzo::ScratchScope scratch_;
  Real *saved_ = nullptr;
  bool active_ = false;
};

/* Copy an active subbox of GravitatingMassFieldParticles into a contiguous output buffer. */
template <typename OutT>
inline void CopyGravMassParticlesSubbox(const Real *gmf_particles, const int gmf_dim[3],
                                        const int start_idx[3], const int end_idx[3],
                                        const int active_dim[3], OutT *dst) noexcept {
  const int gdim0 = gmf_dim[0];
  const int gplane = gdim0 * gmf_dim[1];
  const int adim0 = active_dim[0];
  const int aplane = adim0 * active_dim[1];
  for (int k = start_idx[2]; k <= end_idx[2]; ++k) {
    for (int j = start_idx[1]; j <= end_idx[1]; ++j) {
      for (int i = start_idx[0]; i <= end_idx[0]; ++i) {
        dst[(i - start_idx[0]) + (j - start_idx[1]) * adim0 + (k - start_idx[2]) * aplane] =
            static_cast<OutT>(gmf_particles[i + j * gdim0 + k * gplane]);
      }
    }
  }
}

// Wraps a single particle coordinate `pos` into [left, right) on periodic axes,
// clamping upper floating-point boundary round-off strictly below `right`.
inline Coord WrapPeriodicParticleCoord(Coord pos, Coord left, Coord right) noexcept {
  const Coord width = right - left;
  if (!(width > Coord(0.0))) {
    return pos;
  }
  if (pos >= left && pos < right) {
    return pos;
  }
  Coord wrapped = pos;
  if (wrapped >= right) {
    wrapped -= width;
  } else if (wrapped < left) {
    wrapped += width;
  }
  if (wrapped < left || wrapped >= right) {
    const Coord periods = std::floor((pos - left) / width);
    wrapped = pos - periods * width;
  }
  if (wrapped < left) {
    wrapped = left;
  } else if (wrapped >= right) {
    wrapped = std::nextafter(right, left);
  }
  return wrapped;
}

// Returns a pointer to `n` particle coordinates for HDF5 output. When `wrap_periodic`
// is true and any coordinate lies outside [left, right), allocates a temporary wrapped
// buffer from `scratch` without mutating the live `src` array in memory.
inline const Coord *PreparePeriodicParticlePositionsForOutput(const Coord *src, int n,
                                                              bool wrap_periodic, Coord left,
                                                              Coord right,
                                                              enzo::ScratchScope &scratch) {
  if (src == nullptr || n <= 0 || !wrap_periodic || !(right > left)) {
    return src;
  }
  bool needs_wrap = false;
  for (int i = 0; i < n; ++i) {
    if (src[i] < left || src[i] >= right) {
      needs_wrap = true;
      break;
    }
  }
  if (!needs_wrap) {
    return src;
  }
  Coord *dst = scratch.alloc<Coord>(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    dst[i] = WrapPeriodicParticleCoord(src[i], left, right);
  }
  return dst;
}

}  // namespace enzo::io

#endif  // ENZO_GRID_WRITE_GRID_COMMON_H_
