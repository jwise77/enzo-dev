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

#include <cstring>

#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

namespace enzo::io {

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

  void apply(Real *const *baryon_fields, Real *const *old_baryon_fields, Eint nfields, Eint size,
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
    for (Eint f = 0; f < nfields; ++f) {
      Real *dst_save = saved_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(size);
      if (baryon_fields[f] != nullptr) {
        std::memcpy(dst_save, baryon_fields[f], field_bytes);
        if (old_baryon_fields[f] != nullptr) {
          for (Eint i = 0; i < size; ++i) {
            baryon_fields[f][i] = coef1 * old_baryon_fields[f][i] + coef2 * dst_save[i];
          }
        }
      }
    }
    active_ = true;
  }

  void restore() noexcept {
    if (!active_) {
      return;
    }
    const std::size_t field_bytes = static_cast<std::size_t>(size_) * sizeof(Real);
    for (Eint f = 0; f < nfields_; ++f) {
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
  Eint nfields_ = 0;
  Eint size_ = 0;
  enzo::ScratchScope scratch_;
  Real *saved_ = nullptr;
  bool active_ = false;
};

/* Copy an active subbox of GravitatingMassFieldParticles into a contiguous output buffer. */
template <typename OutT>
inline void CopyGravMassParticlesSubbox(const Real *gmf_particles, const Eint gmf_dim[3],
                                        const Eint start_idx[3], const Eint end_idx[3],
                                        const Eint active_dim[3], OutT *dst) noexcept {
  const Eint gdim0 = gmf_dim[0];
  const Eint gplane = gdim0 * gmf_dim[1];
  const Eint adim0 = active_dim[0];
  const Eint aplane = adim0 * active_dim[1];
  for (Eint k = start_idx[2]; k <= end_idx[2]; ++k) {
    for (Eint j = start_idx[1]; j <= end_idx[1]; ++j) {
      for (Eint i = start_idx[0]; i <= end_idx[0]; ++i) {
        dst[(i - start_idx[0]) + (j - start_idx[1]) * adim0 + (k - start_idx[2]) * aplane] =
            static_cast<OutT>(gmf_particles[i + j * gdim0 + k * gplane]);
      }
    }
  }
}

}  // namespace enzo::io

#endif  // ENZO_GRID_WRITE_GRID_COMMON_H_
