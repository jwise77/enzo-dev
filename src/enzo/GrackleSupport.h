/****************************************************************************
 *
 *  Grackle field buffer compatibility wrapper
 *
 ****************************************************************************/

#ifndef ENZO_GRACKLE_SUPPORT_H_
#define ENZO_GRACKLE_SUPPORT_H_

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <type_traits>

#include "EnzoFormat.h"
#include "EnzoTypes.h"
#include "ErrorExceptions.h"

namespace enzo::grackle {

template <typename T, typename = void>
struct has_max_iterations : std::false_type {};

template <typename T>
struct has_max_iterations<T, std::void_t<decltype(std::declval<T &>().max_iterations)>>
    : std::true_type {};

template <typename T>
inline constexpr bool has_max_iterations_v = has_max_iterations<T>::value;

// Terminates execution on a Grackle header/library ABI mismatch, calling std::abort()
// when CONFIG_THROW_ABORT is defined or throwing EnzoFatalException with file, line, and msg.
[[noreturn]] inline void FailGrackleConsistency([[maybe_unused]] const char *file,
                                                [[maybe_unused]] int line,
                                                [[maybe_unused]] const std::string &msg) {
#ifdef CONFIG_THROW_ABORT
  std::abort();
#else
  throw EnzoFatalException(msg, file, line);
#endif
}

// Determines whether a 1-cell library write into two 16-byte sentinel buffers
// (initialized to 0xA5 and 0x5A respectively) wrote 4 bytes (float) or 8 bytes (double).
inline std::size_t DetectProbeWriteBytes(const unsigned char (&probe_a5)[16],
                                         const unsigned char (&probe_5a)[16]) noexcept {
  for (std::size_t b = 4; b < 8; ++b) {
    if (probe_a5[b] != 0xA5u || probe_5a[b] != 0x5Au) {
      return 8;
    }
  }
  for (std::size_t b = 0; b < 4; ++b) {
    if (probe_a5[b] != 0xA5u || probe_5a[b] != 0x5Au) {
      return 4;
    }
  }
  return 0;
}

}  // namespace enzo::grackle

#ifdef USE_GRACKLE
extern "C" {
#include <grackle.h>
}

struct GrackleFieldBuffer {
  gr_float *ptr;
  void *orig_ptr;
  int size;
  bool allocated;
  void (*copy_back_fn)(void *dest, const gr_float *src, int n);

  GrackleFieldBuffer() : ptr(NULL), orig_ptr(NULL), size(0), allocated(false), copy_back_fn(NULL) {}

  // Returns a gr_float pointer to n elements backed by src (NULL if src is NULL). Aliases
  // src directly with zero copy when sizeof(gr_float) == sizeof(T); otherwise allocates a
  // temporary new gr_float[n] buffer, casts input elements when copy_in is true, and stores
  // a type-erased callback used by copy_back(). Host-only; freed by ~GrackleFieldBuffer().
  template <typename T>
  gr_float *prepare(T *src, int n, bool copy_in = true) {
    orig_ptr = (void *)src;
    size = n;
    if (src == NULL) {
      ptr = NULL;
      return NULL;
    }
    if (sizeof(gr_float) == sizeof(T)) {
      ptr = (gr_float *)src;
      allocated = false;
    } else {
      ptr = new gr_float[n];
      allocated = true;
      if (copy_in) {
        for (int i = 0; i < n; i++)
          ptr[i] = (gr_float)src[i];
      }
      copy_back_fn = [](void *dest, const gr_float *src_buf, int count) {
        T *d = (T *)dest;
        for (int i = 0; i < count; i++)
          d[i] = (T)src_buf[i];
      };
    }
    return ptr;
  }

  void copy_back() {
    if (allocated && ptr && orig_ptr && copy_back_fn) {
      copy_back_fn(orig_ptr, ptr, size);
    }
  }

  ~GrackleFieldBuffer() {
    if (allocated && ptr) {
      delete[] ptr;
    }
  }
};

namespace enzo::grackle {

// Checks runtime floating-point ABI compatibility between <grackle.h> (sizeof(gr_float))
// and the linked libgrackle binary, first via gr_check_consistency() when available and
// then via a 1-cell calculate_pressure probe into two 16-byte sentinel buffers (0xA5/0x5A).
// Calls FailGrackleConsistency on a header/library mismatch; warns from is_root_proc only
// when Enzo Real and Grackle gr_float differ (handled dynamically by GrackleFieldBuffer).
// Host-only; requires valid grackle_data and grackle_units pointers on CPU.
inline void VerifyPrecisionConsistency(code_units *grackle_units, bool is_root_proc) {
#ifdef ENZO_HAVE_GR_CHECK_CONSISTENCY
  if (gr_check_consistency() == 0) {
    FailGrackleConsistency(
        __FILE__, __LINE__,
        enzo::format(
            "Grackle header/library precision ABI mismatch detected by gr_check_consistency() "
            "(header sizeof(gr_float) = {} bytes). Ensure <grackle.h> and libgrackle come from the "
            "same build.\n",
            sizeof(gr_float)));
  }
#endif

  if (grackle_data != NULL && grackle_units != NULL) {
    int dims[3] = {1, 1, 1};
    int start[3] = {0, 0, 0};
    int end[3] = {0, 0, 0};
    // IEEE-754 bit pattern that decodes to finite positive normal numbers when interpreted as
    // either 32-bit float (1.0f on little-endian) or 64-bit double (~2.0 on little-endian).
    const std::uint64_t kPositiveFloatAndDouble = 0x400000003F800000ULL;
    alignas(double) unsigned char dens_buf[16] = {};
    alignas(double) unsigned char eint_buf[16] = {};
    std::memcpy(dens_buf, &kPositiveFloatAndDouble, sizeof(kPositiveFloatAndDouble));
    std::memcpy(eint_buf, &kPositiveFloatAndDouble, sizeof(kPositiveFloatAndDouble));

    grackle_field_data probe_fields{};
    probe_fields.grid_rank = 3;
    probe_fields.grid_dimension = dims;
    probe_fields.grid_start = start;
    probe_fields.grid_end = end;
    probe_fields.grid_dx = static_cast<gr_float>(1.0);
    probe_fields.density = reinterpret_cast<gr_float *>(dens_buf);
    probe_fields.internal_energy = reinterpret_cast<gr_float *>(eint_buf);

    alignas(double) unsigned char probe_a5[16];
    alignas(double) unsigned char probe_5a[16];
    std::memset(probe_a5, 0xA5, sizeof(probe_a5));
    std::memset(probe_5a, 0x5A, sizeof(probe_5a));

    // Temporarily force primordial_chemistry = 0 so calculate_pressure uses the minimal
    // ideal-gas path without species buffers, then compare bytes overwritten in both probes.
    const auto saved_prim = grackle_data->primordial_chemistry;
    grackle_data->primordial_chemistry = 0;
    const int rc1 =
        calculate_pressure(grackle_units, &probe_fields, reinterpret_cast<gr_float *>(probe_a5));
    const int rc2 =
        calculate_pressure(grackle_units, &probe_fields, reinterpret_cast<gr_float *>(probe_5a));
    grackle_data->primordial_chemistry = saved_prim;

    if (rc1 != 0 && rc2 != 0) {
      const std::size_t lib_bytes = DetectProbeWriteBytes(probe_a5, probe_5a);
      if (lib_bytes != 0 && lib_bytes != sizeof(gr_float)) {
        FailGrackleConsistency(
            __FILE__, __LINE__,
            enzo::format(
                "Grackle header/library precision ABI mismatch: <grackle.h> defines {}-bit "
                "gr_float, but linked libgrackle was compiled with {}-bit gr_float.\n",
                sizeof(gr_float) * 8, lib_bytes * 8));
      }
    }
  }

  // Enzo Real vs. Grackle gr_float mismatches are supported via GrackleFieldBuffer casts;
  // emit a single warning from the root rank rather than aborting.
  if (sizeof(gr_float) != sizeof(Real)) {
    if (is_root_proc) {
      enzo::print(
          stderr,
          "WARNING: Enzo baryon precision ({}-bit Real) does not match Grackle precision "
          "({}-bit gr_float). Converting field buffers dynamically via GrackleFieldBuffer.\n",
          sizeof(Real) * 8, sizeof(gr_float) * 8);
    }
  }
}

}  // namespace enzo::grackle
#endif  // USE_GRACKLE

#endif  // ENZO_GRACKLE_SUPPORT_H_
