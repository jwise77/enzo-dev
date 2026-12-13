/***********************************************************************
/
/  OPENMP ADAPTIVE PARALLELISM HELPERS
/
/  PURPOSE:
/    Provides zero-oversubscription outer-grid vs inner-loop OpenMP
/    thread budgeting and Longest-Processing-Time-First (LPT) helpers.
/
************************************************************************/

#ifndef ENZO_OPENMP_H_
#define ENZO_OPENMP_H_

#ifdef _OPENMP
#include <omp.h>
#endif

#include "macros_and_parameters.h"

namespace enzo_omp {

extern int g_inner_threads;

inline int max_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

inline int inner_threads() {
#ifdef _OPENMP
  if (!omp_in_parallel()) {
    return omp_get_max_threads();
  }
  return g_inner_threads;
#else
  return 1;
#endif
}

// Split max_threads() between an outer grid loop and inner per-grid kernels
// using flat 1-level OpenMP (avoiding nested thread-team creation overhead).
// When only 1 local grid exists, or when a single dominant grid (or 2 large
// grids on >=4 threads) exceeds min_inner_work, select inner-grid parallelism
// so all threads collaborate inside the heavy grid kernels.
inline void choose_grid_threads([[maybe_unused]] Eint local_grids, [[maybe_unused]] double max_work,
                                [[maybe_unused]] double total_work,
                                [[maybe_unused]] double min_inner_work, Eint &outer_threads,
                                Eint &inner_threads,
                                [[maybe_unused]] bool allow_two_grid_inner = true) {
#ifdef _OPENMP
  const Eint max_t = static_cast<Eint>(omp_get_max_threads());
  if (max_t <= 1 || local_grids <= 1) {
    outer_threads = 1;
    inner_threads = max_t;
    return;
  }
  if (max_work >= min_inner_work && ((total_work > 0.0 && max_work * 2.0 > total_work) ||
                                     (allow_two_grid_inner && local_grids == 2 && max_t >= 4))) {
    outer_threads = 1;
    inner_threads = max_t;
    return;
  }
  outer_threads = (local_grids < max_t) ? local_grids : max_t;
  inner_threads = 1;
#else
  outer_threads = 1;
  inner_threads = 1;
#endif
}

// RAII guard configuring g_inner_threads for flat 1-level OpenMP dispatch.
class ScopedNestedGuard {
 public:
  ScopedNestedGuard([[maybe_unused]] Eint outer_threads, [[maybe_unused]] Eint inner_threads) {
#ifdef _OPENMP
    prev_inner_ = g_inner_threads;
    g_inner_threads = static_cast<int>(inner_threads);
#endif
  }

  ~ScopedNestedGuard() {
#ifdef _OPENMP
    g_inner_threads = prev_inner_;
#endif
  }

  ScopedNestedGuard(const ScopedNestedGuard &) = delete;
  ScopedNestedGuard &operator=(const ScopedNestedGuard &) = delete;

 private:
#ifdef _OPENMP
  int prev_inner_ = 1;
#endif
};

}  // namespace enzo_omp

#endif  // ENZO_OPENMP_H_
