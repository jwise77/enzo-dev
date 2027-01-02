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

#include <atomic>
#include <exception>
#include <mutex>
#include <optional>
#include <string>

#include "ErrorExceptions.h"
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

inline bool in_parallel() {
#ifdef _OPENMP
  return omp_in_parallel() != 0;
#else
  return false;
#endif
}

// Returns the inner-loop OpenMP thread budget: full max threads outside a parallel region,
// or g_inner_threads configured by ScopedNestedGuard when called inside one.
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
inline void choose_grid_threads([[maybe_unused]] int local_grids, [[maybe_unused]] double max_work,
                                [[maybe_unused]] double total_work,
                                [[maybe_unused]] double min_inner_work, int &outer_threads,
                                int &inner_threads,
                                [[maybe_unused]] bool allow_two_grid_inner = true) {
#ifdef _OPENMP
  const int max_t = static_cast<int>(omp_get_max_threads());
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
  int nt = (local_grids < max_t) ? local_grids : max_t;
  if (max_t >= 8 && total_work > 0.0 && max_work < min_inner_work) {
    const double work_cap_d = total_work / 8192.0;
    if (work_cap_d < static_cast<double>(nt)) {
      const int clamped_cap = (work_cap_d < 1.0) ? 1 : static_cast<int>(work_cap_d);
      nt = clamped_cap;
    }
  }
  outer_threads = nt;
  inner_threads = 1;
#else
  outer_threads = 1;
  inner_threads = 1;
#endif
}

// RAII guard configuring g_inner_threads for flat 1-level OpenMP dispatch.
class ScopedNestedGuard {
 public:
  ScopedNestedGuard([[maybe_unused]] int outer_threads, [[maybe_unused]] int inner_threads) {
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

enum ProfSection {
  PROF_PDF_DEPPART = 0,
  PROF_PDF_PGMF1,
  PROF_PDF_PGMF2A,
  PROF_PDF_PGMF2B,
  PROF_PDF_COMF,
  PROF_PDF_L0POT,
  PROF_PDF_POT,
  PROF_EL_GRAV,
  PROF_EL_SAB,
  PROF_EL_HYDRO,
  PROF_EL_COOL,
  PROF_EL_PARTPUSH,
  PROF_EL_STAR,
  PROF_EL_PHYS_OTHER,
  PROF_EL_SBC_PARENT,
  PROF_EL_SBC_SIB,
  PROF_EL_UFG_FLUX,
  PROF_EL_UFG_PROJ,
  PROF_EL_OTHER,
  PROF_RH_MOVEUP,
  PROF_RH_COLLECT,
  PROF_RH_FLAGDEP,
  PROF_RH_FINDSUB,
  PROF_RH_INTERP,
  PROF_RH_COPYOLD,
  PROF_RH_OTHER,
  PROF_INIT_TOTAL,
  PROF_IO_DUMP,
  PROF_EL_DT,
  PROF_EL_SIB,
  PROF_EL_STARIF,
  PROF_EL_FLUX,
  PROF_RT_RESTART,
  PROF_RT_TOTAL,
  PROF_RT_TRANSPORT,
  PROF_RT_LW,
  PROF_RT_COUPLED,
  PROF_RT_SGM,
  PROF_RT_OV_SETUP,
  PROF_RT_OV_PLAN,
  PROF_RT_OV_T1,
  PROF_RT_OV_T2,
  PROF_RT_OV_TEAR,
  PROF_RT_OV_BCAST,
  PROF_RT_TR_WALK,
  PROF_RT_TR_MPI,
  PROF_RT_TR_MERGE,
  PROF_RT_TR_T2RED,
  PROF_RT_TR_RED,
  PROF_RT_INIT,
  PROF_RT_TEMP,
  PROF_RT_SS,
  PROF_RH_SHARE,
  PROF_RH_LB,
  PROF_GRACKLE,
  PROF_DEV_H2D,
  PROF_DEV_D2H,
  PROF_DEV_ALLOC,
  PROF_COUNT
};

bool profile_enabled();
double profile_wtime();
void profile_add(ProfSection sec, int level, double dt);
void profile_add_bytes(ProfSection sec, std::size_t bytes);
std::size_t profile_bytes(ProfSection sec);
void profile_report();
void register_profile_reporter(void (*fn)() noexcept);
void register_collective_profile_reporter(void (*fn)() noexcept);

class ScopedProfile {
 public:
  ScopedProfile(ProfSection sec, int level) : sec_(sec), level_(level), active_(profile_enabled()) {
    if (active_) {
      t0_ = profile_wtime();
    }
  }
  ~ScopedProfile() {
    if (active_) {
      profile_add(sec_, level_, profile_wtime() - t0_);
    }
  }
  ScopedProfile(const ScopedProfile &) = delete;
  ScopedProfile &operator=(const ScopedProfile &) = delete;

 private:
  ProfSection sec_;
  int level_;
  bool active_;
  double t0_ = 0.0;
};

// Captures FAIL returns and EnzoFatalException / std::exception thrown inside
// OpenMP parallel regions so no uncaught exception crosses a parallel barrier
// (which would invoke std::terminate()). Re-throws on the master thread after
// exiting the parallel region via check_or_rethrow().
class ParallelExceptionGuard {
 public:
  // Invokes fn() inside an OpenMP region without letting exceptions escape; returns FAIL early
  // once any thread has failed. Captures the first EnzoFatalException or std::exception message
  // under mtx_ and marks failed_ with release ordering for check_or_rethrow().
  template <typename Fn>
  int run(Fn &&fn) noexcept {
    if (failed_.load(std::memory_order_relaxed)) {
      return FAIL;
    }
    try {
      const int rc = fn();
      if (rc == FAIL) {
        record_fail();
      }
      return rc;
    } catch (const EnzoFatalException &ex) {
      std::lock_guard<std::mutex> lock(mtx_);
      if (!captured_.has_value()) {
        captured_.emplace(ex);
      }
      failed_.store(true, std::memory_order_release);
      return FAIL;
    } catch (const std::exception &ex) {
      std::lock_guard<std::mutex> lock(mtx_);
      if (!has_std_exception_) {
        std_msg_ = ex.what();
        has_std_exception_ = true;
      }
      failed_.store(true, std::memory_order_release);
      return FAIL;
    } catch (...) {
      std::lock_guard<std::mutex> lock(mtx_);
      if (!has_std_exception_) {
        std_msg_ = "Unknown exception inside OpenMP parallel region";
        has_std_exception_ = true;
      }
      failed_.store(true, std::memory_order_release);
      return FAIL;
    }
  }

  void record_fail() noexcept { failed_.store(true, std::memory_order_release); }

  bool failed() const noexcept { return failed_.load(std::memory_order_acquire); }

  // Call on the master thread after exiting the parallel region: re-throws the first captured
  // exception (or wraps std_msg_ in EnzoFatalException), otherwise returns FAIL or SUCCESS.
  int check_or_rethrow() const {
    if (captured_.has_value()) {
      throw *captured_;
    }
    if (has_std_exception_) {
      throw EnzoFatalException(std_msg_);
    }
    return failed() ? FAIL : SUCCESS;
  }

 private:
  std::atomic<bool> failed_{false};
  std::mutex mtx_;
  std::optional<EnzoFatalException> captured_;
  std::string std_msg_;
  bool has_std_exception_ = false;
};

}  // namespace enzo_omp

#endif  // ENZO_OPENMP_H_
