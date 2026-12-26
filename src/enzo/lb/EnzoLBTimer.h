/***********************************************************************
/
/  LOAD BALANCING 5 PHASE & TELEMETRY WALL-CLOCK TIMERS
/
/  PURPOSE:
/    Lightweight C++17 wall-clock timing primitives for LoadBalancing = 5
/    cost-model phase measurements and ENZO_LB5_DIAG_DIR telemetry:
/      - enzo::lb::WallTimer: explicit 2-line start/elapsed handle when
/        capturing local durations or scaling inside OpenMP loops.
/      - enzo::lb::ScopedAccumTimer: RAII scope guard accumulating elapsed
/        seconds into a caller-supplied double.
/      - enzo::lb::ScopedCallbackTimer: RAII scope guard forwarding elapsed
/        seconds to a sink callback on scope exit.
/      - enzo::lb5diag::ScopedCommTimer: RAII scope guard recording one or
/        two lb5diag communication/stage categories when telemetry is active.
/
/    When inactive, every timer performs a single boolean test and zero
/    ReturnWallTime() system calls.
/
************************************************************************/

#ifndef ENZO_LB_TIMER_H_
#define ENZO_LB_TIMER_H_

#include <algorithm>
#include <cstdint>
#include <utility>

#include "EnzoTypes.h"
#include "lb/EnzoLB5Diag.h"

double ReturnWallTime(void);

namespace enzo::lb {

// Explicit start/stop wall-clock timer handle. Samples ReturnWallTime() only
// when `active` is true; elapsed() returns 0.0 when inactive.
class WallTimer {
 public:
  explicit WallTimer(bool active) noexcept
      : t0_(active ? ReturnWallTime() : 0.0), active_(active) {}

  bool active() const noexcept { return active_; }

  double elapsed() const noexcept {
    if (!active_) {
      return 0.0;
    }
    return std::max(0.0, ReturnWallTime() - t0_);
  }

  double stop_add(double &accum, double scale = 1.0) const noexcept {
    const double dt = elapsed();
    if (active_) {
      accum += dt * scale;
    }
    return dt;
  }

 private:
  double t0_ = 0.0;
  bool active_ = false;
};

// RAII timer that adds `elapsed() * scale` to `accum` when leaving the scope.
class ScopedAccumTimer {
 public:
  ScopedAccumTimer(bool active, double &accum, double scale = 1.0) noexcept
      : timer_(active), accum_(accum), scale_(scale) {}

  ScopedAccumTimer(const ScopedAccumTimer &) = delete;
  ScopedAccumTimer &operator=(const ScopedAccumTimer &) = delete;

  ~ScopedAccumTimer() noexcept { timer_.stop_add(accum_, scale_); }

 private:
  WallTimer timer_;
  double &accum_;
  double scale_ = 1.0;
};

// RAII timer that invokes `callback(elapsed_sec)` on scope exit when `active`
// is true (e.g., recording into per-level LB=5 cost-model accumulators).
template <typename Callback>
class ScopedCallbackTimer {
 public:
  ScopedCallbackTimer(bool active, Callback &&callback) noexcept
      : timer_(active), callback_(std::forward<Callback>(callback)) {}

  ScopedCallbackTimer(const ScopedCallbackTimer &) = delete;
  ScopedCallbackTimer &operator=(const ScopedCallbackTimer &) = delete;

  void cancel() noexcept { cancelled_ = true; }

  ~ScopedCallbackTimer() noexcept {
    if (timer_.active() && !cancelled_) {
      callback_(timer_.elapsed());
    }
  }

 private:
  WallTimer timer_;
  Callback callback_;
  bool cancelled_ = false;
};

template <typename Callback>
ScopedCallbackTimer(bool, Callback) -> ScopedCallbackTimer<Callback>;

}  // namespace enzo::lb

namespace enzo::lb5diag {

// RAII telemetry timer for ENZO_LB5_DIAG_DIR communication/stage counters.
// Pass `level < 0` to query `enzo::lb5diag::current_level()` at scope exit.
// Optionally pass `secondary_cat >= 0` to credit the same elapsed duration to
// an aggregate stage bucket (e.g., COMM_EL_STARIF_COMM alongside MPI stats).
class ScopedCommTimer {
 public:
  // Starts timing when telemetry is active; `level < 0` defers lookup to `current_level()` at
  // scope exit, and `secondary_cat >= 0` mirrors elapsed seconds to an aggregate bucket.
  ScopedCommTimer(int cat, int level = -1, std::uint64_t bytes = 0, std::uint64_t count = 1,
                  int secondary_cat = -1) noexcept
      : timer_(enabled()),
        cat_(cat),
        secondary_cat_(secondary_cat),
        level_(level),
        bytes_(bytes),
        count_(count) {}

  ScopedCommTimer(const ScopedCommTimer &) = delete;
  ScopedCommTimer &operator=(const ScopedCommTimer &) = delete;

  // No-op when inactive; records elapsed seconds once via `add_comm_stat` for `cat_` (with
  // `bytes_` and `count_`) and optionally credits `secondary_cat_` with the same duration.
  ~ScopedCommTimer() noexcept {
    if (!timer_.active()) {
      return;
    }
    const double dt = timer_.elapsed();
    const int lv = (level_ >= 0) ? level_ : current_level();
    add_comm_stat(cat_, lv, dt, bytes_, count_);
    if (secondary_cat_ >= 0) {
      add_comm_stat(secondary_cat_, lv, dt);
    }
  }

 private:
  enzo::lb::WallTimer timer_;
  int cat_ = 0;
  int secondary_cat_ = -1;
  int level_ = -1;
  std::uint64_t bytes_ = 0;
  std::uint64_t count_ = 1;
};

}  // namespace enzo::lb5diag

#endif  // ENZO_LB_TIMER_H_
