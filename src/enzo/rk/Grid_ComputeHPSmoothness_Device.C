/***********************************************************************
/
/  DEVICE-RESIDENT hp-REFINEMENT SMOOTHNESS & HISTOGRAM REDUCTION
/
/  PURPOSE:
/    Isolated OpenMP target offload TU for evaluating the per-cell
/    smoothness sensor, 256-bin histogram with exact per-bin maxima,
/    and truncation-error maximum directly on device-resident baryon
/    slabs (avoiding unnecessary D2H transfers in
/    Grid::ComputeHPSmoothnessAndOrder). Registered in both
/    ENZO_CORE_SOURCES and ENZO_OMP_OFFLOAD_SOURCES.
/
************************************************************************/

#include "rk/HPSmoothnessDevice.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

#include "EnzoDeviceIntrinsics.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"

namespace enzo::hp {

namespace {

ENZO_BEGIN_DECLARE_TARGET

// Reduce a non-negative floating-point scalar across the specified active lane mask only
// (never full mask 0xFFFFFFFFu on partial tail tiles; Pascal SM 6.1 safe).
template <typename T>
inline T warp_max_nonneg_mask([[maybe_unused]] std::uint32_t mask, T val) noexcept {
#if defined(__NVPTX__)
  T w_max = val;
  std::uint32_t rem = mask;
  while (rem != 0u) {
    const int src = __builtin_ctz(rem);
    rem &= (rem - 1u);
    if constexpr (sizeof(T) == 4) {
      const std::int32_t bits =
          enzo::device::warp_shfl_idx_i32(mask, __builtin_bit_cast(std::int32_t, val), src, 32);
      const T other = __builtin_bit_cast(T, bits);
      if (other > w_max) {
        w_max = other;
      }
    } else if constexpr (sizeof(T) == 8) {
      const std::uint64_t uval = __builtin_bit_cast(std::uint64_t, val);
      const std::int32_t lo = enzo::device::warp_shfl_idx_i32(
          mask, static_cast<std::int32_t>(uval & 0xFFFFFFFFULL), src, 32);
      const std::int32_t hi =
          enzo::device::warp_shfl_idx_i32(mask, static_cast<std::int32_t>(uval >> 32), src, 32);
      const std::uint64_t obits =
          static_cast<std::uint64_t>(static_cast<std::uint32_t>(lo)) |
          (static_cast<std::uint64_t>(static_cast<std::uint32_t>(hi)) << 32);
      const T other = __builtin_bit_cast(T, obits);
      if (other > w_max) {
        w_max = other;
      }
    }
  }
  return w_max;
#else
  return val;
#endif
}

// Aggregate per-lane histogram count and non-negative bin max using active-mask warp ops
// (safe on partial tail tiles and Pascal SM 6.1; never uses full mask 0xFFFFFFFFu).
inline void accumulate_hist_bin_warp_safe(std::uint64_t *d_hist, Real *d_bin_max, int bin,
                                          Real val) noexcept {
#if defined(__NVPTX__)
  const std::uint32_t active = enzo::device::warp_active_mask();
  if (active == 0u) {
    return;
  }
  const std::uint32_t peers = enzo::device::warp_match_any_i32(active, bin);
  const std::int32_t peer_leader = __builtin_ctz(peers);
  const std::int32_t my_lane = enzo::device::warp_lane_id();
  const Real peer_max = warp_max_nonneg_mask(peers, val);
  if (my_lane == peer_leader) {
    enzo::device::atomic_add_u64(&d_hist[bin],
                                 static_cast<std::uint64_t>(__builtin_popcount(peers)));
    enzo::device::atomic_max_nonneg_real(&d_bin_max[bin], peer_max);
  }
#else
  enzo::device::atomic_add_u64(&d_hist[bin], 1ULL);
  enzo::device::atomic_max_nonneg_real(&d_bin_max[bin], val);
#endif
}

// Reduce a non-negative per-lane truncation error across active lanes only and emit one
// atomic max per warp leader (zero full-mask shuffles on partial tail tiles).
inline void accumulate_emax_warp_safe(Real *d_e_max, Real e_val) noexcept {
#if defined(__NVPTX__)
  const std::uint32_t active = enzo::device::warp_active_mask();
  if (active == 0u) {
    return;
  }
  const std::int32_t leader = __builtin_ctz(active);
  const std::int32_t my_lane = enzo::device::warp_lane_id();
  const Real w_max = warp_max_nonneg_mask(active, e_val);
  if (my_lane == leader && w_max > Real(0.0)) {
    enzo::device::atomic_max_nonneg_real(d_e_max, w_max);
  }
#else
  if (e_val > Real(0.0)) {
    enzo::device::atomic_max_nonneg_real(d_e_max, e_val);
  }
#endif
}

struct SmoothnessReductionKernel {
  SmoothnessSensorDesc desc{};
  int act_x = 1;
  int act_y = 1;
  std::uint64_t *d_hist = nullptr;
  Real *d_bin_max = nullptr;
  Real *d_e_max = nullptr;

  inline void operator()(std::int64_t flat) const noexcept {
    const std::int64_t plane = static_cast<std::int64_t>(act_x) * static_cast<std::int64_t>(act_y);
    const std::int64_t ak = flat / plane;
    const std::int64_t rem = flat - ak * plane;
    const std::int64_t aj = rem / act_x;
    const std::int64_t ai = rem - aj * act_x;
    const int i = desc.start[0] + static_cast<int>(ai);
    const int j = desc.start[1] + static_cast<int>(aj);
    const int k = desc.start[2] + static_cast<int>(ak);

    Real s_cell = Real(0.0);
    Real e_cell = Real(0.0);
    eval_smooth_cell(desc, i, j, k, s_cell, e_cell);

    Real s_val = Real(0.0);
    const int bin = smooth_bin_and_clamp(s_cell, s_val);
    accumulate_hist_bin_warp_safe(d_hist, d_bin_max, bin, s_val);
    accumulate_emax_warp_safe(d_e_max, e_cell);
  }
};

ENZO_END_DECLARE_TARGET

}  // namespace

// Evaluate the smoothness histogram, exact per-bin maxima, and truncation-error maximum
// directly on a device-resident baryon slab using pooled staging memory and active-mask
// warp reductions (returns true on completion).
bool compute_patch_smoothness_device(const SmoothnessSensorDesc &desc, Real &s_max_out,
                                     Real &e_max_out, std::uint64_t hist_out[kSmoothHistBins],
                                     Real bin_max_out[kSmoothHistBins]) {
  std::memset(hist_out, 0, sizeof(std::uint64_t) * kSmoothHistBins);
  std::memset(bin_max_out, 0, sizeof(Real) * kSmoothHistBins);
  s_max_out = Real(0.0);
  e_max_out = Real(0.0);

  const int act_x = desc.end[0] - desc.start[0] + 1;
  const int act_y = desc.end[1] - desc.start[1] + 1;
  const int act_z = desc.end[2] - desc.start[2] + 1;
  if (act_x <= 0 || act_y <= 0 || act_z <= 0) {
    return true;
  }
  const std::int64_t n_active =
      static_cast<std::int64_t>(act_x) * static_cast<std::int64_t>(act_y) * act_z;

  // Stage a single zero-initialized accumulator struct on the active device.
  struct SmoothnessAccumBuf {
    std::uint64_t hist[kSmoothHistBins];
    Real bin_max[kSmoothHistBins];
    Real e_max;
  };
  enzo::staging::ScopedDeviceSlab d_buf(sizeof(SmoothnessAccumBuf), /*zero_fill=*/true);
  if (d_buf.empty()) {
    return false;
  }
  auto *d_acc = d_buf.as<SmoothnessAccumBuf>();

  SmoothnessReductionKernel kernel{};
  kernel.desc = desc;
  kernel.act_x = act_x;
  kernel.act_y = act_y;
  kernel.d_hist = d_acc->hist;
  kernel.d_bin_max = d_acc->bin_max;
  kernel.d_e_max = &d_acc->e_max;

  enzo::exec::ExecPolicy pol{};
  pol.allow_gpu = true;
  enzo::exec::parallel_for_1d(n_active, pol, kernel);

  // Copy back compact 256-bin accumulator struct in one transfer and compute exact s_max.
  SmoothnessAccumBuf h_acc{};
  d_buf.download_to(&h_acc, sizeof(SmoothnessAccumBuf));
  std::memcpy(hist_out, h_acc.hist, sizeof(h_acc.hist));
  std::memcpy(bin_max_out, h_acc.bin_max, sizeof(h_acc.bin_max));
  e_max_out = h_acc.e_max;

  Real s_max = Real(0.0);
  for (int b = 0; b < kSmoothHistBins; ++b) {
    if (hist_out[b] > 0u && bin_max_out[b] > s_max) {
      s_max = bin_max_out[b];
    }
  }
  s_max_out = s_max;
  return true;
}

}  // namespace enzo::hp
