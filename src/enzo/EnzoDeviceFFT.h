/***********************************************************************
/
/  PURE OPENMP-TARGET 3D STOCKHAM RADIX-2 FFT PRIMITIVES
/
/  PURPOSE:
/    Vendor-portable 1D out-of-place Stockham radix-2 FFT along one axis
/    of a 3D interleaved complex volume `[n2][n1][n0]` (re, im pairs).
/    Uses a single-launch team-shared kernel for power-of-two axes <= 512
/    and a global ping-pong multi-pass fallback for larger axes.
/
/  NOTE:
/    Header-firewalled: do not include from macros_and_parameters.h,
/    Grid.h, or global_data.h.
/
************************************************************************/

#ifndef ENZO_DEVICE_FFT_H_
#define ENZO_DEVICE_FFT_H_

#include <cmath>
#include <cstddef>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "phys_constants.h"

namespace enzo::fft {

constexpr bool is_power_of_two(int n) noexcept {
  return n > 1 && ((n & (n - 1)) == 0);
}

constexpr int log2_pow2(int v) noexcept {
  int s = 0;
  while ((1 << s) < v) {
    ++s;
  }
  return s;
}

// Runs a 1D complex-to-complex radix-2 FFT of sign `sign_val` (-1 forward, +1 inverse) along
// `axis` (`0`, `1`, or `2`) of a 3D interleaved `(re, im)` volume `d_in[n2][n1][n0]` with
// power-of-two extent `axis_n`.
//
// Discretization / twiddle factors:
//   - Single-pass path (`2 <= axis_n <= 512`): in-place Cooley-Tukey DIT inside team-private
//     arrays `s_re[512]` / `s_im[512]` using `W_m^q = exp(i * sign_val * pi * q / m)`.
//   - Multi-pass path (`axis_n > 512`): Stockham auto-sort ping-pong stages reading
//     `(b, b + half_n)` and writing `(2*k + q, 2*k + q + m)` with `q = b & (m - 1)`.
//
// Algorithm steps:
//   1. Compute axis strides, bit-shift/mask factors, and FFT line geometry.
//   2. Execute the team-shared single-pass Cooley-Tukey FFT when `axis_n <= 512`.
//   3. Otherwise run `log2(axis_n)` Stockham ping-pong stages, swapping `d_in`/`d_out`.
//
// GPU / OpenMP invariants: `d_in` and `d_out` must be device-resident when `gpu_active()` is
// true; on exit `d_in` points to the transformed buffer (swapped on odd stage counts in
// Step 3). `max_team_threads` caps team size in Step 2 (default 256).
inline void stockham_fft_axis_device(Real *&d_in, Real *&d_out, int n0, int n1, int n2, int axis,
                                     Real sign_val, [[maybe_unused]] int dev,
                                     int max_team_threads = 256) {
  // Step 1: Precompute axis strides and power-of-two shift/mask factors for line decoding.
  const int axis_n = (axis == 0) ? n0 : ((axis == 1) ? n1 : n2);
  const std::size_t n_tot =
      static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1) * static_cast<std::size_t>(n2);
  const std::size_t n_bf = n_tot >> 1;
  const int half_n = axis_n >> 1;
  const std::size_t stride_axis =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(n0)
                                 : static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1));
  const int n_other0 = (axis == 0) ? n1 : n0;
  const std::size_t stride_o0 = (axis == 0) ? static_cast<std::size_t>(n0) : std::size_t(1);
  const std::size_t stride_o1 = (axis == 2)
                                    ? static_cast<std::size_t>(n0)
                                    : static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1);
  const int sh_bf = log2_pow2(half_n);
  const std::size_t mask_bf = static_cast<std::size_t>(half_n - 1);
  const int sh_o0 = log2_pow2(n_other0);
  const std::size_t mask_o0 = static_cast<std::size_t>(n_other0 - 1);
  const Real pi_val = static_cast<Real>(pi);

  // Step 2: Single-launch 1D Cooley-Tukey radix-2 FFT for power-of-two axes <= 512: runs
  // all log2(axis_n) stages in team-private shared memory (512*2*sizeof(Real): 4 KiB FP32,
  // 8 KiB FP64) with 1 global pass instead of log2(N) ping-pong passes, using strided `bb`
  // loops over `[0, half_n)` so any OpenMP thread cap (`nth < half_n`) covers all butterflies.
  if (axis_n >= 2 && axis_n <= 512 && (axis_n & (axis_n - 1)) == 0) {
    const int log2_n = log2_pow2(axis_n);
    const std::size_t n_lines = n_tot / static_cast<std::size_t>(axis_n);
#ifdef _OPENMP
    const int req_nth =
        (max_team_threads > 0 && max_team_threads < half_n) ? max_team_threads : half_n;
#endif
    Real *data = d_in;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active()) {
      enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute num_teams(n_lines) thread_limit(req_nth) device(dev)       \
    is_device_ptr(data) firstprivate(n_lines, axis_n, half_n, req_nth, log2_n, sh_o0, mask_o0, \
                                         stride_axis, stride_o0, stride_o1, sign_val, pi_val)
      for (std::size_t line_id = 0; line_id < n_lines; ++line_id) {
        Real s_re[512];
        Real s_im[512];
        const std::size_t o1 = line_id >> sh_o0;
        const std::size_t o0 = line_id & mask_o0;
        const std::size_t base = o1 * stride_o1 + o0 * stride_o0;
#pragma omp parallel num_threads(req_nth)
        {
          const int tid = omp_get_thread_num();
          const int nth = omp_get_num_threads();
          // Bit-reversed load into team-private shared arrays via strided butterfly loop.
          auto bit_rev = [log2_n](int x) noexcept -> int {
            int r = 0;
            for (int k = 0; k < log2_n; ++k) {
              r = (r << 1) | ((x >> k) & 1);
            }
            return r;
          };
          for (int bb = tid; bb < half_n; bb += nth) {
            const std::size_t in0 = base + static_cast<std::size_t>(bb) * stride_axis;
            const std::size_t in1 = base + static_cast<std::size_t>(bb + half_n) * stride_axis;
            const int r0 = bit_rev(bb);
            const int r1 = bit_rev(bb + half_n);
            s_re[r0] = data[2u * in0];
            s_im[r0] = data[2u * in0 + 1u];
            s_re[r1] = data[2u * in1];
            s_im[r1] = data[2u * in1 + 1u];
          }
#pragma omp barrier

          // Cooley-Tukey radix-2 stages: `m` doubles butterfly half-span each barrier phase.
          for (int m = 1; m < axis_n; m <<= 1) {
            const Real ang_step = sign_val * pi_val / static_cast<Real>(m);
            for (int bb = tid; bb < half_n; bb += nth) {
              const int q = bb & (m - 1);
              const int i0 = ((bb - q) << 1) + q;
              const int i1 = i0 + m;
              const Real theta = static_cast<Real>(q) * ang_step;
              const Real wr = std::cos(theta);
              const Real wi = std::sin(theta);
              const Real ur = s_re[i0];
              const Real ui = s_im[i0];
              const Real vr = s_re[i1];
              const Real vi = s_im[i1];
              const Real tr = wr * vr - wi * vi;
              const Real ti = wr * vi + wi * vr;
              s_re[i0] = ur + tr;
              s_im[i0] = ui + ti;
              s_re[i1] = ur - tr;
              s_im[i1] = ui - ti;
            }
#pragma omp barrier
          }

          // Store transformed line back to interleaved global buffer in natural order.
          for (int bb = tid; bb < half_n; bb += nth) {
            const std::size_t in0 = base + static_cast<std::size_t>(bb) * stride_axis;
            const std::size_t in1 = base + static_cast<std::size_t>(bb + half_n) * stride_axis;
            data[2u * in0] = s_re[bb];
            data[2u * in0 + 1u] = s_im[bb];
            data[2u * in1] = s_re[bb + half_n];
            data[2u * in1 + 1u] = s_im[bb + half_n];
          }
        }
      }
      return;
    }
#endif
    // Host fallback matching the GPU team-shared Cooley-Tukey bit-reversal and stage order.
    for (std::size_t line_id = 0; line_id < n_lines; ++line_id) {
      Real s_re[512];
      Real s_im[512];
      const std::size_t o1 = line_id >> sh_o0;
      const std::size_t o0 = line_id & mask_o0;
      const std::size_t base = o1 * stride_o1 + o0 * stride_o0;
#ifdef _OPENMP
#pragma omp parallel num_threads(req_nth)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
#else
        const int tid = 0;
        const int nth = 1;
#endif
        // Bit-reversed load into team-private arrays on CPU fallback.
        auto bit_rev = [log2_n](int x) noexcept -> int {
          int r = 0;
          for (int k = 0; k < log2_n; ++k) {
            r = (r << 1) | ((x >> k) & 1);
          }
          return r;
        };
        for (int bb = tid; bb < half_n; bb += nth) {
          const std::size_t in0 = base + static_cast<std::size_t>(bb) * stride_axis;
          const std::size_t in1 = base + static_cast<std::size_t>(bb + half_n) * stride_axis;
          const int r0 = bit_rev(bb);
          const int r1 = bit_rev(bb + half_n);
          s_re[r0] = data[2u * in0];
          s_im[r0] = data[2u * in0 + 1u];
          s_re[r1] = data[2u * in1];
          s_im[r1] = data[2u * in1 + 1u];
        }
#ifdef _OPENMP
#pragma omp barrier
#endif

        // Cooley-Tukey radix-2 stages synchronized across team threads between spans.
        for (int m = 1; m < axis_n; m <<= 1) {
          const Real ang_step = sign_val * pi_val / static_cast<Real>(m);
          for (int bb = tid; bb < half_n; bb += nth) {
            const int q = bb & (m - 1);
            const int i0 = ((bb - q) << 1) + q;
            const int i1 = i0 + m;
            const Real theta = static_cast<Real>(q) * ang_step;
            const Real wr = std::cos(theta);
            const Real wi = std::sin(theta);
            const Real ur = s_re[i0];
            const Real ui = s_im[i0];
            const Real vr = s_re[i1];
            const Real vi = s_im[i1];
            const Real tr = wr * vr - wi * vi;
            const Real ti = wr * vi + wi * vr;
            s_re[i0] = ur + tr;
            s_im[i0] = ui + ti;
            s_re[i1] = ur - tr;
            s_im[i1] = ui - ti;
          }
#ifdef _OPENMP
#pragma omp barrier
#endif
        }

        // Write natural-order interleaved `(re, im)` output back to `data`.
        for (int bb = tid; bb < half_n; bb += nth) {
          const std::size_t in0 = base + static_cast<std::size_t>(bb) * stride_axis;
          const std::size_t in1 = base + static_cast<std::size_t>(bb + half_n) * stride_axis;
          data[2u * in0] = s_re[bb];
          data[2u * in0 + 1u] = s_im[bb];
          data[2u * in1] = s_re[bb + half_n];
          data[2u * in1 + 1u] = s_im[bb + half_n];
        }
      }
    }
    return;
  }

  // Step 3: Multi-pass Stockham auto-sort radix-2 fallback for axis_n > 512.
  // At stage half-span `m`, butterfly `b` reads (b, b + half_n) and writes
  // (2*k + q, 2*k + q + m) where `q = b mod m` and `k = b - q`.
  for (int m = 1; m < axis_n; m <<= 1) {
    const Real ang_step = sign_val * pi_val / static_cast<Real>(m);
    const Real *src = d_in;
    Real *dst = d_out;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active()) {
      enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)            \
    is_device_ptr(src, dst) firstprivate(n_bf, sh_bf, mask_bf, sh_o0, mask_o0, half_n, m, \
                                             ang_step, stride_axis, stride_o0, stride_o1)
      // Device Stockham butterfly stage: one thread per pair across all 1D lines.
      for (std::size_t idx = 0; idx < n_bf; ++idx) {
        const std::size_t line_id = idx >> sh_bf;
        const int b = static_cast<int>(idx & mask_bf);
        const std::size_t o1 = line_id >> sh_o0;
        const std::size_t o0 = line_id & mask_o0;
        const std::size_t base = o1 * stride_o1 + o0 * stride_o0;

        // Stockham auto-sort input/output scatter offsets and twiddle `exp(i*q*ang_step)`.
        const int q = b & (m - 1);
        const int k = b - q;
        const std::size_t in0 = base + static_cast<std::size_t>(b) * stride_axis;
        const std::size_t in1 = base + static_cast<std::size_t>(b + half_n) * stride_axis;
        const std::size_t out0 = base + static_cast<std::size_t>(2 * k + q) * stride_axis;
        const std::size_t out1 = base + static_cast<std::size_t>(2 * k + q + m) * stride_axis;

        const Real theta = static_cast<Real>(q) * ang_step;
        const Real wr = std::cos(theta);
        const Real wi = std::sin(theta);

        const Real ur = src[2u * in0];
        const Real ui = src[2u * in0 + 1u];
        const Real vr = src[2u * in1];
        const Real vi = src[2u * in1 + 1u];

        const Real tr = vr * wr - vi * wi;
        const Real ti = vr * wi + vi * wr;

        dst[2u * out0] = ur + tr;
        dst[2u * out0 + 1u] = ui + ti;
        dst[2u * out1] = ur - tr;
        dst[2u * out1 + 1u] = ui - ti;
      }
    } else
#endif
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      // Host Stockham stage loop mirrors the device auto-sort butterfly indexing verbatim.
      for (std::size_t idx = 0; idx < n_bf; ++idx) {
        const std::size_t line_id = idx >> sh_bf;
        const int b = static_cast<int>(idx & mask_bf);
        const std::size_t o1 = line_id >> sh_o0;
        const std::size_t o0 = line_id & mask_o0;
        const std::size_t base = o1 * stride_o1 + o0 * stride_o0;

        const int q = b & (m - 1);
        const int k = b - q;
        const std::size_t in0 = base + static_cast<std::size_t>(b) * stride_axis;
        const std::size_t in1 = base + static_cast<std::size_t>(b + half_n) * stride_axis;
        const std::size_t out0 = base + static_cast<std::size_t>(2 * k + q) * stride_axis;
        const std::size_t out1 = base + static_cast<std::size_t>(2 * k + q + m) * stride_axis;

        const Real theta = static_cast<Real>(q) * ang_step;
        const Real wr = std::cos(theta);
        const Real wi = std::sin(theta);

        const Real ur = src[2u * in0];
        const Real ui = src[2u * in0 + 1u];
        const Real vr = src[2u * in1];
        const Real vi = src[2u * in1 + 1u];

        const Real tr = vr * wr - vi * wi;
        const Real ti = vr * wi + vi * wr;

        dst[2u * out0] = ur + tr;
        dst[2u * out0 + 1u] = ui + ti;
        dst[2u * out1] = ur - tr;
        dst[2u * out1 + 1u] = ui - ti;
      }
    }
    // Swap ping-pong buffers so `d_in` always holds the latest stage output on exit.
    Real *tmp = d_in;
    d_in = d_out;
    d_out = tmp;
  }
}

}  // namespace enzo::fft

#endif  // ENZO_DEVICE_FFT_H_
