/***********************************************************************
/
/  LEVEL-0 PERIODIC POISSON SOLVER (PURE OPENMP-TARGET 3D STOCKHAM FFT)
/
/  PURPOSE:
/    Single-rank GPU-resident periodic root-grid gravity solver using
/    EnzoDeviceFFT.h. Keeps GravitatingMassField and PotentialField
/    (including periodic ghost zones) on the GPU with zero H2D/D2H copy.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceFFT.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "mpi/EnzoMpi.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

namespace {

struct L0FftGridDesc {
  const Real *d_gmf;
  Real *d_pot;
  int gdim0, gdim1, gdim2;
  int gstart0, gstart1, gstart2;
  int dstart0, dstart1, dstart2;
  int act0, act1, act2;
};

struct L0FftActiveCount {
  ENZO_BEGIN_DECLARE_TARGET
  inline std::int32_t operator()(const L0FftGridDesc &g) const noexcept {
    return static_cast<std::int32_t>(g.act0 * g.act1 * g.act2);
  }
  ENZO_END_DECLARE_TARGET
};

struct L0FftFullCount {
  ENZO_BEGIN_DECLARE_TARGET
  inline std::int32_t operator()(const L0FftGridDesc &g) const noexcept {
    return static_cast<std::int32_t>(g.gdim0 * g.gdim1 * g.gdim2);
  }
  ENZO_END_DECLARE_TARGET
};

struct L0RemoteBoxDesc {
  int dstart0 = 0;
  int dstart1 = 0;
  int dstart2 = 0;
  int act0 = 0;
  int act1 = 0;
  int act2 = 0;
  std::size_t buf_off = 0;
};

struct L0RemoteBoxCount {
  ENZO_BEGIN_DECLARE_TARGET
  inline std::int32_t operator()(const L0RemoteBoxDesc &rb) const noexcept {
    return static_cast<std::int32_t>(rb.act0 * rb.act1 * rb.act2);
  }
  ENZO_END_DECLARE_TARGET
};

}  // namespace

/*
 * EnzoComputePotentialLevelZeroGpuFFT
 *
 * Purpose:
 *   Solves the level-0 periodic 3D Poisson equation directly on the GPU via a
 *   device-resident 3D Stockham FFT (EnzoDeviceFFT.h) for single-rank and
 *   multi-rank non-USM OpenMP target offload runs.
 *
 * Governing Equations & Discretization:
 *   Solves nabla^2 phi = coef * rho in Fourier space using the periodic Green's
 *   function multiplier -coef / (k_x^2 + k_y^2 + k_z^2) with k_m = 2*pi*m / L
 *   (wrapping modes > N/2 to -(N - m) and zeroing the k = 0 DC mode), folded
 *   with the 1 / (n0 * n1 * n2) inverse-FFT normalization.
 *
 * Algorithm Steps:
 *   Step 1: Validate 3D periodic power-of-two root grid and build per-grid
 *           device descriptors (plus per-rank box lists for MPI runs).
 *   Step 2: Gather local GravitatingMassField interiors into complex d_buf_a;
 *           on multi-rank runs, exchange interiors via MPI_Allgatherv and
 *           upload only remote ranks' slices into d_buf_a.
 *   Step 3: Execute forward 3D Stockham FFT (X -> Y -> Z).
 *   Step 4: Multiply Fourier modes by the normalized periodic Green's function.
 *   Step 5: Execute inverse 3D Stockham FFT (X -> Y -> Z) and scatter real
 *           potential (including periodic ghost zones) into local device slabs.
 *
 * MPI / OpenMP / GPU Residency:
 *   Requires non-USM OpenMP target offload; multi-rank runs fall back to the
 *   CPU solver if the full complex FFT slab exceeds 256 MiB. Keeps local
 *   GravitatingMassField and PotentialField device-resident via RequireOnDevice.
 */
bool EnzoComputePotentialLevelZeroGpuFFT([[maybe_unused]] TopGridData *MetaData,
                                         [[maybe_unused]] HierarchyEntry *Grids[],
                                         [[maybe_unused]] int NumberOfGrids,
                                         [[maybe_unused]] Real coef) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled() ||
      MetaData == nullptr || Grids == nullptr || NumberOfGrids <= 0 || MetaData->TopGridRank != 3 ||
      MetaData->GravityBoundary != TopGridPeriodic) {
    return false;
  }
#ifndef USE_MPI
  if (NumberOfProcessors != 1) {
    return false;
  }
#endif

  // Step 1: Validate power-of-two root grid dimensions and multi-rank memory cap.
  grid *g0 = nullptr;
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    if (Grids[gi] != nullptr && Grids[gi]->GridData != nullptr &&
        Grids[gi]->GridData->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
      g0 = Grids[gi]->GridData;
      break;
    }
  }
  if (g0 == nullptr) {
    return false;
  }
  const FLOAT cs = g0->ReturnGravitatingMassFieldCellSize();
  const Real dom_size0 = static_cast<Real>(DomainRightEdge[0] - DomainLeftEdge[0]);
  const Real dom_size1 = static_cast<Real>(DomainRightEdge[1] - DomainLeftEdge[1]);
  const Real dom_size2 = static_cast<Real>(DomainRightEdge[2] - DomainLeftEdge[2]);
  const int n0 = enzo::nint((DomainRightEdge[0] - DomainLeftEdge[0]) / cs);
  const int n1 = enzo::nint((DomainRightEdge[1] - DomainLeftEdge[1]) / cs);
  const int n2 = enzo::nint((DomainRightEdge[2] - DomainLeftEdge[2]) / cs);
  if (!enzo::fft::is_power_of_two(n0) || !enzo::fft::is_power_of_two(n1) ||
      !enzo::fft::is_power_of_two(n2)) {
    return false;
  }

  const std::size_t n_tot =
      static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1) * static_cast<std::size_t>(n2);
  const std::size_t cplx_bytes = n_tot * 2u * sizeof(Real);
  constexpr std::size_t kMultiRankMaxCplxBytes = 256ull * 1024ull * 1024ull;
  if (NumberOfProcessors > 1 && cplx_bytes > kMultiRankMaxCplxBytes) {
    return false;
  }

  // Record global per-rank interior box layouts and verify local GPU residency.
  std::vector<L0FftGridDesc> h_descs;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<int> rank_counts(static_cast<std::size_t>(nranks), 0);
  std::vector<std::vector<L0RemoteBoxDesc>> boxes_by_rank(static_cast<std::size_t>(nranks));

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi]->GridData;
    if (g == nullptr || g->GetGridRank() != 3) {
      return false;
    }
    int rank = 0;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    const int dstart0 = enzo::nint((left[0] - DomainLeftEdge[0]) / cs);
    const int dstart1 = enzo::nint((left[1] - DomainLeftEdge[1]) / cs);
    const int dstart2 = enzo::nint((left[2] - DomainLeftEdge[2]) / cs);
    const int act0 = g->GetGridEndIndex(0) - g->GetGridStartIndex(0) + 1;
    const int act1 = g->GetGridEndIndex(1) - g->GetGridStartIndex(1) + 1;
    const int act2 = g->GetGridEndIndex(2) - g->GetGridStartIndex(2) + 1;
    const int nact = act0 * act1 * act2;
    const int proc = g->ReturnProcessorNumber();

    if (NumberOfProcessors > 1) {
      L0RemoteBoxDesc rb{};
      rb.dstart0 = dstart0;
      rb.dstart1 = dstart1;
      rb.dstart2 = dstart2;
      rb.act0 = act0;
      rb.act1 = act1;
      rb.act2 = act2;
      rb.buf_off = static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(proc)]);
      boxes_by_rank[static_cast<std::size_t>(proc)].push_back(rb);
      rank_counts[static_cast<std::size_t>(proc)] += nact;
    }

    if (proc != MyProcessorNumber) {
      continue;
    }

    // Ensure local GMF is device-resident and allocate/overwrite PotentialField slab.
    const int gd0 = g->ReturnGravitatingMassFieldDimension(0);
    const int gd1 = g->ReturnGravitatingMassFieldDimension(1);
    const int gd2 = g->ReturnGravitatingMassFieldDimension(2);
    const int pot_sz = gd0 * gd1 * gd2;
    if (pot_sz <= 0) {
      return false;
    }

    g->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
    g->EnsurePotentialSlab(pot_sz, false);
    g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
    const Real *d_gmf = g->GetDeviceGravitatingMassField();
    Real *d_pot = g->GetDevicePotentialField();
    if (d_gmf == nullptr || d_pot == nullptr) {
      return false;
    }

    L0FftGridDesc d{};
    d.d_gmf = d_gmf;
    d.d_pot = d_pot;
    d.gdim0 = gd0;
    d.gdim1 = gd1;
    d.gdim2 = gd2;
    d.gstart0 = enzo::nint((left[0] - g->ReturnGravitatingMassFieldLeftEdge(0)) / cs);
    d.gstart1 = enzo::nint((left[1] - g->ReturnGravitatingMassFieldLeftEdge(1)) / cs);
    d.gstart2 = enzo::nint((left[2] - g->ReturnGravitatingMassFieldLeftEdge(2)) / cs);
    d.dstart0 = dstart0;
    d.dstart1 = dstart1;
    d.dstart2 = dstart2;
    d.act0 = act0;
    d.act1 = act1;
    d.act2 = act2;
    h_descs.push_back(d);
  }

  // Allocate ping-pong complex FFT slabs; zero-fill only if ranks omit cells.
  std::size_t tot_all = 0;
  for (int r = 0; r < nranks; ++r) {
    tot_all += static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(r)]);
  }
  const bool need_zero = (NumberOfProcessors > 1 && tot_all < n_tot);
  enzo::staging::ScopedDeviceSlab buf_a_slab(cplx_bytes, /*zero_fill=*/need_zero);
  enzo::staging::ScopedDeviceSlab buf_b_slab(cplx_bytes, /*zero_fill=*/false);
  Real *d_buf_a = buf_a_slab.as<Real>();
  Real *d_buf_b = buf_b_slab.as<Real>();

  // Step 2: Gather local L0 GravitatingMassField interiors into complex d_buf_a.
  if (!h_descs.empty()) {
    enzo::batch::launch_tiled_items<256>(
        h_descs, L0FftActiveCount{},
        [d_buf_a, n0, n1](const L0FftGridDesc &g, std::int32_t, std::int32_t c) noexcept {
          int i = 0;
          int j = 0;
          int k = 0;
          enzo::geo::unflatten_3d_plane(c, g.act0, g.act0 * g.act1, i, j, k);
          const std::size_t sidx = enzo::geo::grid_offset_3d(i + g.gstart0, j + g.gstart1,
                                                             k + g.gstart2, g.gdim0, g.gdim1);
          const std::size_t didx =
              enzo::geo::grid_offset_3d(i + g.dstart0, j + g.dstart1, k + g.dstart2, n0, n1);
          d_buf_a[2u * didx] = g.d_gmf[sidx];
          d_buf_a[2u * didx + 1u] = Real(0.0);
        });
  }

#ifdef USE_MPI
  // Multi-rank path: pack local interiors on device, gather across ranks, upload remote boxes.
  if (NumberOfProcessors > 1) {
    const int my_count = rank_counts[static_cast<std::size_t>(MyProcessorNumber)];
    std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::size_t running = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] = static_cast<int>(running);
      running += static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(r)]);
    }

    enzo::mpi::SendRecvSlabPair<Real> send_slab(static_cast<std::size_t>(my_count),
                                                /*on_dev=*/true);
    if (my_count > 0) {
      const auto &h_local_boxes = boxes_by_rank[static_cast<std::size_t>(MyProcessorNumber)];
      enzo::staging::StagingPack lpack;
      const auto s_lb = lpack.reserve(h_local_boxes);
      lpack.allocate();
      lpack.copy_in(s_lb, h_local_boxes);
      lpack.upload(0, enzo::target::FieldGroupIndex::kCount);
      const auto *d_lb = lpack.device_ptr(s_lb);
      Real *d_send = send_slab.device_ptr();
      enzo::batch::launch_tiled_items<256>(
          h_descs, L0FftActiveCount{},
          [d_lb, d_send](const L0FftGridDesc &g, std::int32_t gi, std::int32_t c) noexcept {
            int i = 0;
            int j = 0;
            int k = 0;
            enzo::geo::unflatten_3d_plane(c, g.act0, g.act0 * g.act1, i, j, k);
            const std::size_t sidx = enzo::geo::grid_offset_3d(i + g.gstart0, j + g.gstart1,
                                                               k + g.gstart2, g.gdim0, g.gdim1);
            d_send[d_lb[gi].buf_off + static_cast<std::size_t>(c)] = g.d_gmf[sidx];
          });
      send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMass);
    }

    Real *h_all = static_cast<Real *>(enzo::device_pool::alloc_host_slab(tot_all * sizeof(Real)));
    MPI_Allgatherv(send_slab.mpi_ptr(), my_count, enzo::mpi_type<Real>(), h_all, rank_counts.data(),
                   displs.data(), enzo::mpi_type<Real>(), MPI_COMM_WORLD);

    // Upload only remote ranks' contiguous slices (local grids are already in d_buf_a).
    const std::size_t remote_elems = tot_all - static_cast<std::size_t>(my_count);
    if (remote_elems > 0) {
      enzo::staging::ScopedDeviceSlab rem_slab(remote_elems * sizeof(Real), /*zero_fill=*/false);
      Real *d_rem = rem_slab.as<Real>();
      std::size_t rem_off = 0;
      std::vector<L0RemoteBoxDesc> h_remote_boxes;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        if (r == MyProcessorNumber || rank_counts[static_cast<std::size_t>(r)] <= 0) {
          continue;
        }
        const std::size_t r_cnt =
            static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(r)]);
        enzo::device_pool::memcpy_h2d(d_rem + rem_off, h_all + displs[static_cast<std::size_t>(r)],
                                      r_cnt * sizeof(Real), 0,
                                      enzo::target::FieldGroupIndex::kGravMass);
        for (L0RemoteBoxDesc rb : boxes_by_rank[static_cast<std::size_t>(r)]) {
          rb.buf_off += rem_off;
          h_remote_boxes.push_back(rb);
        }
        rem_off += r_cnt;
      }

      if (!h_remote_boxes.empty()) {
        enzo::batch::launch_tiled_items<256>(
            h_remote_boxes, L0RemoteBoxCount{},
            [d_rem, d_buf_a, n0, n1](const L0RemoteBoxDesc &rb, std::int32_t,
                                     std::int32_t c) noexcept {
              int i = 0;
              int j = 0;
              int k = 0;
              enzo::geo::unflatten_3d_plane(c, rb.act0, rb.act0 * rb.act1, i, j, k);
              const std::size_t didx =
                  enzo::geo::grid_offset_3d(i + rb.dstart0, j + rb.dstart1, k + rb.dstart2, n0, n1);
              d_buf_a[2u * didx] = d_rem[rb.buf_off + static_cast<std::size_t>(c)];
              d_buf_a[2u * didx + 1u] = Real(0.0);
            });
      }
    }
    enzo::device_pool::free_host_slab(h_all, tot_all * sizeof(Real));
  }
#endif  // USE_MPI

  // Step 3: Forward 3D Stockham FFT (X -> Y -> Z).
  const int dev = enzo::target::target_device();
  Real *d_cur = d_buf_a;
  Real *d_tmp = d_buf_b;
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(-1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 1, Real(-1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 2, Real(-1.0), dev);

  // Step 4: Multiply by periodic Green's function combined with 1/(n0*n1*n2) norm.
  const Real twopi = Real(2.0) * static_cast<Real>(pi);
  const Real kfac0 = twopi / dom_size0;
  const Real kfac1 = twopi / dom_size1;
  const Real kfac2 = twopi / dom_size2;
  const Real norm_coef = coef / static_cast<Real>(n_tot);
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_cur) firstprivate(n_tot, n0, n1, n2, kfac0, kfac1, kfac2, norm_coef)
  for (std::size_t idx = 0; idx < n_tot; ++idx) {
    const std::size_t plane = static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1);
    const int k_raw = static_cast<int>(idx / plane);
    const std::size_t rem = idx - static_cast<std::size_t>(k_raw) * plane;
    const int j_raw = static_cast<int>(rem / static_cast<std::size_t>(n0));
    const int i_raw =
        static_cast<int>(rem - static_cast<std::size_t>(j_raw) * static_cast<std::size_t>(n0));
    // Periodic DFT wavenumber wrapping (modes > N/2 map to negative frequencies -(N - m),
    // matching grid::PreparePeriodicGreensFunction).
    const int ii = (i_raw > n0 / 2) ? (i_raw - n0) : i_raw;
    const int jj = (j_raw > n1 / 2) ? (j_raw - n1) : j_raw;
    const int kk = (k_raw > n2 / 2) ? (k_raw - n2) : k_raw;
    const Real kx = static_cast<Real>(ii) * kfac0;
    const Real ky = static_cast<Real>(jj) * kfac1;
    const Real kz = static_cast<Real>(kk) * kfac2;
    const Real ksqr = kx * kx + ky * ky + kz * kz;
    const Real mult = (ksqr == Real(0.0)) ? Real(0.0) : (-norm_coef / ksqr);
    d_cur[2u * idx] *= mult;
    d_cur[2u * idx + 1u] *= mult;
  }

  // Step 5: Inverse 3D Stockham FFT (X -> Y -> Z) and scatter into local PotentialField slabs.
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 1, Real(1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 2, Real(1.0), dev);

  // 5) Scatter real part of periodic potential (interior + periodic ghost zones)
  // directly into each L0 grid's device PotentialField slab (0 B D2H/H2D).
  enzo::batch::launch_tiled_items<256>(
      h_descs, L0FftFullCount{},
      [d_cur, n0, n1, n2](const L0FftGridDesc &g, std::int32_t, std::int32_t c) noexcept {
        int i = 0;
        int j = 0;
        int k = 0;
        enzo::geo::unflatten_3d_plane(c, g.gdim0, g.gdim0 * g.gdim1, i, j, k);
        int gx = (g.dstart0 + i - g.gstart0) % n0;
        if (gx < 0) {
          gx += n0;
        }
        int gy = (g.dstart1 + j - g.gstart1) % n1;
        if (gy < 0) {
          gy += n1;
        }
        int gz = (g.dstart2 + k - g.gstart2) % n2;
        if (gz < 0) {
          gz += n2;
        }
        const std::size_t sidx = enzo::geo::grid_offset_3d(gx, gy, gz, n0, n1);
        g.d_pot[c] = d_cur[2u * sidx];
      });

  return true;
#else
  return false;
#endif
}
