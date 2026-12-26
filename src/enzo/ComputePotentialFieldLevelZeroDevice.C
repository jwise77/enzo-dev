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
#include "EnzoTarget.h"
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

}  // namespace

/*
 * EnzoComputePotentialLevelZeroGpuFFT
 *
 * Purpose: Solve the level-0 periodic 3D Poisson equation directly on the GPU
 * for single-rank non-USM OpenMP target offload runs without host-device data
 * transfers of GravitatingMassField or PotentialField.
 *
 * Governing Equations & Discretization:
 *   Solves nabla^2 phi = coef * rho in Fourier space via periodic Green's
 *   function multiplier -coef / (k_x^2 + k_y^2 + k_z^2) with k_m = 2*pi*m / L
 *   (wrapping modes > N/2 to -(N - m) and zeroing the k=0 DC mode), normalized
 *   by 1 / (n0 * n1 * n2).
 *
 * Algorithm Steps:
 *   Step 1: Validate single-rank 3D periodic power-of-two domain and gather
 *           each grid's active GravitatingMassField interior into d_buf_a.
 *   Step 2: Execute forward 3D Stockham FFT (X -> Y -> Z).
 *   Step 3: Apply the periodic Green's function multiplier and FFT norm.
 *   Step 4: Execute inverse 3D Stockham FFT (X -> Y -> Z).
 *   Step 5: Scatter the real potential (including periodic ghost zones) into
 *           each grid's device PotentialField slab and free scratch slabs.
 *
 * OpenMP / GPU Residency: Expects single-rank GPU offload with non-USM memory;
 * returns false to fall back to the CPU solver when preconditions fail.
 */
bool EnzoComputePotentialLevelZeroGpuFFT([[maybe_unused]] TopGridData *MetaData,
                                         [[maybe_unused]] HierarchyEntry *Grids[],
                                         [[maybe_unused]] int NumberOfGrids,
                                         [[maybe_unused]] Real coef) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled() ||
      MetaData == nullptr || Grids == nullptr || NumberOfGrids <= 0 || MetaData->TopGridRank != 3 ||
      MetaData->GravityBoundary != TopGridPeriodic || NumberOfProcessors != 1) {
    return false;
  }

  grid *g0 = Grids[0]->GridData;
  const FLOAT cs = g0->ReturnGravitatingMassFieldCellSize();
  if (cs <= FLOAT(0.0)) {
    return false;
  }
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

  /* Step 1a: Build per-grid device descriptors and verify GPU residency. */
  std::vector<L0FftGridDesc> h_descs;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi]->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber || g->GetGridRank() != 3) {
      return false;
    }
    int rank = 0;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);

    const int gd0 = g->ReturnGravitatingMassFieldDimension(0);
    const int gd1 = g->ReturnGravitatingMassFieldDimension(1);
    const int gd2 = g->ReturnGravitatingMassFieldDimension(2);
    const int pot_sz = gd0 * gd1 * gd2;
    if (pot_sz <= 0) {
      return false;
    }

    /* Ensure GravitatingMassField is readable and PotentialField slab exists
       on device before recording device pointers in L0FftGridDesc. */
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
    d.dstart0 = enzo::nint((left[0] - DomainLeftEdge[0]) / cs);
    d.dstart1 = enzo::nint((left[1] - DomainLeftEdge[1]) / cs);
    d.dstart2 = enzo::nint((left[2] - DomainLeftEdge[2]) / cs);
    d.act0 = g->GetGridEndIndex(0) - g->GetGridStartIndex(0) + 1;
    d.act1 = g->GetGridEndIndex(1) - g->GetGridStartIndex(1) + 1;
    d.act2 = g->GetGridEndIndex(2) - g->GetGridStartIndex(2) + 1;
    h_descs.push_back(d);
  }

  /* Allocate ping-pong complex device slabs from persistent device pool. */
  const std::size_t n_tot =
      static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1) * static_cast<std::size_t>(n2);
  const std::size_t cplx_bytes = n_tot * 2u * sizeof(Real);

  Real *d_buf_a = static_cast<Real *>(enzo::device_pool::alloc_device_slab(cplx_bytes));
  Real *d_buf_b = static_cast<Real *>(enzo::device_pool::alloc_device_slab(cplx_bytes));

  /* Step 1b: Gather GravitatingMassField interior into complex d_buf_a. */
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

  /* Step 2: Forward 3D Stockham FFT (X -> Y -> Z). */
  const int dev = enzo::target::target_device();
  Real *d_cur = d_buf_a;
  Real *d_tmp = d_buf_b;
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(-1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 1, Real(-1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 2, Real(-1.0), dev);

  /* Step 3: Multiply by periodic Green's function and 1/(n0*n1*n2) norm. */
  const Real twopi = Real(2.0) * static_cast<Real>(pi);
  const Real kfac0 = twopi / dom_size0;
  const Real kfac1 = twopi / dom_size1;
  const Real kfac2 = twopi / dom_size2;
  const Real norm_coef = coef / static_cast<Real>(n_tot);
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

  /* Step 4: Inverse 3D Stockham FFT (X -> Y -> Z). */
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 1, Real(1.0), dev);
  enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 2, Real(1.0), dev);

  /* Step 5: Scatter real part of periodic potential (interior + periodic ghost
     zones) directly into each L0 grid's device PotentialField slab. */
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

  enzo::device_pool::free_device_slab(d_buf_b, cplx_bytes);
  enzo::device_pool::free_device_slab(d_buf_a, cplx_bytes);
  return true;
#else
  return false;
#endif
}
