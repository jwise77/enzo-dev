/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU NON-IDEAL MHD & VISCOSITY SOLVER
/
/  PURPOSE:
/    Implements grid::AddResistivity, grid::AddAmbipolarDiffusion,
/    grid::AddViscosity, grid::ComputeResistivity, grid::ComputeViscosity,
/    and level-batched wrappers (*Batch) using pure-value kernels in
/    src/enzo/rk/RkKernels.h with pooled device/scratch workspaces and
/    double-precomputed unit prefactors (zero FP32 overflow).
/
************************************************************************/

#include <cmath>
#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "phys_constants.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

namespace {

// Builds the POD parameter bundle for non-ideal MHD and viscosity kernels at
// simulation `time` (code units). Precomputes CGS-to-code unit prefactors in
// double precision to prevent FP32 overflow on high-resolution zoom grids.
// Host-only; reads global physics/unit parameters and calls ENZO_FAIL if
// UseViscosity == 2 is paired with an unsupported ExternalGravity mode.
enzo::rk::NonIdealMHDParams build_nonideal_params(FLOAT time) {
  enzo::rk::NonIdealMHDParams np{};
  np.eos_p = enzo::eos::make_params_at_time(EOSType, time);
  np.use_viscosity = UseViscosity;
  np.viscosity_coeff = ViscosityCoefficient;
  np.tiny_val = tiny_number;
  np.mu = Mu;

  Real denu = Real(1.0), lenu = Real(1.0), tempu = Real(1.0), tu = Real(1.0), velu = Real(1.0);
  GetUnits(&denu, &lenu, &tempu, &tu, &velu, time);
  const double den_d = static_cast<double>(denu);
  const double len_d = static_cast<double>(lenu);
  const double tim_d = static_cast<double>(tu);
  np.nH2_pref = den_d / (static_cast<double>(Mu) * enzo::phys::mh);
  np.temp_units = static_cast<double>(tempu);
  np.inv_res_units = tim_d / (len_d * len_d);
  np.ad_pref = (1.4 / (3.5e13 * 3.0e-16)) / (tim_d * std::sqrt(den_d));
  np.time_units = tim_d;
  if (UseViscosity == 2) {
    double M = 0.0;
    if (ExternalGravity == 4) {
      M = 2.0 * static_cast<double>(ExternalGravityDensity) * enzo::phys::SolarMass;
    } else if (ExternalGravity == 5) {
      M = static_cast<double>(ExternalGravityDensity) * enzo::phys::SolarMass;
    } else {
      ENZO_FAIL("UseViscosity == 2 requires ExternalGravity == 4 or 5.");
    }
    np.omega_gm_len3 = enzo::phys::GravConst * M / (len_d * len_d * len_d);
  }
  return np;
}

// Populates a flat POD grid descriptor (`gd`) for non-ideal MHD/viscosity
// kernels and ensures `g`'s SoA baryon slab is coherent on the target space
// selected by `on_device`. Returns false when the grid has no baryon fields,
// fails field identification, or lacks a valid slab pointer. Host-only.
bool populate_nonideal_desc(grid *g, bool on_device, enzo::rk::NonIdealGridDesc &gd) {
  gd = enzo::rk::NonIdealGridDesc{};
  if (g->ReturnNumberOfBaryonFields() == 0) {
    return false;
  }
  int d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0;
  int b1_n = 0, b2_n = 0, b3_n = 0, phi_n = 0;
  if (g->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n, b3_n, phi_n) ==
      FAIL) {
    return false;
  }
  gd.dens = d_n;
  gd.ge = ge_n;
  gd.te = te_n;
  gd.v1 = v1_n;
  gd.v2 = v2_n;
  gd.v3 = v3_n;
  gd.b1 = b1_n;
  gd.b2 = b2_n;
  gd.b3 = b3_n;
  gd.is_mhd = enzo::eos::is_mhd_active() ? 1 : 0;
  gd.dual_energy = DualEnergyFormalism ? 1 : 0;
  gd.rank = g->GetGridRank();
  gd.active_size = 1;
  gd.total_size = 1;
  // Cache uniform cell spacings, inverse squared metrics, and active/total
  // cell counts (code length) so device kernels never query grid objects.
  for (int d = 0; d < 3; ++d) {
    gd.dims[d] = g->GetGridDimension(d);
    gd.start[d] = g->GetGridStartIndex(d);
    gd.end[d] = g->GetGridEndIndex(d);
    gd.active[d] = (d < gd.rank) ? (gd.end[d] - gd.start[d] + 1) : 1;
    gd.active_size *= gd.active[d];
    gd.total_size *= gd.dims[d];
    gd.left_edge[d] = g->GetGridLeftEdge(d);
    gd.dx[d] = (d < gd.rank) ? static_cast<Real>(g->GetCellWidth(d, 0)) : Real(1.0);
    gd.inv_dx2[d] = (d < gd.rank) ? (Real(1.0) / (gd.dx[d] * gd.dx[d])) : Real(0.0);
  }
  gd.dx_min = gd.dx[0];
  for (int d = 1; d < gd.rank; ++d) {
    gd.dx_min = enzo::min(gd.dx_min, gd.dx[d]);
  }
  gd.inv_4dxdy = (gd.rank > 1) ? (Real(0.25) / (gd.dx[0] * gd.dx[1])) : Real(0.0);
  gd.inv_4dxdz = (gd.rank > 2) ? (Real(0.25) / (gd.dx[0] * gd.dx[2])) : Real(0.0);
  gd.inv_4dydz = (gd.rank > 2) ? (Real(0.25) / (gd.dx[1] * gd.dx[2])) : Real(0.0);
  gd.dt_fixed = g->ReturnTimeStep();

  if (on_device) {
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    gd.baryon_slab = g->GetDeviceBaryonSlab();
  } else {
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    gd.baryon_slab = g->GetBaryonSlabHost();
  }
  gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
  return (gd.baryon_slab != nullptr);
}

// PURPOSE:
//   Advances explicit Ohmic resistive diffusion and Joule heating across one
//   grid over `gd.dt_fixed` (code time) on either CPU host or OpenMP GPU.
//
// GOVERNING EQUATIONS:
//   dB/dt = eta * laplacian(B),  de_tot/dt = d(B^2/2)/dt / rho + eta*|J|^2/rho,
//   with explicit parabolic stability limit dt_res <= 0.3 * dx_min^2 / eta
//   and Ohmic resistivity eta (code units) evaluated once before subcycling.
//
// ALGORITHM:
//   Step 1: Allocate pooled 11-slab double workspace (`eta`, 9 d^2B/dx^2, J^2).
//   Step 2: Compute cellwise eta and min-reduce explicit substep `dt_res`.
//   Step 3: Subcycle two-pass stencil + update kernels until `dt_fixed` elapses,
//           validating finite positive progress and clamping the final substep.
//   Step 4: Return pooled device slab (host scratch releases via ScratchScope).
//
// RESIDENCY & INVARIANTS:
//   Caller guarantees `gd.baryon_slab` is valid on the space matching
//   `on_device`. Dual-energy `ge` receives only the Joule term `eta*|J|^2/rho`.
int run_resistivity_one(const enzo::rk::NonIdealGridDesc &gd, const enzo::rk::NonIdealMHDParams &np,
                        bool on_device) {
  // Step 1: Allocate 11 active-grid double slabs from EnzoDevicePool (GPU) or
  // thread-local RAII ScratchScope (host) to hold eta, d2B, and |J|^2.
  const int n_act = gd.active_size;
  const int ax = gd.active[0];
  const int ay = gd.active[1];
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int plane = d0 * d1;
  const std::size_t ws_elems = static_cast<std::size_t>(n_act) * std::size_t(11);
  const std::size_t ws_bytes = ws_elems * sizeof(double);

  enzo::ScratchScope sc;
  double *ws = on_device ? static_cast<double *>(enzo::device_pool::alloc_device_slab(ws_bytes))
                         : sc.alloc<double>(ws_elems);
  if (ws == nullptr) {
    return FAIL;
  }

  double *eta_buf = ws;
  double *d2bx0 = ws + std::size_t(1) * n_act;
  double *d2bx1 = ws + std::size_t(2) * n_act;
  double *d2bx2 = ws + std::size_t(3) * n_act;
  double *d2by0 = ws + std::size_t(4) * n_act;
  double *d2by1 = ws + std::size_t(5) * n_act;
  double *d2by2 = ws + std::size_t(6) * n_act;
  double *d2bz0 = ws + std::size_t(7) * n_act;
  double *d2bz1 = ws + std::size_t(8) * n_act;
  double *d2bz2 = ws + std::size_t(9) * n_act;
  double *j2_buf = ws + std::size_t(10) * n_act;

  // Step 2: Evaluate eta (code units) on active cells and reduce the explicit
  // diffusive timestep bound `0.3 * dx_min^2 / eta` (GPU path).
  const FLOAT dt_fixed = gd.dt_fixed;
  double dt_res = static_cast<double>(dt_fixed);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device) {
    enzo::exec::detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(eta_buf) reduction(min : dt_res)
    for (int n = 0; n < n_act; ++n) {
      const int ak = n / (ax * ay);
      const int rem = n - ak * ax * ay;
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                      (gd.start[2] + ak) * plane);
      const double eta = static_cast<double>(enzo::rk::compute_resistivity_cell(gd, ig, np));
      eta_buf[n] = eta;
      if (eta > 0.0) {
        const double d1_v =
            0.3 * static_cast<double>(gd.dx_min) / eta * static_cast<double>(gd.dx_min);
        if (d1_v < dt_res) {
          dt_res = d1_v;
        }
      }
    }
  } else
#endif
  {
    // Host mirror of Step 2 resistivity evaluation and dt_res reduction.
    for (int n = 0; n < n_act; ++n) {
      const int ak = n / (ax * ay);
      const int rem = n - ak * ax * ay;
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                      (gd.start[2] + ak) * plane);
      const double eta = static_cast<double>(enzo::rk::compute_resistivity_cell(gd, ig, np));
      eta_buf[n] = eta;
      if (eta > 0.0) {
        const double d1_v =
            0.3 * static_cast<double>(gd.dx_min) / eta * static_cast<double>(gd.dx_min);
        if (d1_v < dt_res) {
          dt_res = d1_v;
        }
      }
    }
  }

  // Step 3: Subcycle explicit two-pass updates; guard against non-finite or
  // precision-stalled `step_dt` before launching each stencil/update pair.
  const std::size_t fs = gd.baryon_stride;
  Real *slab = gd.baryon_slab;
  FLOAT dt_total = 0;
  FLOAT step_dt = static_cast<FLOAT>(dt_res);

  while (dt_total < dt_fixed) {
    if (!(step_dt > 0) || !std::isfinite(static_cast<double>(step_dt)) ||
        !(dt_total + step_dt > dt_total)) {
      if (on_device) {
        enzo::device_pool::free_device_slab(ws, ws_bytes);
      }
      return FAIL;
    }
    const Real rdt = static_cast<Real>(step_dt);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device) {
      const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(slab, d2bx0, d2bx1, d2bx2, d2by0, d2by1, d2by2, d2bz0, d2bz1, d2bz2, j2_buf)
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::resistivity_stencil_cell(gd, n, ax, ay, d0, plane, slab, fs, d2bx0, d2bx1, d2bx2,
                                           d2by0, d2by1, d2by2, d2bz0, d2bz1, d2bz2, j2_buf);
      }
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr( \
        slab, eta_buf, d2bx0, d2bx1, d2bx2, d2by0, d2by1, d2by2, d2bz0, d2bz1, d2bz2, j2_buf)
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::resistivity_update_cell(gd, n, ax, ay, d0, plane, rdt, slab, fs, eta_buf, d2bx0,
                                          d2bx1, d2bx2, d2by0, d2by1, d2by2, d2bz0, d2bz1, d2bz2,
                                          j2_buf);
      }
    } else
#endif
    {
      // Host mirror: stencil pass completes across all cells before update.
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::resistivity_stencil_cell(gd, n, ax, ay, d0, plane, slab, fs, d2bx0, d2bx1, d2bx2,
                                           d2by0, d2by1, d2by2, d2bz0, d2bz1, d2bz2, j2_buf);
      }
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::resistivity_update_cell(gd, n, ax, ay, d0, plane, rdt, slab, fs, eta_buf, d2bx0,
                                          d2bx1, d2bx2, d2by0, d2by1, d2by2, d2bz0, d2bz1, d2bz2,
                                          j2_buf);
      }
    }
    dt_total += step_dt;
    if (dt_total + step_dt > dt_fixed) {
      step_dt = dt_fixed - dt_total;
    }
  }

  // Step 4: Return pooled device slab; host scratch frees automatically.
  if (on_device) {
    enzo::device_pool::free_device_slab(ws, ws_bytes);
  }
  return SUCCESS;
}

// PURPOSE:
//   Advances explicit ambipolar diffusion and ion-neutral frictional heating
//   across one grid over `gd.dt_fixed` (code time) on CPU or OpenMP GPU.
//
// GOVERNING EQUATIONS:
//   dB/dt = curl(D),  D = A * rho^{-3/2} * ((J x B) x B),
//   de_int/dt = A * rho^{-5/2} * |J x B|^2,
//   with `A = np.ad_pref` (code units) and explicit diffusive stability bound
//   dt_ad <= 0.3 * dx_min^2 * rho^{3/2} / (A * B^2).
//
// ALGORITHM:
//   Step 1: Allocate pooled 4-slab full-grid double workspace (`D0..D2`,
//           `|J x B|^2`) so curls of `D` read valid 1-cell halo values.
//   Step 2: Min-reduce `dt_ad` over the 1-cell haloed box for B^2 > tiny_val.
//   Step 3: Subcycle two-pass `ambipolar_D_cell` (on `n_ext`) and
//           `ambipolar_update_cell` (on `n_act`) until `dt_fixed` elapses.
//   Step 4: Return pooled device slab (host scratch releases via ScratchScope).
//
// RESIDENCY & INVARIANTS:
//   Caller guarantees `gd.baryon_slab` is valid on the target space matching
//   `on_device`. Dual-energy `ge` receives only the frictional heating term.
int run_ambipolar_one(const enzo::rk::NonIdealGridDesc &gd, const enzo::rk::NonIdealMHDParams &np,
                      bool on_device) {
  // Step 1: Allocate 4 full-grid double slabs (`D0..D2`, `jcb2`) sized to
  // `n_all` so `ambipolar_update_cell` can index `ig +/- {1, d0, plane}`.
  const int n_all = gd.total_size;
  const int n_act = gd.active_size;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int plane = d0 * d1;
  const int kmp = (gd.rank > 2) ? 1 : 0;
  const int jmp = (gd.rank > 1) ? 1 : 0;
  const int ex = gd.active[0] + 2;
  const int ey = gd.active[1] + 2 * jmp;
  const int ez = gd.active[2] + 2 * kmp;
  const int n_ext = ex * ey * ez;
  const int ax = gd.active[0];
  const int ay = gd.active[1];
  const std::size_t ws_elems = static_cast<std::size_t>(n_all) * std::size_t(4);
  const std::size_t ws_bytes = ws_elems * sizeof(double);

  enzo::ScratchScope sc;
  double *ws = on_device ? static_cast<double *>(enzo::device_pool::alloc_device_slab(ws_bytes))
                         : sc.alloc<double>(ws_elems);
  if (ws == nullptr) {
    return FAIL;
  }
  double *D0 = ws;
  double *D1 = ws + std::size_t(1) * n_all;
  double *D2 = ws + std::size_t(2) * n_all;
  double *jcb2 = ws + std::size_t(3) * n_all;

  // Step 2: Min-reduce explicit AD stability limit over the 1-cell haloed box
  // (`n_ext`), dropping inactive axes via `jmp`/`kmp` (GPU path).
  const std::size_t fs = gd.baryon_stride;
  Real *slab = gd.baryon_slab;
  const double A = np.ad_pref;
  const FLOAT dt_fixed = gd.dt_fixed;
  double dt_ad = static_cast<double>(dt_fixed);
  const double dx_min = static_cast<double>(gd.dx_min);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device) {
    enzo::exec::detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr(slab) \
    reduction(min : dt_ad)
    for (int m = 0; m < n_ext; ++m) {
      const int ek = m / (ex * ey);
      const int rem = m - ek * ex * ey;
      const int ej = rem / ex;
      const int ei = rem - ej * ex;
      const std::size_t ig =
          static_cast<std::size_t>((gd.start[0] - 1 + ei) + (gd.start[1] - jmp + ej) * d0 +
                                   (gd.start[2] - kmp + ek) * plane);
      const double rho = static_cast<double>(slab[static_cast<std::size_t>(gd.dens) * fs + ig]);
      const double bx = static_cast<double>(slab[static_cast<std::size_t>(gd.b1) * fs + ig]);
      const double by = static_cast<double>(slab[static_cast<std::size_t>(gd.b2) * fs + ig]);
      const double bz = static_cast<double>(slab[static_cast<std::size_t>(gd.b3) * fs + ig]);
      const double b2 = bx * bx + by * by + bz * bz;
      if (b2 > static_cast<double>(np.tiny_val)) {
        const double d1_v = 0.3 * dx_min * std::pow(rho, 1.5) / (A * b2) * dx_min;
        if (d1_v < dt_ad) {
          dt_ad = d1_v;
        }
      }
    }
  } else
#endif
  {
    // Host mirror of Step 2 ambipolar timestep reduction.
    for (int m = 0; m < n_ext; ++m) {
      const int ek = m / (ex * ey);
      const int rem = m - ek * ex * ey;
      const int ej = rem / ex;
      const int ei = rem - ej * ex;
      const std::size_t ig =
          static_cast<std::size_t>((gd.start[0] - 1 + ei) + (gd.start[1] - jmp + ej) * d0 +
                                   (gd.start[2] - kmp + ek) * plane);
      const double rho = static_cast<double>(slab[static_cast<std::size_t>(gd.dens) * fs + ig]);
      const double bx = static_cast<double>(slab[static_cast<std::size_t>(gd.b1) * fs + ig]);
      const double by = static_cast<double>(slab[static_cast<std::size_t>(gd.b2) * fs + ig]);
      const double bz = static_cast<double>(slab[static_cast<std::size_t>(gd.b3) * fs + ig]);
      const double b2 = bx * bx + by * by + bz * bz;
      if (b2 > static_cast<double>(np.tiny_val)) {
        const double d1_v = 0.3 * dx_min * std::pow(rho, 1.5) / (A * b2) * dx_min;
        if (d1_v < dt_ad) {
          dt_ad = d1_v;
        }
      }
    }
  }

  if (debug1) {
    enzo::print("AD time step = {}\n", enzo::full_prec(static_cast<FLOAT>(dt_ad)));
  }

  // Step 3: Subcycle explicit AD drift `D` (haloed `n_ext`) and curl update
  // (`n_act`), aborting cleanly if `step_dt` stalls or becomes non-finite.
  FLOAT dt_total = 0;
  FLOAT step_dt = static_cast<FLOAT>(dt_ad);
  while (dt_total < dt_fixed) {
    if (!(step_dt > 0) || !std::isfinite(static_cast<double>(step_dt)) ||
        !(dt_total + step_dt > dt_total)) {
      if (on_device) {
        enzo::device_pool::free_device_slab(ws, ws_bytes);
      }
      return FAIL;
    }
    const Real rdt = static_cast<Real>(step_dt);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device) {
      const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(slab, D0, D1, D2, jcb2)
      for (int m = 0; m < n_ext; ++m) {
        enzo::rk::ambipolar_D_cell(gd, m, ex, ey, jmp, kmp, d0, plane, A, slab, fs, D0, D1, D2,
                                   jcb2);
      }
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(slab, D0, D1, D2, jcb2)
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::ambipolar_update_cell(gd, n, ax, ay, d0, plane, rdt, A, slab, fs, D0, D1, D2,
                                        jcb2);
      }
    } else
#endif
    {
      // Host mirror: compute D over the 1-cell halo before updating active cells.
      for (int m = 0; m < n_ext; ++m) {
        enzo::rk::ambipolar_D_cell(gd, m, ex, ey, jmp, kmp, d0, plane, A, slab, fs, D0, D1, D2,
                                   jcb2);
      }
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::ambipolar_update_cell(gd, n, ax, ay, d0, plane, rdt, A, slab, fs, D0, D1, D2,
                                        jcb2);
      }
    }
    dt_total += step_dt;
    if (dt_total + step_dt > dt_fixed) {
      step_dt = dt_fixed - dt_total;
    }
  }

  // Step 4: Return pooled device slab; host scratch frees automatically.
  if (on_device) {
    enzo::device_pool::free_device_slab(ws, ws_bytes);
  }
  return SUCCESS;
}

// PURPOSE:
//   Advances explicit kinematic shear/bulk viscosity and viscous dissipation
//   heating across one grid over `gd.dt_fixed` (code time) on CPU or GPU.
//
// GOVERNING EQUATIONS:
//   dv/dt = nu * (laplacian(v) + (1/3) * grad(div v)),
//   de_tot/dt = v.dv/dt + 0.5*|dv/dt|^2 + nu * Phi,
//   where `Phi` is the compressible viscous dissipation function and
//   dt_vis <= 0.1 * dx_min^2 / nu is the explicit stability limit (code units).
//
// ALGORITHM:
//   Step 1: Allocate pooled 17-slab active-grid double workspace (`visc_buf`,
//           `phi_buf`, and 5 derivative slabs each for `d2vx`, `d2vy`, `d2vz`).
//   Step 2: Evaluate cellwise `nu` (constant or alpha-disk) and min-reduce
//           `dt_vis`.
//   Step 3: Subcycle two-pass stencil + update kernels until `dt_fixed` elapses,
//           validating finite positive progress and clamping the final substep.
//   Step 4: Return pooled device slab (host scratch releases via ScratchScope).
//
// RESIDENCY & INVARIANTS:
//   Caller guarantees `gd.baryon_slab` is valid on the space matching
//   `on_device`. Dual-energy `ge` receives only the dissipation term `nu*Phi`.
int run_viscosity_one(const enzo::rk::NonIdealGridDesc &gd, const enzo::rk::NonIdealMHDParams &np,
                      bool on_device) {
  // Step 1: Allocate 17 active-grid double slabs: `nu`, `Phi`, and 5 slabs per
  // velocity component (3 pure second derivatives + 2 mixed cross-derivatives).
  const int n_act = gd.active_size;
  const int ax = gd.active[0];
  const int ay = gd.active[1];
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int plane = d0 * d1;
  const std::size_t ws_elems = static_cast<std::size_t>(n_act) * std::size_t(17);
  const std::size_t ws_bytes = ws_elems * sizeof(double);

  enzo::ScratchScope sc;
  double *ws = on_device ? static_cast<double *>(enzo::device_pool::alloc_device_slab(ws_bytes))
                         : sc.alloc<double>(ws_elems);
  if (ws == nullptr) {
    return FAIL;
  }
  double *visc_buf = ws;
  double *phi_buf = ws + std::size_t(1) * n_act;
  double *d2vx = ws + std::size_t(2) * n_act;
  double *d2vy = ws + std::size_t(7) * n_act;
  double *d2vz = ws + std::size_t(12) * n_act;

  // Step 2: Compute cellwise kinematic viscosity `nu` (code units) and reduce
  // explicit viscous limit `0.1 * dx_min^2 / nu` (GPU path).
  const FLOAT dt_fixed = gd.dt_fixed;
  double dt_vis = static_cast<double>(dt_fixed);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device) {
    enzo::exec::detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(visc_buf) reduction(min : dt_vis)
    for (int n = 0; n < n_act; ++n) {
      const int ak = n / (ax * ay);
      const int rem = n - ak * ax * ay;
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      const int gi_i = gd.start[0] + ai;
      const int gi_j = gd.start[1] + aj;
      const std::size_t ig =
          static_cast<std::size_t>(gi_i + gi_j * d0 + (gd.start[2] + ak) * plane);
      const double nu =
          static_cast<double>(enzo::rk::compute_viscosity_cell(gd, gi_i, gi_j, ig, np));
      visc_buf[n] = nu;
      if (nu > 0.0) {
        const double d1_v =
            0.1 * static_cast<double>(gd.dx_min) / nu * static_cast<double>(gd.dx_min);
        if (d1_v < dt_vis) {
          dt_vis = d1_v;
        }
      }
    }
  } else
#endif
  {
    // Host mirror of Step 2 viscosity evaluation and dt_vis reduction.
    for (int n = 0; n < n_act; ++n) {
      const int ak = n / (ax * ay);
      const int rem = n - ak * ax * ay;
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      const int gi_i = gd.start[0] + ai;
      const int gi_j = gd.start[1] + aj;
      const std::size_t ig =
          static_cast<std::size_t>(gi_i + gi_j * d0 + (gd.start[2] + ak) * plane);
      const double nu =
          static_cast<double>(enzo::rk::compute_viscosity_cell(gd, gi_i, gi_j, ig, np));
      visc_buf[n] = nu;
      if (nu > 0.0) {
        const double d1_v =
            0.1 * static_cast<double>(gd.dx_min) / nu * static_cast<double>(gd.dx_min);
        if (d1_v < dt_vis) {
          dt_vis = d1_v;
        }
      }
    }
  }

  // Step 3: Subcycle explicit stencil and update passes; abort cleanly on
  // non-finite or precision-stalled `step_dt`.
  const std::size_t fs = gd.baryon_stride;
  Real *slab = gd.baryon_slab;
  FLOAT dt_total = 0;
  FLOAT step_dt = static_cast<FLOAT>(dt_vis);
  while (dt_total < dt_fixed) {
    if (!(step_dt > 0) || !std::isfinite(static_cast<double>(step_dt)) ||
        !(dt_total + step_dt > dt_total)) {
      if (on_device) {
        enzo::device_pool::free_device_slab(ws, ws_bytes);
      }
      return FAIL;
    }
    const Real rdt = static_cast<Real>(step_dt);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device) {
      const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(slab, phi_buf, d2vx, d2vy, d2vz)
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::viscosity_stencil_cell(gd, n, n_act, ax, ay, d0, plane, slab, fs, phi_buf, d2vx,
                                         d2vy, d2vz);
      }
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(slab, visc_buf, phi_buf, d2vx, d2vy, d2vz)
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::viscosity_update_cell(gd, n, n_act, ax, ay, d0, plane, rdt, slab, fs, visc_buf,
                                        phi_buf, d2vx, d2vy, d2vz);
      }
    } else
#endif
    {
      // Host mirror: evaluate all velocity derivatives before updating state.
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::viscosity_stencil_cell(gd, n, n_act, ax, ay, d0, plane, slab, fs, phi_buf, d2vx,
                                         d2vy, d2vz);
      }
      for (int n = 0; n < n_act; ++n) {
        enzo::rk::viscosity_update_cell(gd, n, n_act, ax, ay, d0, plane, rdt, slab, fs, visc_buf,
                                        phi_buf, d2vx, d2vy, d2vz);
      }
    }
    dt_total += step_dt;
    if (dt_total + step_dt > dt_fixed) {
      step_dt = dt_fixed - dt_total;
    }
  }

  // Step 4: Return pooled device slab; host scratch frees automatically.
  if (on_device) {
    enzo::device_pool::free_device_slab(ws, ws_bytes);
  }
  return SUCCESS;
}

}  // namespace

// Fills packed active-grid `resistivity` (code units, compact i-j-k order) on
// the owning MPI rank. Host-only; pulls baryon slab to host when needed.
int grid::ComputeResistivity(Real *resistivity, int /*DensNum*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  enzo::rk::NonIdealGridDesc gd{};
  if (!populate_nonideal_desc(this, /*on_device=*/false, gd)) {
    return SUCCESS;
  }
  const auto np = build_nonideal_params(Time);
  const int d0 = gd.dims[0], plane = d0 * gd.dims[1];
  int n = 0;
  for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
    for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
      for (int i = gd.start[0]; i <= gd.end[0]; ++i, ++n) {
        const std::size_t ig = static_cast<std::size_t>(i + j * d0 + k * plane);
        resistivity[n] = enzo::rk::compute_resistivity_cell(gd, ig, np);
      }
    }
  }
  return SUCCESS;
}

// Fills packed active-grid kinematic `viscosity` (code units, compact i-j-k
// order) on the owning MPI rank. Host-only; pulls baryon slab to host if needed.
int grid::ComputeViscosity(Real *viscosity, int /*DensNum*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  enzo::rk::NonIdealGridDesc gd{};
  if (!populate_nonideal_desc(this, /*on_device=*/false, gd)) {
    return SUCCESS;
  }
  const auto np = build_nonideal_params(Time);
  const int d0 = gd.dims[0], plane = d0 * gd.dims[1];
  int n = 0;
  for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
    for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
      for (int i = gd.start[0]; i <= gd.end[0]; ++i, ++n) {
        const std::size_t ig = static_cast<std::size_t>(i + j * d0 + k * plane);
        viscosity[n] = enzo::rk::compute_viscosity_cell(gd, i, j, ig, np);
      }
    }
  }
  return SUCCESS;
}

// Applies explicit Ohmic resistivity and Joule heating to this grid over its
// current timestep `TimeStep` on host or OpenMP GPU (no-op on remote ranks).
int grid::AddResistivity() {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  const bool on_dev = enzo::target::gpu_active();
  enzo::rk::NonIdealGridDesc gd{};
  if (!populate_nonideal_desc(this, on_dev, gd)) {
    return SUCCESS;
  }
  const auto np = build_nonideal_params(Time);
  return run_resistivity_one(gd, np, on_dev);
}

// Applies explicit ambipolar diffusion and frictional heating to this grid over
// `TimeStep` on host or OpenMP GPU (no-op on remote ranks or empty grids).
int grid::AddAmbipolarDiffusion() {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  const bool on_dev = enzo::target::gpu_active();
  enzo::rk::NonIdealGridDesc gd{};
  if (!populate_nonideal_desc(this, on_dev, gd)) {
    return SUCCESS;
  }
  const auto np = build_nonideal_params(Time);
  return run_ambipolar_one(gd, np, on_dev);
}

// Applies explicit kinematic viscosity and viscous heating to this grid over
// `TimeStep` on host or OpenMP GPU (no-op on remote ranks or empty grids).
int grid::AddViscosity() {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  const bool on_dev = enzo::target::gpu_active();
  enzo::rk::NonIdealGridDesc gd{};
  if (!populate_nonideal_desc(this, on_dev, gd)) {
    return SUCCESS;
  }
  const auto np = build_nonideal_params(Time);
  return run_viscosity_one(gd, np, on_dev);
}

// Runs grid::AddResistivity sequentially across non-null grids in `grids`,
// returning FAIL on the first failing grid.
int grid::AddResistivityBatch(grid *const grids[], int num_grids) {
  for (int i = 0; i < num_grids; ++i) {
    if (grids[i] != nullptr && grids[i]->AddResistivity() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

// Runs grid::AddAmbipolarDiffusion sequentially across non-null grids in
// `grids`, returning FAIL on the first failing grid.
int grid::AddAmbipolarDiffusionBatch(grid *const grids[], int num_grids) {
  for (int i = 0; i < num_grids; ++i) {
    if (grids[i] != nullptr && grids[i]->AddAmbipolarDiffusion() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

// Runs grid::AddViscosity sequentially across non-null grids in `grids`,
// returning FAIL on the first failing grid.
int grid::AddViscosityBatch(grid *const grids[], int num_grids) {
  for (int i = 0; i < num_grids; ++i) {
    if (grids[i] != nullptr && grids[i]->AddViscosity() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}
