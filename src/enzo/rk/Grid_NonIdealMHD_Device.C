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
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

namespace {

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

int run_resistivity_one(const enzo::rk::NonIdealGridDesc &gd, const enzo::rk::NonIdealMHDParams &np,
                        bool on_device) {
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

  const FLOAT dt_fixed = gd.dt_fixed;
  double dt_res = static_cast<double>(dt_fixed);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device) {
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

  if (on_device) {
    enzo::device_pool::free_device_slab(ws, ws_bytes);
  }
  return SUCCESS;
}

int run_ambipolar_one(const enzo::rk::NonIdealGridDesc &gd, const enzo::rk::NonIdealMHDParams &np,
                      bool on_device) {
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

  const std::size_t fs = gd.baryon_stride;
  Real *slab = gd.baryon_slab;
  const double A = np.ad_pref;
  const FLOAT dt_fixed = gd.dt_fixed;
  double dt_ad = static_cast<double>(dt_fixed);
  const double dx_min = static_cast<double>(gd.dx_min);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device) {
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

  if (on_device) {
    enzo::device_pool::free_device_slab(ws, ws_bytes);
  }
  return SUCCESS;
}

int run_viscosity_one(const enzo::rk::NonIdealGridDesc &gd, const enzo::rk::NonIdealMHDParams &np,
                      bool on_device) {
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

  const FLOAT dt_fixed = gd.dt_fixed;
  double dt_vis = static_cast<double>(dt_fixed);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device) {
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

  if (on_device) {
    enzo::device_pool::free_device_slab(ws, ws_bytes);
  }
  return SUCCESS;
}

}  // namespace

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

int grid::AddResistivityBatch(grid *const grids[], int num_grids) {
  for (int i = 0; i < num_grids; ++i) {
    if (grids[i] != nullptr && grids[i]->AddResistivity() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

int grid::AddAmbipolarDiffusionBatch(grid *const grids[], int num_grids) {
  for (int i = 0; i < num_grids; ++i) {
    if (grids[i] != nullptr && grids[i]->AddAmbipolarDiffusion() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

int grid::AddViscosityBatch(grid *const grids[], int num_grids) {
  for (int i = 0; i < num_grids; ++i) {
    if (grids[i] != nullptr && grids[i]->AddViscosity() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}
