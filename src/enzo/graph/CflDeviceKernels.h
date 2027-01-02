/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU CFL TIMESTEP REDUCTION KERNELS
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device CFL cell & particle
/    timestep evaluators shared verbatim between:
/      - `Grid_ComputeTimeStep.C` & `RankParticleKernels.C` (OpenMP/CPU)
/      - `EnzoGraphKernels_SBC_Impl.h` (CUDA / HIP / Level Zero blobs)
/
************************************************************************/

#ifndef ENZO_GRAPH_CFL_DEVICE_KERNELS_H_
#define ENZO_GRAPH_CFL_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "rk/RkBoris.h"

namespace enzo::cfl {

struct CflGridDesc {
  const Real *baryon_slab;
  const Real *accel_slab;
  std::size_t field_stride;
  std::size_t accel_stride;
  Real dx, dy, dz;
  int dims0, dims1;
  int s0, s1, s2;
  int nx, ny, nz;
  int act_s0, act_e0;
  int act_s1, act_e1;
  int act_s2, act_e2;
  int total_cells;
  int rank;
  int has_baryon;
  int has_accel;

  ENZO_HD constexpr bool in_active(int i, int j, int k) const noexcept {
    return i >= act_s0 && i <= act_e0 && j >= act_s1 && j <= act_e1 && k >= act_s2 && k <= act_e2;
  }
};

struct CflScalarParams {
  int dens_f = -1;
  int ge_f = -1;
  int v1_f = -1;
  int v2_f = -1;
  int v3_f = -1;
  int te_f = -1;
  int de_f = -1;
  int hi_f = -1;
  int hii_f = -1;
  int hei_f = -1;
  int heii_f = -1;
  int heiii_f = -1;
  int h2i_f = -1;
  int h2ii_f = -1;
  int rp0 = -1;
  int rp1 = -1;
  int rp2 = -1;
  int max_vi = 3;
  int is_hd_rk = 0;
  int use_de = 0;
  int use_h2_gamma = 0;
  int have_h2_fields = 0;
  int check_rpres = 0;
  Real temp_units_v = Real(1.0);
  Real min_sup_v = Real(0.0);
  Real gamma_v = Real(5.0) / Real(3.0);
  Real gm1_v = Real(2.0) / Real(3.0);
  Real gm1_rk = Real(2.0) / Real(3.0);
  Real afloat = Real(1.0);
  Real vgx = Real(0.0);
  Real vgy = Real(0.0);
  Real vgz = Real(0.0);
  Real cfl = Real(0.5);
  Real tiny_v = Real(1.0e-20);
  Real huge_v = Real(1.0e20);
};

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_CFL_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_CFL_ALWAYS_INLINE ENZO_HD inline
#endif

ENZO_CFL_ALWAYS_INLINE Real eval_ideal_hydro_cfl_cell(
    const Real *bslab, std::size_t fs, std::size_t cell, int rank, Real dx, Real dy, Real dz,
    int dens_f, int ge_f, int v1_f, int v2_f, int v3_f, int te_f, int de_f, int hi_f, int hii_f,
    int hei_f, int heii_f, int heiii_f, int h2i_f, int h2ii_f, bool is_hd_rk, bool use_de,
    bool use_h2_gamma, bool have_h2_fields, Real temp_units_v, Real min_sup_v, int max_vi,
    Real gamma_v, Real gm1_v, Real gm1_rk, Real afloat, Real vgx, Real vgy, Real vgz, Real cfl,
    Real tiny_v, Real huge_v) noexcept {
  const Real rho = bslab[static_cast<std::size_t>(dens_f) * fs + cell];
  const Real vx = bslab[static_cast<std::size_t>(v1_f) * fs + cell];
  const Real vy =
      (max_vi > 1 && v2_f >= 0) ? bslab[static_cast<std::size_t>(v2_f) * fs + cell] : Real(0.0);
  const Real vz =
      (max_vi > 2 && v3_f >= 0) ? bslab[static_cast<std::size_t>(v3_f) * fs + cell] : Real(0.0);
  Real eint = Real(0.0);
  if (use_de && ge_f >= 0) {
    eint = bslab[static_cast<std::size_t>(ge_f) * fs + cell];
  } else {
    const Real te = (te_f >= 0) ? bslab[static_cast<std::size_t>(te_f) * fs + cell] : Real(0.0);
    Real v2 = vx * vx;
    if (max_vi > 1) {
      v2 += vy * vy;
    }
    if (max_vi > 2) {
      v2 += vz * vz;
    }
    eint = te - Real(0.5) * v2;
  }
  if (is_hd_rk) {
    const Real pres = gm1_rk * rho * eint;
    const Real cs = enzo::sqrt(gamma_v * enzo::max(pres / rho, tiny_v));
    const Real rx = (cs + enzo::abs(vx)) / (dx * afloat);
    const Real ry = (rank > 1) ? (cs + enzo::abs(vy)) / (dy * afloat) : Real(0.0);
    const Real rz = (rank > 2) ? (cs + enzo::abs(vz)) / (dz * afloat) : Real(0.0);
    return cfl / enzo::max(enzo::max(rx, ry), enzo::max(rz, tiny_v));
  }
  Real pres = gm1_v * rho * eint;
  if (!(pres >= tiny_v)) {
    pres = tiny_v;
  }
  if (min_sup_v > Real(0.0)) {
    const Real min_p = min_sup_v * gm1_v * rho * rho;
    if (pres < min_p) {
      pres = min_p;
    }
  }
  if (use_h2_gamma) {
    Real num_dens = Real(0.0);
    Real n_h2 = Real(0.0);
    if (have_h2_fields) {
      num_dens = bslab[static_cast<std::size_t>(hi_f) * fs + cell] +
                 bslab[static_cast<std::size_t>(hii_f) * fs + cell] +
                 bslab[static_cast<std::size_t>(de_f) * fs + cell] +
                 Real(0.25) * (bslab[static_cast<std::size_t>(hei_f) * fs + cell] +
                               bslab[static_cast<std::size_t>(heii_f) * fs + cell] +
                               bslab[static_cast<std::size_t>(heiii_f) * fs + cell]);
      n_h2 = Real(0.5) * (bslab[static_cast<std::size_t>(h2i_f) * fs + cell] +
                          bslab[static_cast<std::size_t>(h2ii_f) * fs + cell]);
    }
    const Real nd = (num_dens == Real(0.0)) ? tiny_v : num_dens;
    const Real temp = enzo::max(temp_units_v * pres / (nd + n_h2), Real(1.0));
    const Real gamma1 = enzo::eos::compute_h2_gamma_eff(temp, nd, n_h2, gamma_v);
    pres *= (gamma1 - Real(1.0)) / gm1_v;
  }
  const Real cs = enzo::max(enzo::sqrt(gamma_v * pres / rho), tiny_v);
  Real dt_bar = huge_v;
  if (rank == 1) {
    dt_bar = dx * afloat / (cs + enzo::abs(vx - vgx));
  } else if (rank == 2) {
    dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / dx + (cs + enzo::abs(vy - vgy)) / dy);
  } else {
    dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / dx + (cs + enzo::abs(vy - vgy)) / dy +
                       (cs + enzo::abs(vz - vgz)) / dz);
  }
  return dt_bar * cfl;
}

ENZO_CFL_ALWAYS_INLINE Real eval_accel_cfl_half_dt(const Real *ax_base, std::size_t stride,
                                                   std::size_t cell, int rank, Real dx, Real dy,
                                                   Real dz, int f0, int f1, int f2,
                                                   Real tiny_v) noexcept {
  Real dta =
      enzo::sqrt(dx / (enzo::abs(ax_base[static_cast<std::size_t>(f0) * stride + cell]) + tiny_v));
  if (rank > 1 && f1 >= 0) {
    const Real dty = enzo::sqrt(
        dy / (enzo::abs(ax_base[static_cast<std::size_t>(f1) * stride + cell]) + tiny_v));
    if (dty < dta) {
      dta = dty;
    }
  }
  if (rank > 2 && f2 >= 0) {
    const Real dtz = enzo::sqrt(
        dz / (enzo::abs(ax_base[static_cast<std::size_t>(f2) * stride + cell]) + tiny_v));
    if (dtz < dta) {
      dta = dtz;
    }
  }
  return Real(0.5) * dta;
}

ENZO_CFL_ALWAYS_INLINE Real eval_cfl_grid_item(const CflGridDesc &gd, std::int32_t lin,
                                               const CflScalarParams &sp) noexcept {
  if (lin >= gd.total_cells) {
    return sp.huge_v;
  }
  const int nxy = gd.nx * gd.ny;
  const int lk = lin / nxy;
  const int rem = lin - lk * nxy;
  const int lj = rem / gd.nx;
  const int li = rem - lj * gd.nx;
  const std::size_t cell =
      (static_cast<std::size_t>(gd.s2 + lk) * static_cast<std::size_t>(gd.dims1) +
       static_cast<std::size_t>(gd.s1 + lj)) *
          static_cast<std::size_t>(gd.dims0) +
      static_cast<std::size_t>(gd.s0 + li);
  Real local_dt = sp.huge_v;
  if (gd.has_baryon && sp.dens_f >= 0) {
    const Real dtc = eval_ideal_hydro_cfl_cell(
        gd.baryon_slab, gd.field_stride, cell, gd.rank, gd.dx, gd.dy, gd.dz, sp.dens_f, sp.ge_f,
        sp.v1_f, sp.v2_f, sp.v3_f, sp.te_f, sp.de_f, sp.hi_f, sp.hii_f, sp.hei_f, sp.heii_f,
        sp.heiii_f, sp.h2i_f, sp.h2ii_f, sp.is_hd_rk != 0, sp.use_de != 0, sp.use_h2_gamma != 0,
        sp.have_h2_fields != 0, sp.temp_units_v, sp.min_sup_v, sp.max_vi, sp.gamma_v, sp.gm1_v,
        sp.gm1_rk, sp.afloat, sp.vgx, sp.vgy, sp.vgz, sp.cfl, sp.tiny_v, sp.huge_v);
    if (dtc < local_dt) {
      local_dt = dtc;
    }
  }
  if (gd.has_accel) {
    const Real dta_half = eval_accel_cfl_half_dt(gd.accel_slab, gd.accel_stride, cell, gd.rank,
                                                 gd.dx, gd.dy, gd.dz, 0, 1, 2, sp.tiny_v);
    if (dta_half < local_dt) {
      local_dt = dta_half;
    }
  }
  if (sp.check_rpres != 0 && gd.has_baryon && gd.in_active(gd.s0 + li, gd.s1 + lj, gd.s2 + lk)) {
    const Real dtr_half =
        eval_accel_cfl_half_dt(gd.baryon_slab, gd.field_stride, cell, gd.rank, gd.dx, gd.dy, gd.dz,
                               sp.rp0, sp.rp1, sp.rp2, sp.tiny_v);
    if (dtr_half < local_dt) {
      local_dt = dtr_half;
    }
  }
  return local_dt;
}

ENZO_CFL_ALWAYS_INLINE Real eval_boris_mhd_cfl_cell(Real rho, Real vx, Real vy, Real vz, Real b2,
                                                    Real cs2, int rank, Real dx, Real dy, Real dz,
                                                    Real bx, Real by, Real bz, Real afloat,
                                                    Real cfl_safety, Real c_boris_floor,
                                                    Real tiny_v) noexcept {
  const Real h_phys =
      ((rank > 2) ? enzo::min(enzo::min(dx, dy), dz) : ((rank > 1) ? enzo::min(dx, dy) : dx)) *
      afloat;
  const Real cfx = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bx, b2, rho, cs2));
  const Real cfy =
      (rank > 1) ? enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(by, b2, rho, cs2)) : Real(0.0);
  const Real cfz =
      (rank > 2) ? enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bz, b2, rho, cs2)) : Real(0.0);
  const Real cf_max = enzo::max(cfx, enzo::max(cfy, cfz));
  const Real w = enzo::sqrt(vx * vx + vy * vy + vz * vz);
  const Real mu_floor = enzo::rk::boris::mu_a_floor(rho, b2, c_boris_floor);
  const Real s_max = enzo::rk::boris::max_signal_speed(mu_floor, w, cf_max);
  return cfl_safety * h_phys / enzo::max(s_max, tiny_v);
}

ENZO_CFL_ALWAYS_INLINE Real eval_particle_cfl_dt(Real vx, Real vy, Real vz, int ndim, Real dc0,
                                                 Real dc1, Real dc2, Real tiny_v) noexcept {
  Real dt = dc0 / enzo::max(enzo::abs(vx), tiny_v);
  if (ndim > 1) {
    const Real dty = dc1 / enzo::max(enzo::abs(vy), tiny_v);
    if (dty < dt) {
      dt = dty;
    }
  }
  if (ndim > 2) {
    const Real dtz = dc2 / enzo::max(enzo::abs(vz), tiny_v);
    if (dtz < dt) {
      dt = dtz;
    }
  }
  return dt;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::cfl

#endif  // ENZO_GRAPH_CFL_DEVICE_KERNELS_H_
