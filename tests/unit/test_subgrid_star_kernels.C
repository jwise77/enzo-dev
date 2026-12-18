#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "phys_constants.h"
#include "EnzoSubgridKernels.h"
#include "StarTypeDescriptors.h"
#include "EnzoTestHelpers.h"

#if defined(CONFIG_PFLOAT_16)
using FortranCoord = double;
#else
using FortranCoord = Coord;
#endif

extern "C" void FORTRAN_NAME(sm_vel_div)(Eint *nx, Eint *ny, Eint *nz, Real *u, Real *v, Real *w,
                                         Eint *i, Eint *j, Eint *k, Eint *imethod, Real *dvx,
                                         Real *dvy, Real *dvz, Real *div);

extern "C" void FORTRAN_NAME(sm_hopkins_selfbound)(Real *dvx, Real *dvy, Real *dvz, Real *div,
                                                   Real *rho_cell, Real *d1, Real *x1, Real *v1,
                                                   Real *dx, Eint *imethod, Real *alpha);

extern "C" void FORTRAN_NAME(sm_tdyn_and_jeans)(Real *rho_b, Real *rho_dm, Real *temp_cell,
                                                Real *dx, Real *d1, Real *x1, Real *t1, Real *tdyn,
                                                Real *bmass, Real *jeanmass);

extern "C" void FORTRAN_NAME(sm_star_fraction_threshold)(Real *bmass, Real *smthresh,
                                                         Eint *use_stochastic, Real *starfraction,
                                                         Real *sformsum, Eint *make_star);

extern "C" void FORTRAN_NAME(sm_avg_neighbor_vel)(Eint *nx, Eint *ny, Eint *nz, Real *d, Real *u,
                                                  Real *v, Real *w, Eint *i, Eint *j, Eint *k,
                                                  Eint *imethod, Real *up_out, Real *vp_out,
                                                  Real *wp_out);

extern "C" void FORTRAN_NAME(sf_cen_ostriker_mform)(FortranCoord *t, Real *dt, Real *tcp_val,
                                                    Real *tdp_val, Real *mp_val, Real *m_eject,
                                                    Eint *clamp_zero, Real *minitial, Real *mform,
                                                    Eint *active);

extern "C" void FORTRAN_NAME(sf_locate_host_cell)(FortranCoord *xp_val, FortranCoord *yp_val,
                                                  FortranCoord *zp_val, FortranCoord *xstart,
                                                  FortranCoord *ystart, FortranCoord *zstart,
                                                  Real *dx, Eint *nx, Eint *ny, Eint *nz, Eint *i,
                                                  Eint *j, Eint *k, Eint *in_bounds);

extern "C" void FORTRAN_NAME(sf_clamp_dist_center)(Eint *i, Eint *j, Eint *k, Eint *nx, Eint *ny,
                                                   Eint *nz, Eint *ibuff, Eint *distrad);

extern "C" void FORTRAN_NAME(sf_deposit_distributed_feedback)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Real *zfield1, Real *zfield2, Real *metalSNIa, Real *cr, Eint *i, Eint *j, Eint *k,
    Eint *distrad, Eint *diststep, Real *distmass, Real *energy, Real *delta_metal,
    Real *delta_metal_snia, Real *up_val, Real *vp_val, Real *wp_val, Eint *idual, Eint *imetal,
    Eint *imulti_metals, Eint *imetalSNIa, Eint *imethod, Eint *crmodel, Real *crfeedback);

namespace {

inline std::size_t Idx3D(Eint i, Eint j, Eint k, Eint nx, Eint ny) {
  return static_cast<std::size_t>(i + (j + k * ny) * nx);
}

void TestFortranStarMakerHelpers() {
  const double rel_tol = (sizeof(Real) == 4) ? 1e-4 : 1e-11;

  // 1. sm_vel_div: linear velocity field u = 2*x, v = -3*y, w = 5*z on 5x5x5 grid.
  Eint nx = 5;
  Eint ny = 5;
  Eint nz = 5;
  const std::size_t ntot = static_cast<std::size_t>(nx * ny * nz);
  std::vector<Real> u(ntot, static_cast<Real>(0.0));
  std::vector<Real> v(ntot, static_cast<Real>(0.0));
  std::vector<Real> w(ntot, static_cast<Real>(0.0));
  for (Eint k = 0; k < nz; ++k) {
    for (Eint j = 0; j < ny; ++j) {
      for (Eint i = 0; i < nx; ++i) {
        const std::size_t idx = Idx3D(i, j, k, nx, ny);
        u[idx] = static_cast<Real>(2.0 * static_cast<double>(i));
        v[idx] = static_cast<Real>(-3.0 * static_cast<double>(j));
        w[idx] = static_cast<Real>(5.0 * static_cast<double>(k));
      }
    }
  }

  Eint ic = 3;
  Eint jc = 3;
  Eint kc = 3;
  Eint imethod_ppm = 0;
  Eint imethod_zeus = 2;
  Real dvx = 0.0;
  Real dvy = 0.0;
  Real dvz = 0.0;
  Real div = 0.0;

  FORTRAN_NAME(sm_vel_div)
  (&nx, &ny, &nz, u.data(), v.data(), w.data(), &ic, &jc, &kc, &imethod_ppm, &dvx, &dvy, &dvz,
   &div);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(dvx) - 4.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(dvy) + 6.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(dvz) - 10.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(div) - 8.0) < rel_tol);

  Real dvx_z = 0.0;
  Real dvy_z = 0.0;
  Real dvz_z = 0.0;
  Real div_z = 0.0;
  FORTRAN_NAME(sm_vel_div)
  (&nx, &ny, &nz, u.data(), v.data(), w.data(), &ic, &jc, &kc, &imethod_zeus, &dvx_z, &dvy_z,
   &dvz_z, &div_z);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(dvx_z) - 2.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(dvy_z) + 3.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(dvz_z) - 5.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(div_z) - 4.0) < rel_tol);

  // 2. sm_hopkins_selfbound: PPM (2*dx centered) and Zeus (1*dx face) yield identical alpha.
  Real rho_cell = static_cast<Real>(10.0);
  Real d1 = static_cast<Real>(1.0e-24);
  Real x1 = static_cast<Real>(3.0857e21);
  Real v1 = static_cast<Real>(1.0e6);
  Real dx = static_cast<Real>(0.1);
  Real alpha_ppm = 0.0;
  Real alpha_zeus = 0.0;
  FORTRAN_NAME(sm_hopkins_selfbound)
  (&dvx, &dvy, &dvz, &div, &rho_cell, &d1, &x1, &v1, &dx, &imethod_ppm, &alpha_ppm);
  FORTRAN_NAME(sm_hopkins_selfbound)
  (&dvx_z, &dvy_z, &dvz_z, &div_z, &rho_cell, &d1, &x1, &v1, &dx, &imethod_zeus, &alpha_zeus);
  ENZO_TEST_REQUIRE(alpha_ppm > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(alpha_ppm - alpha_zeus)) <=
                    rel_tol * static_cast<double>(alpha_ppm));

  // 3. sm_tdyn_and_jeans: verify analytical scaling with density and temperature.
  Real rho_b = static_cast<Real>(5.0);
  Real rho_dm = static_cast<Real>(1.0);
  Real temp_cell = static_cast<Real>(200.0);
  Real t1 = static_cast<Real>(1.0e14);
  Real tdyn = 0.0;
  Real bmass = 0.0;
  Real jeanmass = 0.0;
  FORTRAN_NAME(sm_tdyn_and_jeans)
  (&rho_b, &rho_dm, &temp_cell, &dx, &d1, &x1, &t1, &tdyn, &bmass, &jeanmass);
  ENZO_TEST_REQUIRE(tdyn > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(bmass > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(jeanmass > static_cast<Real>(0.0));

  Real temp_4x = static_cast<Real>(800.0);
  Real tdyn2 = 0.0;
  Real bmass2 = 0.0;
  Real jeanmass2 = 0.0;
  FORTRAN_NAME(sm_tdyn_and_jeans)
  (&rho_b, &rho_dm, &temp_4x, &dx, &d1, &x1, &t1, &tdyn2, &bmass2, &jeanmass2);
  // Jeans mass scales as T^(3/2): 4x temperature -> 8x Jeans mass.
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(jeanmass2 / jeanmass) - 8.0) < 1e-4);

  // 4. sm_star_fraction_threshold: deterministic rejection and stochastic accumulation.
  Real cell_bmass = static_cast<Real>(100.0);
  Real smthresh = static_cast<Real>(25.0);
  Eint non_stoch = 0;
  Eint stoch = 1;
  Real sf = static_cast<Real>(0.1);
  Real sformsum = static_cast<Real>(0.0);
  Eint make_star = -1;
  FORTRAN_NAME(sm_star_fraction_threshold)
  (&cell_bmass, &smthresh, &non_stoch, &sf, &sformsum, &make_star);
  ENZO_TEST_REQUIRE(make_star == 0);

  // Stochastic: 3 steps of 10 Msun accumulate to 30 >= 25 -> fires on step 3 with sf = 0.25.
  for (int step = 0; step < 3; ++step) {
    sf = static_cast<Real>(0.1);
    FORTRAN_NAME(sm_star_fraction_threshold)
    (&cell_bmass, &smthresh, &stoch, &sf, &sformsum, &make_star);
    if (step < 2) {
      ENZO_TEST_REQUIRE(make_star == 0);
    } else {
      ENZO_TEST_REQUIRE(make_star == 1);
      ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(sf) - 0.25) < rel_tol);
      ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(sformsum) - 5.0) < 1e-4);
    }
  }

  // 5. sm_avg_neighbor_vel: verify 7-cell mass-weighted average for PPM and ZEUS (x/y/z stagger).
  {
    Eint n6 = 6;
    const std::size_t n6tot = static_cast<std::size_t>(n6 * n6 * n6);
    std::vector<Real> d6(n6tot, static_cast<Real>(1.0));
    std::vector<Real> u6(n6tot, static_cast<Real>(1.25));
    std::vector<Real> v6(n6tot, static_cast<Real>(-2.5));
    std::vector<Real> w6(n6tot, static_cast<Real>(3.75));
    // Asymmetric 7-cell density stencil around 0-based (2,2,2) == 1-based (3,3,3).
    d6[Idx3D(2, 2, 2, n6, n6)] = static_cast<Real>(5.0);
    d6[Idx3D(1, 2, 2, n6, n6)] = static_cast<Real>(1.3);
    d6[Idx3D(3, 2, 2, n6, n6)] = static_cast<Real>(2.7);
    d6[Idx3D(2, 1, 2, n6, n6)] = static_cast<Real>(0.9);
    d6[Idx3D(2, 3, 2, n6, n6)] = static_cast<Real>(4.1);
    d6[Idx3D(2, 2, 1, n6, n6)] = static_cast<Real>(1.7);
    d6[Idx3D(2, 2, 3, n6, n6)] = static_cast<Real>(3.3);

    Real up_out = 0.0;
    Real vp_out = 0.0;
    Real wp_out = 0.0;
    FORTRAN_NAME(sm_avg_neighbor_vel)
    (&n6, &n6, &n6, d6.data(), u6.data(), v6.data(), w6.data(), &ic, &jc, &kc, &imethod_ppm,
     &up_out, &vp_out, &wp_out);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(up_out) - 1.25) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vp_out) + 2.5) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(wp_out) - 3.75) < rel_tol);

    FORTRAN_NAME(sm_avg_neighbor_vel)
    (&n6, &n6, &n6, d6.data(), u6.data(), v6.data(), w6.data(), &ic, &jc, &kc, &imethod_zeus,
     &up_out, &vp_out, &wp_out);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(up_out) - 1.25) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vp_out) + 2.5) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(wp_out) - 3.75) < rel_tol);

    // Symmetric density stencil + 3D linear velocity field verifies distinct x/y/z ZEUS staggering.
    std::fill(d6.begin(), d6.end(), static_cast<Real>(1.0));
    d6[Idx3D(2, 2, 2, n6, n6)] = static_cast<Real>(4.0);
    for (Eint k = 0; k < n6; ++k) {
      for (Eint j = 0; j < n6; ++j) {
        for (Eint i = 0; i < n6; ++i) {
          const std::size_t idx = Idx3D(i, j, k, n6, n6);
          u6[idx] = static_cast<Real>(2.0 * i - 1.0 * j + 0.5 * k);
          v6[idx] = static_cast<Real>(-1.0 * i + 3.0 * j + 1.0 * k);
          w6[idx] = static_cast<Real>(0.5 * i - 2.0 * j + 4.0 * k);
        }
      }
    }
    FORTRAN_NAME(sm_avg_neighbor_vel)
    (&n6, &n6, &n6, d6.data(), u6.data(), v6.data(), w6.data(), &ic, &jc, &kc, &imethod_ppm,
     &up_out, &vp_out, &wp_out);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(up_out) - 3.0) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vp_out) - 6.0) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(wp_out) - 5.0) < rel_tol);

    FORTRAN_NAME(sm_avg_neighbor_vel)
    (&n6, &n6, &n6, d6.data(), u6.data(), v6.data(), w6.data(), &ic, &jc, &kc, &imethod_zeus,
     &up_out, &vp_out, &wp_out);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(up_out) - 4.0) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vp_out) - 7.5) < rel_tol);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(wp_out) - 7.0) < rel_tol);
  }
}

void TestFortranCenOstrikerAndDistributedFeedback() {
  const double rel_tol = (sizeof(Real) == 4) ? 5e-4 : 1e-10;

  // 1. Multi-step integration of sf_cen_ostriker_mform over [0, 12*tdp].
  const Real m0 = static_cast<Real>(2.5);
  Real mp = m0;
  Real tcp = static_cast<Real>(1.0);
  Real tdp = static_cast<Real>(0.5);
  Real m_eject = static_cast<Real>(0.25);
  Eint clamp_zero = 1;
  const int nsteps = 120;
  Real dt = static_cast<Real>(12.0 * static_cast<double>(tdp) / static_cast<double>(nsteps));
  double total_mform = 0.0;

  for (int s = 0; s < nsteps; ++s) {
    FortranCoord t = static_cast<FortranCoord>(static_cast<double>(tcp) +
                                               static_cast<double>(s) * static_cast<double>(dt));
    Real minitial = 0.0;
    Real mform = 0.0;
    Eint active = 0;
    FORTRAN_NAME(sf_cen_ostriker_mform)
    (&t, &dt, &tcp, &tdp, &mp, &m_eject, &clamp_zero, &minitial, &mform, &active);
    ENZO_TEST_REQUIRE(active == 1);
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(minitial) - static_cast<double>(m0)) <
                      rel_tol * static_cast<double>(m0));
    total_mform += static_cast<double>(mform);
    mp -= mform * m_eject;
  }
  const double expected_frac = 1.0 - (1.0 + 12.0) * std::exp(-12.0);
  const double expected_mform = static_cast<double>(m0) * expected_frac;
  ENZO_TEST_REQUIRE(std::fabs(total_mform - expected_mform) < rel_tol * expected_mform);
  ENZO_TEST_REQUIRE(
      std::fabs(static_cast<double>(mp) -
                static_cast<double>(m0) * (1.0 - static_cast<double>(m_eject) * expected_frac)) <
      rel_tol * static_cast<double>(m0));

  // Cutoff check: xv1 > 12 -> active == 0, mform == 0.
  FortranCoord t_late =
      static_cast<FortranCoord>(static_cast<double>(tcp) + 12.5 * static_cast<double>(tdp));
  Real minit_late = static_cast<Real>(1.0);
  Real mform_late = static_cast<Real>(1.0);
  Eint active_late = 1;
  FORTRAN_NAME(sf_cen_ostriker_mform)
  (&t_late, &dt, &tcp, &tdp, &mp, &m_eject, &clamp_zero, &minit_late, &mform_late, &active_late);
  ENZO_TEST_REQUIRE(active_late == 0);
  ENZO_TEST_REQUIRE(mform_late == static_cast<Real>(0.0));

  // 2. Host cell location and distributed-feedback clamping.
  Eint nx = 7;
  Eint ny = 7;
  Eint nz = 7;
  FortranCoord xstart = static_cast<FortranCoord>(0.0);
  FortranCoord ystart = static_cast<FortranCoord>(0.0);
  FortranCoord zstart = static_cast<FortranCoord>(0.0);
  Real dx = static_cast<Real>(0.25);
  FortranCoord xp = static_cast<FortranCoord>(0.80);
  FortranCoord yp = static_cast<FortranCoord>(0.80);
  FortranCoord zp = static_cast<FortranCoord>(0.80);
  Eint hi = 0;
  Eint hj = 0;
  Eint hk = 0;
  Eint in_bounds = 0;
  FORTRAN_NAME(sf_locate_host_cell)
  (&xp, &yp, &zp, &xstart, &ystart, &zstart, &dx, &nx, &ny, &nz, &hi, &hj, &hk, &in_bounds);
  ENZO_TEST_REQUIRE(in_bounds == 1);
  ENZO_TEST_REQUIRE(hi == 4 && hj == 4 && hk == 4);

  Eint ci = 1;
  Eint cj = 7;
  Eint ck = 4;
  Eint ibuff = 1;
  Eint distrad = 1;
  FORTRAN_NAME(sf_clamp_dist_center)(&ci, &cj, &ck, &nx, &ny, &nz, &ibuff, &distrad);
  ENZO_TEST_REQUIRE(ci == 3 && cj == 5 && ck == 4);

  // 3. Distributed feedback conservation over distrad=1, diststep=2 (19 cells) with CR + dual E.
  const std::size_t ntot = static_cast<std::size_t>(nx * ny * nz);
  std::vector<Real> d(ntot, static_cast<Real>(2.0));
  std::vector<Real> u(ntot, static_cast<Real>(0.5));
  std::vector<Real> v(ntot, static_cast<Real>(-0.25));
  std::vector<Real> w(ntot, static_cast<Real>(0.1));
  std::vector<Real> ge(ntot, static_cast<Real>(1.5));
  std::vector<Real> te(ntot, static_cast<Real>(0.0));
  for (std::size_t n = 0; n < ntot; ++n) {
    te[n] = ge[n] + static_cast<Real>(0.5) * (u[n] * u[n] + v[n] * v[n] + w[n] * w[n]);
  }
  std::vector<Real> metal(ntot, static_cast<Real>(0.01));
  std::vector<Real> z1(ntot, static_cast<Real>(0.0));
  std::vector<Real> z2(ntot, static_cast<Real>(0.0));
  std::vector<Real> snia(ntot, static_cast<Real>(0.002));
  std::vector<Real> cr(ntot, static_cast<Real>(0.0));

  double mass_before = 0.0;
  double momx_before = 0.0;
  double metal_before = 0.0;
  double snia_before = 0.0;
  double thermal_before = 0.0;
  for (std::size_t n = 0; n < ntot; ++n) {
    mass_before += static_cast<double>(d[n]);
    momx_before += static_cast<double>(d[n]) * static_cast<double>(u[n]);
    metal_before += static_cast<double>(d[n]) * static_cast<double>(metal[n]);
    snia_before += static_cast<double>(d[n]) * static_cast<double>(snia[n]);
    thermal_before += static_cast<double>(d[n]) * static_cast<double>(ge[n]);
  }

  Eint diststep = 2;
  Real distmass = static_cast<Real>(0.05);
  Real energy = static_cast<Real>(0.4);
  Real delta_metal = static_cast<Real>(0.003);
  Real delta_metal_snia = static_cast<Real>(0.0007);
  Real up_val = static_cast<Real>(2.0);
  Real vp_val = static_cast<Real>(-1.0);
  Real wp_val = static_cast<Real>(0.5);
  Eint idual = 1;
  Eint imetal = 1;
  Eint imulti_metals = 1;
  Eint imetalSNIa = 1;
  Eint imethod = 0;
  Eint crmodel = 1;
  Real crfeedback = static_cast<Real>(0.25);

  FORTRAN_NAME(sf_deposit_distributed_feedback)
  (&nx, &ny, &nz, d.data(), te.data(), ge.data(), u.data(), v.data(), w.data(), metal.data(),
   z1.data(), z2.data(), snia.data(), cr.data(), &hi, &hj, &hk, &distrad, &diststep, &distmass,
   &energy, &delta_metal, &delta_metal_snia, &up_val, &vp_val, &wp_val, &idual, &imetal,
   &imulti_metals, &imetalSNIa, &imethod, &crmodel, &crfeedback);

  double mass_after = 0.0;
  double momx_after = 0.0;
  double metal_after = 0.0;
  double snia_after = 0.0;
  double thermal_after = 0.0;
  double cr_after = 0.0;
  int touched_cells = 0;

  for (std::size_t n = 0; n < ntot; ++n) {
    mass_after += static_cast<double>(d[n]);
    momx_after += static_cast<double>(d[n]) * static_cast<double>(u[n]);
    metal_after += static_cast<double>(d[n]) * static_cast<double>(metal[n]);
    snia_after += static_cast<double>(d[n]) * static_cast<double>(snia[n]);
    thermal_after += static_cast<double>(d[n]) * static_cast<double>(ge[n]);
    cr_after += static_cast<double>(cr[n]);
    if (d[n] > static_cast<Real>(2.0)) {
      touched_cells++;
      ENZO_TEST_REQUIRE(z1[n] == metal[n] && z2[n] == metal[n]);
      const double ke = 0.5 * (static_cast<double>(u[n]) * static_cast<double>(u[n]) +
                               static_cast<double>(v[n]) * static_cast<double>(v[n]) +
                               static_cast<double>(w[n]) * static_cast<double>(w[n]));
      ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(te[n]) - (static_cast<double>(ge[n]) + ke)) <
                        rel_tol);
    }
  }

  ENZO_TEST_REQUIRE(touched_cells == 19);
  ENZO_TEST_REQUIRE(std::fabs((mass_after - mass_before) - 19.0 * static_cast<double>(distmass)) <
                    rel_tol);
  ENZO_TEST_REQUIRE(std::fabs((momx_after - momx_before) -
                              19.0 * static_cast<double>(distmass) * static_cast<double>(up_val)) <
                    rel_tol);
  ENZO_TEST_REQUIRE(
      std::fabs((metal_after - metal_before) - 19.0 * static_cast<double>(delta_metal)) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs((snia_after - snia_before) -
                              19.0 * static_cast<double>(delta_metal_snia)) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs((thermal_after - thermal_before) -
                              19.0 * 0.75 * static_cast<double>(energy)) < rel_tol * 10.0);
  ENZO_TEST_REQUIRE(std::fabs(cr_after - 19.0 * 0.25 * static_cast<double>(energy)) < rel_tol);
}

void TestCppSubgridKernels() {
  const double rel_tol = (sizeof(Real) == 4) ? 1e-4 : 1e-11;

  // 1. Bondi-Hoyle and Eddington formulas.
  const Real lambda_c = enzo::subgrid::BondiLambdaC();
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(lambda_c) - 0.25 * std::exp(1.5)) < rel_tol);

  const FLOAT r_bh =
      enzo::subgrid::ComputeBondiHoyleRadius(static_cast<Real>(2.0), static_cast<Real>(5.0),
                                             static_cast<Real>(3.0), static_cast<Real>(4.0));
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(r_bh) - 10.0 / 25.0) < rel_tol);

  const Real mdot_bh = enzo::subgrid::ComputeBondiHoyleAccretionRate(
      static_cast<Real>(1.5), static_cast<FLOAT>(0.05), r_bh, static_cast<Real>(4.0),
      static_cast<Real>(3.0));
  ENZO_TEST_REQUIRE(mdot_bh > static_cast<Real>(0.0));

  const double mdot_edd = enzo::subgrid::ComputeEddingtonAccretionRateCGS(SolarMass, 0.1);
  const double expected_edd =
      4.0 * M_PI * GravConst * SolarMass * mh / (0.1 * clight * sigma_thompson);
  ENZO_TEST_REQUIRE(std::fabs(mdot_edd - expected_edd) <= 1e-12 * expected_edd);

  // 2. AccumulateGaussianAccretionSphere on a uniform 5x5x5 cube centered at (0.5, 0.5, 0.5).
  const Eint gstart[3] = {0, 0, 0};
  const Eint gend[3] = {4, 4, 4};
  const Eint gdim[3] = {5, 5, 5};
  FLOAT edge[5] = {static_cast<FLOAT>(0.0), static_cast<FLOAT>(0.2), static_cast<FLOAT>(0.4),
                   static_cast<FLOAT>(0.6), static_cast<FLOAT>(0.8)};
  FLOAT width[5] = {static_cast<FLOAT>(0.2), static_cast<FLOAT>(0.2), static_cast<FLOAT>(0.2),
                    static_cast<FLOAT>(0.2), static_cast<FLOAT>(0.2)};
  const FLOAT *cell_left[3] = {edge, edge, edge};
  const FLOAT *cell_width[3] = {width, width, width};
  std::vector<Real> dens(125, static_cast<Real>(3.0));
  std::vector<Real> temp(125, static_cast<Real>(500.0));
  const FLOAT pos[3] = {static_cast<FLOAT>(0.5), static_cast<FLOAT>(0.5), static_cast<FLOAT>(0.5)};

  const auto stats = enzo::subgrid::AccumulateGaussianAccretionSphere(
      gstart, gend, gdim, cell_left, cell_width, dens.data(), temp.data(), pos,
      static_cast<FLOAT>(0.32), static_cast<FLOAT>(0.2), static_cast<Real>(0.008));
  // Center cell (0) + 6 face neighbors (r=0.2) + 12 edge neighbors (r=0.2828) = 19 cells.
  ENZO_TEST_REQUIRE(stats.num_cells == 19);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(stats.weighted_density_sum) /
                                  static_cast<double>(stats.weight_sum) -
                              3.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(stats.temp_sum) - 19.0 * 500.0) < 1e-3);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(stats.weighted_temp_sum) /
                                  static_cast<double>(stats.weight_sum) -
                              500.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(stats.total_gas_mass) - 19.0 * 3.0 * 0.008) <
                    rel_tol);

  // 2b. Non-uniform density/temperature mass-weighted Gaussian kernel normalization.
  std::vector<Real> nonunif_dens(125, static_cast<Real>(1.0));
  std::vector<Real> nonunif_temp(125, static_cast<Real>(100.0));
  for (int idx = 0; idx < 125; ++idx) {
    nonunif_dens[static_cast<std::size_t>(idx)] = static_cast<Real>(1.0 + 0.1 * (idx % 7));
    nonunif_temp[static_cast<std::size_t>(idx)] = static_cast<Real>(100.0 + 25.0 * (idx % 5));
  }
  const Real cell_vol = static_cast<Real>(0.008);
  const auto nu_stats = enzo::subgrid::AccumulateGaussianAccretionSphere(
      gstart, gend, gdim, cell_left, cell_width, nonunif_dens.data(), nonunif_temp.data(), pos,
      static_cast<FLOAT>(0.32), static_cast<FLOAT>(0.2), cell_vol);
  ENZO_TEST_REQUIRE(nu_stats.num_cells == 19);
  const double kernel_norm =
      1.0 / (static_cast<double>(nu_stats.weighted_density_sum) * static_cast<double>(cell_vol));
  double mass_weight_sum = 0.0;
  double expected_weighted_temp = 0.0;
  for (int k = 0; k < 5; ++k) {
    for (int j = 0; j < 5; ++j) {
      for (int i = 0; i < 5; ++i) {
        const double dx = static_cast<double>(edge[i]) + 0.5 * static_cast<double>(width[i]) - 0.5;
        const double dy = static_cast<double>(edge[j]) + 0.5 * static_cast<double>(width[j]) - 0.5;
        const double dz = static_cast<double>(edge[k]) + 0.5 * static_cast<double>(width[k]) - 0.5;
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 <= 0.32 * 0.32) {
          const std::size_t idx = static_cast<std::size_t>((k * 5 + j) * 5 + i);
          const double w = std::exp(-r2 / (0.2 * 0.2));
          const double cell_mass =
              static_cast<double>(nonunif_dens[idx]) * static_cast<double>(cell_vol);
          mass_weight_sum += cell_mass * w * kernel_norm;
          expected_weighted_temp += w * static_cast<double>(nonunif_temp[idx]);
        }
      }
    }
  }
  ENZO_TEST_REQUIRE(std::fabs(mass_weight_sum - 1.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(nu_stats.weighted_temp_sum) -
                              expected_weighted_temp) <= rel_tol * expected_weighted_temp);

  // 2c. ComputeJeansLengthCGS formula verification.
  const Real j_temp = static_cast<Real>(300.0);
  const Real j_code_rho = static_cast<Real>(2.5);
  const Real j_dens_units = static_cast<Real>(4.0e-19);
  const double jeans_len = enzo::subgrid::ComputeJeansLengthCGS(j_temp, j_code_rho, j_dens_units);
  const double expected_jeans =
      std::sqrt((15.0 * kboltz * 300.0) / (4.0 * pi * GravConst * mh * 2.5 * 4.0e-19));
  ENZO_TEST_REQUIRE(jeans_len > 0.0);
  ENZO_TEST_REQUIRE(std::fabs(jeans_len - expected_jeans) <= rel_tol * expected_jeans);

  // 3. SphericalTanhRamp monotonicity and endpoints.
  const Real ramp_inner = enzo::subgrid::SphericalTanhRamp(static_cast<Real>(0.0));
  const Real ramp_mid = enzo::subgrid::SphericalTanhRamp(static_cast<Real>(1.0));
  const Real ramp_outer = enzo::subgrid::SphericalTanhRamp(static_cast<Real>(2.0));
  ENZO_TEST_REQUIRE(ramp_inner > ramp_mid && ramp_mid > ramp_outer);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(ramp_mid) - 0.49) < rel_tol);

  // 4. ScaleMultiSpeciesAtCell across MultiSpecies = 1, 2, 3.
  std::vector<Real> sp_vals(12, static_cast<Real>(2.0));
  Real *bf[12];
  for (int m = 0; m < 12; ++m) {
    bf[m] = &sp_vals[static_cast<std::size_t>(m)];
  }
  enzo::subgrid::SpeciesIndices sp{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
  enzo::subgrid::ScaleMultiSpeciesAtCell(bf, 0, 2, sp, 0.5);
  for (int m = 0; m < 9; ++m) {
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(sp_vals[static_cast<std::size_t>(m)]) - 1.0) <
                      rel_tol);
  }
  for (int m = 9; m < 12; ++m) {
    ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(sp_vals[static_cast<std::size_t>(m)]) - 2.0) <
                      rel_tol);
  }

  // 5. CollectSupercellJetEdges: r=2 -> n_inside == 3^3 == 27; axis along z -> symmetric +/-z pairs.
  enzo::subgrid::SupercellJetEdge edges[128];
  Eint n_inside = 0;
  const Eint n_edge = enzo::subgrid::CollectSupercellJetEdges(
      4, 4, 4, 9, 9, 2, static_cast<Real>(0.0), static_cast<Real>(0.0), static_cast<Real>(1.0),
      static_cast<Real>(0.85), 128, edges, &n_inside);
  ENZO_TEST_REQUIRE(n_inside == 27);
  ENZO_TEST_REQUIRE(n_edge > 0 && (n_edge % 2) == 0);
  double sum_nz = 0.0;
  for (Eint e = 0; e < n_edge; ++e) {
    sum_nz += static_cast<double>(edges[e].nz);
    const double nrm =
        std::sqrt(static_cast<double>(edges[e].nx) * static_cast<double>(edges[e].nx) +
                  static_cast<double>(edges[e].ny) * static_cast<double>(edges[e].ny) +
                  static_cast<double>(edges[e].nz) * static_cast<double>(edges[e].nz));
    ENZO_TEST_REQUIRE(std::fabs(nrm - 1.0) < rel_tol);
  }
  ENZO_TEST_REQUIRE(std::fabs(sum_nz) < rel_tol);

  // 6. GetClusterSMBHJetAxes for jet_dim = 0, 1, 2.
  for (Eint jet_dim = 0; jet_dim < 3; ++jet_dim) {
    const auto ax = enzo::subgrid::GetClusterSMBHJetAxes(jet_dim);
    ENZO_TEST_REQUIRE(ax.t0 != jet_dim && ax.t1 != jet_dim && ax.t0 != ax.t1);
    ENZO_TEST_REQUIRE(ax.norm_outer != jet_dim && ax.norm_inner != jet_dim &&
                      ax.norm_outer != ax.norm_inner);
    ENZO_TEST_REQUIRE(ax.inj_outer != jet_dim && ax.inj_inner != jet_dim &&
                      ax.inj_outer != ax.inj_inner);
  }

  // 7. ExtractCellCenteredGasVelocity for PPM, MHD_Li, Zeus, and unsupported method.
  Real vx[4] = {static_cast<Real>(1.0), static_cast<Real>(3.0), static_cast<Real>(0.0),
                static_cast<Real>(0.0)};
  Real vy[4] = {static_cast<Real>(2.0), static_cast<Real>(0.0), static_cast<Real>(6.0),
                static_cast<Real>(0.0)};
  Real vz[4] = {static_cast<Real>(4.0), static_cast<Real>(0.0), static_cast<Real>(0.0),
                static_cast<Real>(8.0)};
  Real *vel_bf[3] = {vx, vy, vz};
  const Eint offset[3] = {1, 2, 3};
  Real vout[3] = {0.0, 0.0, 0.0};

  ENZO_TEST_REQUIRE(enzo::subgrid::ExtractCellCenteredGasVelocity(PPM_DirectEuler, vel_bf, 0, 1, 2,
                                                                  0, offset, vout));
  ENZO_TEST_REQUIRE(vout[0] == static_cast<Real>(1.0) && vout[1] == static_cast<Real>(2.0) &&
                    vout[2] == static_cast<Real>(4.0));
  ENZO_TEST_REQUIRE(
      enzo::subgrid::ExtractCellCenteredGasVelocity(MHD_Li, vel_bf, 0, 1, 2, 0, offset, vout));
  ENZO_TEST_REQUIRE(vout[0] == static_cast<Real>(1.0));
  ENZO_TEST_REQUIRE(
      enzo::subgrid::ExtractCellCenteredGasVelocity(Zeus_Hydro, vel_bf, 0, 1, 2, 0, offset, vout));
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vout[0]) - 2.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vout[1]) - 4.0) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(vout[2]) - 6.0) < rel_tol);
  ENZO_TEST_REQUIRE(
      !enzo::subgrid::ExtractCellCenteredGasVelocity(HD_RK, vel_bf, 0, 1, 2, 0, offset, vout));

  // 8. ComputeGridCellVolume in 1D, 2D, and 3D.
  FLOAT cw0[1] = {static_cast<FLOAT>(0.5)};
  FLOAT cw1[1] = {static_cast<FLOAT>(0.25)};
  FLOAT cw2[1] = {static_cast<FLOAT>(0.2)};
  const FLOAT *cws[MAX_DIMENSION] = {cw0, cw1, cw2};
  ENZO_TEST_REQUIRE(
      std::fabs(static_cast<double>(enzo::subgrid::ComputeGridCellVolume(1, cws)) - 0.5) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(enzo::subgrid::ComputeGridCellVolume(2, cws)) -
                              0.125) < rel_tol);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(enzo::subgrid::ComputeGridCellVolume(3, cws)) -
                              0.025) < rel_tol);
}

void TestStarTypeDescriptors() {
  // 1. Mass windows and explosion predicates.
  ENZO_TEST_REQUIRE(!enzo::star::IsTypeIIMass(10.9));
  ENZO_TEST_REQUIRE(enzo::star::IsTypeIIMass(11.0));
  ENZO_TEST_REQUIRE(enzo::star::IsTypeIIMass(40.1));
  ENZO_TEST_REQUIRE(!enzo::star::IsTypeIIMass(40.2));

  ENZO_TEST_REQUIRE(!enzo::star::IsPISNMass(139.9));
  ENZO_TEST_REQUIRE(enzo::star::IsPISNMass(140.0));
  ENZO_TEST_REQUIRE(enzo::star::IsPISNMass(260.0));
  ENZO_TEST_REQUIRE(!enzo::star::IsPISNMass(260.1));

  ENZO_TEST_REQUIRE(enzo::star::WillPopIIIExplode(20.0, true));
  ENZO_TEST_REQUIRE(enzo::star::WillPopIIIExplode(200.0, true));
  ENZO_TEST_REQUIRE(!enzo::star::WillPopIIIExplode(80.0, true));
  ENZO_TEST_REQUIRE(!enzo::star::WillPopIIIExplode(200.0, false));

  // 2. PISN helium core mass and energy formulas.
  const double he_core = enzo::star::ComputePISNHeliumCoreMass(140.0);
  ENZO_TEST_REQUIRE(std::fabs(he_core - 65.0) < 1e-12);
  const double e_pisn = enzo::star::ComputePISNEnergyErgs(140.0);
  ENZO_TEST_REQUIRE(std::fabs(e_pisn - 6.304e51) < 1e39);

  // 3. LookupParravanoS49 monotonicity across all 8 mass regimes.
  const double sample_masses[8] = {4.0, 6.0, 10.0, 15.0, 25.0, 35.0, 50.0, 80.0};
  Real prev = static_cast<Real>(-1.0);
  for (int m = 0; m < 8; ++m) {
    const Real s49 = enzo::star::LookupParravanoS49(static_cast<Real>(sample_masses[m]));
    if (m == 0) {
      ENZO_TEST_REQUIRE(s49 == static_cast<Real>(0.0));
    } else {
      ENZO_TEST_REQUIRE(s49 > prev);
    }
    prev = s49;
  }

  // 4. ComputePopIIISchaererRates for low-mass (5,9] and high-mass (9,500] branches.
  double q_low[4] = {0.0, 0.0, 0.0, 0.0};
  const double m_low = 7.0;
  const Real x_low = static_cast<Real>(std::log10(m_low));
  enzo::star::ComputePopIIISchaererRates(m_low, x_low, x_low * x_low, q_low);

  double q_high[4] = {0.0, 0.0, 0.0, 0.0};
  const double m_high = 40.0;
  const Real x_high = static_cast<Real>(std::log10(m_high));
  enzo::star::ComputePopIIISchaererRates(m_high, x_high, x_high * x_high, q_high);

  for (int b = 0; b < 4; ++b) {
    ENZO_TEST_REQUIRE(q_low[b] > 0.0);
    ENZO_TEST_REQUIRE(q_high[b] > q_low[b]);
  }

  // 5. ComputePopIIISchaererRatesForMass including > 500 Msun constant specific luminosity.
  double q_below[4] = {1.0, 1.0, 1.0, 1.0};
  enzo::star::ComputePopIIISchaererRatesForMass(4.0, q_below);
  double q_low_m[4] = {0.0, 0.0, 0.0, 0.0};
  enzo::star::ComputePopIIISchaererRatesForMass(7.0, q_low_m);
  double q_500[4] = {0.0, 0.0, 0.0, 0.0};
  enzo::star::ComputePopIIISchaererRatesForMass(500.0, q_500);
  double q_1000[4] = {0.0, 0.0, 0.0, 0.0};
  enzo::star::ComputePopIIISchaererRatesForMass(1000.0, q_1000);
  double q_2500[4] = {0.0, 0.0, 0.0, 0.0};
  enzo::star::ComputePopIIISchaererRatesForMass(2500.0, q_2500);
  for (int b = 0; b < 4; ++b) {
    ENZO_TEST_REQUIRE(q_below[b] == 0.0);
    ENZO_TEST_REQUIRE(std::fabs(q_low_m[b] - q_low[b]) <= 1e-6 * q_low[b]);
    ENZO_TEST_REQUIRE(q_500[b] > 0.0);
    ENZO_TEST_REQUIRE(std::fabs(q_1000[b] - 2.0 * q_500[b]) <= 1e-12 * q_1000[b]);
    ENZO_TEST_REQUIRE(std::fabs(q_2500[b] - 5.0 * q_500[b]) <= 1e-12 * q_2500[b]);
  }
}

}  // namespace

int main() {
  TestFortranStarMakerHelpers();
  TestFortranCenOstrikerAndDistributedFeedback();
  TestCppSubgridKernels();
  TestStarTypeDescriptors();
  return 0;
}
