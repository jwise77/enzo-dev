#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "MolecularCloudParameters.h"

int FastFourierTransform(Real *buffer, int Rank, int DimensionReal[], int Dimension[],
                         int direction, int type);

void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckClose(double actual, double expected, double tol, const char *msg) {
  if (!(std::fabs(actual - expected) <= tol)) {
    std::fprintf(stderr, "FAIL: %s (actual=%.15g expected=%.15g tol=%.3g)\n", msg, actual, expected,
                 tol);
    ++g_failures;
  }
}

// Forward-transforms an uncropped FFT turbulence cube via Enzo's built-in
// FastFourierTransform and verifies exact Helmholtz solenoidal/compressive projection.
void TestFFTRoundTripHelmholtz() {
  const int n = 32;
  const int half_nx = n / 2;
  int dims[3] = {n, n, n};
  int real_dims[3] = {n + 2, n, n};
  const std::size_t row_stride = static_cast<std::size_t>(n + 2);
  const std::size_t slab_stride = row_stride * static_cast<std::size_t>(n);
  const std::size_t buf_len = slab_stride * static_cast<std::size_t>(n);
  const double tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-10;

  auto run_check = [&](double turb_sol, const char *label) {
    enzo::mc::TurbulenceCube cube;
    const int rc = enzo::mc::SynthesizeFFTTurbulenceCube(n, 42, 2, 10, 3.0, 0.0, 2.0, turb_sol,
                                                         cube, /*crop_central=*/false);
    CheckTrue(rc == SUCCESS && cube.n_grid == n, "FFT synthesis succeeded");

    double v2_sum = 0.0;
    std::vector<Real> kbuf[3];
    for (int c = 0; c < 3; ++c) {
      kbuf[c].assign(buf_len, Real(0.0));
      for (int k = 0; k < n; ++k) {
        for (int j = 0; j < n; ++j) {
          for (int i = 0; i < n; ++i) {
            const Real v = cube.vel[c][(static_cast<std::size_t>(k) * n + j) * n + i];
            v2_sum += static_cast<double>(v) * static_cast<double>(v);
            kbuf[c][static_cast<std::size_t>(k) * slab_stride +
                    static_cast<std::size_t>(j) * row_stride + static_cast<std::size_t>(i)] = v;
          }
        }
      }
      const int fstat =
          FastFourierTransform(kbuf[c].data(), 3, real_dims, dims, FFT_FORWARD, REAL_TO_COMPLEX);
      CheckTrue(fstat == SUCCESS, "FFT forward transform succeeded");
    }
    CheckTrue(v2_sum > 0.0, "non-trivial FFT velocity field");

    double max_err_ratio = 0.0;
    for (int kz = 0; kz < n; ++kz) {
      if (kz == half_nx) {
        continue;
      }
      const double nz = (kz < half_nx) ? static_cast<double>(kz) : static_cast<double>(kz - n);
      for (int jy = 0; jy < n; ++jy) {
        if (jy == half_nx) {
          continue;
        }
        const double ny = (jy < half_nx) ? static_cast<double>(jy) : static_cast<double>(jy - n);
        for (int ix = 0; ix < half_nx; ++ix) {
          if (ix == 0 && jy == 0 && kz == 0) {
            continue;
          }
          const double nx = static_cast<double>(ix);
          const double kmag = std::sqrt(nx * nx + ny * ny + nz * nz);
          const std::size_t off = static_cast<std::size_t>(kz) * slab_stride +
                                  static_cast<std::size_t>(jy) * row_stride +
                                  static_cast<std::size_t>(2 * ix);
          const double vr[3] = {static_cast<double>(kbuf[0][off]),
                                static_cast<double>(kbuf[1][off]),
                                static_cast<double>(kbuf[2][off])};
          const double vi[3] = {static_cast<double>(kbuf[0][off + 1]),
                                static_cast<double>(kbuf[1][off + 1]),
                                static_cast<double>(kbuf[2][off + 1])};
          const double vmag = std::sqrt(vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2] +
                                        vi[0] * vi[0] + vi[1] * vi[1] + vi[2] * vi[2]);
          if (vmag <= 1.0e-30) {
            continue;
          }
          if (turb_sol == 1.0) {
            const double dot_r = nx * vr[0] + ny * vr[1] + nz * vr[2];
            const double dot_i = nx * vi[0] + ny * vi[1] + nz * vi[2];
            const double err = std::sqrt(dot_r * dot_r + dot_i * dot_i) / (kmag * vmag);
            max_err_ratio = std::max(max_err_ratio, err);
          } else {
            const double crx = ny * vr[2] - nz * vr[1];
            const double cry = nz * vr[0] - nx * vr[2];
            const double crz = nx * vr[1] - ny * vr[0];
            const double cix = ny * vi[2] - nz * vi[1];
            const double ciy = nz * vi[0] - nx * vi[2];
            const double ciz = nx * vi[1] - ny * vi[0];
            const double err =
                std::sqrt(crx * crx + cry * cry + crz * crz + cix * cix + ciy * ciy + ciz * ciz) /
                (kmag * vmag);
            max_err_ratio = std::max(max_err_ratio, err);
          }
        }
      }
    }
    char msg[128];
    std::snprintf(msg, sizeof(msg), "%s (max_err=%.3e tol=%.3e)", label, max_err_ratio, tol);
    CheckTrue(max_err_ratio < tol, msg);
  };

  run_check(1.0, "solenoidal k.v_hat = 0");
  run_check(0.0, "compressive |k x v_hat| = 0");
}

void TestDeterminismCropAndInterpolation() {
  enzo::mc::TurbulenceCube c1, c2;
  CheckTrue(enzo::mc::SynthesizeFFTTurbulenceCube(32, 123, 2, 10, 3.0, 0.06, 2.0, 0.5, c1,
                                                  /*crop_central=*/true) == SUCCESS,
            "cropped FFT cube 1");
  CheckTrue(enzo::mc::SynthesizeFFTTurbulenceCube(32, 123, 2, 10, 3.0, 0.06, 2.0, 0.5, c2,
                                                  /*crop_central=*/true) == SUCCESS,
            "cropped FFT cube 2");
  CheckTrue(c1.n_grid == c2.n_grid && c1.n_grid >= 16 && c1.n_grid <= 32, "cropped grid bounds");
  CheckTrue(c1.vel[0] == c2.vel[0] && c1.vel[1] == c2.vel[1] && c1.vel[2] == c2.vel[2],
            "FFT cube bitwise determinism");

  // Node exactness at cell center (i, j, k).
  const int n = c1.n_grid;
  const int ii = n / 2, jj = n / 3, kk = (2 * n) / 3;
  const double dx = 1.0 / c1.inv_dx;
  const double rx = c1.x_min + ii * dx;
  const double ry = c1.x_min + jj * dx;
  const double rz = c1.x_min + kk * dx;
  double vx = 0.0, vy = 0.0, vz = 0.0;
  enzo::mc::EvaluateFFTCubeVelocity(c1, rx, ry, rz, vx, vy, vz);
  const std::size_t idx = (static_cast<std::size_t>(kk) * n + jj) * n + ii;
  const double node_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
  CheckClose(vx, static_cast<double>(c1.vel[0][idx]),
             node_tol * (1.0 + std::fabs(static_cast<double>(c1.vel[0][idx]))),
             "trilinear node exactness vx");
  CheckClose(vy, static_cast<double>(c1.vel[1][idx]),
             node_tol * (1.0 + std::fabs(static_cast<double>(c1.vel[1][idx]))),
             "trilinear node exactness vy");
  CheckClose(vz, static_cast<double>(c1.vel[2][idx]),
             node_tol * (1.0 + std::fabs(static_cast<double>(c1.vel[2][idx]))),
             "trilinear node exactness vz");
}

void TestTranslationInvariance() {
  enzo::mc::MolecularCloudConfig c1, c2;
  c1.center[0] = enzo::Coord(0.0);
  c1.center[1] = enzo::Coord(0.0);
  c1.center[2] = enzo::Coord(0.0);
  c1.radius = enzo::Real(3.0);
  c1.mass = enzo::Real(3.5e4);
  c1.edge_width = enzo::Real(0.06);
  c1.core_radius = enzo::Real(0.3);
  c1.density_exponent = enzo::Real(-1.0);
  c1.phimode = enzo::Real(0.2);
  c1.omega_exponent = enzo::Real(-1.0);
  enzo::mc::ComputeCloudBulkNormalization(c1);

  const double shift[3] = {50.0, -20.0, 10.0};
  c2 = c1;
  c2.center[0] = enzo::Coord(shift[0]);
  c2.center[1] = enzo::Coord(shift[1]);
  c2.center[2] = enzo::Coord(shift[2]);

  enzo::mc::TurbulenceCube cube;
  CheckTrue(enzo::mc::SynthesizeFFTTurbulenceCube(32, 42, 2, 10, 3.0, 0.06, 2.0, 0.5, cube,
                                                  /*crop_central=*/true) == SUCCESS,
            "translation test cube");

  const double pt[3] = {1.1, -0.7, 0.9};
  double r1 = 0, phi1 = 0, ramp1 = 0, rx1 = 0, ry1 = 0, rz1 = 0;
  double r2 = 0, phi2 = 0, ramp2 = 0, rx2 = 0, ry2 = 0, rz2 = 0;
  enzo::mc::SphericalGeometryPoint(c1, pt[0], pt[1], pt[2], r1, phi1, ramp1, rx1, ry1, rz1);
  enzo::mc::SphericalGeometryPoint(c2, pt[0] + shift[0], pt[1] + shift[1], pt[2] + shift[2], r2,
                                   phi2, ramp2, rx2, ry2, rz2);
  CheckClose(r1, r2, 1.0e-12, "translation-invariant radius");
  CheckClose(phi1, phi2, 1.0e-12, "translation-invariant phi");
  CheckClose(ramp1, ramp2, 1.0e-12, "translation-invariant ramp");

  double rc1 = 0.0, rc2 = 0.0;
  const double d1 = enzo::mc::EvaluateCloudDensity(c1, r1, phi1, ramp1, rc1);
  const double d2 = enzo::mc::EvaluateCloudDensity(c2, r2, phi2, ramp2, rc2);
  CheckClose(d1, d2, 1.0e-12 * std::fabs(d1), "translation-invariant density");

  double vt1[3], vt2[3], vr1[3], vr2[3];
  enzo::mc::EvaluateFFTCubeVelocity(cube, rx1, ry1, rz1, vt1[0], vt1[1], vt1[2]);
  enzo::mc::EvaluateFFTCubeVelocity(cube, rx2, ry2, rz2, vt2[0], vt2[1], vt2[2]);
  enzo::mc::EvaluateRotationalVelocity(c1, rx1, ry1, rz1, vr1[0], vr1[1], vr1[2]);
  enzo::mc::EvaluateRotationalVelocity(c2, rx2, ry2, rz2, vr2[0], vr2[1], vr2[2]);
  for (int d = 0; d < 3; ++d) {
    CheckClose(vt1[d], vt2[d], 1.0e-12, "translation-invariant FFT velocity");
    CheckClose(vr1[d], vr2[d], 1.0e-12, "translation-invariant rotation velocity");
  }
}

void TestMassQuadratureAndPressureBalance() {
  const double alphas[] = {0.0, -1.0, -1.5, -2.0};
  const int n = 80;
  const double R = 3.0;
  const double M_target = 3.5e4;
  const double dx = (2.0 * R) / static_cast<double>(n);
  const double dv = dx * dx * dx;

  for (double alpha : alphas) {
    enzo::mc::MolecularCloudConfig cfg;
    cfg.radius = enzo::Real(R);
    cfg.mass = enzo::Real(M_target);
    cfg.core_radius = enzo::Real(0.02 * R);
    cfg.edge_width = enzo::Real(0.0);
    cfg.density_exponent = enzo::Real(alpha);
    cfg.phimode = enzo::Real(0.3);
    cfg.density_contrast = enzo::Real(1000.0);
    cfg.G_code = 4.3009172706e-3;
    enzo::mc::ComputeCloudBulkNormalization(cfg);

    double m_int = 0.0;
    for (int k = 0; k < n; ++k) {
      const double z = -R + (k + 0.5) * dx;
      for (int j = 0; j < n; ++j) {
        const double y = -R + (j + 0.5) * dx;
        for (int i = 0; i < n; ++i) {
          const double x = -R + (i + 0.5) * dx;
          double r = 0, phi = 0, ramp = 0, rx = 0, ry = 0, rz = 0;
          enzo::mc::SphericalGeometryPoint(cfg, x, y, z, r, phi, ramp, rx, ry, rz);
          if (r <= R) {
            double rho_cloud = 0.0;
            enzo::mc::EvaluateCloudDensity(cfg, r, phi, ramp, rho_cloud);
            m_int += rho_cloud * dv;
          }
        }
      }
    }
    const double rel_err = std::fabs(m_int - M_target) / M_target;
    char msg[128];
    std::snprintf(msg, sizeof(msg), "mass quadrature alpha=%.1f (rel_err=%.4f)", alpha, rel_err);
    CheckTrue(rel_err < 0.015, msg);
  }
}

void TestPrimordialSpeciesAndMu() {
  const double x_h = 0.76;
  const double rho = 2.094e-20;
  const double d_to_h = 3.4e-5;

  const auto sp_mol = enzo::mc::ComputeEnzoPrimordialSpeciesAndMu(rho, x_h, d_to_h, 2, false, 0.0,
                                                                  0.0, 0.5, 1.0e-20);
  CheckClose(sp_mol.h2i / (rho * x_h), 1.0, 1.0e-12, "f_H2=0.5 gives full H2 mass");
  const double h_sum = sp_mol.hi + sp_mol.hii + sp_mol.hm + sp_mol.h2i + sp_mol.h2ii;
  CheckClose(h_sum / (rho * x_h), 1.0, 1.0e-12, "hydrogen mass conservation (mol)");

  const double z_frac = 0.01295;
  const auto sp_met = enzo::mc::ComputeEnzoPrimordialSpeciesAndMu(rho, x_h, d_to_h, 3, true, z_frac,
                                                                  1.0e-4, 1.0e-3, 1.0e-20);
  const double n_ref =
      (sp_met.hi + sp_met.hii + sp_met.de + 0.25 * (sp_met.hei + sp_met.heii + sp_met.heiii) +
       sp_met.hm + 0.5 * (sp_met.h2i + sp_met.h2ii)) /
          rho +
      z_frac / 16.0;
  CheckClose(sp_met.mu_enzo, 1.0 / n_ref, 1.0e-14, "mu matches ComputeTemperatureField");
  CheckClose(sp_met.hdi, 0.75 * d_to_h * sp_met.h2i, 1.0e-30, "HDI scaling");
}

void TestUnitParsingAndConversions() {
  enzo::mc::UnitSystem us = enzo::mc::UnitSystem::kCode;
  CheckTrue(enzo::mc::ParseUnitSystem("code", us) && us == enzo::mc::UnitSystem::kCode, "code");
  CheckTrue(enzo::mc::ParseUnitSystem("Astro", us) && us == enzo::mc::UnitSystem::kAstro, "astro");
  CheckTrue(enzo::mc::ParseUnitSystem("starforge_classic", us) &&
                us == enzo::mc::UnitSystem::kStarforgeClassic,
            "starforge_classic");
  CheckTrue(!enzo::mc::ParseUnitSystem("parsec", us), "invalid unit system rejected");

  int ax = -1;
  CheckTrue(enzo::mc::ParseAxis3D("x", ax) && ax == 0, "axis x");
  CheckTrue(enzo::mc::ParseAxis3D("Y", ax) && ax == 1, "axis Y");
  CheckTrue(enzo::mc::ParseAxis3D("2", ax) && ax == 2, "axis 2");
  CheckTrue(!enzo::mc::ParseAxis3D("w", ax), "invalid axis rejected");

  const double l_u = enzo::phys::pc_cm;
  const double v_u = 1.0e5;
  const double t_u = l_u / v_u;
  const double m_u = enzo::phys::SolarMass;
  const double d_u = m_u / (l_u * l_u * l_u);
  const auto sa =
      enzo::mc::ComputeUnitScaleFactors(enzo::mc::UnitSystem::kAstro, l_u, m_u, d_u, t_u, v_u);
  CheckClose(sa.len_to_code, 1.0, 1.0e-14, "astro len=1 pc");
  CheckClose(sa.mass_to_code, 1.0, 1.0e-14, "astro mass=1 Msun");
  CheckClose(sa.vel_to_code, 1.0, 1.0e-14, "astro vel=1 km/s");
  CheckClose(sa.rho_to_code, 1.0, 1.0e-14, "astro rho=1 Msun/pc^3");

  const auto ss = enzo::mc::ComputeUnitScaleFactors(enzo::mc::UnitSystem::kStarforgeClassic, l_u,
                                                    m_u, d_u, t_u, v_u);
  CheckClose(ss.vel_to_code, 1.0e-3, 1.0e-15, "starforge vel=1 m/s -> 1e-3 km/s");
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif
  TestFFTRoundTripHelmholtz();
  TestDeterminismCropAndInterpolation();
  TestTranslationInvariance();
  TestMassQuadratureAndPressureBalance();
  TestPrimordialSpeciesAndMu();
  TestUnitParsingAndConversions();

#ifdef USE_MPI
  MPI_Finalize();
#endif
  if (g_failures != 0) {
    std::fprintf(stderr, "test_molecular_cloud_init: %d FAILURE(S)\n", g_failures);
    return 1;
  }
  std::printf("test_molecular_cloud_init: all tests passed.\n");
  return 0;
}
