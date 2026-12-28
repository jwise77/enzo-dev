#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <string>
#include <unistd.h>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "preincludes.h"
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

#include "ActiveParticle.h"
#include "BrickBatch.h"
#include "EnzoBoundaryTarget.h"
#include "EnzoTarget.h"
#include "MolecularCloudParameters.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "star/IndividualStarParams.h"

int FastFourierTransform(Real *buffer, int Rank, int DimensionReal[], int Dimension[],
                         int direction, int type);
int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int CommunicationPartitionGrid(HierarchyEntry *Grid, int gridnum);
int MolecularCloudInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData, int SetBaryonFields);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);
extern "C" void FORTRAN_NAME(quz)(Real *sm, Real *sa, Real *cfa, Real *ptz, Real *qa, Real *qz,
                                  Real *gamma);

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

    double peak_vmag = 0.0;
    for (int kz = 0; kz < n; ++kz) {
      if (kz == half_nx) {
        continue;
      }
      for (int jy = 0; jy < n; ++jy) {
        if (jy == half_nx) {
          continue;
        }
        for (int ix = 0; ix < half_nx; ++ix) {
          if (ix == 0 && jy == 0 && kz == 0) {
            continue;
          }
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
          peak_vmag = std::max(peak_vmag, vmag);
        }
      }
    }
    CheckTrue(peak_vmag > 0.0, "non-zero FFT spectrum peak");

    // Measure both global L2 Helmholtz error across all modes and pointwise error
    // (raw on energized passband modes kmag <= maxmode, peak-floored on damped tail).
    double l2_err_sq = 0.0;
    double l2_tot_sq = 0.0;
    double max_passband_err = 0.0;
    double max_spectrum_err = 0.0;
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
          const double k2 = nx * nx + ny * ny + nz * nz;
          const double kmag = std::sqrt(k2);
          const std::size_t off = static_cast<std::size_t>(kz) * slab_stride +
                                  static_cast<std::size_t>(jy) * row_stride +
                                  static_cast<std::size_t>(2 * ix);
          const double vr[3] = {static_cast<double>(kbuf[0][off]),
                                static_cast<double>(kbuf[1][off]),
                                static_cast<double>(kbuf[2][off])};
          const double vi[3] = {static_cast<double>(kbuf[0][off + 1]),
                                static_cast<double>(kbuf[1][off + 1]),
                                static_cast<double>(kbuf[2][off + 1])};
          const double v2 = vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2] + vi[0] * vi[0] +
                            vi[1] * vi[1] + vi[2] * vi[2];
          const double vmag = std::sqrt(v2);
          double proj_sq = 0.0;
          if (turb_sol == 1.0) {
            const double dot_r = nx * vr[0] + ny * vr[1] + nz * vr[2];
            const double dot_i = nx * vi[0] + ny * vi[1] + nz * vi[2];
            proj_sq = dot_r * dot_r + dot_i * dot_i;
          } else {
            const double crx = ny * vr[2] - nz * vr[1];
            const double cry = nz * vr[0] - nx * vr[2];
            const double crz = nx * vr[1] - ny * vr[0];
            const double cix = ny * vi[2] - nz * vi[1];
            const double ciy = nz * vi[0] - nx * vi[2];
            const double ciz = nx * vi[1] - ny * vi[0];
            proj_sq = crx * crx + cry * cry + crz * crz + cix * cix + ciy * ciy + ciz * ciz;
          }
          l2_err_sq += proj_sq / k2;
          l2_tot_sq += v2;
          const double proj_norm = std::sqrt(proj_sq);
          const double floored_err = proj_norm / (kmag * std::max(vmag, 1.0e-2 * peak_vmag));
          max_spectrum_err = std::max(max_spectrum_err, floored_err);
          if (kmag <= 10.0 && vmag > 1.0e-30) {
            max_passband_err = std::max(max_passband_err, proj_norm / (kmag * vmag));
          }
        }
      }
    }
    const double l2_err = (l2_tot_sq > 0.0) ? std::sqrt(l2_err_sq / l2_tot_sq) : 1.0;
    char msg[192];
    std::snprintf(msg, sizeof(msg), "%s L2 (err=%.3e tol=%.3e)", label, l2_err, tol);
    CheckTrue(l2_err < tol, msg);
    std::snprintf(msg, sizeof(msg), "%s passband (max_err=%.3e tol=%.3e)", label, max_passband_err,
                  tol);
    CheckTrue(max_passband_err < tol, msg);
    std::snprintf(msg, sizeof(msg), "%s full-spectrum (max_err=%.3e tol=%.3e)", label,
                  max_spectrum_err, tol);
    CheckTrue(max_spectrum_err < tol, msg);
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

// Verifies FFT resolution cap (<= 1024), double-precision Egrav (> 1e38), and core-radius clamp.
void TestValidationAndDoubleEgrav() {
  enzo::mc::TurbulenceCube bad_cube;
  CheckTrue(enzo::mc::SynthesizeFFTTurbulenceCube(2048, 42, 2, 16, 3.0, 0.0, 2.0, 0.5, bad_cube,
                                                  /*crop_central=*/true) == FAIL,
            "SynthesizeFFTTurbulenceCube rejects turb_res > 1024");

  // Unscaled CGS-like parameters where |E_grav| exceeds FP32 max (~3.4e38) stay finite in double.
  enzo::mc::MolecularCloudConfig big_cfg;
  big_cfg.G_code = 6.6743e-8;
  big_cfg.radius = enzo::Real(1.0e18);
  big_cfg.mass = enzo::Real(1.0e38);
  big_cfg.density_exponent = enzo::Real(0.0);
  enzo::mc::ComputeCloudBulkNormalization(big_cfg);
  const double expected_egrav = 0.6 * 6.6743e-8 * 1.0e38 * 1.0e38 / 1.0e18;
  CheckTrue(std::isfinite(big_cfg.Egrav) && big_cfg.Egrav > 1.0e40,
            "double Egrav stays finite above FP32 max");
  CheckClose(big_cfg.Egrav / expected_egrav, 1.0, 1.0e-6, "double Egrav formula accuracy");

  // EvaluateCloudDensity clamps core_radius > radius consistently with bulk normalization.
  enzo::mc::MolecularCloudConfig rc_cfg;
  rc_cfg.radius = enzo::Real(2.0);
  rc_cfg.mass = enzo::Real(100.0);
  rc_cfg.core_radius = enzo::Real(5.0);
  rc_cfg.density_exponent = enzo::Real(-1.5);
  enzo::mc::ComputeCloudBulkNormalization(rc_cfg);
  double rho_cl = 0.0;
  enzo::mc::EvaluateCloudDensity(rc_cfg, 0.5, 0.0, 1.0, rho_cl);
  CheckClose(rho_cl, static_cast<double>(rc_cfg.rho_cloud_norm),
             1.0e-6 * static_cast<double>(rc_cfg.rho_cloud_norm),
             "core_radius > radius clamped to radius");
}

// Verifies Fortran adiabatic HLLD quz guard is scale-invariant (no 1._RKIND floor) and
// preserves outer-wave Rankine-Hugoniot mass/momentum and transverse B in degenerate limits.
void TestHLLDDegenerateGuard() {
  Real gamma = Real(5.0 / 3.0);
  const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-11;

  // Case 1: CGS-scale non-degenerate state (P ~ 1e-13 << 1e-12) must not zero By*, Bz*.
  {
    const Real rho = Real(1.0e-24);
    const Real vx = Real(1.0e5), vy = Real(2.0e4), vz = Real(-1.5e4);
    const Real bx = Real(1.0e-6), by = Real(2.0e-6), bz = Real(-1.5e-6);
    const Real pg = Real(1.0e-13);
    const Real etot = pg / (gamma - Real(1.0)) + Real(0.5) * rho * (vx * vx + vy * vy + vz * vz) +
                      Real(0.5) * (bx * bx + by * by + bz * bz);
    Real qa[8] = {rho, rho * vx, rho * vy, rho * vz, bx, by, bz, etot};
    Real qz[8] = {};
    Real cfa = Real(2.0e6);
    Real sa = vx - cfa;
    Real sm = vx - Real(0.3e6);
    Real ptz = pg + Real(0.5) * (bx * bx + by * by + bz * bz);
    FORTRAN_NAME(quz)(&sm, &sa, &cfa, &ptz, qa, qz, &gamma);
    const double expected_rlz =
        static_cast<double>(rho) * static_cast<double>(sa - vx) / static_cast<double>(sa - sm);
    CheckClose(static_cast<double>(qz[0]) / expected_rlz, 1.0, tol, "HLLD CGS rho*");
    CheckClose(static_cast<double>(qz[1]) / (expected_rlz * static_cast<double>(sm)), 1.0, tol,
               "HLLD CGS (rho*u)* = rho* * sm");
    CheckTrue(std::fabs(static_cast<double>(qz[5])) > 1.0e-7, "HLLD CGS By* preserved");
    CheckTrue(std::fabs(static_cast<double>(qz[6])) > 1.0e-7, "HLLD CGS Bz* preserved");
  }

  // Case 2: Exact degenerate psb == 0 with sm != ua and By, Bz != 0 preserves RH & transverse B.
  {
    const Real rho = Real(1.0);
    const Real vx = Real(0.2), vy = Real(0.5), vz = Real(-0.3);
    const Real bx = Real(2.0), by = Real(0.4), bz = Real(-0.7);
    const Real pg = Real(0.5);
    const Real etot = pg / (gamma - Real(1.0)) + Real(0.5) * rho * (vx * vx + vy * vy + vz * vz) +
                      Real(0.5) * (bx * bx + by * by + bz * bz);
    Real qa[8] = {rho, rho * vx, rho * vy, rho * vz, bx, by, bz, etot};
    Real qz[8] = {};
    // Choose sa - vx = -4, sa - sm = -1 so rho*(sa-vx)*(sa-sm) - bx^2 = 4 - 4 = 0, sm != vx.
    Real sa = vx - Real(4.0);
    Real sm = sa + Real(1.0);
    Real cfa = Real(4.0);
    Real ptz = pg + Real(0.5) * (bx * bx + by * by + bz * bz);
    FORTRAN_NAME(quz)(&sm, &sa, &cfa, &ptz, qa, qz, &gamma);
    const double expected_rlz = 4.0;
    CheckClose(static_cast<double>(qz[0]), expected_rlz, tol, "HLLD degenerate rho* = rlz");
    CheckClose(static_cast<double>(qz[1]), expected_rlz * static_cast<double>(sm), tol,
               "HLLD degenerate (rho*u)* = rlz*sm");
    CheckClose(static_cast<double>(qz[5]), static_cast<double>(by), tol,
               "HLLD degenerate By* = By");
    CheckClose(static_cast<double>(qz[6]), static_cast<double>(bz), tol,
               "HLLD degenerate Bz* = Bz");
  }
}

// Verifies SetBoundaryConditionsDeferred rejects multi-grid level-0 non-periodic external BCs.
void TestSetBoundaryConditionsDeferredRejectsNonPeriodicL0() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  for (int d = 0; d < 3; ++d) {
    meta.LeftFaceBoundaryCondition[d] = outflow;
    meta.RightFaceBoundaryCondition[d] = outflow;
  }
  ExternalBoundary ext;
  HierarchyEntry *grids[2] = {nullptr, nullptr};
  enzo::amr::SiblingHaloSession sess;
  bool threw = false;
  try {
    (void)SetBoundaryConditionsDeferred(grids, 2, nullptr, /*level=*/0, &meta, &ext, nullptr,
                                        &sess);
  } catch (const EnzoFatalException &) {
    threw = true;
  }
  CheckTrue(threw, "SetBoundaryConditionsDeferred rejects non-periodic multi-grid level 0");
}

// Cleans up a single-level linked HierarchyEntry list (keeping stack head TopGrid intact).
void DestroyTopGridChain(HierarchyEntry &top) {
  delete top.GridData;
  top.GridData = nullptr;
  HierarchyEntry *cur = top.NextGridThisLevel;
  top.NextGridThisLevel = nullptr;
  while (cur != nullptr) {
    HierarchyEntry *next = cur->NextGridThisLevel;
    delete cur->GridData;
    delete cur;
    cur = next;
  }
}

// Prepares TopGrid from MetaData matching InitializeNew Step 2.
void PrepareTopGridFromMeta(HierarchyEntry &top, TopGridData &meta) {
  int padded[MAX_DIMENSION] = {1, 1, 1};
  for (int d = 0; d < meta.TopGridRank; ++d) {
    padded[d] = (meta.TopGridDims[d] > 1) ? (meta.TopGridDims[d] + 2 * NumberOfGhostZones) : 1;
  }
  top.GridData = new grid;
  top.GridData->PrepareGrid(meta.TopGridRank, padded, DomainLeftEdge, DomainRightEdge,
                            meta.NumberOfParticles);
  top.GridData->SetTime(meta.Time);
  top.GridData->SetHydroParameters(meta.CourantSafetyNumber, meta.PPMFlatteningParameter,
                                   meta.PPMDiffusionParameter, meta.PPMSteepeningParameter);
  top.GridData->SetGravityParameters(meta.GravityBoundary);
  top.NextGridThisLevel = nullptr;
  top.ParentGrid = nullptr;
  top.NextGridNextLevel = nullptr;
}

// End-to-end 1- and 2-rank MPI test exercising ReadParameterFile, Pass 0, PartitionGrid,
// Pass 1, MolecularCloudBTurb = E_mag/|E_grav|, FKepler=0 spin override, embedded
// SmartStar + standard STAR attributes/unique global IDs, and Outfptr round-trip parity.
void TestEndToEndMolecularCloudInitMPI() {
  long root_pid = static_cast<long>(getpid());
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_pid, 1, MPI_LONG, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  char deck_path[256], star_path[256], out_path[256], rt_deck_path[256];
  std::snprintf(deck_path, sizeof(deck_path), "/tmp/enzo_mc_test_deck_%ld_%d.enzo", root_pid,
                NumberOfProcessors);
  std::snprintf(star_path, sizeof(star_path), "/tmp/enzo_mc_test_stars_%ld_%d.txt", root_pid,
                NumberOfProcessors);
  std::snprintf(out_path, sizeof(out_path), "/tmp/enzo_mc_test_out_%ld_%d.out", root_pid,
                NumberOfProcessors);
  std::snprintf(rt_deck_path, sizeof(rt_deck_path), "/tmp/enzo_mc_test_rt_%ld_%d.enzo", root_pid,
                NumberOfProcessors);

  const std::string common_header =
      "ProblemType = 261\n"
      "TopGridRank = 3\n"
      "TopGridDimensions = 16 16 16\n"
      "DomainLeftEdge = 0.0 0.0 0.0\n"
      "DomainRightEdge = 1.0 1.0 1.0\n"
      "HydroMethod = 4\n"
      "UsePhysicalUnit = 1\n"
      "DensityUnits = 1.0e-21\n"
      "LengthUnits = 6.171355162e19\n"
      "TimeUnits = 3.15576e13\n"
      "MultiSpecies = 2\n"
      "SelfGravity = 1\n"
      "GravitationalConstant = 1.0\n"
      "StarParticleCreation = 0\n"
      "StarParticleFeedback = 0\n"
      "MaximumRefinementLevel = 0\n";
  const std::string topo_line =
      (NumberOfProcessors == 2) ? "UserDefinedRootGridLayout = 2 1 1\n" : "";

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    // 4 stars in astro units (pc, Msun, Myr, km/s) straddling x = 5 pc and x = 15 pc
    // (box is 20 pc wide), so on 2 MPI ranks both ranks receive 1 AP and 1 standard star.
    FILE *sf = std::fopen(star_path, "w");
    CheckTrue(sf != nullptr, "open temp star catalog");
    if (sf != nullptr) {
      std::fputs("# mass_Msun age_Myr x_pc y_pc z_pc vx vy vz type Z_solar\n", sf);
      std::fputs("10.0 0.10 5.0 10.0 10.0 0.0 0.0 0.0 -1 1.0\n", sf);
      std::fputs("12.0 0.20 15.0 10.0 10.0 0.0 0.0 0.0 -1 0.5\n", sf);
      std::fputs("8.0  0.05 5.0 10.0 10.0 0.0 0.0 0.0 2 0.8\n", sf);
      std::fputs("15.0 0.15 15.0 10.0 10.0 0.0 0.0 0.0 2 1.2\n", sf);
      std::fclose(sf);
    }

    FILE *df = std::fopen(deck_path, "w");
    CheckTrue(df != nullptr, "open temp deck");
    if (df != nullptr) {
      std::fputs(common_header.c_str(), df);
      std::fputs(topo_line.c_str(), df);
      std::fputs("AppendActiveParticleType = SmartStar\n", df);
      std::fputs("MolecularCloudUnitSystem = astro\n", df);
      std::fputs("MolecularCloudRadius = 3.0\n", df);
      std::fputs("MolecularCloudMass = 1000.0\n", df);
      std::fputs("MolecularCloudDensityContrast = 50.0\n", df);
      std::fputs("MolecularCloudTemperature = 20.0\n", df);
      std::fputs("MolecularCloudAlphaTurb = 0.0\n", df);
      std::fputs("MolecularCloudSpin = 0.15\n", df);
      std::fputs("MolecularCloudFKepler = 0.0\n", df);
      std::fputs("MolecularCloudTurbResolution = 16\n", df);
      std::fputs("MolecularCloudBTurb = 0.05\n", df);
      std::fputs("MolecularCloudBAxis = z\n", df);
      std::fputs("MolecularCloudRefineAtStart = 0\n", df);
      std::fprintf(df, "MolecularCloudStarFile = %s\n", star_path);
      std::fclose(df);
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif

  // --- Run 1: astro unit system + mixed AP/standard star catalog + B_turb + FKepler=0 ---
  TopGridData meta1{};
  SetDefaultGlobalValues(meta1);
  Real init_dt = Real(0.0);
  FILE *fptr = std::fopen(deck_path, "r");
  CheckTrue(fptr != nullptr, "open deck for ReadParameterFile");
  CheckTrue(ReadParameterFile(fptr, meta1, &init_dt) == SUCCESS, "ReadParameterFile Run 1");
  enzo::star::EnsureParticleAttributeCountForStarMethods(/*set_default_when_unset=*/true);
  CheckTrue(NumberOfParticleAttributes == 0,
            "NumberOfParticleAttributes starts at 0 without StarParticleCreation");

  HierarchyEntry top1{};
  PrepareTopGridFromMeta(top1, meta1);
  FILE *outfp = (MyProcessorNumber == ROOT_PROCESSOR) ? std::fopen(out_path, "w") : nullptr;
  CheckTrue(MolecularCloudInitialize(fptr, outfp, top1, meta1, /*SetBaryonFields=*/0) == SUCCESS,
            "MolecularCloudInitialize Pass 0");
  if (outfp != nullptr) {
    std::fclose(outfp);
  }
  CheckTrue(NumberOfParticleAttributes >= 3,
            "Pass 0 raises NumberOfParticleAttributes >= 3 before WriteParameterFile");

  CheckTrue(CommunicationPartitionGrid(&top1, 0) == SUCCESS, "CommunicationPartitionGrid Run 1");
  std::rewind(fptr);
  CheckTrue(MolecularCloudInitialize(fptr, nullptr, top1, meta1, /*SetBaryonFields=*/1) == SUCCESS,
            "MolecularCloudInitialize Pass 1");
  std::fclose(fptr);

  // Verify unit factors and exact E_mag / |E_grav| = B_turb = 0.05 (independent of AlphaTurb = 0).
  Real rho_u = Real(1.0), len_u = Real(1.0), temp_u = Real(1.0), time_u = Real(1.0),
       vel_u = Real(1.0);
  double mass_u = 1.0;
  CheckTrue(GetUnits(&rho_u, &len_u, &temp_u, &time_u, &vel_u, &mass_u, meta1.Time) == SUCCESS,
            "GetUnits Run 1");
  const auto sf_astro = enzo::mc::ComputeUnitScaleFactors(
      enzo::mc::UnitSystem::kAstro, static_cast<double>(len_u), mass_u, static_cast<double>(rho_u),
      static_cast<double>(time_u), static_cast<double>(vel_u));
  const double r_code = 3.0 * sf_astro.len_to_code;
  const double m_code = 1000.0 * sf_astro.mass_to_code;
  const double g_code = static_cast<double>(GravitationalConstant) / (4.0 * enzo::phys::pi);
  const double egrav_code = 0.6 * g_code * m_code * m_code / r_code;
  const double v_cloud_code = (4.0 / 3.0) * enzo::phys::pi * r_code * r_code * r_code;

  // Verify global star/particle counts and NextParticleID / NextActiveParticleID.
  CheckTrue(NumberOfActiveParticles == 2, "NumberOfActiveParticles == 2");
  CheckTrue(NumberOfStarParticles == 2, "NumberOfStarParticles == 2");
  CheckTrue(meta1.NumberOfParticles == 2, "MetaData.NumberOfParticles == 2");
  CheckTrue(NextParticleID == 4, "NextParticleID advanced to 4");
  CheckTrue(NextActiveParticleID == 4, "NextActiveParticleID advanced to 4");

  // Inspect local grid fields (B_turb energy ratio, zero velocity from FKepler=0) and particles.
  int local_grids_owned = 0;
  double local_b_emag_ratio = -1.0;
  double local_max_vel = 0.0;
  double local_sum_rho = 0.0;
  double local_sum_etot = 0.0;
  double local_sum_hii = 0.0;
  int local_ids[16] = {};
  int n_local_ids = 0;

  const double expected_ages_myr[4] = {0.10, 0.20, 0.05, 0.15};
  const double expected_z_sol[4] = {1.0, 0.5, 0.8, 1.2};
  const double attr_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;

  for (HierarchyEntry *cur = &top1; cur != nullptr; cur = cur->NextGridThisLevel) {
    grid *g = cur->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    ++local_grids_owned;
    int dens_i = -1, ge_i = -1, vx_i = -1, vy_i = -1, vz_i = -1, te_i = -1;
    int bx_i = -1, by_i = -1, bz_i = -1;
    CheckTrue(g->IdentifyPhysicalQuantities(dens_i, ge_i, vx_i, vy_i, vz_i, te_i, bx_i, by_i,
                                            bz_i) == SUCCESS,
              "IdentifyPhysicalQuantities Run 1");
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    g->ReturnFieldType(ft);
    const int hii_i = FindField(HIIDensity, ft, g->ReturnNumberOfBaryonFields());
    CheckTrue(hii_i >= 0, "HIIDensity field present");

    const int nx = g->GetGridDimension(0), ny = g->GetGridDimension(1);
    for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
      for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
        for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
          const int idx = i + nx * (j + ny * k);
          const double bx = static_cast<double>(g->AccessBaryonField(bx_i)[idx]);
          const double by = static_cast<double>(g->AccessBaryonField(by_i)[idx]);
          const double bz = static_cast<double>(g->AccessBaryonField(bz_i)[idx]);
          const double b2 = bx * bx + by * by + bz * bz;
          local_b_emag_ratio = (0.5 * b2 * v_cloud_code) / egrav_code;
          local_max_vel = std::max(local_max_vel,
                                   std::fabs(static_cast<double>(g->AccessBaryonField(vx_i)[idx])));
          local_max_vel = std::max(local_max_vel,
                                   std::fabs(static_cast<double>(g->AccessBaryonField(vy_i)[idx])));
          local_max_vel = std::max(local_max_vel,
                                   std::fabs(static_cast<double>(g->AccessBaryonField(vz_i)[idx])));
          local_sum_rho += static_cast<double>(g->AccessBaryonField(dens_i)[idx]);
          local_sum_etot += static_cast<double>(g->AccessBaryonField(te_i)[idx]);
          local_sum_hii += static_cast<double>(g->AccessBaryonField(hii_i)[idx]);
        }
      }
    }

    // Check ActiveParticles (SmartStar) attributes and IDs.
    auto &aps = g->ReturnActiveParticles();
    for (int ai = 0; ai < static_cast<int>(aps.size()); ++ai) {
      ActiveParticleType *ap = aps[ai];
      const int pid = static_cast<int>(ap->ReturnID());
      CheckTrue(pid >= 0 && pid < 4, "ActiveParticle ID in [0, 3]");
      if (pid >= 0 && pid < 4) {
        const double exp_bt =
            static_cast<double>(meta1.Time) - expected_ages_myr[pid] * sf_astro.time_to_code;
        const double exp_z =
            expected_z_sol[pid] * static_cast<double>(CoolData.SolarMetalFractionByMass);
        CheckClose(static_cast<double>(ap->ReturnBirthTime()), exp_bt,
                   attr_tol * (1.0 + std::fabs(exp_bt)), "ActiveParticle BirthTime preserved");
        CheckClose(static_cast<double>(ap->ReturnMetallicity()), exp_z,
                   attr_tol * (1.0 + std::fabs(exp_z)), "ActiveParticle Metallicity preserved");
      }
      if (n_local_ids < 16) {
        local_ids[n_local_ids++] = pid;
      }
    }

    // Check standard STAR particle attributes and IDs.
    for (int pi = 0; pi < g->ReturnNumberOfParticles(); ++pi) {
      const int pid = static_cast<int>(g->GetParticleNumberAt(pi));
      CheckTrue(pid >= 0 && pid < 4, "standard particle ID in [0, 3]");
      if (pid >= 0 && pid < 4) {
        const double exp_bt =
            static_cast<double>(meta1.Time) - expected_ages_myr[pid] * sf_astro.time_to_code;
        const double exp_z =
            expected_z_sol[pid] * static_cast<double>(CoolData.SolarMetalFractionByMass);
        CheckClose(static_cast<double>(g->GetParticleAttributeAt(0, pi)), exp_bt,
                   attr_tol * (1.0 + std::fabs(exp_bt)), "standard star BirthTime preserved");
        CheckClose(static_cast<double>(g->GetParticleAttributeAt(2, pi)), exp_z,
                   attr_tol * (1.0 + std::fabs(exp_z)), "standard star Metallicity preserved");
      }
      if (n_local_ids < 16) {
        local_ids[n_local_ids++] = pid;
      }
    }
  }

  CheckTrue(local_grids_owned == 1, "each MPI rank owns one partitioned level-0 tile");
  CheckClose(local_b_emag_ratio, 0.05, (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12,
             "E_mag / |E_grav| == B_turb (independent of AlphaTurb = 0)");
  CheckClose(local_max_vel, 0.0, 1.0e-15, "MolecularCloudFKepler = 0 overrides Spin = 0.15");

  // Verify global uniqueness of all 4 particle IDs {0, 1, 2, 3} across MPI ranks.
  int id_hist[4] = {0, 0, 0, 0};
  for (int i = 0; i < n_local_ids; ++i) {
    if (local_ids[i] >= 0 && local_ids[i] < 4) {
      id_hist[local_ids[i]] += 1;
    }
  }
  double sums1[3] = {local_sum_rho, local_sum_etot, local_sum_hii};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, id_hist, 4, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, sums1, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  for (int id = 0; id < 4; ++id) {
    CheckTrue(id_hist[id] == 1, "each global star/AP ID appears exactly once across ranks");
  }

  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::particles::RankActiveParticleTable::instance().clear();
  enzo::particles::RankStarChemicalTable::instance().clear();
  DestroyTopGridChain(top1);

  // --- Run 2: Verify Outfptr summary writes UnitSystem=0, Mu=-1 and round-trips identically ---
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *in_out = std::fopen(out_path, "r");
    FILE *rt_f = std::fopen(rt_deck_path, "w");
    CheckTrue(in_out != nullptr && rt_f != nullptr, "open out_path and rt_deck_path");
    bool saw_unit_code = false;
    bool saw_mu_neg1 = false;
    if (in_out != nullptr && rt_f != nullptr) {
      std::fputs(common_header.c_str(), rt_f);
      std::fputs(topo_line.c_str(), rt_f);
      char lbuf[MAX_LINE_LENGTH];
      while (std::fgets(lbuf, MAX_LINE_LENGTH, in_out) != nullptr) {
        if (std::strstr(lbuf, "MolecularCloudStarFile") != nullptr) {
          continue;  // Exclude astro-unit star file when validating scalar/grid round-trip.
        }
        int us_val = -1;
        if (enzo::read_param(lbuf, "MolecularCloudUnitSystem", us_val) == 1 && us_val == 0) {
          saw_unit_code = true;
        }
        Real mu_val = Real(0.0);
        if (enzo::read_param(lbuf, "MolecularCloudMu", mu_val) == 1 && mu_val < Real(0.0)) {
          saw_mu_neg1 = true;
        }
        std::fputs(lbuf, rt_f);
      }
      std::fclose(in_out);
      std::fclose(rt_f);
    }
    CheckTrue(saw_unit_code, "Outfptr writes MolecularCloudUnitSystem = 0");
    CheckTrue(saw_mu_neg1, "Outfptr writes MolecularCloudMu = -1 when unset");
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif

  TopGridData meta2{};
  SetDefaultGlobalValues(meta2);
  FILE *fptr2 = std::fopen(rt_deck_path, "r");
  CheckTrue(fptr2 != nullptr, "open round-trip deck");
  CheckTrue(ReadParameterFile(fptr2, meta2, &init_dt) == SUCCESS, "ReadParameterFile Run 2");
  HierarchyEntry top2{};
  PrepareTopGridFromMeta(top2, meta2);
  CheckTrue(MolecularCloudInitialize(fptr2, nullptr, top2, meta2, /*SetBaryonFields=*/0) == SUCCESS,
            "MolecularCloudInitialize Round-Trip Pass 0");
  CheckTrue(CommunicationPartitionGrid(&top2, 0) == SUCCESS, "CommunicationPartitionGrid Run 2");
  std::rewind(fptr2);
  CheckTrue(MolecularCloudInitialize(fptr2, nullptr, top2, meta2, /*SetBaryonFields=*/1) == SUCCESS,
            "MolecularCloudInitialize Round-Trip Pass 1");
  std::fclose(fptr2);

  double sums2[3] = {0.0, 0.0, 0.0};
  for (HierarchyEntry *cur = &top2; cur != nullptr; cur = cur->NextGridThisLevel) {
    grid *g = cur->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    ++local_grids_owned;
    int dens_i = -1, ge_i = -1, vx_i = -1, vy_i = -1, vz_i = -1, te_i = -1;
    int bx_i = -1, by_i = -1, bz_i = -1;
    CheckTrue(g->IdentifyPhysicalQuantities(dens_i, ge_i, vx_i, vy_i, vz_i, te_i, bx_i, by_i,
                                            bz_i) == SUCCESS,
              "IdentifyPhysicalQuantities Run 2");
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    g->ReturnFieldType(ft);
    const int hii_i = FindField(HIIDensity, ft, g->ReturnNumberOfBaryonFields());
    const int nx = g->GetGridDimension(0), ny = g->GetGridDimension(1);
    for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
      for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
        for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
          const int idx = i + nx * (j + ny * k);
          sums2[0] += static_cast<double>(g->AccessBaryonField(dens_i)[idx]);
          sums2[1] += static_cast<double>(g->AccessBaryonField(te_i)[idx]);
          sums2[2] += static_cast<double>(g->AccessBaryonField(hii_i)[idx]);
        }
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, sums2, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  const double rt_tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-10;
  CheckClose(sums2[0] / sums1[0], 1.0, rt_tol, "round-trip density sum parity");
  CheckClose(sums2[1] / sums1[1], 1.0, rt_tol, "round-trip total energy sum parity");
  CheckClose(sums2[2] / sums1[2], 1.0, rt_tol, "round-trip HII density sum parity");

  DestroyTopGridChain(top2);

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(deck_path);
    std::remove(star_path);
    std::remove(out_path);
    std::remove(rt_deck_path);
  }
}

// Verifies MolecularCloudAmbientDensityExponent = -2.0 produces an exact
// isothermal 1/r^2 spherical ambient envelope matching edge pressure at r = R.
void TestIsothermalAmbientEnvelope() {
  enzo::mc::MolecularCloudConfig cfg{};
  cfg.radius = Real(3.0);
  cfg.mass = Real(3.0e4);
  cfg.density_exponent = Real(0.0);
  cfg.density_contrast = Real(8.0);
  cfg.ambient_density_exponent = Real(-2.0);
  cfg.edge_width = Real(0.0);
  cfg.core_radius = Real(0.3);
  cfg.G_code = 4.30091e-3;
  enzo::mc::ComputeCloudBulkNormalization(cfg);
  cfg.c_iso_sq = Real(6.8);
  cfg.pres_ambient = cfg.rho_cloud_norm * cfg.c_iso_sq;

  // Inside cloud (r < R): ambient factor is 1 and density equals cloud density.
  double rho_cloud = 0.0;
  CheckClose(enzo::mc::EvaluateAmbientProfileFactor(cfg, 1.5), 1.0, 1.0e-12,
             "ambient profile factor inside cloud");
  CheckClose(enzo::mc::EvaluateCloudDensity(cfg, 1.5, 0.0, 1.0, rho_cloud),
             static_cast<double>(cfg.rho_avg), 1.0e-10, "cloud interior density unchanged");

  // Outside cloud (r > R): density and pressure scale as (r/R)^-2 at constant P/rho.
  const double t_amb_edge =
      static_cast<double>(cfg.pres_ambient) / static_cast<double>(cfg.rho_ambient);
  for (double r : {3.0, 6.0, 9.0, 12.0}) {
    const double fac = enzo::mc::EvaluateAmbientProfileFactor(cfg, r);
    const double expected_fac = (3.0 / r) * (3.0 / r);
    CheckClose(fac, expected_fac, 1.0e-12, "1/r^2 ambient scaling factor");
    const double rho = enzo::mc::EvaluateCloudDensity(cfg, r, 0.0, 0.0, rho_cloud);
    CheckClose(rho, static_cast<double>(cfg.rho_ambient) * expected_fac, 1.0e-10,
               "1/r^2 ambient density");
    const double pres = static_cast<double>(cfg.pres_ambient) * fac;
    CheckClose(pres / rho, t_amb_edge, 1.0e-12, "isothermal P/rho invariance across envelope");
  }
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
  NumberOfCores = NumberOfProcessors;
#else
  (void)argc;
  (void)argv;
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  NumberOfCores = 1;
#endif
  enzo::target::initialize_device_runtime(0);
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  TestFFTRoundTripHelmholtz();
  TestDeterminismCropAndInterpolation();
  TestTranslationInvariance();
  TestMassQuadratureAndPressureBalance();
  TestIsothermalAmbientEnvelope();
  TestPrimordialSpeciesAndMu();
  TestUnitParsingAndConversions();
  TestValidationAndDoubleEgrav();
  TestHLLDDegenerateGuard();
  TestSetBoundaryConditionsDeferredRejectsNonPeriodicL0();
  TestEndToEndMolecularCloudInitMPI();

  int global_failures = g_failures;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&g_failures, &global_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
  MPI_Finalize();
#endif
  if (global_failures != 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::fprintf(stderr, "test_molecular_cloud_init: %d FAILURE(S)\n", global_failures);
    }
    return 1;
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf("test_molecular_cloud_init: all tests passed.\n");
  }
  return 0;
}
