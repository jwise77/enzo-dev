/***********************************************************************
/
/  INITIALIZE TURBULENT ROTATING MAGNETIZED MOLECULAR CLOUD
/
/  PURPOSE:
/    ProblemType = 261 (MolecularCloudInitialize). Ports MakeCloud and
/    Pasta's AMR-ready turbulent molecular cloud initializer to Enzo 4.0,
/    using Enzo's built-in 3D FastFourierTransform solver for dense
/    MakeCloud-style turbulent velocity synthesis, a smooth
/    pressure-balanced tanh cloud boundary, core-softened power-law
/    density and differential rotation, hydro/MHD-RK/MHD-CT support,
/    6/9/12-species primordial chemistry, optional metals and element
/    tracers, and optional embedded star/sink/active particles.
/
/    Uses Enzo's native CellFlaggingMethod criteria (MustRefineRegion 12,
/    Jeans length 6, and Lagrangian baryon-mass criterion 2 preserving
/    Enzo's default level exponent 0) and StopFirstTimeAtLevel without
/    adding a new refinement criterion.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoChemicalRegistry.h"
#include "EnzoEOS.h"
#include "EnzoFormat.h"
#include "EnzoHydroConfig.h"
#include "EnzoParamIO.h"
#include "EnzoPhysConstants.h"
#include "EnzoProblemInitHelpers.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CommunicationUtilities.h"
#include "phys_constants.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"
#include "MolecularCloudParameters.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);
int FastFourierTransform(Real *buffer, int Rank, int DimensionReal[], int Dimension[],
                         int direction, int type);

/*
 * Synthesizes a dense 3D Gaussian random turbulent velocity cube matching
 * MakeCloud.py via Enzo's built-in FastFourierTransform solver (prefort2.F /
 * select_fft.F90). Populates Hermitian-symmetric k-space modes on an N^3 box
 * of side 4*R with low-k (k/kmin)^4 taper, k^-(beta+2)/2 * exp(-k^2/kmax^2)
 * envelope, and Federrath et al. (2010) Helmholtz projection, transforms with
 * three inverse 3D FFTs, and optionally crops the central [-R, R]^3 sub-cube
 * (padded for edge_width). Returns SUCCESS or FAIL.
 */
int enzo::mc::SynthesizeFFTTurbulenceCube(int turb_res, int seed, int minmode, int maxmode,
                                          double radius, double edge_width, double turb_slope,
                                          double turb_sol, enzo::mc::TurbulenceCube &out,
                                          bool crop_central) {
  out = enzo::mc::TurbulenceCube{};
  if (turb_res < 16 || turb_res > 1024 || (turb_res % 2) != 0 || !(radius > 0.0)) {
    return FAIL;
  }

  // Step 1: Allocate padded half-complex k-space buffers for R2C inverse FFTs.
  const int n = turb_res;
  const int half_nx = n / 2;
  int dims[3] = {n, n, n};
  int real_dims[3] = {n + 2, n, n};
  const std::size_t row_stride = static_cast<std::size_t>(n + 2);
  const std::size_t slab_stride = row_stride * static_cast<std::size_t>(n);
  const std::size_t buf_len = slab_stride * static_cast<std::size_t>(n);

  std::vector<Real> kbuf[3];
  for (int c = 0; c < 3; ++c) {
    kbuf[c].assign(buf_len, Real(0.0));
  }

  const int eff_maxmode = std::min(maxmode, half_nx - 1);
  if (eff_maxmode < 1) {
    return SUCCESS;
  }

  // Step 2: Populate Hermitian-symmetric Fourier modes (skipping Nyquist planes).
  // Shell power E(k) = 4*pi*k^2*|v_hat|^2 ~ k^-beta => |v_hat| ~ (k^2)^(-(beta+2)/4).
  std::uint64_t rng_state = static_cast<std::uint64_t>(seed) ^ 0x6a09e667f3bcc908ULL;
  const double kmin2 = static_cast<double>(minmode) * static_cast<double>(minmode);
  const double inv_kmin4 = (kmin2 > 0.0) ? (1.0 / (kmin2 * kmin2)) : 0.0;
  const double inv_kmax2 =
      1.0 / (static_cast<double>(eff_maxmode) * static_cast<double>(eff_maxmode));
  const double amp_exp = -0.25 * (turb_slope + 2.0);
  const double proj_coeff = 1.0 - 2.0 * turb_sol;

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
        // On ix == 0, enforce exact conjugate pairing matching prefort2.F and skip DC.
        int jy_c = 0;
        int kz_c = 0;
        if (ix == 0) {
          jy_c = (n - jy) % n;
          kz_c = (n - kz) % n;
          if (jy * n + kz >= jy_c * n + kz_c) {
            continue;
          }
        }
        const double nx = static_cast<double>(ix);
        const double k2 = nx * nx + ny * ny + nz * nz;
        const double nvec[3] = {nx, ny, nz};

        double re[3] = {};
        double im[3] = {};
        for (int c = 0; c < 3; ++c) {
          re[c] = enzo::mc::HostNormal01(&rng_state);
          im[c] = enzo::mc::HostNormal01(&rng_state);
        }

        double env = std::pow(k2, amp_exp) * std::exp(-k2 * inv_kmax2);
        if (k2 < kmin2 && inv_kmin4 > 0.0) {
          env *= (k2 * k2) * inv_kmin4;
        }

        // Helmholtz projection: sol * xi + (1 - 2*sol) * k * (k . xi) / k^2.
        const double k_dot_re = (nvec[0] * re[0] + nvec[1] * re[1] + nvec[2] * re[2]) / k2;
        const double k_dot_im = (nvec[0] * im[0] + nvec[1] * im[1] + nvec[2] * im[2]) / k2;
        const std::size_t off = static_cast<std::size_t>(kz) * slab_stride +
                                static_cast<std::size_t>(jy) * row_stride +
                                static_cast<std::size_t>(2 * ix);
        const std::size_t off_c = static_cast<std::size_t>(kz_c) * slab_stride +
                                  static_cast<std::size_t>(jy_c) * row_stride;

        for (int c = 0; c < 3; ++c) {
          const double vr = env * (turb_sol * re[c] + proj_coeff * nvec[c] * k_dot_re);
          const double vi = env * (turb_sol * im[c] + proj_coeff * nvec[c] * k_dot_im);
          kbuf[c][off] = static_cast<Real>(vr);
          kbuf[c][off + 1] = static_cast<Real>(vi);
          if (ix == 0) {
            kbuf[c][off_c] = static_cast<Real>(vr);
            kbuf[c][off_c + 1] = static_cast<Real>(-vi);
          }
        }
      }
    }
  }

  // Step 3: Compute central crop geometry over [-2R, +2R]^3, run inverse 3D FFTs,
  // copy real-space sub-cube (0 <= ix < N per prefort2.F), and free FFT buffers.
  const double dx_fft = (4.0 * radius) / static_cast<double>(n);
  int i_start = 0;
  int i_end = n;
  if (crop_central) {
    const int pad =
        (edge_width > 0.0) ? (static_cast<int>(std::ceil(4.0 * edge_width / dx_fft)) + 2) : 1;
    i_start = std::max(0, n / 4 - pad);
    i_end = std::min(n, (3 * n) / 4 + pad);
  }
  const int nc = i_end - i_start;
  out.n_grid = nc;
  out.x_min = -2.0 * radius + (static_cast<double>(i_start) + 0.5) * dx_fft;
  out.inv_dx = 1.0 / dx_fft;

  const std::size_t out_size =
      static_cast<std::size_t>(nc) * static_cast<std::size_t>(nc) * static_cast<std::size_t>(nc);
  for (int c = 0; c < 3; ++c) {
    if (FastFourierTransform(kbuf[c].data(), 3, real_dims, dims, FFT_INVERSE, REAL_TO_COMPLEX) ==
        FAIL) {
      return FAIL;
    }
    out.vel[c].resize(out_size);
    std::size_t dst = 0;
    for (int k = i_start; k < i_end; ++k) {
      const std::size_t k_off = static_cast<std::size_t>(k) * slab_stride;
      for (int j = i_start; j < i_end; ++j) {
        const std::size_t j_off = k_off + static_cast<std::size_t>(j) * row_stride;
        for (int i = i_start; i < i_end; ++i, ++dst) {
          out.vel[c][dst] = kbuf[c][j_off + static_cast<std::size_t>(i)];
        }
      }
    }
    std::vector<Real>().swap(kbuf[c]);
  }
  return SUCCESS;
}

namespace {

using enzo::mc::MolecularCloudConfig;
using enzo::mc::StarRecord;
using enzo::mc::TurbulenceCube;
using enzo::mc::UnitSystem;

struct CloudUnits {
  Real density = Real(1.0);
  Real length = Real(1.0);
  Real temperature = Real(1.0);
  Real time = Real(1.0);
  Real velocity = Real(1.0);
  double mass = 1.0;
};

struct CloudKinematics {
  double shift_v[3] = {0.0, 0.0, 0.0};
  double turb_scale = 0.0;
  double rot_scale = 0.0;
  double m_cloud = 0.0;
  double e_turb_raw = 0.0;
  double e_rot_raw = 0.0;
};

// Finds an existing CellFlaggingMethod slot for method_id, or allocates the first
// INT_UNDEFINED slot. Fails if all MAX_FLAGGING_METHODS slots are occupied.
int EnsureFlaggingMethod(int method_id) {
  for (int s = 0; s < MAX_FLAGGING_METHODS; ++s) {
    if (CellFlaggingMethod[s] == method_id) {
      return s;
    }
  }
  for (int s = 0; s < MAX_FLAGGING_METHODS; ++s) {
    if (CellFlaggingMethod[s] == INT_UNDEFINED) {
      CellFlaggingMethod[s] = method_id;
      return s;
    }
  }
  ENZO_VFAIL("MolecularCloudInitialize: CellFlaggingMethod is full (cannot add method {}).\n",
             method_id);
  return -1;
}

// Finds the zero-based slot of baryon field target on grid g, or -1 if absent.
int FindFieldSlotOnGrid(grid &g, field_type target) noexcept {
  int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  const int nbf = g.ReturnNumberOfBaryonFields();
  g.ReturnFieldType(ft);
  return FindField(target, ft, nbf);
}

// Parses MolecularCloud* parameters from fptr into cfg, converts dimensional
// quantities into Enzo code units, and validates all physical/solver invariants.
void ParseAndValidateMolecularCloudParams(FILE *fptr, const TopGridData &MetaData,
                                          MolecularCloudConfig &cfg, CloudUnits &units,
                                          bool &mu_was_set_in_deck, bool &must_refine_box_in_deck) {
  // Step 1: Validate 3D domain and scan parameter deck lines into cfg.
  if (MetaData.TopGridRank != 3) {
    ENZO_VFAIL("MolecularCloudInitialize requires TopGridRank == 3 (got {}).\n",
               MetaData.TopGridRank);
  }
  cfg = MolecularCloudConfig{};
  mu_was_set_in_deck = false;
  must_refine_box_in_deck = false;

  char line[MAX_LINE_LENGTH];
  char str_buf[MAX_LINE_LENGTH];
  rewind(fptr);
  while (fgets(line, MAX_LINE_LENGTH, fptr) != nullptr) {
    int ret = 0;
    Real dummy_mu = Real(0.0);
    if (enzo::read_param(line, "Mu", dummy_mu) == 1) {
      mu_was_set_in_deck = true;
    }
    FLOAT dummy_box[3] = {};
    if (enzo::read_param_array(line, "MustRefineRegionLeftEdge", dummy_box, 3) == 3 ||
        enzo::read_param_array(line, "MustRefineRegionRightEdge", dummy_box, 3) == 3) {
      must_refine_box_in_deck = true;
    }

    if (enzo::read_param_str(line, "MolecularCloudUnitSystem", str_buf, MAX_LINE_LENGTH) == 1) {
      if (!enzo::mc::ParseUnitSystem(str_buf, cfg.unit_system)) {
        ENZO_VFAIL(
            "MolecularCloudInitialize: invalid MolecularCloudUnitSystem '{}' "
            "(expected code, astro, or starforge_classic).\n",
            str_buf);
      }
      ret += 1;
    }
    if (enzo::read_param_array(line, "MolecularCloudCenter", cfg.center, 3) == 3) {
      cfg.has_explicit_center = true;
      ret += 1;
    }
    // Parse radial profile, thermodynamics, and molecular weight parameters.
    if (enzo::read_param(line, "MolecularCloudRadius", cfg.radius) == 1) {
      cfg.has_explicit_radius = true;
      ret += 1;
    }
    if (enzo::read_param(line, "MolecularCloudMass", cfg.mass) == 1) {
      cfg.has_explicit_mass = true;
      ret += 1;
    }
    ret += enzo::read_param(line, "MolecularCloudNH", cfg.nH);
    if (enzo::read_param(line, "MolecularCloudEdgeWidth", cfg.edge_width) == 1) {
      cfg.has_explicit_edge_width = true;
      ret += 1;
    }
    if (enzo::read_param(line, "MolecularCloudCoreRadius", cfg.core_radius) == 1) {
      cfg.has_explicit_core_radius = true;
      ret += 1;
    }
    ret += enzo::read_param(line, "MolecularCloudDensityExponent", cfg.density_exponent);
    ret += enzo::read_param(line, "MolecularCloudPhiMode", cfg.phimode);
    ret += enzo::read_param(line, "MolecularCloudDensityContrast", cfg.density_contrast);
    ret += enzo::read_param(line, "MolecularCloudAmbientDensityExponent",
                            cfg.ambient_density_exponent);
    if (enzo::read_param(line, "MolecularCloudTemperature", cfg.cloud_temp) == 1) {
      cfg.has_explicit_temp = true;
      ret += 1;
    }
    ret += enzo::read_param(line, "MolecularCloudAmbientTemperature", cfg.ambient_temp);
    if (enzo::read_param(line, "MolecularCloudMu", cfg.mu) == 1) {
      cfg.has_explicit_mu = (cfg.mu > Real(0.0));
      ret += 1;
    }

    // Parse rotation, turbulence spectrum, and magnetic field parameters.
    ret += enzo::read_param(line, "MolecularCloudSpin", cfg.spin);
    ret += enzo::read_param(line, "MolecularCloudFKepler", cfg.f_kepler);
    ret += enzo::read_param(line, "MolecularCloudOmegaExponent", cfg.omega_exponent);
    if (enzo::read_param_str(line, "MolecularCloudRotationAxis", str_buf, MAX_LINE_LENGTH) == 1) {
      if (!enzo::mc::ParseAxis3D(str_buf, cfg.rot_axis)) {
        ENZO_VFAIL("MolecularCloudInitialize: invalid MolecularCloudRotationAxis '{}'.\n", str_buf);
      }
      ret += 1;
    }

    ret += enzo::read_param(line, "MolecularCloudAlphaTurb", cfg.alpha_turb);
    ret += enzo::read_param(line, "MolecularCloudMachTurb", cfg.mach_turb);
    ret += enzo::read_param(line, "MolecularCloudTurbSlope", cfg.turb_slope);
    ret += enzo::read_param(line, "MolecularCloudTurbSolenoidal", cfg.turb_sol);
    ret += enzo::read_param(line, "MolecularCloudTurbMinMode", cfg.minmode);
    ret += enzo::read_param(line, "MolecularCloudTurbMaxMode", cfg.maxmode);
    ret += enzo::read_param(line, "MolecularCloudTurbResolution", cfg.turb_res);
    ret += enzo::read_param(line, "MolecularCloudTurbSeed", cfg.turb_seed);

    ret += enzo::read_param(line, "MolecularCloudBTurb", cfg.bturb);
    if (enzo::read_param_array(line, "MolecularCloudBFixed", cfg.b_fixed, 3) == 3) {
      cfg.has_b_fixed = (cfg.b_fixed[0] != Real(0.0) || cfg.b_fixed[1] != Real(0.0) ||
                         cfg.b_fixed[2] != Real(0.0));
      ret += 1;
    }
    if (enzo::read_param_str(line, "MolecularCloudBAxis", str_buf, MAX_LINE_LENGTH) == 1) {
      if (!enzo::mc::ParseAxis3D(str_buf, cfg.b_axis)) {
        ENZO_VFAIL("MolecularCloudInitialize: invalid MolecularCloudBAxis '{}'.\n", str_buf);
      }
      ret += 1;
    }

    // Parse chemical abundance, metallicity, star-catalog, and AMR keys.
    ret += enzo::read_param(line, "MolecularCloudH2Fraction", cfg.chem_f_H2);
    ret += enzo::read_param(line, "MolecularCloudHIIFraction", cfg.chem_f_HII);
    ret += enzo::read_param(line, "MolecularCloudAmbientHIIFraction", cfg.amb_chem_f_HII);
    ret += enzo::read_param(line, "MolecularCloudUseMetals", cfg.use_metals);
    ret += enzo::read_param(line, "MolecularCloudMetallicity", cfg.metallicity);

    ret += enzo::read_param(line, "MolecularCloudStarMass", cfg.star_mass);
    if (enzo::read_param_array(line, "MolecularCloudStarPosition", cfg.star_pos, 3) == 3) {
      cfg.has_explicit_star_pos = true;
      ret += 1;
    }
    ret += enzo::read_param_array(line, "MolecularCloudStarVelocity", cfg.star_vel, 3);
    ret += enzo::read_param(line, "MolecularCloudStarAge", cfg.star_age);
    ret += enzo::read_param(line, "MolecularCloudStarType", cfg.star_type);
    if (enzo::read_param_str(line, "MolecularCloudStarFile", str_buf, MAX_LINE_LENGTH) == 1) {
      cfg.star_file = str_buf;
      ret += 1;
    }

    ret += enzo::read_param(line, "MolecularCloudRefineAtStart", cfg.refine_at_start);
    ret += enzo::read_param(line, "MolecularCloudMinRefinementLevel", cfg.min_refinement_level);
    ret += enzo::read_param(line, "MolecularCloudAMRJeansCells", cfg.amr_jeans_cells);
    ret += enzo::read_param(line, "MolecularCloudAMRThreshold", cfg.amr_thresh);
    ret += enzo::read_param(line, "MolecularCloudStopAtMaxLevel", cfg.stop_at_max_level);

    if (ret == 0 && std::strstr(line, "=") != nullptr &&
        std::strstr(line, "MolecularCloud") != nullptr && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "MolecularCloudInitialize warning: unrecognized parameter line: {}",
                  line);
    }
  }

  // Step 2: Resolve physical unit factors and default cloud/star centers.
  if (GetUnits(&units.density, &units.length, &units.temperature, &units.time, &units.velocity,
               &units.mass, MetaData.Time) == FAIL) {
    ENZO_FAIL("MolecularCloudInitialize: Error in GetUnits.\n");
  }
  const bool has_phys_units = (UsePhysicalUnit != 0);
  if (cfg.unit_system != UnitSystem::kCode && !has_phys_units) {
    ENZO_FAIL(
        "MolecularCloudInitialize: astro and starforge_classic unit systems require "
        "UsePhysicalUnit = 1.\n");
  }
  if (cfg.nH > Real(0.0) && !has_phys_units) {
    ENZO_FAIL("MolecularCloudInitialize: MolecularCloudNH requires UsePhysicalUnit = 1.\n");
  }

  for (int d = 0; d < 3; ++d) {
    if (!cfg.has_explicit_center) {
      cfg.center[d] = FLOAT(0.5) * (DomainLeftEdge[d] + DomainRightEdge[d]);
    }
    if (!cfg.has_explicit_star_pos) {
      cfg.star_pos[d] = cfg.center[d];
    }
  }

  // Convert astro / starforge_classic inputs into Enzo code units.
  if (cfg.unit_system != UnitSystem::kCode) {
    const auto sf = enzo::mc::ComputeUnitScaleFactors(
        cfg.unit_system, static_cast<double>(units.length), units.mass,
        static_cast<double>(units.density), static_cast<double>(units.time),
        static_cast<double>(units.velocity));
    cfg.radius = static_cast<Real>(static_cast<double>(cfg.radius) * sf.len_to_code);
    if (cfg.has_explicit_edge_width && cfg.edge_width >= Real(0.0)) {
      cfg.edge_width = static_cast<Real>(static_cast<double>(cfg.edge_width) * sf.len_to_code);
    }
    if (cfg.has_explicit_core_radius && cfg.core_radius >= Real(0.0)) {
      cfg.core_radius = static_cast<Real>(static_cast<double>(cfg.core_radius) * sf.len_to_code);
    }
    if (cfg.has_explicit_center) {
      for (int d = 0; d < 3; ++d) {
        cfg.center[d] = static_cast<FLOAT>(static_cast<double>(cfg.center[d]) * sf.len_to_code);
      }
    }
    if (cfg.has_explicit_star_pos) {
      for (int d = 0; d < 3; ++d) {
        cfg.star_pos[d] = static_cast<FLOAT>(static_cast<double>(cfg.star_pos[d]) * sf.len_to_code);
      }
    } else {
      for (int d = 0; d < 3; ++d) {
        cfg.star_pos[d] = cfg.center[d];
      }
    }
    cfg.mass = static_cast<Real>(static_cast<double>(cfg.mass) * sf.mass_to_code);
    cfg.star_mass = static_cast<Real>(static_cast<double>(cfg.star_mass) * sf.mass_to_code);
    cfg.star_age = static_cast<Real>(static_cast<double>(cfg.star_age) * sf.time_to_code);
    for (int d = 0; d < 3; ++d) {
      cfg.star_vel[d] = static_cast<Real>(static_cast<double>(cfg.star_vel[d]) * sf.vel_to_code);
    }
    if (cfg.has_b_fixed) {
      for (int d = 0; d < 3; ++d) {
        cfg.b_fixed[d] = static_cast<Real>(static_cast<double>(cfg.b_fixed[d]) * sf.b_to_code);
      }
    }
    if (cfg.amr_thresh > Real(0.0)) {
      cfg.amr_thresh = static_cast<Real>(static_cast<double>(cfg.amr_thresh) * sf.rho_to_code);
    }
  }

  // Step 3: Derive radius or mass when mean hydrogen number density nH [cm^-3] is given.
  if (cfg.nH > Real(0.0)) {
    const double x_h = std::max(1.0e-6, static_cast<double>(CoolData.HydrogenFractionByMass));
    const double rho_cgs = static_cast<double>(cfg.nH) * enzo::phys::mh / x_h;
    if (cfg.has_explicit_mass) {
      if (!(cfg.mass > Real(0.0))) {
        ENZO_FAIL("MolecularCloudInitialize: MolecularCloudMass must be positive.\n");
      }
      const double mass_g = static_cast<double>(cfg.mass) * units.mass;
      const double r_cm = std::cbrt((mass_g / rho_cgs) * 3.0 / (4.0 * enzo::phys::pi));
      cfg.radius = static_cast<Real>(r_cm / static_cast<double>(units.length));
    } else {
      if (!(cfg.radius > Real(0.0))) {
        ENZO_FAIL("MolecularCloudInitialize: MolecularCloudRadius must be positive.\n");
      }
      const double r_cm = static_cast<double>(cfg.radius) * static_cast<double>(units.length);
      const double mass_g = rho_cgs * (4.0 / 3.0) * enzo::phys::pi * r_cm * r_cm * r_cm;
      cfg.mass = static_cast<Real>(mass_g / units.mass);
    }
  }

  if (!cfg.has_explicit_edge_width || cfg.edge_width < Real(0.0)) {
    cfg.edge_width = Real(0.02) * cfg.radius;
  }
  if (!cfg.has_explicit_core_radius || cfg.core_radius < Real(0.0)) {
    cfg.core_radius = Real(0.02) * cfg.radius;
  }

  // Step 4: Validate all physical, turbulence, chemistry, MHD, and AMR invariants.
  if (!(cfg.radius > Real(0.0)) || !(cfg.mass > Real(0.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require positive Radius and Mass.\n");
  }
  if (!(cfg.edge_width >= Real(0.0)) || !(cfg.core_radius >= Real(0.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require non-negative EdgeWidth and CoreRadius.\n");
  }
  if (cfg.core_radius > cfg.radius) {
    ENZO_FAIL("MolecularCloudInitialize: require CoreRadius <= Radius.\n");
  }
  if (!(cfg.density_exponent > Real(-2.5))) {
    ENZO_FAIL("MolecularCloudInitialize: require DensityExponent > -2.5 for finite E_grav.\n");
  }
  if (!(enzo::abs(cfg.phimode) < Real(1.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require |PhiMode| < 1.0 for positive density.\n");
  }
  if (!(cfg.density_contrast >= Real(1.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require DensityContrast >= 1.0.\n");
  }
  if (!(cfg.ambient_density_exponent <= Real(0.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require AmbientDensityExponent <= 0.0.\n");
  }
  if (!(cfg.cloud_temp > Real(0.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require positive Temperature.\n");
  }
  if (!(cfg.turb_sol >= Real(0.0) && cfg.turb_sol <= Real(1.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require TurbSolenoidal in [0, 1].\n");
  }
  if (cfg.turb_res < 16 || cfg.turb_res > 1024 || (cfg.turb_res % 2) != 0 || cfg.minmode < 1 ||
      cfg.maxmode < cfg.minmode) {
    ENZO_FAIL(
        "MolecularCloudInitialize: require even TurbResolution in [16, 1024] and "
        "1 <= MinMode <= MaxMode.\n");
  }
  if (!(cfg.bturb >= Real(0.0)) || !(cfg.spin >= Real(0.0)) || !(cfg.alpha_turb >= Real(0.0)) ||
      !(cfg.star_mass >= Real(0.0)) || !(cfg.metallicity >= Real(0.0))) {
    ENZO_FAIL(
        "MolecularCloudInitialize: require non-negative BTurb, Spin, AlphaTurb, "
        "StarMass, and Metallicity.\n");
  }
  // Validate species fractions, AMR thresholds, MHD compatibility, and stop flags.
  if (!(cfg.chem_f_H2 >= Real(0.0) && cfg.chem_f_H2 <= Real(0.5)) ||
      !(cfg.chem_f_HII >= Real(0.0) && cfg.chem_f_HII <= Real(1.0)) ||
      !(cfg.amb_chem_f_HII >= Real(0.0) && cfg.amb_chem_f_HII <= Real(1.0))) {
    ENZO_FAIL("MolecularCloudInitialize: require H2Fraction in [0, 0.5] and HII in [0, 1].\n");
  }
  if (cfg.amr_jeans_cells < 0 || cfg.min_refinement_level < 0) {
    ENZO_FAIL(
        "MolecularCloudInitialize: require non-negative AMRJeansCells and "
        "MinRefinementLevel.\n");
  }
  if ((cfg.has_b_fixed || cfg.bturb > Real(0.0)) && !enzo::hydro::is_mhd(HydroMethod)) {
    ENZO_FAIL("MolecularCloudInitialize: BTurb > 0 or BFixed requires an MHD HydroMethod.\n");
  }
  if (cfg.stop_at_max_level != 0) {
    if (MaximumRefinementLevel <= 0) {
      ENZO_FAIL(
          "MolecularCloudInitialize: MolecularCloudStopAtMaxLevel requires "
          "MaximumRefinementLevel > 0.\n");
    }
    if (cfg.min_refinement_level >= MaximumRefinementLevel) {
      ENZO_FAIL(
          "MolecularCloudInitialize: MolecularCloudMinRefinementLevel must be < "
          "MaximumRefinementLevel when MolecularCloudStopAtMaxLevel = 1.\n");
    }
  }
}

// Computes derived bulk densities, binding energy, Enzo-consistent mean molecular
// weights, sound speed, pressure-balanced ambient state, target v_rms, and B vector.
void ResolveDerivedCloudState(MolecularCloudConfig &cfg, const CloudUnits &units,
                              bool mu_was_set_in_deck, bool want_metals) {
  cfg.G_code = static_cast<double>(GravitationalConstant) / (4.0 * enzo::phys::pi);
  if (!(cfg.G_code > 0.0)) {
    ENZO_FAIL("MolecularCloudInitialize: GravitationalConstant must be positive.\n");
  }
  enzo::mc::ComputeCloudBulkNormalization(cfg);

  const double z_frac =
      static_cast<double>(cfg.metallicity) * static_cast<double>(CoolData.SolarMetalFractionByMass);
  const double x_h = static_cast<double>(CoolData.HydrogenFractionByMass);
  const double d_to_h = static_cast<double>(CoolData.DeuteriumToHydrogenRatio);

  if (cfg.has_explicit_mu) {
    cfg.mu_cloud = cfg.mu;
    cfg.mu_ambient = cfg.mu;
  } else if (MultiSpecies > 0) {
    cfg.mu_cloud = static_cast<Real>(enzo::mc::ComputeEnzoPrimordialMu(
        x_h, d_to_h, MultiSpecies, want_metals, z_frac, static_cast<double>(cfg.chem_f_HII),
        static_cast<double>(cfg.chem_f_H2), static_cast<double>(tiny_number)));
    cfg.mu_ambient = static_cast<Real>(enzo::mc::ComputeEnzoPrimordialMu(
        x_h, d_to_h, MultiSpecies, want_metals, z_frac, static_cast<double>(cfg.amb_chem_f_HII),
        0.0, static_cast<double>(tiny_number)));
  } else {
    const Real mu_def = mu_was_set_in_deck ? Mu : Real(2.33);
    cfg.mu_cloud = mu_def;
    cfg.mu_ambient = mu_def;
  }
  if (!mu_was_set_in_deck) {
    Mu = cfg.mu_cloud;
  }

  // Isothermal EOS uses IsothermalSoundSpeed (already converted by ReadParameterFile).
  const bool is_iso = (EOSType == 3);
  cfg.gm1 = (!is_iso && Gamma > Real(1.0)) ? (Gamma - Real(1.0)) : Real(0.0);
  double c_iso_sq_d = 1.0;
  if (is_iso) {
    c_iso_sq_d =
        static_cast<double>(IsothermalSoundSpeed) * static_cast<double>(IsothermalSoundSpeed);
  } else if (UsePhysicalUnit != 0) {
    c_iso_sq_d = (static_cast<double>(cfg.cloud_temp) / static_cast<double>(units.temperature)) /
                 static_cast<double>(cfg.mu_cloud);
  } else if (cfg.has_explicit_temp) {
    c_iso_sq_d = static_cast<double>(cfg.cloud_temp) / static_cast<double>(cfg.mu_cloud);
  }
  cfg.c_iso_sq = static_cast<Real>((c_iso_sq_d > 0.0) ? c_iso_sq_d : 1.0);
  cfg.cs_cloud = static_cast<Real>(std::sqrt(static_cast<double>(cfg.c_iso_sq)));
  cfg.pres_cloud = cfg.rho_avg * cfg.c_iso_sq;

  // Ambient medium is in thermal pressure balance with cloud edge unless overridden.
  if (cfg.ambient_temp > Real(0.0) && !is_iso) {
    const double c_amb_sq_d =
        (UsePhysicalUnit != 0)
            ? ((static_cast<double>(cfg.ambient_temp) / static_cast<double>(units.temperature)) /
               static_cast<double>(cfg.mu_ambient))
            : (static_cast<double>(cfg.ambient_temp) / static_cast<double>(cfg.mu_ambient));
    cfg.pres_ambient = static_cast<Real>(static_cast<double>(cfg.rho_ambient) * c_amb_sq_d);
  } else {
    cfg.pres_ambient = cfg.rho_cloud_norm * cfg.c_iso_sq;
  }

  if (cfg.mach_turb >= Real(0.0)) {
    cfg.vrms = cfg.mach_turb * cfg.cs_cloud;
    cfg.alpha_turb = static_cast<Real>(
        (cfg.Egrav > 0.0) ? (static_cast<double>(cfg.mass) * static_cast<double>(cfg.vrms) *
                             static_cast<double>(cfg.vrms) / cfg.Egrav)
                          : 0.0);
  } else {
    const double vt2 =
        static_cast<double>(cfg.alpha_turb) * cfg.Egrav / static_cast<double>(cfg.mass);
    cfg.vrms = static_cast<Real>(std::sqrt(std::max(0.0, vt2)));
  }

  // Uniform B-field in Enzo Heaviside-Lorentz code units (e_mag = 0.5 * B^2).
  for (int d = 0; d < 3; ++d) {
    cfg.b_vec[d] = Real(0.0);
  }
  if (enzo::hydro::is_mhd(HydroMethod)) {
    if (cfg.has_b_fixed) {
      for (int d = 0; d < 3; ++d) {
        cfg.b_vec[d] = cfg.b_fixed[d];
      }
    } else if (cfg.bturb > Real(0.0)) {
      const double r = static_cast<double>(cfg.radius);
      const double vol_cloud = (4.0 / 3.0) * enzo::phys::pi * r * r * r;
      const double b_mag = std::sqrt(2.0 * static_cast<double>(cfg.bturb) * cfg.Egrav / vol_cloud);
      cfg.b_vec[cfg.b_axis] = static_cast<Real>(b_mag);
    }
  }
}

// Configures Enzo's native CellFlaggingMethod entries (MustRefineRegion 12 when
// min_refinement_level > 0, Jeans length 6, and Lagrangian baryon mass criterion 2
// preserving Enzo's default level exponent 0 unless overridden in the deck) and
// StopFirstTimeAtLevel in Pass 0 before WriteParameterFile runs.
void ConfigureMolecularCloudAMRFlags(TopGridData &MetaData, const MolecularCloudConfig &cfg,
                                     bool must_refine_box_in_deck) {
  if (cfg.min_refinement_level > 0) {
    EnsureFlaggingMethod(12);
    MustRefineRegionMinRefinementLevel =
        std::max(MustRefineRegionMinRefinementLevel, cfg.min_refinement_level);
    if (!must_refine_box_in_deck) {
      const FLOAT r_bound = static_cast<FLOAT>(cfg.radius + Real(3.0) * cfg.edge_width);
      for (int d = 0; d < 3; ++d) {
        MustRefineRegionLeftEdge[d] = std::max(DomainLeftEdge[d], cfg.center[d] - r_bound);
        MustRefineRegionRightEdge[d] = std::min(DomainRightEdge[d], cfg.center[d] + r_bound);
      }
    }
  }
  if (cfg.amr_jeans_cells > 0) {
    EnsureFlaggingMethod(6);
    RefineByJeansLengthSafetyFactor = static_cast<Real>(cfg.amr_jeans_cells);
  }
  if (cfg.amr_thresh > Real(0.0)) {
    const int slot = EnsureFlaggingMethod(2);
    double vol0 = 1.0;
    for (int d = 0; d < MetaData.TopGridRank; ++d) {
      vol0 *= static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]) /
              static_cast<double>(MetaData.TopGridDims[d]);
    }
    MinimumMassForRefinement[slot] = static_cast<Real>(static_cast<double>(cfg.amr_thresh) * vol0);
  }
  if (cfg.stop_at_max_level != 0 && MetaData.StopFirstTimeAtLevel <= 0) {
    MetaData.StopFirstTimeAtLevel = MaximumRefinementLevel;
  }
}

// Builds the unified baryon FieldSchema for Hydro, MHD-RK, MHD-CT (omitting
// TotalEnergy for isothermal MHD_Li), CR, potential, species, metals, and RT rates.
enzo::init::FieldSchema BuildMolecularCloudFieldSchema(const TopGridData &MetaData,
                                                       const MolecularCloudConfig &cfg,
                                                       bool want_metals) {
  enzo::init::FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  enzo::init::HydroFieldsOptions hopts;
  hopts.rank = MetaData.TopGridRank;
  hopts.always_3_vel = mhd;
  hopts.include_total_energy = !(enzo::hydro::is_mhd_ct(HydroMethod) && EOSType == 3);
  hopts.dual_energy = (DualEnergyFormalism != 0);
  hopts.zeus_uses_internal_energy = (HydroMethod == Zeus_Hydro);
  schema.add_hydro(hopts);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, mhd && UsePoissonDivergenceCleaning != 0);
  schema.add_cr(CRModel != 0);
  schema.add_species(MultiSpecies);
  schema.add_metals(want_metals, StarMakerTypeIaSNe != 0, StarMakerTypeIISNeMetalField != 0,
                    MultiMetals == 1);
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);
  const auto &indiv_params = enzo::star::GlobalIndividualStarParams();
  schema.add_fuv_pe_heating(indiv_params.fuv_heating != 0);
  schema.add_if(indiv_params.lw_radiation != 0 && MultiSpecies > 1, kdissH2I, "H2I_kdiss");
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "Grav_Potential");
  return schema;
}

// Reads an optional ASCII star catalog on ROOT_PROCESSOR and broadcasts to all ranks.
// Row format: mass age x y z [vx vy vz [type [Z_solar]]].
void ReadAndBroadcastStarCatalog(const MolecularCloudConfig &cfg, const CloudUnits &units,
                                 std::vector<StarRecord> &stars) {
  stars.clear();
  if (!cfg.star_file.empty()) {
    int n_rec = 0;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      FILE *sf = std::fopen(cfg.star_file.c_str(), "r");
      if (sf == nullptr) {
        n_rec = -1;
      } else {
        char line[MAX_LINE_LENGTH];
        while (std::fgets(line, MAX_LINE_LENGTH, sf) != nullptr) {
          if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') {
            continue;
          }
          std::istringstream iss(line);
          double m = 0.0, age = 0.0, x = 0.0, y = 0.0, z = 0.0;
          if (!(iss >> m >> age >> x >> y >> z)) {
            continue;
          }
          double vx = 0.0, vy = 0.0, vz = 0.0, z_sol = static_cast<double>(cfg.metallicity);
          int ptype = cfg.star_type;
          if (iss >> vx >> vy >> vz) {
            if (iss >> ptype) {
              if (!(iss >> z_sol)) {
                z_sol = static_cast<double>(cfg.metallicity);
              }
            }
          }
          // Populate star catalog record (optional velocity, type, and Z_solar).
          StarRecord rec{};
          rec.mass = static_cast<Real>(m);
          rec.age = static_cast<Real>(age);
          rec.pos[0] = static_cast<FLOAT>(x);
          rec.pos[1] = static_cast<FLOAT>(y);
          rec.pos[2] = static_cast<FLOAT>(z);
          rec.vel[0] = static_cast<Real>(vx);
          rec.vel[1] = static_cast<Real>(vy);
          rec.vel[2] = static_cast<Real>(vz);
          rec.particle_type = ptype;
          rec.metallicity_solar = static_cast<Real>(z_sol);
          stars.push_back(rec);
        }
        std::fclose(sf);
        n_rec = static_cast<int>(stars.size());
      }
    }
    // Broadcast parsed catalog record count and raw structs to all MPI ranks.
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&n_rec, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
#endif
    if (n_rec < 0) {
      ENZO_VFAIL("MolecularCloudInitialize: failed to open MolecularCloudStarFile '{}'.\n",
                 cfg.star_file.c_str());
    }
    if (n_rec > 0) {
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        stars.resize(static_cast<std::size_t>(n_rec));
      }
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Bcast(stars.data(), static_cast<int>(stars.size() * sizeof(StarRecord)), MPI_BYTE,
                  ROOT_PROCESSOR, MPI_COMM_WORLD);
      }
#endif
      // Convert star masses, ages, positions, and velocities into code units.
      if (cfg.unit_system != UnitSystem::kCode) {
        const auto sf = enzo::mc::ComputeUnitScaleFactors(
            cfg.unit_system, static_cast<double>(units.length), units.mass,
            static_cast<double>(units.density), static_cast<double>(units.time),
            static_cast<double>(units.velocity));
        for (StarRecord &rec : stars) {
          rec.mass = static_cast<Real>(static_cast<double>(rec.mass) * sf.mass_to_code);
          rec.age = static_cast<Real>(static_cast<double>(rec.age) * sf.time_to_code);
          for (int d = 0; d < 3; ++d) {
            rec.pos[d] = static_cast<FLOAT>(static_cast<double>(rec.pos[d]) * sf.len_to_code);
            rec.vel[d] = static_cast<Real>(static_cast<double>(rec.vel[d]) * sf.vel_to_code);
          }
        }
      }
    }
  } else if (cfg.star_mass > Real(0.0)) {
    StarRecord s{};
    s.mass = cfg.star_mass;
    s.age = cfg.star_age;
    for (int d = 0; d < 3; ++d) {
      s.pos[d] = cfg.star_pos[d];
      s.vel[d] = cfg.star_vel[d];
    }
    s.metallicity_solar = cfg.metallicity;
    s.particle_type = cfg.star_type;
    stars.push_back(s);
  }
}

// Performs global MPI_SUM reduction over active cells of all partitioned level-0
// grids to compute exact cloud COM velocity shift, turbulent scale, and spin scale.
CloudKinematics CalibrateCloudKinematicsOnLevel0(HierarchyEntry &TopGrid,
                                                 const MolecularCloudConfig &cfg,
                                                 const TurbulenceCube &turb_cube) {
  double sum[10] = {};
  const bool has_rot =
      (cfg.f_kepler >= Real(0.0)) ? (cfg.f_kepler > Real(0.0)) : (cfg.spin > Real(0.0));

  for (HierarchyEntry *cur = &TopGrid; cur != nullptr; cur = cur->NextGridThisLevel) {
    grid *g = cur->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int is = g->GetGridStartIndex(0), ie = g->GetGridEndIndex(0);
    const int js = g->GetGridStartIndex(1), je = g->GetGridEndIndex(1);
    const int ks = g->GetGridStartIndex(2), ke = g->GetGridEndIndex(2);
    const double dx = static_cast<double>(g->GetCellWidth(0, is));
    const double dy = static_cast<double>(g->GetCellWidth(1, js));
    const double dz = static_cast<double>(g->GetCellWidth(2, ks));
    const double vol = dx * dy * dz;

    for (int k = ks; k <= ke; ++k) {
      const double z = static_cast<double>(g->GetCellLeftEdge(2, k)) + 0.5 * dz;
      for (int j = js; j <= je; ++j) {
        const double y = static_cast<double>(g->GetCellLeftEdge(1, j)) + 0.5 * dy;
        for (int i = is; i <= ie; ++i) {
          const double x = static_cast<double>(g->GetCellLeftEdge(0, i)) + 0.5 * dx;
          double r = 0.0, phi = 0.0, ramp = 0.0, rx = 0.0, ry = 0.0, rz = 0.0;
          enzo::mc::SphericalGeometryPoint(cfg, x, y, z, r, phi, ramp, rx, ry, rz);
          if (!(ramp > 0.0)) {
            continue;
          }
          double rho_cloud = 0.0;
          const double rho = enzo::mc::EvaluateCloudDensity(cfg, r, phi, ramp, rho_cloud);
          const double dm = vol * rho;
          const double w = ramp * dm;

          double vt1 = 0.0, vt2 = 0.0, vt3 = 0.0;
          enzo::mc::EvaluateFFTCubeVelocity(turb_cube, rx, ry, rz, vt1, vt2, vt3);
          vt1 *= ramp;
          vt2 *= ramp;
          vt3 *= ramp;

          double vr1 = 0.0, vr2 = 0.0, vr3 = 0.0;
          if (has_rot) {
            enzo::mc::EvaluateRotationalVelocity(cfg, rx, ry, rz, vr1, vr2, vr3);
            vr1 *= ramp;
            vr2 *= ramp;
            vr3 *= ramp;
          }

          // Accumulate weighted mass, momentum, and kinetic-energy moments.
          sum[0] += w;
          sum[1] += dm * vt1;
          sum[2] += dm * vt2;
          sum[3] += dm * vt3;
          sum[4] += 0.5 * dm * (vt1 * vt1 + vt2 * vt2 + vt3 * vt3);
          sum[5] += 0.5 * dm * (vr1 * vr1 + vr2 * vr2 + vr3 * vr3);
          sum[6] += w * vt1;
          sum[7] += w * vt2;
          sum[8] += w * vt3;
          sum[9] += ramp * w;
        }
      }
    }
  }

// Unconditional reduction across all MPI ranks (including ranks owning 0 level-0 tiles).
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, sum, 10, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  CloudKinematics kin{};
  kin.m_cloud = sum[0];
  if (kin.m_cloud > 0.0) {
    kin.shift_v[0] = sum[1] / kin.m_cloud;
    kin.shift_v[1] = sum[2] / kin.m_cloud;
    kin.shift_v[2] = sum[3] / kin.m_cloud;
  }
  const double shift_sq = kin.shift_v[0] * kin.shift_v[0] + kin.shift_v[1] * kin.shift_v[1] +
                          kin.shift_v[2] * kin.shift_v[2];
  kin.e_turb_raw = std::max(
      0.0, sum[4] - (kin.shift_v[0] * sum[6] + kin.shift_v[1] * sum[7] + kin.shift_v[2] * sum[8]) +
               0.5 * shift_sq * sum[9]);
  kin.e_rot_raw = sum[5];

  const double target_e_turb =
      (cfg.mach_turb >= Real(0.0))
          ? (0.5 * kin.m_cloud * static_cast<double>(cfg.vrms) * static_cast<double>(cfg.vrms))
          : (0.5 * static_cast<double>(cfg.alpha_turb) * cfg.Egrav);
  const bool want_turb =
      (cfg.mach_turb >= Real(0.0)) ? (cfg.mach_turb > Real(0.0)) : (cfg.alpha_turb > Real(0.0));
  if (kin.e_turb_raw > 1.0e-30 && want_turb && target_e_turb > 0.0) {
    kin.turb_scale = std::sqrt(target_e_turb / kin.e_turb_raw);
  }

  if (cfg.f_kepler >= Real(0.0)) {
    if (cfg.f_kepler > Real(0.0) && cfg.radius > Real(0.0)) {
      const double rad = static_cast<double>(cfg.radius);
      const double v_kep = std::sqrt(cfg.G_code * static_cast<double>(cfg.mass) / rad);
      kin.rot_scale = (static_cast<double>(cfg.f_kepler) * v_kep) / rad;
    }
  } else if (kin.e_rot_raw > 1.0e-30 && cfg.spin > Real(0.0)) {
    const double target_e_rot = static_cast<double>(cfg.spin) * cfg.Egrav;
    kin.rot_scale = std::sqrt(target_e_rot / kin.e_rot_raw);
  }
  return kin;
}

// Populates all baryon, MHD (cell + CT face), primordial species, metal, chemical
// tracer, and optional radiation fields on a single grid using exact analytic
// profiles and trilinearly interpolated FFT turbulence. Executes schema
// registration on all ranks before returning early on non-owning ranks.
int PopulateMolecularCloudGrid(grid *g, const enzo::init::FieldSchema &schema,
                               const MolecularCloudConfig &cfg, const TurbulenceCube &turb_cube,
                               const CloudKinematics &kin, bool want_metals, bool allocate_fields) {
  if (g == nullptr) {
    return FAIL;
  }
  if (allocate_fields) {
    g->ApplyFieldSchema(schema);
  }
  if (g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }
  if (allocate_fields || g->AccessBaryonField(0) == nullptr) {
    g->AllocateGrids();
  }

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*g, hf) == FAIL) {
    ENZO_FAIL("MolecularCloudInitialize: Error in IdentifyGridHydroMHDFields.\n");
  }

  int rank = 3;
  int dims[MAX_DIMENSION] = {1, 1, 1};
  FLOAT gle[MAX_DIMENSION] = {};
  FLOAT gre[MAX_DIMENSION] = {};
  g->ReturnGridInfo(&rank, dims, gle, gre);
  const int size = dims[0] * dims[1] * dims[2];

  // Fill uniform face-centered B and zero electric fields for constrained transport.
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    for (int f = 0; f < 3; ++f) {
      Real *bf = g->GetMagneticFieldHost(f);
      if (bf != nullptr) {
        std::fill_n(bf, g->GetMagneticSize(f), cfg.b_vec[f]);
      }
      Real *ef = g->GetElectricFieldHost(f);
      if (ef != nullptr) {
        std::fill_n(ef, g->GetElectricSize(f), Real(0.0));
      }
    }
  }

  // Zero optional divergence-cleaning potential Phip before writing cell MHD fields.
  const int f_phip = FindFieldSlotOnGrid(*g, Phi_pField);
  if (f_phip >= 0) {
    std::fill_n(g->AccessBaryonField(f_phip), size, Real(0.0));
  }

  int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
  int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
  if (MultiSpecies > 0) {
    if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                 H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("MolecularCloudInitialize: Error in IdentifySpeciesFields.\n");
    }
  }
  const int f_metal = want_metals ? FindFieldSlotOnGrid(*g, Metallicity) : -1;
  const double z_frac =
      static_cast<double>(cfg.metallicity) * static_cast<double>(CoolData.SolarMetalFractionByMass);
  const double x_h = static_cast<double>(CoolData.HydrogenFractionByMass);
  const double d_to_h = static_cast<double>(CoolData.DeuteriumToHydrogenRatio);
  const bool has_rot = (kin.rot_scale != 0.0);
  const double p_amb = static_cast<double>(cfg.pres_ambient);
  const double c_iso_sq = static_cast<double>(cfg.c_iso_sq);
  const double gm1 = static_cast<double>(cfg.gm1);

  int idx = 0;
  for (int k = 0; k < dims[2]; ++k) {
    const double dz = static_cast<double>(g->GetCellWidth(2, k));
    const double z = static_cast<double>(g->GetCellLeftEdge(2, k)) + 0.5 * dz;
    for (int j = 0; j < dims[1]; ++j) {
      const double dy = static_cast<double>(g->GetCellWidth(1, j));
      const double y = static_cast<double>(g->GetCellLeftEdge(1, j)) + 0.5 * dy;
      for (int i = 0; i < dims[0]; ++i, ++idx) {
        const double dx = static_cast<double>(g->GetCellWidth(0, i));
        const double x = static_cast<double>(g->GetCellLeftEdge(0, i)) + 0.5 * dx;

        double r = 0.0, phi = 0.0, ramp = 0.0, rx = 0.0, ry = 0.0, rz = 0.0;
        enzo::mc::SphericalGeometryPoint(cfg, x, y, z, r, phi, ramp, rx, ry, rz);
        double rho_cloud = 0.0;
        const double rho_d = enzo::mc::EvaluateCloudDensity(cfg, r, phi, ramp, rho_cloud);
        const double p_local_cloud = rho_cloud * c_iso_sq;
        const double p_local_amb = p_amb * enzo::mc::EvaluateAmbientProfileFactor(cfg, r);
        const double pres_d = p_local_amb + (p_local_cloud - p_local_amb) * ramp;
        const double e_int_d = (gm1 > 0.0) ? (pres_d / (gm1 * rho_d)) : 0.0;

        // Calibrate turbulent velocity with exact global COM shift and scale factor.
        double vt1 = 0.0, vt2 = 0.0, vt3 = 0.0;
        enzo::mc::EvaluateFFTCubeVelocity(turb_cube, rx, ry, rz, vt1, vt2, vt3);
        vt1 = (vt1 * ramp - kin.shift_v[0] * ramp) * kin.turb_scale;
        vt2 = (vt2 * ramp - kin.shift_v[1] * ramp) * kin.turb_scale;
        vt3 = (vt3 * ramp - kin.shift_v[2] * ramp) * kin.turb_scale;

        double vr1 = 0.0, vr2 = 0.0, vr3 = 0.0;
        if (has_rot) {
          enzo::mc::EvaluateRotationalVelocity(cfg, rx, ry, rz, vr1, vr2, vr3);
          vr1 *= kin.rot_scale * ramp;
          vr2 *= kin.rot_scale * ramp;
          vr3 *= kin.rot_scale * ramp;
        }

        // Write MHD cell fields first so WriteCellHydroMHDState includes 0.5*B^2/rho.
        if (hf.has_mhd) {
          if (hf.B1Num >= 0)
            g->AccessBaryonField(hf.B1Num)[idx] = cfg.b_vec[0];
          if (hf.B2Num >= 0)
            g->AccessBaryonField(hf.B2Num)[idx] = cfg.b_vec[1];
          if (hf.B3Num >= 0)
            g->AccessBaryonField(hf.B3Num)[idx] = cfg.b_vec[2];
          if (hf.PhiNum >= 0)
            g->AccessBaryonField(hf.PhiNum)[idx] = Real(0.0);
        }
        enzo::init::WriteCellHydroMHDState(*g, hf, idx, static_cast<Real>(rho_d),
                                           static_cast<Real>(e_int_d), static_cast<Real>(vt1 + vr1),
                                           static_cast<Real>(vt2 + vr2),
                                           static_cast<Real>(vt3 + vr3));

        // Populate primordial chemistry and optional metallicity mass fields.
        if (MultiSpecies > 0) {
          const double f_hii_loc =
              static_cast<double>(cfg.amb_chem_f_HII) +
              (static_cast<double>(cfg.chem_f_HII) - static_cast<double>(cfg.amb_chem_f_HII)) *
                  ramp;
          const double f_h2_loc = static_cast<double>(cfg.chem_f_H2) * ramp;
          const auto sp = enzo::mc::ComputeEnzoPrimordialSpeciesAndMu(
              rho_d, x_h, d_to_h, MultiSpecies, want_metals, z_frac, f_hii_loc, f_h2_loc,
              static_cast<double>(tiny_number));
          g->AccessBaryonField(DeNum)[idx] = static_cast<Real>(sp.de);
          g->AccessBaryonField(HINum)[idx] = static_cast<Real>(sp.hi);
          g->AccessBaryonField(HIINum)[idx] = static_cast<Real>(sp.hii);
          g->AccessBaryonField(HeINum)[idx] = static_cast<Real>(sp.hei);
          g->AccessBaryonField(HeIINum)[idx] = static_cast<Real>(sp.heii);
          g->AccessBaryonField(HeIIINum)[idx] = static_cast<Real>(sp.heiii);
          if (MultiSpecies > 1) {
            g->AccessBaryonField(HMNum)[idx] = static_cast<Real>(sp.hm);
            g->AccessBaryonField(H2INum)[idx] = static_cast<Real>(sp.h2i);
            g->AccessBaryonField(H2IINum)[idx] = static_cast<Real>(sp.h2ii);
          }
          if (MultiSpecies > 2) {
            g->AccessBaryonField(DINum)[idx] = static_cast<Real>(sp.di);
            g->AccessBaryonField(DIINum)[idx] = static_cast<Real>(sp.dii);
            g->AccessBaryonField(HDINum)[idx] = static_cast<Real>(sp.hdi);
          }
        }
        if (f_metal >= 0) {
          g->AccessBaryonField(f_metal)[idx] = static_cast<Real>(z_frac * rho_d);
        }
      }
    }
  }

  // Initialize individual chemical element tracers and zero optional CR/potential/RT slots.
  if (MultiMetals == 2) {
    auto chem_cfg = enzo::chem::GlobalConfig();
    chem_cfg.scaled_solar_init = 1;
    enzo::chem::InitializeGridChemicalTracerFields(*g, nullptr, chem_cfg);
  }
  for (field_type zft : {CRDensity, GravPotential, FUVRate, PeHeatingRate, kdissH2I}) {
    const int slot = FindFieldSlotOnGrid(*g, zft);
    if (slot >= 0) {
      std::fill_n(g->AccessBaryonField(slot), size, Real(0.0));
    }
  }
  return SUCCESS;
}

// Recursively finds the finest AMR grid whose half-open bounds [gle, gre) contain pos.
grid *FindFinestContainingGrid(HierarchyEntry *entry, const FLOAT pos[3], int cur_level,
                               int &out_level) {
  for (HierarchyEntry *cur = entry; cur != nullptr; cur = cur->NextGridThisLevel) {
    grid *g = cur->GridData;
    if (g == nullptr) {
      continue;
    }
    int rank = 3;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT gle[MAX_DIMENSION] = {};
    FLOAT gre[MAX_DIMENSION] = {};
    g->ReturnGridInfo(&rank, dims, gle, gre);
    if (pos[0] >= gle[0] && pos[0] < gre[0] && pos[1] >= gle[1] && pos[1] < gre[1] &&
        pos[2] >= gle[2] && pos[2] < gre[2]) {
      if (cur->NextGridNextLevel != nullptr) {
        grid *child =
            FindFinestContainingGrid(cur->NextGridNextLevel, pos, cur_level + 1, out_level);
        if (child != nullptr) {
          return child;
        }
      }
      out_level = cur_level;
      return g;
    }
  }
  return nullptr;
}

// Pre-order traversal collecting all grid pointers and returning local maximum AMR level.
int CollectHierarchyGrids(HierarchyEntry *entry, int cur_level, std::vector<grid *> &out) {
  int max_lvl = cur_level;
  for (HierarchyEntry *cur = entry; cur != nullptr; cur = cur->NextGridThisLevel) {
    if (cur->GridData != nullptr) {
      out.push_back(cur->GridData);
      max_lvl = std::max(max_lvl, cur_level);
    }
    if (cur->NextGridNextLevel != nullptr) {
      max_lvl =
          std::max(max_lvl, CollectHierarchyGrids(cur->NextGridNextLevel, cur_level + 1, out));
    }
  }
  return max_lvl;
}

// Ensures NumberOfParticleAttributes is sized for embedded stars or ActiveParticles
// (4 for individual/single stars storing InitialMass, 3 otherwise) before serialization.
void EnsureMolecularCloudParticleAttributes(const std::vector<StarRecord> &stars) {
  if (stars.empty()) {
    return;
  }
  bool need_four_attrs = false;
  for (const StarRecord &sp : stars) {
    const int pt = enzo::abs(sp.particle_type);
    if (sp.particle_type >= 0 &&
        (pt == PARTICLE_TYPE_INDIVIDUAL_STAR || pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
         pt == PARTICLE_TYPE_SINGLE_STAR)) {
      need_four_attrs = true;
      break;
    }
  }
  const int min_attrs = need_four_attrs ? 4 : 3;
  if (NumberOfParticleAttributes == INT_UNDEFINED || NumberOfParticleAttributes < min_attrs) {
    NumberOfParticleAttributes = min_attrs;
  }
}

// Deposits optional embedded stars, sinks, or active particles onto their finest
// enclosing leaf grids so ParticleMass = M_code / dx_finest^3 matches host cell volume.
int DepositMolecularCloudStars(HierarchyEntry &TopGrid, TopGridData &MetaData,
                               const std::vector<StarRecord> &stars, const CloudUnits &units,
                               FLOAT sim_time, PINT base_id) {
  if (stars.empty()) {
    return SUCCESS;
  }

  EnsureMolecularCloudParticleAttributes(stars);

  // Load PARSEC, OSTAR2002 radiation, and yield tables when individual stars are requested.
  bool need_indiv_table = false;
  for (const StarRecord &sp : stars) {
    const int pt = enzo::abs(sp.particle_type);
    if (sp.particle_type >= 0 && pt == PARTICLE_TYPE_INDIVIDUAL_STAR) {
      need_indiv_table = true;
      break;
    }
  }
  if (need_indiv_table) {
    const auto &indiv_params = enzo::star::GlobalIndividualStarParams();
    if (enzo::star::ParsecZamsTable::instance().ensure_loaded(indiv_params.table_directory) ==
        FAIL) {
      ENZO_FAIL("MolecularCloudInitialize: Failed to load PARSEC ZAMS table.\n");
    }
    if (StarParticleRadiativeFeedback || RadiativeTransfer || indiv_params.fuv_heating != 0 ||
        indiv_params.lw_radiation != 0 || indiv_params.ir_radiation != 0) {
      if (enzo::star::Ostar2002Table::instance().ensure_loaded(indiv_params.table_directory) ==
          FAIL) {
        ENZO_FAIL("MolecularCloudInitialize: Failed to load OSTAR2002 radiation table.\n");
      }
    }
    if (MultiMetals == 2 && enzo::chem::GlobalConfig().follow_stellar_yields != 0) {
      if (enzo::star::StellarYieldTableSet::instance().ensure_loaded(
              indiv_params.stellar_yields_filename, indiv_params.table_directory) == FAIL) {
        ENZO_FAIL("MolecularCloudInitialize: Failed to load IndividualStarYields.h5.\n");
      }
    }
  }

  std::vector<grid *> all_grids;
  CollectHierarchyGrids(&TopGrid, 0, all_grids);
  std::vector<std::vector<std::size_t>> std_per_grid(all_grids.size());
  std::vector<std::vector<std::size_t>> ap_per_grid(all_grids.size());
  std::vector<int> grid_levels(all_grids.size(), 0);

  // Assign each star record to its finest enclosing leaf grid (standard or AP).
  for (std::size_t si = 0; si < stars.size(); ++si) {
    int owner_lvl = 0;
    grid *owner = FindFinestContainingGrid(&TopGrid, stars[si].pos, 0, owner_lvl);
    if (owner == nullptr) {
      ENZO_VFAIL("MolecularCloudInitialize: star {} at ({:g}, {:g}, {:g}) outside domain.\n", si,
                 stars[si].pos[0], stars[si].pos[1], stars[si].pos[2]);
    }
    const bool use_ap = (stars[si].particle_type < 0 && EnabledActiveParticlesCount > 0);
    for (std::size_t gi = 0; gi < all_grids.size(); ++gi) {
      if (all_grids[gi] == owner) {
        grid_levels[gi] = owner_lvl;
        if (use_ap) {
          ap_per_grid[gi].push_back(si);
        } else {
          std_per_grid[gi].push_back(si);
        }
        break;
      }
    }
  }

  PINT local_std_stars = 0;
  PINT local_ap_stars = 0;
  PINT local_std_particles = 0;
  const int solar_table = enzo::chem::GlobalConfig().solar_table;
  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  const bool need_chem_tbl = (MultiMetals == 2);
  if (need_chem_tbl) {
    chem_tbl.ensure_schema();
  }

  for (std::size_t gi = 0; gi < all_grids.size(); ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const FLOAT dx = g->GetCellWidth(0, 0);
    const FLOAT dy = g->GetCellWidth(1, 0);
    const FLOAT dz = g->GetCellWidth(2, 0);
    const double cell_vol =
        static_cast<double>(dx) * static_cast<double>(dy) * static_cast<double>(dz);

    // Deposit enabled ActiveParticle instances (e.g., SmartStar or AccretingParticle)
    // polymorphically via PopulateFromGridParticle before writing standard particles so
    // protected type, BirthTime, DynamicalTime, and Metallicity fields are stamped cleanly.
    const auto &assigned_ap = ap_per_grid[gi];
    if (!assigned_ap.empty() && EnabledActiveParticlesCount > 0 &&
        EnabledActiveParticles[0] != nullptr &&
        EnabledActiveParticles[0]->particle_instance != nullptr) {
      const int n_ap = static_cast<int>(assigned_ap.size());
      const int ap_type_id = EnabledActiveParticles[0]->GetEnabledParticleID();
      ActiveParticleList<ActiveParticleType> new_aps(n_ap);
      ActiveParticleFormationData fdata{};
      fdata.level = grid_levels[gi];
      fdata.GridID = g->GetGridID();
      g->AllocateNewParticles(n_ap);
      g->SetNumberOfParticles(n_ap);
      for (int qi = 0; qi < n_ap; ++qi) {
        const std::size_t si = assigned_ap[static_cast<std::size_t>(qi)];
        const StarRecord &sp = stars[si];
        const PINT pid = base_id + static_cast<PINT>(si);
        const Real pmass = static_cast<Real>(static_cast<double>(sp.mass) / cell_vol);
        const Real z_abs = sp.metallicity_solar * CoolData.SolarMetalFractionByMass;
        const Real attr[3] = {static_cast<Real>(sim_time - sp.age), Real(0.0), z_abs};
        g->SetParticleAt(qi, pmass, pid, PARTICLE_TYPE_MUST_REFINE, sp.pos, sp.vel, attr,
                         std::min(3, NumberOfParticleAttributes));
        ActiveParticleType *ap = EnabledActiveParticles[0]->particle_instance->clone();
        ap->PopulateFromGridParticle(g, fdata, qi);
        ap->SetID(pid);
        new_aps.insert(*ap);
        ++local_ap_stars;
      }
      g->DeleteParticles();
      g->SetNumberOfParticles(0);
      g->AddActiveParticles(new_aps, 0, n_ap);
      g->CorrectActiveParticleCounts();
      g->SetActiveParticleTypeCounts(ap_type_id, n_ap);
      g->ReallocateActiveParticleAcceleration();
    }

    // Deposit standard Enzo particles (MUST_REFINE, STAR, INDIVIDUAL_STAR, POPIII).
    const auto &assigned_std = std_per_grid[gi];
    if (!assigned_std.empty()) {
      const int n_loc = static_cast<int>(assigned_std.size());
      g->AllocateNewParticles(n_loc);
      g->SetNumberOfParticles(n_loc);
      for (int pi = 0; pi < n_loc; ++pi) {
        const std::size_t si = assigned_std[static_cast<std::size_t>(pi)];
        const StarRecord &sp = stars[si];
        const PINT pid = base_id + static_cast<PINT>(si);
        const int ptype = (sp.particle_type < 0) ? PARTICLE_TYPE_MUST_REFINE : sp.particle_type;
        const int abs_pt = enzo::abs(ptype);
        const Real pmass = static_cast<Real>(static_cast<double>(sp.mass) / cell_vol);
        const Real z_abs = sp.metallicity_solar * CoolData.SolarMetalFractionByMass;
        const Real m_msun =
            static_cast<Real>(static_cast<double>(sp.mass) * units.mass / enzo::phys::SolarMass);

        Real life_code = Real(0.0);
        if (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR) {
          const auto info = enzo::star::ParsecZamsTable::instance().interpolate(
              static_cast<double>(m_msun), static_cast<double>(z_abs), true);
          life_code = static_cast<Real>(info.lifetime_s / static_cast<double>(units.time));
        } else if (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
                   abs_pt == PARTICLE_TYPE_SINGLE_STAR) {
          life_code = static_cast<Real>(
              enzo::star::ComputePopIIILifetimeSeconds(static_cast<double>(m_msun)) /
              static_cast<double>(units.time));
        }
        const Real attr[4] = {static_cast<Real>(sim_time - sp.age), life_code, z_abs, m_msun};
        g->SetParticleAt(pi, pmass, pid, ptype, sp.pos, sp.vel, attr,
                         std::min(4, NumberOfParticleAttributes));

        // Register IndividualStar birth chemical abundance tags when MultiMetals == 2.
        if (need_chem_tbl && (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR ||
                              abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
                              abs_pt == PARTICLE_TYPE_SINGLE_STAR)) {
          const int ntags = chem_tbl.num_tags();
          const auto &tag_fields = chem_tbl.schema_fields();
          std::vector<Real> fracs(static_cast<std::size_t>(ntags), tiny_number);
          for (int t = 0; t < ntags; ++t) {
            const int iv = static_cast<int>(tag_fields[static_cast<std::size_t>(t)]);
            const int b1 = static_cast<int>(ElementDensityBase);
            const int e1 = static_cast<int>(ElementDensityMax);
            if (iv >= b1 && iv <= e1) {
              const int z_elem = (iv - b1) + 1;
              if (z_elem == 1) {
                fracs[static_cast<std::size_t>(t)] = CoolData.HydrogenFractionByMass;
              } else if (z_elem == 2) {
                fracs[static_cast<std::size_t>(t)] = Real(1.0) - CoolData.HydrogenFractionByMass;
              } else {
                fracs[static_cast<std::size_t>(t)] =
                    static_cast<Real>(enzo::chem::ScaledSolarMassFraction(
                        static_cast<double>(z_abs), z_elem, solar_table));
              }
            }
          }
          // Assemble birth chemical-entry header and upsert into rank table.
          enzo::particles::StarChemicalEntryHeaderPOD hdr{};
          hdr.id = pid;
          hdr.birth_time = static_cast<Real>(sim_time - sp.age);
          hdr.birth_mass_msun = m_msun;
          hdr.metallicity = z_abs;
          hdr.particle_type = static_cast<std::int32_t>(abs_pt);
          hdr.snia_channel = -1;
          hdr.pop3_flag = (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
                           abs_pt == PARTICLE_TYPE_SINGLE_STAR)
                              ? 1U
                              : 0U;
          chem_tbl.upsert_entry(hdr, fracs.empty() ? nullptr : fracs.data(), ntags);
        }
        ++local_std_particles;
        if (abs_pt != PARTICLE_TYPE_DARK_MATTER && abs_pt != PARTICLE_TYPE_TRACER) {
          ++local_std_stars;
        }
      }
    }
  }

  PINT counts[3] = {local_std_stars, local_ap_stars, local_std_particles};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, counts, 3, enzo::mpi_type<PINT>(), MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  NumberOfStarParticles = static_cast<int>(counts[0]);
  NumberOfActiveParticles = static_cast<int>(counts[1]);
  MetaData.NumberOfParticles = counts[2];
  const PINT next_id = base_id + static_cast<PINT>(stars.size());
  NextParticleID = next_id;
  NextActiveParticleID = next_id;
  return SUCCESS;
}

// Writes resolved MolecularCloud* parameters to Outfptr (amr.out) on ROOT_PROCESSOR.
// Serializes already code-normalized values under UnitSystem = 0 (code) and preserves
// sentinel MolecularCloudMu = -1 when not explicitly overridden so round-trip runs match.
void WriteMolecularCloudSummaryParams(FILE *Outfptr, const MolecularCloudConfig &cfg) {
  if (MyProcessorNumber != ROOT_PROCESSOR || Outfptr == nullptr) {
    return;
  }
  enzo::write_param(Outfptr, "MolecularCloudUnitSystem", static_cast<int>(UnitSystem::kCode));
  enzo::write_param_array(Outfptr, "MolecularCloudCenter", cfg.center, 3);
  enzo::write_param(Outfptr, "MolecularCloudRadius", cfg.radius);
  enzo::write_param(Outfptr, "MolecularCloudMass", cfg.mass);
  enzo::write_param(Outfptr, "MolecularCloudEdgeWidth", cfg.edge_width);
  enzo::write_param(Outfptr, "MolecularCloudCoreRadius", cfg.core_radius);
  enzo::write_param(Outfptr, "MolecularCloudDensityExponent", cfg.density_exponent);
  enzo::write_param(Outfptr, "MolecularCloudPhiMode", cfg.phimode);
  enzo::write_param(Outfptr, "MolecularCloudDensityContrast", cfg.density_contrast);
  enzo::write_param(Outfptr, "MolecularCloudAmbientDensityExponent", cfg.ambient_density_exponent);
  if (UsePhysicalUnit != 0 || cfg.has_explicit_temp) {
    enzo::write_param(Outfptr, "MolecularCloudTemperature", cfg.cloud_temp);
  }
  enzo::write_param(Outfptr, "MolecularCloudAmbientTemperature", cfg.ambient_temp);
  enzo::write_param(Outfptr, "MolecularCloudMu", cfg.has_explicit_mu ? cfg.mu : Real(-1.0));
  enzo::write_param(Outfptr, "MolecularCloudSpin", cfg.spin);
  enzo::write_param(Outfptr, "MolecularCloudFKepler", cfg.f_kepler);
  enzo::write_param(Outfptr, "MolecularCloudOmegaExponent", cfg.omega_exponent);
  enzo::write_param(Outfptr, "MolecularCloudRotationAxis", cfg.rot_axis);
  enzo::write_param(Outfptr, "MolecularCloudAlphaTurb", cfg.alpha_turb);
  enzo::write_param(Outfptr, "MolecularCloudMachTurb", cfg.mach_turb);
  enzo::write_param(Outfptr, "MolecularCloudTurbSlope", cfg.turb_slope);
  enzo::write_param(Outfptr, "MolecularCloudTurbSolenoidal", cfg.turb_sol);
  enzo::write_param(Outfptr, "MolecularCloudTurbMinMode", cfg.minmode);
  enzo::write_param(Outfptr, "MolecularCloudTurbMaxMode", cfg.maxmode);
  enzo::write_param(Outfptr, "MolecularCloudTurbResolution", cfg.turb_res);
  enzo::write_param(Outfptr, "MolecularCloudTurbSeed", cfg.turb_seed);
  enzo::write_param(Outfptr, "MolecularCloudBTurb", cfg.bturb);
  if (cfg.has_b_fixed) {
    enzo::write_param_array(Outfptr, "MolecularCloudBFixed", cfg.b_fixed, 3);
  }
  enzo::write_param(Outfptr, "MolecularCloudBAxis", cfg.b_axis);
  enzo::write_param(Outfptr, "MolecularCloudH2Fraction", cfg.chem_f_H2);
  enzo::write_param(Outfptr, "MolecularCloudHIIFraction", cfg.chem_f_HII);
  enzo::write_param(Outfptr, "MolecularCloudAmbientHIIFraction", cfg.amb_chem_f_HII);
  enzo::write_param(Outfptr, "MolecularCloudUseMetals", cfg.use_metals);
  enzo::write_param(Outfptr, "MolecularCloudMetallicity", cfg.metallicity);
  if (cfg.star_mass > Real(0.0)) {
    enzo::write_param(Outfptr, "MolecularCloudStarMass", cfg.star_mass);
    enzo::write_param_array(Outfptr, "MolecularCloudStarPosition", cfg.star_pos, 3);
    enzo::write_param_array(Outfptr, "MolecularCloudStarVelocity", cfg.star_vel, 3);
    enzo::write_param(Outfptr, "MolecularCloudStarAge", cfg.star_age);
    enzo::write_param(Outfptr, "MolecularCloudStarType", cfg.star_type);
  }
  if (!cfg.star_file.empty()) {
    enzo::write_param(Outfptr, "MolecularCloudStarFile", cfg.star_file.c_str());
  }
  enzo::write_param(Outfptr, "MolecularCloudRefineAtStart", cfg.refine_at_start);
  enzo::write_param(Outfptr, "MolecularCloudMinRefinementLevel", cfg.min_refinement_level);
  enzo::write_param(Outfptr, "MolecularCloudAMRJeansCells", cfg.amr_jeans_cells);
  if (cfg.amr_thresh > Real(0.0)) {
    enzo::write_param(Outfptr, "MolecularCloudAMRThreshold", cfg.amr_thresh);
  }
  enzo::write_param(Outfptr, "MolecularCloudStopAtMaxLevel", cfg.stop_at_max_level);
}

}  // namespace

/*
 * Purpose:
 *   ProblemType = 261 (`MolecularCloudInitialize`) two-pass driver that builds
 *   initial conditions for a collapsing, rotating, turbulent, and optionally
 *   magnetized molecular cloud with primordial chemistry, metals, and embedded
 *   star/sink/active particles across MPI-partitioned AMR hierarchies.
 *
 * Governing Physics, Discretization & Units:
 *   - Enzo's Poisson solver integrates grad^2(phi) = GravitationalConstant * rho,
 *     so G_code = GravitationalConstant / (4*pi) is used for |E_grav|, v_Kep, and
 *     t_ff. Dimensional inputs support code (default), astro (pc, Msun, km/s, G),
 *     and starforge_classic (pc, Msun, m/s, G) conventions.
 *   - Velocity turbulence uses Enzo's built-in 3D FastFourierTransform solver
 *     (prefort2.F / select_fft.F90) on an N^3 box of side 4*R with Hermitian-
 *     symmetric k-space modes and Helmholtz projection w_sol*A_perp +
 *     (1-w_sol)*A_par (Federrath et al. 2010), cropped to the central [-R, R]^3
 *     sub-cube on ROOT_PROCESSOR, broadcast once via MPI_Bcast, and trilinearly
 *     interpolated onto level-0 and startup AMR subgrids.
 *   - Cloud-ambient interface uses a smooth tanh ramp (sharp step when EdgeWidth=0)
 *     in thermal pressure equilibrium with the tenuous halo. H2I stores mass
 *     density 2 * f_H2 * rho_H, and primordial mu matches ComputeTemperatureField.
 *
 * Algorithm Steps:
 *   Step 1: Parse, convert units, validate inputs, and resolve derived cloud state.
 *   Step 2: Configure native AMR flags (Methods 12, 6, 2) and build FieldSchema.
 *   Step 3 (Pass 0): Apply schema, allocate TopGrid for partitioning, register labels.
 *   Step 4 (Pass 1): Synthesize FFT cube on root and broadcast, load stars,
 *           MPI-reduce level-0 kinematics, and populate partitioned level-0 grids.
 *   Step 5 (Pass 1): Deposit stars, run RefineHierarchyAtStart with exact analytic
 *           subgrid evaluation (MHD_ProjectB=TRUE for CT), re-deposit on leaves,
 *           and guard StopAtMaxLevel against immediate t=0 termination.
 *
 * MPI / OpenMP / GPU & Conservation Invariants:
 *   Host-only startup routine. Pass 1 uses an unconditional 10-element MPI_SUM
 *   Allreduce across all MPI ranks so COM momentum removal and virial/Mach
 *   normalization match identically regardless of MPI decomposition.
 */
int MolecularCloudInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData, int SetBaryonFields) {
  // Step 1: Parse, convert units, validate inputs, and derive cloud thermodynamics.
  MolecularCloudConfig cfg;
  CloudUnits units;
  bool mu_was_set_in_deck = false;
  bool must_refine_box_in_deck = false;
  ParseAndValidateMolecularCloudParams(fptr, MetaData, cfg, units, mu_was_set_in_deck,
                                       must_refine_box_in_deck);

  const bool want_metals =
      (cfg.use_metals != 0) || (MultiMetals > 0) || (TestProblemData.UseMetallicityField != 0);
  ResolveDerivedCloudState(cfg, units, mu_was_set_in_deck, want_metals);

  TestProblemData.MultiSpecies = MultiSpecies;
  TestProblemData.UseMetallicityField = want_metals ? 1 : 0;

  // Step 2: Configure native CellFlaggingMethod entries and build FieldSchema.
  ConfigureMolecularCloudAMRFlags(MetaData, cfg, must_refine_box_in_deck);
  const enzo::init::FieldSchema schema = BuildMolecularCloudFieldSchema(MetaData, cfg, want_metals);

  // Step 3 (Pass 0): Size particle attributes, register schema, and allocate root grid.
  if (SetBaryonFields == 0) {
    if (!cfg.star_file.empty() || cfg.star_mass > Real(0.0)) {
      std::vector<StarRecord> pass0_stars;
      ReadAndBroadcastStarCatalog(cfg, units, pass0_stars);
      EnsureMolecularCloudParticleAttributes(pass0_stars);
    }
    TopGrid.GridData->ApplyFieldSchema(schema);
    if (ParallelRootGridIO == FALSE &&
        TopGrid.GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      TopGrid.GridData->AllocateGrids();
    }
    enzo::init::RegisterGlobalFieldSchema(schema);
    WriteMolecularCloudSummaryParams(Outfptr, cfg);
    return SUCCESS;
  }

  // Step 4 (Pass 1): Synthesize 3D FFT turbulence cube on root, broadcast once,
  // load stars, and calibrate level-0 kinematics globally across MPI ranks.
  TurbulenceCube turb_cube;
  const bool want_turb =
      (cfg.mach_turb >= Real(0.0)) ? (cfg.mach_turb > Real(0.0)) : (cfg.alpha_turb > Real(0.0));
  if (want_turb) {
    int fft_ok = 1;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      if (enzo::mc::SynthesizeFFTTurbulenceCube(
              cfg.turb_res, cfg.turb_seed, cfg.minmode, cfg.maxmode,
              static_cast<double>(cfg.radius), static_cast<double>(cfg.edge_width),
              static_cast<double>(cfg.turb_slope), static_cast<double>(cfg.turb_sol), turb_cube,
              /*crop_central=*/true) == FAIL) {
        fft_ok = 0;
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&fft_ok, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
#endif
    if (!fft_ok) {
      ENZO_FAIL("MolecularCloudInitialize: Error in SynthesizeFFTTurbulenceCube.\n");
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&turb_cube.n_grid, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
      double meta[2] = {turb_cube.x_min, turb_cube.inv_dx};
      MPI_Bcast(meta, 2, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      turb_cube.x_min = meta[0];
      turb_cube.inv_dx = meta[1];
      const std::size_t n_tot = static_cast<std::size_t>(turb_cube.n_grid) *
                                static_cast<std::size_t>(turb_cube.n_grid) *
                                static_cast<std::size_t>(turb_cube.n_grid);
      for (int c = 0; c < 3; ++c) {
        if (MyProcessorNumber != ROOT_PROCESSOR) {
          turb_cube.vel[c].resize(n_tot);
        }
        if (n_tot > 0) {
          MPI_Bcast(turb_cube.vel[c].data(), static_cast<int>(n_tot), enzo::mpi_type<Real>(),
                    ROOT_PROCESSOR, MPI_COMM_WORLD);
        }
      }
    }
#endif
  }

  std::vector<StarRecord> stars;
  ReadAndBroadcastStarCatalog(cfg, units, stars);

  const CloudKinematics kin = CalibrateCloudKinematicsOnLevel0(TopGrid, cfg, turb_cube);

  for (HierarchyEntry *cur = &TopGrid; cur != nullptr; cur = cur->NextGridThisLevel) {
    const bool need_alloc = (cur->GridData->ReturnNumberOfBaryonFields() == 0 ||
                             cur->GridData->AccessBaryonField(0) == nullptr);
    if (PopulateMolecularCloudGrid(cur->GridData, schema, cfg, turb_cube, kin, want_metals,
                                   need_alloc) == FAIL) {
      ENZO_FAIL("MolecularCloudInitialize: Error populating level-0 grid.\n");
    }
  }

  // Step 5 (Pass 1): Deposit stars, refine initial AMR hierarchy, and re-deposit on leaves.
  const PINT base_particle_id =
      std::max<PINT>({PINT(0), (NextParticleID == INT_UNDEFINED) ? PINT(0) : NextParticleID,
                      (NextActiveParticleID == INT_UNDEFINED) ? PINT(0) : NextActiveParticleID});
  if (DepositMolecularCloudStars(TopGrid, MetaData, stars, units, MetaData.Time,
                                 base_particle_id) == FAIL) {
    ENZO_FAIL("MolecularCloudInitialize: Error depositing initial stars.\n");
  }

  if (cfg.refine_at_start != 0 && MaximumRefinementLevel > 0) {
    enzo::init::SetDefaultMinMassForRefinement(MetaData);
    const int mhd_proj_e_saved = MHD_ProjectE;
    const int mhd_proj_b_saved = MHD_ProjectB;
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      MHD_ProjectE = FALSE;
      MHD_ProjectB = TRUE;
    }

    auto init_subgrid = [&](grid *sg, [[maybe_unused]] int child_level) -> int {
      return PopulateMolecularCloudGrid(sg, schema, cfg, turb_cube, kin, want_metals,
                                        /*allocate_fields=*/true);
    };
    const int ref_status = enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, init_subgrid);
    MHD_ProjectE = mhd_proj_e_saved;
    MHD_ProjectB = mhd_proj_b_saved;
    if (ref_status == FAIL) {
      ENZO_FAIL("MolecularCloudInitialize: Error in RefineHierarchyAtStart.\n");
    }

    // Re-deposit initial stars/sinks onto finest leaf grids so ParticleMass matches dx^3.
    if (!stars.empty()) {
      enzo::particles::RankParticleStore::instance().shutdown();
      enzo::particles::RankActiveParticleTable::instance().clear();
      enzo::particles::RankStarChemicalTable::instance().clear();
      std::vector<grid *> all_g;
      CollectHierarchyGrids(&TopGrid, 0, all_g);
      for (grid *g : all_g) {
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          if (g->ReturnNumberOfParticles() > 0) {
            g->DeleteParticles();
            g->SetNumberOfParticles(0);
          }
          if (g->ReturnNumberOfActiveParticles() > 0) {
            g->DeleteActiveParticles();
          }
        }
      }
      if (DepositMolecularCloudStars(TopGrid, MetaData, stars, units, MetaData.Time,
                                     base_particle_id) == FAIL) {
        ENZO_FAIL("MolecularCloudInitialize: Error re-depositing stars on leaf grids.\n");
      }
    }
  }

  // Guard against StopAtMaxLevel terminating immediately at t = 0.
  if (cfg.stop_at_max_level != 0) {
    std::vector<grid *> all_g;
    int max_lvl = CollectHierarchyGrids(&TopGrid, 0, all_g);
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &max_lvl, 1, enzo::mpi_type<int>(), MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    if (max_lvl >= MaximumRefinementLevel) {
      ENZO_VFAIL(
          "MolecularCloudInitialize: initial AMR already reached MaximumRefinementLevel ({}) "
          "at t = 0 while MolecularCloudStopAtMaxLevel = 1.\n",
          MaximumRefinementLevel);
    }
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const double t_ff =
        std::sqrt(3.0 * enzo::phys::pi / (32.0 * cfg.G_code * static_cast<double>(cfg.rho_avg)));
    const double b_mag = std::sqrt(static_cast<double>(
        cfg.b_vec[0] * cfg.b_vec[0] + cfg.b_vec[1] * cfg.b_vec[1] + cfg.b_vec[2] * cfg.b_vec[2]));
    const double beta_rot =
        (cfg.Egrav > 0.0) ? (kin.rot_scale * kin.rot_scale * kin.e_rot_raw / cfg.Egrav) : 0.0;
    enzo::print(
        "# MolecularCloud: R={:.6g} M={:.6g} rho_avg={:.8g} rho_amb={:.6g} amb_alpha={:.4g} "
        "cs={:.6g} vrms={:.6g}\n"
        "#                 t_ff={:.8g} (Myr={:.6g}) mu_cloud={:.5f} alpha_turb={:.4f} "
        "beta_rot={:.4f} Bmag={:.6g}\n",
        static_cast<double>(cfg.radius), static_cast<double>(cfg.mass),
        static_cast<double>(cfg.rho_avg), static_cast<double>(cfg.rho_ambient),
        static_cast<double>(cfg.ambient_density_exponent), static_cast<double>(cfg.cs_cloud),
        static_cast<double>(cfg.vrms), t_ff,
        t_ff * static_cast<double>(units.time) / enzo::phys::Myr_s,
        static_cast<double>(cfg.mu_cloud), static_cast<double>(cfg.alpha_turb), beta_rot, b_mag);
  }
  return SUCCESS;
}
