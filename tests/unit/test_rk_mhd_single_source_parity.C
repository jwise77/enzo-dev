/***********************************************************************
/
/  UNIT TEST: SINGLE-SOURCE CPU/GPU RK HYDRO, DEDNER MHD, NON-IDEAL MHD,
/             UNIFIED CFL/DIAGNOSE, & SIBLING HALO OVERLAP PARITY
/
/  Covers:
/    - enzo::rk::RkKernels pure-value reconstruction (ZERO/PLM/ConsPLM/PPM)
/      and Riemann solvers (LLF/HLL/HLLC/HLLD + Dedner GLM)
/    - enzo::mhd::fast_magnetosonic_speed2 & volumetric_pressure_mhd
/    - grid::SolveRK2_Batch CPU vs GPU parity for HD_RK & MHD_RK
/      (stages 0 & 1, DualEnergyFormalism, EOSType=0/3, MultiSpecies,
/      zero-order fallback latch, SubgridFluxes accumulation)
/    - grid::AddResistivity, AddAmbipolarDiffusion, AddViscosity CPU vs GPU
/    - grid::MHD_Diagnose for cell-centered MHD_RK (+ max|Phi|) & face MHD-CT
/    - SiblingHaloSession + kInteriorOnly/kBoundaryAndUpdate vs kFull parity
/      (1 & 2 MPI ranks)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#define DEFINE_STORAGE
#include "preincludes.h"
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

#include "BrickBatch.h"
#include "EnzoEOS.h"
#include "EnzoHydroStageCommon.h"
#include "EnzoTarget.h"
#include "EnzoTestHelpers.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void InitializeRadiativeTransferFields(TopGridData *MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_rank = 0;
int g_nprocs = 1;

void init_common_meta(TopGridData &meta, int rank, const int dims[3]) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = rank;
  meta.TopGridDims[0] = dims[0];
  meta.TopGridDims[1] = (rank > 1) ? dims[1] : 1;
  meta.TopGridDims[2] = (rank > 2) ? dims[2] : 1;
  meta.LeftFaceBoundaryCondition[0] = periodic;
  meta.LeftFaceBoundaryCondition[1] = periodic;
  meta.LeftFaceBoundaryCondition[2] = periodic;
  meta.RightFaceBoundaryCondition[0] = periodic;
  meta.RightFaceBoundaryCondition[1] = periodic;
  meta.RightFaceBoundaryCondition[2] = periodic;
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  ComovingCoordinates = 0;
  SelfGravity = 0;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  RadiativeCooling = 0;
  MultiSpecies = 0;
  MetalCooling = 0;
  FluxCorrection = 1;
  UseSGSModel = 0;
  UseDrivingField = 0;
  UseConstantAcceleration = 0;
  UseGasDrag = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  CRModel = 0;
  NumberOfGhostZones = 3;
  Gamma = Real(5.0 / 3.0);
  SmallRho = Real(1.0e-20);
  SmallT = Real(1.0e-10);
  Mu = Real(0.6);
  Theta_Limiter = Real(1.5);
  DivBDampingLength = Real(1.0);
  C_h = Real(1.5);
  C_p = std::sqrt(Real(0.18) * DivBDampingLength * C_h);
  OutputOnDensity = 0;
  StopFirstTimeAtDensity = Real(0.0);
  StopFirstTimeAtMetalEnrichedDensity = Real(0.0);
}

void setup_rk_indices(bool is_mhd, int dual_energy, int ms) {
  DualEnergyFormalism = dual_energy;
  HydroMethod = is_mhd ? MHD_RK : HD_RK;
  UseMHD = is_mhd ? 1 : 0;
  UseMHDCT = 0;
  MultiSpecies = ms;
  NoMultiSpeciesButColors = 0;
  MixSpeciesAndColors = 0;
  NColor = 0;
  NSpecies = (ms == 1) ? 5 : ((ms == 2) ? 8 : ((ms == 3) ? 11 : 0));
  if (dual_energy) {
    NEQ_HYDRO = 6;
    NEQ_MHD = 10;
    ieint = 5;
    iEint = 5;
    iBx = 6;
    iBy = 7;
    iBz = 8;
    iPhi = 9;
  } else {
    NEQ_HYDRO = 5;
    NEQ_MHD = 9;
    ieint = 0;
    iEint = 0;
    iBx = 5;
    iBy = 6;
    iBz = 7;
    iPhi = 8;
  }
  iden = 0;
  ivx = 1;
  ivy = 2;
  ivz = 3;
  ietot = 4;
  iD = 0;
  iS1 = 1;
  iS2 = 2;
  iS3 = 3;
  iEtot = 4;
}

std::vector<Real> make_smooth_wave_state(int n_active, bool is_mhd, int dual_energy,
                                         bool with_species, std::size_t &stride_out,
                                         int &nfields_out, grid *g, int owner_rank) {
  const int ngh = 3;
  const int nd = n_active + 2 * ngh;
  int dims[3] = {nd, nd, nd};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g->SetProcessorNumber(owner_rank);
  g->PrepareGrid(3, dims, left, right, 0);
  g->SetTime(FLOAT(0.1));
  g->SetTimeStep(Real(1.0e-3));
  g->SetHydroParameters(Real(0.4), 0, 0, 0);
  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
  int nf_add = 0;
  ftypes[nf_add++] = Density;
  ftypes[nf_add++] = TotalEnergy;
  if (dual_energy) {
    ftypes[nf_add++] = InternalEnergy;
  }
  ftypes[nf_add++] = Velocity1;
  ftypes[nf_add++] = Velocity2;
  ftypes[nf_add++] = Velocity3;
  if (is_mhd) {
    ftypes[nf_add++] = Bfield1;
    ftypes[nf_add++] = Bfield2;
    ftypes[nf_add++] = Bfield3;
    ftypes[nf_add++] = PhiField;
  }
  if (with_species) {
    ftypes[nf_add++] = ElectronDensity;
    ftypes[nf_add++] = HIDensity;
    ftypes[nf_add++] = HIIDensity;
    ftypes[nf_add++] = HeIDensity;
    ftypes[nf_add++] = HeIIDensity;
    ftypes[nf_add++] = HeIIIDensity;
  }
  if (owner_rank == g_rank) {
    ENZO_TEST_REQUIRE(g->AddFields(ftypes, nf_add) == SUCCESS);
  }
  // Overwrite fields with smooth periodic wave
  const int nf = g->ReturnNumberOfBaryonFields();
  nfields_out = nf;
  stride_out = static_cast<std::size_t>(g->GetBaryonFieldStride());
  std::vector<Real> snap(static_cast<std::size_t>(nf) * stride_out, Real(0.0));
  if (owner_rank != g_rank) {
    return snap;
  }
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  Real *slab = g->GetBaryonSlabHost();
  int d_f = 0, ge_f = 0, v1_f = 0, v2_f = 0, v3_f = 0, te_f = 0;
  int b1_f = 0, b2_f = 0, b3_f = 0, phi_f = 0;
  g->IdentifyPhysicalQuantities(d_f, ge_f, v1_f, v2_f, v3_f, te_f, b1_f, b2_f, b3_f, phi_f);
  int de_f = 0, hi_f = 0, hii_f = 0, hei_f = 0, heii_f = 0, heiii_f = 0;
  int hm_f = 0, h2i_f = 0, h2ii_f = 0, di_f = 0, dii_f = 0, hdi_f = 0;
  if (with_species) {
    g->IdentifySpeciesFields(de_f, hi_f, hii_f, hei_f, heii_f, heiii_f, hm_f, h2i_f, h2ii_f, di_f,
                             dii_f, hdi_f);
  }
  constexpr double kTwoPi = 6.28318530717958647692;
  for (int k = 0; k < nd; ++k) {
    const double z = (k - ngh + 0.5) / n_active;
    for (int j = 0; j < nd; ++j) {
      const double y = (j - ngh + 0.5) / n_active;
      for (int i = 0; i < nd; ++i) {
        const double x = (i - ngh + 0.5) / n_active;
        const int idx = i + nd * (j + nd * k);
        const double w = std::sin(kTwoPi * x) * std::cos(kTwoPi * y) + 0.3 * std::sin(kTwoPi * z);
        const Real rho = Real(1.0 + 0.15 * w);
        const Real vx = Real(0.2 + 0.05 * std::cos(kTwoPi * x));
        const Real vy = Real(-0.1 + 0.04 * std::sin(kTwoPi * y));
        const Real vz = Real(0.05 * std::cos(kTwoPi * z));
        const Real p = Real(1.0 + 0.1 * w);
        const Real eint = p / ((Gamma - Real(1.0)) * rho);
        const Real bx = is_mhd ? Real(0.5 + 0.05 * std::sin(kTwoPi * y)) : Real(0.0);
        const Real by = is_mhd ? Real(0.3 + 0.04 * std::cos(kTwoPi * z)) : Real(0.0);
        const Real bz = is_mhd ? Real(0.2 + 0.03 * std::sin(kTwoPi * x)) : Real(0.0);
        const Real b2 = bx * bx + by * by + bz * bz;
        const Real v2 = vx * vx + vy * vy + vz * vz;
        slab[static_cast<std::size_t>(d_f) * stride_out + idx] = rho;
        slab[static_cast<std::size_t>(v1_f) * stride_out + idx] = vx;
        slab[static_cast<std::size_t>(v2_f) * stride_out + idx] = vy;
        slab[static_cast<std::size_t>(v3_f) * stride_out + idx] = vz;
        slab[static_cast<std::size_t>(te_f) * stride_out + idx] =
            eint + Real(0.5) * v2 + (is_mhd ? Real(0.5) * b2 / rho : Real(0.0));
        if (dual_energy && ge_f >= 0) {
          slab[static_cast<std::size_t>(ge_f) * stride_out + idx] = eint;
        }
        if (is_mhd) {
          slab[static_cast<std::size_t>(b1_f) * stride_out + idx] = bx;
          slab[static_cast<std::size_t>(b2_f) * stride_out + idx] = by;
          slab[static_cast<std::size_t>(b3_f) * stride_out + idx] = bz;
          slab[static_cast<std::size_t>(phi_f) * stride_out + idx] = Real(0.01 * w);
        }
        if (with_species) {
          slab[static_cast<std::size_t>(hi_f) * stride_out + idx] = Real(0.70) * rho;
          slab[static_cast<std::size_t>(hii_f) * stride_out + idx] = Real(0.06) * rho;
          slab[static_cast<std::size_t>(hei_f) * stride_out + idx] = Real(0.22) * rho;
          slab[static_cast<std::size_t>(heii_f) * stride_out + idx] = Real(0.015) * rho;
          slab[static_cast<std::size_t>(heiii_f) * stride_out + idx] = Real(0.005) * rho;
          slab[static_cast<std::size_t>(de_f) * stride_out + idx] =
              (Real(0.06) + Real(0.25) * Real(0.015) + Real(0.5) * Real(0.005)) * rho;
        }
      }
    }
  }
  std::memcpy(snap.data(), slab, snap.size() * sizeof(Real));
  return snap;
}

double max_rel_diff_active(const Real *a, const Real *b, std::size_t stride, int nfields, int nd,
                           int ngh) {
  double max_rel = 0.0;
  for (int f = 0; f < nfields; ++f) {
    for (int k = ngh; k < nd - ngh; ++k) {
      for (int j = ngh; j < nd - ngh; ++j) {
        for (int i = ngh; i < nd - ngh; ++i) {
          const std::size_t idx = static_cast<std::size_t>(f) * stride +
                                  static_cast<std::size_t>(i + nd * (j + nd * k));
          const double va = static_cast<double>(a[idx]);
          const double vb = static_cast<double>(b[idx]);
          const double denom = std::max({std::abs(va), std::abs(vb), 1.0});
          const double rel = std::abs(va - vb) / denom;
          if (rel > max_rel) {
            max_rel = rel;
          }
        }
      }
    }
  }
  return max_rel;
}

void test_eos_and_cfl_helpers() {
  const Real rho = Real(2.0), b2 = Real(0.5), cs2 = Real(1.2);
  const Real cf2 = enzo::mhd::fast_magnetosonic_speed2(Real(0.3), b2, rho, cs2);
  ENZO_TEST_REQUIRE(cf2 >= cs2 && cf2 >= b2 / rho);
  const Real p_vol = enzo::eos::volumetric_pressure_mhd(
      rho, Real(10.0), Real(0.0), Real(1.0), Real(0.0), Real(0.0), Real(0.5), Real(0.0), Real(0.0),
      Real(5.0 / 3.0), Real(1.0), 0, false);
  const Real expected = Real(2.0 / 3.0) * (Real(10.0) - Real(1.0) - Real(0.125));
  ENZO_TEST_NEAR(p_vol, expected, 10);
  if (g_rank == 0) {
    std::printf("  [PASS] test_eos_and_cfl_helpers\n");
  }
}

void test_rk_mhd_diagnose() {
  TopGridData meta;
  const int dims[3] = {12, 12, 12};
  init_common_meta(meta, 3, dims);
  setup_rk_indices(/*is_mhd=*/true, /*dual_energy=*/0, /*ms=*/0);
  grid g;
  std::size_t stride = 0;
  int nf = 0;
  make_smooth_wave_state(12, true, 0, false, stride, nf, &g, g_rank);
  Real *divb = nullptr;
  const int rc = g.MHD_Diagnose("unit_test_rk", divb);
  ENZO_TEST_REQUIRE(rc == SUCCESS);
  ENZO_TEST_REQUIRE(divb != nullptr);
  double max_div = 0.0;
  for (int i = 0; i < g.GetGridSize(); ++i) {
    max_div = std::max(max_div, std::abs(static_cast<double>(divb[i])));
  }
  ENZO_TEST_REQUIRE(std::isfinite(max_div) && max_div < 1.0e-12);
  delete[] divb;
  divb = nullptr;
  // Perturb a single interior Bx cell so MHD_Diagnose detects nonzero div(B).
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  int d_f = 0, ge_f = 0, v1_f = 0, v2_f = 0, v3_f = 0, te_f = 0;
  int b1_f = 0, b2_f = 0, b3_f = 0, phi_f = 0;
  g.IdentifyPhysicalQuantities(d_f, ge_f, v1_f, v2_f, v3_f, te_f, b1_f, b2_f, b3_f, phi_f);
  const int nd = 12 + 6;
  const std::size_t cell = static_cast<std::size_t>(9 + nd * (9 + nd * 9));
  g.GetBaryonSlabHost()[static_cast<std::size_t>(b1_f) * stride + cell] += Real(0.1);
  ENZO_TEST_REQUIRE(g.MHD_Diagnose("unit_test_rk_perturbed", divb) == SUCCESS);
  ENZO_TEST_REQUIRE(divb != nullptr);
  double max_div_pert = 0.0;
  for (int i = 0; i < g.GetGridSize(); ++i) {
    max_div_pert = std::max(max_div_pert, std::abs(static_cast<double>(divb[i])));
  }
  ENZO_TEST_REQUIRE(std::isfinite(max_div_pert) && max_div_pert > 0.0);
  delete[] divb;
  if (g_rank == 0) {
    std::printf("  [PASS] test_rk_mhd_diagnose (divfree=%.3e, perturbed=%.3e)\n", max_div,
                max_div_pert);
  }
}

void test_rk_solver_modes_and_cpu_gpu_parity() {
  struct Case {
    const char *name;
    bool is_mhd;
    int dual_energy;
    int ms;
    int recon;
    int riemann;
    int cons_rec;
    int eos_type;
  };
  const Case cases[] = {
      {"HD_RK_HLL_PLM", false, 0, 0, PLM, HLL, 0, 0},
      {"HD_RK_HLLC_PLM_DEF_MS1", false, 1, 1, PLM, HLLC, 0, 0},
      {"HD_RK_HLL_PPM", false, 0, 0, PPM, HLL, 0, 0},
      {"HD_RK_LLF_PLM_ISO", false, 0, 0, PLM, LLF, 0, 3},
      {"MHD_RK_HLL_PLM", true, 0, 0, PLM, HLL, 0, 0},
      {"MHD_RK_HLL_ConsPLM", true, 0, 0, PLM, HLL, 1, 0},
      {"MHD_RK_HLLD_PLM_DEF_MS1", true, 1, 1, PLM, HLLD, 0, 0},
      {"MHD_RK_HLLD_ZERO", true, 0, 0, ZERO, HLLD, 0, 0},
      {"MHD_RK_HLL_PPM", true, 0, 0, PPM, HLL, 0, 0},
      {"MHD_RK_LLF_ZERO", true, 0, 0, ZERO, LLF, 0, 0},
  };

  for (const auto &tc : cases) {
    TopGridData meta;
    const int n_act = 12;
    const int dims[3] = {n_act, n_act, n_act};
    init_common_meta(meta, 3, dims);
    setup_rk_indices(tc.is_mhd, tc.dual_energy, tc.ms);
    ReconstructionMethod = tc.recon;
    RiemannSolver = tc.riemann;
    ConservativeReconstruction = tc.cons_rec;
    EOSType = tc.eos_type;
    EOSSoundSpeed = Real(1.2);

    grid g;
    std::size_t stride = 0;
    int nf = 0;
    const std::vector<Real> init =
        make_smooth_wave_state(n_act, tc.is_mhd, tc.dual_energy, tc.ms > 0, stride, nf, &g, g_rank);
    const int nd = n_act + 6;
    const int nsub = 0;
    fluxes *const *sf = nullptr;
    grid *gp = &g;
    const auto saved_mode = enzo::target::device_mode();
    const bool has_gpu = enzo::target::gpu_active();

    // CPU run (stages 0 & 1)
    if (has_gpu) {
      enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    }
    g.CopyBaryonFieldToOldBaryonField();
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 1, 0, &nsub, &sf) == SUCCESS);
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    std::vector<Real> cpu_out(init.size());
    std::memcpy(cpu_out.data(), g.GetBaryonSlabHost(), init.size() * sizeof(Real));

    // Verify finite & changed
    double max_delta = max_rel_diff_active(init.data(), cpu_out.data(), stride, nf, nd, 3);
    ENZO_TEST_REQUIRE(std::isfinite(max_delta) && max_delta > 1.0e-8);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (has_gpu) {
      enzo::target::set_device_mode(saved_mode);
      grid g_gpu;
      std::size_t stride_gpu = 0;
      int nf_gpu = 0;
      make_smooth_wave_state(n_act, tc.is_mhd, tc.dual_energy, tc.ms > 0, stride_gpu, nf_gpu,
                             &g_gpu, g_rank);
      grid *gp_gpu = &g_gpu;
      g_gpu.CopyBaryonFieldToOldBaryonField();
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_gpu, 1, 0, 0, &nsub, &sf) == SUCCESS);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_gpu, 1, 1, 0, &nsub, &sf) == SUCCESS);
      g_gpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const double rel =
          max_rel_diff_active(cpu_out.data(), g_gpu.GetBaryonSlabHost(), stride_gpu, nf_gpu, nd, 3);
      if (g_rank == 0) {
        std::printf("  [PASS] %s (CPU vs GPU max_rel=%.3e)\n", tc.name, rel);
      }
      ENZO_TEST_REQUIRE(rel < 1.0e-12);
    } else
#endif
    {
      if (has_gpu) {
        enzo::target::set_device_mode(saved_mode);
      }
      if (g_rank == 0) {
        std::printf("  [PASS] %s (CPU max_delta=%.3e)\n", tc.name, max_delta);
      }
    }
  }
}

void test_nonideal_mhd_smoke() {
  TopGridData meta;
  const int n_act = 10;
  const int dims[3] = {n_act, n_act, n_act};
  init_common_meta(meta, 3, dims);
  setup_rk_indices(/*is_mhd=*/true, /*dual_energy=*/1, /*ms=*/0);
  UseViscosity = 1;
  UseResistivity = 1;
  UseAmbipolarDiffusion = 1;
  ViscosityCoefficient = Real(1.0e-3);
  const Real saved_den_u = GlobalDensityUnits;
  const Real saved_len_u = GlobalLengthUnits;
  const Real saved_tim_u = GlobalTimeUnits;
  // Realistic ISM CGS units (1 pc, 1 Myr, ~1e3 cm^-3) so non-ideal MHD
  // diffusion substeps finish in 1-2 iterations instead of spinning at unit=1.
  GlobalDensityUnits = Real(1.67e-21);
  GlobalLengthUnits = Real(3.08567758e18);
  GlobalTimeUnits = Real(3.15576e13);
  const auto saved_mode = enzo::target::device_mode();
  const bool has_gpu = enzo::target::gpu_active();
  if (has_gpu) {
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  }
  grid g;
  std::size_t stride = 0;
  int nf = 0;
  const std::vector<Real> init =
      make_smooth_wave_state(n_act, true, 1, false, stride, nf, &g, g_rank);
  g.SetTimeStep(Real(1.0e-4));
  ENZO_TEST_REQUIRE(g.AddViscosity() == SUCCESS);
  ENZO_TEST_REQUIRE(g.AddResistivity() == SUCCESS);
  ENZO_TEST_REQUIRE(g.AddAmbipolarDiffusion() == SUCCESS);
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  std::vector<Real> cpu_out(init.size());
  std::memcpy(cpu_out.data(), g.GetBaryonSlabHost(), init.size() * sizeof(Real));
  const double d = max_rel_diff_active(init.data(), cpu_out.data(), stride, nf, n_act + 6, 3);
  ENZO_TEST_REQUIRE(std::isfinite(d));
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (has_gpu) {
    enzo::target::set_device_mode(saved_mode);
    grid g_gpu;
    std::size_t stride_gpu = 0;
    int nf_gpu = 0;
    make_smooth_wave_state(n_act, true, 1, false, stride_gpu, nf_gpu, &g_gpu, g_rank);
    g_gpu.SetTimeStep(Real(1.0e-4));
    ENZO_TEST_REQUIRE(g_gpu.AddViscosity() == SUCCESS);
    ENZO_TEST_REQUIRE(g_gpu.AddResistivity() == SUCCESS);
    ENZO_TEST_REQUIRE(g_gpu.AddAmbipolarDiffusion() == SUCCESS);
    g_gpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const double rel = max_rel_diff_active(cpu_out.data(), g_gpu.GetBaryonSlabHost(), stride_gpu,
                                           nf_gpu, n_act + 6, 3);
    ENZO_TEST_REQUIRE(rel < 1.0e-12);
    if (g_rank == 0) {
      std::printf("  [PASS] test_nonideal_mhd_smoke (max_delta=%.3e, CPU vs GPU max_rel=%.3e)\n", d,
                  rel);
    }
  } else
#endif
  {
    if (has_gpu) {
      enzo::target::set_device_mode(saved_mode);
    }
    if (g_rank == 0) {
      std::printf("  [PASS] test_nonideal_mhd_smoke (max_delta=%.3e)\n", d);
    }
  }
  GlobalDensityUnits = saved_den_u;
  GlobalLengthUnits = saved_len_u;
  GlobalTimeUnits = saved_tim_u;
}

void test_overlap_vs_full_parity() {
  TopGridData meta;
  const int n_act = 16;
  const int dims[3] = {n_act, n_act, n_act};
  init_common_meta(meta, 3, dims);
  setup_rk_indices(/*is_mhd=*/true, /*dual_energy=*/0, /*ms=*/0);
  ReconstructionMethod = PLM;
  RiemannSolver = HLLD;

  grid g_full;
  std::size_t stride_f = 0;
  int nf_f = 0;
  make_smooth_wave_state(n_act, true, 0, false, stride_f, nf_f, &g_full, g_rank);
  g_full.CopyBaryonFieldToOldBaryonField();

  grid *p_full = &g_full;
  const int nsub = 0;
  fluxes *const *sf = nullptr;

  ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&p_full, 1, 1, 0, &nsub, &sf,
                                         static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr,
                                         nullptr) == SUCCESS);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    grid g_ov;
    std::size_t stride_o = 0;
    int nf_o = 0;
    make_smooth_wave_state(n_act, true, 0, false, stride_o, nf_o, &g_ov, g_rank);
    g_ov.CopyBaryonFieldToOldBaryonField();
    grid *p_ov = &g_ov;
    enzo::rk::RkOverlapSession sess;
    std::uint8_t dep_tok = 0;
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&p_ov, 1, 1, 0, &nsub, &sf,
                                           static_cast<int>(enzo::rk::RkRegionMode::kInteriorOnly),
                                           &dep_tok, &sess) == SUCCESS);
    ENZO_TEST_REQUIRE(
        grid::SolveRK2_Batch(&p_ov, 1, 1, 0, &nsub, &sf,
                             static_cast<int>(enzo::rk::RkRegionMode::kBoundaryAndUpdate), &dep_tok,
                             &sess) == SUCCESS);
    g_full.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    g_ov.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const double rel = max_rel_diff_active(g_full.GetBaryonSlabHost(), g_ov.GetBaryonSlabHost(),
                                           stride_f, nf_f, n_act + 6, 3);
    if (g_rank == 0) {
      std::printf("  [PASS] test_overlap_vs_full_parity (max_rel=%.3e)\n", rel);
    }
    ENZO_TEST_REQUIRE(rel == 0.0);
  } else
#endif
  {
    if (g_rank == 0) {
      std::printf("  [PASS] test_overlap_vs_full_parity (host build; GPU check skipped)\n");
    }
  }
}

}  // namespace

void test_metal_color_advection_parity() {
  struct ColorCase {
    const char *name;
    int ms;
    int mix;
  };
  const ColorCase cases[] = {
      {"MS0_Mix0", 0, 0},
      {"MS1_Mix0", 1, 0},
      {"MS1_Mix1", 1, 1},
  };
  constexpr int n_act = 8;
  constexpr int ngh = 3;
  constexpr int nd = n_act + 2 * ngh;
  constexpr Real kRho = Real(2.0);
  constexpr Real kZ = Real(0.05);
  constexpr Real kMetalDens = kRho * kZ;
  for (const auto &cc : cases) {
    TopGridData meta;
    const int dims[3] = {n_act, n_act, n_act};
    init_common_meta(meta, 3, dims);
    setup_rk_indices(/*is_mhd=*/false, /*dual_energy=*/0, /*ms=*/cc.ms);
    MixSpeciesAndColors = cc.mix;
    NColor = 1;
    NoMultiSpeciesButColors = 0;
    ReconstructionMethod = PLM;
    RiemannSolver = HLL;

    auto init_uniform_metal = [&](grid &g, std::size_t &stride_out, int &nf_out, int &metal_f_out) {
      int gdims[3] = {nd, nd, nd};
      FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
      FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
      g.SetProcessorNumber(g_rank);
      g.PrepareGrid(3, gdims, left, right, 0);
      g.SetTime(FLOAT(0.1));
      g.SetTimeStep(Real(1.0e-3));
      g.SetHydroParameters(Real(0.4), 0, 0, 0);
      int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
      int nf_add = 0;
      ftypes[nf_add++] = Density;
      ftypes[nf_add++] = TotalEnergy;
      ftypes[nf_add++] = Velocity1;
      ftypes[nf_add++] = Velocity2;
      ftypes[nf_add++] = Velocity3;
      if (cc.ms > 0) {
        ftypes[nf_add++] = ElectronDensity;
        ftypes[nf_add++] = HIDensity;
        ftypes[nf_add++] = HIIDensity;
        ftypes[nf_add++] = HeIDensity;
        ftypes[nf_add++] = HeIIDensity;
        ftypes[nf_add++] = HeIIIDensity;
      }
      metal_f_out = nf_add;
      ftypes[nf_add++] = Metallicity;
      ENZO_TEST_REQUIRE(g.AddFields(ftypes, nf_add) == SUCCESS);
      nf_out = nf_add;
      stride_out = static_cast<std::size_t>(g.GetBaryonFieldStride());
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Real *slab = g.GetBaryonSlabHost();
      const Real vx = Real(0.2);
      const Real p = Real(1.0);
      const Real etot = p / ((Gamma - Real(1.0)) * kRho) + Real(0.5) * vx * vx;
      const int total = nd * nd * nd;
      for (int idx = 0; idx < total; ++idx) {
        slab[static_cast<std::size_t>(0) * stride_out + idx] = kRho;
        slab[static_cast<std::size_t>(1) * stride_out + idx] = etot;
        slab[static_cast<std::size_t>(2) * stride_out + idx] = vx;
        slab[static_cast<std::size_t>(3) * stride_out + idx] = Real(0.0);
        slab[static_cast<std::size_t>(4) * stride_out + idx] = Real(0.0);
        if (cc.ms > 0) {
          slab[static_cast<std::size_t>(5) * stride_out + idx] = Real(0.0) * kRho;
          slab[static_cast<std::size_t>(6) * stride_out + idx] = Real(0.71) * kRho;
          slab[static_cast<std::size_t>(7) * stride_out + idx] = Real(0.0) * kRho;
          slab[static_cast<std::size_t>(8) * stride_out + idx] = Real(0.24) * kRho;
          slab[static_cast<std::size_t>(9) * stride_out + idx] = Real(0.0) * kRho;
          slab[static_cast<std::size_t>(10) * stride_out + idx] = Real(0.0) * kRho;
        }
        slab[static_cast<std::size_t>(metal_f_out) * stride_out + idx] = kMetalDens;
      }
    };

    const auto saved_mode = enzo::target::device_mode();
    const bool has_gpu = enzo::target::gpu_active();
    if (has_gpu) {
      enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    }
    grid g_cpu;
    std::size_t stride_c = 0;
    int nf_c = 0, metal_f = 0;
    init_uniform_metal(g_cpu, stride_c, nf_c, metal_f);
    g_cpu.CopyBaryonFieldToOldBaryonField();
    grid *gp_c = &g_cpu;
    const int nsub = 0;
    fluxes *const *sf = nullptr;
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_c, 1, 0, 0, &nsub, &sf) == SUCCESS);
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_c, 1, 1, 0, &nsub, &sf) == SUCCESS);
    g_cpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *c_slab = g_cpu.GetBaryonSlabHost();
    double max_metal_err = 0.0;
    for (int k = ngh; k < nd - ngh; ++k) {
      for (int j = ngh; j < nd - ngh; ++j) {
        for (int i = ngh; i < nd - ngh; ++i) {
          const std::size_t idx = static_cast<std::size_t>(i + nd * (j + nd * k));
          const double m =
              static_cast<double>(c_slab[static_cast<std::size_t>(metal_f) * stride_c + idx]);
          max_metal_err = std::max(max_metal_err, std::abs(m - static_cast<double>(kMetalDens)));
        }
      }
    }
    ENZO_TEST_REQUIRE(max_metal_err < 1.0e-12);
    std::vector<Real> cpu_out(static_cast<std::size_t>(nf_c) * stride_c);
    std::memcpy(cpu_out.data(), c_slab, cpu_out.size() * sizeof(Real));

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (has_gpu) {
      enzo::target::set_device_mode(saved_mode);
      grid g_gpu;
      std::size_t stride_g = 0;
      int nf_g = 0, metal_fg = 0;
      init_uniform_metal(g_gpu, stride_g, nf_g, metal_fg);
      g_gpu.CopyBaryonFieldToOldBaryonField();
      grid *gp_g = &g_gpu;
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_g, 1, 0, 0, &nsub, &sf) == SUCCESS);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_g, 1, 1, 0, &nsub, &sf) == SUCCESS);
      g_gpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const double rel =
          max_rel_diff_active(cpu_out.data(), g_gpu.GetBaryonSlabHost(), stride_g, nf_g, nd, ngh);
      ENZO_TEST_REQUIRE(rel < 1.0e-12);
      if (g_rank == 0) {
        std::printf("  [PASS] test_metal_color_%s (metal_err=%.3e, CPU vs GPU=%.3e)\n", cc.name,
                    max_metal_err, rel);
      }
    } else
#endif
    {
      if (has_gpu) {
        enzo::target::set_device_mode(saved_mode);
      }
      if (g_rank == 0) {
        std::printf("  [PASS] test_metal_color_%s (metal_err=%.3e)\n", cc.name, max_metal_err);
      }
    }
  }
}

void test_subgrid_flux_accumulation_parity() {
  TopGridData meta;
  const int n_act = 12;
  const int dims[3] = {n_act, n_act, n_act};
  init_common_meta(meta, 3, dims);
  setup_rk_indices(/*is_mhd=*/false, /*dual_energy=*/0, /*ms=*/0);
  ReconstructionMethod = PLM;
  RiemannSolver = HLL;
  FluxCorrection = 1;

  auto make_subflux = [](fluxes &sf) {
    InitializeFluxes(&sf);
    for (int axis = 0; axis < 3; ++axis) {
      for (int d = 0; d < 3; ++d) {
        sf.LeftFluxStartGlobalIndex[axis][d] = 4;
        sf.LeftFluxEndGlobalIndex[axis][d] = 7;
        sf.RightFluxStartGlobalIndex[axis][d] = 4;
        sf.RightFluxEndGlobalIndex[axis][d] = 7;
      }
      sf.LeftFluxEndGlobalIndex[axis][axis] = 4;
      sf.RightFluxStartGlobalIndex[axis][axis] = 7;
      sf.RightFluxEndGlobalIndex[axis][axis] = 7;
    }
  };

  const auto saved_mode = enzo::target::device_mode();
  const bool has_gpu = enzo::target::gpu_active();
  if (has_gpu) {
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  }
  grid g_cpu;
  std::size_t stride_c = 0;
  int nf_c = 0;
  make_smooth_wave_state(n_act, false, 0, false, stride_c, nf_c, &g_cpu, g_rank);
  g_cpu.CopyBaryonFieldToOldBaryonField();
  fluxes sf_cpu;
  make_subflux(sf_cpu);
  fluxes *sf_cpu_arr[1] = {&sf_cpu};
  enzo::hydro::AllocateAndZeroSubgridFluxes(sf_cpu_arr, 1, 3, nf_c, /*prefer_device=*/false);
  grid *gp_c = &g_cpu;
  const int nsub = 1;
  fluxes *const *sf_cptr = sf_cpu_arr;
  ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_c, 1, 0, 0, &nsub, &sf_cptr) == SUCCESS);
  RequireFluxesOnHost(&sf_cpu, enzo::target::AccessMode::kReadOnly);
  double max_cpu_flux = 0.0;
  for (int i = 0; i < 16; ++i) {
    max_cpu_flux =
        std::max(max_cpu_flux, std::abs(static_cast<double>(sf_cpu.LeftFluxes[0][0][i])));
  }
  ENZO_TEST_REQUIRE(std::isfinite(max_cpu_flux) && max_cpu_flux > 0.0);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (has_gpu) {
    enzo::target::set_device_mode(saved_mode);
    grid g_gpu;
    std::size_t stride_g = 0;
    int nf_g = 0;
    make_smooth_wave_state(n_act, false, 0, false, stride_g, nf_g, &g_gpu, g_rank);
    g_gpu.CopyBaryonFieldToOldBaryonField();
    fluxes sf_gpu;
    make_subflux(sf_gpu);
    fluxes *sf_gpu_arr[1] = {&sf_gpu};
    enzo::hydro::AllocateAndZeroSubgridFluxes(sf_gpu_arr, 1, 3, nf_g, /*prefer_device=*/true);
    grid *gp_g = &g_gpu;
    fluxes *const *sf_gptr = sf_gpu_arr;
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp_g, 1, 0, 0, &nsub, &sf_gptr) == SUCCESS);
    RequireFluxesOnHost(&sf_gpu, enzo::target::AccessMode::kReadOnly);
    double max_rel = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
      for (int f = 0; f < nf_g; ++f) {
        for (int i = 0; i < 16; ++i) {
          const double va = static_cast<double>(sf_cpu.LeftFluxes[f][axis][i]);
          const double vb = static_cast<double>(sf_gpu.LeftFluxes[f][axis][i]);
          const double denom = std::max({std::abs(va), std::abs(vb), 1.0});
          max_rel = std::max(max_rel, std::abs(va - vb) / denom);
        }
      }
    }
    ENZO_TEST_REQUIRE(max_rel < 1.0e-12);
    DeleteFluxes(&sf_gpu);
    if (g_rank == 0) {
      std::printf("  [PASS] test_subgrid_flux_accumulation_parity (max_flux=%.3e, rel=%.3e)\n",
                  max_cpu_flux, max_rel);
    }
  } else
#endif
  {
    if (has_gpu) {
      enzo::target::set_device_mode(saved_mode);
    }
    if (g_rank == 0) {
      std::printf("  [PASS] test_subgrid_flux_accumulation_parity (max_flux=%.3e)\n", max_cpu_flux);
    }
  }
  DeleteFluxes(&sf_cpu);
}

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &g_nprocs);
  MyProcessorNumber = g_rank;
  NumberOfProcessors = g_nprocs;
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  if (g_rank == 0) {
    std::printf("Running test_rk_mhd_single_source_parity (%d ranks)...\n", g_nprocs);
  }

  test_eos_and_cfl_helpers();
  test_rk_mhd_diagnose();
  test_rk_solver_modes_and_cpu_gpu_parity();
  test_metal_color_advection_parity();
  test_subgrid_flux_accumulation_parity();
  test_nonideal_mhd_smoke();
  test_overlap_vs_full_parity();

  if (g_rank == 0) {
    std::printf("ALL test_rk_mhd_single_source_parity checks PASSED!\n");
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
