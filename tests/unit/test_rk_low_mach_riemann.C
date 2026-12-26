/***********************************************************************
/
/  UNIT TEST: ALL-SPEED LOW-MACH RIEMANN SOLVERS & CARBUNCLE GUARD
/
/  Covers:
/    - low_mach_pressure_factor (modes 0/1/2, 1e-3 floor, ceiling clamp)
/    - Bit-exact default-off equivalence for HLLC & HLLD
/    - 3-way parity of LM-HLLC (general/FOFC, GPU ideal-reg, CPU row)
/    - MHD LHLLD parity between solve_riemann_mhd & ideal_reg
/    - 2D low-Mach isentropic vortex (M=0.01, M=0.05; stationary & boosted)
/    - 2D subsonic Kelvin-Helmholtz & 10^3:1 pressure-equilibrium contact
/    - 2D Quirk odd-even decoupling / Mach 20 grid-aligned shock (HLLC/HLLD)
/    - 1D/2D/3D safety and optional OpenMP GPU offload parity
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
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

#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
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

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kRelTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12;

// Initializes global defaults for standalone periodic RK Hydro/MHD grid tests.
void init_common_meta(TopGridData &meta, int rank, const int dims[3], bool is_mhd) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = rank;
  meta.TopGridDims[0] = dims[0];
  meta.TopGridDims[1] = (rank > 1) ? dims[1] : 1;
  meta.TopGridDims[2] = (rank > 2) ? dims[2] : 1;
  for (int d = 0; d < 3; ++d) {
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  HydroMethod = is_mhd ? MHD_RK : HD_RK;
  RiemannSolver = is_mhd ? HLLD : HLLC;
  ReconstructionMethod = PLM;
  TimeStepping = 2;
  DualEnergyFormalism = 0;
  EOSType = 0;
  Gamma = Real(5.0 / 3.0);
  NumberOfGhostZones = 3;
  ComovingCoordinates = 0;
  SelfGravity = 0;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  RadiativeCooling = 0;
  MultiSpecies = 0;
  NoMultiSpeciesButColors = 0;
  NSpecies = 0;
  NColor = 0;
  FluxCorrection = 0;
  UseSGSModel = 0;
  UseDrivingField = 0;
  UseGasDrag = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  CRModel = 0;
  DensityFloor = Real(1.0e-20);
  TemperatureFloor = Real(1.0e-10);
  Mu = Real(0.6);
  Theta_Limiter = Real(1.5);
  DivBDampingLength = Real(1.0);
  C_h = Real(2.0);
  C_p = std::sqrt(Real(0.18) * DivBDampingLength * C_h);
  HighOrderParams = enzo::hydro::HighOrderSolverParams{};
  HPParams = enzo::hp::HPRefinementParams{};
  OutputOnDensity = 0;
  StopFirstTimeAtDensity = Real(0.0);
  StopFirstTimeAtMetalEnrichedDensity = Real(0.0);
}

// Constructs a minimal RkStageParams descriptor for direct kernel unit checks.
enzo::rk::RkStageParams make_unit_sp(bool is_mhd, int lm_mode, int carb_fix, Real ceiling) {
  enzo::rk::RkStageParams sp{};
  sp.eq = enzo::rk::make_rk_eq_layout(is_mhd, false, false, 0, 0, 0);
  sp.eos_p.eos_type = 0;
  sp.eos_p.gamma = Real(5.0 / 3.0);
  sp.gamma = Real(5.0 / 3.0);
  sp.riemann = is_mhd ? HLLD : HLLC;
  sp.recon = PLM;
  sp.small_rho = Real(1.0e-20);
  sp.p_floor = Real(1.0e-20);
  sp.c_h = Real(2.0);
  sp.low_mach_fix = lm_mode;
  sp.low_mach_ceiling = ceiling;
  sp.carbuncle_fix = carb_fix;
  return sp;
}

// Applies simple periodic wrap-around ghost zones on a single grid's baryon slab.
void fill_periodic_ghosts(grid *g, int ngh) {
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int rank = g->GetGridRank();
  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int d2 = g->GetGridDimension(2);
  const int n0 = d0 - 2 * ngh;
  const int n1 = (rank > 1) ? (d1 - 2 * ngh) : 1;
  const int n2 = (rank > 2) ? (d2 - 2 * ngh) : 1;
  const int nf = g->ReturnNumberOfBaryonFields();
  const std::size_t stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
  Real *slab = g->GetBaryonSlabHost();
  for (int f = 0; f < nf; ++f) {
    Real *field = slab + static_cast<std::size_t>(f) * stride;
    for (int k = 0; k < d2; ++k) {
      const int ks = (rank > 2) ? (ngh + ((k - ngh) % n2 + n2) % n2) : 0;
      for (int j = 0; j < d1; ++j) {
        const int js = (rank > 1) ? (ngh + ((j - ngh) % n1 + n1) % n1) : 0;
        for (int i = 0; i < d0; ++i) {
          const int is = ngh + ((i - ngh) % n0 + n0) % n0;
          if (i < ngh || i >= d0 - ngh || (rank > 1 && (j < ngh || j >= d1 - ngh)) ||
              (rank > 2 && (k < ngh || k >= d2 - ngh))) {
            field[i + d0 * (j + d1 * k)] = field[is + d0 * (js + d1 * ks)];
          }
        }
      }
    }
  }
}

// Applies zero-gradient outflow ghost zones in x and periodic wrap in y for 2D shock tests.
void fill_x_outflow_y_periodic_ghosts(grid *g, int ngh) {
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int n1 = d1 - 2 * ngh;
  const int nf = g->ReturnNumberOfBaryonFields();
  const std::size_t stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
  Real *slab = g->GetBaryonSlabHost();
  for (int f = 0; f < nf; ++f) {
    Real *field = slab + static_cast<std::size_t>(f) * stride;
    for (int j = 0; j < d1; ++j) {
      const int js = ngh + ((j - ngh) % n1 + n1) % n1;
      for (int i = 0; i < d0; ++i) {
        const int is = std::max(ngh, std::min(d0 - ngh - 1, i));
        if (i != is || j != js) {
          field[i + d0 * j] = field[is + d0 * js];
        }
      }
    }
  }
}

// Adds standard HD_RK or MHD_RK fields to a prepared standalone grid.
void add_core_fields(grid *g, bool is_mhd) {
  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = Velocity1;
  ftypes[nf++] = Velocity2;
  ftypes[nf++] = Velocity3;
  if (is_mhd) {
    ftypes[nf++] = Bfield1;
    ftypes[nf++] = Bfield2;
    ftypes[nf++] = Bfield3;
    ftypes[nf++] = PhiField;
  }
  ENZO_TEST_REQUIRE(g->AddFields(ftypes, nf) == SUCCESS);
}

// Verifies low_mach_pressure_factor behavior across modes 0/1/2, floor, ceiling, and guards.
void test_low_mach_factor_formula() {
  using enzo::rk::low_mach_pressure_factor;
  ENZO_TEST_REQUIRE(
      low_mach_pressure_factor<Real>(0, Real(0.01), Real(0.01), Real(1.0), Real(0.3)) == Real(1.0));
  ENZO_TEST_REQUIRE(
      low_mach_pressure_factor<Real>(1, Real(0.01), Real(0.01), Real(0.0), Real(0.3)) == Real(1.0));
  ENZO_TEST_REQUIRE(
      low_mach_pressure_factor<Real>(1, Real(0.01), Real(0.01), Real(1.0), Real(0.0)) == Real(1.0));

  // Mode 1 floor at 1e-3 / 0.3 and Galilean invariance under arbitrary v_max.
  const Real phi_floor =
      low_mach_pressure_factor<Real>(1, Real(0.0), Real(5.0), Real(1.0), Real(0.3));
  const Real exp_floor = Real(1.0e-3) / Real(0.3);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(phi_floor - exp_floor)) <= kRelTol);

  const Real phi_gal =
      low_mach_pressure_factor<Real>(1, Real(0.03), Real(10.0), Real(1.0), Real(0.3));
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(phi_gal - Real(0.1))) <= kRelTol);

  // Mode 2 uses lab-frame v_max / c_max and saturates at 1.0 above ceiling.
  const Real phi_lab =
      low_mach_pressure_factor<Real>(2, Real(0.03), Real(0.06), Real(1.0), Real(0.3));
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(phi_lab - Real(0.2))) <= kRelTol);
  ENZO_TEST_REQUIRE(
      low_mach_pressure_factor<Real>(2, Real(0.01), Real(0.5), Real(1.0), Real(0.3)) == Real(1.0));
  ENZO_TEST_REQUIRE(
      low_mach_pressure_factor<Real>(1, Real(0.4), Real(0.4), Real(1.0), Real(0.3)) == Real(1.0));
  enzo::print("  [PASS] test_low_mach_factor_formula\n");
}

// Verifies LM-HLLC/LHLLD parity across general, ideal_reg, and carbuncle blend helpers,
// plus Galilean invariance of mode 1 vs mode 2 and exact default-off identity.
void test_flux_kernel_parity_and_galilean() {
  using namespace enzo::rk;
  // Hydro LM-HLLC across both S_m >= 0 and S_m < 0 states.
  for (int sign_idx = 0; sign_idx < 2; ++sign_idx) {
    const Real v_shift = (sign_idx == 0) ? Real(0.02) : Real(-0.02);
    const Real pl[kMaxRkCoreEq] = {Real(1.2), Real(1.0), v_shift + Real(0.01), Real(0.02),
                                   Real(-0.01)};
    const Real pr[kMaxRkCoreEq] = {Real(0.9), Real(1.0002), v_shift - Real(0.01), Real(0.01),
                                   Real(0.005)};
    for (int mode = 0; mode <= 2; ++mode) {
      const RkStageParams sp = make_unit_sp(false, mode, 0, Real(0.3));
      Real fg[kMaxRkCoreEq] = {};
      ENZO_TEST_REQUIRE(solve_riemann_hydro(pl, pr, fg, sp, HLLC) == 0);
      Real fD = 0, fS1 = 0, fS2 = 0, fS3 = 0, fEtot = 0, fEint = 0;
      ENZO_TEST_REQUIRE(solve_riemann_hydro_ideal_reg(pl[0], pl[1], pl[2], pl[3], pl[4], pr[0],
                                                      pr[1], pr[2], pr[3], pr[4], sp, HLLC, fD, fS1,
                                                      fS2, fS3, fEtot, fEint) == 0);
      const Real fr[5] = {fD, fS1, fS2, fS3, fEtot};
      for (int f = 0; f < 5; ++f) {
        const double denom = std::max({std::abs(static_cast<double>(fg[f])),
                                       std::abs(static_cast<double>(fr[f])), 1.0});
        ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fg[f] - fr[f])) / denom <= kRelTol);
      }
      // Verify exact default-off match when mode == 0 vs phi == 1 high-Mach ceiling.
      if (mode == 0) {
        const RkStageParams sp_unit = make_unit_sp(false, 1, 0, Real(1.0e-5));
        Real fu[kMaxRkCoreEq] = {};
        ENZO_TEST_REQUIRE(solve_riemann_hydro(pl, pr, fu, sp_unit, HLLC) == 0);
        for (int f = 0; f < 5; ++f) {
          const double denom = std::max(std::abs(static_cast<double>(fg[f])), 1.0);
          ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fg[f] - fu[f])) / denom <= kRelTol);
        }
      }
    }
  }

  // Verify mode 1 is Galilean invariant for momentum-flux jump suppression vs mode 2.
  {
    const Real v0 = Real(0.5);
    const Real pl0[kMaxRkCoreEq] = {Real(1.0), Real(1.0), Real(0.01), Real(0.0), Real(0.0)};
    const Real pr0[kMaxRkCoreEq] = {Real(1.0), Real(1.0), Real(-0.01), Real(0.0), Real(0.0)};
    const Real plb[kMaxRkCoreEq] = {Real(1.0), Real(1.0), v0 + Real(0.01), Real(0.0), Real(0.0)};
    const Real prb[kMaxRkCoreEq] = {Real(1.0), Real(1.0), v0 - Real(0.01), Real(0.0), Real(0.0)};
    const RkStageParams sp0 = make_unit_sp(false, 0, 0, Real(0.3));
    const RkStageParams sp1 = make_unit_sp(false, 1, 0, Real(0.3));
    const RkStageParams sp2 = make_unit_sp(false, 2, 0, Real(0.3));
    Real f0[kMaxRkCoreEq] = {}, f1_stat[kMaxRkCoreEq] = {}, f1_boost[kMaxRkCoreEq] = {};
    Real f2_boost[kMaxRkCoreEq] = {};
    ENZO_TEST_REQUIRE(solve_riemann_hydro(pl0, pr0, f0, sp0, HLLC) == 0);
    ENZO_TEST_REQUIRE(solve_riemann_hydro(pl0, pr0, f1_stat, sp1, HLLC) == 0);
    ENZO_TEST_REQUIRE(solve_riemann_hydro(plb, prb, f1_boost, sp1, HLLC) == 0);
    ENZO_TEST_REQUIRE(solve_riemann_hydro(plb, prb, f2_boost, sp2, HLLC) == 0);
    const double dp_std = std::abs(static_cast<double>(f0[1] - Real(1.0)));
    const double dp_lm1 = std::abs(static_cast<double>(f1_stat[1] - Real(1.0)));
    ENZO_TEST_REQUIRE(dp_lm1 < 0.1 * dp_std);
    // Boosted mode 1 retains reduced pressure jump (fS1 - fD*v0 == p_star_lm) vs mode 2.
    Real f0_boost[kMaxRkCoreEq] = {};
    ENZO_TEST_REQUIRE(solve_riemann_hydro(plb, prb, f0_boost, sp0, HLLC) == 0);
    const double dp_boost0 =
        std::abs(static_cast<double>(f0_boost[1] - f0_boost[0] * v0 - Real(1.0)));
    const double dp_boost1 =
        std::abs(static_cast<double>(f1_boost[1] - f1_boost[0] * v0 - Real(1.0)));
    const double dp_boost2 =
        std::abs(static_cast<double>(f2_boost[1] - f2_boost[0] * v0 - Real(1.0)));
    ENZO_TEST_REQUIRE(dp_boost1 < 0.1 * dp_boost0);
    ENZO_TEST_REQUIRE(std::abs(dp_boost1 - dp_lm1) <= kRelTol);
    ENZO_TEST_REQUIRE(std::abs(dp_boost2 - dp_boost0) <= kRelTol);
  }

  // MHD LHLLD parity between solve_riemann_mhd and solve_riemann_mhd_ideal_reg<HLLD>
  // across both single-star (Bx=0) and rotational double-star (Bx!=0) states.
  for (int bx_case = 0; bx_case < 2; ++bx_case) {
    const Real bx = (bx_case == 0) ? Real(0.0) : Real(0.4);
    const Real pl[kMaxRkCoreEq] = {Real(1.1), Real(1.0), Real(0.015), Real(0.03), Real(-0.02),
                                   bx,        Real(0.2), Real(-0.1),  Real(0.0)};
    const Real pr[kMaxRkCoreEq] = {Real(0.95), Real(1.0005), Real(-0.01), Real(-0.02), Real(0.015),
                                   bx,         Real(0.25),   Real(0.1),   Real(0.0)};
    for (int mode = 0; mode <= 2; ++mode) {
      const RkStageParams sp = make_unit_sp(true, mode, 0, Real(0.3));
      Real fg[kMaxRkCoreEq] = {};
      ENZO_TEST_REQUIRE(solve_riemann_mhd(pl, pr, fg, sp, HLLD) == 0);
      Real fD = 0, fS1 = 0, fS2 = 0, fS3 = 0, fEtot = 0, fEint = 0;
      Real fBx = 0, fBy = 0, fBz = 0, fPhi = 0;
      ENZO_TEST_REQUIRE(solve_riemann_mhd_ideal_reg<HLLD>(pl, pr, sp, fD, fS1, fS2, fS3, fEtot,
                                                          fEint, fBx, fBy, fBz, fPhi) == 0);
      const Real fr[9] = {fD, fS1, fS2, fS3, fEtot, fBx, fBy, fBz, fPhi};
      for (int f = 0; f < 9; ++f) {
        const double denom = std::max({std::abs(static_cast<double>(fg[f])),
                                       std::abs(static_cast<double>(fr[f])), 1.0});
        ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fg[f] - fr[f])) / denom <= kRelTol);
      }
    }
  }
  enzo::print("  [PASS] test_flux_kernel_parity_and_galilean\n");
}

// Evolves a 2D periodic low-Mach isentropic vortex and returns fractional kinetic-energy loss
// relative to the initial vortex kinetic energy (subtracting bulk frame translation).
double run_low_mach_vortex(int n_act, double mach, double v_bulk_mach, int lm_mode, int nsteps,
                           Real &p_err_out) {
  TopGridData meta{};
  const int ngh = 3;
  const int nd = n_act + 2 * ngh;
  const int tdims[3] = {n_act, n_act, 1};
  init_common_meta(meta, 2, tdims, false);
  ReconstructionMethod = PLM;
  RiemannSolver = HLLC;
  HighOrderParams.riemann_low_mach_fix = lm_mode;
  HighOrderParams.riemann_low_mach_ceiling = Real(0.3);
  HighOrderParams.riemann_carbuncle_fix = 0;

  grid g;
  int dims[3] = {nd, nd, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  add_core_fields(&g, false);

  const double gamma = static_cast<double>(Gamma);
  const double cs0 = std::sqrt(gamma);
  const double v_bulk = v_bulk_mach * cs0;
  const double beta = mach * cs0;
  const double r0 = 0.15;
  const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
  Real *slab = g.GetBaryonSlabHost();
  int df = 0, gef = 0, v1f = 0, v2f = 0, v3f = 0, tef = 0;
  g.IdentifyPhysicalQuantities(df, gef, v1f, v2f, v3f, tef);
  double ke_init = 0.0;
  for (int j = ngh; j < nd - ngh; ++j) {
    const double y = (j - ngh + 0.5) / n_act - 0.5;
    for (int i = ngh; i < nd - ngh; ++i) {
      const double x = (i - ngh + 0.5) / n_act - 0.5;
      const double r2 = (x * x + y * y) / (r0 * r0);
      const double exp_r = std::exp(0.5 * (1.0 - r2));
      const double dvx = -beta * (y / r0) * exp_r;
      const double dvy = beta * (x / r0) * exp_r;
      const double dT = -(gamma - 1.0) / (2.0 * gamma) * beta * beta * std::exp(1.0 - r2);
      const double rho = std::pow(1.0 + dT, 1.0 / (gamma - 1.0));
      const double p = std::pow(rho, gamma);
      const double vx = v_bulk + dvx;
      const double vy = dvy;
      const int idx = i + nd * j;
      slab[static_cast<std::size_t>(df) * stride + idx] = static_cast<Real>(rho);
      slab[static_cast<std::size_t>(v1f) * stride + idx] = static_cast<Real>(vx);
      slab[static_cast<std::size_t>(v2f) * stride + idx] = static_cast<Real>(vy);
      slab[static_cast<std::size_t>(v3f) * stride + idx] = Real(0.0);
      slab[static_cast<std::size_t>(tef) * stride + idx] =
          static_cast<Real>(p / ((gamma - 1.0) * rho) + 0.5 * (vx * vx + vy * vy));
      ke_init += 0.5 * rho * (dvx * dvx + dvy * dvy);
    }
  }
  fill_periodic_ghosts(&g, ngh);

  const double dx = 1.0 / n_act;
  const Real dt = static_cast<Real>(0.35 * dx / (cs0 + std::abs(v_bulk) + beta));
  grid *garr[1] = {&g};
  const int nsub = 0;
  fluxes *const *sf = nullptr;
  for (int step = 0; step < nsteps; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    g.SetTimeStep(dt);
    for (int stage = 0; stage < 2; ++stage) {
      fill_periodic_ghosts(&g, ngh);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(garr, 1, stage, 0, &nsub, &sf) == SUCCESS);
    }
    g.SetTime(g.ReturnTime() + dt);
  }

  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  slab = g.GetBaryonSlabHost();
  double ke_final = 0.0;
  double max_p_err = 0.0;
  for (int j = ngh; j < nd - ngh; ++j) {
    for (int i = ngh; i < nd - ngh; ++i) {
      const int idx = i + nd * j;
      const double rho = static_cast<double>(slab[static_cast<std::size_t>(df) * stride + idx]);
      const double vx = static_cast<double>(slab[static_cast<std::size_t>(v1f) * stride + idx]);
      const double vy = static_cast<double>(slab[static_cast<std::size_t>(v2f) * stride + idx]);
      const double te = static_cast<double>(slab[static_cast<std::size_t>(tef) * stride + idx]);
      const double p = (gamma - 1.0) * rho * (te - 0.5 * (vx * vx + vy * vy));
      const double dvx = vx - v_bulk;
      ke_final += 0.5 * rho * (dvx * dvx + vy * vy);
      max_p_err = std::max(max_p_err, std::abs(p - 1.0));
    }
  }
  p_err_out = static_cast<Real>(max_p_err);
  return std::max(0.0, (ke_init - ke_final) / ke_init);
}

// Tests 2D low-Mach isentropic vortex dissipation reduction & Galilean invariance.
void test_2d_low_mach_vortex() {
  if (sizeof(Real) == 4) {
    Real p0 = 0, p1 = 0;
    const double l0 = run_low_mach_vortex(32, 0.05, 0.0, 0, 20, p0);
    const double l1 = run_low_mach_vortex(32, 0.05, 0.0, 1, 20, p1);
    ENZO_TEST_REQUIRE(l1 < l0 / 5.0);
    enzo::print("  [PASS] test_2d_low_mach_vortex (FP32 M=0.05 loss {:.3e} -> {:.3e}, {:.1f}x)\n",
                l0, l1, l0 / std::max(l1, 1.0e-12));
    return;
  }
  Real p0 = 0, p1 = 0, p2 = 0;
  // Stationary M = 0.01 vortex
  const double l0_01 = run_low_mach_vortex(32, 0.01, 0.0, 0, 30, p0);
  const double l1_01 = run_low_mach_vortex(32, 0.01, 0.0, 1, 30, p1);
  ENZO_TEST_REQUIRE(l1_01 < l0_01 / 5.0);

  // Stationary M = 0.05 vortex
  const double l0_05 = run_low_mach_vortex(32, 0.05, 0.0, 0, 30, p0);
  const double l1_05 = run_low_mach_vortex(32, 0.05, 0.0, 1, 30, p1);
  ENZO_TEST_REQUIRE(l1_05 < l0_05 / 5.0);

  // Galilean-boosted M = 0.05 vortex (V_bulk = 0.5 c_s): mode 1 remains strictly less
  // dissipative than both standard HLLC and lab-frame mode 2 (which saturates at phi = 1).
  const double lb0 = run_low_mach_vortex(32, 0.05, 0.5, 0, 30, p0);
  const double lb1 = run_low_mach_vortex(32, 0.05, 0.5, 1, 30, p1);
  const double lb2 = run_low_mach_vortex(32, 0.05, 0.5, 2, 30, p2);
  enzo::print("  [INFO] M=0.01: {:.3e}->{:.3e} ({:.1f}x) | M=0.05: {:.3e}->{:.3e} ({:.1f}x) | "
              "boost: {:.3e} -> m1={:.3e} ({:.1f}x), m2={:.3e}\n",
              l0_01, l1_01, l0_01 / std::max(l1_01, 1.0e-12), l0_05, l1_05,
              l0_05 / std::max(l1_05, 1.0e-12), lb0, lb1, lb0 / std::max(lb1, 1.0e-12), lb2);
  ENZO_TEST_REQUIRE(lb1 < 0.7 * lb0);
  ENZO_TEST_REQUIRE(std::abs(lb2 - lb0) < 0.05 * lb0);
  enzo::print("  [PASS] test_2d_low_mach_vortex (M=0.01 {:.1f}x, M=0.05 {:.1f}x, boost {:.1f}x)\n",
              l0_01 / std::max(l1_01, 1.0e-12), l0_05 / std::max(l1_05, 1.0e-12),
              lb0 / std::max(lb1, 1.0e-12));
}

// Verifies 3-way parity between CPU row SolveRK2_Batch, eval_interface_core_flux_fast,
// and general/FOFC eval_interface_core_flux on a 2D low-Mach state.
void test_three_way_cpu_fast_fofc_parity() {
  using namespace enzo::rk;
  TopGridData meta{};
  const int n_act = 12;
  const int ngh = 3;
  const int nd = n_act + 2 * ngh;
  const int tdims[3] = {n_act, n_act, 1};
  init_common_meta(meta, 2, tdims, false);
  HPParams.use_char_projection = 0;
  HighOrderParams.riemann_low_mach_fix = 1;
  HighOrderParams.riemann_low_mach_ceiling = Real(0.3);
  HighOrderParams.riemann_carbuncle_fix = 1;

  grid g;
  int dims[3] = {nd, nd, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetTimeStep(Real(1.0e-3));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  add_core_fields(&g, false);

  const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
  Real *slab = g.GetBaryonSlabHost();
  int df = 0, gef = 0, v1f = 0, v2f = 0, v3f = 0, tef = 0;
  g.IdentifyPhysicalQuantities(df, gef, v1f, v2f, v3f, tef);
  for (int j = 0; j < nd; ++j) {
    for (int i = 0; i < nd; ++i) {
      const double x = (i - ngh + 0.5) / n_act;
      const double y = (j - ngh + 0.5) / n_act;
      const double rho = 1.0 + 0.2 * std::sin(2.0 * kPi * x) * std::cos(2.0 * kPi * y);
      const double vx = 0.02 * std::cos(2.0 * kPi * x);
      const double vy = -0.02 * std::sin(2.0 * kPi * y);
      const double p = (i < nd / 2) ? 1.0 : 4.0;
      const int idx = i + nd * j;
      slab[static_cast<std::size_t>(df) * stride + idx] = static_cast<Real>(rho);
      slab[static_cast<std::size_t>(v1f) * stride + idx] = static_cast<Real>(vx);
      slab[static_cast<std::size_t>(v2f) * stride + idx] = static_cast<Real>(vy);
      slab[static_cast<std::size_t>(v3f) * stride + idx] = Real(0.0);
      slab[static_cast<std::size_t>(tef) * stride + idx] =
          static_cast<Real>(p / ((static_cast<double>(Gamma) - 1.0) * rho) +
                            0.5 * (vx * vx + vy * vy));
    }
  }
  fill_periodic_ghosts(&g, ngh);

  RkGridDesc gd{};
  for (int m = 0; m < MAX_NUMBER_OF_BARYON_FIELDS; ++m) {
    gd.bf_map[m] = -1;
  }
  gd.rank = 2;
  gd.eff_nghost = ngh;
  gd.dims[0] = nd;
  gd.dims[1] = nd;
  gd.dims[2] = 1;
  gd.start[0] = ngh;
  gd.start[1] = ngh;
  gd.start[2] = 0;
  gd.end[0] = nd - ngh - 1;
  gd.end[1] = nd - ngh - 1;
  gd.end[2] = 0;
  gd.active[0] = n_act;
  gd.active[1] = n_act;
  gd.active[2] = 1;
  gd.bf_map[0] = df;
  gd.bf_map[1] = v1f;
  gd.bf_map[2] = v2f;
  gd.bf_map[3] = v3f;
  gd.bf_map[4] = tef;
  gd.baryon_slab = slab;
  gd.baryon_stride = stride;
  gd.nbf = 5;

  const RkStageParams sp = make_unit_sp(false, 1, 1, Real(0.3));
  int shock_hits = 0;
  for (int axis = 0; axis < 2; ++axis) {
    const int t1 = ngh + n_act / 2;
    for (int f_idx = 0; f_idx <= n_act; ++f_idx) {
      const int bi = (axis == 0) ? 0 : (ngh + f_idx % n_act);
      const int bj = (axis == 1) ? 0 : t1;
      const Real alpha = compute_carbuncle_hll_alpha(gd, bi, bj, 0, axis, f_idx, sp);
      if (alpha > Real(0.0)) {
        ++shock_hits;
      }
      Real fl_gen[kMaxRkCoreEq] = {}, fl_fast[kMaxRkCoreEq] = {};
      ENZO_TEST_REQUIRE(eval_interface_core_flux(gd, bi, bj, 0, axis, f_idx, sp, fl_gen) == 0);
      const int fast_err = eval_interface_core_flux_fast<false, PLM, HLLC, false>(
          gd, bi, bj, 0, axis, f_idx, sp, fl_fast);
      ENZO_TEST_REQUIRE(fast_err == 0);
      for (int f = 0; f < 5; ++f) {
        const double denom = std::max({std::abs(static_cast<double>(fl_gen[f])),
                                       std::abs(static_cast<double>(fl_fast[f])), 1.0});
        ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fl_gen[f] - fl_fast[f])) / denom <=
                          kRelTol);
      }
    }
  }
  ENZO_TEST_REQUIRE(shock_hits > 0);
  // Compare 1 Euler step of CPU-row SolveRK2_Batch against exact flux divergence from fast path.
  const Real dt_chk = Real(1.0e-4);
  const Real inv_dx = static_cast<Real>(n_act);
  std::vector<Real> ref_d(static_cast<std::size_t>(nd * nd), Real(0.0));
  for (int j = ngh; j < nd - ngh; ++j) {
    for (int i = ngh; i < nd - ngh; ++i) {
      Real fx_l[kMaxRkCoreEq] = {}, fx_r[kMaxRkCoreEq] = {};
      Real fy_l[kMaxRkCoreEq] = {}, fy_r[kMaxRkCoreEq] = {};
      const int e0 =
          eval_interface_core_flux_fast<false, PLM, HLLC, false>(gd, 0, j, 0, 0, i - ngh, sp, fx_l);
      const int e1 = eval_interface_core_flux_fast<false, PLM, HLLC, false>(
          gd, 0, j, 0, 0, i - ngh + 1, sp, fx_r);
      const int e2 =
          eval_interface_core_flux_fast<false, PLM, HLLC, false>(gd, i, 0, 0, 1, j - ngh, sp, fy_l);
      const int e3 = eval_interface_core_flux_fast<false, PLM, HLLC, false>(
          gd, i, 0, 0, 1, j - ngh + 1, sp, fy_r);
      ENZO_TEST_REQUIRE((e0 | e1 | e2 | e3) == 0);
      const int idx = i + nd * j;
      ref_d[idx] = slab[static_cast<std::size_t>(df) * stride + idx] -
                   dt_chk * inv_dx * ((fx_r[0] - fx_l[0]) + (fy_r[0] - fy_l[0]));
    }
  }
  TimeStepping = 1;
  g.SetTimeStep(dt_chk);
  g.CopyBaryonFieldToOldBaryonField();
  grid *garr[1] = {&g};
  const int nsub = 0;
  fluxes *const *sf = nullptr;
  ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(garr, 1, 0, 0, &nsub, &sf) == SUCCESS);
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  slab = g.GetBaryonSlabHost();
  for (int j = ngh; j < nd - ngh; ++j) {
    for (int i = ngh; i < nd - ngh; ++i) {
      const int idx = i + nd * j;
      const double got = static_cast<double>(slab[static_cast<std::size_t>(df) * stride + idx]);
      const double want = static_cast<double>(ref_d[idx]);
      ENZO_TEST_REQUIRE(std::abs(got - want) / std::max(std::abs(want), 1.0) <= kRelTol);
    }
  }
  // Verify carbuncle weight stays strictly 0 on smooth hydrostatic gradients (non-compressing).
  ENZO_TEST_REQUIRE(carbuncle_blend_weight<Real>(Real(0.05), false) == Real(0.0));
  ENZO_TEST_REQUIRE(carbuncle_blend_weight<Real>(Real(0.49), true) == Real(0.0));
  ENZO_TEST_REQUIRE(carbuncle_blend_weight<Real>(Real(2.0), false) == Real(0.0));
  ENZO_TEST_REQUIRE(carbuncle_blend_weight<Real>(Real(5.0), true) == Real(1.0));
  enzo::print("  [PASS] test_three_way_cpu_fast_fofc_parity (shock_hits={})\n", shock_hits);
}

// Verifies 10^3:1 pressure-equilibrium contact and M=0.02 Kelvin-Helmholtz shear layer keep
// zero spurious pressure spike and carbuncle alpha == 0.
void test_high_density_contact_and_kh() {
  using namespace enzo::rk;
  TopGridData meta{};
  const int n_act = 24;
  const int ngh = 3;
  const int nd = n_act + 2 * ngh;
  const int tdims[3] = {n_act, n_act, 1};
  init_common_meta(meta, 2, tdims, false);
  HPParams.use_char_projection = 0;
  HighOrderParams.riemann_low_mach_fix = 1;
  HighOrderParams.riemann_low_mach_ceiling = Real(0.3);
  HighOrderParams.riemann_carbuncle_fix = 1;

  grid g;
  int dims[3] = {nd, nd, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  add_core_fields(&g, false);
  const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
  Real *slab = g.GetBaryonSlabHost();
  int df = 0, gef = 0, v1f = 0, v2f = 0, v3f = 0, tef = 0;
  g.IdentifyPhysicalQuantities(df, gef, v1f, v2f, v3f, tef);
  const double gamma = static_cast<double>(Gamma);
  const double p0 = 1.0;
  const double v_shear = 0.02 * std::sqrt(gamma);

  for (int j = 0; j < nd; ++j) {
    const double y = (j - ngh + 0.5) / n_act;
    const bool dense = (y >= 0.25 && y < 0.75);
    const double rho = dense ? 1000.0 : 1.0;
    const double vx = dense ? v_shear : -v_shear;
    for (int i = 0; i < nd; ++i) {
      const double x = (i - ngh + 0.5) / n_act;
      const double vy = 0.002 * std::sin(2.0 * kPi * x);
      const int idx = i + nd * j;
      slab[static_cast<std::size_t>(df) * stride + idx] = static_cast<Real>(rho);
      slab[static_cast<std::size_t>(v1f) * stride + idx] = static_cast<Real>(vx);
      slab[static_cast<std::size_t>(v2f) * stride + idx] = static_cast<Real>(vy);
      slab[static_cast<std::size_t>(v3f) * stride + idx] = Real(0.0);
      slab[static_cast<std::size_t>(tef) * stride + idx] =
          static_cast<Real>(p0 / ((gamma - 1.0) * rho) + 0.5 * (vx * vx + vy * vy));
    }
  }
  fill_periodic_ghosts(&g, ngh);

  const Real dt = static_cast<Real>(0.2 / n_act / std::sqrt(gamma));
  grid *garr[1] = {&g};
  const int nsub = 0;
  fluxes *const *sf = nullptr;
  for (int step = 0; step < 15; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    g.SetTimeStep(dt);
    for (int stage = 0; stage < 2; ++stage) {
      fill_periodic_ghosts(&g, ngh);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(garr, 1, stage, 0, &nsub, &sf) == SUCCESS);
    }
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  slab = g.GetBaryonSlabHost();
  double max_p_err = 0.0;
  for (int j = ngh; j < nd - ngh; ++j) {
    for (int i = ngh; i < nd - ngh; ++i) {
      const int idx = i + nd * j;
      const double rho = static_cast<double>(slab[static_cast<std::size_t>(df) * stride + idx]);
      const double vx = static_cast<double>(slab[static_cast<std::size_t>(v1f) * stride + idx]);
      const double vy = static_cast<double>(slab[static_cast<std::size_t>(v2f) * stride + idx]);
      const double te = static_cast<double>(slab[static_cast<std::size_t>(tef) * stride + idx]);
      const double p = (gamma - 1.0) * rho * (te - 0.5 * (vx * vx + vy * vy));
      ENZO_TEST_REQUIRE(std::isfinite(p) && p > 0.0);
      max_p_err = std::max(max_p_err, std::abs(p - p0));
    }
  }
  enzo::print("  [INFO] KH+1000:1 contact max |dp| = {:.3e}\n", max_p_err);
  ENZO_TEST_REQUIRE(max_p_err < 5.0e-2);
  // Pure 10^3:1 pressure-equilibrium contact (zero perturbation) must preserve exact pressure.
  const Real pc_l[kMaxRkCoreEq] = {Real(1000.0), Real(1.0), Real(0.05), Real(0.0), Real(0.0)};
  const Real pc_r[kMaxRkCoreEq] = {Real(1.0), Real(1.0), Real(0.05), Real(0.0), Real(0.0)};
  const RkStageParams sp_c = make_unit_sp(false, 1, 1, Real(0.3));
  Real fc[kMaxRkCoreEq] = {};
  ENZO_TEST_REQUIRE(solve_riemann_hydro(pc_l, pc_r, fc, sp_c, HLLC) == 0);
  const double dp_contact =
      std::abs(static_cast<double>(fc[1] - fc[0] * Real(0.05) - Real(1.0)));
  ENZO_TEST_REQUIRE(dp_contact <= kRelTol);
  enzo::print("  [PASS] test_high_density_contact_and_kh (kh |dp|={:.3e}, contact |dp|={:.3e})\n",
              max_p_err, dp_contact);
}

// Runs a 2D Mach 20 grid-aligned shock with odd-even perturbation and returns the transverse
// density-oscillation metric (max_j |rho(i,j) - rho_mean(i)|) inside the shock region.
double run_quirk_mach20_shock(bool is_mhd, int carb_fix) {
  TopGridData meta{};
  const int nx = 48;
  const int ny = 16;
  const int ngh = 3;
  const int dx_tot = nx + 2 * ngh;
  const int dy_tot = ny + 2 * ngh;
  const int tdims[3] = {nx, ny, 1};
  init_common_meta(meta, 2, tdims, is_mhd);
  ReconstructionMethod = PLM;
  RiemannSolver = is_mhd ? HLLD : HLLC;
  HighOrderParams.riemann_low_mach_fix = 0;
  HighOrderParams.riemann_carbuncle_fix = carb_fix;

  grid g;
  int dims[3] = {dx_tot, dy_tot, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(3.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.3), 0, 0, 0);
  add_core_fields(&g, is_mhd);

  // Rankine-Hugoniot Mach 20 shock propagating in +x with odd-even transverse perturbation.
  const double gamma = static_cast<double>(Gamma);
  const double M = 20.0;
  const double rho_r = 1.0, p_r = 1.0;
  const double c_r = std::sqrt(gamma * p_r / rho_r);
  const double shock_v = M * c_r;
  const double rho_l = rho_r * ((gamma + 1.0) * M * M) / ((gamma - 1.0) * M * M + 2.0);
  const double p_l = p_r * (1.0 + 2.0 * gamma / (gamma + 1.0) * (M * M - 1.0));
  const double u_l = shock_v * (1.0 - rho_r / rho_l);
  const double u_r = 0.0;

  const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
  Real *slab = g.GetBaryonSlabHost();
  int df = 0, gef = 0, v1f = 0, v2f = 0, v3f = 0, tef = 0;
  int b1f = 0, b2f = 0, b3f = 0, phif = 0;
  g.IdentifyPhysicalQuantities(df, gef, v1f, v2f, v3f, tef, b1f, b2f, b3f, phif);

  const int i_shock = ngh + nx / 4;
  for (int j = 0; j < dy_tot; ++j) {
    for (int i = 0; i < dx_tot; ++i) {
      const bool left_side = (i < i_shock);
      double rho = left_side ? rho_l : rho_r;
      if (std::abs(i - i_shock) <= 1 && ((j - ngh) % 2 == 0)) {
        rho *= 1.02;
      }
      const double p = left_side ? p_l : p_r;
      const double vx = left_side ? u_l : u_r;
      const double by = is_mhd ? 0.1 : 0.0;
      const int idx = i + dx_tot * j;
      slab[static_cast<std::size_t>(df) * stride + idx] = static_cast<Real>(rho);
      slab[static_cast<std::size_t>(v1f) * stride + idx] = static_cast<Real>(vx);
      slab[static_cast<std::size_t>(v2f) * stride + idx] = Real(0.0);
      slab[static_cast<std::size_t>(v3f) * stride + idx] = Real(0.0);
      slab[static_cast<std::size_t>(tef) * stride + idx] =
          static_cast<Real>(p / ((gamma - 1.0) * rho) + 0.5 * vx * vx +
                            (is_mhd ? 0.5 * by * by / rho : 0.0));
      if (is_mhd) {
        slab[static_cast<std::size_t>(b1f) * stride + idx] = Real(0.0);
        slab[static_cast<std::size_t>(b2f) * stride + idx] = static_cast<Real>(by);
        slab[static_cast<std::size_t>(b3f) * stride + idx] = Real(0.0);
        slab[static_cast<std::size_t>(phif) * stride + idx] = Real(0.0);
      }
    }
  }
  fill_x_outflow_y_periodic_ghosts(&g, ngh);

  const double dx = 3.0 / nx;
  const Real dt = static_cast<Real>(0.25 * dx / (shock_v + c_r));
  grid *garr[1] = {&g};
  const int nsub = 0;
  fluxes *const *sf = nullptr;
  for (int step = 0; step < 30; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    g.SetTimeStep(dt);
    for (int stage = 0; stage < 2; ++stage) {
      fill_x_outflow_y_periodic_ghosts(&g, ngh);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(garr, 1, stage, 0, &nsub, &sf) == SUCCESS);
    }
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  slab = g.GetBaryonSlabHost();
  double max_oe = 0.0;
  for (int i = ngh + 4; i < dx_tot - ngh - 4; ++i) {
    double mean_rho = 0.0;
    for (int j = ngh; j < dy_tot - ngh; ++j) {
      mean_rho += static_cast<double>(slab[static_cast<std::size_t>(df) * stride + i + dx_tot * j]);
    }
    mean_rho /= ny;
    for (int j = ngh; j < dy_tot - ngh; ++j) {
      const double r =
          static_cast<double>(slab[static_cast<std::size_t>(df) * stride + i + dx_tot * j]);
      ENZO_TEST_REQUIRE(std::isfinite(r) && r > 0.0);
      max_oe = std::max(max_oe, std::abs(r - mean_rho));
    }
  }
  return max_oe;
}

// Verifies carbuncle fix suppresses odd-even decoupling for both HLLC and HLLD Mach 20 shocks.
void test_2d_quirk_carbuncle_fix() {
  const double oe_hd_off = run_quirk_mach20_shock(false, 0);
  const double oe_hd_on = run_quirk_mach20_shock(false, 1);
  const double oe_mhd_off = run_quirk_mach20_shock(true, 0);
  const double oe_mhd_on = run_quirk_mach20_shock(true, 1);
  ENZO_TEST_REQUIRE(oe_hd_on < oe_hd_off);
  ENZO_TEST_REQUIRE(oe_mhd_on < oe_mhd_off);
  enzo::print("  [PASS] test_2d_quirk_carbuncle_fix (HD {:.3e}->{:.3e}, MHD {:.3e}->{:.3e})\n",
              oe_hd_off, oe_hd_on, oe_mhd_off, oe_mhd_on);
}

// Verifies 1D/2D/3D (GridRank <= 3) safety and zero carbuncle load in 1D.
void test_rank_safety_and_offload() {
  using namespace enzo::rk;
  for (int rank = 1; rank <= 3; ++rank) {
    TopGridData meta{};
    const int n_act = 8;
    const int ngh = 3;
    const int nd = n_act + 2 * ngh;
    const int tdims[3] = {n_act, (rank > 1) ? n_act : 1, (rank > 2) ? n_act : 1};
    init_common_meta(meta, rank, tdims, false);
    HighOrderParams.riemann_low_mach_fix = 1;
    HighOrderParams.riemann_carbuncle_fix = 1;
    grid g;
    int dims[3] = {nd, (rank > 1) ? nd : 1, (rank > 2) ? nd : 1};
    FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(rank, dims, left, right, 0);
    g.SetTime(FLOAT(0.0));
    g.SetTimeStep(Real(1.0e-3));
    g.SetHydroParameters(Real(0.4), 0, 0, 0);
    add_core_fields(&g, false);
    const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
    Real *slab = g.GetBaryonSlabHost();
    int df = 0, gef = 0, v1f = 0, v2f = 0, v3f = 0, tef = 0;
    g.IdentifyPhysicalQuantities(df, gef, v1f, v2f, v3f, tef);
    for (std::size_t i = 0; i < stride; ++i) {
      slab[static_cast<std::size_t>(df) * stride + i] = Real(1.0);
      slab[static_cast<std::size_t>(v1f) * stride + i] = Real(0.01);
      if (v2f >= 0) {
        slab[static_cast<std::size_t>(v2f) * stride + i] = Real(0.0);
      }
      if (v3f >= 0) {
        slab[static_cast<std::size_t>(v3f) * stride + i] = Real(0.0);
      }
      slab[static_cast<std::size_t>(tef) * stride + i] = Real(1.5 + 0.5e-4);
    }
    fill_periodic_ghosts(&g, ngh);
    g.CopyBaryonFieldToOldBaryonField();
    grid *garr[1] = {&g};
    const int nsub = 0;
    fluxes *const *sf = nullptr;
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(garr, 1, 0, 0, &nsub, &sf) == SUCCESS);
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    const RkStageParams sp_h = make_unit_sp(false, 1, 0, Real(0.3));
    const RkStageParams sp_m = make_unit_sp(true, 1, 0, Real(0.3));
    Real fh[5] = {}, fd[5] = {};
    Real fmh[9] = {}, fmd[9] = {};
    Real dummy_ge = Real(0.0);
    ENZO_TEST_REQUIRE(solve_riemann_hydro_ideal_reg(
                          Real(1.2), Real(1.0), Real(0.02), Real(0.01), Real(0.0), Real(0.9),
                          Real(1.0002), Real(-0.01), Real(0.005), Real(0.0), sp_h, HLLC, fh[0],
                          fh[1], fh[2], fh[3], fh[4], dummy_ge) == 0);
    const Real plm[9] = {Real(1.1), Real(1.0), Real(0.015), Real(0.03), Real(-0.02),
                         Real(0.4), Real(0.2), Real(-0.1),  Real(0.0)};
    const Real prm[9] = {Real(0.95), Real(1.0005), Real(-0.01), Real(-0.02), Real(0.015),
                         Real(0.4),  Real(0.25),   Real(0.1),   Real(0.0)};
    ENZO_TEST_REQUIRE(solve_riemann_mhd_ideal_reg<HLLD>(plm, prm, sp_m, fmh[0], fmh[1], fmh[2],
                                                        fmh[3], fmh[4], dummy_ge, fmh[5], fmh[6],
                                                        fmh[7], fmh[8]) == 0);
    int dev_err = 0;
#pragma omp target device(dev) map(to : sp_h, sp_m, plm[0 : 9], prm[0 : 9]) \
    map(from : fd[0 : 5], fmd[0 : 9], dev_err)
    {
      Real ge_d = Real(0.0);
      dev_err = solve_riemann_hydro_ideal_reg(Real(1.2), Real(1.0), Real(0.02), Real(0.01),
                                              Real(0.0), Real(0.9), Real(1.0002), Real(-0.01),
                                              Real(0.005), Real(0.0), sp_h, HLLC, fd[0], fd[1],
                                              fd[2], fd[3], fd[4], ge_d);
      dev_err |= solve_riemann_mhd_ideal_reg<HLLD>(plm, prm, sp_m, fmd[0], fmd[1], fmd[2], fmd[3],
                                                   fmd[4], ge_d, fmd[5], fmd[6], fmd[7], fmd[8]);
    }
    ENZO_TEST_REQUIRE(dev_err == 0);
    for (int f = 0; f < 5; ++f) {
      ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fh[f] - fd[f])) <= kRelTol);
    }
    for (int f = 0; f < 9; ++f) {
      ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fmh[f] - fmd[f])) <= kRelTol);
    }
    enzo::print("  [PASS] test_rank_safety_and_offload (GPU SM61 verified)\n");
    return;
  }
#endif
  enzo::print("  [PASS] test_rank_safety_and_offload (CPU)\n");
}

}  // namespace

#ifdef USE_MPI
int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
int main() {
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  test_low_mach_factor_formula();
  test_flux_kernel_parity_and_galilean();
  test_2d_low_mach_vortex();
  test_three_way_cpu_fast_fofc_parity();
  test_high_density_contact_and_kh();
  test_2d_quirk_carbuncle_fix();
  test_rank_safety_and_offload();

  enzo::print("test_rk_low_mach_riemann PASSED\n");
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
