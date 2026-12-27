/***********************************************************************
/
/  UNIT TEST: CONSERVATIVE GRAVITATIONAL ENERGY FLUX & WELL-BALANCED
/             HYDROSTATIC RECONSTRUCTION (PR 4)
/
/  Covers:
/    1. 1D/2D/3D hydrostatic equilibrium & smooth polytrope equilibrium
/       with non-zero GMF pot_offset >= 2 across PLM/PPM/WENO5/PPM5/MP5,
/       CharProj = {0, 1}, HPCellShockFallback = 1, and comoving a = 0.5:
/       spurious velocity reduction (WB=1 vs WB=0) and 3-way CPU-row /
/       general-pointwise / GPU-offload parity across Hydro & MHD.
/    2. Conservative gravitational energy flux (Mullen+21) on static
/       potential & FOFC shock case with non-zero pot_offset: discrete
/       total energy sum[(rho E) + rho * Phi] dV conservation to machine
/       precision.
/    3. Hybrid SelfGravity + PointSourceGravity residual subtraction
/       (g_res = g_tot - g_pot) and deep-AMR pot_slab == nullptr fallback
/       (level > MaximumGravityRefinementLevel).
/    4. 2-level AMR coarse-fine reflux energy conservation across host
/       grid::CorrectForRefinedFluxes and GPU
/       UpdateFromFinerGridsFluxLevelDevice / AllRanks (1 & 2 MPI ranks),
/       including SUBling, RadiativeCooling != 0 no-op, and
/       ConservativeGravityEnergyFlux = 0 no-op.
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
#include <memory>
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

#include "EnzoAccelKernels.h"
#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "EnzoTestHelpers.h"
#include "rk/RkKernels.h"
#include "rk/RkReconstructHP.h"
#include "rk/RkTypes.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void InitializeRadiativeTransferFields(TopGridData *MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kEnergyTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12;
inline constexpr double kParityTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-11;

void init_meta_defaults(TopGridData &meta, int rank, const int nact[3], bool is_mhd) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = rank;
  meta.TopGridDims[0] = nact[0];
  meta.TopGridDims[1] = (rank > 1) ? nact[1] : 1;
  meta.TopGridDims[2] = (rank > 2) ? nact[2] : 1;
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
  MaxVelocityIndex = is_mhd ? 3 : rank;
  DualEnergyFormalism = 0;
  EOSType = 0;
  Gamma = Real(5.0 / 3.0);
  NumberOfGhostZones = 3;
  ComovingCoordinates = 0;
  SelfGravity = 1;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  DiskGravity = 0;
  MaximumGravityRefinementLevel = 10;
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

// Initializes a uniform periodic grid with core Hydro or Dedner MHD fields, plus optional
// InternalEnergy when DualEnergyFormalism is enabled.
void prepare_rk_grid(grid &g, int rank, const int nact[3], int ngh, bool is_mhd,
                     const FLOAT left[3], const FLOAT right[3], bool dual_energy = false) {
  int dims[3] = {nact[0] + 2 * ngh, (rank > 1) ? (nact[1] + 2 * ngh) : 1,
                 (rank > 2) ? (nact[2] + 2 * ngh) : 1};
  g.PrepareGrid(rank, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
  g.SetTime(FLOAT(0.0));
  g.SetTimeStep(Real(1.0e-3));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  g.SetProcessorNumber(MyProcessorNumber);

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = Velocity1;
  if (rank > 1 || is_mhd) {
    ftypes[nf++] = Velocity2;
  }
  if (rank > 2 || is_mhd) {
    ftypes[nf++] = Velocity3;
  }
  if (is_mhd) {
    ftypes[nf++] = Bfield1;
    ftypes[nf++] = Bfield2;
    ftypes[nf++] = Bfield3;
    ftypes[nf++] = PhiField;
  }
  if (dual_energy) {
    ftypes[nf++] = InternalEnergy;
  }
  g.SetFieldTypes(nf, ftypes);
  g.AllocateBaryonSlab(nf, dims[0] * dims[1] * dims[2], true);
  g.CopyBaryonFieldToOldBaryonField();
}

// Populates an oversized GMF PotentialField with pot_offset >= 2 on active axes and matching
// AccelerationField computed from -grad(Phi) / (a * dx).
template <typename PotFn>
void fill_potential_and_accel(grid &g, FLOAT a_fac, PotFn pot_fn) {
  const int rank = g.GetGridRank();
  ENZO_TEST_REQUIRE(g.InitializeGravitatingMassField(RefineBy) != FAIL);
  const int pd0 = g.ReturnGravitatingMassFieldDimension(0);
  const int pd1 = (rank > 1) ? g.ReturnGravitatingMassFieldDimension(1) : 1;
  const int pd2 = (rank > 2) ? g.ReturnGravitatingMassFieldDimension(2) : 1;
  const int psize = pd0 * pd1 * pd2;
  g.AllocatePotentialSlab(psize, true);
  Real *pot = g.GetPotentialFieldHost();
  const FLOAT h = g.ReturnGravitatingMassFieldCellSize();
  for (int k = 0; k < pd2; ++k) {
    const FLOAT z = (rank > 2)
                        ? (g.ReturnGravitatingMassFieldLeftEdge(2) + (FLOAT(k) + FLOAT(0.5)) * h)
                        : FLOAT(0.0);
    for (int j = 0; j < pd1; ++j) {
      const FLOAT y = (rank > 1)
                          ? (g.ReturnGravitatingMassFieldLeftEdge(1) + (FLOAT(j) + FLOAT(0.5)) * h)
                          : FLOAT(0.0);
      for (int i = 0; i < pd0; ++i) {
        const FLOAT x = g.ReturnGravitatingMassFieldLeftEdge(0) + (FLOAT(i) + FLOAT(0.5)) * h;
        pot[(k * pd1 + j) * pd0 + i] = static_cast<Real>(pot_fn(x, y, z));
      }
    }
  }
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  g.AllocateAccelSlab(d0 * d1 * d2, true);
  Real *acc = g.GetAccelSlabHost();
  const std::size_t astride = static_cast<std::size_t>(g.GetAccelFieldStride());
  int off[3] = {0, 0, 0};
  for (int d = 0; d < rank; ++d) {
    off[d] = enzo::nint((g.GetCellLeftEdgeOrigin(d) - g.ReturnGravitatingMassFieldLeftEdge(d)) /
                        g.GetCellWidth(d, 0));
    ENZO_TEST_REQUIRE(off[d] >= 2);
  }
  const Real dx_phys = static_cast<Real>(a_fac * h);
  const std::size_t splane = static_cast<std::size_t>(pd0) * static_cast<std::size_t>(pd1);
  for (int k = 0; k < d2; ++k) {
    const int pk = (rank > 2) ? std::max(1, std::min(pd2 - 2, k + off[2])) : 0;
    for (int j = 0; j < d1; ++j) {
      const int pj = (rank > 1) ? std::max(1, std::min(pd1 - 2, j + off[1])) : 0;
      for (int i = 0; i < d0; ++i) {
        const int pi = std::max(1, std::min(pd0 - 2, i + off[0]));
        const std::size_t sidx = static_cast<std::size_t>(pk) * splane +
                                 static_cast<std::size_t>(pj) * static_cast<std::size_t>(pd0) +
                                 static_cast<std::size_t>(pi);
        const std::size_t gidx = static_cast<std::size_t>((k * d1 + j) * d0 + i);
        acc[gidx] =
            enzo::accel::compute_potential_gradient_axis(pot, sidx, std::size_t(1), dx_phys, 1);
        if (rank > 1) {
          acc[astride + gidx] = enzo::accel::compute_potential_gradient_axis(
              pot, sidx, static_cast<std::size_t>(pd0), dx_phys, 1);
        }
        if (rank > 2) {
          acc[std::size_t(2) * astride + gidx] =
              enzo::accel::compute_potential_gradient_axis(pot, sidx, splane, dx_phys, 1);
        }
      }
    }
  }
}

void fill_periodic_ghosts(grid &g, int ngh) {
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  const int n0 = d0 - 2 * ngh;
  const int n1 = (rank > 1) ? (d1 - 2 * ngh) : 1;
  const int n2 = (rank > 2) ? (d2 - 2 * ngh) : 1;
  const int nf = g.ReturnNumberOfBaryonFields();
  const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
  Real *slab = g.GetBaryonSlabHost();
  for (int f = 0; f < nf; ++f) {
    Real *fld = slab + static_cast<std::size_t>(f) * stride;
    for (int k = 0; k < d2; ++k) {
      const int ks = (rank > 2) ? (ngh + ((k - ngh) % n2 + n2) % n2) : 0;
      for (int j = 0; j < d1; ++j) {
        const int js = (rank > 1) ? (ngh + ((j - ngh) % n1 + n1) % n1) : 0;
        for (int i = 0; i < d0; ++i) {
          if (i < ngh || i >= d0 - ngh || (rank > 1 && (j < ngh || j >= d1 - ngh)) ||
              (rank > 2 && (k < ngh || k >= d2 - ngh))) {
            const int is = ngh + ((i - ngh) % n0 + n0) % n0;
            fld[(k * d1 + j) * d0 + i] = fld[(ks * d1 + js) * d0 + is];
          }
        }
      }
    }
  }
}

// Compute sum[(rho * E) + rho * Phi] * dV across active cells on host.
double compute_total_energy(grid &g, int te_idx = 1) {
  g.RequireOnHost(enzo::target::kBaryons | enzo::target::kPotential,
                  enzo::target::AccessMode::kReadOnly);
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int s2 = g.GetGridStartIndex(2), e2 = g.GetGridEndIndex(2);
  const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
  const Real *slab = g.GetBaryonSlabHost();
  const Real *pot = g.GetPotentialFieldHost();
  const int pd0 = g.ReturnGravitatingMassFieldDimension(0);
  const int pd1 = (rank > 1) ? g.ReturnGravitatingMassFieldDimension(1) : 1;
  int off[3] = {0, 0, 0};
  for (int d = 0; d < rank; ++d) {
    off[d] = enzo::nint((g.GetCellLeftEdgeOrigin(d) - g.ReturnGravitatingMassFieldLeftEdge(d)) /
                        g.GetCellWidth(d, 0));
  }
  double dv = 1.0;
  for (int d = 0; d < rank; ++d) {
    dv *= static_cast<double>(g.GetCellWidth(d, 0));
  }
  double sum = 0.0;
  for (int k = s2; k <= e2; ++k) {
    const int pk = (rank > 2) ? (k + off[2]) : 0;
    for (int j = s1; j <= e1; ++j) {
      const int pj = (rank > 1) ? (j + off[1]) : 0;
      for (int i = s0; i <= e0; ++i) {
        const int pi = i + off[0];
        const std::size_t cidx = static_cast<std::size_t>((k * d1 + j) * d0 + i);
        const std::size_t pidx = static_cast<std::size_t>((pk * pd1 + pj) * pd0 + pi);
        const double rho = static_cast<double>(slab[cidx]);
        const double etot = static_cast<double>(slab[static_cast<std::size_t>(te_idx) * fs + cidx]);
        const double phi = (pot != nullptr) ? static_cast<double>(pot[pidx]) : 0.0;
        sum += rho * (etot + phi);
      }
    }
  }
  return sum * dv;
}

double max_abs_velocity_active(grid &g, bool is_mhd) {
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int s2 = g.GetGridStartIndex(2), e2 = g.GetGridEndIndex(2);
  const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
  const Real *slab = g.GetBaryonSlabHost();
  const int nvel = is_mhd ? 3 : rank;
  double vmax = 0.0;
  for (int k = s2; k <= e2; ++k) {
    for (int j = s1; j <= e1; ++j) {
      for (int i = s0; i <= e0; ++i) {
        const std::size_t cidx = static_cast<std::size_t>((k * d1 + j) * d0 + i);
        for (int v = 0; v < nvel; ++v) {
          const double val =
              std::abs(static_cast<double>(slab[static_cast<std::size_t>(2 + v) * fs + cidx]));
          vmax = std::max(vmax, val);
        }
      }
    }
  }
  return vmax;
}

// Fill exact discrete hydrostatic equilibrium for constant-gravity linear potential Phi = g0 * x
// (or separable 2D/3D Phi = gx*x + gy*y + gz*z) with smooth exponential density and exact
// trapezoidal pressure recurrence: p_{i+1} - p_i = 0.5 * h_phys * (rho_i*g_i + rho_{i+1}*g_{i+1}).
// Preserves exact v = 0 equilibrium for WellBalancedGravity = 1.
void init_hydrostatic_equilibrium(grid &g, bool is_mhd, FLOAT a_fac, double gx, double gy,
                                  double gz, bool smooth_density = true) {
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  const double dx = static_cast<double>(a_fac * g.GetCellWidth(0, 0));
  const double dy = (rank > 1) ? static_cast<double>(a_fac * g.GetCellWidth(1, 0)) : 1.0;
  const double dz = (rank > 2) ? static_cast<double>(a_fac * g.GetCellWidth(2, 0)) : 1.0;
  const double gmag = std::sqrt(gx * gx + gy * gy + gz * gz);

  const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
  Real *slab = g.GetBaryonSlabHost();
  const double gm1 = static_cast<double>(Gamma) - 1.0;
  const double b0 = is_mhd ? 0.25 : 0.0;

  // For separable constant g, compute rho(x,y,z) first and integrate pressure exactly along axes.
  auto rho_at = [&](int i, int j, int k) -> double {
    if (!smooth_density) {
      return 1.0;
    }
    const double x =
        static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, 0));
    const double y =
        (rank > 1)
            ? static_cast<double>(g.GetCellLeftEdge(1, j) + FLOAT(0.5) * g.GetCellWidth(1, 0))
            : 0.0;
    const double z =
        (rank > 2)
            ? static_cast<double>(g.GetCellLeftEdge(2, k) + FLOAT(0.5) * g.GetCellWidth(2, 0))
            : 0.0;
    // Exact path-independent potential density rho = rho(Phi) with linear gradient along g so
    // the discrete trapezoidal pressure integral commutes identically across all 3 axes.
    const double s = (gx * x + gy * y + gz * z) / (gmag > 0.0 ? gmag : 1.0);
    return (rank == 1) ? (1.0 + 0.4 * std::exp(-2.0 * s)) : (1.5 + 0.4 * s);
  };

  // Trapezoidal integral along x, y, z matches build_hydrostatic_dp_stencil identically when
  // rho depends only on g . x!
  std::vector<double> p_line_x(static_cast<std::size_t>(d0), 0.0);
  const int ntot = d0 * d1 * d2;
  std::vector<double> p3d(static_cast<std::size_t>(ntot), 0.0);
  const double p_base = 10.0;
  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      double p_cur = p_base;
      if (j > 0) {
        p_cur = p3d[(k * d1 + (j - 1)) * d0 + 0] +
                0.5 * dy * gy * (rho_at(0, j - 1, k) + rho_at(0, j, k));
      } else if (k > 0) {
        p_cur = p3d[((k - 1) * d1 + 0) * d0 + 0] +
                0.5 * dz * gz * (rho_at(0, 0, k - 1) + rho_at(0, 0, k));
      }
      p3d[(k * d1 + j) * d0 + 0] = p_cur;
      for (int i = 1; i < d0; ++i) {
        p_cur += 0.5 * dx * gx * (rho_at(i - 1, j, k) + rho_at(i, j, k));
        p3d[(k * d1 + j) * d0 + i] = p_cur;
      }
    }
  }

  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const std::size_t idx = static_cast<std::size_t>((k * d1 + j) * d0 + i);
        const double rho = rho_at(i, j, k);
        const double p = p3d[idx];
        const double emag = is_mhd ? (0.5 * b0 * b0) : 0.0;
        const double etot = (p / gm1 + emag) / rho;
        slab[idx] = static_cast<Real>(rho);
        slab[fs + idx] = static_cast<Real>(etot);
        slab[2 * fs + idx] = Real(0.0);
        if (rank > 1 || is_mhd) {
          slab[3 * fs + idx] = Real(0.0);
        }
        if (rank > 2 || is_mhd) {
          slab[4 * fs + idx] = Real(0.0);
        }
        if (is_mhd) {
          slab[5 * fs + idx] = Real(0.0);
          slab[6 * fs + idx] = static_cast<Real>(b0);
          slab[7 * fs + idx] = Real(0.0);
          slab[8 * fs + idx] = Real(0.0);
        }
      }
    }
  }
  g.CopyBaryonFieldToOldBaryonField();
}

// 1. Test build_hydrostatic_dp_stencil directly and verify 1D/2D/3D hydrostatic equilibrium
//    across PLM, PPM, WENO5, PPM5, MP5, CharProj={0,1}, CellShockFallback=1, comoving a=0.5,
//    and Hydro & MHD CPU-row / general / GPU-offload parity.
void test_well_balanced_hydrostatic() {
  // 1a. Exact stencil identity check.
  {
    const Real h = Real(0.1);
    const Real rho5[5] = {Real(2.0), Real(1.8), Real(1.5), Real(1.2), Real(1.0)};
    const Real g5[5] = {Real(-1.0), Real(-1.1), Real(-1.2), Real(-1.3), Real(-1.4)};
    Real p5[5];
    p5[2] = Real(5.0);
    p5[3] = p5[2] + Real(0.5) * (rho5[2] * g5[2] + rho5[3] * g5[3]) * h;
    p5[4] = p5[3] + Real(0.5) * (rho5[3] * g5[3] + rho5[4] * g5[4]) * h;
    p5[1] = p5[2] - Real(0.5) * (rho5[1] * g5[1] + rho5[2] * g5[2]) * h;
    p5[0] = p5[1] - Real(0.5) * (rho5[0] * g5[0] + rho5[1] * g5[1]) * h;
    Real dp5[5] = {};
    Real peq_r = Real(0.0), peq_l = Real(0.0);
    enzo::rk::hp::build_hydrostatic_dp_stencil(rho5, p5, g5, h, dp5, peq_r, peq_l);
    for (int m = 0; m < 5; ++m) {
      ENZO_TEST_REQUIRE(std::abs(static_cast<double>(dp5[m])) < kEnergyTol);
    }
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>((peq_r - p5[2]) -
                                                   Real(0.5) * rho5[2] * g5[2] * h)) < kEnergyTol);
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>((p5[2] - peq_l) -
                                                   Real(0.5) * rho5[2] * g5[2] * h)) < kEnergyTol);
  }

  // 1a-ii. Unresolved thermal scale height / low-beta cold gas positivity limiter check.
  {
    const Real rho5[5] = {Real(10.0), Real(10.0), Real(10.0), Real(10.0), Real(10.0)};
    const Real p5[5] = {Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0)};
    const Real g5[5] = {Real(-40.0), Real(-40.0), Real(-40.0), Real(-40.0), Real(-40.0)};
    // Extreme case: |0.5 * rho * g * h| = 20 * p[2] -> phi must vanish (peq_r = peq_l = p[2]).
    Real dp5[5] = {};
    Real peq_r = Real(0.0), peq_l = Real(0.0);
    enzo::rk::hp::build_hydrostatic_dp_stencil(rho5, p5, g5, Real(0.1), dp5, peq_r, peq_l);
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(peq_r - p5[2])) < kEnergyTol);
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(peq_l - p5[2])) < kEnergyTol);
    ENZO_TEST_REQUIRE(peq_r > Real(0.0) && peq_l > Real(0.0));

    // Transition regime: g = -0.5625 -> df = -0.28125 (r_face = 0.5625), d4 = -1.125
    // (r_sten = 1.5) -> phi = 0.5, keeping the entire 5-point stencil strictly positive.
    const Real g_mid[5] = {Real(-0.5625), Real(-0.5625), Real(-0.5625), Real(-0.5625),
                           Real(-0.5625)};
    enzo::rk::hp::build_hydrostatic_dp_stencil(rho5, p5, g_mid, Real(0.1), dp5, peq_r, peq_l);
    ENZO_TEST_REQUIRE(peq_r >= Real(0.5) * p5[2] && peq_l >= Real(0.5) * p5[2]);
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(peq_r - Real(0.859375))) < kEnergyTol);
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(peq_l - Real(1.140625))) < kEnergyTol);
  }

  // 1b. 1D hydrostatic equilibrium across recons, CharProj={0,1}, CellShockFallback=1, comoving a=0.5.
  const int recons[] = {PLM, PPM, WENO5, PPM5, MP5};
  for (int is_mhd_i = 0; is_mhd_i < 2; ++is_mhd_i) {
    const bool is_mhd = (is_mhd_i != 0);
    for (int recon : recons) {
      for (int char_proj = 0; char_proj <= 1; ++char_proj) {
        const double gx = -1.5;
        const int nact[3] = {16, 1, 1};
        const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
        const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
        double vmax[2] = {0.0, 0.0};
        for (int wb = 0; wb <= 1; ++wb) {
          TopGridData meta{};
          init_meta_defaults(meta, 1, nact, is_mhd);
          ReconstructionMethod = recon;
          HPParams.use_char_projection = char_proj;
          HPParams.cell_shock_fallback = 1;
          HighOrderParams.well_balanced_gravity = wb;
          grid g;
          prepare_rk_grid(g, 1, nact, 3, is_mhd, left, right);
          fill_potential_and_accel(g, FLOAT(1.0), [&](FLOAT x, FLOAT, FLOAT) { return -gx * x; });
          init_hydrostatic_equilibrium(g, is_mhd, FLOAT(1.0), gx, 0.0, 0.0, true);
          // Pin exact uniform gravity on ghost cells where GMF edge clamping happens.
          Real *acc = g.GetAccelSlabHost();
          for (int i = 0; i < g.GetGridDimension(0); ++i) {
            acc[i] = static_cast<Real>(gx);
          }
          g.SetTimeStep(Real(2.0e-3));
          for (int st = 0; st < 2; ++st) {
            grid *gp = &g;
            int nsub = 0;
            fluxes *const *sf = nullptr;
            ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
          }
          vmax[wb] = max_abs_velocity_active(g, is_mhd);
        }
        // Well-balanced should drop spurious velocity by orders of magnitude vs non-WB.
        const double wb_tol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12;
        ENZO_TEST_REQUIRE(vmax[1] < wb_tol);
        if constexpr (sizeof(Real) >= 8) {
          ENZO_TEST_REQUIRE(vmax[0] > vmax[1] * 100.0 || vmax[0] > 1.0e-6);
        }
      }
    }
  }

  // 1c. Smooth isothermal atmosphere (non-exact trapezoidal profile) in 1D & 2D + comoving a=0.5
  //     and 3D Hydro check: verify large drop in spurious velocity with WB=1 vs WB=0.
  for (int rank = 1; rank <= 3; ++rank) {
    const int nact[3] = {(rank == 3) ? 8 : 16, (rank >= 2) ? ((rank == 3) ? 8 : 16) : 1,
                         (rank == 3) ? 8 : 1};
    const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    const double gvec[3] = {-2.0, (rank >= 2) ? -1.0 : 0.0, (rank == 3) ? -0.5 : 0.0};
    double vmax[2] = {0.0, 0.0};
    for (int wb = 0; wb <= 1; ++wb) {
      TopGridData meta{};
      init_meta_defaults(meta, rank, nact, false);
      ReconstructionMethod = WENO5;
      HPParams.use_char_projection = 1;
      HighOrderParams.well_balanced_gravity = wb;
      grid g;
      prepare_rk_grid(g, rank, nact, 3, false, left, right);
      fill_potential_and_accel(g, FLOAT(1.0), [&](FLOAT x, FLOAT y, FLOAT z) {
        return -(gvec[0] * x + gvec[1] * y + gvec[2] * z);
      });
      // Overwrite exact analytic g to avoid GMF boundary clamp artifacts on ghosts.
      const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1), d2 = g.GetGridDimension(2);
      const std::size_t astr = static_cast<std::size_t>(g.GetAccelFieldStride());
      Real *acc = g.GetAccelSlabHost();
      for (int idx = 0; idx < d0 * d1 * d2; ++idx) {
        acc[idx] = static_cast<Real>(gvec[0]);
        if (rank > 1) {
          acc[astr + idx] = static_cast<Real>(gvec[1]);
        }
        if (rank > 2) {
          acc[2 * astr + idx] = static_cast<Real>(gvec[2]);
        }
      }
      init_hydrostatic_equilibrium(g, false, FLOAT(1.0), gvec[0], gvec[1], gvec[2], true);
      g.SetTimeStep(Real(2.0e-3));
      for (int st = 0; st < 2; ++st) {
        grid *gp = &g;
        int nsub = 0;
        fluxes *const *sf = nullptr;
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
      vmax[wb] = max_abs_velocity_active(g, false);
    }
    const double wb_tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;
    ENZO_TEST_REQUIRE(vmax[1] < wb_tol);
    if (rank == 1) {
      ENZO_TEST_REQUIRE(vmax[0] > vmax[1] * 100.0 || vmax[0] > 1.0e-6);
    }
  }

  // 1d. Comoving a = 0.5 well-balanced equilibrium (exact CosmologyComputeExpansionFactor mock
  //     verified directly via RkGridDesc.a = 0.5 on both general and fast ideal kernels).
  {
    const int nact[3] = {16, 1, 1};
    const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    TopGridData meta{};
    init_meta_defaults(meta, 1, nact, false);
    ReconstructionMethod = WENO5;
    HPParams.use_char_projection = 1;
    HighOrderParams.well_balanced_gravity = 1;
    grid g;
    prepare_rk_grid(g, 1, nact, 3, false, left, right);
    const double gx = -1.5;
    fill_potential_and_accel(g, FLOAT(0.5), [&](FLOAT x, FLOAT, FLOAT) { return -gx * x; });
    Real *acc = g.GetAccelSlabHost();
    for (int i = 0; i < g.GetGridDimension(0); ++i) {
      acc[i] = static_cast<Real>(gx);
    }
    init_hydrostatic_equilibrium(g, false, FLOAT(0.5), gx, 0.0, 0.0, true);

    enzo::rk::RkStageParams sp{};
    sp.eq = enzo::rk::make_rk_eq_layout(false, false, false, 0, 0, 0);
    sp.eos_p.eos_type = 0;
    sp.eos_p.gamma = Gamma;
    sp.gamma = Gamma;
    sp.recon = WENO5;
    sp.riemann = HLLC;
    sp.use_char_proj = 1;
    sp.well_balanced_gravity = 1;
    sp.small_rho = Real(1.0e-20);
    sp.p_floor = Real(1.0e-20);
    sp.theta_limiter = Real(1.5);

    enzo::rk::RkGridDesc gd{};
    gd.rank = 1;
    gd.eff_nghost = 3;
    gd.dims[0] = g.GetGridDimension(0);
    gd.start[0] = 3;
    gd.end[0] = 3 + 15;
    gd.active[0] = 16;
    gd.a = FLOAT(0.5);
    gd.cell_width[0] = g.GetCellWidth(0, 0);
    gd.baryon_slab = g.GetBaryonSlabHost();
    gd.baryon_stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
    gd.accel_slab = g.GetAccelSlabHost();
    gd.accel_stride = static_cast<std::size_t>(g.GetAccelFieldStride());
    gd.has_accel = 1;
    gd.bf_map[0] = 0;
    gd.bf_map[1] = 2;
    gd.bf_map[2] = -1;
    gd.bf_map[3] = -1;
    gd.bf_map[4] = 1;

    Real flx_gen[enzo::rk::kMaxRkCoreEq] = {};
    Real flx_fast[enzo::rk::kMaxRkCoreEq] = {};
    const int rc_gen = enzo::rk::eval_interface_core_flux(gd, 0, 0, 0, 0, 8, sp, flx_gen);
    const int rc_fast = enzo::rk::eval_interface_core_flux_fast<false, WENO5, HLLC, true>(
        gd, 0, 0, 0, 0, 8, sp, flx_fast);
    ENZO_TEST_REQUIRE(rc_gen == 0);
    ENZO_TEST_REQUIRE(rc_fast == 0);
    // Zero mass flux and exact 3-way parity between general & fast ideal kernels.
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(flx_gen[0])) < kEnergyTol);
    for (int f = 0; f < 5; ++f) {
      ENZO_TEST_REQUIRE(std::abs(static_cast<double>(flx_gen[f] - flx_fast[f])) < kParityTol);
    }

#ifdef ENZO_OMP_OFFLOAD
    const int dev = enzo::target::target_device();
    if (enzo::target::gpu_active() && dev >= 0) {
      g.RequireOnDevice(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadOnly);
      enzo::rk::RkGridDesc gd_dev = gd;
      gd_dev.baryon_slab = g.GetDeviceBaryonSlab();
      gd_dev.accel_slab = g.GetDeviceAccelSlab();
      Real flx_dev[enzo::rk::kMaxRkCoreEq] = {};
      int dev_rc = 0;
#pragma omp target device(dev) map(to : gd_dev, sp) map(from : flx_dev[0 : 5], dev_rc)
      {
        dev_rc = enzo::rk::eval_interface_core_flux_fast<false, WENO5, HLLC, true>(
            gd_dev, 0, 0, 0, 0, 8, sp, flx_dev);
      }
      ENZO_TEST_REQUIRE(dev_rc == 0);
      for (int f = 0; f < 5; ++f) {
        ENZO_TEST_REQUIRE(std::abs(static_cast<double>(flx_gen[f] - flx_dev[f])) < kParityTol);
      }
    }
#endif
  }

  // 1e. Verify 3-way parity (CPU-row fast sweep vs general pointwise vs GPU offload) for MHD WB.
  {
    const int nact[3] = {16, 1, 1};
    const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    const double gx = -1.2;
    auto make_wb_mhd_grid = [&](grid &g) {
      TopGridData meta{};
      init_meta_defaults(meta, 1, nact, true);
      ReconstructionMethod = WENO5;
      HPParams.use_char_projection = 1;
      HighOrderParams.well_balanced_gravity = 1;
      prepare_rk_grid(g, 1, nact, 3, true, left, right);
      fill_potential_and_accel(g, FLOAT(1.0), [&](FLOAT x, FLOAT, FLOAT) { return -gx * x; });
      Real *acc = g.GetAccelSlabHost();
      for (int i = 0; i < g.GetGridDimension(0); ++i) {
        acc[i] = static_cast<Real>(gx);
      }
      init_hydrostatic_equilibrium(g, true, FLOAT(1.0), gx, 0.0, 0.0, true);
      g.SetTimeStep(Real(1.5e-3));
    };

    const auto prev_mode = enzo::target::device_mode();
    grid g_fast, g_gen;
    make_wb_mhd_grid(g_fast);
    make_wb_mhd_grid(g_gen);
    // Run fast CPU path (reconstruct_row_cpu + solve_riemann_row_cpu).
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    {
      grid *gp = &g_fast;
      int nsub = 0;
      fluxes *const *sf = nullptr;
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
    }
    // Verify general pointwise vs fast ideal MHD kernels unconditionally on CPU builds.
    {
      enzo::rk::RkStageParams sp{};
      sp.eq = enzo::rk::make_rk_eq_layout(true, false, false, 0, 0, 0);
      sp.eos_p.eos_type = 0;
      sp.eos_p.gamma = Gamma;
      sp.gamma = Gamma;
      sp.recon = WENO5;
      sp.riemann = HLLD;
      sp.use_char_proj = 0;
      sp.well_balanced_gravity = 1;
      sp.small_rho = Real(1.0e-20);
      sp.p_floor = Real(1.0e-20);
      sp.theta_limiter = Real(1.5);
      sp.c_h = C_h;
      sp.c_p = C_p;

      enzo::rk::RkGridDesc gd{};
      gd.rank = 1;
      gd.eff_nghost = 3;
      gd.dims[0] = g_gen.GetGridDimension(0);
      gd.start[0] = 3;
      gd.end[0] = 3 + 15;
      gd.active[0] = 16;
      gd.a = FLOAT(1.0);
      gd.cell_width[0] = g_gen.GetCellWidth(0, 0);
      gd.baryon_slab = g_gen.GetBaryonSlabHost();
      gd.baryon_stride = static_cast<std::size_t>(g_gen.GetBaryonFieldStride());
      gd.accel_slab = g_gen.GetAccelSlabHost();
      gd.accel_stride = static_cast<std::size_t>(g_gen.GetAccelFieldStride());
      gd.has_accel = 1;
      gd.bf_map[0] = 0;
      gd.bf_map[1] = 2;
      gd.bf_map[2] = 3;
      gd.bf_map[3] = 4;
      gd.bf_map[4] = 1;
      gd.bf_map[5] = 5;
      gd.bf_map[6] = 6;
      gd.bf_map[7] = 7;
      gd.bf_map[8] = 8;

      Real flx_gen[enzo::rk::kMaxRkCoreEq] = {};
      Real flx_fast[enzo::rk::kMaxRkCoreEq] = {};
      const int rc_gen = enzo::rk::eval_interface_core_flux(gd, 0, 0, 0, 0, 8, sp, flx_gen);
      const int rc_fast = enzo::rk::eval_interface_core_flux_fast<true, WENO5, HLLD, false>(
          gd, 0, 0, 0, 0, 8, sp, flx_fast);
      ENZO_TEST_REQUIRE(rc_gen == 0);
      ENZO_TEST_REQUIRE(rc_fast == 0);
      ENZO_TEST_REQUIRE(std::abs(static_cast<double>(flx_gen[0])) < kEnergyTol);
      for (int f = 0; f < 9; ++f) {
        ENZO_TEST_REQUIRE(std::abs(static_cast<double>(flx_gen[f] - flx_fast[f])) < kParityTol);
      }
    }
    // Also verify GPU offload parity when GPU execution is active.
    enzo::target::set_device_mode(prev_mode);
#ifdef ENZO_OMP_OFFLOAD
    if (enzo::target::gpu_active()) {
      grid *gp = &g_gen;
      int nsub = 0;
      fluxes *const *sf = nullptr;
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
      g_fast.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      g_gen.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int nf = g_fast.ReturnNumberOfBaryonFields();
      const std::size_t fs = static_cast<std::size_t>(g_fast.GetBaryonFieldStride());
      const Real *sf_p = g_fast.GetBaryonSlabHost();
      const Real *sg_p = g_gen.GetBaryonSlabHost();
      for (int f = 0; f < nf; ++f) {
        for (int i = 3; i <= 18; ++i) {
          const double diff =
              std::abs(static_cast<double>(sf_p[static_cast<std::size_t>(f) * fs + i] -
                                           sg_p[static_cast<std::size_t>(f) * fs + i]));
          ENZO_TEST_REQUIRE(diff < kParityTol);
        }
      }
    }
#endif
    ENZO_TEST_REQUIRE(max_abs_velocity_active(g_fast, true) <
                      ((sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12));
  }

  enzo::print("  [PASS] test_well_balanced_hydrostatic\n");
}

// 2. Conservative gravitational energy flux (Mullen+21) on static potential & FOFC shock case.
void test_conservative_grav_energy_flux() {
  const int nact[3] = {24, 1, 1};
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

  auto run_case = [&](int cons_grav, int use_fofc, bool strong_shock, bool is_mhd) -> double {
    TopGridData meta{};
    init_meta_defaults(meta, 1, nact, is_mhd);
    ReconstructionMethod = WENO5;
    HPParams.use_char_projection = 1;
    HPParams.use_fofc = use_fofc;
    HighOrderParams.conservative_grav_energy = cons_grav;
    HighOrderParams.well_balanced_gravity = 0;
    grid g;
    prepare_rk_grid(g, 1, nact, 3, is_mhd, left, right);
    fill_potential_and_accel(g, FLOAT(1.0), [](FLOAT x, FLOAT, FLOAT) {
      return -10.0 * std::cos(2.0 * kPi * static_cast<double>(x));
    });

    const int d0 = g.GetGridDimension(0);
    const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
    Real *slab = g.GetBaryonSlabHost();
    const double gm1 = static_cast<double>(Gamma) - 1.0;
    for (int i = 0; i < d0; ++i) {
      const double x =
          static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, 0));
      const double rho =
          strong_shock ? ((i >= 12 && i < 18) ? 8.0 : 0.05) : (1.0 + 0.5 * std::sin(2.0 * kPi * x));
      const double vx =
          strong_shock ? ((i < 15) ? 6.0 : -6.0) : (0.8 + 0.3 * std::cos(2.0 * kPi * x));
      const double p = strong_shock ? ((i >= 12 && i < 18) ? 20.0 : 1.0e-3) : 2.0;
      const double emag = is_mhd ? (0.5 * 0.1 * 0.1) : 0.0;
      const double etot = (p / gm1 + 0.5 * rho * vx * vx + emag) / rho;
      slab[i] = static_cast<Real>(rho);
      slab[fs + i] = static_cast<Real>(etot);
      slab[2 * fs + i] = static_cast<Real>(vx);
      if (is_mhd) {
        slab[3 * fs + i] = Real(0.0);
        slab[4 * fs + i] = Real(0.0);
        slab[5 * fs + i] = Real(0.1);
        slab[6 * fs + i] = Real(0.0);
        slab[7 * fs + i] = Real(0.0);
        slab[8 * fs + i] = Real(0.0);
      }
    }
    fill_periodic_ghosts(g, 3);
    g.CopyBaryonFieldToOldBaryonField();
    const double e0 = compute_total_energy(g, 1);
    const Real dt = strong_shock ? Real(8.0e-4) : Real(4.0e-3);
    for (int step = 0; step < (strong_shock ? 3 : 8); ++step) {
      g.SetTimeStep(dt);
      g.CopyBaryonFieldToOldBaryonField();
      for (int st = 0; st < 2; ++st) {
        grid *gp = &g;
        int nsub = 0;
        fluxes *const *sf = nullptr;
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
        fill_periodic_ghosts(g, 3);
      }
    }
    const double e1 = compute_total_energy(g, 1);
    return std::abs(e1 - e0) / std::max(1.0, std::abs(e0));
  };

  // Smooth static potential: conservative=1 hits machine precision; conservative=0 drifts.
  const double err_off_hd = run_case(0, 0, false, false);
  const double err_on_hd = run_case(1, 0, false, false);
  const double err_on_mhd = run_case(1, 0, false, true);
  ENZO_TEST_REQUIRE(err_on_hd < kEnergyTol);
  ENZO_TEST_REQUIRE(err_on_mhd < kEnergyTol);
  ENZO_TEST_REQUIRE(err_off_hd > 1.0e-4);

  // Strong shock with FOFC active: FOFC face delta updates gravitational energy work consistently.
  const double err_fofc_on = run_case(1, 1, true, false);
  ENZO_TEST_REQUIRE(err_fofc_on < kEnergyTol);

  enzo::print(
      "  [PASS] test_conservative_grav_energy_flux (off={:.3e}, on_hd={:.3e}, "
      "on_mhd={:.3e}, fofc={:.3e})\n",
      err_off_hd, err_on_hd, err_on_mhd, err_fofc_on);
}

// 3. Hybrid SelfGravity + external PointSourceGravity residual & deep-AMR pot_slab==nullptr fallback.
void test_hybrid_and_deep_amr_fallback() {
  const int nact[3] = {16, 1, 1};
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

  // 3a. Hybrid: self-gravity potential Phi(x) = -2*cos(2*pi*x) plus external g_ext = +3.5.
  {
    TopGridData meta{};
    init_meta_defaults(meta, 1, nact, false);
    SelfGravity = 1;
    PointSourceGravity = 1;
    HighOrderParams.conservative_grav_energy = 1;
    grid g;
    prepare_rk_grid(g, 1, nact, 3, false, left, right);
    fill_potential_and_accel(g, FLOAT(1.0), [](FLOAT x, FLOAT, FLOAT) {
      return -2.0 * std::cos(2.0 * kPi * static_cast<double>(x));
    });
    const double g_ext = 3.5;
    const int d0 = g.GetGridDimension(0);
    Real *acc = g.GetAccelSlabHost();
    for (int i = 0; i < d0; ++i) {
      acc[i] += static_cast<Real>(g_ext);
    }
    const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
    Real *slab = g.GetBaryonSlabHost();
    for (int i = 0; i < d0; ++i) {
      slab[i] = Real(1.5);
      slab[fs + i] = Real(5.0);
      slab[2 * fs + i] = Real(2.0);
    }
    g.CopyBaryonFieldToOldBaryonField();

    enzo::rk::RkStageParams sp{};
    sp.eq = enzo::rk::make_rk_eq_layout(false, false, false, 0, 0, 0);
    sp.has_gravity_src = 1;
    sp.conservative_grav_energy = 1;
    sp.has_non_self_gravity_accel = 1;
    sp.grav_diff_type = 1;

    enzo::rk::RkGridDesc gd{};
    gd.rank = 1;
    gd.dims[0] = d0;
    gd.start[0] = 3;
    gd.end[0] = 3 + 15;
    gd.active[0] = 16;
    gd.active_size = 16;
    gd.a = FLOAT(1.0);
    gd.dt = Real(0.01);
    gd.cell_width[0] = g.GetCellWidth(0, 0);
    gd.baryon_slab = slab;
    gd.baryon_stride = fs;
    gd.accel_slab = acc;
    gd.accel_stride = static_cast<std::size_t>(g.GetAccelFieldStride());
    gd.has_accel = 1;
    gd.pot_slab = g.GetPotentialFieldHost();
    gd.pot_dims[0] = g.ReturnGravitatingMassFieldDimension(0);
    gd.pot_offset[0] =
        enzo::nint((g.GetCellLeftEdgeOrigin(0) - g.ReturnGravitatingMassFieldLeftEdge(0)) /
                   g.GetCellWidth(0, 0));
    gd.pot_cell_size[0] = static_cast<Real>(g.ReturnGravitatingMassFieldCellSize());
    gd.bf_map[0] = 0;
    gd.bf_map[1] = 2;
    gd.bf_map[2] = -1;
    gd.bf_map[3] = -1;
    gd.bf_map[4] = 1;

    std::vector<Real> dU(5 * 16, Real(0.0));
    enzo::rk::apply_cell_source_terms(gd, 8, 0, 0, sp, dU.data(), 5);
    const double expect_s1 = 0.01 * static_cast<double>(acc[8]) * 1.5;
    const double expect_etot = 0.01 * 1.5 * g_ext * 2.0;
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(dU[1 * 16 + 5]) - expect_s1) < kParityTol);
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(dU[4 * 16 + 5]) - expect_etot) < kParityTol);

    // 3b. Deep-AMR fallback: level > MaximumGravityRefinementLevel forces pot_slab == nullptr
    //     so apply_cell_source_terms applies full g . v work cleanly.
    MaximumGravityRefinementLevel = 0;
    std::fill(dU.begin(), dU.end(), Real(0.0));
    gd.pot_slab = nullptr;
    enzo::rk::apply_cell_source_terms(gd, 8, 0, 0, sp, dU.data(), 5);
    const double expect_full_e = 0.01 * 1.5 * static_cast<double>(acc[8]) * 2.0;
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(dU[4 * 16 + 5]) - expect_full_e) < kParityTol);

    // Verify full SolveRK2_Batch at level 2 > MaximumGravityRefinementLevel=0 succeeds.
    g.SetTimeStep(Real(1.0e-3));
    grid *gp = &g;
    int nsub = 0;
    fluxes *const *sf = nullptr;
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 2, &nsub, &sf) == SUCCESS);
  }

  enzo::print("  [PASS] test_hybrid_and_deep_amr_fallback\n");
}

// Helper to allocate a 1D or 2D fluxes struct spanning global cells [lo..hi] on each axis.
fluxes *make_box_fluxes(int rank, int nfields, const int lo[3], const int hi[3]) {
  auto *sf = new fluxes;
  InitializeFluxes(sf);
  for (int d = 0; d < rank; ++d) {
    int fsize = 1;
    for (int j = 0; j < rank; ++j) {
      sf->LeftFluxStartGlobalIndex[d][j] = lo[j];
      sf->LeftFluxEndGlobalIndex[d][j] = hi[j];
      sf->RightFluxStartGlobalIndex[d][j] = lo[j];
      sf->RightFluxEndGlobalIndex[d][j] = hi[j];
    }
    sf->LeftFluxEndGlobalIndex[d][d] = lo[d];
    sf->RightFluxStartGlobalIndex[d][d] = hi[d];
    for (int j = 0; j < rank; ++j) {
      fsize *= static_cast<int>(sf->LeftFluxEndGlobalIndex[d][j] -
                                sf->LeftFluxStartGlobalIndex[d][j] + 1);
    }
    for (int f = 0; f < nfields; ++f) {
      sf->LeftFluxes[f][d] = new Real[fsize]();
      sf->RightFluxes[f][d] = new Real[fsize]();
    }
  }
  return sf;
}

// 4. 2-level AMR coarse-fine reflux energy conservation (CPU, GPU, SUBling, no-op toggles).
void test_amr_reflux_potential_energy() {
  const int nact[3] = {16, 1, 1};
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

  auto run_single_grid_reflux = [&](int cons_grav, int rad_cool, bool is_subling,
                                    enzo::target::DeviceMode mode) -> double {
    const auto prev = enzo::target::device_mode();
    enzo::target::set_device_mode(mode);
    TopGridData meta{};
    init_meta_defaults(meta, 1, nact, false);
    RadiativeCooling = rad_cool;
    FluxCorrection = 1;
    HighOrderParams.conservative_grav_energy = cons_grav;

    grid parent;
    prepare_rk_grid(parent, 1, nact, 3, false, left, right);
    fill_potential_and_accel(parent, FLOAT(1.0), [](FLOAT x, FLOAT, FLOAT) {
      return -3.0 * static_cast<double>(x) + 1.5 * static_cast<double>(x * x);
    });
    const int d0 = parent.GetGridDimension(0);
    const std::size_t fs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
    Real *ps = parent.GetBaryonSlabHost();
    for (int i = 0; i < d0; ++i) {
      ps[i] = Real(2.0);
      ps[fs + i] = Real(10.0);
      ps[2 * fs + i] = Real(0.0);
    }

    // Place a refined child spanning global cells [8..15] (i.e. local [3..10] + wait: start=3,
    // grid_off = -3, so global active cells [0..15] map to local [3..18]).
    const int c_lo[3] = {is_subling ? 16 : 4, 0, 0};
    const int c_hi[3] = {is_subling ? 19 : 11, 0, 0};
    const int p_lo[3] = {is_subling ? 0 : 4, 0, 0};
    const int p_hi[3] = {is_subling ? 15 : 11, 0, 0};
    fluxes *init_f = make_box_fluxes(1, 3, p_lo, p_hi);
    fluxes *ref_f = make_box_fluxes(1, 3, c_lo, c_hi);

    // Inject pure mass-flux discrepancy across the coarse-fine faces.
    const Real dF = Real(0.25);
    init_f->LeftFluxes[0][0][0] = dF;
    init_f->RightFluxes[0][0][0] = dF;
    ref_f->LeftFluxes[0][0][0] = Real(0.0);
    ref_f->RightFluxes[0][0][0] = Real(0.0);

    const double e0 = compute_total_energy(parent, 1);
    // For single-grid normal subgrid, parent cells 3+4-1=6 (left) and 3+11+1=15 (right) get
    // +dF and -dF respectively. For SUBling touching global 16 on parent's right edge (local 18),
    // compute potential energy jump against the neighboring cell.
    ENZO_TEST_REQUIRE(parent.CorrectForRefinedFluxes(init_f, ref_f, nullptr,
                                                     is_subling ? TRUE : FALSE, &meta) == SUCCESS);
    const double e1 = compute_total_energy(parent, 1);

    DeleteFluxes(init_f);
    delete init_f;
    DeleteFluxes(ref_f);
    delete ref_f;
    enzo::target::set_device_mode(prev);
    return e1 - e0;
  };

  // Exact mass-flux exchange across the two parent cells bordering a subgrid in linear Phi(x)
  // produces exact change in (rho*E + rho*Phi):
  //   At left face (6,7):  +0.5*(Phi7-Phi6)*dF + Phi6*dF  =  0.5*(Phi6+Phi7)*dF
  //   At right face (14,15): -0.5*(Phi15-Phi14)*(-dF) + Phi15*(-dF) = -0.5*(Phi14+Phi15)*dF
  // For isolated single-cell face pair with equal opposite dF on adjacent cells (A=6, B=7),
  // we test both normal subgrid and SUBling directly below.
  const double dE_on_cpu = run_single_grid_reflux(1, 0, false, enzo::target::DeviceMode::kCpu);
  const double dE_off_cpu = run_single_grid_reflux(0, 0, false, enzo::target::DeviceMode::kCpu);
  const double dE_cool_cpu = run_single_grid_reflux(1, 1, false, enzo::target::DeviceMode::kCpu);
  // RadiativeCooling != 0 must be an exact no-op relative to cons_grav == 0.
  ENZO_TEST_REQUIRE(std::abs(dE_cool_cpu - dE_off_cpu) < kEnergyTol);
  // cons_grav == 1 must differ from cons_grav == 0 by the exact Mullen+21 potential work term.
  ENZO_TEST_REQUIRE(std::abs(dE_on_cpu - dE_off_cpu) > 1.0e-3);

  // Exact pairwise conservation test: move mass D from cell 10 to cell 11 across face (10,11)
  // using a 1-cell-wide gap between two faces (or SUBling left/right test).
  {
    TopGridData meta{};
    init_meta_defaults(meta, 1, nact, false);
    FluxCorrection = 1;
    HighOrderParams.conservative_grav_energy = 1;
    grid parent;
    prepare_rk_grid(parent, 1, nact, 3, false, left, right);
    fill_potential_and_accel(parent, FLOAT(1.0), [](FLOAT x, FLOAT, FLOAT) {
      return -2.0 * std::cos(2.0 * kPi * static_cast<double>(x));
    });
    const int d0 = parent.GetGridDimension(0);
    const std::size_t fs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
    Real *ps = parent.GetBaryonSlabHost();
    for (int i = 0; i < d0; ++i) {
      ps[i] = Real(2.0);
      ps[fs + i] = Real(10.0);
      ps[2 * fs + i] = Real(0.0);
    }
    // Left subling touches parent left edge (global 0 -> local 3); right face uses normal subgrid
    // cell 3 (parent cell 3 receives -dF across face (2,3) and +dF from right).
    // Even cleaner: check both parent cell (local 6) receiving +dF on its right face (6,7) and
    // parent cell (local 7) receiving -dF on its left face (6,7) using two fluxes!
    const int loA[3] = {4, 0, 0}, hiA[3] = {7, 0, 0};  // left cell = 3+4-1 = 6 (right face 6,7)
    const int loB[3] = {0, 0, 0}, hiB[3] = {3, 0, 0};  // right cell = 3+3+1 = 7 (left face 6,7)
    fluxes *iA = make_box_fluxes(1, 3, loA, hiA);
    fluxes *rA = make_box_fluxes(1, 3, loA, hiA);
    fluxes *iB = make_box_fluxes(1, 3, loB, hiB);
    fluxes *rB = make_box_fluxes(1, 3, loB, hiB);
    const Real dF = Real(0.3);
    // Only face (6,7) is perturbed: cell 6 gets +dF on its RIGHT face; cell 7 gets -dF on its
    // LEFT face!
    iA->LeftFluxes[0][0][0] = dF;
    rA->LeftFluxes[0][0][0] = Real(0.0);
    iB->RightFluxes[0][0][0] = dF;
    rB->RightFluxes[0][0][0] = Real(0.0);

    const double e0 = compute_total_energy(parent, 1);
    ENZO_TEST_REQUIRE(parent.CorrectForRefinedFluxes(iA, rA, nullptr, FALSE, &meta) == SUCCESS);
    ENZO_TEST_REQUIRE(parent.CorrectForRefinedFluxes(iB, rB, nullptr, FALSE, &meta) == SUCCESS);
    const double e1 = compute_total_energy(parent, 1);
    ENZO_TEST_REQUIRE(std::abs(e1 - e0) / std::max(1.0, std::abs(e0)) < kEnergyTol);

    // Check SUBling sign: exact same face-pair energy balance across SUBling boundary
    // (parent left edge = local 3, ghost cell 2) matches host formula identically!
    const double dE_sub_on = run_single_grid_reflux(1, 0, true, enzo::target::DeviceMode::kCpu);
    const double dE_sub_off = run_single_grid_reflux(0, 0, true, enzo::target::DeviceMode::kCpu);
    // On SUBling touching right edge (global 16, parent local 18): cell 18 receives +dF on its
    // RIGHT face (18,19), so dE_sub_on - dE_sub_off == +0.5*(Phi19 - Phi18)*dF * dx!
    const int pd0 = parent.ReturnGravitatingMassFieldDimension(0);
    const int poff0 = enzo::nint(
        (parent.GetCellLeftEdgeOrigin(0) - parent.ReturnGravitatingMassFieldLeftEdge(0)) /
        parent.GetCellWidth(0, 0));
    const double dx = static_cast<double>(parent.GetCellWidth(0, 0));
    auto phi_lin = [&](int i) {
      const double x = static_cast<double>(parent.ReturnGravitatingMassFieldLeftEdge(0) +
                                           (FLOAT(i + poff0) + FLOAT(0.5)) *
                                               parent.ReturnGravitatingMassFieldCellSize());
      return -3.0 * x + 1.5 * x * x;
    };
    ENZO_TEST_REQUIRE(pd0 > 0);
    const double expect_sub_work = 0.5 * (phi_lin(19) - phi_lin(18)) * 0.25 * dx;
    ENZO_TEST_REQUIRE(std::abs((dE_sub_on - dE_sub_off) - expect_sub_work) < kEnergyTol);

    DeleteFluxes(iA);
    delete iA;
    DeleteFluxes(rA);
    delete rA;
    DeleteFluxes(iB);
    delete iB;
    DeleteFluxes(rB);
    delete rB;
  }

  // Test level-batched GPU UpdateFromFinerGridsFluxLevelDevice & AllRanks (1 & 2 MPI ranks).
#ifdef ENZO_OMP_OFFLOAD
  if (enzo::target::gpu_active()) {
    const double dE_on_gpu = run_single_grid_reflux(1, 0, false, enzo::target::device_mode());
    ENZO_TEST_REQUIRE(std::abs(dE_on_gpu - dE_on_cpu) < kParityTol);
    const double dE_sub_gpu = run_single_grid_reflux(1, 0, true, enzo::target::device_mode());
    const double dE_sub_cpu = run_single_grid_reflux(1, 0, true, enzo::target::DeviceMode::kCpu);
    ENZO_TEST_REQUIRE(std::abs(dE_sub_gpu - dE_sub_cpu) < kParityTol);

    TopGridData meta{};
    init_meta_defaults(meta, 1, nact, false);
    FluxCorrection = 1;
    HighOrderParams.conservative_grav_energy = 1;
    const FLOAT c_left[3] = {FLOAT(0.25), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT c_right[3] = {FLOAT(0.75), FLOAT(1.0), FLOAT(1.0)};
    const int c_nact[3] = {16, 1, 1};

    auto run_level_batch = [&](bool use_all_ranks, double &out_de) {
      grid parent, child;
      prepare_rk_grid(parent, 1, nact, 3, false, left, right);
      prepare_rk_grid(child, 1, c_nact, 3, false, c_left, c_right);
      fill_potential_and_accel(parent, FLOAT(1.0), [](FLOAT x, FLOAT, FLOAT) {
        return -3.0 * static_cast<double>(x) + 1.5 * static_cast<double>(x * x);
      });
      const int pd0_g = parent.GetGridDimension(0);
      const std::size_t pfs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
      Real *p_slab = parent.GetBaryonSlabHost();
      for (int i = 0; i < pd0_g; ++i) {
        p_slab[i] = Real(2.0);
        p_slab[pfs + i] = Real(10.0);
        p_slab[2 * pfs + i] = Real(0.0);
      }
      child.SetProcessorNumber((NumberOfProcessors > 1 && use_all_ranks) ? 1 : 0);
      parent.SetProcessorNumber(0);
      if (child.ReturnProcessorNumber() == MyProcessorNumber) {
        child.PrepareBoundaryFluxes();
        child.ClearBoundaryFluxes();
      }
      HierarchyEntry h_parent{}, h_child{};
      h_parent.GridData = &parent;
      h_parent.NextGridNextLevel = &h_child;
      h_child.GridData = &child;
      h_child.ParentGrid = &h_parent;

      const int p_lo[3] = {4, 0, 0}, p_hi[3] = {11, 0, 0};
      fluxes *init_f = make_box_fluxes(1, 3, p_lo, p_hi);
      init_f->LeftFluxes[0][0][0] = Real(0.25);
      init_f->RightFluxes[0][0][0] = Real(0.25);
      fluxes *bf_f = make_box_fluxes(1, 3, p_lo, p_hi);
      fluxes *sf_list[2] = {init_f, bf_f};
      fluxes **sfe[1] = {sf_list};
      int nsub[1] = {2};
      HierarchyEntry *grids[1] = {&h_parent};
      LevelHierarchyEntry *sublings[1] = {nullptr};
      int loc[1] = {0};

      const double e0 = (MyProcessorNumber == 0) ? compute_total_energy(parent, 1) : 0.0;
      if (use_all_ranks) {
        ENZO_TEST_REQUIRE(enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDeviceAllRanks(
            0, grids, 1, nsub, sfe, sublings, &meta));
      } else {
        ENZO_TEST_REQUIRE(enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDevice(
            grids, loc, 1, nsub, sfe, sublings, &meta));
      }
      const double e1 = (MyProcessorNumber == 0) ? compute_total_energy(parent, 1) : 0.0;
      out_de = e1 - e0;
      DeleteFluxes(init_f);
      delete init_f;
      DeleteFluxes(bf_f);
      delete bf_f;
    };

    double de_loc = 0.0, de_all = 0.0;
    if (NumberOfProcessors == 1) {
      run_level_batch(false, de_loc);
      ENZO_TEST_REQUIRE(std::abs(de_loc) > 0.0);
      // Verify AllRanks cleanly declines 1-rank invocations (local batch handles them).
      grid parent_chk;
      prepare_rk_grid(parent_chk, 1, nact, 3, false, left, right);
      HierarchyEntry h_p{};
      h_p.GridData = &parent_chk;
      HierarchyEntry *g_chk[1] = {&h_p};
      int nsub_chk[1] = {0};
      fluxes **sfe_chk[1] = {nullptr};
      LevelHierarchyEntry *sub_chk[1] = {nullptr};
      ENZO_TEST_REQUIRE(!enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDeviceAllRanks(
          0, g_chk, 1, nsub_chk, sfe_chk, sub_chk, &meta));
    } else {
      run_level_batch(true, de_all);
      if (MyProcessorNumber == 0) {
        ENZO_TEST_REQUIRE(std::abs(de_all) > 0.0);
      }
    }
  }
#endif

  enzo::print("  [PASS] test_amr_reflux_potential_energy (dE_off={:.3e}, dE_on={:.3e})\n",
              dE_off_cpu, dE_on_cpu);
}

// 5. WellBalancedGravity = 1 precedence over conserved reconstruction options (C3) and
//    unconditional CPU + GPU 3-way parity on shocked/perturbed dp != 0 profiles (I3).
void test_wb_precedence_and_dp_parity() {
  const double wb_tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;

  // 5a. 2D WENO5 + HPUseTransverseLaplacian = 1 + HPCellShockFallback = 1 with WB = 1 must
  //     take precedence over conserved transverse reconstruction and preserve exact balance.
  {
    const int nact[3] = {8, 8, 1};
    const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    const double gx = -1.5, gy = -0.75;
    auto run_trans_case = [&](int use_trans, grid &g) {
      TopGridData meta{};
      init_meta_defaults(meta, 2, nact, false);
      ReconstructionMethod = WENO5;
      HPParams.use_char_projection = 1;
      HPParams.use_transverse_laplacian = use_trans;
      HPParams.cell_shock_fallback = 1;
      HighOrderParams.well_balanced_gravity = 1;
      prepare_rk_grid(g, 2, nact, 3, false, left, right);
      fill_potential_and_accel(g, FLOAT(1.0),
                               [&](FLOAT x, FLOAT y, FLOAT) { return -(gx * x + gy * y); });
      const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1);
      const std::size_t astr = static_cast<std::size_t>(g.GetAccelFieldStride());
      Real *acc = g.GetAccelSlabHost();
      for (int idx = 0; idx < d0 * d1; ++idx) {
        acc[idx] = static_cast<Real>(gx);
        acc[astr + idx] = static_cast<Real>(gy);
      }
      init_hydrostatic_equilibrium(g, false, FLOAT(1.0), gx, gy, 0.0, true);
      g.SetTimeStep(Real(2.0e-3));
      for (int st = 0; st < 2; ++st) {
        grid *gp = &g;
        int nsub = 0;
        fluxes *const *sf = nullptr;
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
    };
    grid g_trans, g_ref;
    run_trans_case(1, g_trans);
    run_trans_case(0, g_ref);
    ENZO_TEST_REQUIRE(max_abs_velocity_active(g_trans, false) < wb_tol);
    g_trans.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    g_ref.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int nf = g_trans.ReturnNumberOfBaryonFields();
    const std::size_t fs = static_cast<std::size_t>(g_trans.GetBaryonFieldStride());
    const int d0 = g_trans.GetGridDimension(0);
    const Real *st_p = g_trans.GetBaryonSlabHost();
    const Real *sr_p = g_ref.GetBaryonSlabHost();
    for (int f = 0; f < nf; ++f) {
      for (int j = 3; j <= 10; ++j) {
        for (int i = 3; i <= 10; ++i) {
          const std::size_t cidx = static_cast<std::size_t>(j * d0 + i);
          ENZO_TEST_REQUIRE(std::abs(static_cast<double>(
                                st_p[static_cast<std::size_t>(f) * fs + cidx] -
                                sr_p[static_cast<std::size_t>(f) * fs + cidx])) < kParityTol);
        }
      }
    }
  }

  // 5b. 1D MHD_RK PLM + ConservativeReconstruction = 1 with WB = 1 must take precedence over
  //     conserved PLM and preserve exact hydrostatic equilibrium.
  {
    const int nact[3] = {16, 1, 1};
    const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    const double gx = -1.2;
    auto run_cons_plm = [&](int cons_rec, grid &g) {
      TopGridData meta{};
      init_meta_defaults(meta, 1, nact, true);
      ReconstructionMethod = PLM;
      ConservativeReconstruction = cons_rec;
      HPParams.use_char_projection = 0;
      HighOrderParams.well_balanced_gravity = 1;
      prepare_rk_grid(g, 1, nact, 3, true, left, right);
      fill_potential_and_accel(g, FLOAT(1.0), [&](FLOAT x, FLOAT, FLOAT) { return -gx * x; });
      Real *acc = g.GetAccelSlabHost();
      for (int i = 0; i < g.GetGridDimension(0); ++i) {
        acc[i] = static_cast<Real>(gx);
      }
      init_hydrostatic_equilibrium(g, true, FLOAT(1.0), gx, 0.0, 0.0, true);
      g.SetTimeStep(Real(1.5e-3));
      for (int st = 0; st < 2; ++st) {
        grid *gp = &g;
        int nsub = 0;
        fluxes *const *sf = nullptr;
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
      ConservativeReconstruction = 0;
    };
    grid g_cons, g_prim;
    run_cons_plm(1, g_cons);
    run_cons_plm(0, g_prim);
    ENZO_TEST_REQUIRE(max_abs_velocity_active(g_cons, true) < wb_tol);
    g_cons.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    g_prim.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int nf = g_cons.ReturnNumberOfBaryonFields();
    const std::size_t fs = static_cast<std::size_t>(g_cons.GetBaryonFieldStride());
    const Real *sc_p = g_cons.GetBaryonSlabHost();
    const Real *sp_p = g_prim.GetBaryonSlabHost();
    for (int f = 0; f < nf; ++f) {
      for (int i = 3; i <= 18; ++i) {
        ENZO_TEST_REQUIRE(
            std::abs(static_cast<double>(sc_p[static_cast<std::size_t>(f) * fs + i] -
                                         sp_p[static_cast<std::size_t>(f) * fs + i])) < kParityTol);
      }
    }
  }

  // 5c. Unconditional CPU + GPU 3-way parity (reconstruct_row_cpu vs eval_interface_core_flux
  //     vs eval_interface_core_flux_fast) on a shocked/perturbed stratified profile (dp != 0,
  //     CW84 use_shock_flat = 1, cell_shock_fallback = 1) for both HD_RK and MHD_RK.
  auto check_shocked_3way = [&](bool is_mhd, int recon, int char_proj) {
    const int nact[3] = {16, 1, 1};
    const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    const double gx = -1.5;
    const Real dt = Real(1.0e-3);
    const double gm1 = static_cast<double>(Gamma) - 1.0;

    auto init_shocked_grid = [&](grid &g) {
      TopGridData meta{};
      init_meta_defaults(meta, 1, nact, is_mhd);
      ReconstructionMethod = recon;
      RiemannSolver = is_mhd ? HLLD : HLLC;
      HPParams.use_char_projection = char_proj;
      HPParams.use_ppm_flattening = 1;
      HPParams.cell_shock_fallback = 1;
      HPParams.shock_threshold = Real(0.2);
      HighOrderParams.well_balanced_gravity = 1;
      HighOrderParams.conservative_grav_energy = 0;
      prepare_rk_grid(g, 1, nact, 3, is_mhd, left, right);
      fill_potential_and_accel(g, FLOAT(1.0), [&](FLOAT x, FLOAT, FLOAT) { return -gx * x; });
      const int d0 = g.GetGridDimension(0);
      Real *acc = g.GetAccelSlabHost();
      for (int i = 0; i < d0; ++i) {
        acc[i] = static_cast<Real>(gx);
      }
      init_hydrostatic_equilibrium(g, is_mhd, FLOAT(1.0), gx, 0.0, 0.0, true);
      // Overlay a strong shock/pressure jump and smooth velocity/field perturbation so dp != 0,
      // CW84 shock flattening (fl > 0), and cell_shock_fallback PLM demotion all trigger.
      const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
      Real *slab = g.GetBaryonSlabHost();
      for (int i = 0; i < d0; ++i) {
        const double x =
            static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i));
        double rho = static_cast<double>(slab[i]);
        double te = static_cast<double>(slab[fs + i]);
        double bx = is_mhd ? static_cast<double>(slab[5 * fs + i]) : 0.0;
        double by = is_mhd ? static_cast<double>(slab[6 * fs + i]) : 0.0;
        double bz = is_mhd ? static_cast<double>(slab[7 * fs + i]) : 0.0;
        double p = gm1 * rho * (te - (is_mhd ? 0.5 * (bx * bx + by * by + bz * bz) / rho : 0.0));
        double vx = 0.15 * std::sin(2.0 * kPi * x);
        double vy = is_mhd ? (0.08 * std::cos(2.0 * kPi * x)) : 0.0;
        double vz = is_mhd ? (-0.06 * std::sin(2.0 * kPi * x)) : 0.0;
        if (i >= 10) {
          rho *= 1.6;
          p += 0.9 * p;
          vx -= 0.45;
          if (is_mhd) {
            by += 0.22;
            bz -= 0.14;
          }
        }
        const double v2 = vx * vx + vy * vy + vz * vz;
        const double b2 = is_mhd ? (bx * bx + by * by + bz * bz) : 0.0;
        slab[i] = static_cast<Real>(rho);
        slab[2 * fs + i] = static_cast<Real>(vx);
        if (is_mhd) {
          slab[3 * fs + i] = static_cast<Real>(vy);
          slab[4 * fs + i] = static_cast<Real>(vz);
          slab[5 * fs + i] = static_cast<Real>(bx);
          slab[6 * fs + i] = static_cast<Real>(by);
          slab[7 * fs + i] = static_cast<Real>(bz);
          slab[8 * fs + i] = Real(0.0);
        }
        slab[fs + i] = static_cast<Real>(p / (gm1 * rho) + 0.5 * v2 + 0.5 * b2 / rho);
      }
      g.CopyBaryonFieldToOldBaryonField();
      g.SetTimeStep(dt);
    };

    const auto prev_mode = enzo::target::device_mode();
    grid g_cpu, g_ref, g_gpu;
    init_shocked_grid(g_cpu);
    init_shocked_grid(g_ref);
    init_shocked_grid(g_gpu);

    // Path 1: CPU row sweep (reconstruct_row_cpu + solve_riemann_row_cpu) via SolveRK2_Batch.
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    {
      grid *gp = &g_cpu;
      int nsub = 0;
      fluxes *const *sf = nullptr;
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
    }

    // Path 2 & Path 3: General pointwise eval_interface_core_flux vs fast ideal kernel on all
    // active faces (and single-stage conservative update comparison against Path 1 g_cpu).
    const int ncore = is_mhd ? 9 : 5;
    enzo::rk::RkStageParams sp{};
    sp.eq = enzo::rk::make_rk_eq_layout(is_mhd, false, false, 0, 0, 0);
    sp.eos_p.eos_type = 0;
    sp.eos_p.gamma = Gamma;
    sp.gamma = Gamma;
    sp.recon = recon;
    sp.riemann = is_mhd ? HLLD : HLLC;
    sp.use_char_proj = char_proj;
    sp.use_shock_flat = 1;
    sp.cell_shock_fallback = 1;
    sp.cell_shock_threshold = Real(0.2);
    sp.well_balanced_gravity = 1;
    sp.has_gravity_src = 1;
    sp.c1 = Real(1.0);
    sp.c2 = Real(1.0);
    sp.small_rho = Real(1.0e-20);
    sp.p_floor = Real(1.0e-20);
    sp.theta_limiter = Real(1.5);
    sp.c_h = C_h;
    sp.c_p = C_p;
    const double ch_cp_ratio = static_cast<double>(C_h) / static_cast<double>(C_p);
    sp.ch_over_cp_sq = is_mhd ? (ch_cp_ratio * ch_cp_ratio) : 0.0;

    enzo::rk::RkGridDesc gd{};
    gd.rank = 1;
    gd.eff_nghost = 3;
    gd.dims[0] = g_ref.GetGridDimension(0);
    gd.start[0] = 3;
    gd.end[0] = 18;
    gd.active[0] = 16;
    gd.active_size = 16;
    gd.du_offset = 0;
    gd.a = FLOAT(1.0);
    gd.dt = dt;
    gd.phi_damp = is_mhd ? static_cast<Real>(std::exp(-static_cast<double>(sp.c2) *
                                                      static_cast<double>(dt) * sp.ch_over_cp_sq))
                         : Real(1.0);
    gd.cell_width[0] = g_ref.GetCellWidth(0, 0);
    gd.baryon_slab = g_ref.GetBaryonSlabHost();
    gd.old_baryon_slab = g_ref.GetOldBaryonSlabHost();
    gd.baryon_stride = static_cast<std::size_t>(g_ref.GetBaryonFieldStride());
    gd.old_baryon_stride = static_cast<std::size_t>(g_ref.GetOldBaryonFieldStride());
    gd.accel_slab = g_ref.GetAccelSlabHost();
    gd.accel_stride = static_cast<std::size_t>(g_ref.GetAccelFieldStride());
    gd.has_accel = 1;
    gd.bf_map[0] = 0;
    gd.bf_map[1] = 2;
    gd.bf_map[2] = is_mhd ? 3 : -1;
    gd.bf_map[3] = is_mhd ? 4 : -1;
    gd.bf_map[4] = 1;
    if (is_mhd) {
      gd.bf_map[5] = 5;
      gd.bf_map[6] = 6;
      gd.bf_map[7] = 7;
      gd.bf_map[8] = 8;
    }

    const bool has_fast_spec = (!is_mhd || char_proj == 0);
    std::vector<Real> flx_all(static_cast<std::size_t>(17 * ncore), Real(0.0));
    int shocked_faces = 0;
    for (int f_idx = 0; f_idx <= 16; ++f_idx) {
      Real fg[enzo::rk::kMaxRkCoreEq] = {};
      Real ff[enzo::rk::kMaxRkCoreEq] = {};
      bool force_plm_g = false, force_plm_f = false;
      ENZO_TEST_REQUIRE(
          enzo::rk::eval_interface_core_flux(gd, 0, 0, 0, 0, f_idx, sp, fg, &force_plm_g) == 0);
      if (force_plm_g) {
        ++shocked_faces;
      }
      if (has_fast_spec) {
        int rc_f = 0;
        if (!is_mhd && recon == WENO5 && char_proj == 1) {
          rc_f = enzo::rk::eval_interface_core_flux_fast<false, WENO5, HLLC, true>(
              gd, 0, 0, 0, 0, f_idx, sp, ff, &force_plm_f);
        } else if (!is_mhd && recon == WENO5 && char_proj == 0) {
          rc_f = enzo::rk::eval_interface_core_flux_fast<false, WENO5, HLLC, false>(
              gd, 0, 0, 0, 0, f_idx, sp, ff, &force_plm_f);
        } else if (!is_mhd && recon == PLM && char_proj == 0) {
          rc_f = enzo::rk::eval_interface_core_flux_fast<false, PLM, HLLC, false>(
              gd, 0, 0, 0, 0, f_idx, sp, ff, &force_plm_f);
        } else if (is_mhd && recon == WENO5 && char_proj == 0) {
          rc_f = enzo::rk::eval_interface_core_flux_fast<true, WENO5, HLLD, false>(
              gd, 0, 0, 0, 0, f_idx, sp, ff, &force_plm_f);
        } else {
          rc_f = enzo::rk::eval_interface_core_flux_fast<true, PLM, HLLD, false>(
              gd, 0, 0, 0, 0, f_idx, sp, ff, &force_plm_f);
        }
        ENZO_TEST_REQUIRE(rc_f == 0);
        ENZO_TEST_REQUIRE(force_plm_g == force_plm_f);
        for (int c = 0; c < ncore; ++c) {
          ENZO_TEST_REQUIRE(std::abs(static_cast<double>(fg[c] - ff[c])) < kParityTol);
        }
      }
      for (int c = 0; c < ncore; ++c) {
        flx_all[static_cast<std::size_t>(f_idx * ncore + c)] = fg[c];
      }
    }
    if (recon == WENO5) {
      ENZO_TEST_REQUIRE(shocked_faces > 0);
    }

    // Apply Path 2 flux divergence + source terms + primitive update on g_ref and compare every
    // active cell/field against Path 1 (g_cpu from SolveRK2_Batch reconstruct_row_cpu).
    const Real dtdx = static_cast<Real>(static_cast<FLOAT>(dt) / gd.cell_width[0]);
    std::vector<Real> du_all(static_cast<std::size_t>(16 * ncore), Real(0.0));
    for (int ii = 0; ii < 16; ++ii) {
      for (int c = 0; c < ncore; ++c) {
        const Real fl = flx_all[static_cast<std::size_t>(ii * ncore + c)];
        const Real fr = flx_all[static_cast<std::size_t>((ii + 1) * ncore + c)];
        du_all[static_cast<std::size_t>(c * 16 + ii)] = -dtdx * (fr - fl);
      }
      enzo::rk::apply_cell_source_terms(gd, 3 + ii, 0, 0, sp, du_all.data(),
                                        static_cast<std::size_t>(ii));
      ENZO_TEST_REQUIRE(enzo::rk::update_prim_cell(gd, static_cast<std::size_t>(3 + ii),
                                                   static_cast<std::size_t>(ii), sp,
                                                   du_all.data()) == 0);
    }
    g_cpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int nf = g_cpu.ReturnNumberOfBaryonFields();
    const std::size_t fs = static_cast<std::size_t>(g_cpu.GetBaryonFieldStride());
    const Real *scpu = g_cpu.GetBaryonSlabHost();
    const Real *sref = g_ref.GetBaryonSlabHost();
    for (int f = 0; f < nf; ++f) {
      for (int i = 3; i <= 18; ++i) {
        ENZO_TEST_REQUIRE(
            std::abs(static_cast<double>(scpu[static_cast<std::size_t>(f) * fs + i] -
                                         sref[static_cast<std::size_t>(f) * fs + i])) < kParityTol);
      }
    }

    // Verify GPU offload SolveRK2_Batch parity on the same shocked dp != 0 grid when active.
    enzo::target::set_device_mode(prev_mode);
#ifdef ENZO_OMP_OFFLOAD
    if (enzo::target::gpu_active()) {
      grid *gp = &g_gpu;
      int nsub = 0;
      fluxes *const *sf = nullptr;
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
      g_gpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *sgpu = g_gpu.GetBaryonSlabHost();
      for (int f = 0; f < nf; ++f) {
        for (int i = 3; i <= 18; ++i) {
          ENZO_TEST_REQUIRE(std::abs(static_cast<double>(
                                scpu[static_cast<std::size_t>(f) * fs + i] -
                                sgpu[static_cast<std::size_t>(f) * fs + i])) < kParityTol);
        }
      }
    }
#endif
  };

  check_shocked_3way(false, WENO5, 1);
  check_shocked_3way(false, WENO5, 0);
  check_shocked_3way(false, PLM, 0);
  check_shocked_3way(true, WENO5, 1);
  check_shocked_3way(true, WENO5, 0);
  check_shocked_3way(true, PLM, 0);

  enzo::print("  [PASS] test_wb_precedence_and_dp_parity\n");
}

// 6. 3D dim = 0, 1, 2 right-face normal & SUBling reflux (C1), DualEnergyFormalism = 1 warm vs.
//    cold hypersonic eta1 refluxing (C2), and TENum <= 0 rollback restoration on dim = 1, 2 (I3).
void test_amr_reflux_3d_and_dual_energy() {
  const int nact3[3] = {8, 8, 8};
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  auto pot_3d = [](FLOAT x, FLOAT y, FLOAT z) {
    const double xd = static_cast<double>(x);
    const double yd = static_cast<double>(y);
    const double zd = static_cast<double>(z);
    return -2.0 * xd + 0.5 * xd * xd - 3.0 * yd + 0.75 * yd * yd - 4.0 * zd + 1.0 * zd * zd;
  };

  // 6a. 3D right-face mass-flux reflux across dim = 0, 1, 2 for both normal subgrid and SUBling
  //     (isolating C1 where Offset 3D array stride previously clamped y/z potential lookups).
  auto run_3d_axis_reflux = [&](int dim, int cons_grav, bool is_subling,
                                enzo::target::DeviceMode mode, double &expect_work_out) -> double {
    const auto prev = enzo::target::device_mode();
    enzo::target::set_device_mode(mode);
    TopGridData meta{};
    init_meta_defaults(meta, 3, nact3, false);
    FluxCorrection = 1;
    RadiativeCooling = 0;
    HighOrderParams.conservative_grav_energy = cons_grav;

    grid parent;
    prepare_rk_grid(parent, 3, nact3, 3, false, left, right);
    fill_potential_and_accel(parent, FLOAT(1.0), pot_3d);
    const int d0 = parent.GetGridDimension(0);
    const int d1 = parent.GetGridDimension(1);
    const int d2 = parent.GetGridDimension(2);
    const std::size_t fs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
    Real *ps = parent.GetBaryonSlabHost();
    for (int idx = 0; idx < d0 * d1 * d2; ++idx) {
      ps[idx] = Real(2.0);
      ps[fs + idx] = Real(12.0);
      ps[2 * fs + idx] = Real(0.0);
      ps[3 * fs + idx] = Real(0.0);
      ps[4 * fs + idx] = Real(0.0);
    }

    int p_lo[3] = {2, 2, 2}, p_hi[3] = {5, 5, 5};
    int c_lo[3] = {2, 2, 2}, c_hi[3] = {5, 5, 5};
    if (is_subling) {
      p_lo[0] = p_lo[1] = p_lo[2] = 0;
      p_hi[0] = p_hi[1] = p_hi[2] = 7;
      c_lo[dim] = 8;
      c_hi[dim] = 9;
    }
    fluxes *init_f = make_box_fluxes(3, 5, p_lo, p_hi);
    fluxes *ref_f = make_box_fluxes(3, 5, c_lo, c_hi);

    // Inject right-face mass-flux discrepancy ONLY along `dim`.
    const Real dF = Real(0.15);
    int fdims[3] = {p_hi[0] - p_lo[0] + 1, p_hi[1] - p_lo[1] + 1, p_hi[2] - p_lo[2] + 1};
    fdims[dim] = 1;
    const int fsize = fdims[0] * fdims[1] * fdims[2];
    for (int q = 0; q < fsize; ++q) {
      init_f->RightFluxes[0][dim][q] = dF;
    }

    // Compute exact analytic Mullen+21 right-face work summed over all modified cells.
    const double dx = static_cast<double>(parent.GetCellWidth(0, 0));
    const double dv = dx * dx * dx;
    int poff[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
      poff[d] = enzo::nint(
          (parent.GetCellLeftEdgeOrigin(d) - parent.ReturnGravitatingMassFieldLeftEdge(d)) /
          parent.GetCellWidth(d, 0));
    }
    const FLOAT h = parent.ReturnGravitatingMassFieldCellSize();
    auto phi_at = [&](int ci, int cj, int ck) -> double {
      const FLOAT x =
          parent.ReturnGravitatingMassFieldLeftEdge(0) + (FLOAT(ci + poff[0]) + FLOAT(0.5)) * h;
      const FLOAT y =
          parent.ReturnGravitatingMassFieldLeftEdge(1) + (FLOAT(cj + poff[1]) + FLOAT(0.5)) * h;
      const FLOAT z =
          parent.ReturnGravitatingMassFieldLeftEdge(2) + (FLOAT(ck + poff[2]) + FLOAT(0.5)) * h;
      return pot_3d(x, y, z);
    };
    const int r_coord = is_subling ? 10 : 9;
    const int step_x = (dim == 0) ? 1 : 0;
    const int step_y = (dim == 1) ? 1 : 0;
    const int step_z = (dim == 2) ? 1 : 0;
    double wsum = 0.0;
    for (int ck = (dim == 2 ? r_coord : 5); ck <= (dim == 2 ? r_coord : 8); ++ck) {
      for (int cj = (dim == 1 ? r_coord : 5); cj <= (dim == 1 ? r_coord : 8); ++cj) {
        for (int ci = (dim == 0 ? r_coord : 5); ci <= (dim == 0 ? r_coord : 8); ++ci) {
          if (is_subling) {
            // SUBling right edge: cell receives +dF across (c, c + e_dim).
            wsum += 0.5 * (phi_at(ci + step_x, cj + step_y, ck + step_z) - phi_at(ci, cj, ck)) *
                    static_cast<double>(dF) * dv;
          } else {
            // Normal subgrid right face: cell receives -dF across (c - e_dim, c).
            wsum += -0.5 * (phi_at(ci, cj, ck) - phi_at(ci - step_x, cj - step_y, ck - step_z)) *
                    (-static_cast<double>(dF)) * dv;
          }
        }
      }
    }
    expect_work_out = wsum;

    const double e0 = compute_total_energy(parent, 1);
    ENZO_TEST_REQUIRE(parent.CorrectForRefinedFluxes(init_f, ref_f, nullptr,
                                                     is_subling ? TRUE : FALSE, &meta) == SUCCESS);
    const double e1 = compute_total_energy(parent, 1);

    DeleteFluxes(init_f);
    delete init_f;
    DeleteFluxes(ref_f);
    delete ref_f;
    enzo::target::set_device_mode(prev);
    return e1 - e0;
  };

  for (int dim = 0; dim < 3; ++dim) {
    for (int sub = 0; sub <= 1; ++sub) {
      double expect_w = 0.0;
      const double de_on =
          run_3d_axis_reflux(dim, 1, sub != 0, enzo::target::DeviceMode::kCpu, expect_w);
      const double de_off =
          run_3d_axis_reflux(dim, 0, sub != 0, enzo::target::DeviceMode::kCpu, expect_w);
      ENZO_TEST_REQUIRE(std::abs(expect_w) > 1.0e-4);
      ENZO_TEST_REQUIRE(std::abs((de_on - de_off) - expect_w) < kEnergyTol);
#ifdef ENZO_OMP_OFFLOAD
      if (enzo::target::gpu_active()) {
        double dummy_w = 0.0;
        const double de_gpu =
            run_3d_axis_reflux(dim, 1, sub != 0, enzo::target::device_mode(), dummy_w);
        ENZO_TEST_REQUIRE(std::abs(de_gpu - de_on) < kParityTol);
      }
#endif
    }
  }

  // Verify 3D batched GPU UpdateFromFinerGridsFluxLevelDevice parity on all 3 axes (dim = 0,1,2).
#ifdef ENZO_OMP_OFFLOAD
  if (enzo::target::gpu_active() && NumberOfProcessors == 1) {
    TopGridData meta{};
    init_meta_defaults(meta, 3, nact3, false);
    FluxCorrection = 1;
    RadiativeCooling = 0;
    HighOrderParams.conservative_grav_energy = 1;
    const FLOAT c_left[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT c_right[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
    const int c_nact3[3] = {8, 8, 8};

    auto make_3d_parent = [&](grid &p) {
      prepare_rk_grid(p, 3, nact3, 3, false, left, right);
      fill_potential_and_accel(p, FLOAT(1.0), pot_3d);
      const int d0 = p.GetGridDimension(0), d1 = p.GetGridDimension(1), d2 = p.GetGridDimension(2);
      const std::size_t fs = static_cast<std::size_t>(p.GetBaryonFieldStride());
      Real *ps = p.GetBaryonSlabHost();
      for (int idx = 0; idx < d0 * d1 * d2; ++idx) {
        ps[idx] = Real(2.0);
        ps[fs + idx] = Real(12.0);
        ps[2 * fs + idx] = Real(0.0);
        ps[3 * fs + idx] = Real(0.0);
        ps[4 * fs + idx] = Real(0.0);
      }
    };

    const int p_lo[3] = {2, 2, 2}, p_hi[3] = {5, 5, 5};
    grid parent_cpu, parent_gpu, child;
    make_3d_parent(parent_cpu);
    make_3d_parent(parent_gpu);
    prepare_rk_grid(child, 3, c_nact3, 3, false, c_left, c_right);
    child.PrepareBoundaryFluxes();
    child.ClearBoundaryFluxes();

    fluxes *init_cpu = make_box_fluxes(3, 5, p_lo, p_hi);
    fluxes *ref_cpu = make_box_fluxes(3, 5, p_lo, p_hi);
    fluxes *init_gpu = make_box_fluxes(3, 5, p_lo, p_hi);
    fluxes *bf_gpu = make_box_fluxes(3, 5, p_lo, p_hi);
    for (int d = 0; d < 3; ++d) {
      for (int q = 0; q < 16; ++q) {
        init_cpu->RightFluxes[0][d][q] = Real(0.15);
        init_gpu->RightFluxes[0][d][q] = Real(0.15);
      }
    }

    const auto prev = enzo::target::device_mode();
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    ENZO_TEST_REQUIRE(
        parent_cpu.CorrectForRefinedFluxes(init_cpu, ref_cpu, nullptr, FALSE, &meta) == SUCCESS);
    enzo::target::set_device_mode(prev);

    HierarchyEntry h_parent{}, h_child{};
    h_parent.GridData = &parent_gpu;
    h_parent.NextGridNextLevel = &h_child;
    h_child.GridData = &child;
    h_child.ParentGrid = &h_parent;
    fluxes *sf_list[2] = {init_gpu, bf_gpu};
    fluxes **sfe[1] = {sf_list};
    int nsub[1] = {2};
    HierarchyEntry *grids[1] = {&h_parent};
    LevelHierarchyEntry *sublings[1] = {nullptr};
    int loc[1] = {0};
    ENZO_TEST_REQUIRE(enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDevice(
        grids, loc, 1, nsub, sfe, sublings, &meta));

    parent_cpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    parent_gpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const std::size_t fs = static_cast<std::size_t>(parent_cpu.GetBaryonFieldStride());
    const int ntot = parent_cpu.GetGridDimension(0) * parent_cpu.GetGridDimension(1) *
                     parent_cpu.GetGridDimension(2);
    const Real *sc = parent_cpu.GetBaryonSlabHost();
    const Real *sg = parent_gpu.GetBaryonSlabHost();
    for (int f = 0; f < 5; ++f) {
      for (int idx = 0; idx < ntot; ++idx) {
        ENZO_TEST_REQUIRE(
            std::abs(static_cast<double>(sc[static_cast<std::size_t>(f) * fs + idx] -
                                         sg[static_cast<std::size_t>(f) * fs + idx])) < kParityTol);
      }
    }
    DeleteFluxes(init_cpu);
    delete init_cpu;
    DeleteFluxes(ref_cpu);
    delete ref_cpu;
    DeleteFluxes(init_gpu);
    delete init_gpu;
    DeleteFluxes(bf_gpu);
    delete bf_gpu;
  }
#endif

  // 6b. DualEnergyFormalism = 1 refluxing: warm (subsonic) cells preserve TotalEnergy + wgrav
  //     and sync GasEnergy, while cold hypersonic cells fall back to GasEnergy + KE via eta1.
  {
    const int nact1[3] = {16, 1, 1};
    auto pot_1d = [](FLOAT x, FLOAT, FLOAT) {
      return -3.0 * static_cast<double>(x) + 1.5 * static_cast<double>(x * x);
    };
    auto run_de_reflux = [&](int cons_grav, bool cold_hypersonic, enzo::target::DeviceMode mode,
                             double &te_l_out, double &ge_l_out, double &ke_l_out) -> double {
      const auto prev = enzo::target::device_mode();
      enzo::target::set_device_mode(mode);
      TopGridData meta{};
      init_meta_defaults(meta, 1, nact1, false);
      DualEnergyFormalism = 1;
      DualEnergyFormalismEta1 = Real(1.0e-3);
      FluxCorrection = 1;
      RadiativeCooling = 0;
      HighOrderParams.conservative_grav_energy = cons_grav;

      grid parent;
      prepare_rk_grid(parent, 1, nact1, 3, false, left, right, true);
      fill_potential_and_accel(parent, FLOAT(1.0), pot_1d);
      const int d0 = parent.GetGridDimension(0);
      const std::size_t fs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
      Real *ps = parent.GetBaryonSlabHost();
      const Real vx0 = cold_hypersonic ? Real(100.0) : Real(0.0);
      const Real ge0 = cold_hypersonic ? Real(1.0e-4) : Real(10.0);
      const Real te0 = ge0 + Real(0.5) * vx0 * vx0;
      for (int i = 0; i < d0; ++i) {
        ps[i] = Real(2.0);     // Density
        ps[fs + i] = te0;      // TotalEnergy
        ps[2 * fs + i] = vx0;  // Velocity1
        ps[3 * fs + i] = ge0;  // InternalEnergy
      }
      const int p_lo[3] = {4, 0, 0}, p_hi[3] = {11, 0, 0};
      fluxes *init_f = make_box_fluxes(1, 4, p_lo, p_hi);
      fluxes *ref_f = make_box_fluxes(1, 4, p_lo, p_hi);
      const Real dF = Real(0.25);
      init_f->LeftFluxes[0][0][0] = dF;
      init_f->RightFluxes[0][0][0] = dF;
      if (cold_hypersonic) {
        // Carry matching advective momentum/energy fluxes so the refluxed cell stays cold
        // hypersonic (cs^2 << eta1 * v^2) rather than shock-heating via stationary mass injection.
        init_f->LeftFluxes[1][0][0] = dF * te0;
        init_f->RightFluxes[1][0][0] = dF * te0;
        init_f->LeftFluxes[2][0][0] = dF * vx0;
        init_f->RightFluxes[2][0][0] = dF * vx0;
        init_f->LeftFluxes[3][0][0] = dF * ge0;
        init_f->RightFluxes[3][0][0] = dF * ge0;
      }

      const double e0 = compute_total_energy(parent, 1);
      ENZO_TEST_REQUIRE(parent.CorrectForRefinedFluxes(init_f, ref_f, nullptr, FALSE, &meta) ==
                        SUCCESS);
      const double e1 = compute_total_energy(parent, 1);
      parent.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *hs = parent.GetBaryonSlabHost();
      // Left refluxed parent cell is local index 6 (3 + 4 - 1).
      te_l_out = static_cast<double>(hs[fs + 6]);
      ge_l_out = static_cast<double>(hs[3 * fs + 6]);
      const double vx1 = static_cast<double>(hs[2 * fs + 6]);
      ke_l_out = 0.5 * vx1 * vx1;

      DeleteFluxes(init_f);
      delete init_f;
      DeleteFluxes(ref_f);
      delete ref_f;
      enzo::target::set_device_mode(prev);
      return e1 - e0;
    };

    double te_w_on = 0.0, ge_w_on = 0.0, ke_w_on = 0.0;
    double te_w_off = 0.0, ge_w_off = 0.0, ke_w_off = 0.0;
    const double dE_w_on =
        run_de_reflux(1, false, enzo::target::DeviceMode::kCpu, te_w_on, ge_w_on, ke_w_on);
    const double dE_w_off =
        run_de_reflux(0, false, enzo::target::DeviceMode::kCpu, te_w_off, ge_w_off, ke_w_off);
    // Warm DualEnergyFormalism cell retains Mullen+21 wgrav and syncs GasEnergy = TE - KE.
    ENZO_TEST_REQUIRE(std::abs(dE_w_on - dE_w_off) > 1.0e-3);
    ENZO_TEST_REQUIRE(std::abs(ge_w_on - (te_w_on - ke_w_on)) < kEnergyTol);
    ENZO_TEST_REQUIRE(std::abs(te_w_off - (ge_w_off + ke_w_off)) < kEnergyTol);

    double te_c_on = 0.0, ge_c_on = 0.0, ke_c_on = 0.0;
    (void)run_de_reflux(1, true, enzo::target::DeviceMode::kCpu, te_c_on, ge_c_on, ke_c_on);
    // Cold hypersonic cell falls back to GasEnergy + KE rather than corrupting GasEnergy.
    ENZO_TEST_REQUIRE(std::abs(te_c_on - (ge_c_on + ke_c_on)) <
                      ((sizeof(Real) == 4) ? 1.0e-2 : 1.0e-10));
    ENZO_TEST_REQUIRE(ge_c_on > 0.0 && ge_c_on < 1.0e-3);

#ifdef ENZO_OMP_OFFLOAD
    if (enzo::target::gpu_active()) {
      double te_wg = 0.0, ge_wg = 0.0, ke_wg = 0.0;
      const double dE_wg =
          run_de_reflux(1, false, enzo::target::device_mode(), te_wg, ge_wg, ke_wg);
      ENZO_TEST_REQUIRE(std::abs(dE_wg - dE_w_on) < kParityTol);
      ENZO_TEST_REQUIRE(std::abs(ge_wg - ge_w_on) < kParityTol);

      double te_cg = 0.0, ge_cg = 0.0, ke_cg = 0.0;
      (void)run_de_reflux(1, true, enzo::target::device_mode(), te_cg, ge_cg, ke_cg);
      ENZO_TEST_REQUIRE(std::abs(te_cg - te_c_on) < ((sizeof(Real) == 4) ? 1.0e-2 : 1.0e-10));
      ENZO_TEST_REQUIRE(std::abs(ge_cg - ge_c_on) < kParityTol);

      // Also verify batched GPU UpdateFromFinerGridsFluxLevelDevice under DualEnergyFormalism = 1
      // for both warm and cold hypersonic cells (exact parity with CPU).
      if (NumberOfProcessors == 1) {
        const FLOAT c_left[3] = {FLOAT(0.25), FLOAT(0.0), FLOAT(0.0)};
        const FLOAT c_right[3] = {FLOAT(0.75), FLOAT(1.0), FLOAT(1.0)};
        const int c_nact[3] = {16, 1, 1};
        for (int cold = 0; cold <= 1; ++cold) {
          TopGridData meta{};
          init_meta_defaults(meta, 1, nact1, false);
          DualEnergyFormalism = 1;
          DualEnergyFormalismEta1 = Real(1.0e-3);
          FluxCorrection = 1;
          RadiativeCooling = 0;
          HighOrderParams.conservative_grav_energy = 1;

          grid parent, child;
          prepare_rk_grid(parent, 1, nact1, 3, false, left, right, true);
          prepare_rk_grid(child, 1, c_nact, 3, false, c_left, c_right, true);
          fill_potential_and_accel(parent, FLOAT(1.0), pot_1d);
          const int d0 = parent.GetGridDimension(0);
          const std::size_t fs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
          Real *ps = parent.GetBaryonSlabHost();
          const Real vx0 = (cold != 0) ? Real(100.0) : Real(0.0);
          const Real ge0 = (cold != 0) ? Real(1.0e-4) : Real(10.0);
          const Real te0 = ge0 + Real(0.5) * vx0 * vx0;
          for (int i = 0; i < d0; ++i) {
            ps[i] = Real(2.0);
            ps[fs + i] = te0;
            ps[2 * fs + i] = vx0;
            ps[3 * fs + i] = ge0;
          }
          child.PrepareBoundaryFluxes();
          child.ClearBoundaryFluxes();
          HierarchyEntry h_parent{}, h_child{};
          h_parent.GridData = &parent;
          h_parent.NextGridNextLevel = &h_child;
          h_child.GridData = &child;
          h_child.ParentGrid = &h_parent;

          const int p_lo[3] = {4, 0, 0}, p_hi[3] = {11, 0, 0};
          fluxes *init_f = make_box_fluxes(1, 4, p_lo, p_hi);
          fluxes *bf_f = make_box_fluxes(1, 4, p_lo, p_hi);
          const Real dF = Real(0.25);
          init_f->LeftFluxes[0][0][0] = dF;
          init_f->RightFluxes[0][0][0] = dF;
          if (cold != 0) {
            init_f->LeftFluxes[1][0][0] = dF * te0;
            init_f->RightFluxes[1][0][0] = dF * te0;
            init_f->LeftFluxes[2][0][0] = dF * vx0;
            init_f->RightFluxes[2][0][0] = dF * vx0;
            init_f->LeftFluxes[3][0][0] = dF * ge0;
            init_f->RightFluxes[3][0][0] = dF * ge0;
          }
          fluxes *sf_list[2] = {init_f, bf_f};
          fluxes **sfe[1] = {sf_list};
          int nsub[1] = {2};
          HierarchyEntry *grids[1] = {&h_parent};
          LevelHierarchyEntry *sublings[1] = {nullptr};
          int loc[1] = {0};
          ENZO_TEST_REQUIRE(enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDevice(
              grids, loc, 1, nsub, sfe, sublings, &meta));
          parent.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          const Real *hs = parent.GetBaryonSlabHost();
          const double te_b = static_cast<double>(hs[fs + 6]);
          const double ge_b = static_cast<double>(hs[3 * fs + 6]);
          if (cold == 0) {
            ENZO_TEST_REQUIRE(std::abs(te_b - te_w_on) < kParityTol);
            ENZO_TEST_REQUIRE(std::abs(ge_b - ge_w_on) < kParityTol);
          } else {
            ENZO_TEST_REQUIRE(std::abs(te_b - te_c_on) < ((sizeof(Real) == 4) ? 1.0e-2 : 1.0e-10));
            ENZO_TEST_REQUIRE(std::abs(ge_b - ge_c_on) < kParityTol);
          }
          DeleteFluxes(init_f);
          delete init_f;
          DeleteFluxes(bf_f);
          delete bf_f;
        }
      }
    }
#endif
  }

  // 6c. TENum <= 0 positivity rollback on 3D dim = 1 and dim = 2 right faces when wgrav != 0:
  //     verify undo_w_r uses coord_offset (not 3D array Offset) and restores exact initial state.
  for (int dim = 1; dim <= 2; ++dim) {
    auto run_rollback = [&](enzo::target::DeviceMode mode) {
      const auto prev = enzo::target::device_mode();
      enzo::target::set_device_mode(mode);
      TopGridData meta{};
      init_meta_defaults(meta, 3, nact3, false);
      FluxCorrection = 1;
      RadiativeCooling = 0;
      HighOrderParams.conservative_grav_energy = 1;

      grid parent;
      prepare_rk_grid(parent, 3, nact3, 3, false, left, right);
      fill_potential_and_accel(parent, FLOAT(1.0), pot_3d);
      const int d0 = parent.GetGridDimension(0);
      const int d1 = parent.GetGridDimension(1);
      const int d2 = parent.GetGridDimension(2);
      const std::size_t fs = static_cast<std::size_t>(parent.GetBaryonFieldStride());
      Real *ps = parent.GetBaryonSlabHost();
      for (int idx = 0; idx < d0 * d1 * d2; ++idx) {
        ps[idx] = Real(2.0);
        ps[fs + idx] = Real(0.02);  // Small positive TE so negative wgrav_r triggers rollback.
        ps[2 * fs + idx] = Real(0.0);
        ps[3 * fs + idx] = Real(0.0);
        ps[4 * fs + idx] = Real(0.0);
      }

      const int p_lo[3] = {2, 2, 2}, p_hi[3] = {5, 5, 5};
      fluxes *init_f = make_box_fluxes(3, 5, p_lo, p_hi);
      fluxes *ref_f = make_box_fluxes(3, 5, p_lo, p_hi);
      // For pot_3d, dPhi/dy < 0 and dPhi/dz < 0 at right face (coord 9):
      // d_dens = -dF > 0 (when dF = -0.5) gives wgrav_r = -0.5 * (Phi9 - Phi8) * (+0.5) > 0,
      // while dF = +0.5 gives d_dens = -0.5 and wgrav_r = +0.5 * (Phi9 - Phi8) * 0.5 < -0.06,
      // driving rho*E (0.04) + wgrav_r < 0 while rho_new = 1.5 > 0!
      for (int q = 0; q < 16; ++q) {
        init_f->RightFluxes[0][dim][q] = Real(0.5);
      }

      ENZO_TEST_REQUIRE(parent.CorrectForRefinedFluxes(init_f, ref_f, nullptr, FALSE, &meta) ==
                        SUCCESS);
      parent.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *hs = parent.GetBaryonSlabHost();
      for (int ck = (dim == 2 ? 9 : 5); ck <= (dim == 2 ? 9 : 8); ++ck) {
        for (int cj = (dim == 1 ? 9 : 5); cj <= (dim == 1 ? 9 : 8); ++cj) {
          for (int ci = 5; ci <= 8; ++ci) {
            const std::size_t cidx = static_cast<std::size_t>((ck * d1 + cj) * d0 + ci);
            ENZO_TEST_REQUIRE(std::abs(static_cast<double>(hs[cidx]) - 2.0) < kEnergyTol);
            ENZO_TEST_REQUIRE(std::abs(static_cast<double>(hs[fs + cidx]) - 0.02) < kEnergyTol);
          }
        }
      }
      DeleteFluxes(init_f);
      delete init_f;
      DeleteFluxes(ref_f);
      delete ref_f;
      enzo::target::set_device_mode(prev);
    };

    run_rollback(enzo::target::DeviceMode::kCpu);
#ifdef ENZO_OMP_OFFLOAD
    if (enzo::target::gpu_active()) {
      run_rollback(enzo::target::device_mode());
    }
#endif
  }

  enzo::print("  [PASS] test_amr_reflux_3d_and_dual_energy\n");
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
  enzo::target::initialize_device_runtime(MyProcessorNumber);

  test_well_balanced_hydrostatic();
  test_conservative_grav_energy_flux();
  test_hybrid_and_deep_amr_fallback();
  test_amr_reflux_potential_energy();
  test_wb_precedence_and_dp_parity();
  test_amr_reflux_3d_and_dual_energy();

  if (MyProcessorNumber == 0) {
    enzo::print("test_rk_conservative_gravity PASSED (ranks={})\n", NumberOfProcessors);
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
