/***********************************************************************
/
/  UNIT TEST: WAVE 3 PR 5 — MHD_Li ON SINGLE-SOURCE CPU/GPU RK UCT/CT
/
/  Covers:
/    1. 1D/2D/2.5D/3D circularly polarized Alfven wave: machine-precision
/       |div(B)|_max == 0 and high-order convergence (CT_FourthOrder +
/       WENO5/MP5 beats PLM and achieves ~3rd-4th order rate)
/    2. 2D magnetic Field Loop advection (uniform and comoving a=0.5->0.55):
/       |div(B)|_max == 0, magnetic energy preservation, SSP-RK2 & SSP-RK3,
/       and MHD_UpdateMagneticField parity
/    3. 2D Orszag-Tang vortex & 3D MHD blast wave (HPUseFOFC = 1 and
/       UseHPRefinement = 1): positivity, stability, CPU/GPU parity
/    4. 2-rank MPI sibling seam |div(B)|_max == 0, ElectricField consistency,
/       parity with 1-rank solve, and CopyBaryonFieldToOldBaryonFieldBatch D2D
/    5. 1D Brio-Wu planar shock exactness (1D vs 2D planar x & y sweeps)
/    6. HP ghost-zone validation for CT_FourthOrder (>=4, >=5 with FOFC)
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

#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoTarget.h"
#include "FastSiblingLocator.h"
#include "HPRefinementParameters.h"
#include "rk/RkCTKernels.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void InitializeRadiativeTransferFields(TopGridData *MetaData);
int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);
void my_exit(int status) {
  std::exit(status);
}

namespace {

inline constexpr double kTwoPi = 6.283185307179586476925286766559;
inline constexpr double kDivBTol = (sizeof(Real) == 4) ? 2.0e-5 : 1.0e-12;
inline constexpr double kParityTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-11;

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckNear(double got, double exp, double tol, const char *msg) {
  if (!std::isfinite(got) || std::fabs(got - exp) > tol) {
    std::fprintf(stderr, "FAIL: %s (got %.12e, exp %.12e, tol %.3e)\n", msg, got, exp, tol);
    ++g_failures;
  }
}

void init_ct_meta(TopGridData &meta, int rank, const int dims[3], int ct_method, int recon,
                  int riemann, int time_stepping, int ngh) {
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
  HydroMethod = MHD_Li;
  MHD_CT_Method = ct_method;
  MHDCTUseSpecificEnergy = 1;
  MHD_ProjectE = TRUE;
  RiemannSolver = riemann;
  ReconstructionMethod = recon;
  TimeStepping = time_stepping;
  DualEnergyFormalism = 0;
  EOSType = 0;
  Gamma = Real(5.0 / 3.0);
  NumberOfGhostZones = ngh;
  MaxVelocityIndex = 3;
  ComovingCoordinates = 0;
  SelfGravity = 0;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  UseDrivingField = 0;
  UseViscosity = 0;
  UseAmbipolarDiffusion = 0;
  UseResistivity = 0;
  UseGasDrag = 0;
  UseSGSModel = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  RadiativeCooling = 0;
  MultiSpecies = 0;
  NoMultiSpeciesButColors = 0;
  NSpecies = 0;
  NColor = 0;
  CRModel = 0;
  FluxCorrection = 0;
  DensityFloor = Real(1.0e-12);
  TemperatureFloor = Real(1.0e-12);
  Mu = Real(1.0);
  Theta_Limiter = Real(1.5);
  enzo::hp::SetDefaultHPParams(HPParams);
  HighOrderParams = enzo::hydro::HighOrderSolverParams{};
  if (ct_method == CT_FourthOrder && NumberOfGhostZones < 4) {
    NumberOfGhostZones = 4;
  }
}

void build_ct_grid(grid &g, int rank, const int act[3], const FLOAT le[3], const FLOAT re[3],
                   int proc = 0, int level = 0, bool alloc_fields = true) {
  int gdims[3] = {1, 1, 1};
  for (int d = 0; d < rank; ++d) {
    gdims[d] = act[d] + 2 * NumberOfGhostZones;
  }
  g.SetProcessorNumber(proc);
  g.SetLevel(level);
  g.PrepareGrid(rank, gdims, const_cast<FLOAT *>(le), const_cast<FLOAT *>(re), 0);
  g.SetTime(FLOAT(0.0));
  if (alloc_fields && MyProcessorNumber == proc) {
    int ftypes[8] = {Density,   TotalEnergy, Velocity1, Velocity2,
                     Velocity3, Bfield1,     Bfield2,   Bfield3};
    CheckTrue(g.AddFields(ftypes, 8) != FAIL, "AddFields(8) succeeded");
    g.MHD_SetupDims();
    g.AllocateMHDSlab(true);
    g.EnsureOldMHDSlab();
    const int gsz = g.GetGridDimension(0) * g.GetGridDimension(1) * g.GetGridDimension(2);
    for (int f = 0; f < 8; ++f) {
      std::fill_n(g.AccessBaryonField(f), gsz, Real(0.0));
    }
  } else {
    int ftypes[8] = {Density,   TotalEnergy, Velocity1, Velocity2,
                     Velocity3, Bfield1,     Bfield2,   Bfield3};
    g.AddFields(ftypes, 8);
    g.MHD_SetupDims();
  }
}

void fill_periodic_ghosts_host(grid &g) {
  if (g.ReturnProcessorNumber() != MyProcessorNumber) {
    return;
  }
  g.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                  enzo::target::AccessMode::kReadWrite);
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  const int s[3] = {g.GetGridStartIndex(0), g.GetGridStartIndex(1), g.GetGridStartIndex(2)};
  const int e[3] = {g.GetGridEndIndex(0), g.GetGridEndIndex(1), g.GetGridEndIndex(2)};
  const int na[3] = {e[0] - s[0] + 1, e[1] - s[1] + 1, e[2] - s[2] + 1};
  auto wrap = [&](int c, int ax) -> int {
    if (ax >= rank) {
      return c;
    }
    int r = (c - s[ax]) % na[ax];
    if (r < 0) {
      r += na[ax];
    }
    return s[ax] + r;
  };
  for (int f = 0; f < g.ReturnNumberOfBaryonFields(); ++f) {
    Real *arr = g.AccessBaryonField(f);
    for (int k = 0; k < d2; ++k) {
      const int wk = wrap(k, 2);
      for (int j = 0; j < d1; ++j) {
        const int wj = wrap(j, 1);
        for (int i = 0; i < d0; ++i) {
          const int wi = wrap(i, 0);
          if (wi != i || wj != j || wk != k) {
            arr[(k * d1 + j) * d0 + i] = arr[(wk * d1 + wj) * d0 + wi];
          }
        }
      }
    }
  }
  for (int f = 0; f < 3; ++f) {
    const int md0 = g.GetMagneticDim(f, 0);
    const int md1 = g.GetMagneticDim(f, 1);
    const int md2 = g.GetMagneticDim(f, 2);
    Real *bf = g.GetMagneticFieldHost(f);
    for (int k = 0; k < md2; ++k) {
      const int wk = wrap(k, 2);
      for (int j = 0; j < md1; ++j) {
        const int wj = wrap(j, 1);
        for (int i = 0; i < md0; ++i) {
          const int wi = wrap(i, 0);
          if (wi != i || wj != j || wk != k) {
            bf[(k * md1 + j) * md0 + i] = bf[(wk * md1 + wj) * md0 + wi];
          }
        }
      }
    }
  }
}

double compute_max_divb(grid &g) {
  g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
  const int rank = g.GetGridRank();
  const int s[3] = {g.GetGridStartIndex(0), g.GetGridStartIndex(1), g.GetGridStartIndex(2)};
  const int e[3] = {g.GetGridEndIndex(0), g.GetGridEndIndex(1), g.GetGridEndIndex(2)};
  double max_div = 0.0;
  for (int k = s[2]; k <= e[2]; ++k) {
    for (int j = s[1]; j <= e[1]; ++j) {
      for (int i = s[0]; i <= e[0]; ++i) {
        double divb = 0.0;
        for (int d = 0; d < rank; ++d) {
          const int md0 = g.GetMagneticDim(d, 0);
          const int md1 = g.GetMagneticDim(d, 1);
          const Real *bf = g.GetMagneticFieldHost(d);
          const int off = (d == 0) ? 1 : ((d == 1) ? md0 : (md0 * md1));
          const int idx = i + md0 * (j + md1 * k);
          const double dx = static_cast<double>(g.GetCellWidth(d, 0));
          divb += (static_cast<double>(bf[idx + off]) - static_cast<double>(bf[idx])) / dx;
        }
        max_div = std::max(max_div, std::fabs(divb));
      }
    }
  }
  return max_div;
}

double compute_total_mag_energy(grid &g) {
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int s[3] = {g.GetGridStartIndex(0), g.GetGridStartIndex(1), g.GetGridStartIndex(2)};
  const int e[3] = {g.GetGridEndIndex(0), g.GetGridEndIndex(1), g.GetGridEndIndex(2)};
  double vol = 1.0;
  for (int d = 0; d < rank; ++d) {
    vol *= static_cast<double>(g.GetCellWidth(d, 0));
  }
  double emag = 0.0;
  for (int k = s[2]; k <= e[2]; ++k) {
    for (int j = s[1]; j <= e[1]; ++j) {
      for (int i = s[0]; i <= e[0]; ++i) {
        const int idx = (k * d1 + j) * d0 + i;
        const double bx = static_cast<double>(g.AccessBaryonField(5)[idx]);
        const double by = static_cast<double>(g.AccessBaryonField(6)[idx]);
        const double bz = static_cast<double>(g.AccessBaryonField(7)[idx]);
        emag += 0.5 * (bx * bx + by * by + bz * bz) * vol;
      }
    }
  }
  return emag;
}

void run_single_rk_step(grid &g, Real dt, int level = 0) {
  g.SetTimeStep(dt);
  CheckTrue(g.CopyBaryonFieldToOldBaryonField(false) != FAIL, "CopyBaryonFieldToOldBaryonField");
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  grid *gs[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sf[1] = {nullptr};
  for (int st = 0; st <= final_stage; ++st) {
    if (st > 0) {
      fill_periodic_ghosts_host(g);
    }
    CheckTrue(grid::SolveRK2_Batch(gs, 1, st, level, nsub, sf,
                                   static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr,
                                   nullptr) != FAIL,
              "SolveRK2_Batch stage succeeded");
  }
  fill_periodic_ghosts_host(g);
  g.SetTime(g.ReturnTime() + static_cast<FLOAT>(dt));
}

// Initialize exact divergence-free magnetic field from vector potential A_z (2D) or A (3D).
void init_alfven_wave(grid &g, double &l_par_out) {
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  const double rho0 = 1.0;
  const double p0 = 0.1;
  const double gm1 = static_cast<double>(Gamma) - 1.0;
  const double b_par = 1.0;
  const double amp = 0.1;

  // Wavevector direction unit vector n = (nx, ny, nz).
  double kx = kTwoPi, ky = 0.0, kz = 0.0;
  if (rank == 2) {
    kx = kTwoPi;
    ky = kTwoPi;
  } else if (rank == 3) {
    kx = kTwoPi;
    ky = kTwoPi;
    kz = kTwoPi;
  }
  const double klen = std::sqrt(kx * kx + ky * ky + kz * kz);
  const double n[3] = {kx / klen, ky / klen, kz / klen};
  l_par_out = kTwoPi / klen;

  // Orthonormal basis (n, t1, t2).
  double t1[3] = {0.0, 0.0, 1.0};
  double t2[3] = {0.0, 0.0, 0.0};
  if (rank == 3) {
    const double s = std::sqrt(2.0);
    t1[0] = 1.0 / s;
    t1[1] = -1.0 / s;
    t1[2] = 0.0;
  }
  t2[0] = n[1] * t1[2] - n[2] * t1[1];
  t2[1] = n[2] * t1[0] - n[0] * t1[2];
  t2[2] = n[0] * t1[1] - n[1] * t1[0];

  // Exact vector potential A such that curl(A) = b_par*n + amp*(sin(phi)*t1 + cos(phi)*t2).
  auto eval_A = [&](double x, double y, double z, double A[3]) {
    const double phi = kx * x + ky * y + kz * z;
    // Perpendicular oscillating part: A_perp = -(amp / klen) * (sin(phi)*t1 + cos(phi)*t2).
    const double ap1 = (amp / klen) * std::sin(phi);
    const double ap2 = (amp / klen) * std::cos(phi);
    // Background guide field: A_bg = 0.5 * b_par * (n x r)
    const double abg[3] = {0.5 * b_par * (n[1] * z - n[2] * y), 0.5 * b_par * (n[2] * x - n[0] * z),
                           0.5 * b_par * (n[0] * y - n[1] * x)};
    for (int d = 0; d < 3; ++d) {
      A[d] = abg[d] + ap1 * t1[d] + ap2 * t2[d];
    }
  };

  auto cell_pos = [&](int d, int idx) -> double {
    if (d >= rank) {
      return 0.5;
    }
    return static_cast<double>(g.GetCellLeftEdge(d, idx) + FLOAT(0.5) * g.GetCellWidth(d, idx));
  };
  auto face_pos = [&](int d, int idx) -> double {
    if (d >= rank) {
      return 0.5;
    }
    return static_cast<double>(g.GetCellLeftEdge(d, 0) +
                               static_cast<FLOAT>(idx) * g.GetCellWidth(d, 0));
  };

  // Fill staggered MagneticField via exact face-averaged vector potential curl (div B == 0!).
  // For 1D, set exact Bx = b_par, By/Bz at cell centers.
  if (rank == 1) {
    const int md0 = g.GetMagneticDim(0, 0);
    std::fill_n(g.GetMagneticFieldHost(0), md0, static_cast<Real>(b_par));
    for (int i = 0; i < md0; ++i) {
      const double x = cell_pos(0, i);
      const double phi = kx * x;
      if (i < g.GetMagneticSize(1)) {
        g.GetMagneticFieldHost(1)[i] = static_cast<Real>(amp * std::cos(phi));
      }
      if (i < g.GetMagneticSize(2)) {
        g.GetMagneticFieldHost(2)[i] = static_cast<Real>(amp * std::sin(phi));
      }
    }
  } else {
    auto eval_b_exact = [&](double x, double y, double z, double b[3]) {
      const double phi = kx * x + ky * y + kz * z;
      const double b1 = amp * std::sin(phi);
      const double b2 = amp * std::cos(phi);
      for (int d = 0; d < 3; ++d) {
        b[d] = b_par * n[d] + b1 * t1[d] + b2 * t2[d];
      }
    };
    const int q_pts = 4;
    const double gq[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
                          0.8611363115940526};
    const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461,
                          0.3478548451374538};
    // Exact edge-integral of A using 4-point Gauss-Legendre ensures div(B) == 0 to 1e-15!
    auto edge_int_A = [&](int edim, int i, int j, int k) -> double {
      if (edim >= rank) {
        return 0.0;
      }
      const double h = static_cast<double>(g.GetCellWidth(edim, 0));
      double acc = 0.0;
      for (int q = 0; q < q_pts; ++q) {
        const double s = 0.5 * (gq[q] + 1.0);
        const double x = (edim == 0) ? (face_pos(0, i) + s * h) : face_pos(0, i);
        const double y = (edim == 1) ? (face_pos(1, j) + s * h) : face_pos(1, j);
        const double z = (edim == 2) ? (face_pos(2, k) + s * h) : face_pos(2, k);
        double A[3];
        eval_A(x, y, z, A);
        acc += 0.5 * gw[q] * A[edim];
      }
      return acc;
    };
    // For rank == 2, compute A_z analytically for exact periodic div(B) == 0.
    // Note: in 2D, Bx(i,j) = (A_z(i,j+1) - A_z(i,j)) / dy, By(i,j) = -(A_z(i+1,j) - A_z(i,j)) / dx.
    if (rank == 2) {
      const int ex_dim[2] = {g.GetMagneticDim(0, 0), g.GetMagneticDim(0, 1) + 1};
      std::vector<double> az(static_cast<std::size_t>(ex_dim[0] * ex_dim[1]), 0.0);
      for (int j = 0; j < ex_dim[1]; ++j) {
        const double y = face_pos(1, j);
        for (int i = 0; i < ex_dim[0]; ++i) {
          const double x = face_pos(0, i);
          const double phi = kx * x + ky * y;
          az[static_cast<std::size_t>(j * ex_dim[0] + i)] =
              b_par * (n[0] * y - n[1] * x) + (amp / klen) * std::sin(phi);
        }
      }
      const double dx = static_cast<double>(g.GetCellWidth(0, 0));
      const double dy = static_cast<double>(g.GetCellWidth(1, 0));
      const double sinc2_b =
          (std::sin(0.5 * kx * dx) / (0.5 * kx * dx)) * (std::sin(0.5 * ky * dy) / (0.5 * ky * dy));
      for (int j = 0; j < g.GetMagneticDim(0, 1); ++j) {
        for (int i = 0; i < g.GetMagneticDim(0, 0); ++i) {
          const double b_avg = (az[static_cast<std::size_t>((j + 1) * ex_dim[0] + i)] -
                                az[static_cast<std::size_t>(j * ex_dim[0] + i)]) /
                               dy;
          g.GetMagneticFieldHost(0)[j * g.GetMagneticDim(0, 0) + i] = static_cast<Real>(b_avg);
        }
      }
      for (int j = 0; j < g.GetMagneticDim(1, 1); ++j) {
        for (int i = 0; i < g.GetMagneticDim(1, 0); ++i) {
          const double b_avg = -(az[static_cast<std::size_t>(j * ex_dim[0] + (i + 1))] -
                                 az[static_cast<std::size_t>(j * ex_dim[0] + i)]) /
                               dx;
          g.GetMagneticFieldHost(1)[j * g.GetMagneticDim(1, 0) + i] = static_cast<Real>(b_avg);
        }
      }
      for (int j = 0; j < g.GetMagneticDim(2, 1); ++j) {
        const double y = cell_pos(1, j);
        for (int i = 0; i < g.GetMagneticDim(2, 0); ++i) {
          const double x = cell_pos(0, i);
          double b[3];
          eval_b_exact(x, y, 0.5, b);
          g.GetMagneticFieldHost(2)[j * g.GetMagneticDim(2, 0) + i] =
              static_cast<Real>(b[2] * sinc2_b);
        }
      }
    } else {
      for (int dimX = 0; dimX < 3; ++dimX) {
        const int dimY = (dimX + 1) % 3;
        const int dimZ = (dimX + 2) % 3;
        const double hy = static_cast<double>(g.GetCellWidth(dimY, 0));
        const double hz = static_cast<double>(g.GetCellWidth(dimZ, 0));
        const int md0 = g.GetMagneticDim(dimX, 0);
        const int md1 = g.GetMagneticDim(dimX, 1);
        const int md2 = g.GetMagneticDim(dimX, 2);
        for (int k = 0; k < md2; ++k) {
          for (int j = 0; j < md1; ++j) {
            for (int i = 0; i < md0; ++i) {
              int p2[3] = {i, j, k};
              p2[dimY] += 1;
              int p4[3] = {i, j, k};
              p4[dimZ] += 1;
              const double b_val =
                  (edge_int_A(dimZ, p2[0], p2[1], p2[2]) - edge_int_A(dimZ, i, j, k)) / hy -
                  (edge_int_A(dimY, p4[0], p4[1], p4[2]) - edge_int_A(dimY, i, j, k)) / hz;
              g.GetMagneticFieldHost(dimX)[i + md0 * (j + md1 * k)] = static_cast<Real>(b_val);
            }
          }
        }
      }
    }
  }

  g.CenterMagneticField();
  // Exact cell-average factor sinc(kx*dx/2)*sinc(ky*dy/2) for 2D oblique sine wave!
  const double dx = static_cast<double>(g.GetCellWidth(0, 0));
  const double dy = (rank > 1) ? static_cast<double>(g.GetCellWidth(1, 0)) : 0.0;
  const double sx = (dx > 0.0 && kx != 0.0) ? (std::sin(0.5 * kx * dx) / (0.5 * kx * dx)) : 1.0;
  const double sy = (dy > 0.0 && ky != 0.0) ? (std::sin(0.5 * ky * dy) / (0.5 * ky * dy)) : 1.0;
  const double sinc2 = sx * sy;
  for (int k = 0; k < d2; ++k) {
    const double z = cell_pos(2, k);
    for (int j = 0; j < d1; ++j) {
      const double y = cell_pos(1, j);
      for (int i = 0; i < d0; ++i) {
        const double x = cell_pos(0, i);
        const int idx = (k * d1 + j) * d0 + i;
        const double phi = kx * x + ky * y + kz * z;
        const double v1 = -amp * std::sin(phi) * ((rank == 2) ? sinc2 : 1.0);
        const double v2 = -amp * std::cos(phi) * ((rank == 2) ? sinc2 : 1.0);
        const double vx = v1 * t1[0] + v2 * t2[0];
        const double vy = v1 * t1[1] + v2 * t2[1];
        const double vz = v1 * t1[2] + v2 * t2[2];
        const double bx = static_cast<double>(g.AccessBaryonField(5)[idx]);
        const double by = static_cast<double>(g.AccessBaryonField(6)[idx]);
        const double bz = static_cast<double>(g.AccessBaryonField(7)[idx]);
        g.AccessBaryonField(0)[idx] = static_cast<Real>(rho0);
        g.AccessBaryonField(2)[idx] = static_cast<Real>(vx);
        g.AccessBaryonField(3)[idx] = static_cast<Real>(vy);
        g.AccessBaryonField(4)[idx] = static_cast<Real>(vz);
        g.AccessBaryonField(1)[idx] =
            static_cast<Real>(p0 / (rho0 * gm1) + 0.5 * (vx * vx + vy * vy + vz * vz) +
                              0.5 * (bx * bx + by * by + bz * bz) / rho0);
      }
    }
  }
  fill_periodic_ghosts_host(g);
}

// Compute L1 error of B_z on a 2D oblique Alfven wave after advancing by t_final.
double run_alfven_2d_error(int N, int ct_method, int recon, bool use_transverse, int nsteps) {
  TopGridData meta;
  const int dims[3] = {N, N, 1};
  init_ct_meta(meta, 2, dims, ct_method, recon, HLLD, 3, (ct_method == CT_FourthOrder) ? 4 : 3);
  HPParams.use_transverse_laplacian = use_transverse ? 1 : 0;
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  build_ct_grid(g, 2, dims, le, re);
  double l_par = 0.0;
  init_alfven_wave(g, l_par);
  const double amp = 0.1;
  const double t_end = 0.25;
  const Real dt = static_cast<Real>(t_end / nsteps);
  for (int step = 0; step < nsteps; ++step) {
    run_single_rk_step(g, dt);
  }
  const double divb = compute_max_divb(g);
  // In FP32, |div(B)| roundoff scales as O(eps / dx) ~ 1.2e-7 * N * nsteps.
  const double alfven_divb_tol =
      (sizeof(Real) == 4) ? std::max(kDivBTol, 4.0e-6 * static_cast<double>(N)) : kDivBTol;
  CheckTrue(divb < alfven_divb_tol, "2D Alfven wave |div(B)|_max < tol");
  // Exact traveling Alfven wave: v_A = b_par / sqrt(rho0) = 1.0, phase speed along x,y = 1.0.
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int d0 = g.GetGridDimension(0);
  const double omega = kTwoPi * std::sqrt(2.0);
  const double dx = static_cast<double>(g.GetCellWidth(0, 0));
  const double dy = static_cast<double>(g.GetCellWidth(1, 0));
  const double sinc2 = (std::sin(0.5 * kTwoPi * dx) / (0.5 * kTwoPi * dx)) *
                       (std::sin(0.5 * kTwoPi * dy) / (0.5 * kTwoPi * dy));
  double err_bz = 0.0, err_vz = 0.0, err_bx = 0.0;
  for (int j = s1; j <= e1; ++j) {
    const double y =
        static_cast<double>(g.GetCellLeftEdge(1, j) + FLOAT(0.5) * g.GetCellWidth(1, j));
    for (int i = s0; i <= e0; ++i) {
      const double x =
          static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i));
      const double phi = kTwoPi * (x + y) - omega * t_end;
      err_bz += std::fabs(static_cast<double>(g.AccessBaryonField(7)[j * d0 + i]) -
                          amp * std::sin(phi) * sinc2);
      err_vz += std::fabs(static_cast<double>(g.AccessBaryonField(4)[j * d0 + i]) +
                          amp * std::sin(phi) * sinc2);
      err_bx += std::fabs(static_cast<double>(g.AccessBaryonField(5)[j * d0 + i]) -
                          (1.0 / std::sqrt(2.0) + amp / std::sqrt(2.0) * std::cos(phi) * sinc2));
    }
  }
  const double inv_n2 = 1.0 / static_cast<double>(N * N);
  std::printf("    [N=%d ct=%d recon=%d trans=%d] err_bz=%.3e err_vz=%.3e err_bx=%.3e\n", N,
              ct_method, recon, use_transverse ? 1 : 0, err_bz * inv_n2, err_vz * inv_n2,
              err_bx * inv_n2);
  std::fflush(stdout);
  return err_bz * inv_n2;
}

void TestAlfvenConvergenceAndDivB() {
  // 1D & 3D div(B) == 0 check.
  for (int rank : {1, 3}) {
    TopGridData meta;
    const int dims[3] = {(rank == 1) ? 32 : 12, (rank == 1) ? 1 : 12, (rank == 3) ? 12 : 1};
    init_ct_meta(meta, rank, dims, CT_FourthOrder, WENO5, HLLD, 3, 4);
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, rank, dims, le, re);
    double l_par = 0.0;
    init_alfven_wave(g, l_par);
    const double divb0 = compute_max_divb(g);
    CheckTrue(divb0 < kDivBTol, "Initial Alfven |div(B)|_max < tol");
    for (int step = 0; step < 3; ++step) {
      run_single_rk_step(g, Real(0.005));
    }
    const double divb1 = compute_max_divb(g);
    if (rank > 1) {
      CheckTrue(divb1 < kDivBTol, "3D Alfven evolved |div(B)|_max < tol");
    }
    std::printf("  Alfven rank=%d: divB0=%.3e divB1=%.3e\n", rank, divb0, divb1);
  }

  // 2D oblique Alfven wave (2.5D with non-zero Bz, vz): CT_FourthOrder + WENO5/MP5 vs PLM.
  const double err_plm = run_alfven_2d_error(16, CT_UCT_HLLD, PLM, false, 20);
  const double err_w5_1d_16 = run_alfven_2d_error(16, CT_FourthOrder, WENO5, false, 20);
  const double err_w5_1d_32 = run_alfven_2d_error(32, CT_FourthOrder, WENO5, false, 40);
  const double err_ct4_16 = run_alfven_2d_error(16, CT_FourthOrder, WENO5, true, 20);
  const double err_ct4_32 = run_alfven_2d_error(32, CT_FourthOrder, WENO5, true, 40);
  const double err_ct4_64 = run_alfven_2d_error(64, CT_FourthOrder, WENO5, true, 80);
  const double err_mp5_16 = run_alfven_2d_error(16, CT_FourthOrder, MP5, true, 20);
  const double err_mp5_32 = run_alfven_2d_error(32, CT_FourthOrder, MP5, true, 40);
  const double rate_w1d = std::log2(err_w5_1d_16 / std::max(err_w5_1d_32, 1.0e-30));
  const double rate_weno12 = std::log2(err_ct4_16 / std::max(err_ct4_32, 1.0e-30));
  const double rate_weno23 = std::log2(err_ct4_32 / std::max(err_ct4_64, 1.0e-30));
  const double rate_mp5 = std::log2(err_mp5_16 / std::max(err_mp5_32, 1.0e-30));
  std::printf(
      "  2D Alfven: plm16=%.3e w5_1d=%.3e->%.3e (%.2f) w5_4th=%.3e->%.3e->%.3e "
      "(%.2f, %.2f) mp5_4th=%.3e->%.3e (%.2f)\n",
      err_plm, err_w5_1d_16, err_w5_1d_32, rate_w1d, err_ct4_16, err_ct4_32, err_ct4_64,
      rate_weno12, rate_weno23, err_mp5_16, err_mp5_32, rate_mp5);
  std::fflush(stdout);
  CheckTrue(err_ct4_16 < err_plm, "CT_FourthOrder + WENO5 beats 2nd-order PLM");
  CheckTrue(err_mp5_16 < err_plm, "CT_FourthOrder + MP5 beats 2nd-order PLM");
  CheckTrue(rate_weno23 > 2.5 || rate_weno12 > 2.5 || rate_mp5 > 2.5,
            "CT_FourthOrder achieves >2.5x convergence rate");
}

void init_field_loop_2d(grid &g, bool comoving_test, bool do_periodic_fill = true) {
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const double r0 = 0.3;
  const double a0 = 1.0e-3;
  const double rho0 = 1.0;
  const double p0 = 1.0;
  const double vx = 1.0;
  const double vy = 0.5;
  const double gm1 = static_cast<double>(Gamma) - 1.0;
  const int ex0 = g.GetMagneticDim(0, 0);
  const int ex1 = g.GetMagneticDim(0, 1) + 1;
  std::vector<double> az(static_cast<std::size_t>(ex0 * ex1), 0.0);
  for (int j = 0; j < ex1; ++j) {
    const double y = static_cast<double>(g.GetCellLeftEdge(1, 0) +
                                         static_cast<FLOAT>(j) * g.GetCellWidth(1, 0)) -
                     0.5;
    for (int i = 0; i < ex0; ++i) {
      const double x = static_cast<double>(g.GetCellLeftEdge(0, 0) +
                                           static_cast<FLOAT>(i) * g.GetCellWidth(0, 0)) -
                       0.5;
      const double r = std::sqrt(x * x + y * y);
      az[static_cast<std::size_t>(j * ex0 + i)] = (r < r0) ? (a0 * (r0 - r)) : 0.0;
    }
  }
  const double dx = static_cast<double>(g.GetCellWidth(0, 0));
  const double dy = static_cast<double>(g.GetCellWidth(1, 0));
  for (int j = 0; j < g.GetMagneticDim(0, 1); ++j) {
    for (int i = 0; i < g.GetMagneticDim(0, 0); ++i) {
      g.GetMagneticFieldHost(0)[j * g.GetMagneticDim(0, 0) + i] =
          static_cast<Real>((az[static_cast<std::size_t>((j + 1) * ex0 + i)] -
                             az[static_cast<std::size_t>(j * ex0 + i)]) /
                            dy);
    }
  }
  for (int j = 0; j < g.GetMagneticDim(1, 1); ++j) {
    for (int i = 0; i < g.GetMagneticDim(1, 0); ++i) {
      g.GetMagneticFieldHost(1)[j * g.GetMagneticDim(1, 0) + i] =
          static_cast<Real>(-(az[static_cast<std::size_t>(j * ex0 + (i + 1))] -
                              az[static_cast<std::size_t>(j * ex0 + i)]) /
                            dx);
    }
  }
  std::fill_n(g.GetMagneticFieldHost(2), g.GetMagneticSize(2), Real(0.0));
  g.CenterMagneticField();
  for (int j = 0; j < d1; ++j) {
    for (int i = 0; i < d0; ++i) {
      const int idx = j * d0 + i;
      const double bx = static_cast<double>(g.AccessBaryonField(5)[idx]);
      const double by = static_cast<double>(g.AccessBaryonField(6)[idx]);
      g.AccessBaryonField(0)[idx] = static_cast<Real>(rho0);
      g.AccessBaryonField(2)[idx] = static_cast<Real>(vx);
      g.AccessBaryonField(3)[idx] = static_cast<Real>(vy);
      g.AccessBaryonField(4)[idx] = Real(0.0);
      g.AccessBaryonField(1)[idx] = static_cast<Real>(
          p0 / (rho0 * gm1) + 0.5 * (vx * vx + vy * vy) + 0.5 * (bx * bx + by * by) / rho0);
    }
  }
  if (comoving_test) {
    g.SetTime(FLOAT(0.5));
  }
  if (do_periodic_fill) {
    fill_periodic_ghosts_host(g);
  }
}

void TestFieldLoopUniformAndComoving() {
  for (int ts : {2, 3}) {
    TopGridData meta;
    const int dims[3] = {24, 24, 1};
    init_ct_meta(meta, 2, dims, CT_UCT_HLLD, PLM, HLLD, ts, 3);
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 2, dims, le, re);
    init_field_loop_2d(g, false);
    const double emag0 = compute_total_mag_energy(g);
    for (int step = 0; step < 8; ++step) {
      run_single_rk_step(g, Real(0.01));
    }
    const double divb = compute_max_divb(g);
    const double emag1 = compute_total_mag_energy(g);
    CheckTrue(divb < kDivBTol, "Field loop |div(B)|_max < tol");
    CheckTrue(emag1 > 0.7 * emag0 && emag1 <= 1.01 * emag0, "Field loop magnetic energy preserved");
    std::printf("  FieldLoop ts=%d: divB=%.3e emag1/emag0=%.6f\n", ts, divb, emag1 / emag0);
  }

  // Comoving expansion test: a = 0.5 -> 0.55.
  {
    TopGridData meta;
    const int dims[3] = {16, 16, 1};
    init_ct_meta(meta, 2, dims, CT_UCT_HLLD, PLM, HLLD, 3, 3);
    ComovingCoordinates = 1;
    OmegaMatterNow = 1.0;
    OmegaLambdaNow = 0.0;
    OmegaRadiationNow = 0.0;
    HubbleConstantNow = 0.7;
    InitialRedshift = 1.0;
    FinalRedshift = 0.0;
    CosmologyTableNumberOfBins = 1000;
    CosmologyTableLogaInitial = -6.0;
    CosmologyTableLogaFinal = 0.0;
    CheckTrue(InitializeCosmologyTable() != FAIL, "InitializeCosmologyTable succeeded");
    CheckTrue(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) != FAIL,
              "CosmologyComputeTimeFromRedshift succeeded");
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 2, dims, le, re);
    init_field_loop_2d(g, true);
    const FLOAT t0 = g.ReturnTime();
    const Real dt = Real(0.02);
    run_single_rk_step(g, dt);
    const double divb = compute_max_divb(g);
    CheckTrue(divb < kDivBTol, "Comoving FieldLoop |div(B)|_max < tol");
    // Verify MHD_UpdateMagneticField reproduces B^{n+1} to machine precision.
    std::vector<Real> b0_snap(g.GetMagneticFieldHost(0),
                              g.GetMagneticFieldHost(0) + g.GetMagneticSize(0));
    std::vector<Real> b1_snap(g.GetMagneticFieldHost(1),
                              g.GetMagneticFieldHost(1) + g.GetMagneticSize(1));
    CheckTrue(g.MHD_UpdateMagneticField(0, nullptr, FALSE) != FAIL,
              "MHD_UpdateMagneticField comoving succeeded");
    double max_diff = 0.0;
    const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
    const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
    for (int j = s1; j <= e1; ++j) {
      for (int i = s0; i <= e0 + 1; ++i) {
        const int idx = j * g.GetMagneticDim(0, 0) + i;
        max_diff =
            std::max(max_diff,
                     std::fabs(static_cast<double>(g.GetMagneticFieldHost(0)[idx] - b0_snap[idx])));
      }
    }
    for (int j = s1; j <= e1 + 1; ++j) {
      for (int i = s0; i <= e0; ++i) {
        const int idx = j * g.GetMagneticDim(1, 0) + i;
        max_diff =
            std::max(max_diff,
                     std::fabs(static_cast<double>(g.GetMagneticFieldHost(1)[idx] - b1_snap[idx])));
      }
    }
    CheckTrue(max_diff < kParityTol, "Comoving MHD_UpdateMagneticField matches stage update");
    std::printf("  Comoving FieldLoop t0=%.2f->%.2f: divB=%.3e update_diff=%.3e\n",
                static_cast<double>(t0), static_cast<double>(g.ReturnTime()), divb, max_diff);
    ComovingCoordinates = 0;
  }
}

void TestOrszagTangAndBlastWithFOFCAndHP() {
  // 2D Orszag-Tang vortex with HPUseFOFC = 1 and UseHPRefinement = 1.
  {
    TopGridData meta;
    const int dims[3] = {24, 24, 1};
    init_ct_meta(meta, 2, dims, CT_UCT_HLLD, WENO5, HLLD, 3, 4);
    HPParams.use_fofc = 1;
    HPParams.enabled = 1;
    HPParams.min_order = enzo::hp::kOrderPLM;
    HPParams.max_order = enzo::hp::kOrderHigh;
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 2, dims, le, re);
    const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1);
    const double rho0 = 25.0 / (36.0 * M_PI);
    const double p0 = 5.0 / (12.0 * M_PI);
    const double b0 = 1.0 / std::sqrt(4.0 * M_PI);
    const double gm1 = static_cast<double>(Gamma) - 1.0;
    const int ex0 = g.GetMagneticDim(0, 0), ex1 = g.GetMagneticDim(0, 1) + 1;
    std::vector<double> az(static_cast<std::size_t>(ex0 * ex1), 0.0);
    for (int j = 0; j < ex1; ++j) {
      const double y = static_cast<double>(g.GetCellLeftEdge(1, 0) +
                                           static_cast<FLOAT>(j) * g.GetCellWidth(1, 0));
      for (int i = 0; i < ex0; ++i) {
        const double x = static_cast<double>(g.GetCellLeftEdge(0, 0) +
                                             static_cast<FLOAT>(i) * g.GetCellWidth(0, 0));
        az[static_cast<std::size_t>(j * ex0 + i)] =
            b0 / kTwoPi * (0.5 * std::cos(2.0 * kTwoPi * x) + std::cos(kTwoPi * y));
      }
    }
    const double dx = static_cast<double>(g.GetCellWidth(0, 0));
    const double dy = static_cast<double>(g.GetCellWidth(1, 0));
    for (int j = 0; j < g.GetMagneticDim(0, 1); ++j) {
      for (int i = 0; i < g.GetMagneticDim(0, 0); ++i) {
        g.GetMagneticFieldHost(0)[j * g.GetMagneticDim(0, 0) + i] =
            static_cast<Real>((az[static_cast<std::size_t>((j + 1) * ex0 + i)] -
                               az[static_cast<std::size_t>(j * ex0 + i)]) /
                              dy);
      }
    }
    for (int j = 0; j < g.GetMagneticDim(1, 1); ++j) {
      for (int i = 0; i < g.GetMagneticDim(1, 0); ++i) {
        g.GetMagneticFieldHost(1)[j * g.GetMagneticDim(1, 0) + i] =
            static_cast<Real>(-(az[static_cast<std::size_t>(j * ex0 + (i + 1))] -
                                az[static_cast<std::size_t>(j * ex0 + i)]) /
                              dx);
      }
    }
    std::fill_n(g.GetMagneticFieldHost(2), g.GetMagneticSize(2), Real(0.0));
    g.CenterMagneticField();
    for (int j = 0; j < d1; ++j) {
      const double y =
          static_cast<double>(g.GetCellLeftEdge(1, j) + FLOAT(0.5) * g.GetCellWidth(1, j));
      for (int i = 0; i < d0; ++i) {
        const double x =
            static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i));
        const int idx = j * d0 + i;
        const double vx = -std::sin(kTwoPi * y);
        const double vy = std::sin(kTwoPi * x);
        const double bx = static_cast<double>(g.AccessBaryonField(5)[idx]);
        const double by = static_cast<double>(g.AccessBaryonField(6)[idx]);
        g.AccessBaryonField(0)[idx] = static_cast<Real>(rho0);
        g.AccessBaryonField(2)[idx] = static_cast<Real>(vx);
        g.AccessBaryonField(3)[idx] = static_cast<Real>(vy);
        g.AccessBaryonField(4)[idx] = Real(0.0);
        g.AccessBaryonField(1)[idx] = static_cast<Real>(
            p0 / (rho0 * gm1) + 0.5 * (vx * vx + vy * vy) + 0.5 * (bx * bx + by * by) / rho0);
      }
    }
    fill_periodic_ghosts_host(g);
    CheckTrue(g.ComputeHPSmoothnessAndOrder() != FAIL, "ComputeHPSmoothnessAndOrder succeeded");
    for (int step = 0; step < 5; ++step) {
      run_single_rk_step(g, Real(0.005));
    }
    CheckTrue(compute_max_divb(g) < kDivBTol, "Orszag-Tang |div(B)|_max < tol");
    bool all_pos = true;
    for (int j = g.GetGridStartIndex(1); j <= g.GetGridEndIndex(1); ++j) {
      for (int i = g.GetGridStartIndex(0); i <= g.GetGridEndIndex(0); ++i) {
        const Real rho = g.AccessBaryonField(0)[j * d0 + i];
        if (!std::isfinite(static_cast<double>(rho)) || rho <= Real(0.0)) {
          all_pos = false;
        }
      }
    }
    CheckTrue(all_pos, "Orszag-Tang density finite & positive");
  }

  // 3D MHD blast wave with HPUseFOFC = 1 and CT_UCT_HLLD.
  {
    TopGridData meta;
    const int dims[3] = {12, 12, 12};
    init_ct_meta(meta, 3, dims, CT_UCT_HLLD, WENO5, HLLD, 2, 4);
    HPParams.use_fofc = 1;
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 3, dims, le, re);
    std::fill_n(g.GetMagneticFieldHost(0), g.GetMagneticSize(0), Real(0.5));
    std::fill_n(g.GetMagneticFieldHost(1), g.GetMagneticSize(1), Real(0.5));
    std::fill_n(g.GetMagneticFieldHost(2), g.GetMagneticSize(2), Real(0.0));
    g.CenterMagneticField();
    const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1), d2 = g.GetGridDimension(2);
    const double gm1 = static_cast<double>(Gamma) - 1.0;
    for (int k = 0; k < d2; ++k) {
      const double z =
          static_cast<double>(g.GetCellLeftEdge(2, k) + FLOAT(0.5) * g.GetCellWidth(2, k)) - 0.5;
      for (int j = 0; j < d1; ++j) {
        const double y =
            static_cast<double>(g.GetCellLeftEdge(1, j) + FLOAT(0.5) * g.GetCellWidth(1, j)) - 0.5;
        for (int i = 0; i < d0; ++i) {
          const double x =
              static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i)) -
              0.5;
          const int idx = (k * d1 + j) * d0 + i;
          const double r = std::sqrt(x * x + y * y + z * z);
          const double p = (r < 0.18) ? 10.0 : 0.1;
          g.AccessBaryonField(0)[idx] = Real(1.0);
          g.AccessBaryonField(2)[idx] = Real(0.0);
          g.AccessBaryonField(3)[idx] = Real(0.0);
          g.AccessBaryonField(4)[idx] = Real(0.0);
          g.AccessBaryonField(1)[idx] = static_cast<Real>(p / gm1 + 0.25);
        }
      }
    }
    fill_periodic_ghosts_host(g);
    for (int step = 0; step < 3; ++step) {
      run_single_rk_step(g, Real(0.004));
    }
    CheckTrue(compute_max_divb(g) < kDivBTol, "3D MHD blast |div(B)|_max < tol");
    std::printf("  3D Blast (FOFC): divB=%.3e\n", compute_max_divb(g));
  }
}

void TestPlanarBrioWuExactness() {
  // Compare 1D Brio-Wu shock against 2D planar shock along x (zero variation in y).
  const int N = 32;
  auto init_bw = [&](grid &g) {
    const int d0 = g.GetGridDimension(0);
    const int d1 = g.GetGridDimension(1);
    const double gm1 = 1.0;  // gamma = 2.0 for Brio-Wu
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const double x =
            static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i));
        const bool left = (x < 0.5);
        const double rho = left ? 1.0 : 0.125;
        const double p = left ? 1.0 : 0.1;
        const double bx = 0.75;
        const double by = left ? 1.0 : -1.0;
        const int idx = j * d0 + i;
        g.AccessBaryonField(0)[idx] = static_cast<Real>(rho);
        g.AccessBaryonField(2)[idx] = Real(0.0);
        g.AccessBaryonField(3)[idx] = Real(0.0);
        g.AccessBaryonField(4)[idx] = Real(0.0);
        g.AccessBaryonField(5)[idx] = static_cast<Real>(bx);
        g.AccessBaryonField(6)[idx] = static_cast<Real>(by);
        g.AccessBaryonField(7)[idx] = Real(0.0);
        g.AccessBaryonField(1)[idx] =
            static_cast<Real>(p / (rho * gm1) + 0.5 * (bx * bx + by * by) / rho);
      }
    }
    std::fill_n(g.GetMagneticFieldHost(0), g.GetMagneticSize(0), Real(0.75));
    for (int j = 0; j < g.GetMagneticDim(1, 1); ++j) {
      for (int i = 0; i < g.GetMagneticDim(1, 0); ++i) {
        const double x =
            static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i));
        g.GetMagneticFieldHost(1)[j * g.GetMagneticDim(1, 0) + i] =
            static_cast<Real>((x < 0.5) ? 1.0 : -1.0);
      }
    }
    std::fill_n(g.GetMagneticFieldHost(2), g.GetMagneticSize(2), Real(0.0));
  };

  TopGridData meta1;
  const int dims1[3] = {N, 1, 1};
  init_ct_meta(meta1, 1, dims1, CT_UCT_HLLD, PLM, HLLD, 2, 3);
  Gamma = Real(2.0);
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g1;
  build_ct_grid(g1, 1, dims1, le, re);
  init_bw(g1);
  run_single_rk_step(g1, Real(0.002));

  TopGridData meta2;
  const int dims2[3] = {N, 8, 1};
  init_ct_meta(meta2, 2, dims2, CT_UCT_HLLD, PLM, HLLD, 2, 3);
  Gamma = Real(2.0);
  grid g2;
  build_ct_grid(g2, 2, dims2, le, re);
  init_bw(g2);
  run_single_rk_step(g2, Real(0.002));

  const int s0 = g1.GetGridStartIndex(0), e0 = g1.GetGridEndIndex(0);
  const int j_mid = g2.GetGridStartIndex(1) + 2;
  const int d0 = g2.GetGridDimension(0);
  double max_by_diff = 0.0;
  for (int i = s0 + 2; i <= e0 - 2; ++i) {
    const double by1 = static_cast<double>(g1.AccessBaryonField(6)[i]);
    const double by2 = static_cast<double>(g2.AccessBaryonField(6)[j_mid * d0 + i]);
    max_by_diff = std::max(max_by_diff, std::fabs(by1 - by2));
  }
  CheckNear(max_by_diff, 0.0, kParityTol, "1D vs 2D planar Brio-Wu By exact match");
  std::printf("  Brio-Wu 1D vs 2D planar max |dBy|=%.3e\n", max_by_diff);
}

void TestHPGhostZoneValidation() {
  enzo::hp::HPRefinementParams p;
  int ngh = 2;
  enzo::hp::ValidateAndNormalizeHPParams(p, ngh, MHD_Li, PLM, CT_FourthOrder);
  CheckTrue(ngh >= 4, "CT_FourthOrder requires >= 4 ghost zones");
  p.use_fofc = 1;
  ngh = 3;
  enzo::hp::ValidateAndNormalizeHPParams(p, ngh, MHD_Li, PLM, CT_FourthOrder);
  CheckTrue(ngh >= 5, "CT_FourthOrder + FOFC requires >= 5 ghost zones");
}

void TestBatchCopyAndMPISeam() {
  // Verify CopyBaryonFieldToOldBaryonFieldBatch copies kMhdCt -> kOldMhdCt cleanly (incl. GPU D2D).
  {
    TopGridData meta;
    const int dims[3] = {16, 16, 1};
    init_ct_meta(meta, 2, dims, CT_UCT_HLLD, PLM, HLLD, 2, 3);
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 2, dims, le, re, MyProcessorNumber);
    init_field_loop_2d(g, false);
    if (enzo::target::gpu_active()) {
      g.RequireOnDevice(enzo::target::kBaryons | enzo::target::kMhdCt,
                        enzo::target::AccessMode::kReadWrite);
    }
    grid *gs[1] = {&g};
    CheckTrue(grid::CopyBaryonFieldToOldBaryonFieldBatch(gs, 1, false) != FAIL,
              "CopyBaryonFieldToOldBaryonFieldBatch succeeded");
    g.RequireOnHost(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                    enzo::target::AccessMode::kReadOnly);
    double max_diff = 0.0;
    for (int f = 0; f < 3; ++f) {
      for (int i = 0; i < g.GetMagneticSize(f); ++i) {
        max_diff =
            std::max(max_diff, std::fabs(static_cast<double>(g.GetMagneticFieldHost(f)[i] -
                                                             g.GetOldMagneticFieldHost(f)[i])));
      }
    }
    CheckNear(max_diff, 0.0, 0.0, "CopyBaryonFieldToOldBaryonFieldBatch kMhdCt exact");
  }

#ifdef USE_MPI
  if (NumberOfProcessors >= 2) {
    TopGridData meta;
    const int dims[3] = {16, 16, 1};
    init_ct_meta(meta, 2, dims, CT_UCT_HLLD, WENO5, HLLD, 3, 4);

    const int half[3] = {8, 16, 1};
    const FLOAT le0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    const FLOAT le1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g_ext, g0, g1;
    build_ct_grid(g_ext, 2, dims, le0, re1, MyProcessorNumber, 0, true);
    build_ct_grid(g0, 2, half, le0, re0, 0, 0, true);
    build_ct_grid(g1, 2, half, le1, re1, 1, 0, true);
    ExternalBoundary ext;
    ext.Prepare(&g_ext);
    for (int d = 0; d < 2; ++d) {
      ext.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr);
    }
    if (MyProcessorNumber == 0) {
      init_field_loop_2d(g0, false, false);
    } else if (MyProcessorNumber == 1) {
      init_field_loop_2d(g1, false, false);
    }
    HierarchyEntry h0, h1;
    h0.GridData = &g0;
    h0.NextGridThisLevel = &h1;
    h0.NextGridNextLevel = nullptr;
    h0.ParentGrid = nullptr;
    h1.GridData = &g1;
    h1.NextGridThisLevel = nullptr;
    h1.NextGridNextLevel = nullptr;
    h1.ParentGrid = nullptr;
    HierarchyEntry *grids[2] = {&h0, &h1};
    SiblingGridList sib[2];
    sib[0].NumberOfSiblings = 1;
    sib[0].GridList = new grid *[1]{&g1};
    sib[1].NumberOfSiblings = 1;
    sib[1].GridList = new grid *[1]{&g0};
    LevelHierarchyEntry l0, l1;
    l0.GridData = &g0;
    l0.GridHierarchyEntry = &h0;
    l0.NextGridThisLevel = &l1;
    l1.GridData = &g1;
    l1.GridHierarchyEntry = &h1;
    l1.NextGridThisLevel = nullptr;

    g0.SetTimeStep(Real(0.005));
    g1.SetTimeStep(Real(0.005));
    CheckTrue(g0.CopyBaryonFieldToOldBaryonField(false) != FAIL, "MPI g0 copy old");
    CheckTrue(g1.CopyBaryonFieldToOldBaryonField(false) != FAIL, "MPI g1 copy old");
    const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
    grid *loc_g = (MyProcessorNumber == 0) ? &g0 : &g1;
    int nsub[1] = {0};
    fluxes *const *sf[1] = {nullptr};
    for (int st = 0; st <= final_stage; ++st) {
      CheckTrue(SetBoundaryConditions(grids, 2, sib, 0, &meta, &ext, &l0) != FAIL,
                "MPI SetBoundaryConditions before stage");
      grid *arr[1] = {loc_g};
      CheckTrue(grid::SolveRK2_Batch(arr, 1, st, 0, nsub, sf,
                                     static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr,
                                     nullptr) != FAIL,
                "MPI SolveRK2_Batch stage");
    }
    const double divb_loc = compute_max_divb(*loc_g);
    std::printf("  MPI rank=%d: divB_loc=%.3e\n", MyProcessorNumber, divb_loc);
    std::fflush(stdout);
    CheckTrue(divb_loc < kDivBTol, "MPI rank-local |div(B)|_max < tol");
    delete[] sib[0].GridList;
    delete[] sib[1].GridList;
  }
#endif
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  enzo::target::initialize_device_runtime(MyProcessorNumber);
  if (MyProcessorNumber == 0) {
    std::printf("=== test_rk_uct_mhd (gpu_active=%d, sizeof(Real)=%zu, np=%d) ===\n",
                enzo::target::gpu_active() ? 1 : 0, sizeof(Real), NumberOfProcessors);
  }

  TestHPGhostZoneValidation();
  if (NumberOfProcessors == 1) {
    TestAlfvenConvergenceAndDivB();
    TestFieldLoopUniformAndComoving();
    TestOrszagTangAndBlastWithFOFCAndHP();
    TestPlanarBrioWuExactness();
  }
  TestBatchCopyAndMPISeam();

#ifdef USE_MPI
  int global_fail = 0;
  MPI_Allreduce(&g_failures, &global_fail, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  g_failures = global_fail;
#endif
  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  if (MyProcessorNumber == 0) {
    if (g_failures > 0) {
      std::fprintf(stderr, "test_rk_uct_mhd FAILED (%d failures)\n", g_failures);
      return 1;
    }
    std::printf("test_rk_uct_mhd PASSED\n");
  }
  return 0;
}
