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
#include <limits>
#include <vector>

#define DEFINE_STORAGE
#include "preincludes.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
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
#include "phys_constants.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif
#undef DEFINE_STORAGE

#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoLevelPipeline.h"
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
int ComputeHPOrderAndImpedanceHierarchy(LevelHierarchyEntry *LevelArray[],
                                        const TopGridData *MetaData);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
#ifdef TRANSFER
int RestartPhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int RadiativeTransferReadParameters(FILE *fptr);
#endif
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
void MHDCTSetupFieldLabels(void);
void my_exit(int status) {
  std::exit(status);
}

namespace {

inline constexpr double kTwoPi = 6.283185307179586476925286766559;
inline constexpr double kDivBTol = (sizeof(Real) == 4) ? 2.0e-5 : 1.0e-12;
inline constexpr double kParityTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-11;

int g_failures = 0;
bool g_cosmo_table_initialized = false;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void ensure_cosmology_table_initialized() {
  if (!g_cosmo_table_initialized) {
    CheckTrue(InitializeCosmologyTable() != FAIL, "InitializeCosmologyTable succeeded");
    g_cosmo_table_initialized = true;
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
  // Re-center active cells with symmetric 4th-order stencil once MagneticField ghosts are valid,
  // then wrap all BaryonField ghost zones (including outermost rings) from active cells.
  if (MHD_CT_Method == CT_FourthOrder) {
    int act_s[3] = {s[0], s[1], s[2]};
    int act_e[3] = {e[0], e[1], e[2]};
    g.CenterMagneticField(act_s, act_e);
  }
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

struct AlfvenErrors {
  double err_bz = 0.0;
  double err_vz = 0.0;
  double err_bx = 0.0;
};

// Compute L1 errors of B_z, v_z, and B_x on a 2D oblique Alfven wave after advancing by t_final.
AlfvenErrors run_alfven_2d_error(int N, int ct_method, int recon, bool use_transverse, int nsteps) {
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
  AlfvenErrors out{err_bz * inv_n2, err_vz * inv_n2, err_bx * inv_n2};
  std::printf("    [N=%d ct=%d recon=%d trans=%d] err_bz=%.3e err_vz=%.3e err_bx=%.3e\n", N,
              ct_method, recon, use_transverse ? 1 : 0, out.err_bz, out.err_vz, out.err_bx);
  std::fflush(stdout);
  return out;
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
  const auto err_plm = run_alfven_2d_error(16, CT_UCT_HLLD, PLM, false, 20);
  const auto err_w5_1d_16 = run_alfven_2d_error(16, CT_FourthOrder, WENO5, false, 20);
  const auto err_w5_1d_32 = run_alfven_2d_error(32, CT_FourthOrder, WENO5, false, 40);
  const auto err_ct4_16 = run_alfven_2d_error(16, CT_FourthOrder, WENO5, true, 20);
  const auto err_ct4_32 = run_alfven_2d_error(32, CT_FourthOrder, WENO5, true, 40);
  const auto err_ct4_64 = run_alfven_2d_error(64, CT_FourthOrder, WENO5, true, 80);
  const auto err_mp5_16 = run_alfven_2d_error(16, CT_FourthOrder, MP5, true, 20);
  const auto err_mp5_32 = run_alfven_2d_error(32, CT_FourthOrder, MP5, true, 40);
  const double rate_w1d = std::log2(err_w5_1d_16.err_bz / std::max(err_w5_1d_32.err_bz, 1.0e-30));
  const double rate_weno12 = std::log2(err_ct4_16.err_bz / std::max(err_ct4_32.err_bz, 1.0e-30));
  const double rate_weno23 = std::log2(err_ct4_32.err_bz / std::max(err_ct4_64.err_bz, 1.0e-30));
  const double rate_bx12 = std::log2(err_ct4_16.err_bx / std::max(err_ct4_32.err_bx, 1.0e-30));
  const double rate_bx23 = std::log2(err_ct4_32.err_bx / std::max(err_ct4_64.err_bx, 1.0e-30));
  const double rate_mp5 = std::log2(err_mp5_16.err_bz / std::max(err_mp5_32.err_bz, 1.0e-30));
  const double rate_mp5_bx = std::log2(err_mp5_16.err_bx / std::max(err_mp5_32.err_bx, 1.0e-30));
  std::printf(
      "  2D Alfven: plm16=%.3e w5_1d=%.3e->%.3e (%.2f) w5_4th_bz=%.3e->%.3e->%.3e (%.2f, %.2f) "
      "w5_4th_bx=%.3e->%.3e->%.3e (%.2f, %.2f) mp5_4th=%.3e->%.3e (bz=%.2f bx=%.2f)\n",
      err_plm.err_bz, err_w5_1d_16.err_bz, err_w5_1d_32.err_bz, rate_w1d, err_ct4_16.err_bz,
      err_ct4_32.err_bz, err_ct4_64.err_bz, rate_weno12, rate_weno23, err_ct4_16.err_bx,
      err_ct4_32.err_bx, err_ct4_64.err_bx, rate_bx12, rate_bx23, err_mp5_16.err_bz,
      err_mp5_32.err_bz, rate_mp5, rate_mp5_bx);
  std::fflush(stdout);
  CheckTrue(err_ct4_16.err_bz < err_plm.err_bz, "CT_FourthOrder + WENO5 beats 2nd-order PLM (Bz)");
  CheckTrue(err_ct4_16.err_bx < err_plm.err_bx, "CT_FourthOrder + WENO5 beats 2nd-order PLM (Bx)");
  CheckTrue(err_mp5_16.err_bz < err_plm.err_bz, "CT_FourthOrder + MP5 beats 2nd-order PLM (Bz)");
  CheckTrue(rate_weno23 > 2.5 || rate_weno12 > 2.5 || rate_mp5 > 2.5,
            "CT_FourthOrder achieves >2.5x convergence rate on Bz");
  CheckTrue(rate_bx12 > 2.8,
            "CT_FourthOrder achieves >2.8x convergence rate on staggered Bx (N=16->32)");
  if constexpr (sizeof(Real) >= 8) {
    CheckTrue(rate_bx23 > 2.8,
              "CT_FourthOrder achieves >2.8x convergence rate on staggered Bx (N=32->64)");
  } else {
    // At N=64 in FP32, O(1) guide field B_x=1/sqrt(2) hits ~2e-6 floating-point roundoff floor.
    CheckTrue(err_ct4_64.err_bx < err_ct4_32.err_bx,
              "CT_FourthOrder FP32 staggered Bx error decreases from N=32 to N=64");
  }
  CheckTrue(rate_mp5_bx > 2.8, "CT_FourthOrder + MP5 achieves >2.8x convergence rate on Bx");
}

// Verify C2 fixes directly on quadratic polynomial fields:
//   (a) 2D Jensen commutator (v_y = x, B_x = x -> E_z = x^2 exact at edges under deconv=1)
//   (b) 3D longitudinal quadratic (v_y = z, B_x = z -> <E_z>_k = z_k^2 + dz^2/12 without
//       double +(1/24) Delta_z^2 averaging under use_transverse_lap = 1 AND = 0).
void TestCT4QuadraticAnd3DLongitudinalAccuracy() {
  using namespace enzo::rk;
  const double q_tol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12;

  // (a) 2D non-planar Jensen commutator test: v_y = x, B_x = x => E_z(x, y) = x^2.
  {
    const int N = 8;
    const int ngh = 4;
    const int dim = N + 2 * ngh;
    const double h = 1.0 / static_cast<double>(N);
    RkGridDesc gd{};
    gd.rank = 2;
    gd.dims[0] = dim;
    gd.dims[1] = dim;
    gd.dims[2] = 1;
    gd.start[0] = ngh;
    gd.start[1] = ngh;
    gd.start[2] = 0;
    gd.end[0] = ngh + N - 1;
    gd.end[1] = ngh + N - 1;
    gd.end[2] = 0;
    gd.active[0] = N;
    gd.active[1] = N;
    gd.active[2] = 1;
    gd.eff_nghost = ngh;
    gd.ct_emf_pad = 2;
    gd.baryon_stride = static_cast<std::size_t>(dim * dim);
    RkStageParams sp{};
    sp.eq = make_rk_eq_layout(true, false, false, 0, 0, 0, true);
    sp.ct_method = CT_FourthOrder;
    sp.use_transverse_lap = 1;
    sp.fallback = 0;
    sp.small_rho = Real(1.0e-12);
    for (int f = 0; f < 8; ++f) {
      gd.bf_map[f] = f;
    }
    std::vector<Real> bslab(std::size_t(8) * gd.baryon_stride, Real(0.0));
    gd.baryon_slab = bslab.data();
    for (int j = 0; j < dim; ++j) {
      for (int i = 0; i < dim; ++i) {
        const double x = (static_cast<double>(i - ngh) + 0.5) * h;
        const std::size_t idx = ct::cell_index_ct(gd, i, j, 0);
        bslab[std::size_t(0) * gd.baryon_stride + idx] = Real(1.0);
        bslab[std::size_t(sp.eq.ivy) * gd.baryon_stride + idx] = static_cast<Real>(x);
        bslab[std::size_t(sp.eq.iBx) * gd.baryon_stride + idx] = static_cast<Real>(x);
      }
    }
    std::size_t emf_tot = 0;
    for (int ax = 0; ax < 2; ++ax) {
      gd.ct_emf_offset[ax] = emf_tot;
      gd.ct_emf_dims[ax][0] = (ax == 0) ? (N + 1) : (N + 4);
      gd.ct_emf_dims[ax][1] = (ax == 1) ? (N + 1) : (N + 4);
      gd.ct_emf_dims[ax][2] = 1;
      gd.ct_emf_size[ax] = gd.ct_emf_dims[ax][0] * gd.ct_emf_dims[ax][1];
      emf_tot += std::size_t(3) * static_cast<std::size_t>(gd.ct_emf_size[ax]);
    }
    std::vector<Real> emf_buf(emf_tot, Real(0.0));
    // x-face at x_f = (i - ngh)*h has exact transverse-y average <E_z>_y = x_f^2.
    for (int p_y = gd.start[1] - 2; p_y <= gd.end[1] + 2; ++p_y) {
      for (int f_x = 0; f_x <= N; ++f_x) {
        const double xf = static_cast<double>(f_x) * h;
        ct::store_ct_face_emf(gd, 0, f_x, p_y, 0, Real(0.0), static_cast<Real>(-xf * xf), Real(0.0),
                              emf_buf.data());
      }
    }
    // y-face at cell x_i has exact transverse-x average <E_z>_x = x_i^2 + h^2 / 12.
    for (int p_x = gd.start[0] - 2; p_x <= gd.end[0] + 2; ++p_x) {
      const double xc = (static_cast<double>(p_x - ngh) + 0.5) * h;
      const double ez_avg = xc * xc + h * h / 12.0;
      for (int f_y = 0; f_y <= N; ++f_y) {
        ct::store_ct_face_emf(gd, 1, f_y, 0, p_x, Real(0.0), Real(0.0), static_cast<Real>(ez_avg),
                              emf_buf.data());
      }
    }
    const int ei = ngh + N / 2;
    const int ej = ngh + N / 2;
    const double xe = static_cast<double>(ei - ngh) * h;
    const double got =
        static_cast<double>(ct::compute_ct_edge_emf_pt(gd, sp, 2, ei, ej, 0, emf_buf.data()));
    CheckNear(got, xe * xe, q_tol, "CT4 2D Jensen commutator E_z(v_y=x, B_x=x) == x_e^2");
  }

  // (b) 3D longitudinal quadratic test: v_y = z, B_x = z => exact <E_z>_k = z_k^2 + h^2 / 12.
  for (int use_trans : {1, 0}) {
    const int N = 6;
    const int ngh = 4;
    const int dim = N + 2 * ngh;
    const double h = 1.0 / static_cast<double>(N);
    RkGridDesc gd{};
    gd.rank = 3;
    gd.dims[0] = dim;
    gd.dims[1] = dim;
    gd.dims[2] = dim;
    for (int d = 0; d < 3; ++d) {
      gd.start[d] = ngh;
      gd.end[d] = ngh + N - 1;
      gd.active[d] = N;
    }
    gd.eff_nghost = ngh;
    gd.ct_emf_pad = 2;
    gd.dt = Real(1.0);
    gd.a_stage = FLOAT(1.0);
    gd.baryon_stride = static_cast<std::size_t>(dim * dim * dim);
    RkStageParams sp{};
    sp.eq = make_rk_eq_layout(true, false, false, 0, 0, 0, true);
    sp.ct_method = CT_FourthOrder;
    sp.use_transverse_lap = use_trans;
    sp.fallback = 0;
    sp.comoving = 0;
    sp.small_rho = Real(1.0e-12);
    for (int f = 0; f < 8; ++f) {
      gd.bf_map[f] = f;
    }
    std::vector<Real> bslab(std::size_t(8) * gd.baryon_stride, Real(0.0));
    gd.baryon_slab = bslab.data();
    for (int k = 0; k < dim; ++k) {
      const double z = (static_cast<double>(k - ngh) + 0.5) * h;
      for (int j = 0; j < dim; ++j) {
        for (int i = 0; i < dim; ++i) {
          const std::size_t idx = ct::cell_index_ct(gd, i, j, k);
          bslab[std::size_t(0) * gd.baryon_stride + idx] = Real(1.0);
          bslab[std::size_t(sp.eq.ivy) * gd.baryon_stride + idx] = static_cast<Real>(z);
          bslab[std::size_t(sp.eq.iBx) * gd.baryon_stride + idx] = static_cast<Real>(z);
        }
      }
    }
    std::size_t emf_tot = 0;
    for (int ax = 0; ax < 3; ++ax) {
      gd.ct_emf_offset[ax] = emf_tot;
      gd.ct_emf_dims[ax][0] = (ax == 0) ? (N + 1) : (N + 4);
      gd.ct_emf_dims[ax][1] = (ax == 1) ? (N + 1) : (N + 4);
      gd.ct_emf_dims[ax][2] = (ax == 2) ? (N + 1) : (N + 4);
      gd.ct_emf_size[ax] = gd.ct_emf_dims[ax][0] * gd.ct_emf_dims[ax][1] * gd.ct_emf_dims[ax][2];
      emf_tot += std::size_t(3) * static_cast<std::size_t>(gd.ct_emf_size[ax]);
    }
    std::vector<Real> emf_buf(emf_tot, Real(0.0));
    // Populate x-face (ax=0) and y-face (ax=1) E_z:
    //   use_trans=1: 2D face average <z^2>_k = z_k^2 + h^2/12
    //   use_trans=0: pointwise z_k^2 (averaged longitudinally by finalize_ct_edge_emf).
    for (int p2 = gd.start[2] - 2; p2 <= gd.end[2] + 2; ++p2) {
      const double zk = (static_cast<double>(p2 - ngh) + 0.5) * h;
      const double ez = zk * zk + (use_trans ? (h * h / 12.0) : 0.0);
      for (int p1 = gd.start[1] - 2; p1 <= gd.end[1] + 2; ++p1) {
        for (int f_x = 0; f_x <= N; ++f_x) {
          ct::store_ct_face_emf(gd, 0, f_x, p1, p2, Real(0.0), static_cast<Real>(-ez), Real(0.0),
                                emf_buf.data());
        }
      }
    }
    for (int p0 = gd.start[0] - 2; p0 <= gd.end[0] + 2; ++p0) {
      for (int p2 = gd.start[2] - 2; p2 <= gd.end[2] + 2; ++p2) {
        const double zk = (static_cast<double>(p2 - ngh) + 0.5) * h;
        const double ez = zk * zk + (use_trans ? (h * h / 12.0) : 0.0);
        for (int f_y = 0; f_y <= N; ++f_y) {
          ct::store_ct_face_emf(gd, 1, f_y, p2, p0, Real(0.0), Real(0.0), static_cast<Real>(ez),
                                emf_buf.data());
        }
      }
    }
    const int pad_long = (use_trans == 0) ? 1 : 0;
    int pt_lo[3] = {}, pt_hi[3] = {};
    ct::ct_active_edge_bounds(gd, 2, pad_long, pt_lo, pt_hi);
    const std::size_t n_pt = static_cast<std::size_t>(pt_hi[0] - pt_lo[0] + 1) *
                             static_cast<std::size_t>(pt_hi[1] - pt_lo[1] + 1) *
                             static_cast<std::size_t>(pt_hi[2] - pt_lo[2] + 1);
    gd.ct_estage_offset[2] = 0;
    std::vector<Real> e_pt(n_pt, Real(0.0));
    std::vector<Real> e_st(n_pt, Real(0.0));
    for (int k = pt_lo[2]; k <= pt_hi[2]; ++k) {
      for (int j = pt_lo[1]; j <= pt_hi[1]; ++j) {
        for (int i = pt_lo[0]; i <= pt_hi[0]; ++i) {
          e_pt[ct::ct_edge_buf_index(pt_lo, pt_hi, i, j, k)] =
              ct::compute_ct_edge_emf_pt(gd, sp, 2, i, j, k, emf_buf.data());
        }
      }
    }
    const int ei = ngh + N / 2, ej = ngh + N / 2, ek = ngh + N / 2;
    ct::finalize_ct_edge_emf(gd, sp, 2, ei, ej, ek, pad_long, e_pt.data(), e_st.data());
    int st_lo[3] = {}, st_hi[3] = {};
    ct::ct_active_edge_bounds(gd, 2, 0, st_lo, st_hi);
    const double zk = (static_cast<double>(ek - ngh) + 0.5) * h;
    const double exact_avg = zk * zk + h * h / 12.0;
    const double got = static_cast<double>(e_st[ct::ct_edge_buf_index(st_lo, st_hi, ei, ej, ek)]);
    CheckNear(got, exact_avg, q_tol,
              use_trans ? "CT4 3D longitudinal <E_z> (trans=1) exact (no double averaging)"
                        : "CT4 3D longitudinal <E_z> (trans=0) exact");
  }
  std::printf("  CT4 2D Jensen + 3D longitudinal quadratic checks passed\n");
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
    ensure_cosmology_table_initialized();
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
  CheckTrue(enzo::hp::required_active_ghosts(enzo::hp::kOrderPC, p, CT_FourthOrder) == 4,
            "CT_FourthOrder required_active_ghosts(kOrderPC) >= 4");
  CheckTrue(enzo::hp::required_active_ghosts(enzo::hp::kOrderPLM, p, CT_FourthOrder) == 4,
            "CT_FourthOrder required_active_ghosts(kOrderPLM) >= 4");
  p.use_fofc = 1;
  ngh = 3;
  enzo::hp::ValidateAndNormalizeHPParams(p, ngh, MHD_Li, PLM, CT_FourthOrder);
  CheckTrue(ngh >= 5, "CT_FourthOrder + FOFC requires >= 5 ghost zones");
  CheckTrue(enzo::hp::required_active_ghosts(enzo::hp::kOrderPLM, p, CT_FourthOrder) == 5,
            "CT_FourthOrder + FOFC required_active_ghosts(kOrderPLM) >= 5");
}

// Verify C1 (exact discrete conservation when FOFC triggers under CT) and C6 (HP trimmed ghost
// floor for CT_FourthOrder + survival against NaN-poisoned unpopulated outer ghost rings).
void TestFOFCActiveConservationAndPoisonedHalos() {
  const double cons_tol = (sizeof(Real) == 4) ? 2.0e-4 : 1.0e-12;
  // (a) C1: High-contrast 2D MHD blast (p = 1000 -> 1e-4, B = (3, 2, 0.5)) triggers FOFC.
  {
    TopGridData meta;
    const int dims[3] = {16, 16, 1};
    init_ct_meta(meta, 2, dims, CT_FourthOrder, WENO5, HLLD, 2, 5);
    HPParams.use_fofc = 1;
    HPParams.use_transverse_laplacian = 0;
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 2, dims, le, re);
    std::fill_n(g.GetMagneticFieldHost(0), g.GetMagneticSize(0), Real(3.0));
    std::fill_n(g.GetMagneticFieldHost(1), g.GetMagneticSize(1), Real(2.0));
    std::fill_n(g.GetMagneticFieldHost(2), g.GetMagneticSize(2), Real(0.5));
    g.CenterMagneticField();
    const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1);
    const double gm1 = static_cast<double>(Gamma) - 1.0;
    const double b2_half = 0.5 * (9.0 + 4.0 + 0.25);
    for (int j = 0; j < d1; ++j) {
      const double y =
          static_cast<double>(g.GetCellLeftEdge(1, j) + FLOAT(0.5) * g.GetCellWidth(1, j)) - 0.5;
      for (int i = 0; i < d0; ++i) {
        const double x =
            static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i)) - 0.5;
        const int idx = j * d0 + i;
        const double r = std::sqrt(x * x + y * y);
        const double rho = (r < 0.14) ? 1.0 : 0.2;
        const double p = (r < 0.14) ? 1000.0 : 1.0e-4;
        g.AccessBaryonField(0)[idx] = static_cast<Real>(rho);
        g.AccessBaryonField(2)[idx] = Real(0.0);
        g.AccessBaryonField(3)[idx] = Real(0.0);
        g.AccessBaryonField(4)[idx] = Real(0.0);
        g.AccessBaryonField(1)[idx] = static_cast<Real>(p / (rho * gm1) + b2_half / rho);
      }
    }
    fill_periodic_ghosts_host(g);
    auto totals = [&](double &mass, double &etot) {
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      mass = 0.0;
      etot = 0.0;
      for (int j = g.GetGridStartIndex(1); j <= g.GetGridEndIndex(1); ++j) {
        for (int i = g.GetGridStartIndex(0); i <= g.GetGridEndIndex(0); ++i) {
          const int idx = j * d0 + i;
          const double r = static_cast<double>(g.AccessBaryonField(0)[idx]);
          mass += r;
          etot += r * static_cast<double>(g.AccessBaryonField(1)[idx]);
        }
      }
    };
    double m0 = 0.0, e0 = 0.0, m1 = 0.0, e1 = 0.0;
    totals(m0, e0);
    run_single_rk_step(g, Real(5.0e-4));
    totals(m1, e1);
    const double rel_dm = std::fabs(m1 - m0) / std::max(m0, 1.0e-30);
    const double rel_de = std::fabs(e1 - e0) / std::max(e0, 1.0e-30);
    const double divb = compute_max_divb(g);
    CheckTrue(rel_dm < cons_tol, "Active-FOFC CT blast conserves total mass");
    CheckTrue(rel_de < cons_tol, "Active-FOFC CT blast conserves total energy");
    CheckTrue(divb < kDivBTol, "Active-FOFC CT blast preserves |div(B)| < tol");
    std::printf("  FOFC active conservation: rel_dM=%.3e rel_dE=%.3e divB=%.3e\n", rel_dm, rel_de,
                divb);
  }

  // (b) C6: UseHPRefinement=1 + HPTrimActiveGhostZones=1 + CT_FourthOrder + poisoned outer ring.
  {
    TopGridData meta;
    const int dims[3] = {16, 16, 1};
    init_ct_meta(meta, 2, dims, CT_FourthOrder, WENO5, HLLD, 2, 6);
    HPParams.enabled = 1;
    HPParams.trim_active_ghosts = 1;
    HPParams.use_fofc = 0;
    HPParams.use_transverse_laplacian = 1;
    HPParams.min_order = enzo::hp::kOrderPLM;
    HPParams.max_order = enzo::hp::kOrderHigh;
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    build_ct_grid(g, 2, dims, le, re);
    init_field_loop_2d(g, false);
    // Inject a sharp density jump so the HP sensor drops the patch to kOrderPLM.
    const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1);
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        if (i >= g.GetGridStartIndex(0) + 6 && i <= g.GetGridStartIndex(0) + 10) {
          g.AccessBaryonField(0)[j * d0 + i] = Real(5.0);
        }
      }
    }
    fill_periodic_ghosts_host(g);
    CheckTrue(g.ComputeHPSmoothnessAndOrder() != FAIL, "C6 ComputeHPSmoothnessAndOrder");
    CheckTrue(g.GetActiveGhostZones() >= 4, "C6 CT_FourthOrder keeps ActiveGhostZones >= 4");
    CheckTrue(g.GetEffectiveGhostZones() == 4, "C6 CT_FourthOrder sets EffectiveGhostZones == 4");

    // Poison outermost ghost rings (i/j == 0 and dim-1, outside eff_nghost=4 of ngh=6) with NaN.
    const Real qnan = std::numeric_limits<Real>::quiet_NaN();
    g.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                    enzo::target::AccessMode::kReadWrite);
    for (int f = 0; f < 8; ++f) {
      Real *arr = g.AccessBaryonField(f);
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          if (i < 2 || i >= d0 - 2 || j < 2 || j >= d1 - 2) {
            arr[j * d0 + i] = qnan;
          }
        }
      }
    }
    for (int f = 0; f < 3; ++f) {
      const int md0 = g.GetMagneticDim(f, 0), md1 = g.GetMagneticDim(f, 1);
      Real *bf = g.GetMagneticFieldHost(f);
      for (int j = 0; j < md1; ++j) {
        for (int i = 0; i < md0; ++i) {
          if (i < 2 || i >= md0 - 2 || j < 2 || j >= md1 - 2) {
            bf[j * md0 + i] = qnan;
          }
        }
      }
    }
    g.SetTimeStep(Real(0.002));
    CheckTrue(g.CopyBaryonFieldToOldBaryonField(false) != FAIL, "C6 copy old");
    grid *gs[1] = {&g};
    int nsub[1] = {0};
    fluxes *const *sf[1] = {nullptr};
    CheckTrue(
        grid::SolveRK2_Batch(gs, 1, 0, 0, nsub, sf, static_cast<int>(enzo::rk::RkRegionMode::kFull),
                             nullptr, nullptr) != FAIL,
        "C6 SolveRK2_Batch survives NaN-poisoned unpopulated outer ghost rings");
    CheckTrue(g.CenterMagneticField() != FAIL, "C6 CenterMagneticField respects eff_nghost");
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    bool active_finite = true;
    for (int j = g.GetGridStartIndex(1); j <= g.GetGridEndIndex(1); ++j) {
      for (int i = g.GetGridStartIndex(0); i <= g.GetGridEndIndex(0); ++i) {
        for (int f = 0; f < 8; ++f) {
          if (!std::isfinite(static_cast<double>(g.AccessBaryonField(f)[j * d0 + i]))) {
            active_finite = false;
          }
        }
      }
    }
    CheckTrue(active_finite, "C6 active cells remain finite with poisoned outer ghost rings");
    CheckTrue(compute_max_divb(g) < kDivBTol, "C6 |div(B)|_max < tol with poisoned outer rings");
    std::printf("  C6 HP trimmed ghosts (eff=%d/ngh=6) + NaN outer ring: passed\n",
                g.GetEffectiveGhostZones());
  }
}

// Verify C3: 3-way ComputeTimeStep parity (host, single-grid GPU, and ComputeTimeStepBatched)
// on RK-UCT MHD_Li with non-zero GridVelocity and a ghost-cell fast-wave spike.
void TestComputeTimeStepThreeWayParity() {
  TopGridData meta;
  const int dims[3] = {12, 12, 1};
  init_ct_meta(meta, 2, dims, CT_UCT_HLLD, PLM, HLLD, 2, 3);
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  build_ct_grid(g, 2, dims, le, re);
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  init_field_loop_2d(g, false);
  // Place a high-velocity / high-B spike inside a ghost cell (i=1, j=1) so full_grid vs
  // active-only differs dramatically, and RK-UCT max-eigenvalue differs from legacy mhd_dt.F.
  const int d0 = g.GetGridDimension(0);
  const int gidx = 1 * d0 + 1;
  g.AccessBaryonField(2)[gidx] = Real(7.5);
  g.AccessBaryonField(3)[gidx] = Real(-4.0);
  g.AccessBaryonField(5)[gidx] = Real(5.0);
  g.AccessBaryonField(1)[gidx] = Real(80.0);

  const auto prev_mode = enzo::target::device_mode();
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  const Real dt_host = g.ComputeTimeStep();
  HierarchyEntry he{};
  he.GridData = &g;
  HierarchyEntry *arr[1] = {&he};
  const Real dt_batch_cpu = g.ComputeTimeStepBatched(arr, 1, 0);
  CheckNear(static_cast<double>(dt_batch_cpu), static_cast<double>(dt_host), kParityTol,
            "C3 ComputeTimeStepBatched (CPU) matches host ComputeTimeStep");

  enzo::target::set_device_mode(prev_mode);
  if (enzo::target::gpu_active()) {
    g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real dt_gpu_single = g.ComputeTimeStep();
    const Real dt_gpu_batch = g.ComputeTimeStepBatched(arr, 1, 0);
    CheckNear(static_cast<double>(dt_gpu_single), static_cast<double>(dt_host), kParityTol,
              "C3 single-grid GPU ComputeTimeStep matches host ComputeTimeStep");
    CheckNear(static_cast<double>(dt_gpu_batch), static_cast<double>(dt_host), kParityTol,
              "C3 ComputeTimeStepBatched (GPU) matches host ComputeTimeStep");
    std::printf("  C3 CFL 3-way parity: host=%.8e gpu_single=%.8e gpu_batch=%.8e\n",
                static_cast<double>(dt_host), static_cast<double>(dt_gpu_single),
                static_cast<double>(dt_gpu_batch));
  } else {
    std::printf("  C3 CFL CPU parity: host=%.8e batch=%.8e\n", static_cast<double>(dt_host),
                static_cast<double>(dt_batch_cpu));
  }

  // Verify HP-trimmed effective ghost zones (eff=2 < ngh=5) ignore unpopulated outer ghost rings.
  {
    TopGridData meta_hp;
    const int dims_hp[3] = {12, 12, 1};
    init_ct_meta(meta_hp, 2, dims_hp, CT_UCT_HLLD, PLM, HLLD, 2, 5);
    grid g_hp;
    build_ct_grid(g_hp, 2, dims_hp, le, re);
    g_hp.SetHydroParameters(Real(0.4), 0, 0, 0);
    init_field_loop_2d(g_hp, false);
    g_hp.SetEffectiveGhostZones(2);
    // Inject extreme Alfven spike in unpopulated outer ghost cell (0, 0) outside [s-2, e+2].
    const int d0_hp = g_hp.GetGridDimension(0);
    const int outer_idx = 0;
    g_hp.AccessBaryonField(0)[outer_idx] = Real(1.0e-8);
    g_hp.AccessBaryonField(5)[outer_idx] = Real(100.0);
    g_hp.AccessBaryonField(1)[outer_idx] = Real(1.0e12);
    // Keep a smooth baseline copy with unperturbed (0, 0) to confirm exact invariance.
    grid g_ref_hp;
    build_ct_grid(g_ref_hp, 2, dims_hp, le, re);
    g_ref_hp.SetHydroParameters(Real(0.4), 0, 0, 0);
    init_field_loop_2d(g_ref_hp, false);
    g_ref_hp.SetEffectiveGhostZones(2);
    CheckTrue(d0_hp == g_ref_hp.GetGridDimension(0), "C3 HP trimmed dim sanity");

    const auto saved_mode = enzo::target::device_mode();
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    const Real dt_ref_cpu = g_ref_hp.ComputeTimeStep();
    const Real dt_hp_cpu = g_hp.ComputeTimeStep();
    HierarchyEntry he_hp{};
    he_hp.GridData = &g_hp;
    HierarchyEntry *arr_hp[1] = {&he_hp};
    const Real dt_hp_batch_cpu = g_hp.ComputeTimeStepBatched(arr_hp, 1, 0);
    CheckNear(static_cast<double>(dt_hp_cpu), static_cast<double>(dt_ref_cpu), kParityTol,
              "C3 HP trimmed host ComputeTimeStep ignores unpopulated outer ghost ring");
    CheckNear(static_cast<double>(dt_hp_batch_cpu), static_cast<double>(dt_ref_cpu), kParityTol,
              "C3 HP trimmed ComputeTimeStepBatched (CPU) ignores outer ghost ring");
    enzo::target::set_device_mode(saved_mode);
    if (enzo::target::gpu_active()) {
      g_hp.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real dt_hp_gpu_single = g_hp.ComputeTimeStep();
      const Real dt_hp_gpu_batch = g_hp.ComputeTimeStepBatched(arr_hp, 1, 0);
      CheckNear(static_cast<double>(dt_hp_gpu_single), static_cast<double>(dt_ref_cpu), kParityTol,
                "C3 HP trimmed single-grid GPU ComputeTimeStep ignores outer ghost ring");
      CheckNear(static_cast<double>(dt_hp_gpu_batch), static_cast<double>(dt_ref_cpu), kParityTol,
                "C3 HP trimmed ComputeTimeStepBatched (GPU) ignores outer ghost ring");
    }
  }
}

// Verify C4: SSPRK3 stage == 1 LLF fallback under ComovingCoordinates preserves exact
// mass conservation, |div(B)| == 0, and exact MHD_UpdateMagneticField parity.
void TestSSPRK3Stage1FallbackComovingParity() {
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
  ensure_cosmology_table_initialized();
  CheckTrue(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) != FAIL,
            "C4 CosmologyComputeTimeFromRedshift");
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  build_ct_grid(g, 2, dims, le, re);
  init_field_loop_2d(g, true);
  const int d0 = g.GetGridDimension(0);
  auto total_mass = [&]() -> double {
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    double m = 0.0;
    for (int j = g.GetGridStartIndex(1); j <= g.GetGridEndIndex(1); ++j) {
      for (int i = g.GetGridStartIndex(0); i <= g.GetGridEndIndex(0); ++i) {
        m += static_cast<double>(g.AccessBaryonField(0)[j * d0 + i]);
      }
    }
    return m;
  };
  const double m0 = total_mass();
  const Real dt = Real(0.02);
  g.SetTimeStep(dt);
  CheckTrue(g.CopyBaryonFieldToOldBaryonField(false) != FAIL, "C4 copy old");
  grid *gs[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sf[1] = {nullptr};

  // Stage 0 normal.
  CheckTrue(
      grid::SolveRK2_Batch(gs, 1, 0, 0, nsub, sf, static_cast<int>(enzo::rk::RkRegionMode::kFull),
                           nullptr, nullptr) != FAIL,
      "C4 SSPRK3 stage 0");
  fill_periodic_ghosts_host(g);
  // Inject a negative density at one active cell to force stage 1 into zero-order LLF fallback.
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int mid_i = g.GetGridStartIndex(0) + 8;
  const int mid_j = g.GetGridStartIndex(1) + 8;
  g.AccessBaryonField(0)[mid_j * d0 + mid_i] = Real(-100.0);
  CheckTrue(
      grid::SolveRK2_Batch(gs, 1, 1, 0, nsub, sf, static_cast<int>(enzo::rk::RkRegionMode::kFull),
                           nullptr, nullptr) != FAIL,
      "C4 SSPRK3 stage 1 LLF fallback succeeded");
  fill_periodic_ghosts_host(g);
  // Stage 2 normal.
  CheckTrue(
      grid::SolveRK2_Batch(gs, 1, 2, 0, nsub, sf, static_cast<int>(enzo::rk::RkRegionMode::kFull),
                           nullptr, nullptr) != FAIL,
      "C4 SSPRK3 stage 2 after stage-1 fallback succeeded");
  fill_periodic_ghosts_host(g);
  g.SetTime(g.ReturnTime() + static_cast<FLOAT>(dt));

  const double m1 = total_mass();
  const double rel_dm = std::fabs(m1 - m0) / std::max(m0, 1.0e-30);
  const double divb = compute_max_divb(g);
  CheckTrue(rel_dm < kParityTol, "C4 SSPRK3 stage-1 fallback conserves total mass");
  CheckTrue(divb < kDivBTol, "C4 SSPRK3 stage-1 fallback preserves |div(B)| < tol");

  // Verify MHD_UpdateMagneticField reproduces B^{n+1} identically (full 1/3 + 2/3 = 1 curl).
  g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
  std::vector<Real> b0_snap(g.GetMagneticFieldHost(0),
                            g.GetMagneticFieldHost(0) + g.GetMagneticSize(0));
  std::vector<Real> b1_snap(g.GetMagneticFieldHost(1),
                            g.GetMagneticFieldHost(1) + g.GetMagneticSize(1));
  CheckTrue(g.MHD_UpdateMagneticField(0, nullptr, FALSE) != FAIL,
            "C4 MHD_UpdateMagneticField after stage-1 fallback");
  double max_diff = 0.0;
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0 + 1; ++i) {
      const int idx = j * g.GetMagneticDim(0, 0) + i;
      max_diff = std::max(
          max_diff, std::fabs(static_cast<double>(g.GetMagneticFieldHost(0)[idx] - b0_snap[idx])));
    }
  }
  for (int j = s1; j <= e1 + 1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      const int idx = j * g.GetMagneticDim(1, 0) + i;
      max_diff = std::max(
          max_diff, std::fabs(static_cast<double>(g.GetMagneticFieldHost(1)[idx] - b1_snap[idx])));
    }
  }
  CheckTrue(max_diff < kParityTol,
            "C4 comoving MHD_UpdateMagneticField matches stage-1 fallback update");
  std::printf("  C4 SSPRK3 stage-1 fallback (comoving): rel_dM=%.3e divB=%.3e update_diff=%.3e\n",
              rel_dm, divb, max_diff);
  ComovingCoordinates = 0;
}

// Verify C5: WellBalancedGravity=1 magnetohydrostatic equilibrium & ConservativeGravityEnergyFlux=1
// AMR coarse-face potential-work refluxing on RK-UCT MHD_Li.
void TestWave3HighOrderParamsAndGravityOnCT() {
  // (a) 1D magnetohydrostatic equilibrium with uniform transverse By = 0.2.
  {
    const double gx = -1.5;
    const int nact[3] = {16, 1, 1};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    double vmax[2] = {0.0, 0.0};
    for (int wb = 0; wb <= 1; ++wb) {
      TopGridData meta;
      init_ct_meta(meta, 1, nact, CT_UCT_HLLD, PLM, HLLD, 2, 3);
      SelfGravity = 1;
      HighOrderParams.well_balanced_gravity = wb;
      HighOrderParams.conservative_grav_energy = 1;
      grid g;
      build_ct_grid(g, 1, nact, le, re);
      const int d0 = g.GetGridDimension(0);
      g.AllocateAccelSlab(d0, true);
      g.InitializeGravitatingMassField(1);
      const int gdim = g.ReturnGravitatingMassFieldDimension(0);
      g.AllocatePotentialSlab(gdim, true);
      const FLOAT gle = g.ReturnGravitatingMassFieldLeftEdge(0);
      const FLOAT gdx = g.ReturnGravitatingMassFieldCellSize();
      Real *pot = g.GetPotentialFieldHost();
      for (int i = 0; i < gdim; ++i) {
        const FLOAT x = gle + (static_cast<FLOAT>(i) + FLOAT(0.5)) * gdx;
        pot[i] = static_cast<Real>(-gx * static_cast<double>(x));
      }
      Real *acc = g.GetAccelSlabHost();
      for (int i = 0; i < d0; ++i) {
        acc[i] = static_cast<Real>(gx);
      }
      const double gm1 = static_cast<double>(Gamma) - 1.0;
      const double by0 = 0.2;
      std::fill_n(g.GetMagneticFieldHost(0), g.GetMagneticSize(0), Real(0.0));
      std::fill_n(g.GetMagneticFieldHost(1), g.GetMagneticSize(1), static_cast<Real>(by0));
      std::fill_n(g.GetMagneticFieldHost(2), g.GetMagneticSize(2), Real(0.0));
      g.CenterMagneticField();
      // Discrete magnetohydrostatic equilibrium across a density jump (rho=1 -> 2 at x=0.5):
      // p[i] - p[i-1] = 0.5 * (rho[i-1] + rho[i]) * gx * dx with uniform transverse By = 0.2.
      const double dx = static_cast<double>(g.GetCellWidth(0, 0));
      std::vector<double> rho_eq(static_cast<std::size_t>(d0), 1.0);
      std::vector<double> p_eq(static_cast<std::size_t>(d0), 5.0);
      for (int i = 0; i < d0; ++i) {
        const double x =
            static_cast<double>(g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i));
        rho_eq[static_cast<std::size_t>(i)] = (x < 0.5) ? 1.0 : 2.0;
        if (i > 0) {
          p_eq[static_cast<std::size_t>(i)] =
              p_eq[static_cast<std::size_t>(i - 1)] +
              0.5 *
                  (rho_eq[static_cast<std::size_t>(i - 1)] + rho_eq[static_cast<std::size_t>(i)]) *
                  gx * dx;
        }
      }
      for (int i = 0; i < d0; ++i) {
        const double rho = rho_eq[static_cast<std::size_t>(i)];
        const double p = p_eq[static_cast<std::size_t>(i)];
        g.AccessBaryonField(0)[i] = static_cast<Real>(rho);
        g.AccessBaryonField(2)[i] = Real(0.0);
        g.AccessBaryonField(3)[i] = Real(0.0);
        g.AccessBaryonField(4)[i] = Real(0.0);
        g.AccessBaryonField(1)[i] = static_cast<Real>(p / (rho * gm1) + 0.5 * by0 * by0 / rho);
      }
      g.SetTimeStep(Real(2.0e-3));
      CheckTrue(g.CopyBaryonFieldToOldBaryonField(false) != FAIL, "C5 WB copy old");
      grid *gs[1] = {&g};
      int nsub[1] = {0};
      fluxes *const *sf[1] = {nullptr};
      for (int st = 0; st < 2; ++st) {
        CheckTrue(grid::SolveRK2_Batch(gs, 1, st, 0, nsub, sf,
                                       static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr,
                                       nullptr) != FAIL,
                  "C5 WB SolveRK2_Batch");
      }
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      double v_m = 0.0;
      for (int i = g.GetGridStartIndex(0); i <= g.GetGridEndIndex(0); ++i) {
        v_m = std::max(v_m, std::fabs(static_cast<double>(g.AccessBaryonField(2)[i])));
      }
      vmax[wb] = v_m;
    }
    const double wb_tol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12;
    CheckTrue(vmax[1] < wb_tol, "C5 WellBalancedGravity=1 preserves CT magnetohydrostatic balance");
    if constexpr (sizeof(Real) >= 8) {
      CheckTrue(vmax[0] > vmax[1] * 100.0 || vmax[0] > 1.0e-6,
                "C5 WellBalancedGravity=1 beats WB=0 on CT magnetohydrostatic balance");
    }
    std::printf("  C5 CT WellBalancedGravity: vmax(WB=0)=%.3e vmax(WB=1)=%.3e\n", vmax[0], vmax[1]);
  }

  // (b) ConservativeGravityEnergyFlux=1 AMR coarse-face potential-work refluxing on RK-UCT MHD_Li.
  {
    const int nact[3] = {16, 1, 1};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    auto run_reflux = [&](int cons_grav) -> double {
      TopGridData meta;
      init_ct_meta(meta, 1, nact, CT_UCT_HLLD, PLM, HLLD, 2, 3);
      SelfGravity = 1;
      RadiativeCooling = 0;
      FluxCorrection = 1;
      HighOrderParams.conservative_grav_energy = cons_grav;
      grid parent;
      build_ct_grid(parent, 1, nact, le, re);
      parent.InitializeGravitatingMassField(1);
      const int gdim = parent.ReturnGravitatingMassFieldDimension(0);
      parent.AllocatePotentialSlab(gdim, true);
      const FLOAT gle = parent.ReturnGravitatingMassFieldLeftEdge(0);
      const FLOAT gdx = parent.ReturnGravitatingMassFieldCellSize();
      Real *pot = parent.GetPotentialFieldHost();
      for (int i = 0; i < gdim; ++i) {
        const double x = static_cast<double>(gle + (static_cast<FLOAT>(i) + FLOAT(0.5)) * gdx);
        pot[i] = static_cast<Real>(-3.0 * x + 1.5 * x * x);
      }
      const int d0 = parent.GetGridDimension(0);
      for (int i = 0; i < d0; ++i) {
        parent.AccessBaryonField(0)[i] = Real(2.0);
        parent.AccessBaryonField(1)[i] = Real(10.0);
      }
      auto make_flx = [&]() -> fluxes * {
        auto *fl = new fluxes;
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          for (int k = 0; k < MAX_DIMENSION; ++k) {
            fl->LeftFluxStartGlobalIndex[d][k] = 0;
            fl->LeftFluxEndGlobalIndex[d][k] = 0;
            fl->RightFluxStartGlobalIndex[d][k] = 0;
            fl->RightFluxEndGlobalIndex[d][k] = 0;
          }
          for (int f = 0; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
            fl->LeftFluxes[f][d] = nullptr;
            fl->RightFluxes[f][d] = nullptr;
          }
        }
        fl->LeftFluxStartGlobalIndex[0][0] = 4;
        fl->LeftFluxEndGlobalIndex[0][0] = 4;
        fl->RightFluxStartGlobalIndex[0][0] = 11;
        fl->RightFluxEndGlobalIndex[0][0] = 11;
        for (int f = 0; f < 8; ++f) {
          fl->LeftFluxes[f][0] = new Real[1]{Real(0.0)};
          fl->RightFluxes[f][0] = new Real[1]{Real(0.0)};
        }
        return fl;
      };
      fluxes *init_f = make_flx();
      fluxes *ref_f = make_flx();
      init_f->LeftFluxes[0][0][0] = Real(0.25);
      init_f->RightFluxes[0][0][0] = Real(0.25);
      auto total_e = [&]() -> double {
        parent.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        double e = 0.0;
        for (int i = parent.GetGridStartIndex(0); i <= parent.GetGridEndIndex(0); ++i) {
          e += static_cast<double>(parent.AccessBaryonField(0)[i]) *
               static_cast<double>(parent.AccessBaryonField(1)[i]);
        }
        return e;
      };
      const double e0 = total_e();
      CheckTrue(parent.CorrectForRefinedFluxes(init_f, ref_f, nullptr, FALSE, &meta) != FAIL,
                "C5 CorrectForRefinedFluxes on RK-UCT MHD_Li");
      const double e1 = total_e();
      DeleteFluxes(init_f);
      delete init_f;
      DeleteFluxes(ref_f);
      delete ref_f;
      return e1 - e0;
    };
    const double dE_on = run_reflux(1);
    const double dE_off = run_reflux(0);
    CheckTrue(std::fabs(dE_on - dE_off) > 1.0e-3,
              "C5 ConservativeGravityEnergyFlux=1 applies potential-work reflux on RK-UCT MHD_Li");
    std::printf("  C5 CT AMR grav reflux: dE(off)=%.4e dE(on)=%.4e diff=%.4e\n", dE_off, dE_on,
                dE_on - dE_off);
  }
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
    for (int ct_m : {CT_UCT_HLLD, CT_FourthOrder}) {
      TopGridData meta;
      const int dims[3] = {16, 16, 1};
      init_ct_meta(meta, 2, dims, ct_m, WENO5, HLLD, 3, 4);
      HPParams.use_transverse_laplacian = (ct_m == CT_FourthOrder) ? 1 : 0;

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
      // Include self-siblings so periodic wrapping along y updates each grid's y ghost zones.
      sib[0].NumberOfSiblings = 2;
      sib[0].GridList = new grid *[2]{&g0, &g1};
      sib[1].NumberOfSiblings = 2;
      sib[1].GridList = new grid *[2]{&g0, &g1};
      LevelHierarchyEntry l0, l1;
      l0.GridData = &g0;
      l0.GridHierarchyEntry = &h0;
      l0.NextGridThisLevel = &l1;
      l1.GridData = &g1;
      l1.GridHierarchyEntry = &h1;
      l1.NextGridThisLevel = nullptr;

      g0.SetTimeStep(Real(0.005));
      g1.SetTimeStep(Real(0.005));
      const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
      grid *loc_g = (MyProcessorNumber == 0) ? &g0 : &g1;
      int nsub[1] = {0};
      fluxes *const *sf[1] = {nullptr};
      for (int step = 0; step < 2; ++step) {
        CheckTrue(g0.CopyBaryonFieldToOldBaryonField(false) != FAIL, "MPI g0 copy old");
        CheckTrue(g1.CopyBaryonFieldToOldBaryonField(false) != FAIL, "MPI g1 copy old");
        for (int st = 0; st <= final_stage; ++st) {
          CheckTrue(SetBoundaryConditions(grids, 2, sib, 0, &meta, &ext, &l0) != FAIL,
                    "MPI SetBoundaryConditions before stage");
          grid *arr[1] = {loc_g};
          CheckTrue(grid::SolveRK2_Batch(arr, 1, st, 0, nsub, sf,
                                         static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr,
                                         nullptr) != FAIL,
                    "MPI SolveRK2_Batch stage");
        }
      }
      CheckTrue(SetBoundaryConditions(grids, 2, sib, 0, &meta, &ext, &l0) != FAIL,
                "MPI SetBoundaryConditions post-step");
      const double divb_loc = compute_max_divb(*loc_g);
      CheckTrue(divb_loc < kDivBTol, "MPI rank-local |div(B)|_max < tol");

      // Compare each rank's half against an independent 1-rank full-domain reference solve.
      grid g_ref;
      build_ct_grid(g_ref, 2, dims, le0, re1, MyProcessorNumber, 0, true);
      init_field_loop_2d(g_ref, false, true);
      for (int step = 0; step < 2; ++step) {
        run_single_rk_step(g_ref, Real(0.005));
      }
      loc_g->RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                           enzo::target::AccessMode::kReadOnly);
      g_ref.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                          enzo::target::AccessMode::kReadOnly);
      const int ioff = (MyProcessorNumber == 0) ? 0 : 8;
      const int s0 = loc_g->GetGridStartIndex(0), e0 = loc_g->GetGridEndIndex(0);
      const int s1 = loc_g->GetGridStartIndex(1), e1 = loc_g->GetGridEndIndex(1);
      const int d0_l = loc_g->GetGridDimension(0), d0_r = g_ref.GetGridDimension(0);
      double max_b_diff = 0.0, max_rho_diff = 0.0;
      for (int j = s1; j <= e1; ++j) {
        for (int i = s0; i <= e0; ++i) {
          const int il = j * d0_l + i;
          const int ir = j * d0_r + (i + ioff);
          max_rho_diff = std::max(max_rho_diff,
                                  std::fabs(static_cast<double>(loc_g->AccessBaryonField(0)[il] -
                                                                g_ref.AccessBaryonField(0)[ir])));
          for (int b = 5; b <= 7; ++b) {
            max_b_diff = std::max(max_b_diff,
                                  std::fabs(static_cast<double>(loc_g->AccessBaryonField(b)[il] -
                                                                g_ref.AccessBaryonField(b)[ir])));
          }
        }
      }
      CheckTrue(max_rho_diff < kParityTol, "MPI vs 1-rank rho parity");
      CheckTrue(max_b_diff < kParityTol, "MPI vs 1-rank centered B parity");
      std::printf("  MPI ct=%d rank=%d: divB_loc=%.3e dRho=%.3e dB=%.3e\n", ct_m, MyProcessorNumber,
                  divb_loc, max_rho_diff, max_b_diff);
      std::fflush(stdout);
      delete[] sib[0].GridList;
      delete[] sib[1].GridList;
    }
  }
#endif
}

void TestCTHPComponentConsensusAndEnergySync() {
  if (MyProcessorNumber == 0) {
    std::printf("TestCTHPComponentConsensusAndEnergySync...\n");
  }

  // Part 1: Verify ComputeHPOrderAndImpedanceHierarchy enforces min-order and max-ghost
  // consensus across touching same-level CT sibling patches while preserving disjoint patches.
  TopGridData meta{};
  const int dims[3] = {16, 16, 16};
  init_ct_meta(meta, 3, dims, CT_FourthOrder, PLM, HLLD, 2, 5);
  for (int d = 0; d < 3; ++d) {
    meta.LeftFaceBoundaryCondition[d] = outflow;
    meta.RightFaceBoundaryCondition[d] = outflow;
  }
  HPParams.enabled = 1;
  HPParams.min_order = enzo::hp::kOrderPLM;
  HPParams.max_order = enzo::hp::kOrderHigh;
  HPParams.mid_scheme = PPM;
  HPParams.high_scheme = MP5;
  HPParams.smooth_quantile = Real(0.90);
  HPParams.shock_threshold = Real(0.45);
  HPParams.use_fofc = 1;
  HPParams.impedance_buffer_layers = 0;
  HPParams.trunc_high_threshold = Real(1.0e-5);
  HPParams.trunc_low_threshold = Real(1.0e-6);
  MaximumRefinementLevel = 1;
  RefineBy = 2;

  const int act0[3] = {16, 16, 16};
  const FLOAT le0[3] = {0.0, 0.0, 0.0};
  const FLOAT re0[3] = {1.0, 1.0, 1.0};
  grid g_root;
  build_ct_grid(g_root, 3, act0, le0, re0, 0, 0);

  // Two touching level-1 sibling patches and one disjoint level-1 patch.
  const int act1[3] = {8, 8, 8};
  const FLOAT le1a[3] = {0.0, 0.0, 0.0};
  const FLOAT re1a[3] = {0.25, 0.25, 0.25};
  const FLOAT le1b[3] = {0.25, 0.0, 0.0};
  const FLOAT re1b[3] = {0.50, 0.25, 0.25};
  const FLOAT le1c[3] = {0.75, 0.75, 0.75};
  const FLOAT re1c[3] = {1.00, 1.00, 1.00};
  grid g_a, g_b, g_c;
  build_ct_grid(g_a, 3, act1, le1a, re1a, 0, 1);
  build_ct_grid(g_b, 3, act1, le1b, re1b, 0, 1);
  build_ct_grid(g_c, 3, act1, le1c, re1c, 0, 1);

  auto fill_uniform = [](grid &g, Real rho, Real p, Real bx, Real by, Real bz) {
    const int gsz = g.GetGridDimension(0) * g.GetGridDimension(1) * g.GetGridDimension(2);
    const Real te =
        p / ((Gamma - Real(1.0)) * rho) + Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
    std::fill_n(g.AccessBaryonField(0), gsz, rho);
    std::fill_n(g.AccessBaryonField(1), gsz, te);
    for (int f = 2; f <= 4; ++f) {
      std::fill_n(g.AccessBaryonField(f), gsz, Real(0.0));
    }
    std::fill_n(g.AccessBaryonField(5), gsz, bx);
    std::fill_n(g.AccessBaryonField(6), gsz, by);
    std::fill_n(g.AccessBaryonField(7), gsz, bz);
    for (int f = 0; f < 3; ++f) {
      const Real bv = (f == 0) ? bx : ((f == 1) ? by : bz);
      std::fill_n(g.GetMagneticFieldHost(f), g.GetMagneticSize(f), bv);
    }
  };
  fill_uniform(g_root, Real(1.0), Real(1.0), Real(0.0), Real(0.0), Real(1.0));
  fill_uniform(g_a, Real(1.0), Real(1.0), Real(0.0), Real(0.0), Real(1.0));
  fill_uniform(g_b, Real(1.0), Real(1.0), Real(0.0), Real(0.0), Real(1.0));
  fill_uniform(g_c, Real(1.0), Real(1.0), Real(0.0), Real(0.0), Real(1.0));

  // Populate smooth sinusoidal density waves across g_b and g_c (including ghosts) so their
  // patch truncation-error sensor triggers kOrderHigh while smoothness stays below threshold.
  auto fill_smooth_wave = [](grid &g) {
    const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1), d2 = g.GetGridDimension(2);
    const int s0 = g.GetGridStartIndex(0);
    Real *rho = g.AccessBaryonField(0);
    Real *te = g.AccessBaryonField(1);
    const Real gm1 = Gamma - Real(1.0);
    for (int k = 0; k < d2; ++k) {
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          const int idx = (k * d1 + j) * d0 + i;
          const Real rv =
              Real(1.0) + Real(0.10) * static_cast<Real>(std::sin(kTwoPi * (i - s0) / 8.0));
          rho[idx] = rv;
          te[idx] = Real(1.0) / (gm1 * rv) + Real(0.5) / rv;
        }
      }
    }
  };
  fill_smooth_wave(g_b);
  fill_smooth_wave(g_c);

  // Inject a sharp density jump on g_a only so its sensor drops below kOrderHigh.
  {
    const int d0 = g_a.GetGridDimension(0), d1 = g_a.GetGridDimension(1);
    const int s0 = g_a.GetGridStartIndex(0), e0 = g_a.GetGridEndIndex(0);
    const int s1 = g_a.GetGridStartIndex(1), e1 = g_a.GetGridEndIndex(1);
    const int s2 = g_a.GetGridStartIndex(2), e2 = g_a.GetGridEndIndex(2);
    Real *rho = g_a.AccessBaryonField(0);
    for (int k = s2; k <= e2; ++k) {
      for (int j = s1; j <= e1; ++j) {
        for (int i = s0; i <= e0; ++i) {
          if (i >= (s0 + e0) / 2) {
            rho[(k * d1 + j) * d0 + i] = Real(50.0);
          }
        }
      }
    }
  }

  LevelHierarchyEntry e_root{}, e_a{}, e_b{}, e_c{};
  e_root.GridData = &g_root;
  e_a.GridData = &g_a;
  e_b.GridData = &g_b;
  e_c.GridData = &g_c;
  e_a.NextGridThisLevel = &e_b;
  e_b.NextGridThisLevel = &e_c;
  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {};
  levels[0] = &e_root;
  levels[1] = &e_a;

  CheckTrue(ComputeHPOrderAndImpedanceHierarchy(levels, &meta) != FAIL,
            "ComputeHPOrderAndImpedanceHierarchy succeeded");
  CheckTrue(g_a.GetLocalReconstructionOrder() < enzo::hp::kOrderHigh,
            "Shocked CT patch g_a lowered order");
  CheckTrue(g_b.GetLocalReconstructionOrder() == g_a.GetLocalReconstructionOrder(),
            "Touching CT sibling g_b matched g_a order");
  CheckTrue(g_b.GetEffectiveGhostZones() == g_a.GetEffectiveGhostZones(),
            "Touching CT sibling g_b matched g_a effective ghosts");
  CheckTrue(g_c.GetLocalReconstructionOrder() == enzo::hp::kOrderHigh,
            "Disjoint smooth CT patch g_c stayed at high order");

  // Part 2: Verify CenterMagneticField(..., preserve_thermal_energy=true) and
  // CenterMagneticFieldGhostOnly(true) preserve specific thermal energy in a beta=1e-3 cell.
  const Real rho0 = Real(1.0);
  const Real bz0 = Real(100.0);  // e_mag = 5000
  const Real e_th0 = Real(5.0);  // beta = 1e-3 * (gamma - 1) ~ 6.7e-4
  fill_uniform(g_b, rho0, e_th0 * rho0 * (Gamma - Real(1.0)), Real(0.0), Real(0.0), bz0);
  // Perturb staggered BzF on both active and ghost faces.
  const int md0 = g_b.GetMagneticDim(2, 0);
  const int md1 = g_b.GetMagneticDim(2, 1);
  const int s0 = g_b.GetGridStartIndex(0);
  const int s1 = g_b.GetGridStartIndex(1);
  const int s2 = g_b.GetGridStartIndex(2);
  Real *bzf = g_b.GetMagneticFieldHost(2);
  bzf[(s2 * md1 + s1) * md0 + s0] = bz0 + Real(2.0);
  bzf[((s2 - 1) * md1 + s1) * md0 + s0] = bz0 - Real(3.0);

  const int d0 = g_b.GetGridDimension(0), d1 = g_b.GetGridDimension(1);
  const int i_act = (s2 * d1 + s1) * d0 + s0;
  const int i_gh = ((s2 - 1) * d1 + s1) * d0 + s0;
  const Real te_act_before = g_b.AccessBaryonField(1)[i_act];
  CheckTrue(g_b.CenterMagneticFieldGhostOnly(/*preserve_thermal_energy=*/true) != FAIL,
            "CenterMagneticFieldGhostOnly succeeded");
  CheckNear(static_cast<double>(g_b.AccessBaryonField(1)[i_act]),
            static_cast<double>(te_act_before), 1.0e-12,
            "GhostOnly did not mutate active cell TotalEnergy");
  const Real b1_g = g_b.AccessBaryonField(5)[i_gh];
  const Real b2_g = g_b.AccessBaryonField(6)[i_gh];
  const Real b3_g = g_b.AccessBaryonField(7)[i_gh];
  const Real e_th_gh =
      g_b.AccessBaryonField(1)[i_gh] - Real(0.5) * (b1_g * b1_g + b2_g * b2_g + b3_g * b3_g) / rho0;
  CheckNear(static_cast<double>(e_th_gh), static_cast<double>(e_th0),
            (sizeof(Real) == 4) ? 5.0e-3 : 1.0e-10, "GhostOnly preserved low-beta thermal energy");

  CheckTrue(g_b.CenterMagneticField(nullptr, nullptr, /*preserve_thermal_energy=*/true) != FAIL,
            "CenterMagneticField preserve_thermal_energy succeeded");
  const Real b1_a = g_b.AccessBaryonField(5)[i_act];
  const Real b2_a = g_b.AccessBaryonField(6)[i_act];
  const Real b3_a = g_b.AccessBaryonField(7)[i_act];
  const Real e_th_act = g_b.AccessBaryonField(1)[i_act] -
                        Real(0.5) * (b1_a * b1_a + b2_a * b2_a + b3_a * b3_a) / rho0;
  CheckNear(static_cast<double>(e_th_act), static_cast<double>(e_th0),
            (sizeof(Real) == 4) ? 5.0e-3 : 1.0e-10,
            "CenterMagneticField preserved low-beta thermal energy");
}

#ifdef USE_MPI
// Regression test for parent+sibling perimeter ghost centering on CT_UCT_HLLD (ct = 7):
// two touching 3D level-1 siblings (split along z across 2 MPI ranks) inside a level-0 parent
// undergo parent prolongation + sibling copy + post-sibling CenterMagneticField across 2 RK2
// subcycles. Before the fix, pre-sibling centering left B1/B2 mismatched at perimeter corners
// where parent-prolonged transverse ghosts met the shared z seam, producing O(1e-3) div(B).
void TestCTUCTHLLDAMRParentSiblingPerimeterDivB() {
  if (NumberOfProcessors < 2) {
    return;
  }
  if (MyProcessorNumber == 0) {
    std::printf("TestCTUCTHLLDAMRParentSiblingPerimeterDivB...\n");
  }

  TopGridData meta{};
  const int dims0[3] = {16, 16, 16};
  init_ct_meta(meta, 3, dims0, CT_UCT_HLLD, PLM, HLLD, 2, 4);
  for (int d = 0; d < 3; ++d) {
    meta.LeftFaceBoundaryCondition[d] = outflow;
    meta.RightFaceBoundaryCondition[d] = outflow;
  }
  MaximumRefinementLevel = 1;
  RefineBy = 2;
  ConservativeInterpolation = FALSE;
  HPParams.enabled = 0;

  const FLOAT le_p[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re_p[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const int act1[3] = {16, 16, 8};
  const FLOAT le0[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT re0[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.50)};
  const FLOAT le1[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.50)};
  const FLOAT re1[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};

  grid g_parent, g0, g1;
  build_ct_grid(g_parent, 3, dims0, le_p, re_p, 0, 0, true);
  build_ct_grid(g0, 3, act1, le0, re0, 0, 1, true);
  build_ct_grid(g1, 3, act1, le1, re1, 1, 1, true);

  auto fill_divfree_3d = [](grid &g) {
    if (g.ReturnProcessorNumber() != MyProcessorNumber) {
      return;
    }
    g.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                    enzo::target::AccessMode::kReadWrite);
    const int d0 = g.GetGridDimension(0), d1 = g.GetGridDimension(1), d2 = g.GetGridDimension(2);
    const int s0 = g.GetGridStartIndex(0), s1 = g.GetGridStartIndex(1), s2 = g.GetGridStartIndex(2);
    const double dx = static_cast<double>(g.GetCellWidth(0, 0));
    const double dy = static_cast<double>(g.GetCellWidth(1, 0));
    const double dz = static_cast<double>(g.GetCellWidth(2, 0));
    const double x0 = static_cast<double>(g.GetGridLeftEdge(0)) - s0 * dx;
    const double y0 = static_cast<double>(g.GetGridLeftEdge(1)) - s1 * dy;
    const double z0 = static_cast<double>(g.GetGridLeftEdge(2)) - s2 * dz;
    auto Ax = [](double, double y, double z) {
      return 0.08 * std::sin(kTwoPi * y) * std::cos(kTwoPi * z);
    };
    auto Ay = [](double x, double, double z) {
      return 0.06 * std::cos(kTwoPi * x) * std::sin(kTwoPi * z);
    };
    auto Az = [](double x, double y, double) {
      return 0.10 * std::sin(kTwoPi * x) * std::sin(kTwoPi * y);
    };

    // B_x = dAz/dy - dAy/dz on x-faces
    {
      const int md0 = g.GetMagneticDim(0, 0), md1 = g.GetMagneticDim(0, 1);
      const int md2 = g.GetMagneticDim(0, 2);
      Real *bx = g.GetMagneticFieldHost(0);
      for (int k = 0; k < md2; ++k) {
        const double z = z0 + k * dz;
        const double zp = z + dz;
        for (int j = 0; j < md1; ++j) {
          const double y = y0 + j * dy;
          const double yp = y + dy;
          for (int i = 0; i < md0; ++i) {
            const double x = x0 + i * dx;
            const double val =
                (Az(x, yp, z) - Az(x, y, z)) / dy - (Ay(x, y, zp) - Ay(x, y, z)) / dz;
            bx[(k * md1 + j) * md0 + i] = static_cast<Real>(val);
          }
        }
      }
    }
    // B_y = dAx/dz - dAz/dx on y-faces
    {
      const int md0 = g.GetMagneticDim(1, 0), md1 = g.GetMagneticDim(1, 1);
      const int md2 = g.GetMagneticDim(1, 2);
      Real *by = g.GetMagneticFieldHost(1);
      for (int k = 0; k < md2; ++k) {
        const double z = z0 + k * dz;
        const double zp = z + dz;
        for (int j = 0; j < md1; ++j) {
          const double y = y0 + j * dy;
          for (int i = 0; i < md0; ++i) {
            const double x = x0 + i * dx;
            const double xp = x + dx;
            const double val =
                (Ax(x, y, zp) - Ax(x, y, z)) / dz - (Az(xp, y, z) - Az(x, y, z)) / dx;
            by[(k * md1 + j) * md0 + i] = static_cast<Real>(val);
          }
        }
      }
    }
    // B_z = dAy/dx - dAx/dy on z-faces
    {
      const int md0 = g.GetMagneticDim(2, 0), md1 = g.GetMagneticDim(2, 1);
      const int md2 = g.GetMagneticDim(2, 2);
      Real *bz = g.GetMagneticFieldHost(2);
      for (int k = 0; k < md2; ++k) {
        const double z = z0 + k * dz;
        for (int j = 0; j < md1; ++j) {
          const double y = y0 + j * dy;
          const double yp = y + dy;
          for (int i = 0; i < md0; ++i) {
            const double x = x0 + i * dx;
            const double xp = x + dx;
            const double val =
                (Ay(xp, y, z) - Ay(x, y, z)) / dx - (Ax(x, yp, z) - Ax(x, y, z)) / dy;
            bz[(k * md1 + j) * md0 + i] = static_cast<Real>(val) + Real(0.5);
          }
        }
      }
    }
    int cstart[3] = {1, 1, 1};
    int cend[3] = {d0 - 2, d1 - 2, d2 - 2};
    g.CenterMagneticField(cstart, cend);
    const Real gm1 = Gamma - Real(1.0);
    for (int k = 0; k < d2; ++k) {
      const double z = z0 + (k + 0.5) * dz;
      for (int j = 0; j < d1; ++j) {
        const double y = y0 + (j + 0.5) * dy;
        for (int i = 0; i < d0; ++i) {
          const double x = x0 + (i + 0.5) * dx;
          const int idx = (k * d1 + j) * d0 + i;
          const Real rho = Real(1.0) + Real(0.2) * static_cast<Real>(std::sin(kTwoPi * z));
          const Real vx = Real(0.6) * static_cast<Real>(std::sin(kTwoPi * y));
          const Real vy = Real(0.5) * static_cast<Real>(std::cos(kTwoPi * x));
          const Real vz = Real(0.4) * static_cast<Real>(std::sin(kTwoPi * x));
          const Real bx = g.AccessBaryonField(5)[idx];
          const Real by = g.AccessBaryonField(6)[idx];
          const Real bz = g.AccessBaryonField(7)[idx];
          const Real p = Real(1.0);
          g.AccessBaryonField(0)[idx] = rho;
          g.AccessBaryonField(2)[idx] = vx;
          g.AccessBaryonField(3)[idx] = vy;
          g.AccessBaryonField(4)[idx] = vz;
          g.AccessBaryonField(1)[idx] = p / (gm1 * rho) +
                                        Real(0.5) * (vx * vx + vy * vy + vz * vz) +
                                        Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
        }
      }
    }
  };

  fill_divfree_3d(g_parent);
  fill_divfree_3d(g0);
  fill_divfree_3d(g1);
  if (MyProcessorNumber == 0) {
    CheckTrue(g_parent.CopyBaryonFieldToOldBaryonField(false) != FAIL,
              "AMR parent CopyBaryonFieldToOldBaryonField");
    g_parent.SetTime(FLOAT(0.01));
    g_parent.SetTimeStep(Real(0.01));
  } else {
    g_parent.SetTime(FLOAT(0.01));
    g_parent.SetTimeStep(Real(0.01));
  }

  HierarchyEntry h_p{}, h0{}, h1{};
  h_p.GridData = &g_parent;
  h_p.NextGridNextLevel = &h0;
  h0.GridData = &g0;
  h0.ParentGrid = &h_p;
  h0.NextGridThisLevel = &h1;
  h1.GridData = &g1;
  h1.ParentGrid = &h_p;
  HierarchyEntry *l1_grids[2] = {&h0, &h1};
  SiblingGridList sib[2]{};
  sib[0].NumberOfSiblings = 1;
  sib[0].GridList = new grid *[1]{&g1};
  sib[1].NumberOfSiblings = 1;
  sib[1].GridList = new grid *[1]{&g0};
  LevelHierarchyEntry l0{}, l1{};
  l0.GridData = &g0;
  l0.GridHierarchyEntry = &h0;
  l0.NextGridThisLevel = &l1;
  l1.GridData = &g1;
  l1.GridHierarchyEntry = &h1;

  grid *loc_g = (MyProcessorNumber == 0) ? &g0 : &g1;
  const Real dt = Real(0.0025);
  g0.SetTimeStep(dt);
  g1.SetTimeStep(dt);
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  int nsub[1] = {0};
  fluxes *const *sf[1] = {nullptr};

  for (int step = 0; step < 2; ++step) {
    CheckTrue(g0.CopyBaryonFieldToOldBaryonField(false) != FAIL, "AMR g0 copy old");
    CheckTrue(g1.CopyBaryonFieldToOldBaryonField(false) != FAIL, "AMR g1 copy old");
    for (int st = 0; st <= final_stage; ++st) {
      CheckTrue(SetBoundaryConditions(l1_grids, 2, sib, 1, &meta, nullptr, &l0) != FAIL,
                "AMR L1 SetBoundaryConditions before stage");
      grid *arr[1] = {loc_g};
      CheckTrue(grid::SolveRK2_Batch(arr, 1, st, 1, nsub, sf,
                                     static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr,
                                     nullptr) != FAIL,
                "AMR L1 SolveRK2_Batch stage");
    }
    g0.SetTime(g0.ReturnTime() + static_cast<FLOAT>(dt));
    g1.SetTime(g1.ReturnTime() + static_cast<FLOAT>(dt));
  }
  CheckTrue(SetBoundaryConditions(l1_grids, 2, sib, 1, &meta, nullptr, &l0) != FAIL,
            "AMR L1 SetBoundaryConditions post-step");
  const double divb_loc = compute_max_divb(*loc_g);
  std::printf("  AMR CT_UCT_HLLD rank=%d: max |div(B)| = %.3e\n", MyProcessorNumber, divb_loc);
  std::fflush(stdout);
  CheckTrue(divb_loc < kDivBTol, "AMR CT_UCT_HLLD parent+sibling |div(B)|_max < tol");

  delete[] sib[0].GridList;
  delete[] sib[1].GridList;
}
#endif

void TestMultiLevelRebuildSiblingSeamProlongation() {
  if (NumberOfProcessors != 1) {
    return;
  }
  std::printf("TestMultiLevelRebuildSiblingSeamProlongation...\n");

  TopGridData meta{};
  const int dims0[3] = {16, 16, 16};
  init_ct_meta(meta, 3, dims0, CT_UCT_HLLD, PLM, HLLD, 2, 4);
  // Exercise CT prolongation + intermediate sibling ghost filling on the 8-field CT grid.
  DualEnergyFormalism = 0;
  SelfGravity = 0;
  meta.StaticHierarchy = 0;
  MaximumRefinementLevel = 2;
  RefineBy = 2;
  ConservativeInterpolation = FALSE;
  SubgridSizeAutoAdjust = FALSE;
  MaximumSubgridSize = 2048;
  MinimumSubgridEdge = 4;
  NumberOfBufferZones = 1;
  MinimumEfficiency = Real(0.3);
  HPParams.enabled = 0;
  for (int d = 0; d < 3; ++d) {
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    CellFlaggingMethod[d] = -99999;
    RefineRegionLeftEdge[d] = FLOAT(0.0);
    RefineRegionRightEdge[d] = FLOAT(1.0);
    MustRefineRegionLeftEdge[d] = FLOAT(0.25);
    MustRefineRegionRightEdge[d] = FLOAT(0.75);
  }
  CellFlaggingMethod[0] = 12;
  MustRefineRegionMinRefinementLevel = 2;

  const int act0[3] = {16, 16, 8};
  const FLOAT le0a[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re0a[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(0.5)};
  const FLOAT le0b[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.5)};
  const FLOAT re0b[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid *g_root0 = new grid;
  grid *g_root1 = new grid;
  build_ct_grid(*g_root0, 3, act0, le0a, re0a, 0, 0, true);
  build_ct_grid(*g_root1, 3, act0, le0b, re0b, 0, 0, true);
  const Real rho0 = Real(2.0);
  const Real p0 = Real(1.5);
  const Real bx0 = Real(0.15);
  const Real by0 = Real(-0.20);
  const Real bz0 = Real(0.35);
  const Real ge0 = p0 / ((Gamma - Real(1.0)) * rho0);
  const Real te0 = ge0 + Real(0.5) * (bx0 * bx0 + by0 * by0 + bz0 * bz0) / rho0;
  const Real b_vec[3] = {bx0, by0, bz0};
  auto fill_uniform_root = [&](grid *gr) {
    const int gsz = gr->GetGridDimension(0) * gr->GetGridDimension(1) * gr->GetGridDimension(2);
    std::fill_n(gr->AccessBaryonField(0), gsz, rho0);
    std::fill_n(gr->AccessBaryonField(1), gsz, te0);
    for (int f = 2; f <= 4; ++f) {
      std::fill_n(gr->AccessBaryonField(f), gsz, Real(0.0));
    }
    std::fill_n(gr->AccessBaryonField(5), gsz, bx0);
    std::fill_n(gr->AccessBaryonField(6), gsz, by0);
    std::fill_n(gr->AccessBaryonField(7), gsz, bz0);
    for (int f = 0; f < 3; ++f) {
      std::fill_n(gr->GetMagneticFieldHost(f), gr->GetMagneticSize(f), b_vec[f]);
    }
    gr->SetTime(FLOAT(0.0));
    gr->SetTimeStep(Real(0.01));
  };
  fill_uniform_root(g_root0);
  fill_uniform_root(g_root1);

  HierarchyEntry h_root0{}, h_root1{};
  h_root0.GridData = g_root0;
  h_root0.NextGridThisLevel = &h_root1;
  h_root1.GridData = g_root1;
  LevelHierarchyEntry l0_0{}, l0_1{};
  l0_0.GridData = g_root0;
  l0_0.GridHierarchyEntry = &h_root0;
  l0_0.NextGridThisLevel = &l0_1;
  l0_1.GridData = g_root1;
  l0_1.GridHierarchyEntry = &h_root1;
  LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY] = {};
  level_array[0] = &l0_0;

  CheckTrue(RebuildHierarchy(&meta, level_array, 0) != FAIL,
            "Multi-level RebuildHierarchy(0) succeeded");

  int n_l1 = 0;
  for (LevelHierarchyEntry *e = level_array[1]; e != nullptr; e = e->NextGridThisLevel) {
    ++n_l1;
  }
  int n_l2 = 0;
  double max_rho_err = 0.0;
  double max_te_err = 0.0;
  double max_divb = 0.0;
  double max_b_err = 0.0;
  for (LevelHierarchyEntry *e = level_array[2]; e != nullptr; e = e->NextGridThisLevel) {
    ++n_l2;
    grid *g = e->GridData;
    const int d0 = g->GetGridDimension(0);
    const int d1 = g->GetGridDimension(1);
    for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
      for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
        for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
          const int idx = (k * d1 + j) * d0 + i;
          max_rho_err =
              std::max(max_rho_err, std::fabs(static_cast<double>(g->AccessBaryonField(0)[idx]) -
                                              static_cast<double>(rho0)));
          max_te_err =
              std::max(max_te_err, std::fabs(static_cast<double>(g->AccessBaryonField(1)[idx]) -
                                             static_cast<double>(te0)));
          max_b_err =
              std::max(max_b_err, std::fabs(static_cast<double>(g->AccessBaryonField(5)[idx]) -
                                            static_cast<double>(bx0)));
          max_b_err =
              std::max(max_b_err, std::fabs(static_cast<double>(g->AccessBaryonField(6)[idx]) -
                                            static_cast<double>(by0)));
          max_b_err =
              std::max(max_b_err, std::fabs(static_cast<double>(g->AccessBaryonField(7)[idx]) -
                                            static_cast<double>(bz0)));
        }
      }
    }
    max_divb = std::max(max_divb, compute_max_divb(*g));
  }
  // Verify InterpolateBoundaryFromParent writes every staggered ghost face including the
  // outermost +x/+y/+z ring (MagneticDims[f][f] - 1) when NumberOfGhostZones is even (Offset=0).
  double max_ghost_b_err = 0.0;
  double max_ghost_divb = 0.0;
  auto check_all_b_and_divb = [&](grid *g) {
    const int d0 = g->GetGridDimension(0);
    const int d1 = g->GetGridDimension(1);
    const int d2 = g->GetGridDimension(2);
    for (int f = 0; f < 3; ++f) {
      const int md0 = g->GetMagneticDim(f, 0);
      const int md1 = g->GetMagneticDim(f, 1);
      const int md2 = g->GetMagneticDim(f, 2);
      const Real *bf = g->GetMagneticFieldHost(f);
      for (int idx = 0; idx < md0 * md1 * md2; ++idx) {
        max_ghost_b_err = std::max(max_ghost_b_err, std::fabs(static_cast<double>(bf[idx]) -
                                                              static_cast<double>(b_vec[f])));
      }
    }
    for (int k = 0; k < d2; ++k) {
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          const int idx = (k * d1 + j) * d0 + i;
          max_ghost_b_err = std::max(max_ghost_b_err,
                                     std::fabs(static_cast<double>(g->AccessBaryonField(5)[idx]) -
                                               static_cast<double>(bx0)));
          max_ghost_b_err = std::max(max_ghost_b_err,
                                     std::fabs(static_cast<double>(g->AccessBaryonField(6)[idx]) -
                                               static_cast<double>(by0)));
          max_ghost_b_err = std::max(max_ghost_b_err,
                                     std::fabs(static_cast<double>(g->AccessBaryonField(7)[idx]) -
                                               static_cast<double>(bz0)));
          double divb = 0.0;
          for (int d = 0; d < 3; ++d) {
            const int md0 = g->GetMagneticDim(d, 0);
            const int md1 = g->GetMagneticDim(d, 1);
            const Real *bf = g->GetMagneticFieldHost(d);
            const int off = (d == 0) ? 1 : ((d == 1) ? md0 : (md0 * md1));
            const int midx = i + md0 * (j + md1 * k);
            const double dx = static_cast<double>(g->GetCellWidth(d, 0));
            divb += (static_cast<double>(bf[midx + off]) - static_cast<double>(bf[midx])) / dx;
          }
          max_ghost_divb = std::max(max_ghost_divb, std::fabs(divb));
        }
      }
    }
  };
  for (int lvl = 1; lvl <= 2; ++lvl) {
    for (LevelHierarchyEntry *e = level_array[lvl]; e != nullptr; e = e->NextGridThisLevel) {
      grid *g = e->GridData;
      grid *parent = e->GridHierarchyEntry->ParentGrid->GridData;
      if (lvl == 1) {
        for (int f = 0; f < 3; ++f) {
          const int md0 = g->GetMagneticDim(f, 0);
          const int md1 = g->GetMagneticDim(f, 1);
          const int md2 = g->GetMagneticDim(f, 2);
          const int ms0 = g->GetGridStartIndex(0);
          const int me0 = g->GetGridEndIndex(0) + ((f == 0) ? 1 : 0);
          const int ms1 = g->GetGridStartIndex(1);
          const int me1 = g->GetGridEndIndex(1) + ((f == 1) ? 1 : 0);
          const int ms2 = g->GetGridStartIndex(2);
          const int me2 = g->GetGridEndIndex(2) + ((f == 2) ? 1 : 0);
          Real *bf = g->GetMagneticFieldHost(f);
          for (int k = 0; k < md2; ++k) {
            for (int j = 0; j < md1; ++j) {
              for (int i = 0; i < md0; ++i) {
                if (i < ms0 || i > me0 || j < ms1 || j > me1 || k < ms2 || k > me2) {
                  bf[(k * md1 + j) * md0 + i] = Real(-999.0);
                }
              }
            }
          }
        }
      }
      CheckTrue(g->InterpolateBoundaryFromParent(parent) != FAIL,
                "InterpolateBoundaryFromParent succeeded on rebuilt grid");
      CheckTrue(g->CenterMagneticField() != FAIL,
                "CenterMagneticField succeeded after InterpolateBoundaryFromParent");
      check_all_b_and_divb(g);
    }
  }
  std::printf(
      "  Rebuild L1=%d grids, L2=%d grids: max_rho_err=%.3e max_te_err=%.3e "
      "max_b_err=%.3e max_divb=%.3e max_ghost_b_err=%.3e max_ghost_divb=%.3e\n",
      n_l1, n_l2, max_rho_err, max_te_err, max_b_err, max_divb, max_ghost_b_err, max_ghost_divb);
  CheckTrue(n_l1 >= 2, "RebuildHierarchy created >= 2 touching L1 sibling grids");
  CheckTrue(n_l2 >= 1, "RebuildHierarchy created >= 1 L2 grid spanning L1 seam");
  CheckTrue(max_rho_err < 1.0e-12, "L2 uniform rho preserved across L1 sibling seam");
  CheckTrue(max_te_err < 1.0e-12, "L2 uniform te preserved across L1 sibling seam");
  CheckTrue(max_b_err < 1.0e-12, "L2 uniform B preserved across L1 sibling seam");
  CheckTrue(max_divb < kDivBTol, "L2 div(B) preserved across L1 sibling seam");
  CheckTrue(max_ghost_b_err < 1.0e-12,
            "All ghost staggered and centered B (incl. outermost +x/+y/+z ring) exact");
  CheckTrue(max_ghost_divb < kDivBTol, "Full-box staggered div(B) < tol incl. outermost ghosts");

  // Clean up dynamically allocated L1/L2 entries and root grid.
  for (int lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 1; --lvl) {
    LevelHierarchyEntry *e = level_array[lvl];
    while (e != nullptr) {
      LevelHierarchyEntry *next = e->NextGridThisLevel;
      delete e->GridData;
      delete e->GridHierarchyEntry;
      delete e;
      e = next;
    }
    level_array[lvl] = nullptr;
  }
  delete g_root0;
  delete g_root1;
}

// Regression test for synchronized MHD-CT RK positivity fallback across touching sibling grids
// (both 1-rank and 2-rank MPI) and subsequent subgrid merge, plus non-touching component isolation.
// Reproduces the exact failure mode from lowres_mhd where one L4 sibling hit positivity fallback
// under SSP-RK(5,4) + MP5 + CT_FourthOrder while its touching sibling stayed on the nominal path.
void TestCTSiblingSynchronizedFallbackAndMerge() {
  if (MyProcessorNumber == 0) {
    std::printf("  Running TestCTSiblingSynchronizedFallbackAndMerge (np=%d)...\n",
                NumberOfProcessors);
  }
  const int rank = 3;
  const int dims[3] = {10, 16, 10};
  const int half[3] = {10, 8, 10};
  TopGridData meta;
  init_ct_meta(meta, rank, dims, CT_FourthOrder, MP5, HLLD, 4, 5);
  DualEnergyFormalism = 0;
  HighOrderParams.amr_high_order_time_interp = 1;
  HPParams.use_fofc = 0;

  const FLOAT le0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re0[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(1.0)};
  const FLOAT le1[3] = {FLOAT(0.0), FLOAT(0.5), FLOAT(0.0)};
  const FLOAT re1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const int p0 = 0;
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  grid g_ext, g0, g1;
  build_ct_grid(g_ext, rank, dims, le0, re1, MyProcessorNumber, 0, true);
  build_ct_grid(g0, rank, half, le0, re0, p0, 0, true);
  build_ct_grid(g1, rank, half, le1, re1, p1, 0, true);
  ExternalBoundary ext;
  ext.Prepare(&g_ext);
  for (int d = 0; d < 3; ++d) {
    ext.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr);
  }

  // Initialize a smooth 3D divergence-free B = curl(A) + smooth velocity across both grids,
  // plus a localized low-pressure high-Mach opposing jump strictly inside g0's interior so
  // nominal MP5+HLLD triggers positivity fallback on g0 only while g1 remains smooth.
  auto init_patch = [&](grid &g, bool inject_spike) {
    if (g.ReturnProcessorNumber() != MyProcessorNumber) {
      return;
    }
    const int d0 = g.GetGridDimension(0);
    const int d1 = g.GetGridDimension(1);
    const int d2 = g.GetGridDimension(2);
    const FLOAT dx = g.GetCellWidth(0, 0);
    const FLOAT dy = g.GetCellWidth(1, 0);
    const FLOAT dz = g.GetCellWidth(2, 0);
    // Populate vector potential A in ElectricField slots and curl into staggered MagneticField.
    for (int f = 0; f < 3; ++f) {
      Real *ef = g.GetElectricFieldHost(f);
      const int ed0 = g.GetElectricDim(f, 0);
      const int ed1 = g.GetElectricDim(f, 1);
      const int ed2 = g.GetElectricDim(f, 2);
      for (int k = 0; k < ed2; ++k) {
        const double z = static_cast<double>(g.GetCellLeftEdge(2, 0)) +
                         (k + ((f == 2) ? 0.5 : 0.0)) * static_cast<double>(dz);
        for (int j = 0; j < ed1; ++j) {
          const double y = static_cast<double>(g.GetCellLeftEdge(1, 0)) +
                           (j + ((f == 1) ? 0.5 : 0.0)) * static_cast<double>(dy);
          for (int i = 0; i < ed0; ++i) {
            const double x = static_cast<double>(g.GetCellLeftEdge(0, 0)) +
                             (i + ((f == 0) ? 0.5 : 0.0)) * static_cast<double>(dx);
            double a_val = 0.0;
            if (f == 0) {
              a_val = 0.04 * std::sin(kTwoPi * y) * std::cos(kTwoPi * z);
            } else if (f == 1) {
              a_val = 0.03 * std::cos(kTwoPi * z) * std::sin(kTwoPi * x);
            } else {
              a_val = 0.05 * std::sin(kTwoPi * x) * std::sin(kTwoPi * y);
            }
            ef[(k * ed1 + j) * ed0 + i] = static_cast<Real>(a_val);
          }
        }
      }
    }
    int cstart[3] = {0, 0, 0};
    int cend[3] = {d0 - 1, d1 - 1, d2 - 1};
    CheckTrue(g.MHD_Curl(cstart, cend, 0) != FAIL, "Fallback test MHD_Curl(0) init");
    // Add a uniform guide field (B0 = (0.3, 0.4, 0.5)) so |B| is O(1) everywhere.
    const Real b0[3] = {Real(0.3), Real(0.4), Real(0.5)};
    for (int f = 0; f < 3; ++f) {
      Real *bf = g.GetMagneticFieldHost(f);
      const int msz = g.GetMagneticSize(f);
      for (int idx = 0; idx < msz; ++idx) {
        bf[idx] += b0[f];
      }
    }
    CheckTrue(g.CenterMagneticField() != FAIL, "Fallback test CenterMagneticField init");

    const Real gm1 = Gamma - Real(1.0);
    Real *rho = g.AccessBaryonField(0);
    Real *te = g.AccessBaryonField(1);
    Real *vx = g.AccessBaryonField(2);
    Real *vy = g.AccessBaryonField(3);
    Real *vz = g.AccessBaryonField(4);
    const Real *bx = g.AccessBaryonField(5);
    const Real *by = g.AccessBaryonField(6);
    const Real *bz = g.AccessBaryonField(7);
    for (int k = 0; k < d2; ++k) {
      const double z =
          static_cast<double>(g.GetCellLeftEdge(2, 0)) + (k + 0.5) * static_cast<double>(dz);
      for (int j = 0; j < d1; ++j) {
        const double y =
            static_cast<double>(g.GetCellLeftEdge(1, 0)) + (j + 0.5) * static_cast<double>(dy);
        for (int i = 0; i < d0; ++i) {
          const double x =
              static_cast<double>(g.GetCellLeftEdge(0, 0)) + (i + 0.5) * static_cast<double>(dx);
          const int idx = (k * d1 + j) * d0 + i;
          Real r = Real(1.0);
          Real p = Real(0.5);
          Real u = static_cast<Real>(0.25 * std::sin(kTwoPi * y));
          Real v = static_cast<Real>(0.20 * std::cos(kTwoPi * z));
          Real w = static_cast<Real>(0.15 * std::sin(kTwoPi * x));
          // Inject a sharp low-pressure vacuum-inducing spike strictly inside g0's interior
          // (far from y=0 and y=0.5 seams) so MP5+HLLD fails positivity while ZERO+LLF succeeds.
          if (inject_spike && i >= g.GetGridStartIndex(0) + 3 && i <= g.GetGridStartIndex(0) + 6 &&
              j >= g.GetGridStartIndex(1) + 3 && j <= g.GetGridStartIndex(1) + 4 &&
              k >= g.GetGridStartIndex(2) + 3 && k <= g.GetGridStartIndex(2) + 6) {
            r = Real(0.05);
            p = Real(1.0e-5);
            u = (i <= g.GetGridStartIndex(0) + 4) ? Real(-4.0) : Real(4.0);
          }
          const Real b2 = bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx];
          const Real v2 = u * u + v * v + w * w;
          rho[idx] = r;
          vx[idx] = u;
          vy[idx] = v;
          vz[idx] = w;
          te[idx] = p / (gm1 * r) + Real(0.5) * v2 + Real(0.5) * b2 / r;
        }
      }
    }
  };

  init_patch(g0, /*inject_spike=*/true);
  init_patch(g1, /*inject_spike=*/false);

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
  sib[0].NumberOfSiblings = 2;
  sib[0].GridList = new grid *[2]{&g0, &g1};
  sib[1].NumberOfSiblings = 2;
  sib[1].GridList = new grid *[2]{&g0, &g1};
  LevelHierarchyEntry l0, l1;
  l0.GridData = &g0;
  l0.GridHierarchyEntry = &h0;
  l0.NextGridThisLevel = &l1;
  l1.GridData = &g1;
  l1.GridHierarchyEntry = &h1;
  l1.NextGridThisLevel = nullptr;
  LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY] = {};
  level_array[0] = &l0;
  SiblingGridList *sib_storage[MAX_DEPTH_OF_HIERARCHY] = {};
  sib_storage[0] = sib;

  const Real dt = Real(0.004);
  g0.SetTimeStep(dt);
  g1.SetTimeStep(dt);
  CheckTrue(SetBoundaryConditions(grids, 2, sib, 0, &meta, &ext, &l0) != FAIL,
            "Fallback test initial SetBoundaryConditions");

  std::vector<int> hydro_order = {0, 1};
  int local_grids = 0;
  for (int g_i = 0; g_i < 2; ++g_i) {
    if (grids[g_i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      ++local_grids;
    }
  }
  int nsub[2] = {0, 0};
  fluxes **sflux[2] = {nullptr, nullptr};
  int cycle_count[MAX_DEPTH_OF_HIERARCHY] = {};
  Real norm = Real(0.0);
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  for (int st = 0; st <= final_stage; ++st) {
    CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                  st, grids, hydro_order, 2, local_grids, 0, cycle_count, nsub, sflux, &meta, &ext,
                  sib, &l0, level_array, sib_storage, &norm, dt,
                  /*allow_halo_overlap=*/false) != FAIL,
              "Fallback test AdvanceLevelRK2Stage succeeded");
  }

  // Verify fallback actually fired on BOTH touching siblings (dense output invalidated on both).
  int g0_dense_valid = (g0.ReturnProcessorNumber() == MyProcessorNumber)
                           ? (g0.HasValidDenseOutputSlopes() ? 1 : 0)
                           : 0;
  int g1_dense_valid = (g1.ReturnProcessorNumber() == MyProcessorNumber)
                           ? (g1.HasValidDenseOutputSlopes() ? 1 : 0)
                           : 0;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &g0_dense_valid, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &g1_dense_valid, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  CheckTrue(g0_dense_valid == 0, "g0 triggered positivity fallback (dense slopes invalidated)");
  CheckTrue(g1_dense_valid == 0,
            "Touching CT sibling g1 synchronized fallback with g0 (dense slopes invalidated)");

  // Compare shared-seam ByF, Ex, and Ez on y = 0.5 across g0 (+y face) and g1 (-y face).
  const int nx = half[0];
  const int nz = half[2];
  const std::size_t n_by = static_cast<std::size_t>(nx) * static_cast<std::size_t>(nz);
  const std::size_t n_ex = static_cast<std::size_t>(nx) * static_cast<std::size_t>(nz + 1);
  const std::size_t n_ez = static_cast<std::size_t>(nx + 1) * static_cast<std::size_t>(nz);
  std::vector<double> by0(n_by, 0.0);
  std::vector<double> by1(n_by, 0.0);
  std::vector<double> ex0(n_ex, 0.0);
  std::vector<double> ex1(n_ex, 0.0);
  std::vector<double> ez0(n_ez, 0.0);
  std::vector<double> ez1(n_ez, 0.0);

  auto extract_seam = [&](grid &g, bool right_y, std::vector<double> &by_out,
                          std::vector<double> &ex_out, std::vector<double> &ez_out) {
    if (g.ReturnProcessorNumber() != MyProcessorNumber) {
      return;
    }
    g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    const int sx = g.GetGridStartIndex(0);
    const int sy = g.GetGridStartIndex(1);
    const int sz = g.GetGridStartIndex(2);
    const int jy = right_y ? (g.GetGridEndIndex(1) + 1) : sy;
    const Real *byf = g.GetMagneticFieldHost(1);
    const int by_d0 = g.GetMagneticDim(1, 0);
    const int by_d1 = g.GetMagneticDim(1, 1);
    for (int k = 0; k < nz; ++k) {
      for (int i = 0; i < nx; ++i) {
        by_out[static_cast<std::size_t>(k) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i)] =
            static_cast<double>(byf[((sz + k) * by_d1 + jy) * by_d0 + (sx + i)]);
      }
    }
    const Real *exf = g.GetElectricFieldHost(0);
    const int ex_d0 = g.GetElectricDim(0, 0);
    const int ex_d1 = g.GetElectricDim(0, 1);
    for (int k = 0; k <= nz; ++k) {
      for (int i = 0; i < nx; ++i) {
        ex_out[static_cast<std::size_t>(k) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i)] =
            static_cast<double>(exf[((sz + k) * ex_d1 + jy) * ex_d0 + (sx + i)]);
      }
    }
    const Real *ezf = g.GetElectricFieldHost(2);
    const int ez_d0 = g.GetElectricDim(2, 0);
    const int ez_d1 = g.GetElectricDim(2, 1);
    for (int k = 0; k < nz; ++k) {
      for (int i = 0; i <= nx; ++i) {
        ez_out[static_cast<std::size_t>(k) * static_cast<std::size_t>(nx + 1) +
               static_cast<std::size_t>(i)] =
            static_cast<double>(ezf[((sz + k) * ez_d1 + jy) * ez_d0 + (sx + i)]);
      }
    }
  };
  extract_seam(g0, /*right_y=*/true, by0, ex0, ez0);
  extract_seam(g1, /*right_y=*/false, by1, ex1, ez1);
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, by0.data(), static_cast<int>(by0.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, by1.data(), static_cast<int>(by1.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, ex0.data(), static_cast<int>(ex0.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, ex1.data(), static_cast<int>(ex1.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, ez0.data(), static_cast<int>(ez0.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, ez1.data(), static_cast<int>(ez1.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  double max_dby = 0.0, max_dex = 0.0, max_dez = 0.0;
  for (std::size_t i = 0; i < by0.size(); ++i) {
    max_dby = std::max(max_dby, std::fabs(by0[i] - by1[i]));
  }
  for (std::size_t i = 0; i < ex0.size(); ++i) {
    max_dex = std::max(max_dex, std::fabs(ex0[i] - ex1[i]));
  }
  for (std::size_t i = 0; i < ez0.size(); ++i) {
    max_dez = std::max(max_dez, std::fabs(ez0[i] - ez1[i]));
  }
  CheckTrue(max_dby < kDivBTol, "Shared seam ByF matches after synchronized CT fallback");
  CheckTrue(max_dex < kDivBTol, "Shared seam Ex matches after synchronized CT fallback");
  CheckTrue(max_dez < kDivBTol, "Shared seam Ez matches after synchronized CT fallback");

  double merged_divb = 0.0;
  if (NumberOfProcessors == 1) {
    // Merge g0 and g1 into one grid via CopyZonesFromGrid (exact RebuildHierarchy merge path).
    grid g_merged;
    build_ct_grid(g_merged, rank, dims, le0, re1, 0, 0, true);
    FLOAT zero_off[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    CheckTrue(g_merged.CopyZonesFromGrid(&g0, zero_off) != FAIL, "Merge CopyZonesFromGrid g0");
    CheckTrue(g_merged.CopyZonesFromGrid(&g1, zero_off) != FAIL, "Merge CopyZonesFromGrid g1");
    merged_divb = compute_max_divb(g_merged);
    CheckTrue(merged_divb < kDivBTol,
              "Merged single grid |div(B)|_max < tol after synchronized CT fallback");
  }
  if (MyProcessorNumber == 0) {
    std::printf("  CT sync fallback (np=%d): dByF=%.3e dEx=%.3e dEz=%.3e merged_divB=%.3e\n",
                NumberOfProcessors, max_dby, max_dex, max_dez, merged_divb);
    std::fflush(stdout);
  }
  delete[] sib[0].GridList;
  delete[] sib[1].GridList;

  // On 1 rank, also verify direct SolveRK2_Batch(kInternal) synchronizes touching {g0, g1}
  // while leaving a disjoint non-touching grid g2 on the nominal path.
  if (NumberOfProcessors == 1) {
    TopGridData meta3;
    init_ct_meta(meta3, rank, dims, CT_FourthOrder, MP5, HLLD, 2, 5);
    DualEnergyFormalism = 0;
    HighOrderParams.amr_high_order_time_interp = 1;
    HPParams.use_fofc = 0;
    for (int d = 0; d < 3; ++d) {
      meta3.LeftFaceBoundaryCondition[d] = outflow;
      meta3.RightFaceBoundaryCondition[d] = outflow;
    }
    const int d_a[3] = {10, 6, 10};
    const int d_b[3] = {10, 6, 10};
    const int d_c[3] = {10, 2, 10};
    const FLOAT la[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT ra[3] = {FLOAT(1.0), FLOAT(0.375), FLOAT(1.0)};
    const FLOAT lb[3] = {FLOAT(0.0), FLOAT(0.375), FLOAT(0.0)};
    const FLOAT rb[3] = {FLOAT(1.0), FLOAT(0.75), FLOAT(1.0)};
    const FLOAT lc[3] = {FLOAT(0.0), FLOAT(0.875), FLOAT(0.0)};
    const FLOAT rc[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid ga, gb, gc;
    build_ct_grid(ga, rank, d_a, la, ra, 0, 0, true);
    build_ct_grid(gb, rank, d_b, lb, rb, 0, 0, true);
    build_ct_grid(gc, rank, d_c, lc, rc, 0, 0, true);
    init_patch(ga, /*inject_spike=*/true);
    init_patch(gb, /*inject_spike=*/false);
    init_patch(gc, /*inject_spike=*/false);
    const Real dt_s0 = Real(0.015);
    ga.SetTimeStep(dt_s0);
    gb.SetTimeStep(dt_s0);
    gc.SetTimeStep(dt_s0);
    grid *batch3[3] = {&ga, &gb, &gc};
    CheckTrue(grid::CopyBaryonFieldToOldBaryonFieldBatch(batch3, 3, false) != FAIL,
              "Direct 3-grid CopyOld");
    int nsub3[3] = {0, 0, 0};
    CheckTrue(grid::SolveRK2_Batch(batch3, 3, /*stage=*/0, 0, nsub3, nullptr) != FAIL,
              "Direct SolveRK2_Batch stage 0");
    CheckTrue(!ga.HasValidDenseOutputSlopes(), "Direct batch: failing ga fell back");
    CheckTrue(!gb.HasValidDenseOutputSlopes(), "Direct batch: touching sibling gb fell back");
    CheckTrue(gc.HasValidDenseOutputSlopes(), "Direct batch: disjoint gc stayed nominal");
  }

  // Verify final-stage (TimeStepping=1, stage=0 == final_stage) synchronized CT fallback does
  // not poison CurrentMaximumDensity with discarded nominal kDefer overshoots on either the
  // failing grid or its smooth touching sibling (including across MPI ranks and on GPU).
  {
    const int saved_output_on_density = OutputOnDensity;
    const Real saved_max_density = CurrentMaximumDensity;
    TopGridData meta_d;
    init_ct_meta(meta_d, rank, dims, CT_FourthOrder, MP5, HLLD, /*time_stepping=*/1, 5);
    DualEnergyFormalism = 0;
    HighOrderParams.amr_high_order_time_interp = 1;
    HPParams.use_fofc = 0;
    OutputOnDensity = 1;
    CurrentMaximumDensity = Real(0.0);

    grid g_ext_d, gd0, gd1;
    build_ct_grid(g_ext_d, rank, dims, le0, re1, MyProcessorNumber, 0, true);
    build_ct_grid(gd0, rank, half, le0, re0, p0, 0, true);
    build_ct_grid(gd1, rank, half, le1, re1, p1, 0, true);
    ExternalBoundary ext_d;
    ext_d.Prepare(&g_ext_d);
    for (int d = 0; d < 3; ++d) {
      ext_d.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr);
    }
    init_patch(gd0, /*inject_spike=*/true);
    init_patch(gd1, /*inject_spike=*/false);
    // Inject a localized converging density peak strictly inside smooth sibling gd1 so nominal
    // MP5 produces a strictly higher peak density than diffusive ZERO+LLF fallback.
    if (gd1.ReturnProcessorNumber() == MyProcessorNumber) {
      const int d0 = gd1.GetGridDimension(0);
      const int d1 = gd1.GetGridDimension(1);
      const int sx = gd1.GetGridStartIndex(0);
      const int sy = gd1.GetGridStartIndex(1);
      const int sz = gd1.GetGridStartIndex(2);
      const Real gm1 = Gamma - Real(1.0);
      Real *rho = gd1.AccessBaryonField(0);
      Real *te = gd1.AccessBaryonField(1);
      Real *vx = gd1.AccessBaryonField(2);
      const Real *vy = gd1.AccessBaryonField(3);
      const Real *vz = gd1.AccessBaryonField(4);
      const Real *bx = gd1.AccessBaryonField(5);
      const Real *by = gd1.AccessBaryonField(6);
      const Real *bz = gd1.AccessBaryonField(7);
      const int ic = sx + 5;
      const int jc = sy + 4;
      const int kc = sz + 5;
      for (int di = -1; di <= 1; ++di) {
        const int idx = (kc * d1 + jc) * d0 + (ic + di);
        const Real r = (di == 0) ? Real(10.0) : Real(2.0);
        const Real u = (di < 0) ? Real(2.5) : ((di > 0) ? Real(-2.5) : Real(0.0));
        const Real v2 = u * u + vy[idx] * vy[idx] + vz[idx] * vz[idx];
        const Real b2 = bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx];
        rho[idx] = r;
        vx[idx] = u;
        te[idx] = Real(0.5) / (gm1 * r) + Real(0.5) * v2 + Real(0.5) * b2 / r;
      }
    }

    HierarchyEntry hd0, hd1;
    hd0.GridData = &gd0;
    hd0.NextGridThisLevel = &hd1;
    hd0.NextGridNextLevel = nullptr;
    hd0.ParentGrid = nullptr;
    hd1.GridData = &gd1;
    hd1.NextGridThisLevel = nullptr;
    hd1.NextGridNextLevel = nullptr;
    hd1.ParentGrid = nullptr;
    HierarchyEntry *dgrids[2] = {&hd0, &hd1};
    SiblingGridList dsib[2];
    dsib[0].NumberOfSiblings = 2;
    dsib[0].GridList = new grid *[2]{&gd0, &gd1};
    dsib[1].NumberOfSiblings = 2;
    dsib[1].GridList = new grid *[2]{&gd0, &gd1};
    LevelHierarchyEntry dl0, dl1;
    dl0.GridData = &gd0;
    dl0.GridHierarchyEntry = &hd0;
    dl0.NextGridThisLevel = &dl1;
    dl1.GridData = &gd1;
    dl1.GridHierarchyEntry = &hd1;
    dl1.NextGridThisLevel = nullptr;
    LevelHierarchyEntry *dla[MAX_DEPTH_OF_HIERARCHY] = {};
    dla[0] = &dl0;
    SiblingGridList *dsib_st[MAX_DEPTH_OF_HIERARCHY] = {};
    dsib_st[0] = dsib;

    const Real dt_d = Real(0.015);
    gd0.SetTimeStep(dt_d);
    gd1.SetTimeStep(dt_d);
    CheckTrue(SetBoundaryConditions(dgrids, 2, dsib, 0, &meta_d, &ext_d, &dl0) != FAIL,
              "Final-stage density test SetBoundaryConditions");
    std::vector<int> d_order = {0, 1};
    int d_loc = 0;
    for (int g_i = 0; g_i < 2; ++g_i) {
      if (dgrids[g_i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        ++d_loc;
      }
    }
    int d_nsub[2] = {0, 0};
    fluxes **d_sflux[2] = {nullptr, nullptr};
    int d_cyc[MAX_DEPTH_OF_HIERARCHY] = {};
    Real d_norm = Real(0.0);
    CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                  /*stage=*/0, dgrids, d_order, 2, d_loc, 0, d_cyc, d_nsub, d_sflux, &meta_d,
                  &ext_d, dsib, &dl0, dla, dsib_st, &d_norm, dt_d,
                  /*allow_halo_overlap=*/false) != FAIL,
              "Final-stage density test AdvanceLevelRK2Stage succeeded");

    int gd0_dv = (gd0.ReturnProcessorNumber() == MyProcessorNumber)
                     ? (gd0.HasValidDenseOutputSlopes() ? 1 : 0)
                     : 0;
    int gd1_dv = (gd1.ReturnProcessorNumber() == MyProcessorNumber)
                     ? (gd1.HasValidDenseOutputSlopes() ? 1 : 0)
                     : 0;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &gd0_dv, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &gd1_dv, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    CheckTrue(gd0_dv == 0 && gd1_dv == 0,
              "Final-stage density test triggered synchronized fallback on both siblings");

    Real actual_local_max = Real(0.0);
    grid *local_pair[2] = {&gd0, &gd1};
    for (grid *g : local_pair) {
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *rho = g->AccessBaryonField(0);
      const int sz = g->GetGridSize();
      for (int idx = 0; idx < sz; ++idx) {
        if (rho[idx] > actual_local_max) {
          actual_local_max = rho[idx];
        }
      }
    }
    CheckNear(static_cast<double>(CurrentMaximumDensity), static_cast<double>(actual_local_max),
              kParityTol * std::max(1.0, static_cast<double>(actual_local_max)),
              "CurrentMaximumDensity matches post-fallback density (no kDefer overshoot leak)");
    delete[] dsib[0].GridList;
    delete[] dsib[1].GridList;
    OutputOnDensity = saved_output_on_density;
    CurrentMaximumDensity = saved_max_density;
  }

  // Verify periodic wrap-seam CT fallback synchronization via MetaData: 3 grids along y where
  // g0 ([0, 0.25], failing) and g2 ([0.75, 1.0], smooth, rank 1 when np > 1) touch ONLY across
  // the periodic y = 0 / 1 boundary, while g1 ([0.375, 0.625]) is strictly disjoint.
  {
    const int pdims[3] = {10, 24, 10};
    const int psub[3] = {10, 6, 10};
    TopGridData meta_p;
    init_ct_meta(meta_p, rank, pdims, CT_FourthOrder, MP5, HLLD, /*time_stepping=*/2, 5);
    DualEnergyFormalism = 0;
    HighOrderParams.amr_high_order_time_interp = 1;
    HPParams.use_fofc = 0;

    const FLOAT lp0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT rp0[3] = {FLOAT(1.0), FLOAT(0.25), FLOAT(1.0)};
    const FLOAT lp1[3] = {FLOAT(0.0), FLOAT(0.375), FLOAT(0.0)};
    const FLOAT rp1[3] = {FLOAT(1.0), FLOAT(0.625), FLOAT(1.0)};
    const FLOAT lp2[3] = {FLOAT(0.0), FLOAT(0.75), FLOAT(0.0)};
    const FLOAT rp2[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid gp_ext, gp0, gp1, gp2;
    build_ct_grid(gp_ext, rank, pdims, lp0, rp2, MyProcessorNumber, 0, true);
    build_ct_grid(gp0, rank, psub, lp0, rp0, p0, 0, true);
    build_ct_grid(gp1, rank, psub, lp1, rp1, p0, 0, true);
    build_ct_grid(gp2, rank, psub, lp2, rp2, p1, 0, true);
    ExternalBoundary ext_p;
    ext_p.Prepare(&gp_ext);
    for (int d = 0; d < 3; ++d) {
      ext_p.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr);
    }
    init_patch(gp0, /*inject_spike=*/true);
    init_patch(gp1, /*inject_spike=*/false);
    init_patch(gp2, /*inject_spike=*/false);

    HierarchyEntry hp0, hp1, hp2;
    hp0.GridData = &gp0;
    hp0.NextGridThisLevel = &hp1;
    hp0.NextGridNextLevel = nullptr;
    hp0.ParentGrid = nullptr;
    hp1.GridData = &gp1;
    hp1.NextGridThisLevel = &hp2;
    hp1.NextGridNextLevel = nullptr;
    hp1.ParentGrid = nullptr;
    hp2.GridData = &gp2;
    hp2.NextGridThisLevel = nullptr;
    hp2.NextGridNextLevel = nullptr;
    hp2.ParentGrid = nullptr;
    HierarchyEntry *pgrids[3] = {&hp0, &hp1, &hp2};
    LevelHierarchyEntry pl0, pl1, pl2;
    pl0.GridData = &gp0;
    pl0.GridHierarchyEntry = &hp0;
    pl0.NextGridThisLevel = &pl1;
    pl1.GridData = &gp1;
    pl1.GridHierarchyEntry = &hp1;
    pl1.NextGridThisLevel = &pl2;
    pl2.GridData = &gp2;
    pl2.GridHierarchyEntry = &hp2;
    pl2.NextGridThisLevel = nullptr;
    LevelHierarchyEntry *pla[MAX_DEPTH_OF_HIERARCHY] = {};
    pla[0] = &pl0;

    const Real dt_p = Real(0.015);
    gp0.SetTimeStep(dt_p);
    gp1.SetTimeStep(dt_p);
    gp2.SetTimeStep(dt_p);
    std::vector<int> p_order = {0, 1, 2};
    int p_loc = 0;
    for (int g_i = 0; g_i < 3; ++g_i) {
      if (pgrids[g_i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        ++p_loc;
      }
    }
    int p_nsub[3] = {0, 0, 0};
    fluxes **p_sflux[3] = {nullptr, nullptr, nullptr};
    int p_cyc[MAX_DEPTH_OF_HIERARCHY] = {};
    Real p_norm = Real(0.0);
    CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                  /*stage=*/0, pgrids, p_order, 3, p_loc, 0, p_cyc, p_nsub, p_sflux, &meta_p,
                  &ext_p, nullptr, &pl0, pla, nullptr, &p_norm, dt_p,
                  /*allow_halo_overlap=*/false) != FAIL,
              "Periodic wrap-seam CT fallback AdvanceLevelRK2Stage(stage=0) succeeded");

    int gp_dv[3] = {
        (gp0.ReturnProcessorNumber() == MyProcessorNumber && gp0.HasValidDenseOutputSlopes()) ? 1
                                                                                              : 0,
        (gp1.ReturnProcessorNumber() == MyProcessorNumber && gp1.HasValidDenseOutputSlopes()) ? 1
                                                                                              : 0,
        (gp2.ReturnProcessorNumber() == MyProcessorNumber && gp2.HasValidDenseOutputSlopes()) ? 1
                                                                                              : 0,
    };
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, gp_dv, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    CheckTrue(gp_dv[0] == 0, "Periodic wrap-seam: failing gp0 fell back");
    CheckTrue(gp_dv[2] == 0, "Periodic wrap-seam: periodic-touching gp2 synchronized fallback");
    CheckTrue(gp_dv[1] == 1, "Periodic wrap-seam: disjoint middle gp1 stayed nominal");

    // Verify shared periodic wrap seam (gp0 -y face at y=0 vs gp2 +y face at y=1) matches.
    std::vector<double> pby0(n_by, 0.0), pby2(n_by, 0.0);
    std::vector<double> pex0(n_ex, 0.0), pex2(n_ex, 0.0);
    std::vector<double> pez0(n_ez, 0.0), pez2(n_ez, 0.0);
    extract_seam(gp0, /*right_y=*/false, pby0, pex0, pez0);
    extract_seam(gp2, /*right_y=*/true, pby2, pex2, pez2);
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, pby0.data(), static_cast<int>(pby0.size()), MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, pby2.data(), static_cast<int>(pby2.size()), MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, pex0.data(), static_cast<int>(pex0.size()), MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, pex2.data(), static_cast<int>(pex2.size()), MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, pez0.data(), static_cast<int>(pez0.size()), MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, pez2.data(), static_cast<int>(pez2.size()), MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif
    double p_dby = 0.0, p_dex = 0.0, p_dez = 0.0;
    for (std::size_t i = 0; i < pby0.size(); ++i) {
      p_dby = std::max(p_dby, std::fabs(pby0[i] - pby2[i]));
    }
    for (std::size_t i = 0; i < pex0.size(); ++i) {
      p_dex = std::max(p_dex, std::fabs(pex0[i] - pex2[i]));
    }
    for (std::size_t i = 0; i < pez0.size(); ++i) {
      p_dez = std::max(p_dez, std::fabs(pez0[i] - pez2[i]));
    }
    CheckTrue(p_dby < kDivBTol, "Periodic wrap-seam ByF matches after synchronized CT fallback");
    CheckTrue(p_dex < kDivBTol, "Periodic wrap-seam Ex matches after synchronized CT fallback");
    CheckTrue(p_dez < kDivBTol, "Periodic wrap-seam Ez matches after synchronized CT fallback");
  }
}

// Verify lazy HP order initialization in AdvanceLevelRK2Stage (e.g., ASCII restart without
// RebuildHierarchy) enforces same-level CT connected-component consensus across touching siblings.
void TestCTHPLazyRestartConsensus() {
  if (MyProcessorNumber == 0) {
    std::printf("  Running TestCTHPLazyRestartConsensus (np=%d)...\n", NumberOfProcessors);
  }
  const int dims[3] = {16, 16, 1};
  const int half[3] = {8, 16, 1};
  TopGridData meta;
  init_ct_meta(meta, 2, dims, CT_FourthOrder, PLM, HLLD, 2, 5);
  HPParams.enabled = 1;
  HPParams.min_order = enzo::hp::kOrderPLM;
  HPParams.max_order = enzo::hp::kOrderHigh;
  HPParams.high_scheme = MP5;
  HPParams.use_fofc = 1;
  HPParams.trim_active_ghosts = 1;

  const FLOAT le0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT le1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const int p0 = 0;
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  grid g_ext, g0, g1;
  build_ct_grid(g_ext, 2, dims, le0, re1, MyProcessorNumber, 0, true);
  build_ct_grid(g0, 2, half, le0, re0, p0, 0, true);
  build_ct_grid(g1, 2, half, le1, re1, p1, 0, true);
  ExternalBoundary ext;
  ext.Prepare(&g_ext);
  for (int d = 0; d < 2; ++d) {
    ext.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr);
  }
  if (MyProcessorNumber == p0) {
    init_field_loop_2d(g0, false, false);
    // Inject a strong pressure/density shock in g0's interior so sensor picks kOrderPLM (1).
    const int d0 = g0.GetGridDimension(0);
    const int s0 = g0.GetGridStartIndex(0), s1 = g0.GetGridStartIndex(1);
    const int e1 = g0.GetGridEndIndex(1);
    const Real gm1 = Gamma - Real(1.0);
    for (int j = s1; j <= e1; ++j) {
      for (int i = s0 + 2; i <= s0 + 4; ++i) {
        const int idx = j * d0 + i;
        g0.AccessBaryonField(0)[idx] = Real(10.0);
        const Real vx = g0.AccessBaryonField(2)[idx];
        const Real vy = g0.AccessBaryonField(3)[idx];
        const Real vz = g0.AccessBaryonField(4)[idx];
        const Real bx = g0.AccessBaryonField(5)[idx];
        const Real by = g0.AccessBaryonField(6)[idx];
        const Real bz = g0.AccessBaryonField(7)[idx];
        g0.AccessBaryonField(1)[idx] = Real(50.0) / (gm1 * Real(10.0)) +
                                       Real(0.5) * (vx * vx + vy * vy + vz * vz) +
                                       Real(0.5) * (bx * bx + by * by + bz * bz) / Real(10.0);
      }
    }
  }
  if (MyProcessorNumber == p1) {
    init_field_loop_2d(g1, false, false);
  }
  // Simulate ASCII hierarchy restart: LocalReconstructionOrder == -1 on both grids.
  g0.SetLocalReconstructionOrder(-1);
  g1.SetLocalReconstructionOrder(-1);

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
  sib[0].NumberOfSiblings = 2;
  sib[0].GridList = new grid *[2]{&g0, &g1};
  sib[1].NumberOfSiblings = 2;
  sib[1].GridList = new grid *[2]{&g0, &g1};
  LevelHierarchyEntry l0, l1;
  l0.GridData = &g0;
  l0.GridHierarchyEntry = &h0;
  l0.NextGridThisLevel = &l1;
  l1.GridData = &g1;
  l1.GridHierarchyEntry = &h1;
  l1.NextGridThisLevel = nullptr;
  LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY] = {};
  level_array[0] = &l0;
  SiblingGridList *sib_storage[MAX_DEPTH_OF_HIERARCHY] = {};
  sib_storage[0] = sib;

  const Real dt = Real(0.002);
  g0.SetTimeStep(dt);
  g1.SetTimeStep(dt);
  CheckTrue(SetBoundaryConditions(grids, 2, sib, 0, &meta, &ext, &l0) != FAIL,
            "HP lazy restart SetBoundaryConditions");
  std::vector<int> hydro_order = {0, 1};
  int local_grids = 0;
  for (int g_i = 0; g_i < 2; ++g_i) {
    if (grids[g_i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      ++local_grids;
    }
  }
  int nsub[2] = {0, 0};
  fluxes **sflux[2] = {nullptr, nullptr};
  int cycle_count[MAX_DEPTH_OF_HIERARCHY] = {};
  Real norm = Real(0.0);
  CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                /*stage=*/0, grids, hydro_order, 2, local_grids, 0, cycle_count, nsub, sflux, &meta,
                &ext, sib, &l0, level_array, sib_storage, &norm, dt,
                /*allow_halo_overlap=*/false) != FAIL,
            "HP lazy restart AdvanceLevelRK2Stage(stage=0) succeeded");

  CheckTrue(g0.GetLocalReconstructionOrder() == enzo::hp::kOrderPLM,
            "HP lazy restart shocked g0 selected kOrderPLM");
  CheckTrue(g1.GetLocalReconstructionOrder() == g0.GetLocalReconstructionOrder(),
            "HP lazy restart enforced CT component order consensus on smooth sibling g1");
  CheckTrue(g1.GetEffectiveGhostZones() == g0.GetEffectiveGhostZones(),
            "HP lazy restart enforced CT component EffectiveGhostZones consensus");

  // Verify shared x = 0.5 seam BxF and Ez match to machine precision.
  const int ny = half[1];
  std::vector<double> bx0(static_cast<std::size_t>(ny), 0.0);
  std::vector<double> bx1(static_cast<std::size_t>(ny), 0.0);
  std::vector<double> ez0(static_cast<std::size_t>(ny + 1), 0.0);
  std::vector<double> ez1(static_cast<std::size_t>(ny + 1), 0.0);
  if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
    g0.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    const int ix = g0.GetGridEndIndex(0) + 1;
    const int sy = g0.GetGridStartIndex(1);
    const int bxd0 = g0.GetMagneticDim(0, 0);
    const int ezd0 = g0.GetElectricDim(2, 0);
    for (int j = 0; j < ny; ++j) {
      bx0[static_cast<std::size_t>(j)] =
          static_cast<double>(g0.GetMagneticFieldHost(0)[(sy + j) * bxd0 + ix]);
    }
    for (int j = 0; j <= ny; ++j) {
      ez0[static_cast<std::size_t>(j)] =
          static_cast<double>(g0.GetElectricFieldHost(2)[(sy + j) * ezd0 + ix]);
    }
  }
  if (g1.ReturnProcessorNumber() == MyProcessorNumber) {
    g1.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    const int ix = g1.GetGridStartIndex(0);
    const int sy = g1.GetGridStartIndex(1);
    const int bxd0 = g1.GetMagneticDim(0, 0);
    const int ezd0 = g1.GetElectricDim(2, 0);
    for (int j = 0; j < ny; ++j) {
      bx1[static_cast<std::size_t>(j)] =
          static_cast<double>(g1.GetMagneticFieldHost(0)[(sy + j) * bxd0 + ix]);
    }
    for (int j = 0; j <= ny; ++j) {
      ez1[static_cast<std::size_t>(j)] =
          static_cast<double>(g1.GetElectricFieldHost(2)[(sy + j) * ezd0 + ix]);
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, bx0.data(), ny, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, bx1.data(), ny, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, ez0.data(), ny + 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, ez1.data(), ny + 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  double max_dbx = 0.0, max_dez = 0.0;
  for (int j = 0; j < ny; ++j) {
    max_dbx = std::max(
        max_dbx, std::fabs(bx0[static_cast<std::size_t>(j)] - bx1[static_cast<std::size_t>(j)]));
  }
  for (int j = 0; j <= ny; ++j) {
    max_dez = std::max(
        max_dez, std::fabs(ez0[static_cast<std::size_t>(j)] - ez1[static_cast<std::size_t>(j)]));
  }
  CheckTrue(max_dbx < kDivBTol, "HP lazy restart shared seam BxF exact");
  CheckTrue(max_dez < kDivBTol, "HP lazy restart shared seam Ez exact");
  delete[] sib[0].GridList;
  delete[] sib[1].GridList;

  // Verify CT_UCT_HLLD (use_fofc=0, trim_active_ghosts=1, NumberOfGhostZones=4):
  // (a) A pre-existing larger EffectiveGhostZones (e.g., 4) on an initialized touching sibling
  //     is NOT clobbered down to req_g (2) by enforce_ct_order_consensus_level and is propagated
  //     to the newly classified unset (-1) sibling.
  // (b) On a multi-level restart where both coarse siblings start unset (-1) and a child grid
  //     exists on LevelArray[1] overlapping g0 only, ComputeHPOrderAndCTConsensusForLevel
  //     enforces the parent-stencil lower bound (ceil(4/2) + 1 = 3) on g0 and propagates 3
  //     across the touching CT component to g1.
  {
    TopGridData meta_u;
    init_ct_meta(meta_u, 2, dims, CT_UCT_HLLD, PLM, HLLD, 2, 4);
    MaximumRefinementLevel = 1;
    RefineBy = 2;
    HPParams.enabled = 1;
    HPParams.min_order = enzo::hp::kOrderPLM;
    HPParams.max_order = enzo::hp::kOrderHigh;
    HPParams.high_scheme = MP5;
    HPParams.use_fofc = 0;
    HPParams.trim_active_ghosts = 1;

    grid gu_ext, gu0, gu1, gu_child;
    build_ct_grid(gu_ext, 2, dims, le0, re1, MyProcessorNumber, 0, true);
    build_ct_grid(gu0, 2, half, le0, re0, p0, 0, true);
    build_ct_grid(gu1, 2, half, le1, re1, p1, 0, true);
    const int cdims[3] = {8, 8, 1};
    const FLOAT cl[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT cr[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(1.0)};
    build_ct_grid(gu_child, 2, cdims, cl, cr, p0, 1, true);
    ExternalBoundary ext_u;
    ext_u.Prepare(&gu_ext);
    for (int d = 0; d < 2; ++d) {
      ext_u.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr);
    }
    auto init_shocked_2d = [](grid &g) {
      init_field_loop_2d(g, false, false);
      const int d0 = g.GetGridDimension(0);
      const int s0 = g.GetGridStartIndex(0), s1 = g.GetGridStartIndex(1);
      const int e1 = g.GetGridEndIndex(1);
      const Real gm1 = Gamma - Real(1.0);
      for (int j = s1; j <= e1; ++j) {
        for (int i = s0 + 2; i <= s0 + 4; ++i) {
          const int idx = j * d0 + i;
          g.AccessBaryonField(0)[idx] = Real(10.0);
          const Real vx = g.AccessBaryonField(2)[idx];
          const Real vy = g.AccessBaryonField(3)[idx];
          const Real vz = g.AccessBaryonField(4)[idx];
          const Real bx = g.AccessBaryonField(5)[idx];
          const Real by = g.AccessBaryonField(6)[idx];
          const Real bz = g.AccessBaryonField(7)[idx];
          g.AccessBaryonField(1)[idx] = Real(50.0) / (gm1 * Real(10.0)) +
                                        Real(0.5) * (vx * vx + vy * vy + vz * vz) +
                                        Real(0.5) * (bx * bx + by * by + bz * bz) / Real(10.0);
        }
      }
    };
    if (MyProcessorNumber == p0) {
      init_shocked_2d(gu0);
    }
    if (MyProcessorNumber == p1) {
      init_field_loop_2d(gu1, false, false);
    }

    HierarchyEntry hu0, hu1, huc;
    hu0.GridData = &gu0;
    hu0.NextGridThisLevel = &hu1;
    hu0.NextGridNextLevel = &huc;
    hu0.ParentGrid = nullptr;
    hu1.GridData = &gu1;
    hu1.NextGridThisLevel = nullptr;
    hu1.NextGridNextLevel = nullptr;
    hu1.ParentGrid = nullptr;
    huc.GridData = &gu_child;
    huc.NextGridThisLevel = nullptr;
    huc.NextGridNextLevel = nullptr;
    huc.ParentGrid = &hu0;
    HierarchyEntry *ugrids[2] = {&hu0, &hu1};
    SiblingGridList usib[2];
    usib[0].NumberOfSiblings = 2;
    usib[0].GridList = new grid *[2]{&gu0, &gu1};
    usib[1].NumberOfSiblings = 2;
    usib[1].GridList = new grid *[2]{&gu0, &gu1};
    LevelHierarchyEntry ul0, ul1, ulc;
    ul0.GridData = &gu0;
    ul0.GridHierarchyEntry = &hu0;
    ul0.NextGridThisLevel = &ul1;
    ul1.GridData = &gu1;
    ul1.GridHierarchyEntry = &hu1;
    ul1.NextGridThisLevel = nullptr;
    ulc.GridData = &gu_child;
    ulc.GridHierarchyEntry = &huc;
    ulc.NextGridThisLevel = nullptr;
    LevelHierarchyEntry *ula[MAX_DEPTH_OF_HIERARCHY] = {};
    ula[0] = &ul0;
    ula[1] = &ulc;
    SiblingGridList *usib_st[MAX_DEPTH_OF_HIERARCHY] = {};
    usib_st[0] = usib;

    gu0.SetTimeStep(dt);
    gu1.SetTimeStep(dt);
    CheckTrue(SetBoundaryConditions(ugrids, 2, usib, 0, &meta_u, &ext_u, &ul0) != FAIL,
              "CT_UCT_HLLD lazy restart SetBoundaryConditions");

    // Sub-case (a): gu0 unset (-1), touching gu1 already initialized with EffectiveGhostZones=4.
    gu0.SetLocalReconstructionOrder(-1);
    gu1.SetLocalReconstructionOrder(enzo::hp::kOrderHigh);
    gu1.SetActiveGhostZones(3);
    gu1.SetEffectiveGhostZones(4);
    grid *u_all[2] = {&gu0, &gu1};
    CheckTrue(ComputeHPOrderAndCTConsensusForLevel(u_all, 2, &meta_u, nullptr) != FAIL,
              "CT_UCT_HLLD lazy consensus (preserved eff_g) succeeded");
    CheckTrue(gu0.GetLocalReconstructionOrder() == enzo::hp::kOrderPLM &&
                  gu1.GetLocalReconstructionOrder() == enzo::hp::kOrderPLM,
              "CT_UCT_HLLD lazy consensus lowered touching component to kOrderPLM");
    CheckTrue(gu0.GetActiveGhostZones() == 2 && gu1.GetActiveGhostZones() == 2,
              "CT_UCT_HLLD lazy consensus set ActiveGhostZones to 2 for kOrderPLM");
    CheckTrue(gu0.GetEffectiveGhostZones() == 4 && gu1.GetEffectiveGhostZones() == 4,
              "CT_UCT_HLLD lazy consensus preserved and propagated EffectiveGhostZones=4");

    // Sub-case (b): multi-level restart where both gu0 and gu1 start unset (-1) and child on
    // LevelArray[1] overlaps gu0 only; AdvanceLevelRK2Stage must lift EffectiveGhostZones to 3.
    if (MyProcessorNumber == p1) {
      init_shocked_2d(gu1);
    }
    gu0.SetLocalReconstructionOrder(-1);
    gu1.SetLocalReconstructionOrder(-1);
    gu0.SetEffectiveGhostZones(4);
    gu1.SetEffectiveGhostZones(4);
    CheckTrue(SetBoundaryConditions(ugrids, 2, usib, 0, &meta_u, &ext_u, &ul0) != FAIL,
              "CT_UCT_HLLD multi-level restart SetBoundaryConditions");
    CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                  /*stage=*/0, ugrids, hydro_order, 2, local_grids, 0, cycle_count, nsub, sflux,
                  &meta_u, &ext_u, usib, &ul0, ula, usib_st, &norm, dt,
                  /*allow_halo_overlap=*/false) != FAIL,
              "CT_UCT_HLLD multi-level restart AdvanceLevelRK2Stage(stage=0) succeeded");
    CheckTrue(gu0.GetLocalReconstructionOrder() == enzo::hp::kOrderPLM &&
                  gu1.GetLocalReconstructionOrder() == enzo::hp::kOrderPLM,
              "CT_UCT_HLLD multi-level restart selected kOrderPLM");
    CheckTrue(gu0.GetActiveGhostZones() == 2 && gu1.GetActiveGhostZones() == 2,
              "CT_UCT_HLLD multi-level restart trimmed ActiveGhostZones to 2");
    CheckTrue(gu0.GetEffectiveGhostZones() == 3 && gu1.GetEffectiveGhostZones() == 3,
              "CT_UCT_HLLD multi-level restart enforced parent-stencil EffectiveGhostZones=3 on "
              "both touching CT siblings");
    delete[] usib[0].GridList;
    delete[] usib[1].GridList;
  }
}

void TestMhdCtCheckpointRestartAndExtMagBC() {
  if (MyProcessorNumber == 0) {
    std::printf("  [TEST] MHD-CT CheckpointRestart round-trip, PhotonTime, & ExtMagBC...\n");
  }
  TopGridData meta;
  SetDefaultGlobalValues(meta);
  HydroMethod = MHD_Li;
  MHD_CT_Method = CT_UCT_HLLD;
  DualEnergyFormalism = FALSE;
  NumberOfGhostZones = 3;
  Gamma = Real(5.0 / 3.0);
  meta.TopGridRank = 3;
  for (int d = 0; d < 3; ++d) {
    meta.TopGridDims[d] = 8;
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    meta.LeftFaceBoundaryCondition[d] = outflow;
    meta.RightFaceBoundaryCondition[d] = reflecting;
  }

  // Part A: Bit-exact Group_WriteGrid(WriteEverything=TRUE) -> Group_ReadGrid(CheckpointRestart).
  {
    const char *saved_labels[8];
    for (int f = 0; f < 8; ++f) {
      saved_labels[f] = DataLabel[f];
    }
    DataLabel[0] = const_cast<char *>("Density");
    DataLabel[1] = const_cast<char *>("TotalEnergy");
    DataLabel[2] = const_cast<char *>("x-velocity");
    DataLabel[3] = const_cast<char *>("y-velocity");
    DataLabel[4] = const_cast<char *>("z-velocity");
    DataLabel[5] = const_cast<char *>("Bx");
    DataLabel[6] = const_cast<char *>("By");
    DataLabel[7] = const_cast<char *>("Bz");
    MHDCTSetupFieldLabels();

    const int act[3] = {8, 8, 8};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid gw;
    build_ct_grid(gw, 3, act, le, re, 0, 1, true);
    gw.SetTime(FLOAT(0.25));
    gw.SetTimeStep(Real(1.0e-3));
    gw.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                     enzo::target::AccessMode::kReadWrite);
    const int gsz = gw.GetGridDimension(0) * gw.GetGridDimension(1) * gw.GetGridDimension(2);
    for (int i = 0; i < gsz; ++i) {
      gw.AccessBaryonField(0)[i] = Real(1.0) + Real(1.0e-3) * Real(i % 17);
      gw.AccessBaryonField(1)[i] = Real(2.5) + Real(1.0e-4) * Real(i % 13);
    }
    for (int f = 0; f < 3; ++f) {
      Real *bf = gw.GetMagneticFieldHost(f);
      Real *ef = gw.GetElectricFieldHost(f);
      Real *aef = gw.AvgElectricField[f];
      const int msz = gw.GetMagneticSize(f);
      const int esz = gw.GetElectricSize(f);
      for (int i = 0; i < msz; ++i) {
        bf[i] = Real(0.1 * (f + 1)) + Real(1.0e-4) * Real((i * 7 + f) % 97);
      }
      for (int i = 0; i < esz; ++i) {
        ef[i] = Real(0.05 * (f + 1)) + Real(1.0e-5) * Real((i * 5 + f) % 73);
        aef[i] = Real(-0.07 * (f + 1)) + Real(1.0e-5) * Real((i * 13 + f) % 67);
      }
    }
    gw.CenterMagneticField();
    gw.CopyBaryonFieldToOldBaryonField();
    gw.RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadWrite);
    for (int f = 0; f < 3; ++f) {
      Real *obf = gw.GetOldMagneticFieldHost(f);
      const int msz = gw.GetMagneticSize(f);
      for (int i = 0; i < msz; ++i) {
        obf[i] = Real(-0.2 * (f + 1)) + Real(1.0e-4) * Real((i * 11 + f) % 89);
      }
    }

    char base_path[256];
    char h5_path[300];
    char hier_path[300];
    std::snprintf(base_path, sizeof(base_path), "/tmp/enzo_test_mhd_ct_ckpt_%d",
                  static_cast<int>(MyProcessorNumber));
    std::snprintf(h5_path, sizeof(h5_path), "%s.cpu0000", base_path);
    std::snprintf(hier_path, sizeof(hier_path), "%s.hierarchy", base_path);
    std::remove(h5_path);
    std::remove(hier_path);

    hid_t fid = H5Fcreate(h5_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    CheckTrue(fid >= 0, "MHD-CT checkpoint H5Fcreate succeeded");
    FILE *hf = std::fopen(hier_path, "w");
    CheckTrue(hf != nullptr, "MHD-CT checkpoint hierarchy fopen(w) succeeded");
    const int saved_ckpt = CheckpointRestart;
    CheckpointRestart = FALSE;
    CheckTrue(gw.Group_WriteGrid(hf, base_path, 1, fid, /*WriteEverything=*/TRUE) != FAIL,
              "MHD-CT Group_WriteGrid(WriteEverything=TRUE) succeeded");
    std::fclose(hf);
    H5Fclose(fid);

    grid gr;
    gr.SetProcessorNumber(0);
    gr.SetLevel(1);
    fid = H5Fopen(h5_path, H5F_ACC_RDONLY, H5P_DEFAULT);
    CheckTrue(fid >= 0, "MHD-CT checkpoint H5Fopen succeeded");
    hf = std::fopen(hier_path, "r");
    CheckTrue(hf != nullptr, "MHD-CT checkpoint hierarchy fopen(r) succeeded");
    char task_line[256];
    CheckTrue(std::fgets(task_line, sizeof(task_line), hf) != nullptr,
              "MHD-CT checkpoint skipped Task header line");
    CheckpointRestart = TRUE;
    CheckTrue(gr.Group_ReadGrid(hf, 1, fid, h5_path, /*ReadText=*/TRUE, /*ReadData=*/TRUE,
                                /*ReadParticlesOnly=*/false, /*ReadEverything=*/TRUE) != FAIL,
              "MHD-CT Group_ReadGrid(CheckpointRestart=TRUE, ReadEverything=TRUE) succeeded");
    std::fclose(hf);
    H5Fclose(fid);
    CheckpointRestart = saved_ckpt;
    std::remove(h5_path);
    std::remove(hier_path);

    gr.RequireOnHost(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                     enzo::target::AccessMode::kReadOnly);
    gw.RequireOnHost(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                     enzo::target::AccessMode::kReadOnly);
    for (int f = 0; f < 3; ++f) {
      const int msz = gw.GetMagneticSize(f);
      const int esz = gw.GetElectricSize(f);
      const Real *b_w = gw.GetMagneticFieldHost(f);
      const Real *b_r = gr.GetMagneticFieldHost(f);
      const Real *ob_w = gw.GetOldMagneticFieldHost(f);
      const Real *ob_r = gr.GetOldMagneticFieldHost(f);
      const Real *e_w = gw.GetElectricFieldHost(f);
      const Real *e_r = gr.GetElectricFieldHost(f);
      const Real *ae_w = gw.AvgElectricField[f];
      const Real *ae_r = gr.AvgElectricField[f];
      CheckTrue(b_r != nullptr && ob_r != nullptr && e_r != nullptr && ae_r != nullptr,
                "MHD-CT checkpoint restored all 4 face/edge arrays");
      bool mag_exact = true, old_exact = true, elec_exact = true, avg_exact = true;
      for (int i = 0; i < msz; ++i) {
        if (b_w[i] != b_r[i]) {
          mag_exact = false;
        }
        if (ob_w[i] != ob_r[i]) {
          old_exact = false;
        }
      }
      for (int i = 0; i < esz; ++i) {
        if (e_w[i] != e_r[i]) {
          elec_exact = false;
        }
        if (ae_w[i] != ae_r[i]) {
          avg_exact = false;
        }
      }
      CheckTrue(mag_exact, "MHD-CT checkpoint MagneticField (active + ghosts) bit-exact");
      CheckTrue(old_exact, "MHD-CT checkpoint OldMagneticField bit-exact");
      CheckTrue(elec_exact, "MHD-CT checkpoint ElectricField bit-exact");
      CheckTrue(avg_exact, "MHD-CT checkpoint AvgElectricField bit-exact");
    }
    for (int f = 0; f < 8; ++f) {
      DataLabel[f] = const_cast<char *>(saved_labels[f]);
    }
  }

  // Part B: Non-periodic ExternalBoundary magnetic BC GPU vs CPU host parity (I5).
  {
    const int act[3] = {8, 8, 8};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g_ref, g_dev;
    build_ct_grid(g_ref, 3, act, le, re, 0, 0, true);
    build_ct_grid(g_dev, 3, act, le, re, 0, 0, true);
    for (int f = 0; f < 3; ++f) {
      Real *br = g_ref.GetMagneticFieldHost(f);
      Real *bd = g_dev.GetMagneticFieldHost(f);
      const int msz = g_ref.GetMagneticSize(f);
      for (int i = 0; i < msz; ++i) {
        const Real v = Real(0.25 * (f + 1)) + Real(0.01) * Real((i * 19 + f * 3) % 53);
        br[i] = v;
        bd[i] = v;
      }
    }
    g_ref.CenterMagneticField();
    g_dev.CenterMagneticField();

    ExternalBoundary ext;
    ext.Prepare(&g_ref);
    boundary_type lbc[3] = {outflow, reflecting, inflow};
    boundary_type rbc[3] = {reflecting, inflow, outflow};
    Real dummy_val[8] = {Real(1.0), Real(1.0), Real(0.0), Real(0.0),
                         Real(0.0), Real(0.0), Real(0.0), Real(0.0)};
    for (int d = 0; d < 3; ++d) {
      ext.InitializeExternalBoundaryFace(d, lbc[d], rbc[d], dummy_val, dummy_val);
    }

    int gdims[3] = {g_ref.GetGridDimension(0), g_ref.GetGridDimension(1),
                    g_ref.GetGridDimension(2)};
    int goff[3] = {0, 0, 0};
    int gs[3] = {g_ref.GetGridStartIndex(0), g_ref.GetGridStartIndex(1),
                 g_ref.GetGridStartIndex(2)};
    int ge[3] = {g_ref.GetGridEndIndex(0), g_ref.GetGridEndIndex(1), g_ref.GetGridEndIndex(2)};
    CheckTrue(ext.SetMagneticBoundary(3, gdims, goff, gs, ge, g_ref.GetMagneticFieldHost(0),
                                      Bfield1) != FAIL,
              "Host SetMagneticBoundary B1 succeeded");
    CheckTrue(ext.SetMagneticBoundary(3, gdims, goff, gs, ge, g_ref.GetMagneticFieldHost(1),
                                      Bfield2) != FAIL,
              "Host SetMagneticBoundary B2 succeeded");
    CheckTrue(ext.SetMagneticBoundary(3, gdims, goff, gs, ge, g_ref.GetMagneticFieldHost(2),
                                      Bfield3) != FAIL,
              "Host SetMagneticBoundary B3 succeeded");

    if (enzo::target::gpu_active()) {
      g_dev.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
      g_dev.MarkHostDirty(enzo::target::FieldGroupIndex::kMhdCt);
      g_dev.RequireOnDevice(enzo::target::kBaryons | enzo::target::kMhdCt,
                            enzo::target::AccessMode::kReadWrite);
    }
    CheckTrue(g_dev.SetExternalBoundaryValues(&ext) != FAIL,
              "SetExternalBoundaryValues(non-periodic MHD-CT) succeeded");
    if (enzo::target::gpu_active()) {
      CheckTrue(g_dev.IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kMhdCt),
                "Non-periodic SetExternalBoundaryValues kept kMhdCt GPU-resident");
    }
    g_dev.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    double max_bc_diff = 0.0;
    for (int f = 0; f < 3; ++f) {
      const Real *br = g_ref.GetMagneticFieldHost(f);
      const Real *bd = g_dev.GetMagneticFieldHost(f);
      const int msz = g_ref.GetMagneticSize(f);
      for (int i = 0; i < msz; ++i) {
        max_bc_diff = std::max(max_bc_diff, std::fabs(static_cast<double>(br[i] - bd[i])));
      }
    }
    CheckTrue(
        max_bc_diff == 0.0,
        "Non-periodic MHD-CT SetExternalBoundaryValues matches SetMagneticBoundary bit-exact");
  }

#ifdef TRANSFER
  // Part C: PhotonTime parameter round-trip & RestartPhotons with SavedPhotonTime > RestartTime.
  {
    const int saved_rt = RadiativeTransfer;
    const FLOAT saved_pt = PhotonTime;
    const Real saved_dtp = dtPhoton;
    const int saved_adapt = RadiativeTransferAdaptiveTimestep;
    const int saved_coupled = RadiativeTransferCoupledRateSolver;
    const int saved_ot = RadiativeTransferOpticallyThinH2;
    RadiationSourceEntry *saved_src = GlobalRadiationSources;

    const int saved_ckpt_rt = CheckpointRestart;
    CheckpointRestart = TRUE;
    RadiativeTransfer = TRUE;
    RadiativeTransferAdaptiveTimestep = TRUE;
    RadiativeTransferCoupledRateSolver = FALSE;
    RadiativeTransferOpticallyThinH2 = FALSE;
    RadiativeTransferPropagationSpeedFraction = Real(1.0);
    PhotonTime = FLOAT(1.23456789);
    dtPhoton = Real(1.0e-3);

    char param_path[256];
    std::snprintf(param_path, sizeof(param_path), "/tmp/enzo_test_photontime_%d.param",
                  static_cast<int>(MyProcessorNumber));
    FILE *pf = std::fopen(param_path, "w");
    CheckTrue(pf != nullptr, "PhotonTime param fopen(w) succeeded");
    CheckTrue(WriteParameterFile(pf, meta) != FAIL, "WriteParameterFile(PhotonTime) succeeded");
    std::fclose(pf);

    PhotonTime = FLOAT(0.0);
    Real init_dt = Real(0.0);
    TopGridData meta_r;
    SetDefaultGlobalValues(meta_r);
    pf = std::fopen(param_path, "r");
    CheckTrue(pf != nullptr, "PhotonTime param fopen(r) succeeded");
    CheckTrue(ReadParameterFile(pf, meta_r, &init_dt) != FAIL,
              "ReadParameterFile(PhotonTime) succeeded");
    std::rewind(pf);
    CheckTrue(RadiativeTransferReadParameters(pf) != FAIL,
              "RadiativeTransferReadParameters(PhotonTime) succeeded");
    std::fclose(pf);
    std::remove(param_path);
    CheckTrue(std::fabs(static_cast<double>(PhotonTime - FLOAT(1.23456789))) < 1.0e-7,
              "PhotonTime preserved across WriteParameterFile/ReadParameterFile");
    CheckpointRestart = saved_ckpt_rt;

    // Verify RestartPhotons preserves/advances PhotonTime when SavedPhotonTime > RestartTime
    // (even when SavedPhotonTime - LightCrossingTime > RestartTime).
    RadiativeTransfer = TRUE;
    RadiativeTransferPropagationSpeedFraction = Real(1.0);
    ComovingCoordinates = FALSE;
    const Real saved_du = GlobalDensityUnits;
    const Real saved_lu = GlobalLengthUnits;
    const Real saved_tu = GlobalTimeUnits;
    const double saved_mu = GlobalMassUnits;
    GlobalDensityUnits = Real(1.0);
    GlobalLengthUnits = Real(1.0);
    GlobalTimeUnits = Real(1.0);
    GlobalMassUnits = FLOAT_UNDEFINED;
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    CheckTrue(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(1.0)) != FAIL,
              "GetUnits succeeded for RestartPhotons test");
    const Real lct = VU / (enzo::phys::clight * RadiativeTransferPropagationSpeedFraction);
    const int act[3] = {8, 8, 8};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid grt;
    build_ct_grid(grt, 3, act, le, re, 0, 0, true);
    grt.SetTime(FLOAT(1.0));
    grt.SetTimeStep(Real(1.0e-2));
    HierarchyEntry he{};
    he.GridData = &grt;
    LevelHierarchyEntry l0{};
    l0.GridData = &grt;
    l0.GridHierarchyEntry = &he;
    l0.NextGridThisLevel = NULL;
    LevelHierarchyEntry *la[MAX_DEPTH_OF_HIERARCHY] = {};
    la[0] = &l0;

    if (GlobalRadiationSources != NULL) {
      delete GlobalRadiationSources;
    }
    GlobalRadiationSources = new RadiationSourceEntry;
    GlobalRadiationSources->NextSource = NULL;
    const FLOAT saved_ahead = FLOAT(1.0) + FLOAT(2.5) * static_cast<FLOAT>(lct);
    PhotonTime = saved_ahead;
    dtPhoton = Real(1.0e-3);
    CheckTrue(RestartPhotons(&meta, la, 0) != FAIL,
              "RestartPhotons(SavedPhotonTime > RestartTime) succeeded");
    CheckTrue(PhotonTime >= saved_ahead,
              "RestartPhotons did not shift PhotonTime backward below SavedPhotonTime");

    GlobalDensityUnits = saved_du;
    GlobalLengthUnits = saved_lu;
    GlobalTimeUnits = saved_tu;
    GlobalMassUnits = saved_mu;
    delete GlobalRadiationSources;
    GlobalRadiationSources = saved_src;
    RadiativeTransfer = saved_rt;
    PhotonTime = saved_pt;
    dtPhoton = saved_dtp;
    RadiativeTransferAdaptiveTimestep = saved_adapt;
    RadiativeTransferCoupledRateSolver = saved_coupled;
    RadiativeTransferOpticallyThinH2 = saved_ot;
  }
#endif
}

void TestSSPRK54SubsteppedLLFFallbackMhdCt() {
  if (MyProcessorNumber == 0) {
    std::printf("  [TEST] 3D SSP-RK(5,4) substepped (2/4/8x) LLF fallback on MHD-CT...\n");
  }
  TopGridData meta;
  SetDefaultGlobalValues(meta);
  HydroMethod = MHD_Li;
  MHD_CT_Method = CT_UCT_HLLD;
  TimeStepping = 4;
  ReconstructionMethod = PLM;
  RiemannSolver = HLLD;
  DualEnergyFormalism = FALSE;
  MultiSpecies = 0;
  NSpecies = 0;
  NColor = 0;
  NumberOfGhostZones = 3;
  Gamma = Real(5.0 / 3.0);
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }

  // Construct a 3D MHD-CT grid with a strong 3D diverging outflow at cell center so a single
  // c2 = 1.0 unsplit LLF step (3 * CFL_1D ~ 1.5 > 1.0) drains density below SmallRho, forcing
  // recovery through the 2/4/8x conservative substepped LLF ladder while preserving div(B) = 0.
  const int act[3] = {8, 8, 8};
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  build_ct_grid(g, 3, act, le, re, 0, 0, true);
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  const int s0 = g.GetGridStartIndex(0);
  const int s1 = g.GetGridStartIndex(1);
  const int s2 = g.GetGridStartIndex(2);
  const Real dx = Real(1.0) / Real(act[0]);
  const Real b0 = Real(0.2);

  for (int f = 0; f < 3; ++f) {
    Real *bf = g.GetMagneticFieldHost(f);
    const int msz = g.GetMagneticSize(f);
    std::fill_n(bf, msz, (f == 0) ? b0 : Real(0.0));
  }
  const int ic = s0 + act[0] / 2;
  const int jc = s1 + act[1] / 2;
  const int kc = s2 + act[2] / 2;
  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const int idx = (k * d1 + j) * d0 + i;
        const Real rho = Real(1.0);
        const Real vx = (i < ic) ? Real(-25.0) : ((i > ic) ? Real(25.0) : Real(0.0));
        const Real vy = (j < jc) ? Real(-25.0) : ((j > jc) ? Real(25.0) : Real(0.0));
        const Real vz = (k < kc) ? Real(-25.0) : ((k > kc) ? Real(25.0) : Real(0.0));
        const Real p = Real(1.0e-5);
        const Real ke = Real(0.5) * (vx * vx + vy * vy + vz * vz);
        const Real me = Real(0.5) * b0 * b0 / rho;
        g.AccessBaryonField(0)[idx] = rho;
        g.AccessBaryonField(1)[idx] = p / ((Gamma - Real(1.0)) * rho) + ke + me;
        g.AccessBaryonField(2)[idx] = vx;
        g.AccessBaryonField(3)[idx] = vy;
        g.AccessBaryonField(4)[idx] = vz;
      }
    }
  }
  g.CenterMagneticField();
  g.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
  g.MarkHostDirty(enzo::target::FieldGroupIndex::kMhdCt);
  g.CopyBaryonFieldToOldBaryonField();

  // Pick dt such that 1D CFL_1D ~ 1.5 => 3 * CFL_1D ~ 4.5: both nominal stage 4 (c2 = 0.226)
  // and single-step 3D unsplit LLF (c2 = 1.0) drain the center cell negative, forcing recovery
  // through the 8x conservative substepped LLF ladder on MHD-CT.
  const Real dt_stiff = Real(1.5) * dx / Real(25.5);
  g.SetTimeStep(dt_stiff);

  grid *gptr[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sflux[1] = {nullptr};
  // First confirm single-step LLF (fb_substeps=1 via kRevertAndRetry on is_mhd_ct) fails positivity
  // while leaving OldBaryonField/OldMagneticField intact at t^n.
  CheckTrue(grid::SolveRK2_Batch(gptr, 1, /*stage=*/4, /*level=*/0, nsub, sflux,
                                 static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr,
                                 static_cast<int>(enzo::rk::RkFallbackMode::kRevertAndRetry),
                                 nullptr, 1, 0) == FAIL,
            "3D SSP-RK(5,4) single-step LLF fails positivity at 3*CFL_1D ~ 4.5");
  // Restore BaryonField/MagneticField cleanly to pristine t^n (undoing partial writes from the
  // failed single-step LLF probe), then poison the current center-cell density so nominal stage=4
  // deterministically trips positivity and triggers kInternal -> revert to t^n -> 1-step LLF fail
  // -> 2/4/8x substepped LLF recovery.
  g.RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kMhdCt |
                      enzo::target::kOldMhdCt,
                  enzo::target::AccessMode::kReadWrite);
  const int ncells = d0 * d1 * d2;
  for (int nf = 0; nf < g.ReturnNumberOfBaryonFields(); ++nf) {
    std::copy_n(g.AccessOldBaryonField(nf), ncells, g.AccessBaryonField(nf));
  }
  for (int f = 0; f < 3; ++f) {
    std::copy_n(g.GetOldMagneticFieldHost(f), g.GetMagneticSize(f), g.GetMagneticFieldHost(f));
  }
  g.AccessBaryonField(0)[(kc * d1 + jc) * d0 + ic] = Real(-100.0);
  g.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
  g.MarkHostDirty(enzo::target::FieldGroupIndex::kMhdCt);
  CheckTrue(grid::SolveRK2_Batch(gptr, 1, /*stage=*/4, /*level=*/0, nsub, sflux) != FAIL,
            "3D SSP-RK(5,4) MHD-CT recovered via substepped zero-order LLF fallback");

  g.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                  enzo::target::AccessMode::kReadOnly);
  Real min_rho = Real(1.0e30);
  for (int k = s2; k <= g.GetGridEndIndex(2); ++k) {
    for (int j = s1; j <= g.GetGridEndIndex(1); ++j) {
      for (int i = s0; i <= g.GetGridEndIndex(0); ++i) {
        const int idx = (k * d1 + j) * d0 + i;
        const Real rho = g.AccessBaryonField(0)[idx];
        CheckTrue(std::isfinite(static_cast<double>(rho)) && rho > Real(0.0),
                  "3D SSP-RK(5,4) substepped MHD-CT density positive and finite");
        if (rho < min_rho) {
          min_rho = rho;
        }
      }
    }
  }
  const double divb_max = compute_max_divb(g);
  CheckTrue(divb_max <= kDivBTol,
            "3D SSP-RK(5,4) substepped MHD-CT preserves |div(B)| <= kDivBTol");

  // Verify telescoping curl identity: B_new == B_old - curl(ElectricField) on active faces.
  const Real inv_dx = Real(1.0) / dx;
  double max_curl_err = 0.0;
  for (int dimX = 0; dimX < 3; ++dimX) {
    const int dimY = (dimX + 1) % 3;
    const int dimZ = (dimX + 2) % 3;
    const Real *bn = g.GetMagneticFieldHost(dimX);
    const Real *bo = g.GetOldMagneticFieldHost(dimX);
    const Real *ez = g.GetElectricFieldHost(dimZ);
    const Real *ey = g.GetElectricFieldHost(dimY);
    const int md0 = g.GetMagneticDim(dimX, 0);
    const int md1 = g.GetMagneticDim(dimX, 1);
    const int ez0 = g.GetElectricDim(dimZ, 0);
    const int ez1 = g.GetElectricDim(dimZ, 1);
    const int ey0 = g.GetElectricDim(dimY, 0);
    const int ey1 = g.GetElectricDim(dimY, 1);
    const int db_y = (dimY == 0) ? 1 : ((dimY == 1) ? ez0 : ez0 * ez1);
    const int db_z = (dimZ == 0) ? 1 : ((dimZ == 1) ? ey0 : ey0 * ey1);
    for (int k = s2; k <= g.GetGridEndIndex(2) + ((dimX == 2) ? 1 : 0); ++k) {
      for (int j = s1; j <= g.GetGridEndIndex(1) + ((dimX == 1) ? 1 : 0); ++j) {
        for (int i = s0; i <= g.GetGridEndIndex(0) + ((dimX == 0) ? 1 : 0); ++i) {
          const int bidx = i + md0 * (j + md1 * k);
          const int e1 = i + ez0 * (j + ez1 * k);
          const int e3 = i + ey0 * (j + ey1 * k);
          const Real curl = inv_dx * (ez[e1 + db_y] - ez[e1]) - inv_dx * (ey[e3 + db_z] - ey[e3]);
          const Real expected = bo[bidx] - curl;
          max_curl_err =
              std::max(max_curl_err, std::fabs(static_cast<double>(bn[bidx] - expected)));
        }
      }
    }
  }
  CheckTrue(max_curl_err <= kDivBTol,
            "3D SSP-RK(5,4) substepped MHD-CT satisfies B_new == B_old - curl(ElectricField)");
  TimeStepping = 2;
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
#ifdef USE_MPI
  if (enzo::target::gpu_active() && NumberOfProcessors > 1) {
    enzo::mpi::NodeGpuIpcP2P::init_all_channels_collective();
  }
#endif
  if (MyProcessorNumber == 0) {
    std::printf("=== test_rk_uct_mhd (gpu_active=%d, sizeof(Real)=%zu, np=%d) ===\n",
                enzo::target::gpu_active() ? 1 : 0, sizeof(Real), NumberOfProcessors);
  }

  TestHPGhostZoneValidation();
  if (NumberOfProcessors == 1) {
    TestCTHPComponentConsensusAndEnergySync();
    TestMultiLevelRebuildSiblingSeamProlongation();
    TestCT4QuadraticAnd3DLongitudinalAccuracy();
    TestAlfvenConvergenceAndDivB();
    TestFieldLoopUniformAndComoving();
    TestOrszagTangAndBlastWithFOFCAndHP();
    TestFOFCActiveConservationAndPoisonedHalos();
    TestComputeTimeStepThreeWayParity();
    TestSSPRK3Stage1FallbackComovingParity();
    TestWave3HighOrderParamsAndGravityOnCT();
    TestPlanarBrioWuExactness();
    TestMhdCtCheckpointRestartAndExtMagBC();
    TestSSPRK54SubsteppedLLFFallbackMhdCt();
  }
  TestBatchCopyAndMPISeam();
  TestCTSiblingSynchronizedFallbackAndMerge();
  TestCTHPLazyRestartConsensus();
#ifdef USE_MPI
  TestCTUCTHLLDAMRParentSiblingPerimeterDivB();
#endif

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
