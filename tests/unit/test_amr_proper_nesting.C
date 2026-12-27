/***********************************************************************
/
/  UNIT & MPI INTEGRATION TEST SUITE: AMR PROPER NESTING & HALOS
/
/  PURPOSE:
/    Validates:
/      1. p-order-coupled EffectiveProperNestingMargin() and staircase
/         EffectiveFlaggingBufferZones(level) formulas.
/      2. ValidateNestedCosmologyProperNesting() for 2-grid, 3-grid
/         (under-padded fail with two-option guidance vs lower p-order /
/         re-padded pass), multi-tile parent seams, DM-only, and static
/         refinement regions.
/      3. Multi-level RebuildHierarchy proper nesting and cross-sibling
/         flagging buffer dilation across split root-grid/MPI seams,
/         periodic wrap, and reflecting physical domain boundaries.
/      4. Non-convex L-shaped sibling notch clipping via
/         ClipSubgridBoxesAgainstForbiddenRegions().
/      5. 3-level subcycled AMR evolution (CorrectParentBoundaryFlux = FALSE)
/         verifying machine-precision mass/energy conservation and
/         post-UpdateFromFinerGrids sibling ghost-zone synchronization.
/      6. CPU vs. GPU (FindSubgridsLevelDevice) exact subgrid-box parity
/         when compiled with ENZO_OMP_OFFLOAD.
/
************************************************************************/

#include <unistd.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <tuple>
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
#include "mpi/EnzoMpiExchange.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "HPRefinementParameters.h"
#include "ProperNesting.h"
#include "particles/RankParticleStore.h"

#ifdef TRANSFER
class ImplicitProblemABC;
#endif

int SetDefaultGlobalValues(TopGridData &MetaData);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int EvolveLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                Real dtLevelAbove, ExternalBoundary *Exterior
#ifdef TRANSFER
                ,
                ImplicitProblemABC *ImplicitSolver
#endif
                ,
                FLOAT dt0, SiblingGridList *SiblingGridListStorage[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[],
                          int level, TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

void my_exit(int status) {
  std::exit(status);
}

#define REQUIRE(cond)                                                                              \
  do {                                                                                             \
    if (!(cond)) {                                                                                 \
      std::fprintf(stderr, "[rank %d] FAILED at %s:%d: %s\n", static_cast<int>(MyProcessorNumber), \
                   __FILE__, __LINE__, #cond);                                                     \
      std::abort();                                                                                \
    }                                                                                              \
  } while (0)

namespace {

int g_rank = 0;
int g_size = 1;

void ResetTestGlobals(TopGridData &md, int n0, int n1, int n2, boundary_type bc) {
  MyProcessorNumber = g_rank;
  NumberOfProcessors = g_size;
  REQUIRE(SetDefaultGlobalValues(md) == SUCCESS);

  md.TopGridRank = 3;
  md.TopGridDims[0] = n0;
  md.TopGridDims[1] = n1;
  md.TopGridDims[2] = n2;
  md.GravityBoundary = TopGridPeriodic;
  md.StaticHierarchy = FALSE;
  md.CycleNumber = 0;
  md.Time = FLOAT(0.0);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    md.LeftFaceBoundaryCondition[d] = bc;
    md.RightFaceBoundaryCondition[d] = bc;
    RefineRegionLeftEdge[d] = FLOAT(0.0);
    RefineRegionRightEdge[d] = FLOAT(1.0);
  }
  SyncDomainBoundaryConditions(md.LeftFaceBoundaryCondition, md.RightFaceBoundaryCondition);

  HydroMethod = PPM_DirectEuler;
  ReconstructionMethod = PPM;
  InterpolationMethod = SecondOrderA;
  enzo::hp::SetDefaultHPParams(HPParams);
  NumberOfGhostZones = 3;
  NumberOfBufferZones = 1;
  ProperNestingBufferZones = -1;
  CorrectParentBoundaryFlux = FALSE;
  RefineBy = 2;
  MaximumRefinementLevel = 3;
  DualEnergyFormalism = FALSE;
  SelfGravity = FALSE;
  RadiativeCooling = FALSE;
  MultiSpecies = 0;
  ComovingCoordinates = FALSE;
  SubgridSizeAutoAdjust = FALSE;
  MinimumSubgridEdge = 4;
  MaximumSubgridSize = 32768;
  MinimumEfficiency = Real(0.2);
  CriticalGridRatio = Real(3.0);
  FluxCorrection = TRUE;
  ConservativeInterpolation = TRUE;
  Gamma = Real(5.0 / 3.0);
  MaxVelocityIndex = 3;
  EOSType = 0;
  Mu = Real(0.6);
  Theta_Limiter = Real(1.5);
  DensityFloor = Real(1.0e-20);
  TemperatureFloor = Real(1.0e-10);
  md.PPMFlatteningParameter = 0;
  md.PPMDiffusionParameter = 0;
  md.PPMSteepeningParameter = 0;
  md.CourantSafetyNumber = Real(0.4);
  for (int i = 0; i < MAX_STATIC_REGIONS; ++i) {
    StaticRefineRegionLevel[i] = INT_UNDEFINED;
  }
  for (int i = 0; i < MAX_FLAGGING_METHODS; ++i) {
    CellFlaggingMethod[i] = INT_UNDEFINED;
  }
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
#ifdef USE_MPI
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  enzo::mpi::ExchangeContext::global().reset_receives();
#endif
}

// Captures stderr output while running fn and asserts EnzoFatalException is thrown.
template <typename Fn>
std::string ExpectFatalWithMessage(Fn &&fn) {
  std::fflush(stderr);
  const int saved_fd = dup(fileno(stderr));
  REQUIRE(saved_fd >= 0);
  FILE *cap = std::tmpfile();
  REQUIRE(cap != nullptr);
  REQUIRE(dup2(fileno(cap), fileno(stderr)) >= 0);

  bool threw = false;
  try {
    fn();
  } catch (const EnzoFatalException &) {
    threw = true;
  }

  std::fflush(stderr);
  REQUIRE(dup2(saved_fd, fileno(stderr)) >= 0);
  close(saved_fd);

  std::rewind(cap);
  std::string out;
  char buf[512];
  while (std::fgets(buf, sizeof(buf), cap) != nullptr) {
    out += buf;
  }
  std::fclose(cap);
  REQUIRE(threw);
  return out;
}

void FreeHierarchyLevels(LevelHierarchyEntry *LevelArray[], int max_lvl) {
  for (int lv = 0; lv <= max_lvl; ++lv) {
    LevelHierarchyEntry *cur = LevelArray[lv];
    while (cur != nullptr) {
      LevelHierarchyEntry *nxt = cur->NextGridThisLevel;
      delete cur->GridData;
      delete cur->GridHierarchyEntry;
      delete cur;
      cur = nxt;
    }
    LevelArray[lv] = nullptr;
  }
}

inline Real *FieldPtr(grid *g, int f) noexcept {
  return g->GetBaryonSlabHost() +
         static_cast<std::size_t>(f) * static_cast<std::size_t>(g->GetBaryonFieldStride());
}

void InitUniformHydroGrid(grid *g, int owner, int nx, int ny, int nz, const FLOAT le[3],
                          const FLOAT re[3], Real rho_val, Real p_val, Real vx_val = Real(0.0),
                          Real vy_val = Real(0.0), Real vz_val = Real(0.0)) {
  const int ng = NumberOfGhostZones;
  int dims[3] = {nx + 2 * ng, ny + 2 * ng, nz + 2 * ng};
  g->SetProcessorNumber(owner);
  g->PrepareGrid(3, dims, const_cast<FLOAT *>(le), const_cast<FLOAT *>(re), 0);
  g->SetTime(FLOAT(0.0));
  g->SetHydroParameters(Real(0.4), 0, 0, 0);
  g->SetGravityParameters(TopGridPeriodic);
  g->SetTimeStep(Real(0.005));

  const int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  g->SetFieldTypes(5, ftypes);
  if (owner == MyProcessorNumber) {
    g->AllocateGrids();
    const int ntot = dims[0] * dims[1] * dims[2];
    const Real ke = Real(0.5) * (vx_val * vx_val + vy_val * vy_val + vz_val * vz_val);
    const Real te_val = p_val / ((Gamma - Real(1.0)) * rho_val) + ke;
    Real *f0 = FieldPtr(g, 0);
    Real *f1 = FieldPtr(g, 1);
    Real *f2 = FieldPtr(g, 2);
    Real *f3 = FieldPtr(g, 3);
    Real *f4 = FieldPtr(g, 4);
    for (int i = 0; i < ntot; ++i) {
      f0[i] = rho_val;
      f1[i] = te_val;
      f2[i] = vx_val;
      f3[i] = vy_val;
      f4[i] = vz_val;
    }
  }
}

void AddGaussianPeak(grid *g, const FLOAT center[3], Real sigma, Real amp_rho, Real p_bg,
                     Real vx = Real(0.0)) {
  if (g->ReturnProcessorNumber() != MyProcessorNumber) {
    return;
  }
  const int gd0 = g->GetGridDimension(0);
  const int gd1 = g->GetGridDimension(1);
  const int gs0 = g->GetGridStartIndex(0);
  const int ge0 = g->GetGridEndIndex(0);
  const int gs1 = g->GetGridStartIndex(1);
  const int ge1 = g->GetGridEndIndex(1);
  const int gs2 = g->GetGridStartIndex(2);
  const int ge2 = g->GetGridEndIndex(2);
  Real *rho = FieldPtr(g, 0);
  Real *te = FieldPtr(g, 1);
  const Real inv_2s2 = Real(0.5) / (sigma * sigma);
  for (int k = gs2; k <= ge2; ++k) {
    const Real dz = static_cast<Real>(g->GetCellLeftEdge(2, k) +
                                      FLOAT(0.5) * g->GetCellWidth(2, k) - center[2]);
    for (int j = gs1; j <= ge1; ++j) {
      const Real dy = static_cast<Real>(g->GetCellLeftEdge(1, j) +
                                        FLOAT(0.5) * g->GetCellWidth(1, j) - center[1]);
      for (int i = gs0; i <= ge0; ++i) {
        const Real dx = static_cast<Real>(g->GetCellLeftEdge(0, i) +
                                          FLOAT(0.5) * g->GetCellWidth(0, i) - center[0]);
        const int idx = (k * gd1 + j) * gd0 + i;
        const Real r2 = dx * dx + dy * dy + dz * dz;
        const Real rv = Real(1.0) + amp_rho * std::exp(-r2 * inv_2s2);
        rho[idx] = rv;
        te[idx] = p_bg / ((Gamma - Real(1.0)) * rv) + Real(0.5) * vx * vx;
      }
    }
  }
}

void BuildSplitRootHierarchy(TopGridData &md, LevelHierarchyEntry *LevelArray[], int n0, int n1,
                             int n2, int nsplit_x, boundary_type bc, const FLOAT peak[3],
                             Real sigma, Real amp_rho, Real vx = Real(0.0)) {
  ResetTestGlobals(md, n0, n1, n2, bc);
  for (int lv = 0; lv < MAX_DEPTH_OF_HIERARCHY; ++lv) {
    LevelArray[lv] = nullptr;
  }
  REQUIRE(n0 % nsplit_x == 0);
  const int tile_nx = n0 / nsplit_x;
  HierarchyEntry *prev = nullptr;
  HierarchyEntry *head = nullptr;
  for (int t = 0; t < nsplit_x; ++t) {
    auto *he = new HierarchyEntry;
    he->ParentGrid = nullptr;
    he->NextGridNextLevel = nullptr;
    he->NextGridThisLevel = nullptr;
    he->GridData = new grid();
    const FLOAT le[3] = {static_cast<FLOAT>(t) / static_cast<FLOAT>(nsplit_x), FLOAT(0.0),
                         FLOAT(0.0)};
    const FLOAT re[3] = {static_cast<FLOAT>(t + 1) / static_cast<FLOAT>(nsplit_x), FLOAT(1.0),
                         FLOAT(1.0)};
    const int owner = t % NumberOfProcessors;
    InitUniformHydroGrid(he->GridData, owner, tile_nx, n1, n2, le, re, Real(1.0), Real(1.0), vx);
    AddGaussianPeak(he->GridData, peak, sigma, amp_rho, Real(1.0), vx);
    if (prev == nullptr) {
      head = he;
    } else {
      prev->NextGridThisLevel = he;
    }
    prev = he;
  }
  AddLevel(LevelArray, head, 0);
}

// Projects a physical coordinate along axis d onto an integer lattice of dom_d cells
// spanning [DomainLeftEdge[d], DomainRightEdge[d]].
inline std::int64_t EdgeToLatticeIndex(FLOAT edge, int d, std::int64_t dom_d) noexcept {
  const FLOAT span = DomainRightEdge[d] - DomainLeftEdge[d];
  const FLOAT frac = (span > FLOAT(0)) ? ((edge - DomainLeftEdge[d]) / span) : FLOAT(0);
  return enzo::nint<std::int64_t>(frac * static_cast<FLOAT>(dom_d));
}

// Verifies that every active cell on level L >= 2 has its full N_nest neighborhood
// on level (L-1) covered by active cells of LevelArray[L-1] (wrapping periodic axes,
// clamping non-periodic physical boundaries).
void AssertHierarchyProperlyNested(const TopGridData &md, LevelHierarchyEntry *LevelArray[],
                                   int n_nest) {
  for (int lv = 2; lv <= MaximumRefinementLevel; ++lv) {
    if (LevelArray[lv] == nullptr) {
      continue;
    }
    REQUIRE(LevelArray[lv - 1] != nullptr);
    const std::int64_t scale_p = std::int64_t(1) << (lv - 1);
    const std::int64_t dom[3] = {static_cast<std::int64_t>(md.TopGridDims[0]) * scale_p,
                                 static_cast<std::int64_t>(md.TopGridDims[1]) * scale_p,
                                 static_cast<std::int64_t>(md.TopGridDims[2]) * scale_p};
    bool per[3] = {md.LeftFaceBoundaryCondition[0] == periodic,
                   md.LeftFaceBoundaryCondition[1] == periodic,
                   md.LeftFaceBoundaryCondition[2] == periodic};

    std::vector<enzo::amr::IntBox3D> parent_boxes;
    for (LevelHierarchyEntry *pt = LevelArray[lv - 1]; pt != nullptr; pt = pt->NextGridThisLevel) {
      grid *pg = pt->GridData;
      enzo::amr::IntBox3D bx;
      for (int d = 0; d < 3; ++d) {
        const int nx = pg->GetGridEndIndex(d) - pg->GetGridStartIndex(d) + 1;
        bx.lo[d] = EdgeToLatticeIndex(pg->GetGridLeftEdge(d), d, dom[d]);
        bx.hi[d] = bx.lo[d] + nx - 1;
      }
      parent_boxes.push_back(bx);
    }

    for (LevelHierarchyEntry *ct = LevelArray[lv]; ct != nullptr; ct = ct->NextGridThisLevel) {
      grid *cg = ct->GridData;
      enzo::amr::IntBox3D cproj;
      for (int d = 0; d < 3; ++d) {
        cproj.lo[d] = EdgeToLatticeIndex(cg->GetGridLeftEdge(d), d, dom[d]);
        cproj.hi[d] = EdgeToLatticeIndex(cg->GetGridRightEdge(d), d, dom[d]) - 1;
      }
      enzo::amr::IntBox3D exp_box = cproj;
      for (int d = 0; d < 3; ++d) {
        exp_box.lo[d] -= n_nest;
        exp_box.hi[d] += n_nest;
      }
      std::vector<enzo::amr::IntBox3D> uncov;
      uncov.push_back(exp_box);
      for (int d = 0; d < 3; ++d) {
        if (!per[d]) {
          std::vector<enzo::amr::IntBox3D> cl;
          for (auto u : uncov) {
            u.lo[d] = std::max<std::int64_t>(u.lo[d], 0);
            u.hi[d] = std::min<std::int64_t>(u.hi[d], dom[d] - 1);
            if (u.lo[d] <= u.hi[d]) {
              cl.push_back(u);
            }
          }
          uncov.swap(cl);
        }
      }
      for (const auto &pb : parent_boxes) {
        if (uncov.empty()) {
          break;
        }
        const int sz_lim = per[2] ? 1 : 0;
        const int sy_lim = per[1] ? 1 : 0;
        const int sx_lim = per[0] ? 1 : 0;
        for (int sz = -sz_lim; sz <= sz_lim; ++sz) {
          for (int sy = -sy_lim; sy <= sy_lim; ++sy) {
            for (int sx = -sx_lim; sx <= sx_lim; ++sx) {
              enzo::amr::IntBox3D sh;
              sh.lo[0] = pb.lo[0] + sx * dom[0];
              sh.hi[0] = pb.hi[0] + sx * dom[0];
              sh.lo[1] = pb.lo[1] + sy * dom[1];
              sh.hi[1] = pb.hi[1] + sy * dom[1];
              sh.lo[2] = pb.lo[2] + sz * dom[2];
              sh.hi[2] = pb.hi[2] + sz * dom[2];
              enzo::amr::SubtractBoxesFromList(uncov, sh);
            }
          }
        }
      }
      REQUIRE(uncov.empty());
    }
  }
}

// Collects global sorted active-cell coverage boxes for each level (for 1 vs 2 rank parity).
std::vector<std::tuple<int, std::int64_t, std::int64_t, std::int64_t, std::int64_t, std::int64_t,
                       std::int64_t>>
SnapshotCoverageSignature(const TopGridData &md, LevelHierarchyEntry *LevelArray[]) {
  std::vector<std::tuple<int, std::int64_t, std::int64_t, std::int64_t, std::int64_t, std::int64_t,
                         std::int64_t>>
      out;
  for (int lv = 1; lv <= MaximumRefinementLevel; ++lv) {
    const std::int64_t dom[3] = {static_cast<std::int64_t>(md.TopGridDims[0]) << lv,
                                 static_cast<std::int64_t>(md.TopGridDims[1]) << lv,
                                 static_cast<std::int64_t>(md.TopGridDims[2]) << lv};
    for (LevelHierarchyEntry *t = LevelArray[lv]; t != nullptr; t = t->NextGridThisLevel) {
      grid *g = t->GridData;
      const std::int64_t l0 = EdgeToLatticeIndex(g->GetGridLeftEdge(0), 0, dom[0]);
      const std::int64_t r0 = EdgeToLatticeIndex(g->GetGridRightEdge(0), 0, dom[0]) - 1;
      const std::int64_t l1 = EdgeToLatticeIndex(g->GetGridLeftEdge(1), 1, dom[1]);
      const std::int64_t r1 = EdgeToLatticeIndex(g->GetGridRightEdge(1), 1, dom[1]) - 1;
      const std::int64_t l2 = EdgeToLatticeIndex(g->GetGridLeftEdge(2), 2, dom[2]);
      const std::int64_t r2 = EdgeToLatticeIndex(g->GetGridRightEdge(2), 2, dom[2]) - 1;
      out.emplace_back(lv, l0, r0, l1, r1, l2, r2);
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

// Group 1: p-order-coupled margin & staircase buffer formulas.
void TestMarginsAndStaircase() {
  TopGridData md{};
  ResetTestGlobals(md, 32, 32, 32, periodic);

  // Confirm CorrectParentBoundaryFlux remains FALSE by default.
  REQUIRE(CorrectParentBoundaryFlux == FALSE);
  REQUIRE(ProperNestingBufferZones == -1);

  // p=2 (PPM_DirectEuler, ng=3, SecondOrderA) -> 3
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 3);

  // p=4 (FourthOrderPPM5 / FifthOrderWENOZ, ng=4) -> 4
  NumberOfGhostZones = 4;
  InterpolationMethod = FifthOrderWENOZ;
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 4);

  // p=1 (HD_RK, PLM, SecondOrderA) -> 2
  NumberOfGhostZones = 3;
  HydroMethod = HD_RK;
  ReconstructionMethod = PLM;
  InterpolationMethod = SecondOrderA;
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 2);

  // p=0 (HD_RK, ZERO, FirstOrderA) -> 1
  ReconstructionMethod = ZERO;
  InterpolationMethod = FirstOrderA;
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 1);

  // NoHydro -> 1
  HydroMethod = NoHydro;
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 1);

  // Disabled / explicit overrides
  ProperNestingBufferZones = 0;
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 0);
  ProperNestingBufferZones = 5;
  REQUIRE(enzo::amr::EffectiveProperNestingMargin() == 5);
  REQUIRE(enzo::amr::EffectiveProperNestingMarginForBaryonPresence(false) == 5);

  // DM-only auto margin
  ProperNestingBufferZones = -1;
  HydroMethod = PPM_DirectEuler;
  REQUIRE(enzo::amr::EffectiveProperNestingMarginForBaryonPresence(false) == 1);

  // Staircase buffer floor for N_nest = 3, r = 2, L_max = 4
  InterpolationMethod = SecondOrderA;
  NumberOfBufferZones = 1;
  MaximumRefinementLevel = 4;
  REQUIRE(enzo::amr::EffectiveFlaggingBufferZones(3) == 1);
  REQUIRE(enzo::amr::EffectiveFlaggingBufferZones(2) == 2);
  REQUIRE(enzo::amr::EffectiveFlaggingBufferZones(1) == 3);
  REQUIRE(enzo::amr::EffectiveFlaggingBufferZones(0) == 3);

  if (g_rank == 0) {
    std::fprintf(stdout, "  [PASS] Group 1: p-order margins & staircase buffers\n");
  }
}

// Group 2: Nested cosmology initial-grid & StaticRefineRegion padding validation.
void TestNestedCosmologyValidation() {
  TopGridData md{};
  ResetTestGlobals(md, 64, 64, 64, periodic);

  int levels[4] = {0, 1, 2, 2};
  FLOAT left[4][MAX_DIMENSION] = {};
  FLOAT right[4][MAX_DIMENSION] = {};
  left[0][0] = left[0][1] = left[0][2] = FLOAT(0.0);
  right[0][0] = right[0][1] = right[0][2] = FLOAT(1.0);
  // Level 1 box: [0.25, 0.75]^3 (64 level-1 cells per axis, dx_1 = 1/128)
  left[1][0] = left[1][1] = left[1][2] = FLOAT(0.25);
  right[1][0] = right[1][1] = right[1][2] = FLOAT(0.75);
  // 2-grid setup always passes
  REQUIRE(enzo::amr::ValidateNestedCosmologyProperNesting(2, levels, left, right, md, true) ==
          SUCCESS);

  // Level 2 box inset by only 2 level-1 cells on -x (2/128 = 0.015625)
  left[2][0] = FLOAT(0.25) + FLOAT(2.0 / 128.0);
  left[2][1] = left[2][2] = FLOAT(0.3125);
  right[2][0] = right[2][1] = right[2][2] = FLOAT(0.6875);

  // Under p=2 (needs 3), must fail with (1) and (2) guidance
  const std::string msg_p2 = ExpectFatalWithMessage(
      [&]() { enzo::amr::ValidateNestedCosmologyProperNesting(3, levels, left, right, md, true); });
  REQUIRE(msg_p2.find("(1)") != std::string::npos);
  REQUIRE(msg_p2.find("(2)") != std::string::npos);
  REQUIRE(msg_p2.find("p-order") != std::string::npos);

  // Under p=4 (needs 4), must fail with guidance
  NumberOfGhostZones = 4;
  InterpolationMethod = FifthOrderWENOZ;
  const std::string msg_p4 = ExpectFatalWithMessage(
      [&]() { enzo::amr::ValidateNestedCosmologyProperNesting(3, levels, left, right, md, true); });
  REQUIRE(msg_p4.find("(1)") != std::string::npos);
  REQUIRE(msg_p4.find("(2)") != std::string::npos);

  // Lowering to p=1 (HD_RK, PLM, SecondOrderA -> needs 2) passes cleanly
  NumberOfGhostZones = 3;
  HydroMethod = HD_RK;
  ReconstructionMethod = PLM;
  InterpolationMethod = SecondOrderA;
  REQUIRE(enzo::amr::ValidateNestedCosmologyProperNesting(3, levels, left, right, md, true) ==
          SUCCESS);

  // Re-padding to 3 level-1 cells passes under p=2 (PPM_DirectEuler)
  HydroMethod = PPM_DirectEuler;
  left[2][0] = FLOAT(0.25) + FLOAT(3.0 / 128.0);
  REQUIRE(enzo::amr::ValidateNestedCosmologyProperNesting(3, levels, left, right, md, true) ==
          SUCCESS);

  // Multi-tile partitioned level-1 parent union across seam x = 0.50 passes
  int mt_levels[4] = {0, 1, 1, 2};
  FLOAT mt_left[4][MAX_DIMENSION] = {};
  FLOAT mt_right[4][MAX_DIMENSION] = {};
  mt_left[0][0] = mt_left[0][1] = mt_left[0][2] = FLOAT(0.0);
  mt_right[0][0] = mt_right[0][1] = mt_right[0][2] = FLOAT(1.0);
  mt_left[1][0] = FLOAT(0.25);
  mt_right[1][0] = FLOAT(0.50);
  mt_left[2][0] = FLOAT(0.50);
  mt_right[2][0] = FLOAT(0.75);
  mt_left[1][1] = mt_left[1][2] = mt_left[2][1] = mt_left[2][2] = FLOAT(0.25);
  mt_right[1][1] = mt_right[1][2] = mt_right[2][1] = mt_right[2][2] = FLOAT(0.75);
  mt_left[3][0] = mt_left[3][1] = mt_left[3][2] = FLOAT(0.375);
  mt_right[3][0] = mt_right[3][1] = mt_right[3][2] = FLOAT(0.625);
  REQUIRE(enzo::amr::ValidateNestedCosmologyProperNesting(4, mt_levels, mt_left, mt_right, md,
                                                          true) == SUCCESS);

  // Unnested StaticRefineRegion at level 1 (forcing level 2) fails
  StaticRefineRegionLevel[0] = 0;
  StaticRefineRegionLeftEdge[0][0] = StaticRefineRegionLeftEdge[0][1] =
      StaticRefineRegionLeftEdge[0][2] = FLOAT(0.25);
  StaticRefineRegionRightEdge[0][0] = StaticRefineRegionRightEdge[0][1] =
      StaticRefineRegionRightEdge[0][2] = FLOAT(0.75);
  StaticRefineRegionLevel[1] = 1;
  StaticRefineRegionLeftEdge[1][0] = FLOAT(0.25);
  StaticRefineRegionLeftEdge[1][1] = StaticRefineRegionLeftEdge[1][2] = FLOAT(0.3125);
  StaticRefineRegionRightEdge[1][0] = StaticRefineRegionRightEdge[1][1] =
      StaticRefineRegionRightEdge[1][2] = FLOAT(0.6875);
  const std::string msg_st = ExpectFatalWithMessage(
      [&]() { enzo::amr::ValidateNestedCosmologyProperNesting(1, levels, left, right, md, true); });
  REQUIRE(msg_st.find("StaticRefineRegion") != std::string::npos);

  if (g_rank == 0) {
    std::fprintf(stdout, "  [PASS] Group 2: Nested cosmology & static-region padding checks\n");
  }
}

// Group 3: 4-level RebuildHierarchy proper nesting across split seams, periodic wrap, and walls.
void TestRebuildHierarchyProperNesting() {
  // 3a. Compact peak 1 cell inside split root-tile seam x = 0.50 (periodic)
  {
    TopGridData md{};
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    const FLOAT peak[3] = {FLOAT(0.5 - 0.5 / 32.0), FLOAT(0.5), FLOAT(0.5)};
    BuildSplitRootHierarchy(md, LevelArray, 32, 32, 32, 2, periodic, peak, Real(0.05), Real(20.0));
    CellFlaggingMethod[0] = 2;
    MinimumMassForRefinement[0] = Real(2.0 / (32.0 * 32.0 * 32.0));
    MinimumMassForRefinementLevelExponent[0] = Real(-3.0);
    MaximumRefinementLevel = 3;
    const int n_nest = enzo::amr::EffectiveProperNestingMargin();
    REQUIRE(n_nest == 3);

    REQUIRE(RebuildHierarchy(&md, LevelArray, 0) == SUCCESS);
    REQUIRE(LevelArray[1] != nullptr);
    REQUIRE(LevelArray[2] != nullptr);
    REQUIRE(LevelArray[3] != nullptr);
    AssertHierarchyProperlyNested(md, LevelArray, n_nest);

    // Cross-sibling halo dilation must create level-1 coverage on BOTH sides of x = 0.50.
    bool saw_left = false, saw_right = false;
    for (LevelHierarchyEntry *t = LevelArray[1]; t != nullptr; t = t->NextGridThisLevel) {
      if (t->GridData->GetGridLeftEdge(0) < FLOAT(0.5))
        saw_left = true;
      if (t->GridData->GetGridRightEdge(0) > FLOAT(0.5))
        saw_right = true;
    }
    REQUIRE(saw_left && saw_right);

    const auto sig = SnapshotCoverageSignature(md, LevelArray);
    REQUIRE(!sig.empty());
    FreeHierarchyLevels(LevelArray, MAX_DEPTH_OF_HIERARCHY - 1);
  }

  // 3b. Reflecting external domain wall: peak flush with x = 0 refines all the way to wall.
  {
    TopGridData md{};
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    const FLOAT peak[3] = {FLOAT(0.5 / 32.0), FLOAT(0.5), FLOAT(0.5)};
    BuildSplitRootHierarchy(md, LevelArray, 32, 32, 32, 2, reflecting, peak, Real(0.06),
                            Real(20.0));
    CellFlaggingMethod[0] = 2;
    MinimumMassForRefinement[0] = Real(2.0 / (32.0 * 32.0 * 32.0));
    MinimumMassForRefinementLevelExponent[0] = Real(-3.0);
    MaximumRefinementLevel = 3;
    const int n_nest = enzo::amr::EffectiveProperNestingMargin();

    REQUIRE(RebuildHierarchy(&md, LevelArray, 0) == SUCCESS);
    REQUIRE(LevelArray[3] != nullptr);
    bool touches_wall = false;
    for (LevelHierarchyEntry *t = LevelArray[3]; t != nullptr; t = t->NextGridThisLevel) {
      if (t->GridData->GetGridLeftEdge(0) <= FLOAT(1.0e-8)) {
        touches_wall = true;
      }
    }
    REQUIRE(touches_wall);
    AssertHierarchyProperlyNested(md, LevelArray, n_nest);
    FreeHierarchyLevels(LevelArray, MAX_DEPTH_OF_HIERARCHY - 1);
  }

  // 3c. Periodic wrap across x = 0: peak at x = 0.5/32 wraps flagging buffer to x = 1.0.
  {
    TopGridData md{};
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    const FLOAT peak[3] = {FLOAT(0.5 / 32.0), FLOAT(0.5), FLOAT(0.5)};
    BuildSplitRootHierarchy(md, LevelArray, 32, 32, 32, 2, periodic, peak, Real(0.05), Real(20.0));
    CellFlaggingMethod[0] = 2;
    MinimumMassForRefinement[0] = Real(2.0 / (32.0 * 32.0 * 32.0));
    MinimumMassForRefinementLevelExponent[0] = Real(-3.0);
    MaximumRefinementLevel = 3;
    const int n_nest = enzo::amr::EffectiveProperNestingMargin();

    REQUIRE(RebuildHierarchy(&md, LevelArray, 0) == SUCCESS);
    bool wraps_right = false;
    for (LevelHierarchyEntry *t = LevelArray[1]; t != nullptr; t = t->NextGridThisLevel) {
      if (t->GridData->GetGridRightEdge(0) >= FLOAT(1.0 - 1.0e-8)) {
        wraps_right = true;
      }
    }
    REQUIRE(wraps_right);
    AssertHierarchyProperlyNested(md, LevelArray, n_nest);
    FreeHierarchyLevels(LevelArray, MAX_DEPTH_OF_HIERARCHY - 1);
  }

  if (g_rank == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 3: 4-level RebuildHierarchy proper nesting & sibling halos\n");
  }
}

// Group 4: Non-convex L-shaped sibling notch clipping.
void TestNonConvexNotchClipping() {
  const int adims[3] = {16, 16, 16};
  std::vector<std::uint8_t> flags(16 * 16 * 16, 0);
  // Forbidden notch at low-x, high-y corner: [0..2] x [8..15] x [0..15]
  std::vector<enzo::amr::LocalBox3D> forb = {{{0, 8, 0}, {2, 15, 15}}};

  // Two allowed clusters forming an L-shape whose merged bounding box hits the notch
  auto set_flag = [&](int i, int j, int k) { flags[(k * 16 + j) * 16 + i] = 1; };
  for (int k = 4; k <= 10; ++k) {
    for (int j = 2; j <= 6; ++j) {
      for (int i = 0; i <= 5; ++i)
        set_flag(i, j, k);
    }
    for (int j = 10; j <= 14; ++j) {
      for (int i = 4; i <= 10; ++i)
        set_flag(i, j, k);
    }
  }
  const int total_flags_before = static_cast<int>(std::count(flags.begin(), flags.end(), 1));

  std::vector<enzo::amr::LocalBox3D> boxes = {{{0, 2, 4}, {10, 14, 10}}};
  enzo::amr::ClipSubgridBoxesAgainstForbiddenRegions(forb, flags.data(), adims, 3, boxes);
  REQUIRE(boxes.size() >= 2u);

  // Zero intersection with forbidden notch AND 100% of flagged cells retained.
  for (const auto &b : boxes) {
    const bool hit =
        (b.lo[0] <= forb[0].hi[0] && b.hi[0] >= forb[0].lo[0] && b.lo[1] <= forb[0].hi[1] &&
         b.hi[1] >= forb[0].lo[1] && b.lo[2] <= forb[0].hi[2] && b.hi[2] >= forb[0].lo[2]);
    REQUIRE(!hit);
  }
  int covered = 0;
  for (int k = 0; k < 16; ++k) {
    for (int j = 0; j < 16; ++j) {
      for (int i = 0; i < 16; ++i) {
        if (flags[(k * 16 + j) * 16 + i] == 0)
          continue;
        bool in_any = false;
        for (const auto &b : boxes) {
          if (i >= b.lo[0] && i <= b.hi[0] && j >= b.lo[1] && j <= b.hi[1] && k >= b.lo[2] &&
              k <= b.hi[2]) {
            in_any = true;
            break;
          }
        }
        REQUIRE(in_any);
        ++covered;
      }
    }
  }
  REQUIRE(covered == total_flags_before);

  if (g_rank == 0) {
    std::fprintf(stdout, "  [PASS] Group 4: Non-convex L-shaped notch clipping\n");
  }
}

// Helper to sum conserved mass and total energy over leaf (uncovered) AMR cells.
void ComputeTotalMassAndEnergy(const TopGridData &md, LevelHierarchyEntry *LevelArray[],
                               double &mass_out, double &energy_out) {
  double loc_m = 0.0;
  double loc_e = 0.0;
  for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
    if (LevelArray[lv] == nullptr) {
      continue;
    }
    std::vector<enzo::amr::IntBox3D> child_proj;
    const std::int64_t dom[3] = {static_cast<std::int64_t>(md.TopGridDims[0]) << lv,
                                 static_cast<std::int64_t>(md.TopGridDims[1]) << lv,
                                 static_cast<std::int64_t>(md.TopGridDims[2]) << lv};
    if (lv + 1 <= MaximumRefinementLevel) {
      for (LevelHierarchyEntry *ct = LevelArray[lv + 1]; ct != nullptr;
           ct = ct->NextGridThisLevel) {
        grid *cg = ct->GridData;
        enzo::amr::IntBox3D bx;
        for (int d = 0; d < 3; ++d) {
          bx.lo[d] = EdgeToLatticeIndex(cg->GetGridLeftEdge(d), d, dom[d]);
          bx.hi[d] = EdgeToLatticeIndex(cg->GetGridRightEdge(d), d, dom[d]) - 1;
        }
        child_proj.push_back(bx);
      }
    }
    for (LevelHierarchyEntry *t = LevelArray[lv]; t != nullptr; t = t->NextGridThisLevel) {
      grid *g = t->GridData;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int gd0 = g->GetGridDimension(0);
      const int gd1 = g->GetGridDimension(1);
      const int gs0 = g->GetGridStartIndex(0), ge0 = g->GetGridEndIndex(0);
      const int gs1 = g->GetGridStartIndex(1), ge1 = g->GetGridEndIndex(1);
      const int gs2 = g->GetGridStartIndex(2), ge2 = g->GetGridEndIndex(2);
      const std::int64_t off0 = EdgeToLatticeIndex(g->GetGridLeftEdge(0), 0, dom[0]);
      const std::int64_t off1 = EdgeToLatticeIndex(g->GetGridLeftEdge(1), 1, dom[1]);
      const std::int64_t off2 = EdgeToLatticeIndex(g->GetGridLeftEdge(2), 2, dom[2]);
      const double dv = static_cast<double>(g->GetCellWidth(0, 0)) *
                        static_cast<double>(g->GetCellWidth(1, 0)) *
                        static_cast<double>(g->GetCellWidth(2, 0));
      if (enzo::target::gpu_active()) {
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      }
      const Real *rho = FieldPtr(g, 0);
      const Real *te = FieldPtr(g, 1);
      for (int k = gs2; k <= ge2; ++k) {
        const std::int64_t gk = off2 + (k - gs2);
        for (int j = gs1; j <= ge1; ++j) {
          const std::int64_t gj = off1 + (j - gs1);
          for (int i = gs0; i <= ge0; ++i) {
            const std::int64_t gi = off0 + (i - gs0);
            bool covered = false;
            for (const auto &cb : child_proj) {
              if (gi >= cb.lo[0] && gi <= cb.hi[0] && gj >= cb.lo[1] && gj <= cb.hi[1] &&
                  gk >= cb.lo[2] && gk <= cb.hi[2]) {
                covered = true;
                break;
              }
            }
            if (!covered) {
              const int idx = (k * gd1 + j) * gd0 + i;
              const double dm = static_cast<double>(rho[idx]) * dv;
              loc_m += dm;
              loc_e += dm * static_cast<double>(te[idx]);
            }
          }
        }
      }
    }
  }
#ifdef USE_MPI
  MPI_Allreduce(&loc_m, &mass_out, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&loc_e, &energy_out, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#else
  mass_out = loc_m;
  energy_out = loc_e;
#endif
}

// Group 5: 3-level subcycled AMR conservation (CorrectParentBoundaryFlux=FALSE)
// and post-UpdateFromFinerGrids sibling ghost-zone synchronization.
void TestSubcycledConservationAndGhostSync() {
  TopGridData md{};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  const FLOAT peak[3] = {FLOAT(0.5 - 0.5 / 16.0), FLOAT(0.5), FLOAT(0.5)};
  BuildSplitRootHierarchy(md, LevelArray, 16, 16, 16, 2, periodic, peak, Real(0.10), Real(4.0),
                          Real(0.25));
  HydroMethod = HD_RK;
  ReconstructionMethod = PLM;
  RiemannSolver = HLL;
  TimeStepping = 2;
  MaximumRefinementLevel = 2;
  CorrectParentBoundaryFlux = FALSE;
  FluxCorrection = TRUE;
  CellFlaggingMethod[0] = 2;
  MinimumMassForRefinement[0] = Real(1.8 / (16.0 * 16.0 * 16.0));
  MinimumMassForRefinementLevelExponent[0] = Real(-3.0);
  MinimumSubgridEdge = 4;

  grid dom_g;
  const int ng = NumberOfGhostZones;
  int dom_dims[3] = {16 + 2 * ng, 16 + 2 * ng, 16 + 2 * ng};
  FLOAT dom_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT dom_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  dom_g.PrepareGrid(3, dom_dims, dom_le, dom_re, 0);
  dom_g.SetFieldTypes(5, ftypes);
  ExternalBoundary ext{};
  REQUIRE(ext.Prepare(&dom_g) == SUCCESS);
  Real dummy_val[5] = {0, 0, 0, 0, 0};
  for (int d = 0; d < 3; ++d) {
    REQUIRE(ext.InitializeExternalBoundaryFace(d, periodic, periodic, dummy_val, dummy_val) ==
            SUCCESS);
  }
  ext.InitializeExternalBoundaryParticles(periodic);
  SiblingGridList *sib_store[MAX_DEPTH_OF_HIERARCHY] = {};

  REQUIRE(RebuildHierarchy(&md, LevelArray, 0) == SUCCESS);
  REQUIRE(LevelArray[1] != nullptr);
  REQUIRE(LevelArray[2] != nullptr);
  AssertHierarchyProperlyNested(md, LevelArray, enzo::amr::EffectiveProperNestingMargin());

  double m0 = 0.0, e0 = 0.0;
  ComputeTotalMassAndEnergy(md, LevelArray, m0, e0);

  for (int step = 0; step < 2; ++step) {
    const FLOAT t_before = LevelArray[0]->GridData->ReturnTime();
    Real dt_min = huge_number;
    for (LevelHierarchyEntry *t = LevelArray[0]; t != nullptr; t = t->NextGridThisLevel) {
      grid *g = t->GridData;
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        const Real dtg = g->ComputeTimeStep();
        if (dtg < dt_min) {
          dt_min = dtg;
        }
      }
    }
    dt_min = CommunicationMinValue(dt_min);
    const Real dt_root = std::min<Real>(dt_min, Real(0.005));
    REQUIRE(dt_root > Real(0.0));
    REQUIRE(EvolveLevel(&md, LevelArray, 0, dt_root, &ext
#ifdef TRANSFER
                        ,
                        nullptr
#endif
                        ,
                        FLOAT(0.0), sib_store) == SUCCESS);
    REQUIRE(LevelArray[0]->GridData->ReturnTime() > t_before);
    AssertHierarchyProperlyNested(md, LevelArray, enzo::amr::EffectiveProperNestingMargin());
  }

  double m1 = 0.0, e1 = 0.0;
  ComputeTotalMassAndEnergy(md, LevelArray, m1, e1);
  const double rel_m = std::abs(m1 - m0) / std::max(1.0, std::abs(m0));
  const double rel_e = std::abs(e1 - e0) / std::max(1.0, std::abs(e0));
  const double tol = (sizeof(Real) == 8) ? 1.0e-12 : 1.0e-5;
  REQUIRE(rel_m < tol);
  REQUIRE(rel_e < tol);

  // Verify level-0 sibling ghost zones are synchronized with adjacent sibling active cells.
  if (g_size == 1) {
    grid *gl = LevelArray[0]->GridData;
    grid *gr = LevelArray[0]->NextGridThisLevel->GridData;
    if (enzo::target::gpu_active()) {
      gl->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      gr->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    const int gd0 = gl->GetGridDimension(0);
    const int gd1 = gl->GetGridDimension(1);
    const int ge0 = gl->GetGridEndIndex(0);
    const int gs0 = gr->GetGridStartIndex(0);
    const int idx_g = (gl->GetGridStartIndex(2) * gd1 + gl->GetGridStartIndex(1)) * gd0 + (ge0 + 1);
    const int idx_a = (gr->GetGridStartIndex(2) * gd1 + gr->GetGridStartIndex(1)) * gd0 + gs0;
    const Real diff_rho = std::abs(FieldPtr(gl, 0)[idx_g] - FieldPtr(gr, 0)[idx_a]);
    REQUIRE(diff_rho <= Real(tol));
  }

  FreeHierarchyLevels(LevelArray, MAX_DEPTH_OF_HIERARCHY - 1);
  if (g_rank == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 5: Subcycled AMR conservation (dm=%.2e, de=%.2e) & ghost sync\n",
                 rel_m, rel_e);
  }
}

// Group 6: Exact CPU vs. GPU (FindSubgridsLevelDevice) subgrid-box parity.
void TestCpuVsGpuSubgridParity() {
  if (!enzo::target::gpu_active()) {
    return;
  }
  const FLOAT peak[3] = {FLOAT(0.5 - 0.5 / 32.0), FLOAT(0.5), FLOAT(0.5)};

  TopGridData md_gpu{};
  LevelHierarchyEntry *la_gpu[MAX_DEPTH_OF_HIERARCHY];
  BuildSplitRootHierarchy(md_gpu, la_gpu, 32, 32, 32, 2, periodic, peak, Real(0.05), Real(20.0));
  CellFlaggingMethod[0] = 2;
  MinimumMassForRefinement[0] = Real(2.0 / (32.0 * 32.0 * 32.0));
  MinimumMassForRefinementLevelExponent[0] = Real(-3.0);
  MaximumRefinementLevel = 3;
  REQUIRE(RebuildHierarchy(&md_gpu, la_gpu, 0) == SUCCESS);
  const auto sig_gpu = SnapshotCoverageSignature(md_gpu, la_gpu);
  AssertHierarchyProperlyNested(md_gpu, la_gpu, enzo::amr::EffectiveProperNestingMargin());
  FreeHierarchyLevels(la_gpu, MAX_DEPTH_OF_HIERARCHY - 1);

  const auto prev_mode = enzo::target::device_mode();
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  REQUIRE(!enzo::target::gpu_active());

  TopGridData md_cpu{};
  LevelHierarchyEntry *la_cpu[MAX_DEPTH_OF_HIERARCHY];
  BuildSplitRootHierarchy(md_cpu, la_cpu, 32, 32, 32, 2, periodic, peak, Real(0.05), Real(20.0));
  CellFlaggingMethod[0] = 2;
  MinimumMassForRefinement[0] = Real(2.0 / (32.0 * 32.0 * 32.0));
  MinimumMassForRefinementLevelExponent[0] = Real(-3.0);
  MaximumRefinementLevel = 3;
  REQUIRE(RebuildHierarchy(&md_cpu, la_cpu, 0) == SUCCESS);
  const auto sig_cpu = SnapshotCoverageSignature(md_cpu, la_cpu);
  AssertHierarchyProperlyNested(md_cpu, la_cpu, enzo::amr::EffectiveProperNestingMargin());
  FreeHierarchyLevels(la_cpu, MAX_DEPTH_OF_HIERARCHY - 1);

  enzo::target::set_device_mode(prev_mode);
  REQUIRE(enzo::target::gpu_active());

  REQUIRE(!sig_gpu.empty());
  REQUIRE(sig_gpu == sig_cpu);
  if (g_rank == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 6: CPU vs. GPU FindSubgridsLevelDevice exact box parity\n");
  }
}

// Group 7: Shifted domains, non-grid-aligned StaticRefineRegion snapping, 2D rank,
// DM-only runtime plans, and GPU dirty-VRAM / >8 static-region PMFF regressions.
void TestShifted2DDmOnlyAndGpuRegressions() {
  // 7a. Shifted domain [-2, 6]^3 validation + BuildLevelFlaggingAndNestingPlan.
  {
    TopGridData md{};
    ResetTestGlobals(md, 64, 64, 64, periodic);
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = FLOAT(-2.0);
      DomainRightEdge[d] = FLOAT(6.0);
      RefineRegionLeftEdge[d] = FLOAT(-2.0);
      RefineRegionRightEdge[d] = FLOAT(6.0);
    }
    int levels[3] = {0, 1, 2};
    FLOAT left[3][MAX_DIMENSION] = {};
    FLOAT right[3][MAX_DIMENSION] = {};
    for (int d = 0; d < 3; ++d) {
      left[0][d] = FLOAT(-2.0);
      right[0][d] = FLOAT(6.0);
      left[1][d] = FLOAT(0.0);
      right[1][d] = FLOAT(4.0);
      left[2][d] = FLOAT(0.5);
      right[2][d] = FLOAT(3.5);
    }
    // Level-1 dx = 8/128 = 0.0625; 2-cell inset (0.125) fails under p=2 (n_nest=3).
    left[2][0] = FLOAT(0.125);
    const std::string msg_sh = ExpectFatalWithMessage([&]() {
      enzo::amr::ValidateNestedCosmologyProperNesting(3, levels, left, right, md, true);
    });
    REQUIRE(msg_sh.find("(1)") != std::string::npos);

    // 3-cell inset (0.1875) passes cleanly.
    left[2][0] = FLOAT(0.1875);
    REQUIRE(enzo::amr::ValidateNestedCosmologyProperNesting(3, levels, left, right, md, true) ==
            SUCCESS);

    // Non-grid-aligned StaticRefineRegion covering box snapped on parent_lvl - 1:
    // On [0, 1]^3 with 64^3 root, 0.246 snaps to coarse cell 16 (x=0.25), not fine cell 31.
    ResetTestGlobals(md, 64, 64, 64, periodic);
    StaticRefineRegionLevel[0] = 0;
    StaticRefineRegionLeftEdge[0][0] = FLOAT(0.246);
    StaticRefineRegionLeftEdge[0][1] = StaticRefineRegionLeftEdge[0][2] = FLOAT(0.25);
    StaticRefineRegionRightEdge[0][0] = StaticRefineRegionRightEdge[0][1] =
        StaticRefineRegionRightEdge[0][2] = FLOAT(0.75);
    StaticRefineRegionLevel[1] = 1;
    StaticRefineRegionLeftEdge[1][0] = FLOAT(0.25) + FLOAT(2.0 / 128.0);
    StaticRefineRegionLeftEdge[1][1] = StaticRefineRegionLeftEdge[1][2] = FLOAT(0.3125);
    StaticRefineRegionRightEdge[1][0] = StaticRefineRegionRightEdge[1][1] =
        StaticRefineRegionRightEdge[1][2] = FLOAT(0.6875);
    // Degenerate static region should be skipped cleanly without aborting.
    StaticRefineRegionLevel[2] = 1;
    StaticRefineRegionLeftEdge[2][0] = FLOAT(0.5);
    StaticRefineRegionRightEdge[2][0] = FLOAT(0.5);
    StaticRefineRegionLeftEdge[2][1] = StaticRefineRegionLeftEdge[2][2] = FLOAT(0.25);
    StaticRefineRegionRightEdge[2][1] = StaticRefineRegionRightEdge[2][2] = FLOAT(0.75);
    const std::string msg_snap = ExpectFatalWithMessage([&]() {
      enzo::amr::ValidateNestedCosmologyProperNesting(1, levels, left, right, md, true);
    });
    REQUIRE(msg_snap.find("StaticRefineRegion") != std::string::npos);

    // Shifted-domain [-2, 6]^3 planner across split seam x = 2.0.
    ResetTestGlobals(md, 32, 32, 32, periodic);
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = FLOAT(-2.0);
      DomainRightEdge[d] = FLOAT(6.0);
      RefineRegionLeftEdge[d] = FLOAT(-2.0);
      RefineRegionRightEdge[d] = FLOAT(6.0);
    }
    grid g0, g1;
    const FLOAT le0[3] = {FLOAT(-2.0), FLOAT(-2.0), FLOAT(-2.0)};
    const FLOAT re0[3] = {FLOAT(2.0), FLOAT(6.0), FLOAT(6.0)};
    const FLOAT le1[3] = {FLOAT(2.0), FLOAT(-2.0), FLOAT(-2.0)};
    const FLOAT re1[3] = {FLOAT(6.0), FLOAT(6.0), FLOAT(6.0)};
    InitUniformHydroGrid(&g0, 0, 16, 32, 32, le0, re0, Real(1.0), Real(1.0));
    InitUniformHydroGrid(&g1, 1 % NumberOfProcessors, 16, 32, 32, le1, re1, Real(1.0), Real(1.0));
    HierarchyEntry he0{}, he1{};
    he0.GridData = &g0;
    he1.GridData = &g1;
    HierarchyEntry *arr[2] = {&he0, &he1};
    enzo::amr::LevelFlaggingAndNestingPlan plan;
    enzo::amr::BuildLevelFlaggingAndNestingPlan(arr, 2, 0, &md, plan);
    REQUIRE(plan.dom_cells[0] == 32 && plan.dom_cells[1] == 32 && plan.dom_cells[2] == 32);
    REQUIRE(plan.has_any_halos());
  }

  // 7b. 2D (TopGridRank = 2) cross-sibling dilation and forbidden-box generation (bz == 0).
  {
    TopGridData md{};
    ResetTestGlobals(md, 16, 16, 1, reflecting);
    md.TopGridRank = 2;
    md.TopGridDims[2] = 1;
    NumberOfBufferZones = 1;
    ProperNestingBufferZones = 2;
    MaximumRefinementLevel = 2;

    const int ng = NumberOfGhostZones;
    int dims[MAX_DIMENSION] = {8 + 2 * ng, 16 + 2 * ng, 1};
    FLOAT le0[MAX_DIMENSION] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.0)};
    FLOAT re0[MAX_DIMENSION] = {FLOAT(0.50), FLOAT(0.75), FLOAT(1.0)};
    FLOAT le1[MAX_DIMENSION] = {FLOAT(0.50), FLOAT(0.25), FLOAT(0.0)};
    FLOAT re1[MAX_DIMENSION] = {FLOAT(0.75), FLOAT(0.75), FLOAT(1.0)};
    const int ftypes[4] = {Density, TotalEnergy, Velocity1, Velocity2};
    grid g0, g1;
    g0.SetProcessorNumber(0);
    g1.SetProcessorNumber(1 % NumberOfProcessors);
    g0.PrepareGrid(2, dims, le0, re0, 0);
    g1.PrepareGrid(2, dims, le1, re1, 0);
    g0.SetFieldTypes(4, ftypes);
    g1.SetFieldTypes(4, ftypes);
    if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
      g0.AllocateGrids();
    }
    if (g1.ReturnProcessorNumber() == MyProcessorNumber) {
      g1.AllocateGrids();
    }

    HierarchyEntry he0{}, he1{};
    he0.GridData = &g0;
    he1.GridData = &g1;
    HierarchyEntry *arr[2] = {&he0, &he1};
    enzo::amr::LevelFlaggingAndNestingPlan plan;
    enzo::amr::BuildLevelFlaggingAndNestingPlan(arr, 2, 1, &md, plan);
    REQUIRE(plan.rank == 2);
    REQUIRE(plan.n_nest == 2);
    REQUIRE(plan.b_eff == 1);
    REQUIRE(plan.has_any_halos());

    // Prepare raw masks: flag cell (i=7, j=8) on g0 right against the x=0.50 sibling seam.
    const int nloc = static_cast<int>(plan.local_grid_indices.size());
    std::vector<std::vector<std::uint8_t>> raw_masks(static_cast<std::size_t>(nloc));
    for (int li = 0; li < nloc; ++li) {
      const int gi = plan.local_grid_indices[static_cast<std::size_t>(li)];
      raw_masks[static_cast<std::size_t>(li)].assign(8u * 16u, 0);
      if (gi == 0) {
        raw_masks[static_cast<std::size_t>(li)][8u * 8u + 7u] = 1;
      }
      // Verify 2D forbidden boxes have z-bounds [0, 0] and never cover the shared interior seam.
      REQUIRE(!plan.local_forbidden[static_cast<std::size_t>(li)].empty());
      for (const auto &fb : plan.local_forbidden[static_cast<std::size_t>(li)]) {
        REQUIRE(fb.lo[2] == 0 && fb.hi[2] == 0);
        if (gi == 0) {
          // Shared seam on g0 is i=7, j in [2..13] (interior away from y-edges).
          const bool hits_seam_mid =
              (fb.lo[0] <= 7 && fb.hi[0] >= 7 && fb.lo[1] <= 8 && fb.hi[1] >= 8);
          REQUIRE(!hits_seam_mid);
        } else {
          // Shared seam on g1 is i=0, j in [2..13].
          const bool hits_seam_mid =
              (fb.lo[0] <= 0 && fb.hi[0] >= 0 && fb.lo[1] <= 8 && fb.hi[1] >= 8);
          REQUIRE(!hits_seam_mid);
        }
      }
    }

    std::vector<std::uint8_t> send_buf;
    std::vector<std::uint8_t> recv_buf;
    if (plan.has_any_remote_halos()) {
      enzo::amr::PackLocalOutboundFlagHalosHost(plan, raw_masks, send_buf);
      recv_buf.resize(plan.total_recv_bytes);
      REQUIRE(enzo::amr::ExchangeLevelFlaggingHalos(plan, send_buf.data(), recv_buf.data()) ==
              SUCCESS);
    }

    for (int li = 0; li < nloc; ++li) {
      const int gi = plan.local_grid_indices[static_cast<std::size_t>(li)];
      std::vector<std::uint8_t> final_mask(8u * 16u, 0);
      const int fc = enzo::amr::DilateAndMaskActiveFlagsHost(
          plan, li, arr[gi]->GridData, raw_masks, recv_buf.empty() ? nullptr : recv_buf.data(),
          false, 1, final_mask.data());
      REQUIRE(fc > 0);
      if (gi == 1) {
        // Dilated halo from g0(i=7, j=8) must light up g1(i=0, j=7..9).
        REQUIRE(final_mask[8u * 8u + 0u] == 1);
        REQUIRE(final_mask[7u * 8u + 0u] == 1);
        REQUIRE(final_mask[9u * 8u + 0u] == 1);
      }
    }
  }

  // 7c. DM-only runtime plan (NumberOfBaryonFields == 0 with HydroMethod == PPM_DirectEuler).
  {
    TopGridData md{};
    ResetTestGlobals(md, 32, 32, 32, periodic);
    HydroMethod = PPM_DirectEuler;
    ProperNestingBufferZones = -1;
    NumberOfBufferZones = 1;
    MaximumRefinementLevel = 3;
    REQUIRE(enzo::amr::EffectiveFlaggingBufferZones(0, false) == 1);
    REQUIRE(enzo::amr::EffectiveFlaggingBufferZones(1, false) == 1);

    const int ng = NumberOfGhostZones;
    int dims[3] = {16 + 2 * ng, 32 + 2 * ng, 32 + 2 * ng};
    FLOAT le0[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    FLOAT re0[3] = {FLOAT(0.50), FLOAT(0.75), FLOAT(0.75)};
    FLOAT le1[3] = {FLOAT(0.50), FLOAT(0.25), FLOAT(0.25)};
    FLOAT re1[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
    grid dm0, dm1;
    dm0.SetProcessorNumber(0);
    dm1.SetProcessorNumber(1 % NumberOfProcessors);
    dm0.PrepareGrid(3, dims, le0, re0, 0);
    dm1.PrepareGrid(3, dims, le1, re1, 0);
    REQUIRE(dm0.ReturnNumberOfBaryonFields() == 0);
    REQUIRE(dm1.ReturnNumberOfBaryonFields() == 0);

    HierarchyEntry he0{}, he1{};
    he0.GridData = &dm0;
    he1.GridData = &dm1;
    HierarchyEntry *arr[2] = {&he0, &he1};
    enzo::amr::LevelFlaggingAndNestingPlan plan;
    enzo::amr::BuildLevelFlaggingAndNestingPlan(arr, 2, 1, &md, plan);
    REQUIRE(plan.n_nest == 1);
    REQUIRE(plan.b_eff == 1);
  }

  // 7d. GPU C1 regression: dirty EnzoDevicePool slab on static-only non-periodic grid (Method 0).
  {
    const auto run_static_only = [&]() {
      TopGridData md{};
      LevelHierarchyEntry *la[MAX_DEPTH_OF_HIERARCHY];
      const FLOAT peak[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
      BuildSplitRootHierarchy(md, la, 16, 16, 16, 1, reflecting, peak, Real(0.1), Real(0.0));
      CellFlaggingMethod[0] = 0;
      NumberOfBufferZones = 2;
      MaximumRefinementLevel = 1;
      StaticRefineRegionLevel[0] = 0;
      StaticRefineRegionLeftEdge[0][0] = StaticRefineRegionLeftEdge[0][1] =
          StaticRefineRegionLeftEdge[0][2] = FLOAT(0.375);
      StaticRefineRegionRightEdge[0][0] = StaticRefineRegionRightEdge[0][1] =
          StaticRefineRegionRightEdge[0][2] = FLOAT(0.625);

      if (enzo::target::gpu_active()) {
        // Poison device pool with 0xFF slab matching 2 * align128(16^3) bytes.
        const std::size_t act_al = enzo::staging::align128(16u * 16u * 16u);
        const std::size_t poison_sz = 2u * act_al;
        std::vector<std::uint8_t> h_poison(poison_sz, std::uint8_t(0xFF));
        enzo::staging::ScopedDeviceSlab poison_slab(poison_sz, /*zero_fill=*/false);
        auto *d_poison = poison_slab.as<std::uint8_t>();
        if (enzo::target::unified_memory_compiled()) {
          std::memcpy(d_poison, h_poison.data(), poison_sz);
        } else {
          enzo::device_pool::memcpy_h2d(d_poison, h_poison.data(), poison_sz, 0,
                                        enzo::target::FieldGroupIndex::kCount);
        }
      }

      REQUIRE(RebuildHierarchy(&md, la, 0) == SUCCESS);
      const auto sig = SnapshotCoverageSignature(md, la);
      FreeHierarchyLevels(la, MAX_DEPTH_OF_HIERARCHY - 1);
      return sig;
    };

    const auto sig_first = run_static_only();
    REQUIRE(sig_first.size() == 1u);
    // Exact [0.375, 0.625]^3 on 32^3 level-1 lattice -> [12..19]^3.
    const auto expected_box =
        std::make_tuple(1, std::int64_t(12), std::int64_t(19), std::int64_t(12), std::int64_t(19),
                        std::int64_t(12), std::int64_t(19));
    REQUIRE(sig_first[0] == expected_box);

    if (enzo::target::gpu_active()) {
      const auto prev_mode = enzo::target::device_mode();
      enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
      const auto sig_cpu = run_static_only();
      enzo::target::set_device_mode(prev_mode);
      REQUIRE(sig_first == sig_cpu);
    }
  }

  // 7e. GPU C3 regression: CellFlaggingMethod=4 (PMFF) + 10 (> 8) overlapping StaticRefineRegions.
  {
    const auto run_pmff_many_static = [&]() {
      enzo::particles::RankParticleStore::instance().shutdown();
      TopGridData md{};
      LevelHierarchyEntry *la[MAX_DEPTH_OF_HIERARCHY];
      const FLOAT peak[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
      BuildSplitRootHierarchy(md, la, 16, 16, 16, 2, periodic, peak, Real(0.1), Real(0.0));
      CellFlaggingMethod[0] = 4;
      MinimumMassForRefinement[0] = Real(0.005);
      MinimumMassForRefinementLevelExponent[0] = Real(0.0);
      NumberOfBufferZones = 1;
      MaximumRefinementLevel = 1;

      // Seed dark-matter particles on each owned root tile.
      int tile_idx = 0;
      for (LevelHierarchyEntry *t = la[0]; t != nullptr; t = t->NextGridThisLevel, ++tile_idx) {
        grid *g = t->GridData;
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          const int np = 8;
          g->AllocateNewParticles(np);
          g->SetNumberOfParticles(np);
          Coord *px = g->GetParticlePositionHost(0);
          Coord *py = g->GetParticlePositionHost(1);
          Coord *pz = g->GetParticlePositionHost(2);
          Real *vx = g->GetParticleVelocityHost(0);
          Real *vy = g->GetParticleVelocityHost(1);
          Real *vz = g->GetParticleVelocityHost(2);
          Real *pm = g->GetParticleMassHost();
          PINT *pid = g->GetParticleNumberHost();
          int *pt = g->GetParticleTypeHost();
          const FLOAT xbase = (tile_idx == 0) ? FLOAT(0.20) : FLOAT(0.70);
          for (int p = 0; p < np; ++p) {
            px[p] = xbase + FLOAT(0.01) * static_cast<FLOAT>(p);
            py[p] = FLOAT(0.50);
            pz[p] = FLOAT(0.50);
            vx[p] = vy[p] = vz[p] = Real(0.0);
            pm[p] = Real(50.0);
            pid[p] = static_cast<PINT>(tile_idx * 100 + p + 1);
            pt[p] = PARTICLE_TYPE_DARK_MATTER;
          }
        }
      }

      // Register 10 (> 8) distinct StaticRefineRegion boxes overlapping both root tiles.
      for (int s = 0; s < 10; ++s) {
        StaticRefineRegionLevel[s] = 0;
        StaticRefineRegionLeftEdge[s][0] = FLOAT(0.25);
        StaticRefineRegionRightEdge[s][0] = FLOAT(0.75);
        StaticRefineRegionLeftEdge[s][1] = FLOAT(0.0625) * static_cast<FLOAT>(s + 1);
        StaticRefineRegionRightEdge[s][1] = FLOAT(0.0625) * static_cast<FLOAT>(s + 2);
        StaticRefineRegionLeftEdge[s][2] = FLOAT(0.375);
        StaticRefineRegionRightEdge[s][2] = FLOAT(0.625);
      }

      REQUIRE(RebuildHierarchy(&md, la, 0) == SUCCESS);
      const auto sig = SnapshotCoverageSignature(md, la);
      FreeHierarchyLevels(la, MAX_DEPTH_OF_HIERARCHY - 1);
      enzo::particles::RankParticleStore::instance().shutdown();
      return sig;
    };

    const auto sig_first = run_pmff_many_static();
    REQUIRE(!sig_first.empty());
    if (enzo::target::gpu_active()) {
      const auto prev_mode = enzo::target::device_mode();
      enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
      const auto sig_cpu = run_pmff_many_static();
      enzo::target::set_device_mode(prev_mode);
      REQUIRE(sig_first == sig_cpu);
    }
  }

  if (g_rank == 0) {
    std::fprintf(
        stdout,
        "  [PASS] Group 7: Shifted domain, 2D rank, DM-only runtime, & GPU C1/C3 regressions\n");
  }
}

// Group 8: Non-power-of-2 ProtoSubgrid child-edge preservation and
// ProperNestingBufferZones == 0 full legacy-compatibility mode.
void TestNonPow2EdgesAndLegacyCompatMode() {
  // 8a. Non-power-of-2 (N=75 2D and N=100 1D) exact ProtoSubgrid child-edge preservation.
  auto verify_non_pow2_edge = [](int rank, int ncell) {
    TopGridData md{};
    ResetTestGlobals(md, ncell, (rank > 1) ? ncell : 1, 1, outflow);
    md.TopGridRank = rank;
    NumberOfBufferZones = 0;
    ProperNestingBufferZones = -1;
    MaximumRefinementLevel = 1;
    CellFlaggingMethod[0] = 0;

    // Pick a (lo, box_dim) pair where left_edge + box_dim*cw != (lo + box_dim)*cw in IEEE-754.
    const FLOAT cw = FLOAT(1.0) / static_cast<FLOAT>(ncell);
    int target_lo = -1;
    int target_dim = -1;
    for (int lo = 4; lo < ncell - 10 && target_lo < 0; ++lo) {
      for (int dim = 4; dim <= ncell - lo - 4; ++dim) {
        const FLOAT le = static_cast<FLOAT>(lo) * cw;
        const FLOAT re_proto = le + static_cast<FLOAT>(dim) * cw;
        const FLOAT re_direct = static_cast<FLOAT>(lo + dim) * cw;
        if (re_proto != re_direct) {
          target_lo = lo;
          target_dim = dim;
          break;
        }
      }
    }
    REQUIRE(target_lo >= 0 && target_dim >= 4);

    // Flag exact active box [target_lo .. target_lo + target_dim - 1] via StaticRefineRegion.
    StaticRefineRegionLevel[0] = 0;
    for (int d = 0; d < rank; ++d) {
      StaticRefineRegionLeftEdge[0][d] = static_cast<FLOAT>(target_lo) * cw;
      StaticRefineRegionRightEdge[0][d] = static_cast<FLOAT>(target_lo + target_dim) * cw;
    }

    auto *he = new HierarchyEntry;
    he->ParentGrid = nullptr;
    he->NextGridThisLevel = nullptr;
    he->NextGridNextLevel = nullptr;
    he->GridData = new grid;
    const int ng = NumberOfGhostZones;
    int dims[MAX_DIMENSION] = {ncell + 2 * ng, (rank > 1) ? (ncell + 2 * ng) : 1, 1};
    FLOAT le[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT re[MAX_DIMENSION] = {FLOAT(1.0), (rank > 1) ? FLOAT(1.0) : FLOAT(0.0), FLOAT(0.0)};
    he->GridData->SetProcessorNumber(0);
    he->GridData->PrepareGrid(rank, dims, le, re, 0);
    he->GridData->SetTime(FLOAT(0.0));
    he->GridData->SetHydroParameters(Real(0.4), 0, 0, 0);
    he->GridData->SetGravityParameters(TopGridPeriodic);
    he->GridData->SetTimeStep(Real(0.005));
    const int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    he->GridData->SetFieldTypes(rank + 2, ftypes);
    if (MyProcessorNumber == 0) {
      he->GridData->AllocateGrids();
      const int ntot = dims[0] * dims[1] * dims[2];
      Real *rho = FieldPtr(he->GridData, 0);
      for (int idx = 0; idx < ntot; ++idx) {
        rho[idx] = Real(1.0);
      }
    }

    HierarchyEntry *grids[1] = {he};
    std::int64_t total_fc = 0;
    int flagged_grids = 0;
    REQUIRE(FindSubgridsLevel(grids, 1, 0, &md, total_fc, flagged_grids) == SUCCESS);
    if (MyProcessorNumber == 0) {
      REQUIRE(flagged_grids == 1);
      REQUIRE(he->NextGridNextLevel != nullptr);
      REQUIRE(he->NextGridNextLevel->NextGridThisLevel == nullptr);
      grid *child = he->NextGridNextLevel->GridData;
      const FLOAT expected_le = static_cast<FLOAT>(target_lo) * cw;
      const FLOAT expected_re = expected_le + static_cast<FLOAT>(target_dim) * cw;
      for (int d = 0; d < rank; ++d) {
        REQUIRE(child->GetGridLeftEdge(d) == expected_le);
        REQUIRE(child->GetGridRightEdge(d) == expected_re);
      }
      delete he->NextGridNextLevel->GridData;
      delete he->NextGridNextLevel;
    }
    delete he->GridData;
    delete he;
  };
  verify_non_pow2_edge(1, 100);
  verify_non_pow2_edge(2, 75);

  // 8b. ProperNestingBufferZones == 0 skips cross-sibling & periodic flagging halo dilation.
  {
    auto run_split_seam = [](int pn_setting, bool &plan_has_halos, bool &tile1_flagged) {
      TopGridData md{};
      LevelHierarchyEntry *la[MAX_DEPTH_OF_HIERARCHY];
      const FLOAT peak[3] = {FLOAT(0.46875), FLOAT(0.5), FLOAT(0.5)};
      BuildSplitRootHierarchy(md, la, 16, 16, 16, 2, periodic, peak, Real(0.01), Real(0.0));
      ProperNestingBufferZones = pn_setting;
      NumberOfBufferZones = 1;
      MaximumRefinementLevel = 1;
      CellFlaggingMethod[0] = 2;
      MinimumMassForRefinement[0] = Real(0.01);
      MinimumMassForRefinementLevelExponent[0] = Real(0.0);

      // Flag a single active cell on tile 0's right seam (i = ge0, x in [0.4375, 0.5]).
      HierarchyEntry *tile0 = la[0]->GridHierarchyEntry;
      HierarchyEntry *tile1 = la[0]->NextGridThisLevel->GridHierarchyEntry;
      if (tile0->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        grid *g0 = tile0->GridData;
        const int gd0 = g0->GetGridDimension(0);
        const int gd1 = g0->GetGridDimension(1);
        const int ge0 = g0->GetGridEndIndex(0);
        const int jmid = g0->GetGridStartIndex(1) + 4;
        const int kmid = g0->GetGridStartIndex(2) + 4;
        FieldPtr(g0, 0)[(kmid * gd1 + jmid) * gd0 + ge0] = Real(100.0);
      }

      HierarchyEntry *grids[2] = {tile0, tile1};
      enzo::amr::LevelFlaggingAndNestingPlan plan;
      enzo::amr::BuildLevelFlaggingAndNestingPlan(grids, 2, 0, &md, plan);
      plan_has_halos = plan.has_any_halos();
      if (pn_setting == 0) {
        REQUIRE(plan.n_nest == 0);
        REQUIRE(plan.b_eff == 1);
        REQUIRE(!plan.has_any_halos());
        for (const auto &fb : plan.local_forbidden) {
          REQUIRE(fb.empty());
        }
      }

      std::int64_t total_fc = 0;
      int flagged_grids = 0;
      REQUIRE(FindSubgridsLevel(grids, 2, 0, &md, total_fc, flagged_grids) == SUCCESS);

      int loc_t1 = (tile1->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
                    tile1->NextGridNextLevel != nullptr)
                       ? 1
                       : 0;
      int glob_t1 = loc_t1;
#ifdef USE_MPI
      MPI_Allreduce(&loc_t1, &glob_t1, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif
      tile1_flagged = (glob_t1 != 0);

      for (int ti = 0; ti < 2; ++ti) {
        HierarchyEntry *ch = grids[ti]->NextGridNextLevel;
        while (ch != nullptr) {
          HierarchyEntry *nx = ch->NextGridThisLevel;
          delete ch->GridData;
          delete ch;
          ch = nx;
        }
        grids[ti]->NextGridNextLevel = nullptr;
      }
      FreeHierarchyLevels(la, MAX_DEPTH_OF_HIERARCHY - 1);
    };

    bool halos_pn_neg1 = false, t1_pn_neg1 = false;
    run_split_seam(-1, halos_pn_neg1, t1_pn_neg1);
    REQUIRE(halos_pn_neg1);
    REQUIRE(t1_pn_neg1);

    bool halos_pn0 = true, t1_pn0 = true;
    run_split_seam(0, halos_pn0, t1_pn0);
    REQUIRE(!halos_pn0);
    REQUIRE(!t1_pn0);
  }

  // 8c. Legacy ghost-ring mass-flag dilation parity when ProperNestingBufferZones == 0
  // (including CPU vs. GPU parity when ENZO_OMP_OFFLOAD is active).
  {
    auto run_ghost_mass_case = [](int pn_setting) -> std::int64_t {
      TopGridData md{};
      LevelHierarchyEntry *la[MAX_DEPTH_OF_HIERARCHY];
      const FLOAT peak[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
      BuildSplitRootHierarchy(md, la, 8, 8, 8, 1, outflow, peak, Real(0.1), Real(0.0));
      ProperNestingBufferZones = pn_setting;
      NumberOfBufferZones = 1;
      MaximumRefinementLevel = 1;
      CellFlaggingMethod[0] = 2;
      MinimumMassForRefinement[0] = Real(0.01);
      MinimumMassForRefinementLevelExponent[0] = Real(0.0);

      HierarchyEntry *root = la[0]->GridHierarchyEntry;
      if (root->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        grid *g = root->GridData;
        const int gd0 = g->GetGridDimension(0);
        const int gd1 = g->GetGridDimension(1);
        const int gs0 = g->GetGridStartIndex(0);
        const int gs1 = g->GetGridStartIndex(1);
        const int gs2 = g->GetGridStartIndex(2);
        // Active cells have mass 1.0 / 512 = 0.00195 < 0.01; seed a single ghost cell
        // at (gs0 - 1, gs1 + 3, gs2 + 3) above threshold.
        FieldPtr(g, 0)[((gs2 + 3) * gd1 + (gs1 + 3)) * gd0 + (gs0 - 1)] = Real(100.0);
      }

      HierarchyEntry *grids[1] = {root};
      std::int64_t total_fc = 0;
      int flagged_grids = 0;
      REQUIRE(FindSubgridsLevel(grids, 1, 0, &md, total_fc, flagged_grids) == SUCCESS);

      std::int64_t glob_fc = total_fc;
#ifdef USE_MPI
      MPI_Allreduce(&total_fc, &glob_fc, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
#endif
      HierarchyEntry *ch = root->NextGridNextLevel;
      while (ch != nullptr) {
        HierarchyEntry *nx = ch->NextGridThisLevel;
        delete ch->GridData;
        delete ch;
        ch = nx;
      }
      root->NextGridNextLevel = nullptr;
      FreeHierarchyLevels(la, MAX_DEPTH_OF_HIERARCHY - 1);
      return glob_fc;
    };

    const std::int64_t fc_pn_neg1 = run_ghost_mass_case(-1);
    const std::int64_t fc_pn0 = run_ghost_mass_case(0);
    REQUIRE(fc_pn_neg1 == 0);
    REQUIRE(fc_pn0 == 9);  // 1x3x3 active face patch dilated from (gs0 - 1, gs1 + 3, gs2 + 3)

    if (enzo::target::gpu_active()) {
      const auto prev_mode = enzo::target::device_mode();
      enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
      REQUIRE(run_ghost_mass_case(-1) == fc_pn_neg1);
      REQUIRE(run_ghost_mass_case(0) == fc_pn0);
      enzo::target::set_device_mode(prev_mode);
    }
  }

  if (g_rank == 0) {
    std::fprintf(
        stdout,
        "  [PASS] Group 8: Non-power-of-2 ProtoSubgrid edges & PN=0 legacy-compatibility mode\n");
  }
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &g_size);
#endif
  MyProcessorNumber = g_rank;
  NumberOfProcessors = g_size;

  if (g_rank == 0) {
    std::fprintf(stdout, "Running test_amr_proper_nesting (ranks=%d, omp_threads=%d, gpu=%d)\n",
                 g_size, static_cast<int>(enzo_omp::max_threads()),
                 enzo::target::gpu_active() ? 1 : 0);
  }

  TestMarginsAndStaircase();
  TestNestedCosmologyValidation();
  TestRebuildHierarchyProperNesting();
  TestNonConvexNotchClipping();
  TestSubcycledConservationAndGhostSync();
  TestCpuVsGpuSubgridParity();
  TestShifted2DDmOnlyAndGpuRegressions();
  TestNonPow2EdgesAndLegacyCompatMode();

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize();
#endif
  if (g_rank == 0) {
    std::fprintf(stdout, "ALL test_amr_proper_nesting checks PASSED.\n");
  }
  return 0;
}
