/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: PR 10D RANK STAR TABLE, FLAT LBVH
/  HIERARCHY INDEX, & DISTRIBUTED MULTI-GRID SPHERE ENGINE
/
/  Covers (at 1, 2, and 4 MPI ranks, plus OpenMP GPU target offload):
/    1. HierarchyAABBIndex LBVH queries & zero-MPI sphere_contained
/       (exact AABB union subtraction catching interior notches vs
/       legacy 8-corner mode, plus non-periodic domain escape).
/    2. Protocol 1A: GatherMultiGridRadialShells 1-pass K=16 radial
/       shell gather across 2-level multi-rank AMR with subgrid masking.
/    3. Protocol 1B: ExecuteMultiGridSinks 2-phase fractional-claim
/       conserved drain with overlapping multi-rank sinks hitting
/       DensityFloor at fixed magnetic 0.5*B^2.
/    4. Protocol 2: ExecuteMultiGridSources 1-way NBX proxy scatter +
/       cell-parallel sub-brick GPU/CPU kernel (StarOverlapMode 0
/       commutativity & conservation vs StarOverlapMode 1 ascending-PINT).
/    5. Protocol 3: MergeClusteredCandidates linear-time spatial-hash +
/       1-hop NBX halo across periodic rank seams (unborn chain, MBH
/       bound/unbound gate, PopIII binary suppression).
/    6. RankStarTable lifecycle: NormalStar 12*tdyn runtime/restart
/       parity without corrupting ParticleAttribute[1], passive remnant
/       demotion vs 200 Msun PISN true deletion into .deleted_particles
/       HDF5, and PopIIISupernovaMustRefine DeprecationTracker gating.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "StarTypeDescriptors.h"
#include "h5utilities.h"
#include "mpi/EnzoMpi.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int ThisLevel,
                           int TotalStarParticleCountPrevious[]);
int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out);
int StarParticleAccretion(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int StarParticleMergeMBH(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData = nullptr);
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData);

void my_exit(int status) {
#ifdef USE_MPI
  int init = 0;
  MPI_Initialized(&init);
  if (init) {
    MPI_Abort(MPI_COMM_WORLD, status);
  }
#endif
  std::exit(status);
}

namespace {

int g_failures = 0;

void check(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "[Rank %d] FAIL: %s\n", static_cast<int>(MyProcessorNumber), msg);
    ++g_failures;
  }
}

constexpr double kTol = (sizeof(Real) == 4) ? 2.5e-4 : 1.0e-10;

struct TestHierarchy4 {
  TopGridData meta{};
  HierarchyEntry *root_entries[4] = {nullptr, nullptr, nullptr, nullptr};
  HierarchyEntry *sub_entry = nullptr;
  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};

  void build(bool with_subgrid, bool with_mhd_and_metal, bool with_dual_metal_and_mbh = false) {
    SetDefaultGlobalValues(meta);
    meta.TopGridRank = 3;
    meta.Time = Coord(0.5);
    ComovingCoordinates = FALSE;
    GlobalDensityUnits = 1.0e-24;
    GlobalLengthUnits = 3.08567758e21;
    GlobalTimeUnits = 3.15576e13;
    GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
    Gamma = static_cast<Real>(5.0 / 3.0);
    DualEnergyFormalism = with_mhd_and_metal ? TRUE : FALSE;
    HydroMethod = with_mhd_and_metal ? MHD_RK : PPM_DirectEuler;
    MultiSpecies = 0;
    NumberOfGhostZones = 3;
    RefineBy = 2;
    MaximumRefinementLevel = with_subgrid ? 1 : 0;
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = Coord(0.0);
      DomainRightEdge[d] = Coord(1.0);
      DomainLeftBoundaryCondition[d] = periodic;
      DomainRightBoundaryCondition[d] = periodic;
      meta.LeftFaceBoundaryCondition[d] = periodic;
      meta.RightFaceBoundaryCondition[d] = periodic;
      meta.TopGridDims[d] = 16;
    }

    int ftypes[14] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    int nf = 5;
    if (with_mhd_and_metal) {
      ftypes[nf++] = InternalEnergy;
      ftypes[nf++] = Bfield1;
      ftypes[nf++] = Bfield2;
      ftypes[nf++] = Bfield3;
      ftypes[nf++] = Metallicity;
      if (with_dual_metal_and_mbh) {
        // Place SNColour at a higher index than Metallicity to test SNColourNum > Metal2Num!
        ftypes[nf++] = SNColour;
        ftypes[nf++] = MBHColour;
      }
    }

    // 4 root grids tiling [0,1]^3 as 2x2x1 quadrants of active size 8x8x16 (+ ghost zones).
    for (int g = 0; g < 4; ++g) {
      root_entries[g] = new HierarchyEntry{};
      if (g > 0) {
        root_entries[g - 1]->NextGridThisLevel = root_entries[g];
      }
      const int ix = g % 2;
      const int iy = g / 2;
      int dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                                 16 + 2 * NumberOfGhostZones};
      Coord le[MAX_DIMENSION] = {Coord(0.5 * ix), Coord(0.5 * iy), Coord(0.0)};
      Coord re[MAX_DIMENSION] = {Coord(0.5 * (ix + 1)), Coord(0.5 * (iy + 1)), Coord(1.0)};
      grid *gd = new grid;
      const int owner = g % NumberOfProcessors;
      gd->SetProcessorNumber(owner);
      gd->SetGridID(g + 1);
      gd->PrepareGrid(3, dims, le, re, 0);
      gd->SetTime(meta.Time);
      gd->SetTimeStep(Real(0.01));
      if (owner == MyProcessorNumber) {
        gd->AddFields(ftypes, nf);
        init_grid_fields(*gd, with_mhd_and_metal, with_dual_metal_and_mbh);
      }
      root_entries[g]->GridData = gd;
    }

    if (with_subgrid) {
      sub_entry = new HierarchyEntry{};
      sub_entry->ParentGrid = root_entries[0];
      root_entries[0]->NextGridNextLevel = sub_entry;
      int sdims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                                  8 + 2 * NumberOfGhostZones};
      Coord sle[MAX_DIMENSION] = {Coord(0.125), Coord(0.125), Coord(0.25)};
      Coord sre[MAX_DIMENSION] = {Coord(0.375), Coord(0.375), Coord(0.50)};
      grid *sgd = new grid;
      const int sowner = 1 % NumberOfProcessors;
      sgd->SetProcessorNumber(sowner);
      sgd->SetGridID(100);
      sgd->PrepareGrid(3, sdims, sle, sre, 0);
      sgd->SetTime(meta.Time);
      sgd->SetTimeStep(Real(0.005));
      if (sowner == MyProcessorNumber) {
        sgd->AddFields(ftypes, nf);
        init_grid_fields(*sgd, with_mhd_and_metal, with_dual_metal_and_mbh);
      }
      sub_entry->GridData = sgd;
    }

    std::fill_n(levels, MAX_DEPTH_OF_HIERARCHY, nullptr);
    AddLevel(levels, root_entries[0], 0);
    enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  }

  static void init_grid_fields(grid &gd, bool with_mhd_and_metal,
                               bool with_dual_metal_and_mbh = false) {
    const int dims[3] = {gd.GetGridDimension(0), gd.GetGridDimension(1), gd.GetGridDimension(2)};
    const int gs[3] = {gd.GetGridStartIndex(0), gd.GetGridStartIndex(1), gd.GetGridStartIndex(2)};
    Real *rho = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density));
    Real *te = gd.AccessBaryonField(gd.FindBaryonFieldIndex(TotalEnergy));
    Real *vx = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity1));
    Real *vy = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity2));
    Real *vz = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity3));
    Real *ge = with_mhd_and_metal ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(InternalEnergy))
                                  : nullptr;
    Real *bx =
        with_mhd_and_metal ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(Bfield1)) : nullptr;
    Real *by =
        with_mhd_and_metal ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(Bfield2)) : nullptr;
    Real *bz =
        with_mhd_and_metal ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(Bfield3)) : nullptr;
    Real *met =
        with_mhd_and_metal ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity)) : nullptr;
    Real *sncol = (with_mhd_and_metal && with_dual_metal_and_mbh)
                      ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(SNColour))
                      : nullptr;
    Real *mbhc = (with_mhd_and_metal && with_dual_metal_and_mbh)
                     ? gd.AccessBaryonField(gd.FindBaryonFieldIndex(MBHColour))
                     : nullptr;

    for (int k = 0; k < dims[2]; ++k) {
      const Coord zc = gd.GetGridLeftEdge(2) +
                       (static_cast<Coord>(k - gs[2]) + Coord(0.5)) * gd.GetCellWidth(2, 0);
      for (int j = 0; j < dims[1]; ++j) {
        const Coord yc = gd.GetGridLeftEdge(1) +
                         (static_cast<Coord>(j - gs[1]) + Coord(0.5)) * gd.GetCellWidth(1, 0);
        for (int i = 0; i < dims[0]; ++i) {
          const Coord xc = gd.GetGridLeftEdge(0) +
                           (static_cast<Coord>(i - gs[0]) + Coord(0.5)) * gd.GetCellWidth(0, 0);
          const std::size_t idx =
              static_cast<std::size_t>(i) +
              static_cast<std::size_t>(dims[0]) *
                  (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
          const Real d_val = Real(2.0) + static_cast<Real>(0.5 * xc + 0.3 * yc + 0.2 * zc);
          const Real vx_val = static_cast<Real>(0.15 * xc - 0.05);
          const Real vy_val = static_cast<Real>(-0.10 * yc + 0.04);
          const Real vz_val = static_cast<Real>(0.08 * zc);
          const Real ge_val = Real(1.5);
          rho[idx] = d_val;
          vx[idx] = vx_val;
          vy[idx] = vy_val;
          vz[idx] = vz_val;
          const Real ke = Real(0.5) * (vx_val * vx_val + vy_val * vy_val + vz_val * vz_val);
          Real me = Real(0.0);
          if (with_mhd_and_metal) {
            const Real b0 = Real(0.4), b1 = Real(-0.3), b2 = Real(0.2);
            bx[idx] = b0;
            by[idx] = b1;
            bz[idx] = b2;
            me = Real(0.5) * (b0 * b0 + b1 * b1 + b2 * b2) / d_val;
            ge[idx] = ge_val;
            met[idx] = Real(0.02) * d_val;
            if (sncol != nullptr) {
              sncol[idx] = Real(0.005) * d_val;
            }
            if (mbhc != nullptr) {
              mbhc[idx] = Real(0.0);
            }
          }
          te[idx] = ge_val + ke + me;
        }
      }
    }
  }

  ~TestHierarchy4() {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      LevelHierarchyEntry *cur = levels[l];
      while (cur != nullptr) {
        LevelHierarchyEntry *next = cur->NextGridThisLevel;
        delete cur;
        cur = next;
      }
      levels[l] = nullptr;
    }
    if (sub_entry != nullptr) {
      delete sub_entry->GridData;
      delete sub_entry;
      sub_entry = nullptr;
    }
    for (int g = 0; g < 4; ++g) {
      if (root_entries[g] != nullptr) {
        delete root_entries[g]->GridData;
        delete root_entries[g];
        root_entries[g] = nullptr;
      }
    }
  }
};

// ---------------------------------------------------------------------
// Test 1: HierarchyAABBIndex LBVH & Exact vs Legacy 8-Corner Containment
// ---------------------------------------------------------------------
void test_hierarchy_aabb_index_and_containment() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
  }

  // Build level 0 full domain, and level 1 with two slabs [0.2, 0.42]x[0.2, 0.8]^2 and
  // [0.58, 0.8]x[0.2, 0.8]^2: all 8 corners of [0.3, 0.7]^3 lie INSIDE level-1 grids, while the
  // central slab x in (0.42, 0.58) is uncovered!
  HierarchyEntry he_root{}, he_s0{}, he_s1{};
  grid g_root, g_s0, g_s1;
  int rdims[3] = {14, 14, 14};
  Coord rle[3] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord rre[3] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  g_root.SetProcessorNumber(0);
  g_root.SetGridID(1);
  g_root.PrepareGrid(3, rdims, rle, rre, 0);

  Coord s0_le[3] = {Coord(0.20), Coord(0.20), Coord(0.20)};
  Coord s0_re[3] = {Coord(0.42), Coord(0.80), Coord(0.80)};
  Coord s1_le[3] = {Coord(0.58), Coord(0.20), Coord(0.20)};
  Coord s1_re[3] = {Coord(0.80), Coord(0.80), Coord(0.80)};
  g_s0.SetProcessorNumber(0);
  g_s0.SetGridID(2);
  g_s0.PrepareGrid(3, rdims, s0_le, s0_re, 0);
  g_s1.SetProcessorNumber((NumberOfProcessors > 1) ? 1 : 0);
  g_s1.SetGridID(3);
  g_s1.PrepareGrid(3, rdims, s1_le, s1_re, 0);

  he_root.GridData = &g_root;
  he_root.NextGridNextLevel = &he_s0;
  he_s0.GridData = &g_s0;
  he_s0.ParentGrid = &he_root;
  he_s0.NextGridThisLevel = &he_s1;
  he_s1.GridData = &g_s1;
  he_s1.ParentGrid = &he_root;

  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(larr, &he_root, 0);

  auto &idx = enzo::particles::HierarchyAABBIndex::instance();
  idx.invalidate_all();
  idx.ensure_built(larr, 0, 1);

  const Coord center[3] = {Coord(0.50), Coord(0.50), Coord(0.50)};
  // With margin_factor = 1.0 and radius = 0.20, test cube is [0.30, 0.70]^3:
  // all 8 corners at x in {0.30, 0.70} are covered, but x in (0.42, 0.58) is NOT covered!
  const bool exact_cov = idx.sphere_contained(1, center, Real(0.20), Real(1.0), /*exact=*/0);
  const bool legacy_cov = idx.sphere_contained(1, center, Real(0.20), Real(1.0), /*legacy=*/1);
  check(!exact_cov, "Exact AABB union subtraction catches interior slab gap missed by 8 corners");
  check(legacy_cov, "Legacy 8-corner mode reproduces corner-only check when explicitly requested");

  // Inside slab 0: [0.26, 0.36]^3 is completely contained in both modes.
  const Coord inside_s0[3] = {Coord(0.31), Coord(0.50), Coord(0.50)};
  check(idx.sphere_contained(1, inside_s0, Real(0.05), Real(1.0), 0),
        "Exact sphere_contained true when completely covered");

  // Non-periodic domain escape on level 0:
  DomainLeftBoundaryCondition[0] = outflow;
  DomainRightBoundaryCondition[0] = outflow;
  idx.invalidate_all();
  idx.ensure_built(larr, 0, 1);
  const Coord near_edge[3] = {Coord(0.03), Coord(0.50), Coord(0.50)};
  check(!idx.sphere_contained(0, near_edge, Real(0.05), Real(1.0), 0),
        "Non-periodic boundary escape rejected by sphere_contained");

  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    LevelHierarchyEntry *cur = larr[l];
    while (cur != nullptr) {
      LevelHierarchyEntry *next = cur->NextGridThisLevel;
      delete cur;
      cur = next;
    }
  }
}

// ---------------------------------------------------------------------
// Test 2: Protocol 1A - GatherMultiGridRadialShells (2-Level AMR + Seam)
// ---------------------------------------------------------------------
void test_gather_multigrid_radial_shells() {
  TestHierarchy4 h;
  h.build(/*with_subgrid=*/true, /*with_mhd_and_metal=*/true);

  std::vector<enzo::particles::RadialShellRequest> reqs;
  // Asymmetric request counts across ranks: rank 0 queries seam sphere A, last rank queries B.
  const int rank_b = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;

  auto make_req = [](PINT id, Coord x, Coord y, Coord z) {
    enzo::particles::RadialShellRequest r{};
    r.source_id = id;
    r.pos[0] = x;
    r.pos[1] = y;
    r.pos[2] = z;
    r.min_level = 0;
    r.max_level = 1;
    r.num_bins = 8;
    for (int b = 0; b <= 8; ++b) {
      r.bin_edges[b] = static_cast<Real>(0.03 * static_cast<double>(b));
    }
    return r;
  };

  if (MyProcessorNumber == 0) {
    // Sphere A straddles the 4-grid root corner (0.25, 0.25, 0.375) AND overlaps level-1 subgrid!
    reqs.push_back(make_req(PINT(701), Coord(0.25), Coord(0.25), Coord(0.375)));
  }
  if (MyProcessorNumber == rank_b) {
    // Sphere B straddles the periodic wrap seam x = 0.98 -> 0.02 and y = 0.50!
    reqs.push_back(make_req(PINT(702), Coord(0.98), Coord(0.50), Coord(0.50)));
  }

  std::vector<enzo::particles::RadialShellHistogram> hists;
  check(enzo::particles::GatherMultiGridRadialShells(h.levels, 0, reqs, hists) == SUCCESS,
        "GatherMultiGridRadialShells succeeded");
  check(hists.size() == reqs.size(), "GatherMultiGridRadialShells output size matches requests");

  // Compute exact analytical reference directly from geometry formula (independent of MPI rank
  // decomposition) to prove 1P == 2P == 4P!
  const double mass_conv =
      (GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0)) / enzo::phys::SolarMass;
  auto verify_against_analytic = [&](const enzo::particles::RadialShellRequest &r,
                                     const enzo::particles::RadialShellHistogram &got) {
    double ref_mass[8] = {};
    double ref_metal[8] = {};
    double ref_momx[8] = {};

    // Level 0 active cells not covered by level-1 subgrid [0.125,0.375]x[0.125,0.375]x[0.25,0.50],
    // plus level 1 active cells inside that subgrid!
    const double dx0 = 1.0 / 16.0;
    for (int k = 0; k < 16; ++k) {
      const double zc = (k + 0.5) * dx0;
      for (int j = 0; j < 16; ++j) {
        const double yc = (j + 0.5) * dx0;
        for (int i = 0; i < 16; ++i) {
          const double xc = (i + 0.5) * dx0;
          const bool in_sub =
              (xc > 0.125 && xc < 0.375 && yc > 0.125 && yc < 0.375 && zc > 0.25 && zc < 0.50);
          if (in_sub) {
            continue;
          }
          double dx = xc - static_cast<double>(r.pos[0]);
          double dy = yc - static_cast<double>(r.pos[1]);
          double dz = zc - static_cast<double>(r.pos[2]);
          dx -= std::round(dx);
          dy -= std::round(dy);
          dz -= std::round(dz);
          const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
          for (int b = 0; b < 8; ++b) {
            if (dist >= static_cast<double>(r.bin_edges[b]) &&
                dist < static_cast<double>(r.bin_edges[b + 1])) {
              const double rho = static_cast<double>(
                  Real(2.0) + static_cast<Real>(0.5 * xc + 0.3 * yc + 0.2 * zc));
              const double vx = static_cast<double>(static_cast<Real>(0.15 * xc - 0.05));
              const double cm = rho * (dx0 * dx0 * dx0) * mass_conv;
              ref_mass[b] += cm;
              ref_metal[b] += 0.02 * cm;
              ref_momx[b] += cm * vx;
              break;
            }
          }
        }
      }
    }
    const double dx1 = 1.0 / 32.0;
    for (int k = 0; k < 8; ++k) {
      const double zc = 0.25 + (k + 0.5) * dx1;
      for (int j = 0; j < 8; ++j) {
        const double yc = 0.125 + (j + 0.5) * dx1;
        for (int i = 0; i < 8; ++i) {
          const double xc = 0.125 + (i + 0.5) * dx1;
          double dx = xc - static_cast<double>(r.pos[0]);
          double dy = yc - static_cast<double>(r.pos[1]);
          double dz = zc - static_cast<double>(r.pos[2]);
          dx -= std::round(dx);
          dy -= std::round(dy);
          dz -= std::round(dz);
          const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
          for (int b = 0; b < 8; ++b) {
            if (dist >= static_cast<double>(r.bin_edges[b]) &&
                dist < static_cast<double>(r.bin_edges[b + 1])) {
              const double rho = static_cast<double>(
                  Real(2.0) + static_cast<Real>(0.5 * xc + 0.3 * yc + 0.2 * zc));
              const double vx = static_cast<double>(static_cast<Real>(0.15 * xc - 0.05));
              const double cm = rho * (dx1 * dx1 * dx1) * mass_conv;
              ref_mass[b] += cm;
              ref_metal[b] += 0.02 * cm;
              ref_momx[b] += cm * vx;
              break;
            }
          }
        }
      }
    }

    for (int b = 0; b < 8; ++b) {
      const double denom = std::max(1.0, std::abs(ref_mass[b]));
      check(std::abs(got.mass_msun[b] - ref_mass[b]) / denom < kTol,
            "RadialShell mass_msun matches 2-level AMR analytic reference (1P == 2P == 4P)");
      check(std::abs(got.metal_z2_msun[b] - ref_metal[b]) / std::max(1.0, std::abs(ref_metal[b])) <
                kTol,
            "RadialShell metal_z2_msun matches analytic reference");
      check(std::abs(got.mom_msun_codevel[0][b] - ref_momx[b]) /
                    std::max(1.0, std::abs(ref_momx[b])) <
                kTol,
            "RadialShell momentum matches analytic reference");
    }
  };

  for (std::size_t q = 0; q < reqs.size(); ++q) {
    verify_against_analytic(reqs[q], hists[q]);
  }
}

// ---------------------------------------------------------------------
// Test 3: Protocol 1B - ExecuteMultiGridSinks (Overlapping Floor Clamp)
// ---------------------------------------------------------------------
void test_execute_multigrid_sinks_conservation() {
  TestHierarchy4 h;
  h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/true);

  const double mass_conv =
      (GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0)) / enzo::phys::SolarMass;

  auto sum_global_mesh_mass_and_check_b = [&](double &out_mass_msun, bool check_floor,
                                              Real floor_rho) {
    double local_mass = 0.0;
    for (LevelHierarchyEntry *le = h.levels[0]; le != nullptr; le = le->NextGridThisLevel) {
      grid *gd = le->GridData;
      if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                           gd->GetGridDimension(2)};
      const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                         gd->GetGridStartIndex(2)};
      const int ge[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1), gd->GetGridEndIndex(2)};
      const double vcell = static_cast<double>(gd->GetCellWidth(0, 0)) *
                           static_cast<double>(gd->GetCellWidth(1, 0)) *
                           static_cast<double>(gd->GetCellWidth(2, 0));
      const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      const Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
      const Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
      const Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
      const Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
      const Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
      const Real *bx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield1));
      const Real *by = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield2));
      const Real *bz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield3));
      for (int k = gs[2]; k <= ge[2]; ++k) {
        for (int j = gs[1]; j <= ge[1]; ++j) {
          for (int i = gs[0]; i <= ge[0]; ++i) {
            const std::size_t idx =
                static_cast<std::size_t>(i) +
                static_cast<std::size_t>(dims[0]) *
                    (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
            local_mass += static_cast<double>(rho[idx]) * vcell * mass_conv;
            if (check_floor) {
              check(rho[idx] >= floor_rho * Real(0.999999),
                    "ExecuteMultiGridSinks respected density floor on every cell");
              // Verify magnetic 0.5*B^2 preserved: te == ge + 0.5*v^2 + 0.5*B^2 / rho_new
              const Real ke =
                  Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
              const Real me = Real(0.5) *
                              (bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx]) /
                              rho[idx];
              check(std::abs(static_cast<double>(te[idx] - (ge_f[idx] + ke + me))) < kTol,
                    "ExecuteMultiGridSinks preserved fixed magnetic energy 0.5*B^2");
            }
          }
        }
      }
    }
    out_mass_msun = local_mass;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_mass, &out_mass_msun, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
  };

  double mass_before = 0.0;
  sum_global_mesh_mass_and_check_b(mass_before, false, Real(0.0));

  // Place two heavily overlapping sinks on rank 0 and rank (P-1) near the 4-grid center (0.5, 0.5, 0.5),
  // each requesting 60% of cell mass with rho_floor_override = 1.5 (initial rho ~ 2.5 -> combined
  // 1.2 * 2.5 = 3.0 > 2.5 - 1.5 = 1.0, forcing w_c < 1 fractional clamping!).
  const Real rho_floor = Real(1.5);
  const int rank_b = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;
  std::vector<enzo::particles::SphereSinkRequest> reqs;
  auto make_sink = [&](PINT id, Coord x) {
    enzo::particles::SphereSinkRequest s{};
    s.sink_id = id;
    s.pos[0] = x;
    s.pos[1] = Coord(0.50);
    s.pos[2] = Coord(0.50);
    s.radius = Real(0.16);
    s.drain_fraction = Real(0.60);
    s.max_cell_fraction = Real(0.90);
    s.rho_floor_override = rho_floor;
    s.min_level = 0;
    s.max_level = 0;
    s.include_ghost_zones = false;  // Active zones only for exact global mass conservation check
    s.profile = enzo::particles::SinkDrainProfile::kFractionalOfCellMass;
    s.kinematics = enzo::particles::SinkDrainKinematics::kComovingMomentumTransfer;
    return s;
  };
  if (MyProcessorNumber == 0) {
    reqs.push_back(make_sink(PINT(801), Coord(0.48)));
  }
  if (MyProcessorNumber == rank_b) {
    reqs.push_back(make_sink(PINT(802), Coord(0.52)));
  }

  std::vector<enzo::particles::SphereSinkResult> results;
  check(enzo::particles::ExecuteMultiGridSinks(h.levels, 0, reqs, results, /*overlap_mode=*/0) ==
            SUCCESS,
        "ExecuteMultiGridSinks succeeded");

  double local_drained = 0.0;
  int local_clamped = 0;
  for (const auto &res : results) {
    local_drained += res.drained_mass_msun;
    if (res.any_cell_clamped) {
      local_clamped = 1;
    }
  }
  double total_drained = local_drained;
  int global_clamped = local_clamped;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_drained, &total_drained, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_clamped, &global_clamped, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif

  double mass_after = 0.0;
  sum_global_mesh_mass_and_check_b(mass_after, true, rho_floor);
  const double mesh_lost = mass_before - mass_after;
  check(global_clamped == 1, "Overlapping sinks triggered fractional floor clamping w_c < 1");
  check(total_drained > 0.0 &&
            std::abs(mesh_lost - total_drained) / std::max(1.0, total_drained) < kTol,
        "ExecuteMultiGridSinks conserved exact mass (mesh_lost == sink_gained)");
}

// ---------------------------------------------------------------------
// Test 4: Protocol 2 - ExecuteMultiGridSources (GPU/CPU Kernel Parity)
// ---------------------------------------------------------------------
void test_execute_multigrid_sources_commutativity_and_conservation() {
  auto run_sources_and_collect = [&](bool reverse_order, int overlap_mode, double &out_mass,
                                     double &out_etherm_erg_like, double &out_sample_rho) {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/true);

    enzo::particles::SphereSourceProxyPOD p1{};
    p1.pos[0] = Coord(0.49);
    p1.pos[1] = Coord(0.50);
    p1.pos[2] = Coord(0.50);
    p1.vel[0] = Real(0.25);
    p1.vel[1] = Real(-0.15);
    p1.vel[2] = Real(0.05);
    p1.ejecta_density = 0.80;
    p1.ejecta_metal_density = 0.08;
    p1.ejecta_thermal_energy = 2.50;
    p1.radius = Real(0.15);
    p1.source_id = PINT(901);
    p1.star_type = PopIII;
    p1.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kSupernova);
    p1.min_level = 0;
    p1.max_level = 0;

    enzo::particles::SphereSourceProxyPOD p2 = p1;
    p2.pos[0] = Coord(0.51);
    p2.vel[0] = Real(-0.30);
    p2.vel[1] = Real(0.20);
    p2.ejecta_density = 1.10;
    p2.ejecta_metal_density = 0.11;
    p2.ejecta_thermal_energy = 3.20;
    p2.source_id = PINT(902);

    const int rank_b = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;
    std::vector<enzo::particles::SphereSourceProxyPOD> local_srcs;
    if (!reverse_order) {
      if (MyProcessorNumber == 0) {
        local_srcs.push_back(p1);
      }
      if (MyProcessorNumber == rank_b) {
        local_srcs.push_back(p2);
      }
    } else {
      if (MyProcessorNumber == rank_b) {
        local_srcs.push_back(p2);
      }
      if (MyProcessorNumber == 0) {
        local_srcs.push_back(p1);
      }
    }

    check(
        enzo::particles::ExecuteMultiGridSources(h.levels, 0, local_srcs, overlap_mode) == SUCCESS,
        "ExecuteMultiGridSources succeeded");

    double local_mass = 0.0;
    double local_eth = 0.0;
    double local_sample = 0.0;
    for (LevelHierarchyEntry *le = h.levels[0]; le != nullptr; le = le->NextGridThisLevel) {
      grid *gd = le->GridData;
      if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                           gd->GetGridDimension(2)};
      const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                         gd->GetGridStartIndex(2)};
      const int ge[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1), gd->GetGridEndIndex(2)};
      const double vcell = static_cast<double>(gd->GetCellWidth(0, 0)) *
                           static_cast<double>(gd->GetCellWidth(1, 0)) *
                           static_cast<double>(gd->GetCellWidth(2, 0));
      const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      const Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
      const Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
      const Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
      const Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
      const Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
      const Real *bx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield1));
      const Real *by = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield2));
      const Real *bz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield3));
      for (int k = gs[2]; k <= ge[2]; ++k) {
        for (int j = gs[1]; j <= ge[1]; ++j) {
          for (int i = gs[0]; i <= ge[0]; ++i) {
            const std::size_t idx =
                static_cast<std::size_t>(i) +
                static_cast<std::size_t>(dims[0]) *
                    (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
            local_mass += static_cast<double>(rho[idx]) * vcell;
            local_eth += static_cast<double>(rho[idx] * ge_f[idx]) * vcell;
            const Real ke = Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
            const Real me =
                Real(0.5) * (bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx]) / rho[idx];
            check(std::abs(static_cast<double>(te[idx] - (ge_f[idx] + ke + me))) < kTol,
                  "ExecuteMultiGridSources preserved fixed magnetic energy 0.5*B^2");
            if (gd->GetGridID() == 1 && i == gs[0] + 7 && j == gs[1] + 7 && k == gs[2] + 8) {
              local_sample = static_cast<double>(rho[idx]);
            }
          }
        }
      }
    }
    out_mass = local_mass;
    out_etherm_erg_like = local_eth;
    out_sample_rho = local_sample;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_mass, &out_mass, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&local_eth, &out_etherm_erg_like, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&local_sample, &out_sample_rho, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
  };

  double m_fwd = 0.0, e_fwd = 0.0, s_fwd = 0.0;
  double m_rev = 0.0, e_rev = 0.0, s_rev = 0.0;
  double m_seq = 0.0, e_seq = 0.0, s_seq = 0.0;
  run_sources_and_collect(false, /*overlap_mode=*/0, m_fwd, e_fwd, s_fwd);
  run_sources_and_collect(true, /*overlap_mode=*/0, m_rev, e_rev, s_rev);
  run_sources_and_collect(true, /*overlap_mode=*/1, m_seq, e_seq, s_seq);

  check(std::abs(m_fwd - m_rev) / std::max(1.0, m_fwd) < kTol &&
            std::abs(e_fwd - e_rev) / std::max(1.0, e_fwd) < kTol &&
            std::abs(s_fwd - s_rev) / std::max(1.0, s_fwd) < kTol,
        "StarOverlapMode == 0 is strictly commutative and conserved");
  check(std::abs(m_fwd - m_seq) / std::max(1.0, m_fwd) < kTol,
        "StarOverlapMode == 1 ascending-PINT injects identical total mass");
}

// ---------------------------------------------------------------------
// Test 5: Protocol 3 - MergeClusteredCandidates Across Periodic Seams
// ---------------------------------------------------------------------
void test_merge_clustered_candidates_spatial_hash() {
  TestHierarchy4 h;
  h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/false);

  const int r0 = 0;
  const int r1 = 1 % NumberOfProcessors;
  const int r2 = 2 % NumberOfProcessors;

  // 5A: 3-candidate transitive chain across periodic wrap x = 0.99, 0.01, 0.03 (r_merge = 0.035):
  // dist(0.99, 0.01) = 0.02 < 0.035, dist(0.01, 0.03) = 0.02 < 0.035, dist(0.99, 0.03) = 0.04 > 0.035!
  std::vector<enzo::particles::MergeCandidatePOD> local_cands;
  auto push_cand = [&](int owner, PINT id, Coord x, Real mass, Real vx, int type, bool unborn) {
    if (MyProcessorNumber != owner) {
      return;
    }
    enzo::particles::MergeCandidatePOD c{};
    c.id = id;
    c.pos[0] = x;
    c.pos[1] = Coord(0.50);
    c.pos[2] = Coord(0.50);
    c.vel[0] = vx;
    c.mass = mass;
    c.metallicity = Real(0.01);
    c.search_radius = Real(0.035);
    c.type = type;
    c.level = 0;
    c.home_rank = owner;
    c.is_unborn = unborn ? 1 : 0;
    local_cands.push_back(c);
  };

  push_cand(r0, PINT(1001), Coord(0.99), Real(10.0), Real(1.0), -PopIII, true);
  push_cand(r1, PINT(1002), Coord(0.01), Real(20.0), Real(2.0), -PopIII, true);
  push_cand(r2, PINT(1003), Coord(0.03), Real(30.0), Real(-1.0), -PopIII, true);

  enzo::particles::MergeRuleParams params{};
  params.kind = enzo::particles::MergeRuleKind::kUnbornSameType;
  params.base_merge_radius = Real(0.035);
  params.min_level = 0;
  params.max_level = 0;
  params.periodic_wrap = true;

  std::vector<enzo::particles::MergedSurvivorUpdate> winners;
  std::vector<enzo::particles::MergedLoserOutcome> losers;
  check(enzo::particles::MergeClusteredCandidates(h.levels, local_cands, params, winners, losers) ==
            SUCCESS,
        "MergeClusteredCandidates transitive chain succeeded");

  int local_winners = static_cast<int>(winners.size());
  int local_losers = static_cast<int>(losers.size());
  if (MyProcessorNumber == r0) {
    check(winners.size() == 1 && winners[0].winner_id == PINT(1001),
          "Transitive chain picked lowest-PINT 1001 as deterministic winner");
    if (!winners.empty()) {
      check(std::abs(static_cast<double>(winners[0].mass) - 60.0) < kTol,
            "Transitive chain summed all 3 candidate masses (10 + 20 + 30 = 60)");
      // Momentum-weighted vx = (10*1 + 20*2 + 30*(-1)) / 60 = 20 / 60 = 1/3
      check(std::abs(static_cast<double>(winners[0].vel[0]) - (1.0 / 3.0)) < kTol,
            "Transitive chain conserved momentum across periodic seam");
      // Periodic COM relative to 0.99: (10*0 + 20*0.02 + 30*0.04)/60 = 1.60/60 = 0.0266667 -> 0.0166667
      check(std::abs(static_cast<double>(winners[0].pos[0]) - (0.0166666666666667)) < 1.0e-5,
            "Transitive chain computed periodic minimum-image COM");
    }
  }
  int global_winners = local_winners;
  int global_losers = local_losers;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_winners, &global_winners, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_losers, &global_losers, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(global_winners == 1 && global_losers == 2,
        "Transitive 3-candidate chain produced 1 global winner and 2 global losers");

  // 5B: MBH bound-pair check (bound pair merges, high-velocity unbound pair does NOT merge):
  local_cands.clear();
  winners.clear();
  losers.clear();
  push_cand(r0, PINT(2001), Coord(0.49), Real(100.0), Real(0.01), MBH, false);
  push_cand(r1, PINT(2002), Coord(0.51), Real(100.0), Real(-0.01), MBH, false);  // dv=0.02, bound!
  push_cand(r0, PINT(2003), Coord(0.20), Real(100.0), Real(50.0), MBH, false);
  push_cand(r1, PINT(2004), Coord(0.22), Real(100.0), Real(-50.0), MBH, false);  // dv=100, unbound!

  enzo::particles::MergeRuleParams mbh_params{};
  mbh_params.kind = enzo::particles::MergeRuleKind::kMbhBoundPair;
  mbh_params.base_merge_radius = Real(0.035);
  mbh_params.grav_vcirc_prefactor =
      1.0e-2;  // v_circ^2 = 1e-2 * 100 / 0.02 = 50 -> 0.02^2 < 50 < 100^2
  mbh_params.min_level = 0;
  mbh_params.max_level = 0;
  mbh_params.periodic_wrap = true;

  check(enzo::particles::MergeClusteredCandidates(h.levels, local_cands, mbh_params, winners,
                                                  losers) == SUCCESS,
        "MergeClusteredCandidates MBH bound-pair check succeeded");
  local_winners = static_cast<int>(winners.size());
  local_losers = static_cast<int>(losers.size());
  global_winners = local_winners;
  global_losers = local_losers;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_winners, &global_winners, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_losers, &global_losers, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(global_winners == 1 && global_losers == 1,
        "MBH bound pair merged while unbound pair stayed separate");
}

// ---------------------------------------------------------------------
// Test 6: RankStarTable Lifecycle, 12*tdyn Parity, PISN True Deletion,
//         and PopIIISupernovaMustRefine DeprecationTracker Gate
// ---------------------------------------------------------------------
void test_rank_star_table_lifecycle_and_pisn_deletion() {
  constexpr std::size_t kMaxStarRecordBytes = (sizeof(Coord) > 8) ? 304 : 256;
  check(sizeof(enzo::particles::StarRecordPOD) <= kMaxStarRecordBytes,
        "StarRecordPOD fits compactly within precision budget (vs 1,736 B legacy StarBuffer)");

  // 6A: DeprecationTracker version gating for retired PopIIISupernovaMustRefine:
  {
    enzo::hydro::DeprecationTracker dt_old;
    dt_old.record(enzo::hydro::DeprecatedParamId::kPopIIISupernovaMustRefine);
    dt_old.record(enzo::hydro::DeprecatedParamId::kPopIIISupernovaMustRefineResolution);
    bool threw_26 = false;
    try {
      dt_old.finalize(2.6, false);
    } catch (const EnzoFatalException &) {
      threw_26 = true;
    }
    check(!threw_26, "PopIIISupernovaMustRefine emits non-fatal warning for VersionNumber <= 2.6");

    enzo::hydro::DeprecationTracker dt_new;
    dt_new.record(enzo::hydro::DeprecatedParamId::kPopIIISupernovaMustRefine);
    bool threw_41 = false;
    try {
      dt_new.finalize(4.1, false);
    } catch (const EnzoFatalException &) {
      threw_41 = true;
    }
    check(threw_41, "PopIIISupernovaMustRefine fails cleanly for VersionNumber >= 4.1");
  }

  // 6B: NormalStar 12*tdyn runtime/restart parity + PopII passive demotion + 200 Msun PopIII PISN
  // true deletion into .deleted_particles HDF5!
  TestHierarchy4 h;
  h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/false);
  NumberOfParticleAttributes = 3;
  StarParticleCreation = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  StarParticleFeedback = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  StarParticleRadiativeFeedback = TRUE;
  StarParticleTrueDeletion = TRUE;
  PopIIISupernovaExplosions = TRUE;

  const double mass_conv =
      (GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0)) / enzo::phys::SolarMass;
  const double vcell0 = std::pow(1.0 / 16.0, 3.0);

  // Seed 3 stars on grid 0 (owned by rank 0):
  //   - PINT 3001: radiative NormalStar with BirthTime=0.10, tdyn=0.05 -> active until 0.10 + 12*0.05 = 0.70 > Time(0.50)!
  //   - PINT 3002: expired PopII cluster with BirthTime=0.10, LifeTime=0.20 -> passive demotion at Time=0.50!
  //   - PINT 3003: expired 200 Msun PopIII star with BirthTime=0.10, LifeTime=0.20 -> PISN true deletion at Time=0.50!
  grid *g0 = h.root_entries[0]->GridData;
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    g0->AllocateNewParticles(3);
    g0->SetNumberOfParticles(3);
    const Coord xs[3] = {Coord(0.10), Coord(0.20), Coord(0.30)};
    const int types[3] = {PARTICLE_TYPE_STAR, PARTICLE_TYPE_CLUSTER, PARTICLE_TYPE_SINGLE_STAR};
    const Real masses_msun[3] = {Real(50.0), Real(80.0), Real(200.0)};
    const Real attr1[3] = {Real(0.05), Real(0.20), Real(0.20)};
    for (int i = 0; i < 3; ++i) {
      g0->GetParticlePositionHost(0)[i] = xs[i];
      g0->GetParticlePositionHost(1)[i] = Coord(0.25);
      g0->GetParticlePositionHost(2)[i] = Coord(0.25);
      for (int d = 0; d < 3; ++d) {
        g0->GetParticleVelocityHost(d)[i] = Real(0.0);
      }
      g0->GetParticleMassHost()[i] = static_cast<Real>(masses_msun[i] / (mass_conv * vcell0));
      g0->GetParticleNumberHost()[i] = PINT(3001 + i);
      g0->GetParticleTypeHost()[i] = types[i];
      g0->GetParticleAttributeHost(0)[i] = Real(0.10);
      g0->GetParticleAttributeHost(1)[i] = attr1[i];
      g0->GetParticleAttributeHost(2)[i] = Real(0.01);
    }
  }
  NumberOfStarParticles = 3;
  NumberOfOtherParticles = 0;
  G_TotalNumberOfStars = 3;
  h.meta.NumberOfParticles = 3;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &star_table = enzo::particles::RankStarTable::instance();
  store.shutdown();
  star_table.clear();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(h.levels, 0);

  // Checkpoint-restart enrollment:
  check(star_table.rebuild_from_restart(h.levels) == SUCCESS, "rebuild_from_restart succeeded");
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    // At Time=0.50: 3001 is alive (0.10 + 12*0.05 = 0.70 > 0.50!), while 3002 & 3003 are at t=0.50 > 0.30.
    // Verify 3001 was enrolled with LifeTime == 0.60 (12 * tdyn), AND mirroring back preserves attr[1] == 0.05!
    const int idx_norm = star_table.find_index_by_id(PINT(3001));
    check(idx_norm >= 0, "Radiative NormalStar at 8*tdyn (< 12*tdyn) enrolled on restart");
    if (idx_norm >= 0) {
      check(std::abs(static_cast<double>(star_table.records()[idx_norm].lifetime) - 0.60) < 1.0e-5,
            "NormalStar StarRecordPOD::lifetime holds 12 * tdyn");
    }
    star_table.mirror_dirty_to_particle_store(/*force_all=*/true);
    store.require_level_on_host(0, enzo::target::AccessMode::kReadOnly);
    check(std::abs(static_cast<double>(g0->GetParticleAttributeAt(1, 0)) - 0.05) < 1.0e-6,
          "mirror_dirty_to_particle_store preserved ParticleAttribute[1] == 1*tdyn");

    // Now enroll 3002 (expired PopII) and 3003 (expired 200 Msun PopIII PISN) as active stars hitting
    // their endpoint during runtime evolution:
    const Coord p2[3] = {Coord(0.20), Coord(0.25), Coord(0.25)};
    const Coord p3[3] = {Coord(0.30), Coord(0.25), Coord(0.25)};
    const Real z3[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Star s2, s3;
    s2.LoadFromPODFields(g0, PINT(3002), PopII, 0, 0, g0->GetGridID(), p2, z3, z3, z3, Real(80.0),
                         Real(80.0), Real(0.0), Real(0.0), Real(0.10), Real(0.20), Real(0.01),
                         Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    s3.LoadFromPODFields(g0, PINT(3003), PopIII, /*fb_flag=*/DEATH, 0, g0->GetGridID(), p3, z3, z3,
                         z3, Real(200.0), Real(200.0), Real(0.0), Real(0.0), Real(0.10), Real(0.20),
                         Real(0.0), Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    star_table.upsert_from_star(s2);
    star_table.upsert_from_star(s3);
  }
  star_table.rebuild_csr_partition(h.levels);

  check(StarParticleDeath(h.levels, &h.meta) == SUCCESS, "StarParticleDeath succeeded");

  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    // 3001 stays active in RankStarTable; 3002 demoted passively; 3003 truly deleted!
    check(star_table.num_local_stars() == 1 && star_table.find_index_by_id(PINT(3001)) >= 0,
          "Only active NormalStar 3001 remains in RankStarTable after death pass");
    check(g0->ReturnNumberOfParticles() == 2,
          "Backing particle count is 2 (3001 live + 3002 passive remnant; 3003 truly deleted)");
    bool saw_3001 = false, saw_3002 = false, saw_3003 = false;
    for (int i = 0; i < g0->ReturnNumberOfParticles(); ++i) {
      const PINT pid = g0->GetParticleNumberAt(i);
      if (pid == PINT(3001))
        saw_3001 = true;
      if (pid == PINT(3002))
        saw_3002 = true;
      if (pid == PINT(3003))
        saw_3003 = true;
      check(g0->GetParticleMassHost()[i] > Real(1.0e-10),
            "Zero tiny_number zombie particles in RankParticleStore");
    }
    check(saw_3001 && saw_3002 && !saw_3003,
          "PopII remnant 3002 retained passively while 200 Msun PISN 3003 was compacted out");
  }
  check(NumberOfStarParticles == 2 && h.meta.NumberOfParticles == 2,
        "Global NumberOfStarParticles decremented atomically across all ranks");

  // Verify <base>.deleted_particles HDF5 archive recorded exact 200.0 Msun pre-explosion mass!
  char base_path[256];
  std::snprintf(base_path, sizeof(base_path), "/tmp/enzo_pr10d_pisn_%d",
                static_cast<int>(getpid()));
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(base_path, sizeof(base_path), MPI_CHAR, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  check(store.write_and_clear_deleted_particles(base_path, h.meta) == SUCCESS,
        "write_and_clear_deleted_particles succeeded");

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const std::string h5_path = std::string(base_path) + ".deleted_particles";
    const hid_t fid = H5Fopen(h5_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    check(fid >= 0, "Opened .deleted_particles HDF5 file on root");
    if (fid >= 0) {
      PINT del_id = -1;
      Real del_msun = Real(0.0);
      const hid_t d_id = H5Dopen2(fid, "particle_index", H5P_DEFAULT);
      const hid_t d_ms = H5Dopen2(fid, "stellar_mass_msun", H5P_DEFAULT);
      check(d_id >= 0 && d_ms >= 0, "Found particle_index and stellar_mass_msun datasets");
      if (d_id >= 0) {
        H5Dread(d_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, &del_id);
        H5Dclose(d_id);
      }
      if (d_ms >= 0) {
        H5Dread(d_ms, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, &del_msun);
        H5Dclose(d_ms);
      }
      H5Fclose(fid);
      check(del_id == PINT(3003), "Deleted ledger recorded PISN PINT 3003");
      check(std::abs(static_cast<double>(del_msun) - 200.0) < 1.0e-3,
            "Deleted ledger recorded true pre-explosion 200.0 Msun (never tiny_number)");
      std::remove(h5_path.c_str());
    }
  }

  star_table.clear();
  store.shutdown();
}

// ---------------------------------------------------------------------
// Test 7: Code-Review Critique Regressions (C-1, C-2, C-3, C-4, C-5)
// ---------------------------------------------------------------------
void test_critique_regressions_c1_to_c5() {
  // C-5: Full Coord/FLOAT precision round-trip for BirthTime (no float truncation under FP32).
  if constexpr (sizeof(Coord) >= 8) {
    auto &st_tbl = enzo::particles::RankStarTable::instance();
    st_tbl.clear();
    const Coord p0[3] = {Coord(0.25), Coord(0.25), Coord(0.25)};
    const Real z3[3] = {Real(0.0), Real(0.0), Real(0.0)};
    const Coord exact_bt = static_cast<Coord>(1.0) + static_cast<Coord>(1.25e-11);
    Star s_in, s_out;
    s_in.LoadFromPODFields(nullptr, PINT(9901), PopIII, 0, 0, 1, p0, z3, z3, z3, Real(40.0),
                           Real(40.0), Real(0.0), Real(0.0), exact_bt, Real(1.0), Real(0.0),
                           Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    const auto rec = st_tbl.make_record_from_star(s_in, 0, nullptr);
    st_tbl.populate_star_from_record_pod(rec, nullptr, nullptr, s_out);
    check(std::abs(static_cast<double>(s_out.ReturnBirthTime() - exact_bt)) < 1.0e-15,
          "C-5: Star::BirthTime preserves full Coord precision without float truncation");
  }

  // C-2: Multi-rank kSinkSmallToBigAndFof halo small-sink symmetry (1P == 2P == 4P):
  // Grid 0 (rank 0) owns [0.0, 0.5], Grid 1 (rank 1 % P) owns [0.5, 1.0], r_merge = 0.05.
  // Big sink B1 (x = 0.445, rank 0) is > 0.05 from x = 0.50 (not in rank 1's halo).
  // Small sink S (x = 0.480, rank 0) is closer to B1 (0.035) than B2 (x = 0.520, rank 1%P, 0.040).
  // B1 and B2 must NEVER be unioned together!
  {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/false);
    const int r0 = 0;
    const int r1 = 1 % NumberOfProcessors;
    std::vector<enzo::particles::MergeCandidatePOD> cands;
    auto push_sink = [&](int owner, PINT id, Coord x, Real mass) {
      if (MyProcessorNumber != owner) {
        return;
      }
      enzo::particles::MergeCandidatePOD c{};
      c.id = id;
      c.pos[0] = x;
      c.pos[1] = Coord(0.25);
      c.pos[2] = Coord(0.25);
      c.mass = mass;
      c.search_radius = Real(0.05);
      c.type = PARTICLE_TYPE_MUST_REFINE;
      c.level = 0;
      c.home_rank = owner;
      cands.push_back(c);
    };
    push_sink(r0, PINT(4101), Coord(0.445), Real(100.0));  // B1 (> m_thresh=50)
    push_sink(r0, PINT(4102), Coord(0.480), Real(10.0));   // S (<= m_thresh=50, attaches to B1)
    push_sink(r1, PINT(4103), Coord(0.520), Real(200.0));  // B2 (> m_thresh=50, stays untouched!)

    enzo::particles::MergeRuleParams sp{};
    sp.kind = enzo::particles::MergeRuleKind::kSinkSmallToBigAndFof;
    sp.base_merge_radius = Real(0.05);
    sp.sink_merge_mass_threshold = Real(50.0);
    sp.min_level = 0;
    sp.max_level = 0;
    sp.periodic_wrap = true;

    std::vector<enzo::particles::MergedSurvivorUpdate> win;
    std::vector<enzo::particles::MergedLoserOutcome> los;
    check(enzo::particles::MergeClusteredCandidates(h.levels, cands, sp, win, los) == SUCCESS,
          "C-2: kSinkSmallToBigAndFof succeeded");
    int loc_w = static_cast<int>(win.size());
    int loc_l = static_cast<int>(los.size());
    if (MyProcessorNumber == r0) {
      check(win.size() == 1 && win[0].winner_id == PINT(4101) &&
                std::abs(static_cast<double>(win[0].mass) - 110.0) < kTol,
            "C-2: S attached exclusively to closer B1 (mass 100+10=110; B2 never merged)");
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &loc_w, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &loc_l, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    check(loc_w == 1 && loc_l == 1,
          "C-2: Exactly 1 winner (B1) and 1 loser (S) globally; B2 untouched across 1P/2P/4P");
  }

  // C-1, C-3, & C-4:
  //   - C-3: Unborn -PopIII candidate drifts in RankParticleStore -> discover_and_sync_local +
  //          StarParticleInitialize (with RadiativeTransfer = FALSE, C-1 asymmetric rank test!)
  //          preserves evolved (pos, vel) without overwriting back to birth coordinates!
  //   - C-4: Bound MBH pair across Grid 0 (rank 0, x=0.49, 10 Msun, PINT 5101) and Grid 1
  //          (rank 1%P, x=0.52, 90 Msun, PINT 5102) merges to COM x=0.517 inside Grid 1 and
  //          migrates winner PINT 5101 onto Grid 1 / rank (1%P)!
  {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/false);
    NumberOfParticleAttributes = 3;
    StarParticleCreation = (1 << POP3_STAR) | (1 << MBH_PARTICLE);
    StarParticleFeedback = (1 << POP3_STAR) | (1 << MBH_PARTICLE);
    RadiativeTransfer = FALSE;
    RadiativeTransferFLD = FALSE;
    PopIIIInitialMassFunction = FALSE;
    MBHCombineRadius = Real(50.0);  // generous merge radius
    h.meta.FirstTimestepAfterRestart = FALSE;

    const double mass_conv =
        (GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0)) / enzo::phys::SolarMass;
    const double vcell0 = std::pow(1.0 / 16.0, 3.0);

    grid *g0 = h.root_entries[0]->GridData;
    grid *g1 = h.root_entries[1]->GridData;
    if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
      g0->AllocateNewParticles(2);
      g0->SetNumberOfParticles(2);
      // Particle 0: unborn -PopIII born at x=0.10, later drifted to x=0.18:
      g0->GetParticlePositionHost(0)[0] = Coord(0.10);
      g0->GetParticlePositionHost(1)[0] = Coord(0.25);
      g0->GetParticlePositionHost(2)[0] = Coord(0.25);
      g0->GetParticleVelocityHost(0)[0] = Real(0.25);
      g0->GetParticleVelocityHost(1)[0] = Real(0.0);
      g0->GetParticleVelocityHost(2)[0] = Real(0.0);
      g0->GetParticleMassHost()[0] = static_cast<Real>(30.0 / (mass_conv * vcell0));
      g0->GetParticleNumberHost()[0] = PINT(5100);
      g0->GetParticleTypeHost()[0] = -PARTICLE_TYPE_SINGLE_STAR;
      g0->GetParticleAttributeHost(0)[0] = Real(0.10);
      g0->GetParticleAttributeHost(1)[0] = Real(0.50);
      g0->GetParticleAttributeHost(2)[0] = Real(0.0);
      // Particle 1: light MBH at x=0.49 (PINT 5101, 10 Msun):
      g0->GetParticlePositionHost(0)[1] = Coord(0.49);
      g0->GetParticlePositionHost(1)[1] = Coord(0.25);
      g0->GetParticlePositionHost(2)[1] = Coord(0.25);
      g0->GetParticleVelocityHost(0)[1] = Real(0.0);
      g0->GetParticleVelocityHost(1)[1] = Real(0.0);
      g0->GetParticleVelocityHost(2)[1] = Real(0.0);
      g0->GetParticleMassHost()[1] = static_cast<Real>(10.0 / (mass_conv * vcell0));
      g0->GetParticleNumberHost()[1] = PINT(5101);
      g0->GetParticleTypeHost()[1] = PARTICLE_TYPE_MBH;
      g0->GetParticleAttributeHost(0)[1] = Real(0.10);
      g0->GetParticleAttributeHost(1)[1] = Real(10.0);
      g0->GetParticleAttributeHost(2)[1] = Real(0.0);
      g0->MarkNewStarScanDirty();
    }
    if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
      g1->AllocateNewParticles(1);
      g1->SetNumberOfParticles(1);
      // Heavy MBH at x=0.52 (PINT 5102, 90 Msun -> COM = 0.517 inside Grid 1!):
      g1->GetParticlePositionHost(0)[0] = Coord(0.52);
      g1->GetParticlePositionHost(1)[0] = Coord(0.25);
      g1->GetParticlePositionHost(2)[0] = Coord(0.25);
      g1->GetParticleVelocityHost(0)[0] = Real(0.0);
      g1->GetParticleVelocityHost(1)[0] = Real(0.0);
      g1->GetParticleVelocityHost(2)[0] = Real(0.0);
      g1->GetParticleMassHost()[0] = static_cast<Real>(90.0 / (mass_conv * vcell0));
      g1->GetParticleNumberHost()[0] = PINT(5102);
      g1->GetParticleTypeHost()[0] = PARTICLE_TYPE_MBH;
      g1->GetParticleAttributeHost(0)[0] = Real(0.10);
      g1->GetParticleAttributeHost(1)[0] = Real(10.0);
      g1->GetParticleAttributeHost(2)[0] = Real(0.0);
      g1->MarkNewStarScanDirty();
    }
    NumberOfStarParticles = 3;
    NumberOfOtherParticles = 0;
    NextParticleID = 5103;
    h.meta.NumberOfParticles = 3;

    auto &store = enzo::particles::RankParticleStore::instance();
    auto &star_table = enzo::particles::RankStarTable::instance();
    store.shutdown();
    star_table.clear();
    store.initialize(3, NumberOfParticleAttributes);
    store.ingest_hierarchy(h.levels, 0);

    // Discover initial records at x=0.10, then simulate KDK drift of unborn 5100 to x=0.18, vx=0.40:
    check(star_table.discover_and_sync_local(h.levels, 0) == SUCCESS,
          "Initial discover_and_sync_local succeeded");
    if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
      store.require_level_on_host(0, enzo::target::AccessMode::kReadWrite);
      const int slot_5100 = store.find_special_slot(PINT(5100));
      check(slot_5100 >= 0, "Unborn 5100 registered in special_id_to_slot");
      if (slot_5100 >= 0) {
        store.host_view().pos[0][slot_5100] = Coord(0.18);
        store.host_view().vel[0][slot_5100] = Real(0.40);
      }
    }

    // Run StarParticleInitialize across all ranks with RadiativeTransfer=FALSE (ranks 2 & 3 own 0
    // stars at 4P, directly testing C-1 deadlock freedom, C-3 unborn drift preservation, and C-4
    // cross-rank MBH COM migration!).
    HierarchyEntry *grid_arr[4] = {h.root_entries[0], h.root_entries[1], h.root_entries[2],
                                   h.root_entries[3]};
    int prev_star_cnt[4] = {0, 0, 0, 0};
    check(StarParticleInitialize(grid_arr, &h.meta, 4, h.levels, 0, prev_star_cnt) == SUCCESS,
          "C-1: StarParticleInitialize completed deadlock-free with asymmetric rank star counts");
    check(G_TotalNumberOfStars == 2,
          "C-1: G_TotalNumberOfStars refreshed to 2 after MBH pair merged");

    if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
      store.require_level_on_host(0, enzo::target::AccessMode::kReadOnly);
      const int slot_5100 = store.find_special_slot(PINT(5100));
      check(slot_5100 >= 0 &&
                std::abs(static_cast<double>(store.host_view().pos[0][slot_5100]) - 0.18) < 1e-6 &&
                std::abs(static_cast<double>(store.host_view().vel[0][slot_5100]) - 0.40) < 1e-5,
            "C-3: Unborn -PopIII preserved KDK-evolved (pos, vel) across SetFeedbackFlag mirror");
    }
    if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
      const int idx_mbh = star_table.find_index_by_id(PINT(5101));
      check(idx_mbh >= 0 && star_table.records()[idx_mbh].grid_id == g1->GetGridID(),
            "C-4: Merged MBH winner 5101 migrated onto Grid 1 after COM shift across boundary");
    }

    MBHCombineRadius = Real(-1.0);
    star_table.clear();
    store.shutdown();
  }
}

// ---------------------------------------------------------------------
// Test 8: Discrete SN, CONT_SN, & MBH_THERMAL Conservation on 2-Level AMR
// ---------------------------------------------------------------------
void test_discrete_sn_and_mbh_conservation_2level_amr() {
  TestHierarchy4 h;
  h.build(/*with_subgrid=*/true, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

  auto measure_leaf_totals = [&](double &tot_mass, double &tot_eth, double &tot_z2, double &tot_z3,
                                 double &tot_mbhc, bool check_b2) {
    double loc[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *gd = le->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        const bool has_child = (le->GridHierarchyEntry != nullptr &&
                                le->GridHierarchyEntry->NextGridNextLevel != nullptr);
        if (has_child) {
          gd->ZeroSolutionUnderSubgrid(nullptr, ZERO_UNDER_SUBGRID_FIELD);
          for (HierarchyEntry *sg = le->GridHierarchyEntry->NextGridNextLevel; sg != nullptr;
               sg = sg->NextGridThisLevel) {
            gd->ZeroSolutionUnderSubgrid(sg->GridData, ZERO_UNDER_SUBGRID_FIELD);
          }
        }
        gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int nbf = gd->ReturnNumberOfBaryonFields();
        const Real *f_under = has_child ? gd->AccessBaryonField(nbf) : nullptr;
        const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                             gd->GetGridDimension(2)};
        const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                           gd->GetGridStartIndex(2)};
        const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                             gd->GetGridEndIndex(2)};
        const double vcell = static_cast<double>(gd->GetCellWidth(0, 0)) *
                             static_cast<double>(gd->GetCellWidth(1, 0)) *
                             static_cast<double>(gd->GetCellWidth(2, 0));
        const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        const Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
        const Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
        const Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
        const Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
        const Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
        const Real *bx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield1));
        const Real *by = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield2));
        const Real *bz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield3));
        const Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
        const Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
        const Real *mbh = gd->AccessBaryonField(gd->FindBaryonFieldIndex(MBHColour));

        for (int k = gs[2]; k <= ge_i[2]; ++k) {
          for (int j = gs[1]; j <= ge_i[1]; ++j) {
            for (int i = gs[0]; i <= ge_i[0]; ++i) {
              const std::size_t idx =
                  static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(dims[0]) *
                      (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
              if (f_under != nullptr && f_under[idx] != Real(0)) {
                continue;
              }
              loc[0] += static_cast<double>(rho[idx]) * vcell;
              loc[1] += static_cast<double>(rho[idx]) * static_cast<double>(ge_f[idx]) * vcell;
              loc[2] += static_cast<double>(z2[idx]) * vcell;
              loc[3] += static_cast<double>(z3[idx]) * vcell;
              loc[4] += static_cast<double>(mbh[idx]) * vcell;
              if (check_b2) {
                const Real ke =
                    Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
                const Real me = Real(0.5) *
                                (bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx]) /
                                rho[idx];
                check(std::abs(static_cast<double>(te[idx] - (ge_f[idx] + ke + me))) < kTol,
                      "Test8: Fixed magnetic 0.5*B^2 preserved on every 2-level AMR cell");
              }
            }
          }
        }
        if (has_child) {
          gd->FreeBaryonFieldSlot(nbf);
        }
      }
    }
    double glb[5] = {loc[0], loc[1], loc[2], loc[3], loc[4]};
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(loc, glb, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    tot_mass = glb[0];
    tot_eth = glb[1];
    tot_z2 = glb[2];
    tot_z3 = glb[3];
    tot_mbhc = glb[4];
  };

  // Lower initial internal energy so injected thermal energy stays safely below MAX_TEMPERATURE=1e8 K
  // (in TestHierarchy4 units, TemperatureUnits ~ 1.158e8 K => max_ge ~ 2.16).
  for (int l = 0; l <= 1; ++l) {
    for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
      grid *gd = le->GridData;
      if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                           gd->GetGridDimension(2)};
      const int ntot = dims[0] * dims[1] * dims[2];
      Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
      Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
      Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
      Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
      Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
      Real *bx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield1));
      Real *by = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield2));
      Real *bz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield3));
      for (int idx = 0; idx < ntot; ++idx) {
        const Real ge_val = Real(0.05);
        const Real ke = Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
        const Real me =
            Real(0.5) * (bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx]) / rho[idx];
        ge_f[idx] = ge_val;
        te[idx] = ge_val + ke + me;
      }
    }
  }

  double m0 = 0.0, e0 = 0.0, z2_0 = 0.0, z3_0 = 0.0, mbh0 = 0.0;
  measure_leaf_totals(m0, e0, z2_0, z3_0, mbh0, false);

  // R = 2.2 * dx_0 straddling coarse/fine AMR boundary [0.125,0.375]^2 x [0.25,0.50] & rank seams
  const Real rad = Real(2.2) * Real(1.0 / 16.0);
  const double v0 = (4.0 * pi / 3.0) * std::pow(static_cast<double>(rad), 3.0);

  enzo::particles::SphereSourceProxyPOD p_pop3{};
  p_pop3.pos[0] = Coord(0.36);
  p_pop3.pos[1] = Coord(0.36);
  p_pop3.pos[2] = Coord(0.38);
  p_pop3.radius = rad;
  p_pop3.ejecta_density = 0.60;
  p_pop3.ejecta_metal_density = 0.12;
  p_pop3.ejecta_thermal_energy = 0.50;
  p_pop3.source_id = PINT(7001);
  p_pop3.star_type = PopIII;
  p_pop3.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kSupernova);
  p_pop3.min_level = 0;
  p_pop3.max_level = 1;

  enzo::particles::SphereSourceProxyPOD p_pop2{};
  p_pop2.pos[0] = Coord(0.39);
  p_pop2.pos[1] = Coord(0.35);
  p_pop2.pos[2] = Coord(0.37);
  p_pop2.radius = rad;
  p_pop2.ejecta_density = 0.85;
  p_pop2.ejecta_metal_density = 0.17;
  p_pop2.ejecta_thermal_energy = 0.40;
  p_pop2.source_id = PINT(7002);
  p_pop2.star_type = PopII;
  p_pop2.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kSupernova);
  p_pop2.min_level = 0;
  p_pop2.max_level = 1;

  enzo::particles::SphereSourceProxyPOD p_mbh{};
  p_mbh.pos[0] = Coord(0.37);
  p_mbh.pos[1] = Coord(0.39);
  p_mbh.pos[2] = Coord(0.36);
  p_mbh.radius = rad;
  p_mbh.ejecta_density = 0.40;
  p_mbh.ejecta_metal_density = 0.04;
  p_mbh.ejecta_thermal_energy = 0.35;
  p_mbh.source_id = PINT(7003);
  p_mbh.star_type = MBH;
  p_mbh.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kMbhThermal);
  p_mbh.min_level = 0;
  p_mbh.max_level = 1;

  std::vector<enzo::particles::SphereSourceProxyPOD> srcs;
  if (MyProcessorNumber == 0) {
    srcs.push_back(p_pop3);
  }
  if (MyProcessorNumber == (1 % NumberOfProcessors)) {
    srcs.push_back(p_pop2);
  }
  if (MyProcessorNumber == ((NumberOfProcessors - 1) % NumberOfProcessors)) {
    srcs.push_back(p_mbh);
  }

  check(enzo::particles::ExecuteMultiGridSources(h.levels, 0, srcs, /*overlap_mode=*/0) == SUCCESS,
        "Test8: ExecuteMultiGridSources succeeded on 2-level AMR");

  double m1 = 0.0, e1 = 0.0, z2_1 = 0.0, z3_1 = 0.0, mbh1 = 0.0;
  measure_leaf_totals(m1, e1, z2_1, z3_1, mbh1, true);

  const double dm_exp = v0 * (0.60 + 0.85 + 0.40);
  const double de_exp = v0 * (0.60 * 0.50 + 0.85 * 0.40 + 0.35);
  const double dz2_exp =
      v0 * (0.17 + 0.04);  // PopII + MBH -> Metallicity (even though SNColourNum > Metal2Num!)
  const double dz3_exp = v0 * 0.12;   // PopIII -> SNColour exclusively
  const double dmbh_exp = v0 * 0.40;  // MBHColour conservation under multi-proxy overlap_mode == 0

  check(std::abs((m1 - m0) - dm_exp) / dm_exp < kTol,
        "Test8: Exact discrete 2-level AMR gas mass conservation for SN + CONT_SN + MBH_THERMAL");
  check(
      std::abs((e1 - e0) - de_exp) / de_exp < kTol,
      "Test8: Exact discrete 2-level AMR thermal energy conservation (no 43% ramp*0.578704 loss)");
  check(std::abs((z2_1 - z2_0) - dz2_exp) / dz2_exp < kTol,
        "Test8: PopII + MBH metals routed strictly to Metallicity despite SNColourNum > Metal2Num");
  check(std::abs((z3_1 - z3_0) - dz3_exp) / dz3_exp < kTol,
        "Test8: PopIII metals routed strictly to SNColour with exact discrete conservation");
  check(std::abs((mbh1 - mbh0) - dmbh_exp) / dmbh_exp < kTol,
        "Test8: MBHColour conserved under multi-proxy StarOverlapMode == 0");
}

// ---------------------------------------------------------------------
// Test 9: Inhomogeneous FORMATION Baryon & Dual-Metal Conservation
// ---------------------------------------------------------------------
void test_formation_inhomogeneous_mass_and_dual_metal_conservation() {
  TestHierarchy4 h;
  h.build(/*with_subgrid=*/true, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

  // Realistic 50 pc star-forming minihalo patch units so PopIIIStarMass <= 500 Msun (250 Msun)
  // and StarClusterMinimumMass (300 Msun) operate at physical cell masses (~45 * rho_code Msun).
  GlobalDensityUnits = 1.0e-22;
  GlobalLengthUnits = 1.54283879e20;  // 50 pc (dx_0 = 3.125 pc, dx_1 = 1.5625 pc)
  GlobalTimeUnits = 3.15576e12;       // 0.1 Myr
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
  h.meta.FirstTimestepAfterRestart = FALSE;
  for (int d = 0; d < 3; ++d) {
    TopGridDx[d] = Coord(1.0 / 16.0);
  }

  // Set cold, strongly inhomogeneous density and spatially correlated Z2/Z3 gradients so
  // volume-weighted <Z>_V != mass-weighted <Z>_M across both formation spheres!
  for (int l = 0; l <= 1; ++l) {
    for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
      grid *gd = le->GridData;
      if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                           gd->GetGridDimension(2)};
      const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                         gd->GetGridStartIndex(2)};
      Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
      Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
      Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
      Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
      Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
      Real *bx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield1));
      Real *by = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield2));
      Real *bz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield3));
      Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
      Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
      for (int k = 0; k < dims[2]; ++k) {
        const double zc = static_cast<double>(gd->GetGridLeftEdge(2) +
                                              (static_cast<Coord>(k - gs[2]) + Coord(0.5)) *
                                                  gd->GetCellWidth(2, 0));
        for (int j = 0; j < dims[1]; ++j) {
          const double yc = static_cast<double>(gd->GetGridLeftEdge(1) +
                                                (static_cast<Coord>(j - gs[1]) + Coord(0.5)) *
                                                    gd->GetCellWidth(1, 0));
          for (int i = 0; i < dims[0]; ++i) {
            const double xc = static_cast<double>(gd->GetGridLeftEdge(0) +
                                                  (static_cast<Coord>(i - gs[0]) + Coord(0.5)) *
                                                      gd->GetCellWidth(0, 0));
            const std::size_t idx =
                static_cast<std::size_t>(i) +
                static_cast<std::size_t>(dims[0]) *
                    (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
            // Peak density near both star sites (0.40625,0.28125,0.34375) and (0.78125,0.78125,0.53125)
            const double d1_sq = (xc - 0.40625) * (xc - 0.40625) + (yc - 0.28125) * (yc - 0.28125) +
                                 (zc - 0.34375) * (zc - 0.34375);
            const double d2_sq = (xc - 0.78125) * (xc - 0.78125) + (yc - 0.78125) * (yc - 0.78125) +
                                 (zc - 0.53125) * (zc - 0.53125);
            const Real d_val = static_cast<Real>(1.0 + 2.0 * std::exp(-d1_sq / 0.008) +
                                                 18.0 * std::exp(-d2_sq / 0.006));
            const Real ge_val = Real(1.0e-5);  // ~115 K cold gas (< 1e4 K)
            rho[idx] = d_val;
            ge_f[idx] = ge_val;
            const Real ke = Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
            const Real me =
                Real(0.5) * (bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx]) / d_val;
            te[idx] = ge_val + ke + me;
            // Correlated inhomogeneous metallicities: dense core enriched differently from envelope
            const Real z2_frac =
                static_cast<Real>(0.005 + 0.04 * std::exp(-d2_sq / 0.01) + 0.02 * xc);
            const Real z3_frac =
                static_cast<Real>(0.002 + 0.03 * std::exp(-d1_sq / 0.01) + 0.015 * yc);
            z2[idx] = z2_frac * d_val;
            z3[idx] = z3_frac * d_val;
          }
        }
      }
    }
  }

  const double mass_u_msun =
      GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0) / enzo::phys::SolarMass;
  const double vcell0 = std::pow(1.0 / 16.0, 3.0);

  auto sum_leaf_gas_msun = [&](double &gas_m, double &gas_z2, double &gas_z3) {
    double loc[3] = {0.0, 0.0, 0.0};
    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *gd = le->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        const bool has_child = (le->GridHierarchyEntry != nullptr &&
                                le->GridHierarchyEntry->NextGridNextLevel != nullptr);
        if (has_child) {
          gd->ZeroSolutionUnderSubgrid(nullptr, ZERO_UNDER_SUBGRID_FIELD);
          for (HierarchyEntry *sg = le->GridHierarchyEntry->NextGridNextLevel; sg != nullptr;
               sg = sg->NextGridThisLevel) {
            gd->ZeroSolutionUnderSubgrid(sg->GridData, ZERO_UNDER_SUBGRID_FIELD);
          }
        }
        gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int nbf = gd->ReturnNumberOfBaryonFields();
        const Real *f_under = has_child ? gd->AccessBaryonField(nbf) : nullptr;
        const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                             gd->GetGridDimension(2)};
        const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                           gd->GetGridStartIndex(2)};
        const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                             gd->GetGridEndIndex(2)};
        const double vcell = static_cast<double>(gd->GetCellWidth(0, 0)) *
                             static_cast<double>(gd->GetCellWidth(1, 0)) *
                             static_cast<double>(gd->GetCellWidth(2, 0));
        const double mconv = vcell * mass_u_msun;
        const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        const Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
        const Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
        for (int k = gs[2]; k <= ge_i[2]; ++k) {
          for (int j = gs[1]; j <= ge_i[1]; ++j) {
            for (int i = gs[0]; i <= ge_i[0]; ++i) {
              const std::size_t idx =
                  static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(dims[0]) *
                      (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
              if (f_under != nullptr && f_under[idx] != Real(0)) {
                continue;
              }
              loc[0] += static_cast<double>(rho[idx]) * mconv;
              loc[1] += static_cast<double>(z2[idx]) * mconv;
              loc[2] += static_cast<double>(z3[idx]) * mconv;
            }
          }
        }
        if (has_child) {
          gd->FreeBaryonFieldSlot(nbf);
        }
      }
    }
    double glb[3] = {loc[0], loc[1], loc[2]};
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(loc, glb, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    gas_m = glb[0];
    gas_z2 = glb[1];
    gas_z3 = glb[2];
  };

  StarParticleCreation = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  StarParticleFeedback = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  PopIIIInitialMassFunction = FALSE;
  PopIIIStarMass = Real(250.0);               // <= 500 Msun physical Pop III mass
  StarClusterMinDynamicalTime = Real(3.8e6);  // 3.8 Myr (t_ff(bg) ~ 6.66 Myr)
  StarClusterFormEfficiency = Real(0.25);
  StarClusterMinimumMass = Real(300.0);
  StarClusterCombineRadius = Real(-1.0);
  NumberOfParticleAttributes = 3;
  RadiativeTransfer = FALSE;

  const double m_init_p3 = 5.0;
  const double z_init_p3 = 0.01;
  const double m_init_p2 = 20.0;
  const double z_init_p2 = 0.02;

  grid *g0 = h.root_entries[0]->GridData;
  grid *g3 = h.root_entries[3]->GridData;
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    g0->AllocateNewParticles(1);
    g0->SetNumberOfParticles(1);
    // Exact root cell center adjacent to subgrid [0.125,0.375]^2 x [0.25,0.50]
    g0->GetParticlePositionHost(0)[0] = Coord(0.40625);
    g0->GetParticlePositionHost(1)[0] = Coord(0.28125);
    g0->GetParticlePositionHost(2)[0] = Coord(0.34375);
    g0->GetParticleVelocityHost(0)[0] = Real(0.0);
    g0->GetParticleVelocityHost(1)[0] = Real(0.0);
    g0->GetParticleVelocityHost(2)[0] = Real(0.0);
    g0->GetParticleMassHost()[0] = static_cast<Real>(m_init_p3 / (mass_u_msun * vcell0));
    g0->GetParticleNumberHost()[0] = PINT(6101);
    g0->GetParticleTypeHost()[0] = -PARTICLE_TYPE_SINGLE_STAR;
    g0->GetParticleAttributeHost(0)[0] = Real(0.10);
    g0->GetParticleAttributeHost(1)[0] = Real(10.0);
    g0->GetParticleAttributeHost(2)[0] = static_cast<Real>(z_init_p3);
    g0->MarkNewStarScanDirty();
  }
  if (g3->ReturnProcessorNumber() == MyProcessorNumber) {
    g3->AllocateNewParticles(1);
    g3->SetNumberOfParticles(1);
    // Exact root cell center on quadrant 3 (disjoint from PopIII sphere)
    g3->GetParticlePositionHost(0)[0] = Coord(0.78125);
    g3->GetParticlePositionHost(1)[0] = Coord(0.78125);
    g3->GetParticlePositionHost(2)[0] = Coord(0.53125);
    g3->GetParticleVelocityHost(0)[0] = Real(0.0);
    g3->GetParticleVelocityHost(1)[0] = Real(0.0);
    g3->GetParticleVelocityHost(2)[0] = Real(0.0);
    g3->GetParticleMassHost()[0] = static_cast<Real>(m_init_p2 / (mass_u_msun * vcell0));
    g3->GetParticleNumberHost()[0] = PINT(6102);
    g3->GetParticleTypeHost()[0] = -PARTICLE_TYPE_CLUSTER;
    g3->GetParticleAttributeHost(0)[0] = Real(0.10);
    g3->GetParticleAttributeHost(1)[0] = Real(20.0);
    g3->GetParticleAttributeHost(2)[0] = static_cast<Real>(z_init_p2);
    g3->MarkNewStarScanDirty();
  }
  NumberOfStarParticles = 2;
  NumberOfOtherParticles = 0;
  NextParticleID = 6103;
  h.meta.NumberOfParticles = 2;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &star_table = enzo::particles::RankStarTable::instance();
  store.shutdown();
  star_table.clear();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(h.levels, 0);

  double gas_m0 = 0.0, gas_z2_0 = 0.0, gas_z3_0 = 0.0;
  sum_leaf_gas_msun(gas_m0, gas_z2_0, gas_z3_0);
  const double star_m0 = m_init_p3 + m_init_p2;
  const double star_mz0 = m_init_p3 * z_init_p3 + m_init_p2 * z_init_p2;

  HierarchyEntry *grid_arr[4] = {h.root_entries[0], h.root_entries[1], h.root_entries[2],
                                 h.root_entries[3]};
  int prev_star_cnt[4] = {0, 0, 0, 0};
  check(StarParticleInitialize(grid_arr, &h.meta, 4, h.levels, 0, prev_star_cnt) == SUCCESS,
        "Test9: StarParticleInitialize succeeded");

  std::vector<std::uint8_t> added_fb;
  check(StarParticleAddFeedback(&h.meta, h.levels, 0, added_fb) == SUCCESS,
        "Test9: StarParticleAddFeedback succeeded");
  check(StarParticleAccretion(&h.meta, h.levels, 0) == SUCCESS,
        "Test9: StarParticleAccretion succeeded");

  double loc_star_m1 = 0.0;
  double loc_star_mz1 = 0.0;
  int loc_activated = 0;
  const int nloc = star_table.num_local_stars();
  for (int i = 0; i < nloc; ++i) {
    Star s;
    star_table.record_to_star(i, s);
    if (i < static_cast<int>(added_fb.size()) && added_fb[static_cast<std::size_t>(i)] != 0U) {
      s.ActivateNewStar(h.meta.Time, Real(0.01));
    }
    if (s.ReturnType() == PopIII || s.ReturnType() == PopII) {
      ++loc_activated;
    }
    if (s.ReturnID() == PINT(6101)) {
      check(std::abs(static_cast<double>(s.ReturnMass()) - static_cast<double>(PopIIIStarMass)) /
                    static_cast<double>(PopIIIStarMass) <
                kTol,
            "Test9: PopIII activated at exact FinalMass without 1.0001 overshoot");
    }
    loc_star_m1 += static_cast<double>(s.ReturnMass());
    loc_star_mz1 +=
        static_cast<double>(s.ReturnMass()) * static_cast<double>(s.ReturnMetallicity());
    star_table.star_to_record(s, i, /*mark_dirty=*/true);
  }
  double star_m1 = loc_star_m1;
  double star_mz1 = loc_star_mz1;
  int total_activated = loc_activated;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_star_m1, &star_m1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&loc_star_mz1, &star_mz1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&loc_activated, &total_activated, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  double gas_m1 = 0.0, gas_z2_1 = 0.0, gas_z3_1 = 0.0;
  sum_leaf_gas_msun(gas_m1, gas_z2_1, gas_z3_1);

  const double tot_m0 = gas_m0 + star_m0;
  const double tot_m1 = gas_m1 + star_m1;
  const double tot_mz0 = gas_z2_0 + gas_z3_0 + star_mz0;
  const double tot_mz1 = gas_z2_1 + gas_z3_1 + star_mz1;

  check(total_activated == 2, "Test9: Both unborn -PopIII and -PopII stars activated cleanly");
  check(star_m1 > star_m0 + 400.0, "Test9: Stars accreted substantial gas mass from spheres");
  check(std::abs(tot_m1 - tot_m0) / tot_m0 < kTol,
        "Test9: Exact total baryon mass conservation (2-level AMR leaf gas + stars)");
  check(std::abs(tot_mz1 - tot_mz0) / tot_mz0 < kTol,
        "Test9: Exact total dual-metal conservation (2-level AMR leaf Z2+Z3 + star M*Z)");

  star_table.clear();
  store.shutdown();
}

// ---------------------------------------------------------------------
// Test 10: Code-Review Critique Regressions (C2, C4, I2, I3, I4, I5)
// ---------------------------------------------------------------------
void test_critique_sn_metaldep_regressions() {
  // 10A. C2 (subgrid-hosted unborn -PopIII with CurrentGrid->Time == 0 < meta.Time)
  //      & I2 (unborn -PopII within 1 - 16 * real_epsilon of StarClusterMinimumMass).
  {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/true, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

    GlobalDensityUnits = 1.0e-22;
    GlobalLengthUnits = 1.54283879e20;  // 50 pc
    GlobalTimeUnits = 3.15576e12;       // 0.1 Myr
    GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
    h.meta.FirstTimestepAfterRestart = FALSE;
    for (int d = 0; d < 3; ++d) {
      TopGridDx[d] = Coord(1.0 / 16.0);
    }

    // Subgrid has Step-1 lag: CurrentGrid->Time == 0.0 while root level Time == 0.5!
    h.sub_entry->GridData->SetTime(Coord(0.0));
    h.sub_entry->GridData->SetTimeStep(Real(0.005));

    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *gd = le->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                             gd->GetGridDimension(2)};
        const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                           gd->GetGridStartIndex(2)};
        Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
        Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
        Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
        Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
        Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
        Real *bx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield1));
        Real *by = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield2));
        Real *bz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Bfield3));
        Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
        Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
        for (int k = 0; k < dims[2]; ++k) {
          const double zc = static_cast<double>(gd->GetGridLeftEdge(2) +
                                                (static_cast<Coord>(k - gs[2]) + Coord(0.5)) *
                                                    gd->GetCellWidth(2, 0));
          for (int j = 0; j < dims[1]; ++j) {
            const double yc = static_cast<double>(gd->GetGridLeftEdge(1) +
                                                  (static_cast<Coord>(j - gs[1]) + Coord(0.5)) *
                                                      gd->GetCellWidth(1, 0));
            for (int i = 0; i < dims[0]; ++i) {
              const double xc = static_cast<double>(gd->GetGridLeftEdge(0) +
                                                    (static_cast<Coord>(i - gs[0]) + Coord(0.5)) *
                                                        gd->GetCellWidth(0, 0));
              const std::size_t idx =
                  static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(dims[0]) *
                      (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
              const double d1_sq = (xc - 0.359375) * (xc - 0.359375) +
                                   (yc - 0.265625) * (yc - 0.265625) +
                                   (zc - 0.359375) * (zc - 0.359375);
              const Real d_val = static_cast<Real>(1.5 + 3.0 * std::exp(-d1_sq / 0.008));
              const Real ge_val = Real(1.0e-5);
              rho[idx] = d_val;
              ge_f[idx] = ge_val;
              const Real ke =
                  Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
              const Real me =
                  Real(0.5) * (bx[idx] * bx[idx] + by[idx] * by[idx] + bz[idx] * bz[idx]) / d_val;
              te[idx] = ge_val + ke + me;
              z2[idx] = static_cast<Real>(0.01 + 0.02 * xc) * d_val;
              z3[idx] = static_cast<Real>(0.005 + 0.025 * std::exp(-d1_sq / 0.01)) * d_val;
            }
          }
        }
      }
    }

    const double mass_u_msun =
        GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0) / enzo::phys::SolarMass;
    const double vcell0 = std::pow(1.0 / 16.0, 3.0);
    const double vcell1 = std::pow(1.0 / 32.0, 3.0);

    auto sum_leaf_gas = [&](double &gas_m, double &gas_z2, double &gas_z3, double &g3_m) {
      double loc[4] = {0.0, 0.0, 0.0, 0.0};
      for (int l = 0; l <= 1; ++l) {
        for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
          grid *gd = le->GridData;
          if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
            continue;
          }
          const bool has_child = (le->GridHierarchyEntry != nullptr &&
                                  le->GridHierarchyEntry->NextGridNextLevel != nullptr);
          if (has_child) {
            gd->ZeroSolutionUnderSubgrid(nullptr, ZERO_UNDER_SUBGRID_FIELD);
            for (HierarchyEntry *sg = le->GridHierarchyEntry->NextGridNextLevel; sg != nullptr;
                 sg = sg->NextGridThisLevel) {
              gd->ZeroSolutionUnderSubgrid(sg->GridData, ZERO_UNDER_SUBGRID_FIELD);
            }
          }
          gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          const int nbf = gd->ReturnNumberOfBaryonFields();
          const Real *f_under = has_child ? gd->AccessBaryonField(nbf) : nullptr;
          const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                               gd->GetGridDimension(2)};
          const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                             gd->GetGridStartIndex(2)};
          const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                               gd->GetGridEndIndex(2)};
          const double vcell = static_cast<double>(gd->GetCellWidth(0, 0)) *
                               static_cast<double>(gd->GetCellWidth(1, 0)) *
                               static_cast<double>(gd->GetCellWidth(2, 0));
          const double mconv = vcell * mass_u_msun;
          const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
          const Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
          const Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
          const bool is_g3 = (gd == h.root_entries[3]->GridData);
          for (int k = gs[2]; k <= ge_i[2]; ++k) {
            for (int j = gs[1]; j <= ge_i[1]; ++j) {
              for (int i = gs[0]; i <= ge_i[0]; ++i) {
                const std::size_t idx =
                    static_cast<std::size_t>(i) +
                    static_cast<std::size_t>(dims[0]) *
                        (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
                if (f_under != nullptr && f_under[idx] != Real(0)) {
                  continue;
                }
                const double dm = static_cast<double>(rho[idx]) * mconv;
                loc[0] += dm;
                loc[1] += static_cast<double>(z2[idx]) * mconv;
                loc[2] += static_cast<double>(z3[idx]) * mconv;
                if (is_g3) {
                  loc[3] += dm;
                }
              }
            }
          }
          if (has_child) {
            gd->FreeBaryonFieldSlot(nbf);
          }
        }
      }
      double glb[4] = {loc[0], loc[1], loc[2], loc[3]};
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(loc, glb, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      gas_m = glb[0];
      gas_z2 = glb[1];
      gas_z3 = glb[2];
      g3_m = glb[3];
    };

    StarParticleCreation = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
    StarParticleFeedback = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
    PopIIIInitialMassFunction = FALSE;
    PopIIIStarMass = Real(250.0);
    StarClusterMinDynamicalTime = Real(3.8e6);
    StarClusterFormEfficiency = Real(0.25);
    StarClusterMinimumMass = Real(300.0);
    StarClusterCombineRadius = Real(-1.0);
    NumberOfParticleAttributes = 3;
    RadiativeTransfer = FALSE;

    const double m_init_p3 = 5.0;
    const double z_init_p3 = 0.01;
    const Real m_init_p2_r =
        StarClusterMinimumMass * (static_cast<Real>(1) - static_cast<Real>(8) * enzo::real_epsilon);
    const double m_init_p2 = static_cast<double>(m_init_p2_r);
    const double z_init_p2 = 0.02;

    grid *sgd = h.sub_entry->GridData;
    grid *g3 = h.root_entries[3]->GridData;
    if (sgd->ReturnProcessorNumber() == MyProcessorNumber) {
      sgd->AllocateNewParticles(1);
      sgd->SetNumberOfParticles(1);
      // Near subgrid +x face (0.375) so formation sphere expands onto coarse level 0
      sgd->GetParticlePositionHost(0)[0] = Coord(0.359375);
      sgd->GetParticlePositionHost(1)[0] = Coord(0.265625);
      sgd->GetParticlePositionHost(2)[0] = Coord(0.359375);
      sgd->GetParticleVelocityHost(0)[0] = Real(0.0);
      sgd->GetParticleVelocityHost(1)[0] = Real(0.0);
      sgd->GetParticleVelocityHost(2)[0] = Real(0.0);
      sgd->GetParticleMassHost()[0] = static_cast<Real>(m_init_p3 / (mass_u_msun * vcell1));
      sgd->GetParticleNumberHost()[0] = PINT(7101);
      sgd->GetParticleTypeHost()[0] = -PARTICLE_TYPE_SINGLE_STAR;
      sgd->GetParticleAttributeHost(0)[0] = Real(0.0);
      sgd->GetParticleAttributeHost(1)[0] = Real(10.0);
      sgd->GetParticleAttributeHost(2)[0] = static_cast<Real>(z_init_p3);
      sgd->MarkNewStarScanDirty();
    }
    if (g3->ReturnProcessorNumber() == MyProcessorNumber) {
      g3->AllocateNewParticles(1);
      g3->SetNumberOfParticles(1);
      g3->GetParticlePositionHost(0)[0] = Coord(0.78125);
      g3->GetParticlePositionHost(1)[0] = Coord(0.78125);
      g3->GetParticlePositionHost(2)[0] = Coord(0.53125);
      g3->GetParticleVelocityHost(0)[0] = Real(0.0);
      g3->GetParticleVelocityHost(1)[0] = Real(0.0);
      g3->GetParticleVelocityHost(2)[0] = Real(0.0);
      g3->GetParticleMassHost()[0] = static_cast<Real>(m_init_p2 / (mass_u_msun * vcell0));
      g3->GetParticleNumberHost()[0] = PINT(7102);
      g3->GetParticleTypeHost()[0] = -PARTICLE_TYPE_CLUSTER;
      g3->GetParticleAttributeHost(0)[0] = Real(0.10);
      g3->GetParticleAttributeHost(1)[0] = Real(20.0);
      g3->GetParticleAttributeHost(2)[0] = static_cast<Real>(z_init_p2);
      g3->MarkNewStarScanDirty();
    }
    NumberOfStarParticles = 2;
    NumberOfOtherParticles = 0;
    NextParticleID = 7103;
    h.meta.NumberOfParticles = 2;

    auto &store = enzo::particles::RankParticleStore::instance();
    auto &star_table = enzo::particles::RankStarTable::instance();
    store.shutdown();
    star_table.clear();
    store.initialize(3, NumberOfParticleAttributes);
    store.ingest_hierarchy(h.levels, 0);

    double gas_m0 = 0.0, gas_z2_0 = 0.0, gas_z3_0 = 0.0, g3_m0 = 0.0;
    sum_leaf_gas(gas_m0, gas_z2_0, gas_z3_0, g3_m0);

    HierarchyEntry *grid_arr[4] = {h.root_entries[0], h.root_entries[1], h.root_entries[2],
                                   h.root_entries[3]};
    int prev_star_cnt[4] = {0, 0, 0, 0};
    check(StarParticleInitialize(grid_arr, &h.meta, 4, h.levels, 0, prev_star_cnt) == SUCCESS,
          "Test10A: StarParticleInitialize succeeded");

    // Capture exact post-ingest star masses for conservation accounting.
    double loc_star_m0 = 0.0, loc_star_mz0 = 0.0;
    for (int i = 0; i < star_table.num_local_stars(); ++i) {
      Star s;
      star_table.record_to_star(i, s);
      loc_star_m0 += static_cast<double>(s.ReturnMass());
      loc_star_mz0 +=
          static_cast<double>(s.ReturnMass()) * static_cast<double>(s.ReturnMetallicity());
    }
    double star_m0 = loc_star_m0, star_mz0 = loc_star_mz0;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_star_m0, &star_m0, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&loc_star_mz0, &star_mz0, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif

    std::vector<std::uint8_t> added_fb;
    check(StarParticleAddFeedback(&h.meta, h.levels, 0, added_fb) == SUCCESS,
          "Test10A: StarParticleAddFeedback succeeded");
    check(StarParticleAccretion(&h.meta, h.levels, 0) == SUCCESS,
          "Test10A: StarParticleAccretion succeeded");

    double loc_star_m1 = 0.0, loc_star_mz1 = 0.0;
    int loc_activated = 0;
    for (int i = 0; i < star_table.num_local_stars(); ++i) {
      Star s;
      star_table.record_to_star(i, s);
      if (i < static_cast<int>(added_fb.size()) && added_fb[static_cast<std::size_t>(i)] != 0U) {
        s.ActivateNewStar(h.meta.Time, Real(0.01));
      }
      if (s.ReturnType() == PopIII || s.ReturnType() == PopII) {
        ++loc_activated;
      }
      if (s.ReturnID() == PINT(7101)) {
        check(std::abs(static_cast<double>(s.ReturnMass()) - static_cast<double>(PopIIIStarMass)) /
                      static_cast<double>(PopIIIStarMass) <
                  kTol,
              "Test10A (C2): Subgrid-hosted -PopIII at CurrentGrid->Time==0 activated at exact "
              "FinalMass");
      }
      if (s.ReturnID() == PINT(7102)) {
        check(std::abs(static_cast<double>(s.ReturnMass()) -
                       static_cast<double>(StarClusterMinimumMass)) /
                      static_cast<double>(StarClusterMinimumMass) <
                  kTol,
              "Test10A (I2): Unborn -PopII within 16*real_epsilon snapped cleanly to "
              "StarClusterMinimumMass");
      }
      loc_star_m1 += static_cast<double>(s.ReturnMass());
      loc_star_mz1 +=
          static_cast<double>(s.ReturnMass()) * static_cast<double>(s.ReturnMetallicity());
    }
    double star_m1 = loc_star_m1, star_mz1 = loc_star_mz1;
    int total_activated = loc_activated;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_star_m1, &star_m1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&loc_star_mz1, &star_mz1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&loc_activated, &total_activated, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    }
#endif

    double gas_m1 = 0.0, gas_z2_1 = 0.0, gas_z3_1 = 0.0, g3_m1 = 0.0;
    sum_leaf_gas(gas_m1, gas_z2_1, gas_z3_1, g3_m1);

    check(total_activated == 2,
          "Test10A (C2/I2): Both subgrid-lagged -PopIII and threshold-snapped -PopII activated");
    check(std::abs(g3_m1 - g3_m0) / g3_m0 < kTol,
          "Test10A (I2): skip_mass_removal prevented unintended shell drain for -PopII within "
          "16*real_epsilon");
    check(std::abs((gas_m1 + star_m1) - (gas_m0 + star_m0)) / (gas_m0 + star_m0) < kTol,
          "Test10A (C2): Exact total baryon conservation for subgrid-hosted star");
    check(std::abs((gas_z2_1 + gas_z3_1 + star_mz1) - (gas_z2_0 + gas_z3_0 + star_mz0)) /
                  (gas_z2_0 + gas_z3_0 + star_mz0) <
              kTol,
          "Test10A (C2): Exact dual-metal conservation for subgrid-hosted star");

    star_table.clear();
    store.shutdown();
  }

  // 10B. C4 (CONT_SUPERNOVA mass clamp keeps specific thermal energy proportional to old_mass,
  //      and old_mass == 0 injects zero mass/energy).
  {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

    GlobalDensityUnits = 1.0e-22;
    GlobalLengthUnits = 1.54283879e20;  // 50 pc
    GlobalTimeUnits = 3.15576e13;       // 1 Myr
    GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
    const double vel_u = GlobalLengthUnits / GlobalTimeUnits;
    h.meta.Time = Coord(6.1);  // 6 Myr age after BirthTime = 0.1 (inside [4, 20] Myr window)
    h.meta.FirstTimestepAfterRestart = TRUE;
    LastSupernovaTime = Coord(5.1);
    for (int g = 0; g < 4; ++g) {
      h.root_entries[g]->GridData->SetTime(Coord(6.1));
      // Large dt = 160 Myr so Delta_SF = 0.25 * Mass * 160 / 16 = 2.5 * Mass > old_mass!
      h.root_entries[g]->GridData->SetTimeStep(Real(160.0));
    }
    for (int d = 0; d < 3; ++d) {
      TopGridDx[d] = Coord(1.0 / 16.0);
    }

    StarParticleCreation = (1 << STAR_CLUSTER);
    StarParticleFeedback = (1 << STAR_CLUSTER);
    StarClusterUnresolvedModel = FALSE;
    StarClusterSNRadius = Real(10.0);  // 10 pc => radius = 0.20 > 2*dx
    StarMassEjectionFraction = Real(0.25);
    StarMetalYield = Real(0.05);
    StarClusterSNEnergy = 1.0e46;  // moderate specific energy well below MAX_TEMPERATURE
    StarClusterCombineRadius = Real(-1.0);
    NumberOfParticleAttributes = 3;
    RadiativeTransfer = FALSE;

    const double mass_u_msun =
        GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0) / enzo::phys::SolarMass;
    const double vcell0 = std::pow(1.0 / 16.0, 3.0);
    const double init_star_msun = 40.0;

    grid *g0 = h.root_entries[0]->GridData;
    if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
      g0->AllocateNewParticles(1);
      g0->SetNumberOfParticles(1);
      g0->GetParticlePositionHost(0)[0] = Coord(0.25);
      g0->GetParticlePositionHost(1)[0] = Coord(0.25);
      g0->GetParticlePositionHost(2)[0] = Coord(0.50);
      g0->GetParticleVelocityHost(0)[0] = Real(0.0);
      g0->GetParticleVelocityHost(1)[0] = Real(0.0);
      g0->GetParticleVelocityHost(2)[0] = Real(0.0);
      g0->GetParticleMassHost()[0] = static_cast<Real>(init_star_msun / (mass_u_msun * vcell0));
      g0->GetParticleNumberHost()[0] = PINT(7201);
      g0->GetParticleTypeHost()[0] = PARTICLE_TYPE_CLUSTER;
      g0->GetParticleAttributeHost(0)[0] = Real(0.10);  // CreationTime > 0 (live star)
      g0->GetParticleAttributeHost(1)[0] = Real(20.0);  // LifeTime = 20 Myr
      g0->GetParticleAttributeHost(2)[0] = Real(0.01);
      g0->MarkNewStarScanDirty();
    }
    NumberOfStarParticles = 1;
    NumberOfOtherParticles = 0;
    NextParticleID = 7202;
    h.meta.NumberOfParticles = 1;

    auto &store = enzo::particles::RankParticleStore::instance();
    auto &star_table = enzo::particles::RankStarTable::instance();
    store.shutdown();
    star_table.clear();
    store.initialize(3, NumberOfParticleAttributes);
    store.ingest_hierarchy(h.levels, 0);

    auto sum_gas_mass_and_eth = [&](double &gas_m_msun, double &eth_erg) {
      double loc[2] = {0.0, 0.0};
      const double e_conv = GlobalMassUnits * vel_u * vel_u;
      for (int g = 0; g < 4; ++g) {
        grid *gd = h.root_entries[g]->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                             gd->GetGridDimension(2)};
        const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                           gd->GetGridStartIndex(2)};
        const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                             gd->GetGridEndIndex(2)};
        const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        const Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
        for (int k = gs[2]; k <= ge_i[2]; ++k) {
          for (int j = gs[1]; j <= ge_i[1]; ++j) {
            for (int i = gs[0]; i <= ge_i[0]; ++i) {
              const std::size_t idx =
                  static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(dims[0]) *
                      (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
              loc[0] += static_cast<double>(rho[idx]) * vcell0 * mass_u_msun;
              loc[1] +=
                  static_cast<double>(rho[idx]) * static_cast<double>(ge_f[idx]) * vcell0 * e_conv;
            }
          }
        }
      }
      double glb[2] = {loc[0], loc[1]};
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(loc, glb, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      gas_m_msun = glb[0];
      eth_erg = glb[1];
    };

    HierarchyEntry *grid_arr[4] = {h.root_entries[0], h.root_entries[1], h.root_entries[2],
                                   h.root_entries[3]};
    int prev_star_cnt[4] = {0, 0, 0, 0};
    check(StarParticleInitialize(grid_arr, &h.meta, 4, h.levels, 0, prev_star_cnt) == SUCCESS,
          "Test10B: StarParticleInitialize succeeded");

    double gm0 = 0.0, eth0 = 0.0;
    sum_gas_mass_and_eth(gm0, eth0);

    std::vector<std::uint8_t> added_fb;
    check(StarParticleAddFeedback(&h.meta, h.levels, 0, added_fb) == SUCCESS,
          "Test10B: StarParticleAddFeedback (clamped CONT_SUPERNOVA) succeeded");

    double gm1 = 0.0, eth1 = 0.0;
    sum_gas_mass_and_eth(gm1, eth1);

    const double exp_dm = init_star_msun;
    const double exp_deth = init_star_msun * static_cast<double>(StarClusterSNEnergy);
    check(std::abs((gm1 - gm0) - exp_dm) / exp_dm < kTol,
          "Test10B (C4): Clamped CONT_SUPERNOVA deposited exact old_mass (not unclamped ej_mass)");
    check(std::abs((eth1 - eth0) - exp_deth) / exp_deth < kTol,
          "Test10B (C4): Clamped CONT_SUPERNOVA deposited exact old_mass * StarClusterSNEnergy "
          "(no 1/mass_clamp amplification)");

    // Second call with old_mass == 0 must inject zero mass and zero thermal energy.
    check(StarParticleAddFeedback(&h.meta, h.levels, 0, added_fb) == SUCCESS,
          "Test10B: Second StarParticleAddFeedback at old_mass==0 succeeded");
    double gm2 = 0.0, eth2 = 0.0;
    sum_gas_mass_and_eth(gm2, eth2);
    check(std::abs(gm2 - gm1) < 1.0e-9 * gm1 && std::abs(eth2 - eth1) < 1.0e-9 * eth1,
          "Test10B (C4): CONT_SUPERNOVA with old_mass <= 0 pushes no proxy");

    star_table.clear();
    store.shutdown();
  }

  // 10C. I3 (Multi-level sphere with dx_1 < radius < dx_0 crossing onto uncovered coarse level 0).
  {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/true, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

    // Subgrid occupies [0.125,0.375]^2 x [0.25,0.50] with dx_1 = 1/32; coarse dx_0 = 1/16.
    // Center at (0.359375, 0.265625, 0.359375), radius = 0.75 * dx_0 = 0.046875:
    //   dx_1 (0.03125) < radius (0.046875) < dx_0 (0.0625),
    //   1.2 * radius = 0.05625 reaches uncovered coarse cell center (0.40625, 0.28125, 0.34375)
    //   at distance sqrt(0.046875^2 + 0.015625^2 + 0.015625^2) = 0.05182 < 0.05625!
    auto sample_coarse_edge_cell = [&]() -> double {
      double loc = 0.0;
      grid *g0 = h.root_entries[0]->GridData;
      if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
        g0->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int dims[3] = {g0->GetGridDimension(0), g0->GetGridDimension(1),
                             g0->GetGridDimension(2)};
        const int gs[3] = {g0->GetGridStartIndex(0), g0->GetGridStartIndex(1),
                           g0->GetGridStartIndex(2)};
        // Cell (6, 4, 5) in 0-based active indices has center (0.40625, 0.28125, 0.34375)
        const std::size_t idx =
            static_cast<std::size_t>(gs[0] + 6) +
            static_cast<std::size_t>(dims[0]) *
                (static_cast<std::size_t>(gs[1] + 4) +
                 static_cast<std::size_t>(dims[1]) * static_cast<std::size_t>(gs[2] + 5));
        loc = static_cast<double>(g0->AccessBaryonField(g0->FindBaryonFieldIndex(Density))[idx]);
      }
      double glb = loc;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&loc, &glb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      return glb;
    };

    auto sum_leaf_totals = [&](double &m_tot, double &e_tot, double &z2_tot, double &z3_tot) {
      double loc[4] = {0.0, 0.0, 0.0, 0.0};
      for (int l = 0; l <= 1; ++l) {
        for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
          grid *gd = le->GridData;
          if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
            continue;
          }
          const bool has_child = (le->GridHierarchyEntry != nullptr &&
                                  le->GridHierarchyEntry->NextGridNextLevel != nullptr);
          if (has_child) {
            gd->ZeroSolutionUnderSubgrid(nullptr, ZERO_UNDER_SUBGRID_FIELD);
            for (HierarchyEntry *sg = le->GridHierarchyEntry->NextGridNextLevel; sg != nullptr;
                 sg = sg->NextGridThisLevel) {
              gd->ZeroSolutionUnderSubgrid(sg->GridData, ZERO_UNDER_SUBGRID_FIELD);
            }
          }
          gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          const int nbf = gd->ReturnNumberOfBaryonFields();
          const Real *f_under = has_child ? gd->AccessBaryonField(nbf) : nullptr;
          const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                               gd->GetGridDimension(2)};
          const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                             gd->GetGridStartIndex(2)};
          const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                               gd->GetGridEndIndex(2)};
          const double vcell = static_cast<double>(gd->GetCellWidth(0, 0)) *
                               static_cast<double>(gd->GetCellWidth(1, 0)) *
                               static_cast<double>(gd->GetCellWidth(2, 0));
          const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
          const Real *ge_f = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
          const Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
          const Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
          for (int k = gs[2]; k <= ge_i[2]; ++k) {
            for (int j = gs[1]; j <= ge_i[1]; ++j) {
              for (int i = gs[0]; i <= ge_i[0]; ++i) {
                const std::size_t idx =
                    static_cast<std::size_t>(i) +
                    static_cast<std::size_t>(dims[0]) *
                        (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
                if (f_under != nullptr && f_under[idx] != Real(0)) {
                  continue;
                }
                loc[0] += static_cast<double>(rho[idx]) * vcell;
                loc[1] += static_cast<double>(rho[idx]) * static_cast<double>(ge_f[idx]) * vcell;
                loc[2] += static_cast<double>(z2[idx]) * vcell;
                loc[3] += static_cast<double>(z3[idx]) * vcell;
              }
            }
          }
          if (has_child) {
            gd->FreeBaryonFieldSlot(nbf);
          }
        }
      }
      double glb[4] = {loc[0], loc[1], loc[2], loc[3]};
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(loc, glb, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      m_tot = glb[0];
      e_tot = glb[1];
      z2_tot = glb[2];
      z3_tot = glb[3];
    };

    const double coarse_rho0 = sample_coarse_edge_cell();
    double m0 = 0.0, e0 = 0.0, z2_0 = 0.0, z3_0 = 0.0;
    sum_leaf_totals(m0, e0, z2_0, z3_0);

    const Real rad = static_cast<Real>(0.75 / 16.0);
    const double v0 = (4.0 * enzo::phys::pi / 3.0) * std::pow(static_cast<double>(rad), 3.0);
    std::vector<enzo::particles::SphereSourceProxyPOD> proxies;
    if (MyProcessorNumber == 0) {
      enzo::particles::SphereSourceProxyPOD p{};
      p.pos[0] = Coord(0.359375);
      p.pos[1] = Coord(0.265625);
      p.pos[2] = Coord(0.359375);
      p.radius = rad;
      p.ejecta_density = 0.60;
      p.ejecta_metal_density = 0.12;
      p.ejecta_thermal_energy = 0.50;
      p.source_id = PINT(7301);
      p.star_type = PopIII;
      p.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kSupernova);
      p.min_level = 0;
      p.max_level = 1;
      proxies.push_back(p);
    }

    check(enzo::particles::ExecuteMultiGridSources(h.levels, 0, proxies, 0) == SUCCESS,
          "Test10C (I3): ExecuteMultiGridSources succeeded for dx_1 < radius < dx_0");

    const double coarse_rho1 = sample_coarse_edge_cell();
    double m1 = 0.0, e1 = 0.0, z2_1 = 0.0, z3_1 = 0.0;
    sum_leaf_totals(m1, e1, z2_1, z3_1);

    check(coarse_rho1 > coarse_rho0 + 1.0e-4,
          "Test10C (I3): Uncovered coarse level-0 cell inside 1.2*R received ejecta despite "
          "radius < dx_0");
    check(std::abs((m1 - m0) - v0 * 0.60) / (v0 * 0.60) < kTol,
          "Test10C (I3): Exact 2-level AMR mass conservation when dx_1 < radius < dx_0");
    check(std::abs((e1 - e0) - v0 * 0.60 * 0.50) / (v0 * 0.60 * 0.50) < kTol,
          "Test10C (I3): Exact 2-level AMR thermal energy conservation when dx_1 < radius < dx_0");
    check(std::abs((z3_1 - z3_0) - v0 * 0.12) / (v0 * 0.12) < kTol && std::abs(z2_1 - z2_0) < kTol,
          "Test10C (I3): Exact SNColour deposition with zero Metallicity cross-talk");
  }

  // 10D. I4 (Single-grid grid::AddFeedbackSphere seam guard vs interior exact calibration).
  {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/false, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

    auto sum_g0_g1_mass = [&]() -> double {
      double loc = 0.0;
      for (int g = 0; g < 2; ++g) {
        grid *gd = h.root_entries[g]->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                             gd->GetGridDimension(2)};
        const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                           gd->GetGridStartIndex(2)};
        const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                             gd->GetGridEndIndex(2)};
        const double vcell = std::pow(static_cast<double>(gd->GetCellWidth(0, 0)), 3.0);
        const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        for (int k = gs[2]; k <= ge_i[2]; ++k) {
          for (int j = gs[1]; j <= ge_i[1]; ++j) {
            for (int i = gs[0]; i <= ge_i[0]; ++i) {
              const std::size_t idx =
                  static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(dims[0]) *
                      (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
              loc += static_cast<double>(rho[idx]) * vcell;
            }
          }
        }
      }
      double glb = loc;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&loc, &glb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      return glb;
    };

    const Real rad_seam = Real(0.12);
    const double v0_seam =
        (4.0 * enzo::phys::pi / 3.0) * std::pow(static_cast<double>(rad_seam), 3.0);
    const double ej_rho = 0.50;
    const double m_before_seam = sum_g0_g1_mass();
    const Coord pos_seam[3] = {Coord(0.50), Coord(0.25), Coord(0.50)};
    const Real vel0[3] = {Real(0), Real(0), Real(0)};
    Star s_seam;
    s_seam.LoadFromPODFields(h.root_entries[0]->GridData, PINT(7401), PopIII, SUPERNOVA, 0, 1,
                             pos_seam, vel0, vel0, vel0, Real(20.0), Real(20.0), Real(0.0),
                             Real(0.0), Real(0.0), Real(10.0), Real(0.0), Real(0.0), Real(0.0),
                             false, 0, nullptr, nullptr);
    int cells_mod = 0;
    for (int g = 0; g < 2; ++g) {
      grid *gd = h.root_entries[g]->GridData;
      if (gd->ReturnProcessorNumber() == MyProcessorNumber) {
        check(gd->AddFeedbackSphere(&s_seam, 0, rad_seam, Real(1.0), Real(1.0), Real(1.0),
                                    Real(1.0), Real(1.0), ej_rho, 0.05, 0.25, 0.0, 0.0, Real(0.0),
                                    cells_mod) == SUCCESS,
              "Test10D: AddFeedbackSphere on seam grid succeeded");
      }
    }
    const double dm_seam = sum_g0_g1_mass() - m_before_seam;
    check(dm_seam > 0.70 * v0_seam * ej_rho && dm_seam < 1.35 * v0_seam * ej_rho,
          "Test10D (I4): Seam-straddling single-grid AddFeedbackSphere avoids 2*V0 amplification");

    // Strictly interior sphere inside g0 [0,0.5]^2 x [0,1] must calibrate to exact 1.0*V0*ej_rho.
    const Real rad_int = Real(0.10);
    const double v0_int =
        (4.0 * enzo::phys::pi / 3.0) * std::pow(static_cast<double>(rad_int), 3.0);
    const double m_before_int = sum_g0_g1_mass();
    const Coord pos_int[3] = {Coord(0.25), Coord(0.25), Coord(0.75)};
    Star s_int;
    s_int.LoadFromPODFields(h.root_entries[0]->GridData, PINT(7402), PopIII, SUPERNOVA, 0, 1,
                            pos_int, vel0, vel0, vel0, Real(20.0), Real(20.0), Real(0.0), Real(0.0),
                            Real(0.0), Real(10.0), Real(0.0), Real(0.0), Real(0.0), false, 0,
                            nullptr, nullptr);
    if (h.root_entries[0]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      check(h.root_entries[0]->GridData->AddFeedbackSphere(
                &s_int, 0, rad_int, Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0), ej_rho,
                0.05, 0.25, 0.0, 0.0, Real(0.0), cells_mod) == SUCCESS,
            "Test10D: AddFeedbackSphere on interior sphere succeeded");
    }
    const double dm_int = sum_g0_g1_mass() - m_before_int;
    check(std::abs(dm_int - v0_int * ej_rho) / (v0_int * ej_rho) < kTol,
          "Test10D (I4): Contained single-grid AddFeedbackSphere calibrates to exact V0");
  }

  // 10E. I5 (Dual-metal Metallicity + SNColour accounting in ExecuteMultiGridSinks, modes 0 & 1).
  for (int ov_mode = 0; ov_mode <= 1; ++ov_mode) {
    TestHierarchy4 h;
    h.build(/*with_subgrid=*/true, /*with_mhd_and_metal=*/true, /*with_dual_metal_and_mbh=*/true);

    const double mass_u_msun =
        GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0) / enzo::phys::SolarMass;

    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *gd = le->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        const int sz = gd->GetGridSize();
        Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
        Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
        for (int idx = 0; idx < sz; ++idx) {
          z2[idx] = Real(0.03) * rho[idx];
          z3[idx] = Real(0.02) * rho[idx];
        }
      }
    }

    auto sum_leaf_metals_msun = [&]() -> double {
      double loc = 0.0;
      for (int l = 0; l <= 1; ++l) {
        for (LevelHierarchyEntry *le = h.levels[l]; le != nullptr; le = le->NextGridThisLevel) {
          grid *gd = le->GridData;
          if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
            continue;
          }
          const bool has_child = (le->GridHierarchyEntry != nullptr &&
                                  le->GridHierarchyEntry->NextGridNextLevel != nullptr);
          if (has_child) {
            gd->ZeroSolutionUnderSubgrid(nullptr, ZERO_UNDER_SUBGRID_FIELD);
            for (HierarchyEntry *sg = le->GridHierarchyEntry->NextGridNextLevel; sg != nullptr;
                 sg = sg->NextGridThisLevel) {
              gd->ZeroSolutionUnderSubgrid(sg->GridData, ZERO_UNDER_SUBGRID_FIELD);
            }
          }
          gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          const int nbf = gd->ReturnNumberOfBaryonFields();
          const Real *f_under = has_child ? gd->AccessBaryonField(nbf) : nullptr;
          const int dims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                               gd->GetGridDimension(2)};
          const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                             gd->GetGridStartIndex(2)};
          const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1),
                               gd->GetGridEndIndex(2)};
          const double vcell = std::pow(static_cast<double>(gd->GetCellWidth(0, 0)), 3.0);
          const Real *z2 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
          const Real *z3 = gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour));
          for (int k = gs[2]; k <= ge_i[2]; ++k) {
            for (int j = gs[1]; j <= ge_i[1]; ++j) {
              for (int i = gs[0]; i <= ge_i[0]; ++i) {
                const std::size_t idx =
                    static_cast<std::size_t>(i) +
                    static_cast<std::size_t>(dims[0]) *
                        (static_cast<std::size_t>(j) + static_cast<std::size_t>(dims[1]) * k);
                if (f_under != nullptr && f_under[idx] != Real(0)) {
                  continue;
                }
                loc += (static_cast<double>(z2[idx]) + static_cast<double>(z3[idx])) * vcell *
                       mass_u_msun;
              }
            }
          }
          if (has_child) {
            gd->FreeBaryonFieldSlot(nbf);
          }
        }
      }
      double glb = loc;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&loc, &glb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      return glb;
    };

    const double mz0 = sum_leaf_metals_msun();
    std::vector<enzo::particles::SphereSinkRequest> sreqs;
    if (MyProcessorNumber == 0) {
      enzo::particles::SphereSinkRequest s{};
      s.sink_id = PINT(7501 + ov_mode);
      s.pos[0] = Coord(0.35);
      s.pos[1] = Coord(0.35);
      s.pos[2] = Coord(0.375);
      s.radius = Real(0.14);
      s.drain_fraction = Real(0.20);
      s.max_cell_fraction = Real(0.90);
      s.min_level = 0;
      s.max_level = 1;
      sreqs.push_back(s);
    }
    std::vector<enzo::particles::SphereSinkResult> sres;
    check(enzo::particles::ExecuteMultiGridSinks(h.levels, 0, sreqs, sres, ov_mode) == SUCCESS,
          "Test10E (I5): ExecuteMultiGridSinks succeeded");
    const double mz1 = sum_leaf_metals_msun();
    const double drained_leaf_mz = mz0 - mz1;
    double loc_rep_mz = sres.empty() ? 0.0 : sres[0].drained_metal_msun;
    double rep_mz = loc_rep_mz;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_rep_mz, &rep_mz, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    check(drained_leaf_mz > 0.0 && std::abs(rep_mz - drained_leaf_mz) / drained_leaf_mz < kTol,
          "Test10E (I5): ExecuteMultiGridSinks drained_metal_msun sums both Metallicity and "
          "SNColour");
  }
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  enzo::target::initialize_device_runtime(MyProcessorNumber);

  test_hierarchy_aabb_index_and_containment();
  test_gather_multigrid_radial_shells();
  test_execute_multigrid_sinks_conservation();
  test_execute_multigrid_sources_commutativity_and_conservation();
  test_merge_clustered_candidates_spatial_hash();
  test_rank_star_table_lifecycle_and_pisn_deletion();
  test_critique_regressions_c1_to_c5();
  test_discrete_sn_and_mbh_conservation_2level_amr();
  test_formation_inhomogeneous_mass_and_dual_metal_conservation();
  test_critique_sn_metaldep_regressions();

  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  enzo::particles::RankStarTable::instance().clear();
  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::device_pool::shutdown();

  int total_failures = g_failures;
#ifdef USE_MPI
  MPI_Allreduce(&g_failures, &total_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  enzo::mpi::free_registered_types();
  MPI_Finalize();
#endif
  if (total_failures == 0 && MyProcessorNumber == 0) {
    std::printf("PASS: test_distributed_sphere_engine (%d MPI rank(s))\n",
                static_cast<int>(NumberOfProcessors));
  }
  return (total_failures == 0) ? 0 : 1;
}
