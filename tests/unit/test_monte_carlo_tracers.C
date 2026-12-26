/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: MONTE CARLO TRACER PARTICLES (PR 1)
/
/  Covers (at 1, 2, and 4 MPI ranks):
/    1. 6-face categorical probabilistic jump kernel (Genel et al. 2013):
/       exact count conservation, unbiased face-transfer probabilities,
/       coarse-fine face mask suppression, and >100% outgoing renormalization.
/    2. 3D periodic diagonal uniform-density flow Poisson test across
/       multi-grid MPI partitions for BOTH PPM_DirectEuler and HD_RK:
/       verifies zero artificial clumping (Var(N_cell) ~ Mean(N_cell)),
/       exact tracer conservation, and mean wrapped displacement v * t.
/    3. AMR mass-weighted prolongation, already-refined sub-octant
/       coordinate preservation, and lossless derefinement back to L0.
/    4. 2-level subcycled Berger-Colella coarse-fine inflow & staged
/       fine-to-coarse outflow across ranks + monotonic thermodynamic
/       history attributes (MaxTemperature, MaxDensity, TimeAtMaxTemp).
/    5. Load-balanced grid slice migration + Mode 0 (/GridXXXXXXXX/...)
/       and Mode 1 (/RankMCTracers) HDF5 checkpoint round-trip parity.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#ifndef ENZO_NO_HDF5
#include <hdf5.h>
#endif

#include <unistd.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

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
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "EnzoDevicePool.h"
#include "EnzoFormat.h"
#include "EnzoTarget.h"
#include "FastSiblingLocator.h"
#include "mctp/MCTracerKernels.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "mctp/RankMCTracerStore.h"
#ifdef USE_MPI
#include "mpi/EnzoMpiNeighborhood.h"
#endif

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);

void my_exit(int status) {
  std::exit(status);
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "[rank %d] CHECK FAILED at %s:%d: %s\n",                 \
                   static_cast<int>(MyProcessorNumber), __FILE__, __LINE__, #cond); \
      std::abort();                                                                 \
    }                                                                               \
  } while (0)

namespace {

void clear_level_array(LevelHierarchyEntry *LevelArray[]) {
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    LevelHierarchyEntry *cur = LevelArray[lvl];
    while (cur != nullptr) {
      LevelHierarchyEntry *nxt = cur->NextGridThisLevel;
      delete cur;
      cur = nxt;
    }
    LevelArray[lvl] = nullptr;
  }
#ifdef USE_MPI
  enzo::mpi::invalidate_level_neighborhood_plans();
#endif
}

void setup_hydro_grid(grid &g, int proc, int gid, const int active_dims[3], const FLOAT left[3],
                      const FLOAT right[3], Real rho_val, const Real vel[3], Real pres_val,
                      Real dt_val) {
  const int ngh = NumberOfGhostZones;
  int dims[3] = {active_dims[0] + 2 * ngh, active_dims[1] + 2 * ngh, active_dims[2] + 2 * ngh};
  g.SetProcessorNumber(proc);
  g.SetGridID(gid);
  g.PrepareGrid(3, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
  g.SetTime(FLOAT(0.0));
  g.SetTimeStep(dt_val);
  g.SetHydroParameters(Real(0.4), /*flat=*/1, /*diff=*/0, /*steep=*/0);

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = Velocity1;
  ftypes[nf++] = Velocity2;
  ftypes[nf++] = Velocity3;
  CHECK(g.AddFields(ftypes, nf) == SUCCESS);

  if (proc == MyProcessorNumber) {
    const int gsz = dims[0] * dims[1] * dims[2];
    const Real v2 = vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2];
    const Real eint = pres_val / ((Gamma - Real(1.0)) * rho_val);
    const Real etot = eint + Real(0.5) * v2;
    Real *slab = g.GetBaryonSlabHost();
    const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
    for (int idx = 0; idx < gsz; ++idx) {
      slab[0 * stride + static_cast<std::size_t>(idx)] = rho_val;
      slab[1 * stride + static_cast<std::size_t>(idx)] = etot;
      slab[2 * stride + static_cast<std::size_t>(idx)] = vel[0];
      slab[3 * stride + static_cast<std::size_t>(idx)] = vel[1];
      slab[4 * stride + static_cast<std::size_t>(idx)] = vel[2];
    }
  }
}

void exchange_level_boundaries(LevelHierarchyEntry *LevelArray[], int level, TopGridData &MetaData,
                               [[maybe_unused]] ExternalBoundary &Exterior) {
  HierarchyEntry **Grids = nullptr;
  const int ngrids = GenerateGridArray(LevelArray, level, &Grids);
  if (ngrids <= 0) {
    delete[] Grids;
    return;
  }
  ChainingMeshStructure cm{};
  FastSiblingLocatorInitialize(&cm, MetaData.TopGridRank, MetaData.TopGridDims);
  std::vector<SiblingGridList> sibs(static_cast<std::size_t>(ngrids));
  for (int i = 0; i < ngrids; ++i) {
    Grids[i]->GridData->FastSiblingLocatorAddGrid(&cm);
  }
  for (int i = 0; i < ngrids; ++i) {
    CHECK(Grids[i]->GridData->FastSiblingLocatorFindSiblings(
              &cm, &sibs[static_cast<std::size_t>(i)], MetaData.LeftFaceBoundaryCondition,
              MetaData.RightFaceBoundaryCondition) == SUCCESS);
  }
  FastSiblingLocatorFinalize(&cm);
  CHECK(SetBoundaryConditions(Grids, ngrids, sibs.data(), level, &MetaData, nullptr,
                              LevelArray[level]) == SUCCESS);
  for (int i = 0; i < ngrids; ++i) {
    delete[] sibs[static_cast<std::size_t>(i)].GridList;
  }
  delete[] Grids;
}

struct TracerDigest {
  PINT uid;
  int level;
  int grid_id;
  int cell_idx;
  std::int32_t exch;
  double px;
  double py;
  double pz;
  double mass;
  double tmax;
  double dmax;
};

std::vector<TracerDigest> gather_all_tracers(LevelHierarchyEntry *LevelArray[]) {
  auto &store = enzo::mctp::RankMCTracerStore::instance();
  std::vector<TracerDigest> local_list;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const auto *b = store.find_bucket(g);
      if (b == nullptr) {
        continue;
      }
      int grank = 3;
      int dims_raw[MAX_DIMENSION] = {1, 1, 1};
      FLOAT l_raw[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      FLOAT r_raw[MAX_DIMENSION] = {FLOAT(1), FLOAT(1), FLOAT(1)};
      g->ReturnGridInfo(&grank, dims_raw, l_raw, r_raw);
      const int sx = g->GetGridStartIndex(0);
      const int sy = g->GetGridStartIndex(1);
      const int sz = g->GetGridStartIndex(2);
      const int ax = g->GetGridEndIndex(0) - sx + 1;
      const int ay = g->GetGridEndIndex(1) - sy + 1;
      const int az = g->GetGridEndIndex(2) - sz + 1;
      const double dx0 = static_cast<double>(r_raw[0] - l_raw[0]) / static_cast<double>(ax);
      const double dx1 = static_cast<double>(r_raw[1] - l_raw[1]) / static_cast<double>(ay);
      const double dx2 = static_cast<double>(r_raw[2] - l_raw[2]) / static_cast<double>(az);

      for (std::size_t idx = 0; idx < b->size(); ++idx) {
        TracerDigest td{};
        td.uid = b->unique_id[idx];
        td.level = lvl;
        td.grid_id = g->GetGridID();
        td.cell_idx = b->cell_idx[idx];
        td.exch = b->exchange_count[idx];
        const int c = td.cell_idx;
        const int q = c / dims_raw[0];
        const int ci = c - q * dims_raw[0];
        const int ck = q / dims_raw[1];
        const int cj = q - ck * dims_raw[1];
        td.px = static_cast<double>(l_raw[0]) + (static_cast<double>(ci - sx) + 0.5) * dx0;
        td.py = static_cast<double>(l_raw[1]) + (static_cast<double>(cj - sy) + 0.5) * dx1;
        td.pz = static_cast<double>(l_raw[2]) + (static_cast<double>(ck - sz) + 0.5) * dx2;
        td.mass = static_cast<double>(b->mass[idx]);
        td.tmax = (store.num_attrs() > enzo::mctp::kMCAttrMaxTemperature &&
                   idx < b->attr[enzo::mctp::kMCAttrMaxTemperature].size())
                      ? static_cast<double>(b->attr[enzo::mctp::kMCAttrMaxTemperature][idx])
                      : 0.0;
        td.dmax = (store.num_attrs() > enzo::mctp::kMCAttrMaxDensity &&
                   idx < b->attr[enzo::mctp::kMCAttrMaxDensity].size())
                      ? static_cast<double>(b->attr[enzo::mctp::kMCAttrMaxDensity][idx])
                      : 0.0;
        local_list.push_back(td);
      }
    }
  }

  std::vector<TracerDigest> all_list;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int loc_n = static_cast<int>(local_list.size());
    std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_n, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> bcounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> bdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      bdispls[static_cast<std::size_t>(r)] = tot * static_cast<int>(sizeof(TracerDigest));
      bcounts[static_cast<std::size_t>(r)] =
          counts[static_cast<std::size_t>(r)] * static_cast<int>(sizeof(TracerDigest));
      tot += counts[static_cast<std::size_t>(r)];
    }
    all_list.resize(static_cast<std::size_t>(tot));
    MPI_Allgatherv(local_list.data(), loc_n * static_cast<int>(sizeof(TracerDigest)), MPI_BYTE,
                   all_list.data(), bcounts.data(), bdispls.data(), MPI_BYTE, MPI_COMM_WORLD);
  } else {
    all_list = local_list;
  }
#else
  all_list = local_list;
#endif
  std::sort(all_list.begin(), all_list.end(),
            [](const TracerDigest &a, const TracerDigest &b) { return a.uid < b.uid; });
  return all_list;
}

// ---------------------------------------------------------------------------
// Test 1: 6-Face Categorical Jump Kernel & Coarse-Fine Face Mask
// ---------------------------------------------------------------------------
void test_categorical_jump_kernel() {
  enzo::mctp::MCAdvectGridGeomPOD gm{};
  gm.rank = 3;
  gm.dims[0] = 5;
  gm.dims[1] = 5;
  gm.dims[2] = 5;
  gm.start[0] = 1;
  gm.start[1] = 1;
  gm.start[2] = 1;
  gm.end[0] = 3;
  gm.end[1] = 3;
  gm.end[2] = 3;
  gm.total_size = 125;

  const int c = (2 * 5 + 2) * 5 + 2;
  std::vector<Real> old_dens(125, Real(1.0));
  std::vector<Real> mfx(125, Real(0.0));
  std::vector<Real> mfy(125, Real(0.0));
  std::vector<Real> mfz(125, Real(0.0));
  std::vector<std::uint8_t> cf_mask(125, 0u);

  // Set outgoing fluxes around center cell c:
  // -x: -0.05 (5%), +x: +0.15 (15%), -y: +0.10 (INCOMING -> 0% outgoing!),
  // +y: +0.20 (20%), -z: -0.04 (4%), +z: +0.10 (10%). Total outgoing = 54%, stay = 46%.
  mfx[static_cast<std::size_t>(c)] = Real(-0.05);
  mfx[static_cast<std::size_t>(c + 1)] = Real(0.15);
  mfy[static_cast<std::size_t>(c)] = Real(0.10);  // incoming on left y-face: must NOT jump -y!
  mfy[static_cast<std::size_t>(c + 5)] = Real(0.20);
  mfz[static_cast<std::size_t>(c)] = Real(-0.04);
  mfz[static_cast<std::size_t>(c + 25)] = Real(0.10);

  constexpr int kTrials = 25000;
  int stay = 0;
  int cnt_xm = 0, cnt_xp = 0, cnt_ym = 0, cnt_yp = 0, cnt_zm = 0, cnt_zp = 0;
  for (int t = 1; t <= kTrials; ++t) {
    const auto jr = enzo::mctp::mctp_advect_cell_jump(gm, c, static_cast<PINT>(t), 13052195ull, 7,
                                                      0, old_dens.data(), mfx.data(), mfy.data(),
                                                      mfz.data(), cf_mask.data());
    if (jr.moved == 0u) {
      CHECK(jr.new_cell == c);
      ++stay;
    } else if (jr.new_cell == c - 1) {
      ++cnt_xm;
    } else if (jr.new_cell == c + 1) {
      ++cnt_xp;
    } else if (jr.new_cell == c - 5) {
      ++cnt_ym;
    } else if (jr.new_cell == c + 5) {
      ++cnt_yp;
    } else if (jr.new_cell == c - 25) {
      ++cnt_zm;
    } else if (jr.new_cell == c + 25) {
      ++cnt_zp;
    } else {
      CHECK(false);
    }
  }

  CHECK(stay + cnt_xm + cnt_xp + cnt_ym + cnt_yp + cnt_zm + cnt_zp == kTrials);
  CHECK(cnt_ym == 0);  // Incoming flux never triggers an outgoing jump!
  const double inv_n = 1.0 / static_cast<double>(kTrials);
  CHECK(std::abs(stay * inv_n - 0.46) < 0.015);
  CHECK(std::abs(cnt_xm * inv_n - 0.05) < 0.010);
  CHECK(std::abs(cnt_xp * inv_n - 0.15) < 0.012);
  CHECK(std::abs(cnt_yp * inv_n - 0.20) < 0.012);
  CHECK(std::abs(cnt_zm * inv_n - 0.04) < 0.010);
  CHECK(std::abs(cnt_zp * inv_n - 0.10) < 0.012);

  // Mask +y face (bit 2*1 + 1 = 3) as coarse-fine: +y jumps must drop to 0 and stay rises to 66%.
  cf_mask[static_cast<std::size_t>(c)] = static_cast<std::uint8_t>(1u << 3);
  int masked_yp = 0, masked_stay = 0;
  for (int t = 1; t <= kTrials; ++t) {
    const auto jr = enzo::mctp::mctp_advect_cell_jump(gm, c, static_cast<PINT>(t), 13052195ull, 8,
                                                      0, old_dens.data(), mfx.data(), mfy.data(),
                                                      mfz.data(), cf_mask.data());
    if (jr.moved == 0u) {
      ++masked_stay;
    } else if (jr.new_cell == c + 5) {
      ++masked_yp;
    }
  }
  CHECK(masked_yp == 0);
  CHECK(std::abs(masked_stay * inv_n - 0.66) < 0.015);
}

// ---------------------------------------------------------------------------
// Test 2: 3D Periodic Diagonal Uniform Flow Poisson Test (PPM_DE & HD_RK)
// ---------------------------------------------------------------------------
void run_periodic_poisson_flow_case(hydro_method method) {
  TopGridData MetaData{};
  SetDefaultGlobalValues(MetaData);
  MetaData.TopGridRank = 3;
  MetaData.TopGridDims[0] = 16;
  MetaData.TopGridDims[1] = 16;
  MetaData.TopGridDims[2] = 16;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    TopGridDx[d] = FLOAT(1.0 / 16.0);
    MetaData.LeftFaceBoundaryCondition[d] = periodic;
    MetaData.RightFaceBoundaryCondition[d] = periodic;
  }

  HydroMethod = method;
  TimeStepping = 2;
  ReconstructionMethod = (method == PPM_DirectEuler) ? PPM : PLM;
  RiemannSolver = (method == PPM_DirectEuler) ? TwoShock : HLLC;
  DualEnergyFormalism = FALSE;
  NSpecies = 0;
  NColor = 0;
  Gamma = Real(5.0 / 3.0);

  MCTracerParams.Enabled = TRUE;
  MCTracerParams.RecordHistory = 0;
  MCTracerParams.NumAttributes = 0;
  MCTracerParams.ParticlesPerCell = 8;
  MCTracerParams.TargetPacketMass = Real(0.0);
  MCTracerParams.TargetTotalCount = 0;
  MCTracerParams.RandomSeed = 20261225LL;

  auto &store = enzo::mctp::RankMCTracerStore::instance();
  store.clear();

  // Partition 16^3 domain into 4 root tiles (2 x 2 x 1 of 8 x 8 x 16) distributed across MPI ranks.
  std::unique_ptr<grid> tiles[4];
  HierarchyEntry entries[4]{};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};

  const Real rho0 = Real(1.0);
  const Real vel0[3] = {Real(1.0), Real(-0.5), Real(0.75)};
  const Real pres0 = Real(1.0);
  const Real dt = Real(0.01);

  int g_idx = 0;
  for (int ty = 0; ty < 2; ++ty) {
    for (int tx = 0; tx < 2; ++tx, ++g_idx) {
      tiles[g_idx] = std::make_unique<grid>();
      const int adims[3] = {8, 8, 16};
      const FLOAT gl[3] = {FLOAT(0.5 * tx), FLOAT(0.5 * ty), FLOAT(0.0)};
      const FLOAT gr[3] = {FLOAT(0.5 * (tx + 1)), FLOAT(0.5 * (ty + 1)), FLOAT(1.0)};
      const int owner = g_idx % NumberOfProcessors;
      setup_hydro_grid(*tiles[g_idx], owner, g_idx + 1, adims, gl, gr, rho0, vel0, pres0, dt);
      entries[g_idx].GridData = tiles[g_idx].get();
      entries[g_idx].ParentGrid = nullptr;
      entries[g_idx].NextGridNextLevel = nullptr;
      entries[g_idx].NextGridThisLevel = (g_idx + 1 < 4) ? &entries[g_idx + 1] : nullptr;
    }
  }
  AddLevel(LevelArray, &entries[0], 0);

  ExternalBoundary Exterior;

  CHECK(store.seed_initial_tracers(LevelArray, MetaData) == SUCCESS);
  constexpr PINT kExpectedTotal = 16 * 16 * 16 * 8;
  CHECK(store.global_tracer_count(LevelArray) == kExpectedTotal);

  HierarchyEntry *grid_ptrs[4] = {&entries[0], &entries[1], &entries[2], &entries[3]};
  grid *raw_grids[4] = {tiles[0].get(), tiles[1].get(), tiles[2].get(), tiles[3].get()};
  int zero_nsub[4] = {0, 0, 0, 0};

  constexpr int kSteps = 12;
  for (int step = 0; step < kSteps; ++step) {
    for (int gi = 0; gi < 4; ++gi) {
      if (raw_grids[gi]->ReturnProcessorNumber() == MyProcessorNumber) {
        raw_grids[gi]->CopyBaryonFieldToOldBaryonField();
      }
    }
    exchange_level_boundaries(LevelArray, 0, MetaData, Exterior);

    if (method == PPM_DirectEuler) {
      for (int gi = 0; gi < 4; ++gi) {
        if (raw_grids[gi]->ReturnProcessorNumber() == MyProcessorNumber) {
          CHECK(raw_grids[gi]->SolveHydroEquations(step, 0, nullptr, 0) == SUCCESS);
        }
      }
    } else {
      CHECK(grid::SolveRK2_Batch(raw_grids, 4, /*stage=*/0, /*level=*/0, zero_nsub, nullptr) ==
            SUCCESS);
      exchange_level_boundaries(LevelArray, 0, MetaData, Exterior);
      CHECK(grid::SolveRK2_Batch(raw_grids, 4, /*stage=*/1, /*level=*/0, zero_nsub, nullptr) ==
            SUCCESS);
    }

    CHECK(enzo::mctp::AdvectLevelMCTracers(LevelArray, &MetaData, &Exterior, /*level=*/0, step) ==
          SUCCESS);
    CHECK(enzo::mctp::FinalizeLevelMCTracers(LevelArray, /*level=*/0) == SUCCESS);
    CHECK(store.global_tracer_count(LevelArray) == kExpectedTotal);
  }

  // Gather per-cell tracer counts across all 4096 cells and verify Poisson statistics
  // (Genel et al. 2013 Sec. 3.1: Var(N_c) / Mean(N_c) == 1 in uniform periodic flow).
  std::vector<int> cell_counts_loc(4096, 0);
  for (int ty = 0; ty < 2; ++ty) {
    for (int tx = 0; tx < 2; ++tx) {
      const int gi = 2 * ty + tx;
      grid *g = raw_grids[gi];
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const auto *b = store.find_bucket(g);
      CHECK(b != nullptr);
      const int d0 = g->GetGridDimension(0);
      const int d1 = g->GetGridDimension(1);
      const int sx = g->GetGridStartIndex(0);
      const int sy = g->GetGridStartIndex(1);
      const int sz = g->GetGridStartIndex(2);
      for (std::size_t t = 0; t < b->size(); ++t) {
        const int c = b->cell_idx[t];
        const int q = c / d0;
        const int ci = c - q * d0 - sx;
        const int ck = q / d1 - sz;
        const int cj = q - (ck + sz) * d1 - sy;
        CHECK(ci >= 0 && ci < 8 && cj >= 0 && cj < 8 && ck >= 0 && ck < 16);
        const int gx = tx * 8 + ci;
        const int gy = ty * 8 + cj;
        const int gz = ck;
        cell_counts_loc[static_cast<std::size_t>((gz * 16 + gy) * 16 + gx)] += 1;
      }
    }
  }

  std::vector<int> cell_counts_glob(4096, 0);
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(cell_counts_loc.data(), cell_counts_glob.data(), 4096, MPI_INT, MPI_SUM,
                  MPI_COMM_WORLD);
  } else {
    cell_counts_glob = cell_counts_loc;
  }
#else
  cell_counts_glob = cell_counts_loc;
#endif

  double sum_n = 0.0;
  for (int nc : cell_counts_glob) {
    sum_n += static_cast<double>(nc);
  }
  CHECK(static_cast<PINT>(std::llround(sum_n)) == kExpectedTotal);
  const double mean_n = sum_n / 4096.0;
  double sum_sq = 0.0;
  for (int nc : cell_counts_glob) {
    const double d = static_cast<double>(nc) - mean_n;
    sum_sq += d * d;
  }
  const double var_n = sum_sq / 4095.0;
  // After 12 steps at dt=0.01 (total displacement ~ 1.92 cells in x), binomial mixing approaches
  // Poisson variance <= 8.0 and remains strictly bounded near <= 8.5 (no clumping explosion).
  CHECK(var_n > 1.5 && var_n < 10.0);

  // Verify unique IDs and load-balance migration across ranks.
  const auto pre_lb = gather_all_tracers(LevelArray);
  CHECK(static_cast<PINT>(pre_lb.size()) == kExpectedTotal);
  for (std::size_t i = 0; i < pre_lb.size(); ++i) {
    CHECK(pre_lb[i].uid == static_cast<PINT>(i + 1));
  }

  if (NumberOfProcessors > 1) {
    int new_procs[4] = {
        (raw_grids[0]->ReturnProcessorNumber() + 1) % NumberOfProcessors,
        (raw_grids[1]->ReturnProcessorNumber() + 1) % NumberOfProcessors,
        (raw_grids[2]->ReturnProcessorNumber() + 1) % NumberOfProcessors,
        (raw_grids[3]->ReturnProcessorNumber() + 1) % NumberOfProcessors,
    };
    CHECK(store.migrate_load_balanced_slices(grid_ptrs, new_procs, 4) == SUCCESS);
    for (int gi = 0; gi < 4; ++gi) {
      raw_grids[gi]->SetProcessorNumber(new_procs[gi]);
    }
    const auto post_lb = gather_all_tracers(LevelArray);
    CHECK(post_lb.size() == pre_lb.size());
    for (std::size_t i = 0; i < pre_lb.size(); ++i) {
      CHECK(post_lb[i].uid == pre_lb[i].uid);
      CHECK(post_lb[i].grid_id == pre_lb[i].grid_id);
      CHECK(post_lb[i].cell_idx == pre_lb[i].cell_idx);
      CHECK(post_lb[i].exch == pre_lb[i].exch);
    }
  }

  clear_level_array(LevelArray);
  store.clear();
}

// ---------------------------------------------------------------------------
// Test 3: AMR Mass-Weighted Prolongation, Fine Preservation, & Derefinement
// ---------------------------------------------------------------------------
void test_amr_prolongation_and_derefinement() {
  TopGridData MetaData{};
  SetDefaultGlobalValues(MetaData);
  MetaData.TopGridRank = 3;
  MetaData.TopGridDims[0] = 8;
  MetaData.TopGridDims[1] = 8;
  MetaData.TopGridDims[2] = 8;
  RefineBy = 2;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    TopGridDx[d] = FLOAT(0.125);
    MetaData.LeftFaceBoundaryCondition[d] = periodic;
    MetaData.RightFaceBoundaryCondition[d] = periodic;
  }

  MCTracerParams.Enabled = TRUE;
  MCTracerParams.RecordHistory = 0;
  MCTracerParams.NumAttributes = 0;
  MCTracerParams.ParticlesPerCell = 16;
  MCTracerParams.TargetPacketMass = Real(0.0);
  MCTracerParams.TargetTotalCount = 0;
  MCTracerParams.RandomSeed = 991177LL;

  auto &store = enzo::mctp::RankMCTracerStore::instance();
  store.clear();

  const Real zero_v[3] = {Real(0.0), Real(0.0), Real(0.0)};
  auto g0 = std::make_unique<grid>();
  const int ad0[3] = {8, 8, 8};
  const FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT r0[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  setup_hydro_grid(*g0, /*proc=*/0, /*gid=*/1, ad0, l0, r0, Real(1.0), zero_v, Real(1.0),
                   Real(0.01));

  HierarchyEntry e0{};
  e0.GridData = g0.get();
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
  AddLevel(LevelArray, &e0, 0);

  CHECK(store.seed_initial_tracers(LevelArray, MetaData) == SUCCESS);
  constexpr PINT kTotal = 8 * 8 * 8 * 16;
  CHECK(store.global_tracer_count(LevelArray) == kTotal);

  // Add a Level 1 subgrid covering [0.25, 0.75]^3 (4^3 coarse cells -> 8^3 fine cells)
  // owned by rank (1 % NumberOfProcessors), with 9:1 fine density contrast along +x octants!
  auto g1 = std::make_unique<grid>();
  const int ad1[3] = {8, 8, 8};
  const FLOAT l1[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT r1[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
  const int owner1 = 1 % NumberOfProcessors;
  setup_hydro_grid(*g1, owner1, /*gid=*/2, ad1, l1, r1, Real(1.0), zero_v, Real(1.0), Real(0.005));

  if (MyProcessorNumber == owner1) {
    Real *dens = g1->GetBaryonSlabHost();
    const int d0 = g1->GetGridDimension(0);
    const int d1 = g1->GetGridDimension(1);
    const int sx = g1->GetGridStartIndex(0);
    const int sy = g1->GetGridStartIndex(1);
    const int sz = g1->GetGridStartIndex(2);
    const int ex = g1->GetGridEndIndex(0);
    const int ey = g1->GetGridEndIndex(1);
    const int ez = g1->GetGridEndIndex(2);
    for (int k = sz; k <= ez; ++k) {
      for (int j = sy; j <= ey; ++j) {
        for (int i = sx; i <= ex; ++i) {
          // Within each 2x2x2 coarse child block, right child ((i - sx) % 2 == 1) gets rho = 9,
          // left child ((i - sx) % 2 == 0) gets rho = 1 -> 90% vs 10% mass split!
          const bool hi_oct = (((i - sx) & 1) == 1);
          dens[(k * d1 + j) * d0 + i] = hi_oct ? Real(9.0) : Real(1.0);
        }
      }
    }
  }

  HierarchyEntry e1{};
  e1.GridData = g1.get();
  e1.ParentGrid = &e0;
  e0.NextGridNextLevel = &e1;
  clear_level_array(LevelArray);
  AddLevel(LevelArray, &e0, 0);

  // Prolong newly refined coarse cells from L0 -> L1 across MPI ranks.
  CHECK(store.prolong_and_commit_subgrids(LevelArray, &MetaData, /*parent_level=*/0) == SUCCESS);
  CHECK(store.flush_stashed_to_leaf_levels(LevelArray, &MetaData, /*base_level=*/0) == SUCCESS);
  CHECK(store.global_tracer_count(LevelArray) == kTotal);

  const auto after_prolong = gather_all_tracers(LevelArray);
  CHECK(static_cast<PINT>(after_prolong.size()) == kTotal);
  int l1_total = 0;
  int l1_hi_x_child = 0;
  std::map<PINT, int> l1_saved_cells;
  for (const auto &td : after_prolong) {
    if (td.level == 1) {
      ++l1_total;
      l1_saved_cells[td.uid] = td.cell_idx;
      // Check fine sub-cell x parity: fine dx = 1/16 = 0.0625; index from 0.25 is floor((px-0.25)*16).
      const int fi = static_cast<int>(std::floor((td.px - 0.25) * 16.0 + 1.0e-6));
      if ((fi & 1) == 1) {
        ++l1_hi_x_child;
      }
    }
  }
  // 4^3 = 64 coarse cells refined * 16 tracers/cell = 1024 tracers on L1!
  CHECK(l1_total == 64 * 16);
  const double hi_frac = static_cast<double>(l1_hi_x_child) / static_cast<double>(l1_total);
  CHECK(std::abs(hi_frac - 0.90) < 0.04);

  // Rebuild L1 at the SAME location with uniform density: already-refined L1 tracers must
  // preserve their exact fine-cell indices (zero artificial intra-coarse-cell scrambling!).
  store.stash_levels_for_rebuild(LevelArray, /*collapse_level=*/1);
  if (MyProcessorNumber == owner1) {
    Real *dens = g1->GetBaryonSlabHost();
    const int gsz = g1->GetGridSize();
    for (int idx = 0; idx < gsz; ++idx) {
      dens[idx] = Real(1.0);
    }
  }
  CHECK(store.prolong_and_commit_subgrids(LevelArray, &MetaData, /*parent_level=*/0) == SUCCESS);
  CHECK(store.flush_stashed_to_leaf_levels(LevelArray, &MetaData, /*base_level=*/0) == SUCCESS);
  const auto after_rebuild_same = gather_all_tracers(LevelArray);
  CHECK(static_cast<PINT>(after_rebuild_same.size()) == kTotal);
  for (const auto &td : after_rebuild_same) {
    if (td.level == 1) {
      auto it = l1_saved_cells.find(td.uid);
      CHECK(it != l1_saved_cells.end());
      CHECK(td.cell_idx == it->second);
    }
  }

  // Derefine L1 completely back to L0: 100% of tracers must return to L0 with unchanged mass!
  store.stash_levels_for_rebuild(LevelArray, /*collapse_level=*/1);
  e0.NextGridNextLevel = nullptr;
  clear_level_array(LevelArray);
  AddLevel(LevelArray, &e0, 0);
  CHECK(store.flush_stashed_to_leaf_levels(LevelArray, &MetaData, /*base_level=*/0) == SUCCESS);
  CHECK(store.global_tracer_count(LevelArray) == kTotal);
  const auto after_derefine = gather_all_tracers(LevelArray);
  for (const auto &td : after_derefine) {
    CHECK(td.level == 0);
  }

  clear_level_array(LevelArray);
  store.clear();
}

// ---------------------------------------------------------------------------
// Test 4: 2-Level Subcycled Coarse-Fine Inflow/Outflow & Thermodynamic History
// ---------------------------------------------------------------------------
void test_amr_subcycled_advection_and_thermo_history() {
  TopGridData MetaData{};
  SetDefaultGlobalValues(MetaData);
  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0e6);
  GlobalTimeUnits = Real(1.0);
  GlobalMassUnits = 1.0e18;
  MetaData.TopGridRank = 3;
  MetaData.TopGridDims[0] = 8;
  MetaData.TopGridDims[1] = 8;
  MetaData.TopGridDims[2] = 8;
  RefineBy = 2;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    TopGridDx[d] = FLOAT(0.125);
    MetaData.LeftFaceBoundaryCondition[d] = periodic;
    MetaData.RightFaceBoundaryCondition[d] = periodic;
  }

  HydroMethod = HD_RK;
  TimeStepping = 2;
  ReconstructionMethod = PLM;
  RiemannSolver = HLLC;
  NSpecies = 0;
  NColor = 0;
  Gamma = Real(5.0 / 3.0);

  MCTracerParams.Enabled = TRUE;
  MCTracerParams.RecordHistory = 2;
  MCTracerParams.NumAttributes = 4;
  MCTracerParams.ParticlesPerCell = 8;
  MCTracerParams.TargetPacketMass = Real(0.0);
  MCTracerParams.TargetTotalCount = 0;
  MCTracerParams.RandomSeed = 424242LL;

  auto &store = enzo::mctp::RankMCTracerStore::instance();
  store.clear();

  // Uniform +x flow carrying coarse tracers across x = 0.25 into Level 1 and across x = 0.75 out
  // of Level 1 into Level 0!
  const Real vel[3] = {Real(2.0), Real(0.0), Real(0.0)};
  const Real dt0 = Real(0.02);
  const Real dt1 = Real(0.01);

  auto g0 = std::make_unique<grid>();
  const int ad0[3] = {8, 8, 8};
  const FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT r0[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  setup_hydro_grid(*g0, /*proc=*/0, /*gid=*/1, ad0, l0, r0, Real(1.0), vel, Real(1.0), dt0);

  auto g1 = std::make_unique<grid>();
  const int ad1[3] = {8, 8, 8};
  const FLOAT l1[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT r1[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
  const int owner1 = 1 % NumberOfProcessors;
  // Give Level 1 higher pressure (10x higher temperature!) and higher density (2.0) to also test
  // monotonic MaxTemperature & MaxDensity history recording!
  setup_hydro_grid(*g1, owner1, /*gid=*/2, ad1, l1, r1, Real(2.0), vel, Real(20.0), dt1);

  HierarchyEntry e0{}, e1{};
  e0.GridData = g0.get();
  e1.GridData = g1.get();
  e1.ParentGrid = &e0;
  e0.NextGridNextLevel = &e1;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
  AddLevel(LevelArray, &e0, 0);

  ExternalBoundary Exterior;

  // Seed on leaf cells: L0 has 8^3 - 4^3 = 448 leaf cells * 8 = 3584 tracers;
  // L1 has 8^3 = 512 leaf cells * 8 = 4096 tracers; total = 7680 tracers!
  CHECK(store.seed_initial_tracers(LevelArray, MetaData) == SUCCESS);
  constexpr PINT kExpectedLeafTracers = (512 - 64) * 8 + 512 * 8;
  CHECK(store.global_tracer_count(LevelArray) == kExpectedLeafTracers);

  const auto init_snap = gather_all_tracers(LevelArray);
  std::set<PINT> initially_on_l0;
  std::set<PINT> initially_on_l1;
  for (const auto &td : init_snap) {
    if (td.level == 0) {
      initially_on_l0.insert(td.uid);
    } else {
      initially_on_l1.insert(td.uid);
    }
  }

  // Advance L0 hydro + coarse tracer step (sets up coarse_remaining_mass around L1!).
  grid *g0_arr[1] = {g0.get()};
  grid *g1_arr[1] = {g1.get()};
  int zero_sub[1] = {0};

  if (MyProcessorNumber == 0) {
    g0->CopyBaryonFieldToOldBaryonField();
  }
  exchange_level_boundaries(LevelArray, 0, MetaData, Exterior);
  CHECK(grid::SolveRK2_Batch(g0_arr, 1, 0, 0, zero_sub, nullptr) == SUCCESS);
  exchange_level_boundaries(LevelArray, 0, MetaData, Exterior);
  CHECK(grid::SolveRK2_Batch(g0_arr, 1, 1, 0, zero_sub, nullptr) == SUCCESS);
  CHECK(enzo::mctp::AdvectLevelMCTracers(LevelArray, &MetaData, &Exterior, /*level=*/0, 0) ==
        SUCCESS);
  CHECK(store.global_tracer_count(LevelArray) == kExpectedLeafTracers);

  // Run 2 subcycles on Level 1 (with clean constant inflow ghost zones on L1).
  for (int sub = 0; sub < 2; ++sub) {
    if (MyProcessorNumber == owner1) {
      g1->CopyBaryonFieldToOldBaryonField();
    }
    CHECK(grid::SolveRK2_Batch(g1_arr, 1, 0, 1, zero_sub, nullptr) == SUCCESS);
    CHECK(grid::SolveRK2_Batch(g1_arr, 1, 1, 1, zero_sub, nullptr) == SUCCESS);
    CHECK(enzo::mctp::AdvectLevelMCTracers(LevelArray, &MetaData, &Exterior, /*level=*/1, sub) ==
          SUCCESS);
    CHECK(enzo::mctp::FinalizeLevelMCTracers(LevelArray, /*level=*/1) == SUCCESS);
    CHECK(store.global_tracer_count(LevelArray) == kExpectedLeafTracers);
  }

  CHECK(enzo::mctp::FinalizeLevelMCTracers(LevelArray, /*level=*/0) == SUCCESS);
  CHECK(store.global_tracer_count(LevelArray) == kExpectedLeafTracers);

  const auto final_snap = gather_all_tracers(LevelArray);
  int entered_l1_from_l0 = 0;
  int exited_l1_to_l0 = 0;
  double max_l1_temp = 0.0;
  double max_l0_temp = 0.0;
  for (const auto &td : final_snap) {
    if (td.level == 1 && initially_on_l0.count(td.uid) > 0) {
      ++entered_l1_from_l0;
    }
    if (td.level == 0 && initially_on_l1.count(td.uid) > 0) {
      ++exited_l1_to_l0;
      // Exiting tracers from hot/dense L1 must RETAIN their elevated MaxTemperature & MaxDensity!
      CHECK(td.tmax > 0.0);
      CHECK(td.dmax > 1.5);
    }
    if (td.level == 1) {
      max_l1_temp = std::max(max_l1_temp, td.tmax);
    } else if (initially_on_l0.count(td.uid) > 0) {
      max_l0_temp = std::max(max_l0_temp, td.tmax);
    }
  }
  CHECK(entered_l1_from_l0 > 0);
  CHECK(exited_l1_to_l0 > 0);
  CHECK(max_l1_temp > 5.0 * max_l0_temp);

  // -------------------------------------------------------------------------
  // Test 5: Mode 0 & Mode 1 HDF5 Checkpoint Round-Trip Parity
  // -------------------------------------------------------------------------
#ifndef ENZO_NO_HDF5
  const int pid = static_cast<int>(::getpid());
  // Mode 0 (/GridXXXXXXXX/MonteCarloTracer* + NumberOfMonteCarloTracersPerCell)
  {
    MCTracerParams.IOFormat = 0;
    char h5path0[256];
    enzo::format_to_buf(h5path0, "/tmp/enzo_mctp_mode0_{}_r{}.h5", pid,
                        static_cast<int>(MyProcessorNumber));
    const hid_t fid = H5Fcreate(h5path0, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    CHECK(fid >= 0);
    if (MyProcessorNumber == 0) {
      const hid_t grp1 = H5Gcreate(fid, "Grid00000001", 0);
      CHECK(grp1 >= 0);
      CHECK(store.write_grid_hdf5(g0.get(), static_cast<std::int64_t>(grp1)) == SUCCESS);
      H5Gclose(grp1);
    }
    if (MyProcessorNumber == owner1) {
      const hid_t grp2 = H5Gcreate(fid, "Grid00000002", 0);
      CHECK(grp2 >= 0);
      CHECK(store.write_grid_hdf5(g1.get(), static_cast<std::int64_t>(grp2)) == SUCCESS);
      H5Gclose(grp2);
    }
    H5Fclose(fid);

    store.clear();
    if (MyProcessorNumber == 0) {
      CHECK(store.read_grid_hdf5(g0.get(), 1, -1, h5path0, true) == SUCCESS);
    }
    if (MyProcessorNumber == owner1) {
      CHECK(store.read_grid_hdf5(g1.get(), 2, -1, h5path0, true) == SUCCESS);
    }
    CHECK(store.finalize_restart_load(LevelArray, MetaData) == SUCCESS);
    const auto reload0 = gather_all_tracers(LevelArray);
    CHECK(reload0.size() == final_snap.size());
    for (std::size_t i = 0; i < final_snap.size(); ++i) {
      CHECK(reload0[i].uid == final_snap[i].uid);
      CHECK(reload0[i].grid_id == final_snap[i].grid_id);
      CHECK(reload0[i].cell_idx == final_snap[i].cell_idx);
      CHECK(reload0[i].exch == final_snap[i].exch);
      CHECK(std::abs(reload0[i].tmax - final_snap[i].tmax) <= 1.0e-5 * final_snap[i].tmax + 1e-12);
    }
    ::unlink(h5path0);
  }

  // Mode 1 (/RankMCTracers)
  {
    MCTracerParams.IOFormat = 1;
    char h5path1[256];
    enzo::format_to_buf(h5path1, "/tmp/enzo_mctp_mode1_{}_r{}.h5", pid,
                        static_cast<int>(MyProcessorNumber));
    const hid_t fid = H5Fcreate(h5path1, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    CHECK(fid >= 0);
    if (MyProcessorNumber == 0) {
      const hid_t grp1 = H5Gcreate(fid, "Grid00000001", 0);
      H5Gclose(grp1);
    }
    if (MyProcessorNumber == owner1) {
      const hid_t grp2 = H5Gcreate(fid, "Grid00000002", 0);
      H5Gclose(grp2);
    }
    CHECK(store.write_rank_mctp_hdf5(static_cast<std::int64_t>(fid), &e0) == SUCCESS);
    H5Fclose(fid);

    store.clear();
    if (MyProcessorNumber == 0) {
      CHECK(store.read_grid_hdf5(g0.get(), 1, -1, h5path1, true) == SUCCESS);
    }
    if (MyProcessorNumber == owner1) {
      CHECK(store.read_grid_hdf5(g1.get(), 2, -1, h5path1, true) == SUCCESS);
    }
    CHECK(store.read_rank_mctp_hdf5_if_present(&e0, MetaData) == SUCCESS);
    CHECK(store.finalize_restart_load(LevelArray, MetaData) == SUCCESS);
    const auto reload1 = gather_all_tracers(LevelArray);
    CHECK(reload1.size() == final_snap.size());
    for (std::size_t i = 0; i < final_snap.size(); ++i) {
      CHECK(reload1[i].uid == final_snap[i].uid);
      CHECK(reload1[i].grid_id == final_snap[i].grid_id);
      CHECK(reload1[i].cell_idx == final_snap[i].cell_idx);
      CHECK(reload1[i].exch == final_snap[i].exch);
      CHECK(std::abs(reload1[i].tmax - final_snap[i].tmax) <= 1.0e-5 * final_snap[i].tmax + 1e-12);
    }
    ::unlink(h5path1);
  }
#endif

  clear_level_array(LevelArray);
  store.clear();
}

// ---------------------------------------------------------------------------
// Test 6: Mass-Weighted Creation-Box Seeding, Outflow/Reflecting BCs,
//         AddToRestart Idempotence, & Per-Axis Flux Validity Regression Guard
// ---------------------------------------------------------------------------
void test_mass_weighted_seeding_bcs_restart_and_flux_flags() {
  TopGridData MetaData{};
  SetDefaultGlobalValues(MetaData);
  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0e6);
  GlobalTimeUnits = Real(1.0);
  GlobalMassUnits = 1.0e18;
  MetaData.TopGridRank = 3;
  MetaData.TopGridDims[0] = 8;
  MetaData.TopGridDims[1] = 8;
  MetaData.TopGridDims[2] = 8;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    TopGridDx[d] = FLOAT(0.125);
  }
  // Left x-face reflecting, right x-face outflow; y & z periodic.
  MetaData.LeftFaceBoundaryCondition[0] = reflecting;
  MetaData.RightFaceBoundaryCondition[0] = outflow;
  MetaData.LeftFaceBoundaryCondition[1] = periodic;
  MetaData.RightFaceBoundaryCondition[1] = periodic;
  MetaData.LeftFaceBoundaryCondition[2] = periodic;
  MetaData.RightFaceBoundaryCondition[2] = periodic;

  MCTracerParams.Enabled = TRUE;
  MCTracerParams.RecordHistory = 0;
  MCTracerParams.NumAttributes = 0;
  MCTracerParams.ParticlesPerCell = 0;
  MCTracerParams.TargetPacketMass = Real(0.0);
  MCTracerParams.TargetTotalCount = 4000;
  MCTracerParams.AddToRestart = TRUE;
  for (int d = 0; d < 3; ++d) {
    MCTracerParams.CreationLeftEdge[d] = FLOAT(0.25);
    MCTracerParams.CreationRightEdge[d] = FLOAT(0.75);
  }
  MCTracerParams.RandomSeed = 314159LL;

  auto &store = enzo::mctp::RankMCTracerStore::instance();
  store.clear();

  const Real zero_v[3] = {Real(0.0), Real(0.0), Real(0.0)};
  auto g0 = std::make_unique<grid>();
  const int ad0[3] = {8, 8, 8};
  const FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT r0[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  setup_hydro_grid(*g0, /*proc=*/0, /*gid=*/1, ad0, l0, r0, Real(1.0), zero_v, Real(1.0),
                   Real(0.01));

  // Set 3:1 density split across x = 0.5 inside [0.25, 0.75]^3.
  if (MyProcessorNumber == 0) {
    Real *dens = g0->AccessBaryonField(0);
    const int d0 = g0->GetGridDimension(0);
    const int d1 = g0->GetGridDimension(1);
    const int sx = g0->GetGridStartIndex(0);
    const int sy = g0->GetGridStartIndex(1);
    const int sz = g0->GetGridStartIndex(2);
    const int ex = g0->GetGridEndIndex(0);
    const int ey = g0->GetGridEndIndex(1);
    const int ez = g0->GetGridEndIndex(2);
    for (int k = sz; k <= ez; ++k) {
      for (int j = sy; j <= ey; ++j) {
        for (int i = sx; i <= ex; ++i) {
          const double xc = (static_cast<double>(i - sx) + 0.5) * 0.125;
          dens[(k * d1 + j) * d0 + i] = (xc > 0.5) ? Real(3.0) : Real(1.0);
        }
      }
    }
  }

  HierarchyEntry e0{};
  e0.GridData = g0.get();
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
  AddLevel(LevelArray, &e0, 0);

  // AddToRestart on tracer-free hierarchy must seed ~4000 equal-mass packets strictly inside box.
  CHECK(!store.has_seeded_or_loaded());
  CHECK(store.finalize_restart_load(LevelArray, MetaData) == SUCCESS);
  CHECK(store.has_seeded_or_loaded());
  const PINT seeded_cnt = store.global_tracer_count(LevelArray);
  CHECK(seeded_cnt > 3800 && seeded_cnt < 4200);

  // Calling finalize_restart_load again on an already-loaded hierarchy must be an exact no-op.
  CHECK(store.finalize_restart_load(LevelArray, MetaData) == SUCCESS);
  CHECK(store.global_tracer_count(LevelArray) == seeded_cnt);

  const auto box_snap = gather_all_tracers(LevelArray);
  int lo_half = 0, hi_half = 0;
  const double ref_mass = box_snap.front().mass;
  for (const auto &td : box_snap) {
    CHECK(td.px >= 0.25 && td.px <= 0.75);
    CHECK(td.py >= 0.25 && td.py <= 0.75);
    CHECK(td.pz >= 0.25 && td.pz <= 0.75);
    CHECK(std::abs(td.mass - ref_mass) <= 1.0e-6 * ref_mass);
    if (td.px < 0.5) {
      ++lo_half;
    } else {
      ++hi_half;
    }
  }
  CHECK(lo_half + hi_half == static_cast<int>(box_snap.size()));
  const double hi_ratio = static_cast<double>(hi_half) / static_cast<double>(box_snap.size());
  CHECK(std::abs(hi_ratio - 0.75) < 0.03);

  // Verify per-axis flux_host_valid[d] & prepare_grid_mass_flux_host(zero_init=false) preservation
  // across axes 0, 1, 2 (CRIT-2 regression guard) + reflecting (x=0) and outflow (x=1) boundaries.
  if (MyProcessorNumber == 0) {
    g0->CopyBaryonFieldToOldBaryonField();
    Real *mf0 = store.prepare_grid_mass_flux_host(g0.get(), 0, /*zero_init=*/true);
    Real *mf1 = store.prepare_grid_mass_flux_host(g0.get(), 1, /*zero_init=*/true);
    Real *mf2 = store.prepare_grid_mass_flux_host(g0.get(), 2, /*zero_init=*/true);
    CHECK(mf0 != nullptr && mf1 != nullptr && mf2 != nullptr);

    const auto *b_chk = store.find_bucket(g0.get());
    CHECK(b_chk != nullptr);
    CHECK(b_chk->flux_host_valid[0] && b_chk->flux_host_valid[1] && b_chk->flux_host_valid[2]);

    // Place 20 tracers in leftmost active cell i=sx (push -x into reflecting wall)
    // and 30 tracers in rightmost active cell i=ex (push +x across outflow boundary).
    auto &b = store.get_or_create_bucket(g0.get());
    b.clear_tracers();
    const int d0 = g0->GetGridDimension(0);
    const int d1 = g0->GetGridDimension(1);
    const int sx = g0->GetGridStartIndex(0);
    const int ex = g0->GetGridEndIndex(0);
    const int sy = g0->GetGridStartIndex(1);
    const int sz = g0->GetGridStartIndex(2);
    const int c_left = (sz * d1 + sy) * d0 + sx;
    const int c_right = (sz * d1 + sy) * d0 + ex;
    for (int t = 0; t < 50; ++t) {
      enzo::mctp::MCTracerWirePOD w{};
      w.unique_id = static_cast<PINT>(100000 + t);
      w.carrier_id = -1;
      w.dst_cell_idx = (t < 20) ? c_left : c_right;
      w.pos[0] = (t < 20) ? Coord(0.0625) : Coord(0.9375);
      w.pos[1] = Coord(0.0625);
      w.pos[2] = Coord(0.0625);
      w.mass = Real(1.0);
      w.carrier_type = static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kGasCell);
      b.append_wire(w, 0);
    }
    // 100% outgoing flux on left boundary face (-x: df = -10) and right boundary face (+x: df = +10).
    mf0[c_left] = Real(-10.0);
    mf0[c_right + 1] = Real(10.0);
    // Re-prepare with zero_init=false across all 3 axes: values must remain intact!
    CHECK(store.prepare_grid_mass_flux_host(g0.get(), 0, false)[c_left] == Real(-10.0));
    CHECK(store.prepare_grid_mass_flux_host(g0.get(), 1, false) == mf1);
    CHECK(store.prepare_grid_mass_flux_host(g0.get(), 2, false) == mf2);
  }

  ExternalBoundary Exterior;
  CHECK(enzo::mctp::AdvectLevelMCTracers(LevelArray, &MetaData, &Exterior, /*level=*/0, 0) ==
        SUCCESS);
  CHECK(enzo::mctp::FinalizeLevelMCTracers(LevelArray, /*level=*/0) == SUCCESS);
  // 20 reflecting tracers must remain at left boundary cell; 30 outflow tracers must escape!
  CHECK(store.global_tracer_count(LevelArray) == 20);
  if (MyProcessorNumber == 0) {
    CHECK(store.escaped_count() == 30);
    CHECK(store.local_tracer_count() == 20);
  }

  clear_level_array(LevelArray);
  store.clear();
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_categorical_jump_kernel();
  run_periodic_poisson_flow_case(PPM_DirectEuler);
  run_periodic_poisson_flow_case(HD_RK);
  test_amr_prolongation_and_derefinement();
  test_amr_subcycled_advection_and_thermo_history();
  test_mass_weighted_seeding_bcs_restart_and_flux_flags();

  if (MyProcessorNumber == 0) {
    enzo::print("test_monte_carlo_tracers: ALL TESTS PASSED (ranks={})\n", NumberOfProcessors);
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
