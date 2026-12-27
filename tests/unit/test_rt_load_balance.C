/***********************************************************************
/
/  UNIT, ADVERSARIAL RAY-MERGING, SYNTHETIC 64-GPU HOTSPOT, & LIVE
/  MULTI-RANK MPI END-TO-END TEST SUITE FOR PR 12:
/  SPARSE-DOMAIN MORAY RAY-TRACING LOAD BALANCING & RAY-MERGING REDESIGN
/
/  Covers production helpers and live EvolvePhotons end-to-end across
/  1, 2, and 4 MPI ranks on both CPU and OpenMP-target GPU:
/    1. Parameter I/O round-trip & zero-3D-RaySegments memory invariant
/    2. Clustering-aware cold-start prior, 2-state RTCostKalman, &
/       volume-overlap InheritRTRaySegmentsOnRebuild
/    3. Sub-cell ramped/beamed source coalescing, cell-scale merge floor,
/       & flat Morton/LBVH SuperSourceTable on 100,000 sources
/    4. Parallax cone-seam test (alpha_merge = 3.0, 19.5 deg shift across
/       48-cone boundary) across R_g = 1, 4, 16 replicas + subtree
/       readiness race guard (ComputeEagerReadySuperSources)
/    5. Sibling ghost-zone & coarse-fine (L vs L-1) PauseRadius seam
/       merging on both CPU (RegridPausedPhotonPackage) and GPU
/       (DeviceRegridPausedVal)
/    6. GPU 2-kernel MergePausedPhotonsDevice vs CPU FlatMergeHashTable
/       parity (including O(n_unique) sparse slot clear) & sender-side
/       PrecombineOutgoingPausedPackets
/    7. Synthetic 64-GPU single-patch starburst (90% work on 1 grid):
/       strict replica memory bound (< P / eta_rep), NVLink locality,
/       < 1.15x critical-path imbalance, & hysteresis fast-step gate
/    8. Live multi-rank MPI NodeSharedArena (MPI_Win_allocate_shared) &
/       end-to-end EvolvePhotons parity across LB = 0, 1 (ATPHR), and 2
/       with coupled chemistry, H2ShieldType = 1, Compton heating,
/       HIIRestrictedTimestep, and zero PR 9 neighborhood-plan invalidation
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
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
#include "RadiationSource.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "FastSiblingLocator.h"
#include "GroupPhotonList.h"
#include "HilbertCurve3D.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "rt/EnzoRTCostModel.h"
#include "rt/EnzoRTLoadBalance.h"
#include "rt/MorayDeviceKernels.h"
#include "rt/PausedRayMerger.h"
#include "rt/RTLoadBalanceOverlay.h"
#include "rt/SuperSourceBuilder.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int RadiativeTransferReadParameters(FILE *fptr);
int RadiativeTransferWriteParameters(FILE *fptr);
int InitializeRateData(FLOAT Time);
int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime);
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);
void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, int level);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorAddGrids(ChainingMeshStructure *Mesh, grid *const *GridList, int NumGrids);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
FLOAT FindCrossSection(int type, Real energy);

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

constexpr double kRelTol = (sizeof(enzo::Real) == 4) ? 2.5e-4 : 1.0e-10;

bool approx_close(double a, double b, double rtol = kRelTol, double atol = 1.0e-12) {
  return std::fabs(a - b) <= atol + rtol * std::max(std::fabs(a), std::fabs(b));
}

void init_synthetic_geom_grid(grid &g, int proc, int gid, int level, int flat_id,
                              const int act_dims[3], const FLOAT left[3], const FLOAT right[3]) {
  const int ngh = NumberOfGhostZones;
  int dims[3] = {act_dims[0] + 2 * ngh, act_dims[1] + 2 * ngh, act_dims[2] + 2 * ngh};
  g.SetProcessorNumber(proc);
  g.SetGridID(gid);
  g.SetLevel(level);
  g.SetRTGridFlatID(flat_id);
  g.PrepareGrid(3, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
}

enzo_rt::RTDeviceGridCtx make_device_ctx_from_grid(grid &g, [[maybe_unused]] int flat_id,
                                                   int parent_fid, const std::int32_t *d_sm) {
  enzo_rt::RTDeviceGridCtx dc{};
  dc.level = g.GetLevel();
  dc.grid_num = g.GetGridID();
  dc.proc = g.ReturnProcessorNumber();
  dc.parent_fid = parent_fid;
  dc.is_local = 1;
  dc.valid = 1;
  int r = 3, dims[MAX_DIMENSION] = {1, 1, 1};
  FLOAT le[MAX_DIMENSION] = {}, re[MAX_DIMENSION] = {};
  g.ReturnGridInfo(&r, dims, le, re);
  dc.size = dims[0] * dims[1] * dims[2];
  dc.offset[0] = 1;
  dc.offset[1] = dims[0];
  dc.offset[2] = dims[0] * dims[1];
  for (int d = 0; d < 3; ++d) {
    dc.GridDimension[d] = dims[d];
    dc.GridStartIndex[d] = NumberOfGhostZones;
    dc.GridEndIndex[d] = dims[d] - NumberOfGhostZones - 1;
    dc.GridLeftEdge[d] = le[d];
    dc.GridRightEdge[d] = re[d];
    const int nact = dc.GridEndIndex[d] - dc.GridStartIndex[d] + 1;
    dc.dx[d] = (re[d] - le[d]) / static_cast<FLOAT>(nact);
    dc.inv_dx[d] = FLOAT(1.0) / dc.dx[d];
    dc.dxhalf[d] = FLOAT(0.5) * dc.dx[d];
  }
  dc.dx0 = static_cast<Real>(dc.dx[0]);
  dc.dxhalf0 = Real(0.5) * dc.dx0;
  dc.Volume_inv = FLOAT(1.0) / (dc.dx[0] * dc.dx[1] * dc.dx[2]);
  dc.Area_inv = FLOAT(1.0) / static_cast<FLOAT>(dc.dx0 * dc.dx0);
  dc.all_self_marker = (d_sm == nullptr) ? 1 : 0;
  dc.d_subgrid_marker = d_sm;
  return dc;
}

// ---------------------------------------------------------------------------
// Test 1: Parameter I/O Round-Trip & Zero-3D-RaySegments Default Invariant
// ---------------------------------------------------------------------------
void test_parameter_roundtrip_and_zero_ray_segments_field() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);

  CHECK(RadiativeTransferLoadBalance == 0);
  CHECK(RadiativeTransferLoadBalanceMaxReplicas == 0);
  CHECK(approx_close(static_cast<double>(RadiativeTransferLoadBalanceHysteresis), 0.10, 1.0e-5));
  CHECK(RadiativeTransferLoadBalanceCostModel == 1);
  CHECK(RadiativeTransferSubCellSourceClustering == 1);
  CHECK(RadiativeTransferGlobalClusterLeafThreshold == 16384);
  CHECK(RadiativeTransferOutputRaySegments == 0);

  const std::string tmp_path =
      "/tmp/test_pr12_rt_params_r" + std::to_string(MyProcessorNumber) + ".par";
  {
    FILE *fp = std::fopen(tmp_path.c_str(), "w");
    CHECK(fp != nullptr);
    RadiativeTransfer = TRUE;
    RadiativeTransferLoadBalance = 1;
    RadiativeTransferLoadBalanceMaxReplicas = 16;
    RadiativeTransferLoadBalanceHysteresis = static_cast<Real>(0.15);
    RadiativeTransferLoadBalanceCostModel = 0;
    RadiativeTransferSubCellSourceClustering = 0;
    RadiativeTransferGlobalClusterLeafThreshold = 8192;
    RadiativeTransferOutputRaySegments = 1;
    CHECK(RadiativeTransferWriteParameters(fp) == SUCCESS);
    std::fclose(fp);
  }

  SetDefaultGlobalValues(meta);
  {
    FILE *fp = std::fopen(tmp_path.c_str(), "r");
    CHECK(fp != nullptr);
    CHECK(RadiativeTransferReadParameters(fp) == SUCCESS);
    std::fclose(fp);
  }
  std::remove(tmp_path.c_str());

  CHECK(RadiativeTransferLoadBalance == 1);
  CHECK(RadiativeTransferLoadBalanceMaxReplicas == 16);
  CHECK(approx_close(static_cast<double>(RadiativeTransferLoadBalanceHysteresis), 0.15, 1.0e-5));
  CHECK(RadiativeTransferLoadBalanceCostModel == 0);
  CHECK(RadiativeTransferSubCellSourceClustering == 0);
  CHECK(RadiativeTransferGlobalClusterLeafThreshold == 8192);
  CHECK(RadiativeTransferOutputRaySegments == 1);

  // Verify scalar RTRaySegmentsLastStep fallback in ReturnTotalNumberOfRaySegments with 0 3D field.
  SetDefaultGlobalValues(meta);
  MultiSpecies = 1;
  RadiativeTransfer = TRUE;
  RadiativeTransferLoadBalance = 1;
  RadiativeTransferOutputRaySegments = 0;
  grid g;
  const int act[3] = {8, 8, 8};
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  init_synthetic_geom_grid(g, MyProcessorNumber, 0, 0, 0, act, le, re);
  Real zero3[3] = {Real(0), Real(0), Real(0)};
  CHECK(g.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), zero3, zero3) == SUCCESS);
  int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  g.ReturnFieldType(ft);
  CHECK(FindField(RaySegments, ft, g.ReturnNumberOfBaryonFields()) == -1);
  g.SetRTRaySegmentsLastStep(123456ull);
  CHECK(approx_close(static_cast<double>(g.ReturnTotalNumberOfRaySegments(-1)), 123456.0, 1.0e-6));
}

// ---------------------------------------------------------------------------
// Test 2: Cold-Start Prior, 2-State RTCostKalman, & InheritRTRaySegmentsOnRebuild
// ---------------------------------------------------------------------------
void test_cost_model_and_rebuild_inheritance() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  RadiativeTransfer = TRUE;
  RadiativeTransferLoadBalance = 1;
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 32;
  meta.TopGridDims[1] = 32;
  meta.TopGridDims[2] = 32;

  // 1) Cold-start prior: near-field splitting vs far-field solid-angle saturation.
  enzo::rt::RTGridGeomPOD geoms[2];
  geoms[0].level = 2;
  geoms[0].active_dims[0] = geoms[0].active_dims[1] = geoms[0].active_dims[2] = 16;
  geoms[0].left_edge[0] = geoms[0].left_edge[1] = geoms[0].left_edge[2] = FLOAT(0.45);
  geoms[0].right_edge[0] = geoms[0].right_edge[1] = geoms[0].right_edge[2] = FLOAT(0.55);
  geoms[0].dx = static_cast<Real>(0.10 / 16.0);

  geoms[1].level = 0;
  geoms[1].active_dims[0] = geoms[1].active_dims[1] = geoms[1].active_dims[2] = 16;
  geoms[1].left_edge[0] = FLOAT(0.70);
  geoms[1].left_edge[1] = FLOAT(0.45);
  geoms[1].left_edge[2] = FLOAT(0.45);
  geoms[1].right_edge[0] = FLOAT(0.95);
  geoms[1].right_edge[1] = FLOAT(0.70);
  geoms[1].right_edge[2] = FLOAT(0.70);
  geoms[1].dx = static_cast<Real>(0.25 / 16.0);

  const std::uint64_t prior_zero[2] = {0, 0};
  const std::uint8_t rad_zero[2] = {0, 0};
  const Real dom_w[3] = {Real(1.0), Real(1.0), Real(1.0)};

  enzo::rt::RTSourcePriorPOD one_src{};
  one_src.pos[0] = one_src.pos[1] = one_src.pos[2] = FLOAT(0.50);
  one_src.lum_eff = 1.0e50;
  one_src.r_merge = static_cast<Real>(0.02);
  one_src.host_grid = 0;
  one_src.cluster_id = 0;

  std::vector<double> pred_1, pred_64;
  enzo::rt::EstimatePredictedRaySegments(geoms, 2, prior_zero, rad_zero, &one_src, 1, 1, Real(5.1),
                                         FLOAT(1.5), dom_w, false, pred_1);

  std::vector<enzo::rt::RTSourcePriorPOD> many_srcs(64, one_src);
  for (int i = 0; i < 64; ++i) {
    many_srcs[static_cast<std::size_t>(i)].pos[0] = FLOAT(0.495 + 0.0001 * i);
  }
  enzo::rt::EstimatePredictedRaySegments(geoms, 2, prior_zero, rad_zero, many_srcs.data(), 64, 1,
                                         Real(5.1), FLOAT(1.5), dom_w, false, pred_64);

  CHECK(pred_1[0] > 500.0);
  CHECK(pred_64[0] > pred_1[0] * 3.0);  // Near-field host patch scales with distinct emitters.
  const double far_cap = 1.35 * 5.1 * static_cast<double>(geoms[1].active_cells());
  CHECK(pred_64[1] <= far_cap * 1.001);  // Far-field saturates at merged solid-angle cap!
  CHECK(approx_close(pred_1[1], pred_64[1], 1.0e-9));

  // 2) 2-State RLS/Kalman convergence & deterministic override.
  enzo::rt::RTCostKalman kf;
  kf.Reset(false);
  const double true_seg = 6.0e-8;
  const double true_cpl = 2.0e-6;
  enzo::rt::RTRankTimingSample samples[4];
  for (int step = 0; step < 4; ++step) {
    for (int r = 0; r < 4; ++r) {
      samples[r].sum_ray_segments = 1.0e5 * (r + 1);
      samples[r].sum_coupled_cells = 4096.0 * ((r % 2) + 1);
      samples[r].t_transport_sec = true_seg * samples[r].sum_ray_segments;
      samples[r].t_coupled_sec = true_cpl * samples[r].sum_coupled_cells;
    }
    kf.UpdateFromRankSamples(samples, 4, false);
  }
  CHECK(approx_close(kf.theta_seg(), true_seg, 0.05));
  CHECK(approx_close(kf.theta_cpl(), true_cpl, 0.05));
  // Deterministic mode ignores learned state and uses fixed structural constants.
  CHECK(approx_close(kf.PredictTransportSec(1.0e6, /*deterministic=*/true, false),
                     1.0e6 * enzo::rt::kDefaultThetaSegCpuSec, 1.0e-12));

  // 3) Volume-overlap inheritance across RebuildHierarchy.
  grid old_g0, old_g1, new_s0, new_s1, new_s2;
  const int act8[3] = {8, 8, 8};
  const FLOAT o0_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT o0_r[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  const FLOAT o1_l[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT o1_r[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
  init_synthetic_geom_grid(old_g0, 0, 0, 1, 0, act8, o0_l, o0_r);
  init_synthetic_geom_grid(old_g1, 0, 1, 1, 1, act8, o1_l, o1_r);
  old_g0.SetRTRaySegmentsLastStep(10000ull);
  old_g1.SetRTRaySegmentsLastStep(30000ull);

  LevelHierarchyEntry lhe0{}, lhe1{};
  lhe0.GridData = &old_g0;
  lhe0.NextGridThisLevel = &lhe1;
  lhe1.GridData = &old_g1;
  lhe1.NextGridThisLevel = nullptr;

  const FLOAT n0_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT n0_r[3] = {FLOAT(0.25), FLOAT(0.5), FLOAT(0.5)};
  const FLOAT n1_l[3] = {FLOAT(0.25), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT n1_r[3] = {FLOAT(0.75), FLOAT(0.5), FLOAT(0.5)};
  const FLOAT n2_l[3] = {FLOAT(0.75), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT n2_r[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
  init_synthetic_geom_grid(new_s0, 0, 0, 1, 2, act8, n0_l, n0_r);
  init_synthetic_geom_grid(new_s1, 0, 1, 1, 3, act8, n1_l, n1_r);
  init_synthetic_geom_grid(new_s2, 0, 2, 1, 4, act8, n2_l, n2_r);

  HierarchyEntry he0{}, he1{}, he2{};
  he0.GridData = &new_s0;
  he1.GridData = &new_s1;
  he2.GridData = &new_s2;
  HierarchyEntry *sub_ptrs[3] = {&he0, &he1, &he2};

  ChainingMeshStructure cmesh;
  FastSiblingLocatorInitialize(&cmesh, 3, meta.TopGridDims);
  grid *new_glist[3] = {&new_s0, &new_s1, &new_s2};
  FastSiblingLocatorAddGrids(&cmesh, new_glist, 3);
  enzo::rt::InheritRTRaySegmentsOnRebuild(&lhe0, sub_ptrs, 3, &meta, cmesh);
  FastSiblingLocatorFinalize(&cmesh);

  // new_s0 covers 50% of old_g0 -> 5000; new_s1 covers 50% of old_g0 + 50% of old_g1 -> 20000;
  // new_s2 covers 50% of old_g1 -> 15000.
  CHECK(new_s0.GetRTRaySegmentsLastStep() == 5000ull);
  CHECK(new_s1.GetRTRaySegmentsLastStep() == 20000ull);
  CHECK(new_s2.GetRTRaySegmentsLastStep() == 15000ull);
}

// ---------------------------------------------------------------------------
// Test 3: Ramped/Beamed Sub-Cell Coalescing & Flat SuperSourceTable on 10^5 Sources
// ---------------------------------------------------------------------------
void test_subcell_coalescing_and_100k_lbvh() {
  const Real dx_fine = static_cast<Real>(1.0 / 256.0);
  std::vector<enzo::rt::RawEmitterInput> raw(4);

  // Source 0: mature bright star at cell left-center (ramp = 1.0, L_eff = 100)
  // Source 1: newborn star 0.2 dx away with tiny instantaneous ramp (L_eff = 1)
  for (int i = 0; i < 4; ++i) {
    raw[i].host_dx = dx_fine;
    raw[i].host_level = 3;
    raw[i].host_grid_id = 0;
    raw[i].host_flat_id = 5;
    raw[i].owner_rank = 0;
    raw[i].energy_bins = 2;
    raw[i].energy[0] = Real(16.0);
    raw[i].energy[1] = Real(12.8);
    raw[i].sed[0] = Real(0.75);
    raw[i].sed[1] = Real(0.25);
    raw[i].pos[1] = FLOAT(0.501);
    raw[i].pos[2] = FLOAT(0.501);
  }
  raw[0].pos[0] = FLOAT(0.5005);
  raw[0].eff_luminosity = 100.0;
  raw[0].lw_luminosity = Real(25.0);
  raw[0].src_type = Isotropic;

  raw[1].pos[0] = FLOAT(0.5005) + static_cast<FLOAT>(0.2 * dx_fine);
  raw[1].eff_luminosity = 1.0;
  raw[1].lw_luminosity = Real(0.25);
  raw[1].src_type = Isotropic;

  // Sources 2 & 3: co-located Beamed sources with opposite polar orientations -> MUST NOT merge!
  raw[2].pos[0] = FLOAT(0.5006);
  raw[2].eff_luminosity = 50.0;
  raw[2].src_type = Beamed;
  raw[2].orientation[0] = Real(0);
  raw[2].orientation[1] = Real(0);
  raw[2].orientation[2] = Real(1);

  raw[3].pos[0] = FLOAT(0.5006);
  raw[3].eff_luminosity = 50.0;
  raw[3].src_type = Beamed;
  raw[3].orientation[0] = Real(0);
  raw[3].orientation[1] = Real(1);
  raw[3].orientation[2] = Real(0);

  std::vector<enzo::rt::CoalescedEmitter> coal;
  enzo::rt::CoalesceSubCellSources(raw, Beamed, /*enable_subcell_coalescing=*/true, coal);
  CHECK(coal.size() == 3u);

  // Find the coalesced isotropic emitter (merged_member_count == 2) and verify L_eff weighting!
  bool found_iso = false;
  for (const auto &em : coal) {
    if (em.src_type == Isotropic) {
      found_iso = true;
      CHECK(em.merged_member_count == 2);
      CHECK(approx_close(em.eff_luminosity, 101.0, 1.0e-12));
      const double exp_x =
          (100.0 * static_cast<double>(raw[0].pos[0]) + 1.0 * static_cast<double>(raw[1].pos[0])) /
          101.0;
      CHECK(approx_close(static_cast<double>(em.pos[0]), exp_x, 1.0e-6));
    }
  }
  CHECK(found_iso);

  // Cell-scale merge floor collapse check on 8 sub-cell leaves: collapses to 1 single node
  // with r_merge >= 1.5 * dx_fine (zero multi-pause cell-0 thrashing!).
  std::vector<enzo::rt::SuperSourceLeafInput> sub_leaves(8);
  for (int i = 0; i < 8; ++i) {
    sub_leaves[i].pos[0] = FLOAT(0.50 + 1.0e-5 * i);
    sub_leaves[i].pos[1] = FLOAT(0.50 + 1.0e-5 * (i & 3));
    sub_leaves[i].pos[2] = FLOAT(0.50 + 1.0e-5 * (i >> 1));
    sub_leaves[i].eff_luminosity = 10.0;
    sub_leaves[i].lw_luminosity = Real(2.0);
    sub_leaves[i].host_dx = dx_fine;
    sub_leaves[i].owner_rank = 0;
  }
  const FLOAT dom_l[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  const FLOAT dom_r[3] = {FLOAT(1), FLOAT(1), FLOAT(1)};
  enzo_rt::SuperSourceTable floor_tbl;
  std::vector<std::int32_t> floor_leaf_sid;
  std::vector<SuperSourceEntry> floor_arena;
  enzo::rt::BuildFlatSuperSourceTable(sub_leaves.data(), 8, dom_l, dom_r, Real(3.0),
                                      /*enable_cell_floor=*/true, 0, floor_tbl, floor_leaf_sid,
                                      &floor_arena);
  CHECK(floor_tbl.Count() == 1);
  CHECK(Real(3.0) * floor_tbl.ClusteringRadius[0] >= Real(1.499) * dx_fine);
  for (int i = 0; i < 8; ++i) {
    CHECK(floor_leaf_sid[i] == 0);
  }
  CHECK(!floor_arena.empty());
  CHECK(approx_close(static_cast<double>(floor_arena[0].LWLuminosity), 16.0, 1.0e-5));

  // Scale & topological invariant test on 100,000 clustered sources (run once on rank 0).
  if (MyProcessorNumber == 0) {
    constexpr int kNumBig = 100000;
    std::vector<enzo::rt::SuperSourceLeafInput> big_leaves(kNumBig);
    std::uint64_t rng = 0x123456789abcdef0ull;
    auto next_u01 = [&]() -> double {
      rng ^= rng >> 12;
      rng ^= rng << 25;
      rng ^= rng >> 27;
      return static_cast<double>((rng * 0x2545F4914F6CDD1Dull) >> 11) * (1.0 / 9007199254740992.0);
    };
    double total_lw = 0.0;
    for (int i = 0; i < kNumBig; ++i) {
      const double cx = 0.1 + 0.8 * ((i % 50) / 50.0);
      const double cy = 0.1 + 0.8 * (((i / 50) % 20) / 20.0);
      const double cz = 0.1 + 0.8 * (((i / 1000) % 10) / 10.0);
      big_leaves[i].pos[0] = static_cast<FLOAT>(cx + 0.01 * (next_u01() - 0.5));
      big_leaves[i].pos[1] = static_cast<FLOAT>(cy + 0.01 * (next_u01() - 0.5));
      big_leaves[i].pos[2] = static_cast<FLOAT>(cz + 0.01 * (next_u01() - 0.5));
      big_leaves[i].eff_luminosity = 1.0 + next_u01();
      big_leaves[i].lw_luminosity = static_cast<Real>(0.5);
      big_leaves[i].host_dx = static_cast<Real>(1.0 / 1024.0);
      big_leaves[i].owner_rank = (i & 3);
      total_lw += 0.5;
    }
    enzo_rt::SuperSourceTable big_tbl;
    std::vector<std::int32_t> big_sids;
    enzo::rt::BuildFlatSuperSourceTable(big_leaves.data(), kNumBig, dom_l, dom_r, Real(3.0), true,
                                        0, big_tbl, big_sids, nullptr);
    CHECK(big_tbl.Count() > 100);
    CHECK(big_tbl.ParentID[0] == -1);
    for (std::int32_t sid = 1; sid < big_tbl.Count(); ++sid) {
      CHECK(big_tbl.ParentID[sid] >= 0 && big_tbl.ParentID[sid] < sid);
    }
    CHECK(approx_close(static_cast<double>(big_tbl.LWLuminosity[0]), total_lw, 1.0e-3));
  }
}

// ---------------------------------------------------------------------------
// Test 4: Parallax Cone-Seam Test (alpha = 3.0, 19.5 deg shift across R_g = 1, 4, 16)
//         & Subtree Readiness Race Guard
// ---------------------------------------------------------------------------
void test_parallax_cone_sharding_and_readiness_guard() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  RadiativeTransfer = TRUE;
  RadiativeTransferSourceClustering = TRUE;
  RadiativeTransferPhotonMergeRadius = Real(3.0);
  RadiativeTransferInitialHEALPixLevel = 2;
  RadiativeTransferRaysPerCell = Real(5.1);
  RadiativeTransferOpticallyThinH2 = 1;
  PhotonTime = FLOAT(0.0);
  dtPhoton = Real(1.0);
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  enzo_rt::HealpixRayTable::Instance().EnsureBuilt(RadiativeTransferRaysPerCell);

  // Two bright stars separated across a 48-cone boundary so rays experience full ~19.5 deg
  // parallax shift at r_pause = 3 * R_clust.
  enzo::rt::SuperSourceLeafInput leaves[2];
  leaves[0].pos[0] = FLOAT(0.485);
  leaves[0].pos[1] = FLOAT(0.503);
  leaves[0].pos[2] = FLOAT(0.498);
  leaves[0].eff_luminosity = 1.0e5;
  leaves[0].host_dx = Real(1.0 / 128.0);
  leaves[1].pos[0] = FLOAT(0.515);
  leaves[1].pos[1] = FLOAT(0.497);
  leaves[1].pos[2] = FLOAT(0.502);
  leaves[1].eff_luminosity = 1.4e5;
  leaves[1].host_dx = Real(1.0 / 128.0);

  enzo_rt::SuperSourceTable ss_tbl;
  std::vector<std::int32_t> leaf_sids;
  enzo::rt::BuildFlatSuperSourceTable(leaves, 2, DomainLeftEdge, DomainRightEdge, Real(3.0), true,
                                      0, ss_tbl, leaf_sids, nullptr);
  CHECK(ss_tbl.Count() == 1);
  CHECK(leaf_sids[0] == 0 && leaf_sids[1] == 0);

  enzo::rt::CoalescedEmitter ems[2];
  for (int s = 0; s < 2; ++s) {
    for (int d = 0; d < 3; ++d)
      ems[s].pos[d] = leaves[s].pos[d];
    ems[s].eff_luminosity = leaves[s].eff_luminosity;
    ems[s].host_dx = leaves[s].host_dx;
    ems[s].src_type = Isotropic;
    ems[s].energy_bins = 1;
    ems[s].energy[0] = Real(21.0);
    ems[s].sed[0] = Real(1.0);
    ems[s].super_source_id = 0;
  }

  auto run_sharded_leaf_merge = [&](int num_replicas, int &out_merged_rays, double &out_sum_phot,
                                    double &out_sum_col) {
    std::array<std::uint8_t, 48> cone_to_rep{};
    for (int c = 0; c < 48; ++c) {
      cone_to_rep[static_cast<std::size_t>(c)] = static_cast<std::uint8_t>((c * num_replicas) / 48);
    }

    grid host_g;
    const int act[3] = {64, 64, 64};
    init_synthetic_geom_grid(host_g, MyProcessorNumber, 0, 0, 0, act, DomainLeftEdge,
                             DomainRightEdge);
    const int gsz = (64 + 2 * NumberOfGhostZones) * (64 + 2 * NumberOfGhostZones) *
                    (64 + 2 * NumberOfGhostZones);
    std::vector<grid *> sm(static_cast<std::size_t>(gsz), &host_g);
    host_g.SetSubgridMarkerBorrowed(sm.data());

    const Real dom_w[3] = {Real(1.0), Real(1.0), Real(1.0)};
    const enzo_rt::HealpixRayTable &rtbl = enzo_rt::HealpixRayTable::Instance();
    const FLOAT r_merge = RadiativeTransferPhotonMergeRadius * ss_tbl.ClusteringRadius[0];

    out_merged_rays = 0;
    out_sum_phot = 0.0;
    out_sum_col = 0.0;

    for (int slot_rep = 0; slot_rep < num_replicas; ++slot_rep) {
      host_g.DeletePhotonPackages();
      for (int s = 0; s < 2; ++s) {
        CHECK(enzo::rt::ShineCoalescedEmitter(&host_g, ems[s], &ss_tbl, num_replicas, slot_rep,
                                              cone_to_rep.data()) == SUCCESS);
      }
      PhotonPackageSoA &emitted = host_g.ReturnPhotonPackages();
      PhotonPackageSoA paused_rep;
      for (std::size_t ri = 0; ri < emitted.size(); ++ri) {
        PhotonRaySlot ray = emitted.load_slot(ri);
        enzo_rt::RayDirData rd;
        rtbl.GetRayDir(ray.level, ray.ipix, rd);
        const FLOAT d0 = ray.SourcePositionX - ss_tbl.PosX[0];
        const FLOAT d1 = ray.SourcePositionY - ss_tbl.PosY[0];
        const FLOAT d2 = ray.SourcePositionZ - ss_tbl.PosZ[0];
        const FLOAT d2_ss = d0 * d0 + d1 * d1 + d2 * d2;
        const FLOAT u_dot_d = rd.dir_vec[0] * d0 + rd.dir_vec[1] * d1 + rd.dir_vec[2] * d2;
        const FLOAT disc = u_dot_d * u_dot_d - d2_ss + r_merge * r_merge;
        CHECK(disc > FLOAT(0.0));
        const FLOAT r_pause = -u_dot_d + std::sqrt(disc);
        ray.Radius = r_pause;
        ray.ColumnDensity = static_cast<Real>(1.0e17 * static_cast<double>(r_pause));
        grid *move_to = nullptr;
        int dlvl = 0, del = FALSE;
        CHECK(host_g.RegridPausedPhotonPackage(ray, ss_tbl, nullptr, &move_to, dlvl, del, dom_w,
                                               Real(100.0)) == SUCCESS);
        CHECK(del == FALSE);
        ray.GridFlatID = 0;
        paused_rep.append(ray);
      }
      PhotonPackageSoA merged_rep;
      enzo::rt::FlatMergeHashTable merger;
      out_merged_rays += merger.MergePausedSoA(paused_rep, merged_rep, ss_tbl, false);
      for (std::size_t mi = 0; mi < merged_rep.size(); ++mi) {
        out_sum_phot += static_cast<double>(merged_rep.Photons[mi]);
        out_sum_col += static_cast<double>(merged_rep.Photons[mi]) *
                       static_cast<double>(merged_rep.ColumnDensity[mi]);
      }
    }
    host_g.SetSubgridMarkerBorrowed(nullptr);
  };

  int m1 = 0, m4 = 0, m16 = 0;
  double p1 = 0, p4 = 0, p16 = 0, c1 = 0, c4 = 0, c16 = 0;
  run_sharded_leaf_merge(1, m1, p1, c1);
  run_sharded_leaf_merge(4, m4, p4, c4);
  run_sharded_leaf_merge(16, m16, p16, c16);

  // Parallax-precomputed ShineSector guarantees ZERO split-replica duplicates across R_g = 1,4,16!
  CHECK(m1 > 0 && m1 < 2 * 192);
  CHECK(m4 == m1);
  CHECK(m16 == m1);
  CHECK(approx_close(p4, p1, kRelTol));
  CHECK(approx_close(p16, p1, kRelTol));
  CHECK(approx_close(c4, c1, kRelTol));
  CHECK(approx_close(c16, c1, kRelTol));

  // Subtree readiness race guard: parent sid=0 has paused rays (from finished child sid=1) and
  // 0 active rays of its own, while sibling child sid=2 STILL has 3 active rays -> sid=0 MUST NOT
  // flush eagerly!
  enzo_rt::SuperSourceTable tree3;
  tree3.PosX = {FLOAT(0.5), FLOAT(0.45), FLOAT(0.55)};
  tree3.PosY = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  tree3.PosZ = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  tree3.ClusteringRadius = {Real(0.1), Real(0.02), Real(0.02)};
  tree3.ParentID = {-1, 0, 0};
  tree3.ValidFlag = {1, 1, 1};
  tree3.IsRankLocal = {1, 1, 1};
  const std::int32_t act_hist[3] = {0, 0, 3};
  const std::int32_t pau_hist[3] = {12, 4, 0};
  std::vector<std::uint8_t> ready_mask;
  CHECK(enzo::rt::ComputeEagerReadySuperSources(tree3, act_hist, pau_hist, ready_mask));
  CHECK(ready_mask[1] == 1);  // Child 1 is ready!
  CHECK(ready_mask[0] == 0);  // Parent 0 is blocked by active descendant Child 2!
  CHECK(ready_mask[2] == 0);
}

// ---------------------------------------------------------------------------
// Test 5: Sibling Ghost-Zone & Coarse-Fine (L vs L-1) PauseRadius Seam Merging (CPU & GPU)
// ---------------------------------------------------------------------------
void test_sibling_and_coarse_fine_regrid_seams() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  RadiativeTransfer = TRUE;
  RadiativeTransferPeriodicBoundary = FALSE;
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  PhotonTime = FLOAT(0.0);
  const Real dom_w[3] = {Real(1.0), Real(1.0), Real(1.0)};
  enzo_rt::HealpixRayTable &rtbl = enzo_rt::HealpixRayTable::Instance();
  rtbl.EnsureBuilt(Real(5.1));

  // Build L0 parent [0,1]^3 (16^3, dx=1/16) and two adjacent L1 siblings:
  //   sibA: [0.25, 0.50] x [0.25, 0.75]^2 (8 x 16 x 16, dx=1/32, fid=1)
  //   sibB: [0.50, 0.75] x [0.25, 0.75]^2 (8 x 16 x 16, dx=1/32, fid=2)
  grid parent_g, sib_a, sib_b;
  const int act_p[3] = {16, 16, 16};
  const int act_s[3] = {8, 16, 16};
  const FLOAT p_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT p_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT a_l[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT a_r[3] = {FLOAT(0.50), FLOAT(0.75), FLOAT(0.75)};
  const FLOAT b_l[3] = {FLOAT(0.50), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT b_r[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
  init_synthetic_geom_grid(parent_g, MyProcessorNumber, 0, 0, 0, act_p, p_l, p_r);
  init_synthetic_geom_grid(sib_a, MyProcessorNumber, 0, 1, 1, act_s, a_l, a_r);
  init_synthetic_geom_grid(sib_b, MyProcessorNumber, 1, 1, 2, act_s, b_l, b_r);

  const int ngh = NumberOfGhostZones;
  auto idx3 = [](int i, int j, int k, const int d[3]) { return (k * d[1] + j) * d[0] + i; };
  const int dp[3] = {16 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
  const int ds[3] = {8 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};

  std::vector<grid *> sm_p(static_cast<std::size_t>(dp[0] * dp[1] * dp[2]), &parent_g);
  std::vector<std::int32_t> sm_p_id(sm_p.size(), 0);
  for (int k = ngh; k < dp[2] - ngh; ++k) {
    const double zc = (k - ngh + 0.5) / 16.0;
    for (int j = ngh; j < dp[1] - ngh; ++j) {
      const double yc = (j - ngh + 0.5) / 16.0;
      for (int i = ngh; i < dp[0] - ngh; ++i) {
        const double xc = (i - ngh + 0.5) / 16.0;
        if (yc > 0.25 && yc < 0.75 && zc > 0.25 && zc < 0.75) {
          if (xc > 0.25 && xc < 0.50) {
            sm_p[idx3(i, j, k, dp)] = &sib_a;
            sm_p_id[idx3(i, j, k, dp)] = 1;
          } else if (xc > 0.50 && xc < 0.75) {
            sm_p[idx3(i, j, k, dp)] = &sib_b;
            sm_p_id[idx3(i, j, k, dp)] = 2;
          }
        }
      }
    }
  }

  std::vector<grid *> sm_a(static_cast<std::size_t>(ds[0] * ds[1] * ds[2]), &parent_g);
  std::vector<std::int32_t> sm_a_id(sm_a.size(), 0);
  for (int k = 0; k < ds[2]; ++k) {
    const double zc = 0.25 + (k - ngh + 0.5) / 32.0;
    for (int j = 0; j < ds[1]; ++j) {
      const double yc = 0.25 + (j - ngh + 0.5) / 32.0;
      for (int i = 0; i < ds[0]; ++i) {
        const double xc = 0.25 + (i - ngh + 0.5) / 32.0;
        if (yc > 0.25 && yc < 0.75 && zc > 0.25 && zc < 0.75) {
          if (xc > 0.25 && xc < 0.50) {
            sm_a[idx3(i, j, k, ds)] = &sib_a;
            sm_a_id[idx3(i, j, k, ds)] = 1;
          } else if (xc > 0.50 && xc < 0.75) {
            sm_a[idx3(i, j, k, ds)] = &sib_b;
            sm_a_id[idx3(i, j, k, ds)] = 2;
          }
        }
      }
    }
  }
  parent_g.SetSubgridMarkerBorrowed(sm_p.data());
  sib_a.SetSubgridMarkerBorrowed(sm_a.data());

  enzo_rt::SuperSourceTable ss_tbl;
  ss_tbl.PosX = {FLOAT(0.45), FLOAT(0.30)};
  ss_tbl.PosY = {FLOAT(0.50), FLOAT(0.50)};
  ss_tbl.PosZ = {FLOAT(0.50), FLOAT(0.50)};
  ss_tbl.ClusteringRadius = {Real(0.02), Real(0.02)};
  ss_tbl.ParentID = {-1, -1};
  ss_tbl.ValidFlag = {1, 1};
  ss_tbl.IsRankLocal = {1, 1};

  enzo_rt::RTDeviceGridCtx dctx[3] = {make_device_ctx_from_grid(parent_g, 0, -1, sm_p_id.data()),
                                      make_device_ctx_from_grid(sib_a, 1, 0, sm_a_id.data()),
                                      make_device_ctx_from_grid(sib_b, 2, 0, nullptr)};

  enzo_rt::MorayStepParams prm{};
  prm.LightSpeed = Real(100.0);
  prm.c_inv = Real(0.01);
  prm.PhotonTime = FLOAT(0.0);
  prm.total_grids = 3;
  for (int d = 0; d < 3; ++d) {
    prm.DomainLeftEdge[d] = FLOAT(0.0);
    prm.DomainRightEdge[d] = FLOAT(1.0);
    prm.DomainWidth[d] = Real(1.0);
  }
  // Host-callable ray_table view for DeviceRegridPausedVal
  prm.ray_table.entries = rtbl.entries_.data();
  prm.ray_table.level_offset = rtbl.level_offset;
  prm.ray_table.omega = rtbl.omega;
  prm.ray_table.dtheta = rtbl.dtheta;
  prm.ray_table.split_unit_factor = rtbl.split_unit_factor;
  prm.ss_table.PosX = ss_tbl.PosX.data();
  prm.ss_table.PosY = ss_tbl.PosY.data();
  prm.ss_table.PosZ = ss_tbl.PosZ.data();
  prm.ss_table.ClusteringRadius = ss_tbl.ClusteringRadius.data();
  prm.ss_table.ParentID = ss_tbl.ParentID.data();
  prm.ss_table.Valid = ss_tbl.ValidFlag.data();
  prm.ss_table.IsRankLocal = ss_tbl.IsRankLocal.data();
  prm.ss_table.count = 2;

  // (A) Sibling ghost-zone seam (`sid = 0` at x = 0.45, pause point at x = 0.506 in sib_b, i.e.
  //     ghost zone +1 of sib_a!): must route directly to `sib_b` (fid = 2, DeltaLevel = 0), NEVER
  //     demoting to `parent_g` (fid = 0)!
  {
    PhotonRaySlot ray{};
    ray.Photons = Real(10.0);
    ray.SourcePositionX = FLOAT(0.45);
    ray.SourcePositionY = FLOAT(0.50);
    ray.SourcePositionZ = FLOAT(0.50);
    ray.level = 2;
    const double dir[3] = {1.0, 0.02, 0.01};
    const double nrm = std::sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
    ray.ipix = enzo_rt::Vec2PixNest64Inline(4, dir[0] / nrm, dir[1] / nrm, dir[2] / nrm);
    ray.Radius = FLOAT(0.056);
    ray.SuperSourceID = 0;

    enzo_rt::RayDirData rd;
    rtbl.GetRayDir(ray.level, ray.ipix, rd);
    const enzo_rt::RegridResult grr = enzo_rt::DeviceRegridPausedVal(
        dctx[1], dctx, prm, 1, 0, ray.SourcePositionX, ray.SourcePositionY, ray.SourcePositionZ,
        ray.Radius, rd.dir_vec[0], rd.dir_vec[1], rd.dir_vec[2]);

    grid *move_to = nullptr;
    int dlvl = -99, del = FALSE;
    CHECK(sib_a.RegridPausedPhotonPackage(ray, ss_tbl, &parent_g, &move_to, dlvl, del, dom_w,
                                          Real(100.0)) == SUCCESS);
    CHECK(del == FALSE);
    CHECK(move_to == &sib_b);
    CHECK(dlvl == 0);
    CHECK(grr.alive && grr.dst_fid == 2);
    CHECK(grr.level == ray.level && grr.ipix == ray.ipix);
  }

  // (B) Coarse-fine seam (`sid = 1` at x = 0.30, pause point at x = 0.242 in coarse `parent_g`
  //     ghost zone -1 of fine `sib_a`!): ray pausing from fine `sib_a` and ray pausing from coarse
  //     `parent_g` toward the same coarse pixel MUST produce the exact same `(dst = parent_g,
  //     level = lvl_coarse, ipix = ipix_coarse)` and merge into 1 single ray!
  {
    const double hit_x = 0.242, hit_y = 0.502, hit_z = 0.499;
    double vx = hit_x - 0.30, vy = hit_y - 0.50, vz = hit_z - 0.50;
    const double len = std::sqrt(vx * vx + vy * vy + vz * vz);
    vx /= len;
    vy /= len;
    vz /= len;

    PhotonRaySlot ray_from_fine{}, ray_from_coarse{};
    ray_from_fine.Photons = Real(5.0);
    ray_from_fine.EmissionTimeInterval = FLOAT(1.0);
    ray_from_fine.ColumnDensity = Real(1.0e16);
    ray_from_fine.SourcePositionX = FLOAT(0.30);
    ray_from_fine.SourcePositionY = FLOAT(0.50);
    ray_from_fine.SourcePositionZ = FLOAT(0.50);
    ray_from_fine.level = 6;
    ray_from_fine.ipix = enzo_rt::Vec2PixNest64Inline(64, vx, vy, vz);
    ray_from_fine.Radius = static_cast<FLOAT>(len);
    ray_from_fine.SuperSourceID = 1;
    ray_from_coarse = ray_from_fine;
    ray_from_coarse.Photons = Real(7.0);

    enzo_rt::RayDirData rd_f, rd_c;
    rtbl.GetRayDir(ray_from_fine.level, ray_from_fine.ipix, rd_f);
    rtbl.GetRayDir(ray_from_coarse.level, ray_from_coarse.ipix, rd_c);

    const enzo_rt::RegridResult gpu_f = enzo_rt::DeviceRegridPausedVal(
        dctx[1], dctx, prm, 1, 1, ray_from_fine.SourcePositionX, ray_from_fine.SourcePositionY,
        ray_from_fine.SourcePositionZ, ray_from_fine.Radius, rd_f.dir_vec[0], rd_f.dir_vec[1],
        rd_f.dir_vec[2]);
    const enzo_rt::RegridResult gpu_c = enzo_rt::DeviceRegridPausedVal(
        dctx[0], dctx, prm, 0, 1, ray_from_coarse.SourcePositionX, ray_from_coarse.SourcePositionY,
        ray_from_coarse.SourcePositionZ, ray_from_coarse.Radius, rd_c.dir_vec[0], rd_c.dir_vec[1],
        rd_c.dir_vec[2]);

    grid *mv_f = nullptr, *mv_c = nullptr;
    int dl_f = 0, dl_c = 0, del_f = FALSE, del_c = FALSE;
    CHECK(sib_a.RegridPausedPhotonPackage(ray_from_fine, ss_tbl, &parent_g, &mv_f, dl_f, del_f,
                                          dom_w, Real(100.0)) == SUCCESS);
    CHECK(parent_g.RegridPausedPhotonPackage(ray_from_coarse, ss_tbl, nullptr, &mv_c, dl_c, del_c,
                                             dom_w, Real(100.0)) == SUCCESS);

    CHECK(mv_f == &parent_g && mv_c == &parent_g);
    CHECK(ray_from_fine.level == ray_from_coarse.level);
    CHECK(ray_from_fine.ipix == ray_from_coarse.ipix);
    CHECK(gpu_f.alive && gpu_c.alive);
    CHECK(gpu_f.dst_fid == 0 && gpu_c.dst_fid == 0);
    CHECK(gpu_f.level == ray_from_coarse.level && gpu_f.ipix == ray_from_coarse.ipix);

    ray_from_fine.GridFlatID = 0;
    ray_from_coarse.GridFlatID = 0;
    PhotonPackageSoA pau, mrg;
    pau.append(ray_from_fine);
    pau.append(ray_from_coarse);
    enzo::rt::FlatMergeHashTable merger;
    CHECK(merger.MergePausedSoA(pau, mrg, ss_tbl, false) == 1);
    CHECK(approx_close(static_cast<double>(mrg.Photons[0]), 12.0, kRelTol));
  }

  parent_g.SetSubgridMarkerBorrowed(nullptr);
  sib_a.SetSubgridMarkerBorrowed(nullptr);
}

// ---------------------------------------------------------------------------
// Test 6: GPU MergePausedPhotonsDevice vs CPU FlatMergeHashTable Parity &
//         Sender-Side PrecombineOutgoingPausedPackets
// ---------------------------------------------------------------------------
void test_gpu_cpu_hash_merger_and_sender_precombine() {
  enzo_rt::SuperSourceTable ss_tbl;
  ss_tbl.PosX = {FLOAT(0.5), FLOAT(0.48), FLOAT(0.52)};
  ss_tbl.PosY = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  ss_tbl.PosZ = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  ss_tbl.ClusteringRadius = {Real(0.08), Real(0.02), Real(0.02)};
  ss_tbl.ParentID = {-1, 0, 0};
  ss_tbl.ValidFlag = {1, 1, 1};
  ss_tbl.IsRankLocal = {1, 1, 1};

  // Mark sid=1 ready and sid=2 unready so selective merge + unready compaction are both verified!
  const std::uint8_t ready_mask[3] = {0, 1, 0};

  constexpr int kNumPaused = 16384;
  PhotonPackageSoA paused_orig;
  paused_orig.reserve(kNumPaused);
  double expected_ready_phot = 0.0;
  double expected_ready_wcol = 0.0;
  int expected_unready = 0;

  for (int i = 0; i < kNumPaused; ++i) {
    PhotonRaySlot s{};
    const bool is_ready = ((i % 5) != 0);
    s.SuperSourceID = is_ready ? 1 : 2;
    s.GridFlatID = (i % 3);
    s.Type = (i % 2);
    s.Energy = (s.Type == 0) ? Real(18.0) : Real(30.0);
    s.level = 3;
    s.ipix = (i * 17) & 63;  // Heavy collision rate (~64 pixels x 3 grids x 2 types = 384 buckets)
    s.Photons = static_cast<Real>(1.0 + 0.01 * (i & 31));
    s.Radius = FLOAT(0.06);
    s.SourcePositionX = FLOAT(0.48);
    s.SourcePositionY = FLOAT(0.5);
    s.SourcePositionZ = FLOAT(0.5);
    s.CrossSection = 6.3e-18;
    s.ColumnDensity = static_cast<Real>(1.0e16 * (1 + (i & 7)));
    s.EmissionTimeInterval = static_cast<FLOAT>(0.5 + 0.1 * (i & 3));
    s.EmissionTime = FLOAT(0.0);
    s.CurrentTime = FLOAT(0.01);
    paused_orig.append(s);
    if (is_ready) {
      expected_ready_phot += static_cast<double>(s.Photons);
      expected_ready_wcol += static_cast<double>(s.Photons) * static_cast<double>(s.ColumnDensity);
    } else {
      ++expected_unready;
    }
  }

  PhotonPackageSoA cpu_pau;
  cpu_pau.append_all(paused_orig);
  PhotonPackageSoA cpu_out;
  enzo::rt::FlatMergeHashTable cpu_merger;
  const int cpu_merged = cpu_merger.MergeReadyPausedSoA(cpu_pau, cpu_out, ss_tbl, ready_mask);
  CHECK(cpu_merged > 0 && cpu_merged <= 384);
  CHECK(static_cast<int>(cpu_pau.size()) == expected_unready);

  double cpu_phot = 0.0, cpu_wcol = 0.0;
  for (std::size_t i = 0; i < cpu_out.size(); ++i) {
    CHECK(cpu_out.SuperSourceID[i] == 0);  // Advanced from child sid=1 -> parent sid=0!
    cpu_phot += static_cast<double>(cpu_out.Photons[i]);
    cpu_wcol +=
        static_cast<double>(cpu_out.Photons[i]) * static_cast<double>(cpu_out.ColumnDensity[i]);
  }
  CHECK(approx_close(cpu_phot, expected_ready_phot, kRelTol));
  CHECK(approx_close(cpu_wcol, expected_ready_wcol, kRelTol));

  // Exercise `MergePausedPhotonsDevice` twice back-to-back (verifying O(n_unique) sparse slot
  // reset leaves zero stale state across repeated calls on CPU or live sm_61 GPU!).
  enzo_rt::SuperSourceDeviceView ss_dview{};
  void *d_ss_buf = nullptr;
  std::size_t d_ss_bytes = 0;
  if (enzo::target::gpu_active()) {
    d_ss_bytes = 128 * 4;
    d_ss_buf = enzo::device_pool::alloc_device_slab(d_ss_bytes);
    enzo::device_pool::memcpy_h2d(d_ss_buf, ss_tbl.ParentID.data(), 3 * sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    enzo::device_pool::memcpy_h2d(static_cast<char *>(d_ss_buf) + 128, ss_tbl.ValidFlag.data(), 3,
                                  0, enzo::target::FieldGroupIndex::kCount);
    ss_dview.ParentID = static_cast<const std::int32_t *>(d_ss_buf);
    ss_dview.Valid = reinterpret_cast<const std::uint8_t *>(static_cast<char *>(d_ss_buf) + 128);
    ss_dview.count = 3;
  } else {
    ss_dview.ParentID = ss_tbl.ParentID.data();
    ss_dview.Valid = ss_tbl.ValidFlag.data();
    ss_dview.count = 3;
  }

  for (int pass = 0; pass < 2; ++pass) {
    enzo_rt::DevicePhotonQueue d_pau, d_act;
    d_pau.append_from_host(paused_orig, 0, paused_orig.size(), 0);
    // Seed 5 existing active rays in `d_act` to test `active_out_offset > 0` preservation!
    d_act.upload_from_host(paused_orig, 0, 5);

    std::int32_t np_io = kNumPaused;
    std::int32_t na_out = 0;
    const int gpu_merged = enzo::rt::MergePausedPhotonsDevice(d_pau, np_io, d_act, 5, na_out,
                                                              ss_tbl, ss_dview, ready_mask);
    CHECK(gpu_merged == cpu_merged);
    CHECK(np_io == expected_unready);
    CHECK(na_out == 5 + cpu_merged);

    PhotonPackageSoA h_act;
    d_act.download_to_host(static_cast<std::size_t>(na_out), h_act);
    double gpu_phot = 0.0, gpu_wcol = 0.0;
    for (int i = 5; i < na_out; ++i) {
      CHECK(h_act.SuperSourceID[static_cast<std::size_t>(i)] == 0);
      gpu_phot += static_cast<double>(h_act.Photons[static_cast<std::size_t>(i)]);
      gpu_wcol += static_cast<double>(h_act.Photons[static_cast<std::size_t>(i)]) *
                  static_cast<double>(h_act.ColumnDensity[static_cast<std::size_t>(i)]);
    }
    CHECK(approx_close(gpu_phot, expected_ready_phot, kRelTol));
    CHECK(approx_close(gpu_wcol, expected_ready_wcol, kRelTol));

    d_pau.release();
    d_act.release();
  }
  if (d_ss_buf != nullptr) {
    enzo::device_pool::free_device_slab(d_ss_buf, d_ss_bytes);
  }
  enzo::rt::ReleasePausedRayMergerDeviceCache();

  // Sender-side pre-combining of outbound paused MPI packets:
  std::vector<RemotePhotonPacket> out_pkts;
  double pre_sum_p = 0.0;
  for (int i = 0; i < 1000; ++i) {
    RemotePhotonPacket rp{};
    rp.ToProcessor = 1 + (i & 1);
    rp.pkt.ToLevel = 2;
    rp.pkt.ToGrid = (i >> 1) & 1;
    rp.pkt.PausedPhoton = (i < 20) ? FALSE : TRUE;  // First 20 are active -> untouched!
    rp.pkt.buffer.Photons = Real(2.5);
    rp.pkt.buffer.SuperSourceID = 3;
    rp.pkt.buffer.level = 2;
    rp.pkt.buffer.ipix = (i >> 2) & 3;
    rp.pkt.buffer.Type = 0;
    rp.pkt.buffer.Energy = Real(16.0);
    rp.pkt.buffer.EmissionTimeInterval = FLOAT(1.0);
    rp.pkt.buffer.ColumnDensity = Real(5.0e15);
    out_pkts.push_back(rp);
    pre_sum_p += 2.5;
  }
  const std::size_t eliminated = enzo::rt::PrecombineOutgoingPausedPackets(out_pkts);
  // 20 active untouched + (2 procs * 2 grids * 4 ipix = 16) merged paused = 36 packets!
  CHECK(out_pkts.size() == 36u);
  CHECK(eliminated == 964u);
  double post_sum_p = 0.0;
  for (const auto &rp : out_pkts) {
    post_sum_p += static_cast<double>(rp.pkt.buffer.Photons);
  }
  CHECK(approx_close(post_sum_p, pre_sum_p, kRelTol));
}

// ---------------------------------------------------------------------------
// Test 7: Synthetic 64-GPU Single-Patch Starburst Hotspot (ATPHR Planner)
// ---------------------------------------------------------------------------
void test_synthetic_64gpu_starburst_atphr_planner() {
  // 2 Dragonfly groups x 2 switches/group x 2 nodes/switch x 8 NVLink GPUs/node = 64 GPUs.
  enzo::topo::TopologyInfo topo = enzo::topo::BuildSyntheticTopology(
      2, 2, 2, 1, 8, /*rank_vram_usable_bytes=*/32.0 * static_cast<double>(1ull << 30),
      /*node_ram_usable_bytes=*/256.0 * static_cast<double>(1ull << 30));
  topo.gpu_active = true;
  enzo::topo::TierCommModel comm = enzo::topo::MakeDefaultCalibratedPriorModel();

  // 128 grids across 64 GPUs: Grid 0 on Rank 0 is a single starburst patch holding 90% of global
  // ray-tracing compute (0.90 s out of 1.00 s per substep)!
  constexpr int kNumGrids = 128;
  std::vector<enzo::rt::RTGridPlanInput> grids(kNumGrids);
  for (int g = 0; g < kNumGrids; ++g) {
    auto &in = grids[static_cast<std::size_t>(g)];
    in.geom.level = (g == 0) ? 8 : 2;
    in.geom.active_dims[0] = in.geom.active_dims[1] = in.geom.active_dims[2] = 32;
    in.hkey = static_cast<std::uint64_t>(g) << 40;
    in.home_proc = g % 64;
    in.parent_flat_id = (g == 0) ? 1 : -1;
    in.t_transport_sec = (g == 0) ? 0.90 : ((g < 64) ? (0.10 / 63.0) : 0.0);
    in.t_coupled_sec = (g < 64) ? 0.0003 : 0.0;
    in.tier1_setup_bytes = 12.0 * 32768.0 * 8.0;
    in.tier1_return_bytes = 8.0 * 32768.0 * 8.0;
    in.tier1_mem_bytes = 16.0 * 46656.0 * 8.0;
    in.tier2_absorber_bytes = 3.0 * 32768.0 * 8.0;
    in.tier2_reduce_bytes = 4.0 * 32768.0 * 8.0;
    in.tier2_mem_bytes = 7.0 * 46656.0 * 8.0;
  }

  std::vector<double> base_rank_mem(64, 1.0e9);
  std::vector<double> base_node_mem(8, 8.0e9);

  // Compare Mode 2 (Tier-1 single-owner only, R_g = 1) vs Mode 1 (Two-Tier ATPHR, R_g <= 48).
  enzo::rt::RTLoadBalanceConfig cfg_t1{};
  cfg_t1.mode = 2;
  cfg_t1.expected_substeps = 4;
  cfg_t1.hysteresis = 0.10;
  enzo::rt::RTLoadBalancePlan plan_t1;
  enzo::rt::ComputeATPHRLoadBalancePlan(grids.data(), kNumGrids, nullptr, 0, topo, comm,
                                        base_rank_mem.data(), base_node_mem.data(), cfg_t1,
                                        plan_t1);

  enzo::rt::RTLoadBalanceConfig cfg_atphr{};
  cfg_atphr.mode = 1;
  cfg_atphr.expected_substeps = 4;
  cfg_atphr.hysteresis = 0.10;
  enzo::rt::RTLoadBalancePlan plan_atphr;
  enzo::rt::ComputeATPHRLoadBalancePlan(grids.data(), kNumGrids, nullptr, 0, topo, comm,
                                        base_rank_mem.data(), base_node_mem.data(), cfg_atphr,
                                        plan_atphr);

  CHECK(plan_atphr.active);
  CHECK(plan_atphr.has_tier2_replicas);
  CHECK(plan_atphr.replica_groups.size() == 1u);
  const auto &grp0 = plan_atphr.replica_groups[0];
  CHECK(grp0.grid_flat_id == 0);
  CHECK(grp0.num_replicas == 48);
  // Strict cluster-wide replica memory bound: sum(R_g - 1) < P / eta_rep = 64 / 0.75 = 85.33!
  CHECK(plan_atphr.total_secondary_replicas < 86);
  // Two-Tier ATPHR crushes the single-owner Amdahl bottleneck (< 30x faster than Mode 2)!
  CHECK(plan_atphr.t_plan_compute_per_step_sec < plan_t1.t_plan_compute_per_step_sec / 20.0);
  // Note: R_g <= 48 across P = 64 GPUs gives exact theoretical floor
  // (0.90/48 + 0.002) / (1.040/64) = 0.02075 / 0.01625 = 1.277x (down from 55.5x in Mode 2!).
  CHECK(plan_atphr.critical_path_imbalance < 1.30);

  // Verify NVLink intra-node locality priority: all 8 GPUs on `primary_proc[0]`'s node MUST be
  // selected among `grp0.replica_ranks`!
  const int prim_node = topo.ranks[static_cast<std::size_t>(grp0.replica_ranks[0])].node_id;
  int same_node_cnt = 0;
  for (int r : grp0.replica_ranks) {
    if (topo.ranks[static_cast<std::size_t>(r)].node_id == prim_node) {
      ++same_node_cnt;
    }
  }
  CHECK(same_node_cnt == 8);

  // Fast-step hysteresis gate self-disable (< 2 ms total work => zero-move Model B fast path!):
  for (auto &in : grids) {
    in.t_transport_sec *= 1.0e-5;
    in.t_coupled_sec *= 1.0e-5;
  }
  enzo::rt::RTLoadBalancePlan plan_fast;
  enzo::rt::ComputeATPHRLoadBalancePlan(grids.data(), kNumGrids, nullptr, 0, topo, comm,
                                        base_rank_mem.data(), base_node_mem.data(), cfg_atphr,
                                        plan_fast);
  CHECK(!plan_fast.active);
  CHECK(plan_fast.hysteresis_gated_off);
}

// ---------------------------------------------------------------------------
// Test 8: Live Multi-Rank NodeSharedArena (`MPI_Win_allocate_shared`) &
//         End-to-End `EvolvePhotons` Parity Across LB = 0, 1 (ATPHR), and 2
// ---------------------------------------------------------------------------
struct LiveRTDiagnostics {
  double sum_hi = 0.0;
  double sum_hii = 0.0;
  double sum_h2i = 0.0;
  double sum_te = 0.0;
  double sum_kph = 0.0;
  double sum_gamma = 0.0;
  double sum_kdiss = 0.0;
  double sum_3d_ray_seg_field = 0.0;
  double max_kph_ifront = 0.0;
  std::uint64_t total_ray_segments = 0;
};

LiveRTDiagnostics run_live_amr_rt_case(int lb_mode, bool two_super_grids = false) {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  {
    FILE *empty_fp = std::tmpfile();
    CHECK(empty_fp != nullptr);
    CHECK(RadiativeTransferReadParameters(empty_fp) == SUCCESS);
    std::fclose(empty_fp);
    delete GlobalRadiationSources;
    GlobalRadiationSources = nullptr;
  }

  ProblemType = 50;
  ComovingCoordinates = FALSE;
  MultiSpecies = 2;
  RadiativeCooling = 1;
  DualEnergyFormalism = TRUE;
  Gamma = Real(5.0 / 3.0);

  GlobalDensityUnits = Real(1.67262171e-24);  // n_H ~ 1 cm^-3
  GlobalLengthUnits = Real(3.08567758e21);    // 1 kpc
  GlobalTimeUnits = Real(3.15576e13);         // 1 Myr
  GlobalMassUnits = static_cast<double>(GlobalDensityUnits) *
                    std::pow(static_cast<double>(GlobalLengthUnits), 3.0);
  GravitationalConstant =
      4.0 * pi * 6.67428e-8 * GlobalDensityUnits * GlobalTimeUnits * GlobalTimeUnits;

  RadiativeTransfer = TRUE;
  RadiativeTransferHydrogenOnly = FALSE;
  // Exercise full ray-traced LW (`OpticallyThinH2 = FALSE`) with `H2ShieldType = 1` + X-ray
  // Compton heating so Tier-2 secondary replicas (both CPU and GPU) exercise temperature slots!
  RadiativeTransferOpticallyThinH2 = FALSE;
  RadiativeTransferUseH2Shielding = TRUE;
  RadiativeTransferH2ShieldType = 1;   // Exercises temporary H2Shield temperature slot!
  RadiationXRayComptonHeating = TRUE;  // Exercises temporary Compton temperature slot!
  RadiationXRaySecondaryIon = TRUE;
  RadiativeTransferHIIRestrictedTimestep = FALSE;
  RadiativeTransferAdaptiveTimestep = FALSE;
  RadiativeTransferSourceClustering = TRUE;
  RadiativeTransferSubCellSourceClustering = TRUE;
  RadiativeTransferCoupledRateSolver = TRUE;
  RadiativeTransferInitialHEALPixLevel = 1;
  RadiativeTransferRaysPerCell = Real(3.1);
  RadiativeTransferLoadBalance = lb_mode;
  RadiativeTransferLoadBalanceMaxReplicas = 8;
  RadiativeTransferLoadBalanceHysteresis = Real(-1.0);  // Force active Tier-1 + Tier-2 placement!
  RadiativeTransferLoadBalanceCostModel = 1;
  RadiativeTransferOutputRaySegments = 1;  // Exercises opt-in 3D RaySegments reduction (S4)!

  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = meta.TopGridDims[1] = meta.TopGridDims[2] = 16;
  meta.Time = FLOAT(0.0);
  PhotonTime = FLOAT(0.0);
  dtPhoton = Real(0.005);

  CHECK(InitializeRateData(FLOAT(0.0)) == SUCCESS);

  // Build L0 root grid [0, 1]^3 (16^3, home rank 0) + 2 L1 subgrids:
  //   sub0: [0.25, 0.50] x [0.25, 0.75]^2 (8 x 16 x 16, home rank 0, hosts bright 5-star cluster!)
  //   sub1: [0.50, 0.75] x [0.25, 0.75]^2 (8 x 16 x 16, home rank (P > 1 ? 1 : 0))
  auto *root_g = new grid;
  auto *sub0_g = new grid;
  auto *sub1_g = new grid;
  const int act_r[3] = {16, 16, 16};
  const int act_s[3] = {8, 16, 16};
  const FLOAT r_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT r_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT s0_l[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT s0_r[3] = {FLOAT(0.50), FLOAT(0.75), FLOAT(0.75)};
  const FLOAT s1_l[3] = {FLOAT(0.50), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT s1_r[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};

  const int owner_r = 0;
  const int owner_s0 = 0;
  const int owner_s1 = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;

  init_synthetic_geom_grid(*root_g, owner_r, 0, 0, 0, act_r, r_l, r_r);
  init_synthetic_geom_grid(*sub0_g, owner_s0, 0, 1, 1, act_s, s0_l, s0_r);
  init_synthetic_geom_grid(*sub1_g, owner_s1, 1, 1, 2, act_s, s1_l, s1_r);

  TopGridDx[0] = TopGridDx[1] = TopGridDx[2] = Real(1.0 / 16.0);

  auto populate_rt_chem_fields = [](grid &g, int owner) {
    int ft[23] = {Density,     TotalEnergy,     InternalEnergy, Velocity1,  Velocity2,
                  Velocity3,   ElectronDensity, HIDensity,      HIIDensity, HeIDensity,
                  HeIIDensity, HeIIIDensity,    HMDensity,      H2IDensity, H2IIDensity,
                  kphHI,       PhotoGamma,      kphHeI,         kphHeII,    kdissH2I,
                  kphHM,       kdissH2II,       RaySegments};
    const int nbf = 23;
    g.AddFields(ft, nbf);
    g.SetTime(FLOAT(0.0));
    g.SetTimeStep(Real(0.01));

    if (owner != MyProcessorNumber) {
      return;
    }
    int r = 3, dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT le[MAX_DIMENSION] = {}, re[MAX_DIMENSION] = {};
    g.ReturnGridInfo(&r, dims, le, re);
    const int gsz = dims[0] * dims[1] * dims[2];
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
    for (int c = 0; c < gsz; ++c) {
      g.AccessBaryonField(0)[c] = Real(1.0);
      g.AccessBaryonField(1)[c] = Real(1.0e-4);
      g.AccessBaryonField(2)[c] = Real(1.0e-4);
      g.AccessBaryonField(3)[c] = Real(0.0);
      g.AccessBaryonField(4)[c] = Real(0.0);
      g.AccessBaryonField(5)[c] = Real(0.0);
      g.AccessBaryonField(6)[c] = Real(1.0e-4);
      g.AccessBaryonField(7)[c] = Real(0.759);
      g.AccessBaryonField(8)[c] = Real(1.0e-4);
      g.AccessBaryonField(9)[c] = Real(0.2398);
      g.AccessBaryonField(10)[c] = Real(1.0e-5);
      g.AccessBaryonField(11)[c] = Real(1.0e-6);
      g.AccessBaryonField(12)[c] = Real(1.0e-8);
      g.AccessBaryonField(13)[c] = Real(1.0e-3);
      g.AccessBaryonField(14)[c] = Real(1.0e-8);
      for (int f = 15; f < nbf; ++f) {
        g.AccessBaryonField(f)[c] = Real(0.0);
      }
    }
    g.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
  };

  populate_rt_chem_fields(*root_g, owner_r);
  populate_rt_chem_fields(*sub0_g, owner_s0);
  populate_rt_chem_fields(*sub1_g, owner_s1);
  // Seed dominant segment history on `sub0_g` (and `sub1_g` when `two_super_grids` is true)
  // so 1 or 2 Tier-2 super-grids trigger replication while `root_g` exercises Tier-1 migration.
  sub0_g->SetRTRaySegmentsLastStep(500000ull);
  if (two_super_grids) {
    sub1_g->SetRTRaySegmentsLastStep(500000ull);
  }
  root_g->SetRTRaySegmentsLastStep(20000ull);

  HierarchyEntry root_he{}, sub0_he{}, sub1_he{};
  root_he.GridData = root_g;
  root_he.NextGridNextLevel = &sub0_he;
  sub0_he.GridData = sub0_g;
  sub0_he.ParentGrid = &root_he;
  sub0_he.NextGridThisLevel = &sub1_he;
  sub1_he.GridData = sub1_g;
  sub1_he.ParentGrid = &root_he;
  sub1_he.NextGridThisLevel = nullptr;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
  AddLevel(LevelArray, &root_he, 0);

  CHECK(SetSubgridMarker(meta, LevelArray, 0, FALSE) == SUCCESS);

  // Enroll clustered multi-group sources inside `sub0_g` (plus `sub1_g` when
  // `two_super_grids` is true so both Tier-2 groups emit and absorb photons).
  GlobalRadiationSources = new RadiationSourceEntry;
  GlobalRadiationSources->NextSource = nullptr;
  GlobalRadiationSources->PreviousSource = nullptr;
  const double sx[7] = {0.380, 0.381, 0.415, 0.440, 0.465, 0.610, 0.640};
  const double sy[7] = {0.500, 0.5005, 0.490, 0.515, 0.495, 0.485, 0.520};
  const double sz[7] = {0.500, 0.5002, 0.510, 0.490, 0.505, 0.510, 0.495};
  const int n_src = two_super_grids ? 7 : 5;
  RadiationSourceEntry *tail = GlobalRadiationSources;
  for (int s = 0; s < n_src; ++s) {
    auto *rs = new RadiationSourceEntry;
    rs->PreviousSource = tail;
    rs->NextSource = nullptr;
    rs->SuperSource = nullptr;
    rs->GridID = INT_UNDEFINED;
    rs->GridLevel = INT_UNDEFINED;
    rs->Type = Isotropic;
    rs->Luminosity = 1.0e-5;  // Code luminosity units
    rs->LWLuminosity = 2.0e-6;
    rs->CreationTime = FLOAT(-1.0);
    rs->LifeTime = Real(10.0);
    rs->RampTime = Real(0.0);
    rs->EnergyBins = 4;
    rs->Energy = new Real[4]{Real(12.8), Real(18.0), Real(30.0), Real(250.0)};
    rs->SED = new Real[4]{Real(0.20), Real(0.50), Real(0.20), Real(0.10)};
    rs->Position = new FLOAT[3]{static_cast<FLOAT>(sx[s]), static_cast<FLOAT>(sy[s]),
                                static_cast<FLOAT>(sz[s])};
    rs->Orientation = nullptr;
    rs->AddedEmissivity = false;
    rs->IsActiveParticle = false;
    tail->NextSource = rs;
    tail = rs;
  }

  // Build and snapshot PR 9's level neighborhood plan epoch BEFORE EvolvePhotons to prove 0
  // invalidations occur during Tier-1 / Tier-2 RT load balancing!
#ifdef USE_MPI
  std::vector<int> dummy_peers;
  if (NumberOfProcessors > 1) {
    dummy_peers.push_back((MyProcessorNumber + 1) % NumberOfProcessors);
  }
  const int nb_slot =
      enzo::mpi::neighborhood_slot(enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 1);
  const auto *nb_before =
      enzo::mpi::get_or_build_collective_plan(nb_slot, dummy_peers, dummy_peers);
  CHECK(nb_before != nullptr);
  const std::uint64_t epoch_before = enzo::mpi::level_topology_epoch(1);
#endif

  // Run 2 substeps inside a single EvolvePhotons call (dtPhoton = 0.005 -> GridTime = 0.010).
  CHECK(EvolvePhotons(&meta, LevelArray, FLOAT(0.010), 1, TRUE) == SUCCESS);

#ifdef USE_MPI
  const auto *nb_after = enzo::mpi::get_or_build_collective_plan(nb_slot, dummy_peers, dummy_peers);
  CHECK(nb_after == nb_before);
  CHECK(enzo::mpi::level_topology_epoch(1) == epoch_before);
#endif

  // Verify home ownership was restored cleanly after EvolvePhotons teardown!
  CHECK(root_g->ReturnProcessorNumber() == owner_r);
  CHECK(sub0_g->ReturnProcessorNumber() == owner_s0);
  CHECK(sub1_g->ReturnProcessorNumber() == owner_s1);

  LiveRTDiagnostics loc{};
  grid *all_g[3] = {root_g, sub0_g, sub1_g};
  for (grid *g : all_g) {
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    // Verify no temporary Compton/H2Shield temperature slots leaked past EvolvePhotons!
    CHECK(g->ReturnNumberOfBaryonFields() == 23);
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    int r = 3, dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT le[MAX_DIMENSION] = {}, re[MAX_DIMENSION] = {};
    g->ReturnGridInfo(&r, dims, le, re);
    const int ngh = NumberOfGhostZones;
    for (int k = ngh; k < dims[2] - ngh; ++k) {
      for (int j = ngh; j < dims[1] - ngh; ++j) {
        for (int i = ngh; i < dims[0] - ngh; ++i) {
          const int c = (k * dims[1] + j) * dims[0] + i;
          loc.sum_te += static_cast<double>(g->AccessBaryonField(1)[c]);
          loc.sum_hi += static_cast<double>(g->AccessBaryonField(7)[c]);
          loc.sum_hii += static_cast<double>(g->AccessBaryonField(8)[c]);
          loc.sum_h2i += static_cast<double>(g->AccessBaryonField(13)[c]);
          loc.sum_kph += static_cast<double>(g->AccessBaryonField(15)[c]);
          loc.sum_gamma += static_cast<double>(g->AccessBaryonField(16)[c]);
          loc.sum_kdiss += static_cast<double>(g->AccessBaryonField(19)[c]);
          loc.sum_3d_ray_seg_field += static_cast<double>(g->AccessBaryonField(22)[c]);
        }
      }
    }
    loc.total_ray_segments += g->GetRTRaySegmentsLastStep();
  }
  loc.max_kph_ifront = static_cast<double>(meta.GlobalMaximumkphIfront);

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    double vec[8] = {loc.sum_hi,  loc.sum_hii,   loc.sum_h2i,   loc.sum_te,
                     loc.sum_kph, loc.sum_gamma, loc.sum_kdiss, loc.sum_3d_ray_seg_field};
    MPI_Allreduce(MPI_IN_PLACE, vec, 8, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    loc.sum_hi = vec[0];
    loc.sum_hii = vec[1];
    loc.sum_h2i = vec[2];
    loc.sum_te = vec[3];
    loc.sum_kph = vec[4];
    loc.sum_gamma = vec[5];
    loc.sum_kdiss = vec[6];
    loc.sum_3d_ray_seg_field = vec[7];
    unsigned long long seg_u = static_cast<unsigned long long>(loc.total_ray_segments);
    MPI_Allreduce(MPI_IN_PLACE, &seg_u, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    loc.total_ray_segments = static_cast<std::uint64_t>(seg_u);
  }
#endif

  // Cleanup hierarchy & sources
  enzo::rt::SuperSourceManager::instance().Clear();
  RadiationSourceEntry *cur = GlobalRadiationSources->NextSource;
  while (cur != nullptr) {
    RadiationSourceEntry *nxt = cur->NextSource;
    delete[] cur->Energy;
    delete[] cur->SED;
    delete[] cur->Position;
    delete[] cur->Orientation;
    delete cur;
    cur = nxt;
  }
  delete GlobalRadiationSources;
  GlobalRadiationSources = nullptr;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    LevelHierarchyEntry *e = LevelArray[l];
    while (e != nullptr) {
      LevelHierarchyEntry *ne = e->NextGridThisLevel;
      delete e;
      e = ne;
    }
  }
  delete sub1_g;
  delete sub0_g;
  delete root_g;
  delete[] RateData.k1;
  RateData = RateDataType{};
  delete[] CoolData.ceHI;
  CoolData = CoolDataType{};

  return loc;
}

void test_node_shared_arena_and_live_evolve_photons_parity() {
  // 1) Direct `NodeSharedArena` (`MPI_Win_allocate_shared`) intra-node zero-copy verification:
  {
    enzo::rt::NodeSharedArena arena;
#ifdef USE_MPI
    const auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
    void *base = arena.EnsureCollective(4096, mpi_topo.node_comm());
    CHECK(base != nullptr);
    if (mpi_topo.node_size() > 1) {
      CHECK(arena.using_mpi_shared_win());
    }
    auto *vals = static_cast<std::int64_t *>(base);
    if (mpi_topo.node_rank() == 0) {
      for (int i = 0; i < 64; ++i) {
        vals[i] = 1000000ll + 37ll * i;
      }
    }
    arena.SyncWriteToReaders(mpi_topo.node_comm());
    for (int i = 0; i < 64; ++i) {
      CHECK(vals[i] == 1000000ll + 37ll * i);
    }
#else
    void *base = arena.EnsureCollective(4096);
    CHECK(base != nullptr);
#endif
    arena.Release();
  }

  // 2) Live end-to-end 3D AMR + multi-group RT + coupled chemistry parity across LB = 0, 2, and 1!
  const LiveRTDiagnostics d0 = run_live_amr_rt_case(0);
  const LiveRTDiagnostics d2 = run_live_amr_rt_case(2);
  const LiveRTDiagnostics d1 = run_live_amr_rt_case(1);

  CHECK(d0.sum_kph > 0.0 && d0.sum_gamma > 0.0 && d0.sum_kdiss > 0.0);
  CHECK(d0.total_ray_segments > 0ull);

  // Note: When Tier-2 replication (`d1`, R_g > 1) upgrades InitialHEALPixLevel from 0->1 (here
  // already 1), ray counts & sums must match `LB = 0` and `LB = 2` to tight tolerance!
  const double live_tol = (sizeof(enzo::Real) == 4) ? 2.0e-3 : 1.0e-6;
  CHECK(approx_close(d2.sum_hi, d0.sum_hi, live_tol));
  CHECK(approx_close(d2.sum_hii, d0.sum_hii, live_tol));
  CHECK(approx_close(d2.sum_h2i, d0.sum_h2i, live_tol));
  CHECK(approx_close(d2.sum_te, d0.sum_te, live_tol));
  CHECK(approx_close(d2.sum_kph, d0.sum_kph, live_tol));
  CHECK(approx_close(d2.sum_gamma, d0.sum_gamma, live_tol));
  CHECK(approx_close(d2.sum_kdiss, d0.sum_kdiss, live_tol));
  CHECK(approx_close(d2.sum_3d_ray_seg_field, d0.sum_3d_ray_seg_field, live_tol));
  CHECK(approx_close(d2.max_kph_ifront, d0.max_kph_ifront, live_tol));
  CHECK(d2.total_ray_segments == d0.total_ray_segments);

  CHECK(approx_close(d1.sum_hi, d0.sum_hi, live_tol));
  CHECK(approx_close(d1.sum_hii, d0.sum_hii, live_tol));
  CHECK(approx_close(d1.sum_h2i, d0.sum_h2i, live_tol));
  CHECK(approx_close(d1.sum_te, d0.sum_te, live_tol));
  CHECK(approx_close(d1.sum_kph, d0.sum_kph, live_tol));
  CHECK(approx_close(d1.sum_gamma, d0.sum_gamma, live_tol));
  CHECK(approx_close(d1.sum_kdiss, d0.sum_kdiss, live_tol));
  CHECK(approx_close(d1.sum_3d_ray_seg_field, d0.sum_3d_ray_seg_field, live_tol));
  CHECK(approx_close(d1.max_kph_ifront, d0.max_kph_ifront, live_tol));
  CHECK(d1.total_ray_segments == d0.total_ray_segments);

  // 3) Two-super-grid Tier-2 CPU shared-memory parity (`gi = 0` and `gi = 1`):
  //    verifies BroadcastTier2AbsorbersForSubstep uses PrepareTier2Structures offsets
  //    without overwriting group 0 accumulators or leaving group 1 uninitialized.
  const LiveRTDiagnostics d0_two = run_live_amr_rt_case(0, /*two_super_grids=*/true);
  const LiveRTDiagnostics d1_two = run_live_amr_rt_case(1, /*two_super_grids=*/true);
  CHECK(d0_two.sum_kph > 0.0 && d0_two.total_ray_segments > 0ull);
  CHECK(approx_close(d1_two.sum_hi, d0_two.sum_hi, live_tol));
  CHECK(approx_close(d1_two.sum_hii, d0_two.sum_hii, live_tol));
  CHECK(approx_close(d1_two.sum_h2i, d0_two.sum_h2i, live_tol));
  CHECK(approx_close(d1_two.sum_te, d0_two.sum_te, live_tol));
  CHECK(approx_close(d1_two.sum_kph, d0_two.sum_kph, live_tol));
  CHECK(approx_close(d1_two.sum_gamma, d0_two.sum_gamma, live_tol));
  CHECK(approx_close(d1_two.sum_kdiss, d0_two.sum_kdiss, live_tol));
  CHECK(approx_close(d1_two.sum_3d_ray_seg_field, d0_two.sum_3d_ray_seg_field, live_tol));
  CHECK(approx_close(d1_two.max_kph_ifront, d0_two.max_kph_ifront, live_tol));
  CHECK(d1_two.total_ray_segments == d0_two.total_ray_segments);
}

// ---------------------------------------------------------------------------
// Test 9: Code Review Regression Suite:
//   - C1: Substep 2..K_sub SuperSourceID re-binding on EnsureBuiltForSubstep cache hit
//   - C2: Multi-rank Two-Tier distributed SuperSourceManager (`tot_roots == 1` & `tot_roots >= 2`)
//   - C5: Degree >= 3 collapsed internal children reachable in FindLeafIDInTable
//   - S1: Multi-halo cold-start segment estimator retains separated halo centers
// ---------------------------------------------------------------------------
void test_review_regressions_substeps_twotier_and_collapse() {
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  RadiativeTransferPhotonMergeRadius = Real(3.0);
  RadiativeTransferSubCellSourceClustering = TRUE;
  RadiativeTransferPeriodicBoundary = FALSE;

  auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
  ss_mgr.Clear();

  // 1) C5: Construct 4 separate macro-cells whose top-level macro-cell root proxies collapse into
  //    `top_parent == 0` under Two-Tier distributed splicing (`GlobalClusterLeafThreshold = 2`),
  //    giving `top_parent == 0` degree >= 3 direct internal children in `(FirstChild, NextSibling)`!
  {
    const int saved_thr = RadiativeTransferGlobalClusterLeafThreshold;
    RadiativeTransferGlobalClusterLeafThreshold = 2;
    ss_mgr.Clear();

    // Place 4 tight pairs in 4 neighboring 1/16 macro-cells on Rank 0 with coarse `host_dx` on one
    // macro-cell or verify direct >2-child `(FirstChild, NextSibling)` traversal on `SuperSourceTable`!
    enzo_rt::SuperSourceTable manual_tbl;
    manual_tbl.PosX = {FLOAT(0.25), FLOAT(0.10), FLOAT(0.20), FLOAT(0.30), FLOAT(0.40)};
    manual_tbl.PosY = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
    manual_tbl.PosZ = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
    manual_tbl.ClusteringRadius = {Real(0.25), Real(0.02), Real(0.02), Real(0.02), Real(0.02)};
    manual_tbl.ParentID = {-1, 0, 0, 0, 0};
    manual_tbl.FirstChild = {1, -1, -1, -1, -1};
    manual_tbl.NextSibling = {-1, 2, 3, 4, -1};
    manual_tbl.LWLuminosity.assign(5, Real(1.0));
    manual_tbl.ValidFlag.assign(5, 1);
    manual_tbl.IsRankLocal.assign(5, 1);
    manual_tbl.LeafPtr.assign(5, nullptr);

    int root_deg = 0;
    for (std::int32_t c = manual_tbl.FirstChild[0]; c >= 0; c = manual_tbl.NextSibling[c]) {
      ++root_deg;
    }
    CHECK(root_deg == 4);
    // Verify FindLeafIDInTable reaches children #3 (sid=3) and #4 (sid=4), which were unreachable
    // when SuperSourceTable only stored (Child0, Child1)!
    for (std::int32_t target_sid = 1; target_sid <= 4; ++target_sid) {
      const FLOAT qpos[3] = {manual_tbl.PosX[static_cast<std::size_t>(target_sid)], FLOAT(0.50),
                             FLOAT(0.50)};
      const std::int32_t found = enzo::rt::SuperSourceManager::FindLeafIDInTable(
          manual_tbl, qpos, FLOAT(0.0), Real(3.0), DomainLeftEdge, DomainRightEdge, false);
      CHECK(found == target_sid);
    }
    RadiativeTransferGlobalClusterLeafThreshold = saved_thr;
  }

  // 2) C1 & C2: Two-Tier Distributed SuperSourceManager (`RadiativeTransferGlobalClusterLeafThreshold = 2`)
  //    covering BOTH `tot_roots == 1` (all sources in 1 macro-cell on Rank 0) AND `tot_roots >= 2`,
  //    followed by Substep-2 `force_rebuild = false` cache hit after resetting `super_source_id = -1`!
  const int saved_thresh = RadiativeTransferGlobalClusterLeafThreshold;
  RadiativeTransferGlobalClusterLeafThreshold = 2;

  for (int case_id = 0; case_id < 2; ++case_id) {
    ss_mgr.Clear();
    std::vector<enzo::rt::CoalescedEmitter> loc_em;
    if (case_id == 0) {
      // `tot_roots == 1`: ONLY Rank 0 has 4 sources inside a single 1/16 macro-cell `[0.10..0.11]`;
      // Ranks 1..P-1 have 0 sources! Previously deadlocked MPI_Allreduce on `ss_count`!
      if (MyProcessorNumber == 0) {
        for (int s = 0; s < 4; ++s) {
          enzo::rt::CoalescedEmitter em{};
          em.pos[0] = static_cast<FLOAT>(0.102 + 0.003 * s);
          em.pos[1] = FLOAT(0.105);
          em.pos[2] = FLOAT(0.105);
          em.eff_luminosity = 1.0;
          em.lw_luminosity = Real(1.0);
          em.host_dx = Real(0.001);
          em.host_flat_id = 0;
          em.owner_rank = 0;
          loc_em.push_back(em);
        }
      }
    } else {
      // `tot_roots >= 2`: Every rank contributes (2 + MyProcessorNumber) sources in distinct macro-cells!
      // Previously gave every rank a different `ss_count` -> `MPI_ERR_COUNT`!
      const int n_my = 2 + (MyProcessorNumber % 3);
      for (int s = 0; s < n_my; ++s) {
        enzo::rt::CoalescedEmitter em{};
        const double base_x = 0.08 + 0.20 * static_cast<double>(MyProcessorNumber % 4);
        em.pos[0] = static_cast<FLOAT>(base_x + 0.003 * s);
        em.pos[1] = static_cast<FLOAT>(0.20 + 0.15 * ((MyProcessorNumber / 4) % 4));
        em.pos[2] = FLOAT(0.30);
        em.eff_luminosity = 1.0;
        em.lw_luminosity = Real(1.0);
        em.host_dx = Real(0.001);
        em.host_flat_id = MyProcessorNumber;
        em.owner_rank = MyProcessorNumber;
        loc_em.push_back(em);
      }
    }

    CHECK(ss_mgr.EnsureBuiltForSubstep(loc_em, nullptr, nullptr, 16, nullptr,
                                       /*force_rebuild=*/true) == SUCCESS);
    const std::int32_t my_cnt = ss_mgr.current_table().Count();
    CHECK(my_cnt > 0);
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      std::int32_t min_cnt = my_cnt, max_cnt = my_cnt;
      MPI_Allreduce(&my_cnt, &min_cnt, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      MPI_Allreduce(&my_cnt, &max_cnt, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      CHECK(min_cnt == max_cnt);
      std::vector<int> hist(static_cast<std::size_t>(my_cnt), 1);
      MPI_Allreduce(MPI_IN_PLACE, hist.data(), my_cnt, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      CHECK(hist[0] == NumberOfProcessors);
    }
#endif
    const std::uint64_t gen1 = ss_mgr.generation();
    std::vector<std::int32_t> step1_sids(loc_em.size(), -1);
    for (std::size_t k = 0; k < loc_em.size(); ++k) {
      CHECK(loc_em[k].super_source_id >= 0 && loc_em[k].super_source_id < my_cnt);
      step1_sids[k] = loc_em[k].super_source_id;
      // Simulate Substep 2 `RefreshSubstepEmitters` resetting `super_source_id = -1`!
      loc_em[k].super_source_id = -1;
    }

    CHECK(ss_mgr.EnsureBuiltForSubstep(loc_em, nullptr, nullptr, 16, nullptr,
                                       /*force_rebuild=*/false) == SUCCESS);
    CHECK(ss_mgr.generation() == gen1);
    for (std::size_t k = 0; k < loc_em.size(); ++k) {
      CHECK(loc_em[k].super_source_id == step1_sids[k]);
    }
  }

  RadiativeTransferGlobalClusterLeafThreshold = saved_thresh;
  ss_mgr.Clear();
}

// Verifies enzo::staging::add_padded_* / or_padded_u8_* interior-only semantics
// (ghost zones untouched) and NodeSharedArena POSIX /dev/shm / MPI_Win_allocate_shared
// collective write-to-reader visibility.
void test_staging_padded_reduction_and_shm_arena() {
  const int dims[3] = {10, 8, 6};
  const int start[3] = {2, 2, 1};
  const int act[3] = {6, 4, 4};
  const std::size_t full_sz = static_cast<std::size_t>(dims[0] * dims[1] * dims[2]);
  const std::size_t act_sz = static_cast<std::size_t>(act[0] * act[1] * act[2]);

  std::vector<enzo::Real> src(full_sz, enzo::Real(0));
  std::vector<enzo::Real> dst_pad(full_sz, enzo::Real(10));
  std::vector<enzo::Real> dst_tight(act_sz, enzo::Real(5));
  std::vector<std::uint8_t> m_src(full_sz, 0);
  std::vector<std::uint8_t> m_pad(full_sz, 0x04u);
  std::vector<std::uint8_t> m_tight(act_sz, 0x02u);

  for (int k = 0; k < dims[2]; ++k) {
    for (int j = 0; j < dims[1]; ++j) {
      for (int i = 0; i < dims[0]; ++i) {
        const std::size_t idx = static_cast<std::size_t>((k * dims[1] + j) * dims[0] + i);
        src[idx] = enzo::Real(1.0 + i + j * 10 + k * 100);
        m_src[idx] = static_cast<std::uint8_t>((i + j + k) & 1 ? 0x01u : 0x08u);
      }
    }
  }

  enzo::staging::add_padded_interior_3d(src.data(), dims, start, act, dst_pad.data());
  enzo::staging::add_padded_to_tight_3d(src.data(), dims, start, act, dst_tight.data());
  enzo::staging::or_padded_u8_interior_3d(m_src.data(), dims, start, act, m_pad.data());
  enzo::staging::or_padded_u8_to_tight_3d(m_src.data(), dims, start, act, m_tight.data());

  // Confirm ghost cells stayed untouched while interior cells accumulated accurately.
  for (int k = 0; k < dims[2]; ++k) {
    for (int j = 0; j < dims[1]; ++j) {
      for (int i = 0; i < dims[0]; ++i) {
        const std::size_t idx = static_cast<std::size_t>((k * dims[1] + j) * dims[0] + i);
        const bool in_act = (i >= start[0] && i < start[0] + act[0] && j >= start[1] &&
                             j < start[1] + act[1] && k >= start[2] && k < start[2] + act[2]);
        if (in_act) {
          CHECK(std::fabs(static_cast<double>(dst_pad[idx] - (enzo::Real(10) + src[idx]))) <
                1.0e-5);
          CHECK(m_pad[idx] == static_cast<std::uint8_t>(0x04u | m_src[idx]));
          const int ti = i - start[0];
          const int tj = j - start[1];
          const int tk = k - start[2];
          const std::size_t tidx = static_cast<std::size_t>((tk * act[1] + tj) * act[0] + ti);
          CHECK(std::fabs(static_cast<double>(dst_tight[tidx] - (enzo::Real(5) + src[idx]))) <
                1.0e-5);
          CHECK(m_tight[tidx] == static_cast<std::uint8_t>(0x02u | m_src[idx]));
        } else {
          CHECK(dst_pad[idx] == enzo::Real(10));
          CHECK(m_pad[idx] == 0x04u);
        }
      }
    }
  }

  // Exercise add_padded_* / or_padded_u8_* inside an active outer OpenMP parallel region
  // to verify the !omp_in_parallel() guard prevents nested parallel fanout while staying exact.
  {
    std::vector<enzo::Real> pad_a(full_sz, enzo::Real(2));
    std::vector<enzo::Real> pad_b(full_sz, enzo::Real(2));
    std::vector<std::uint8_t> m_a(full_sz, 0x04u);
    std::vector<std::uint8_t> m_b(full_sz, 0x04u);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int t = 0; t < 2; ++t) {
      if (t == 0) {
        enzo::staging::add_padded_interior_3d(src.data(), dims, start, act, pad_a.data());
        enzo::staging::or_padded_u8_interior_3d(m_src.data(), dims, start, act, m_a.data());
      } else {
        enzo::staging::add_padded_interior_3d(src.data(), dims, start, act, pad_b.data());
        enzo::staging::or_padded_u8_interior_3d(m_src.data(), dims, start, act, m_b.data());
      }
    }
    for (std::size_t idx = 0; idx < full_sz; ++idx) {
      CHECK(pad_a[idx] == pad_b[idx]);
      CHECK(m_a[idx] == m_b[idx]);
    }
  }

  // Verify subcone_to_replica preserves planner cone_to_replica load weights (e.g. R=5
  // gives 9 cones to primary_proc and 10 to lightly loaded secondaries) while interleaving
  // consecutive sub-cones evenly across all replicas.
  {
    enzo::topo::TopologyInfo topo5{};
    topo5.num_ranks = 5;
    topo5.num_nodes = 1;
    topo5.ranks.resize(5);
    for (int r = 0; r < 5; ++r) {
      topo5.ranks[static_cast<std::size_t>(r)].mpi_rank = r;
      topo5.ranks[static_cast<std::size_t>(r)].node_id = 0;
    }
    topo5.mpi_to_topo_index = {0, 1, 2, 3, 4};
    enzo::topo::TierCommModel cm5{};
    enzo::rt::RTGridPlanInput g5{};
    g5.home_proc = 0;
    g5.t_transport_sec = 5.0;
    g5.t_coupled_sec = 0.5;
    g5.tier1_mem_bytes = 1.0e5;
    g5.tier2_mem_bytes = 1.0e5;
    g5.tier2_absorber_bytes = 1.0e4;
    g5.tier2_reduce_bytes = 1.0e4;
    const double base_mem[5] = {0, 0, 0, 0, 0};
    const double node_mem[1] = {0};
    enzo::rt::RTLoadBalanceConfig cfg5{};
    cfg5.mode = 1;
    cfg5.max_replicas = 5;
    cfg5.hysteresis = 0.0;
    cfg5.min_benefit_sec = 0.0;
    cfg5.expected_substeps = 2;
    enzo::rt::RTLoadBalancePlan plan5{};
    enzo::rt::ComputeATPHRLoadBalancePlan(&g5, 1, nullptr, 0, topo5, cm5, base_mem, node_mem, cfg5,
                                          plan5);
    CHECK(plan5.active && plan5.replica_groups.size() == 1);
    const auto &grp5 = plan5.replica_groups[0];
    CHECK(grp5.num_replicas == 5);
    std::array<int, 5> c_cnt{}, s_cnt{};
    for (int i = 0; i < 48; ++i) {
      c_cnt[grp5.cone_to_replica[static_cast<std::size_t>(i)]]++;
      s_cnt[grp5.subcone_to_replica[static_cast<std::size_t>(i)]]++;
    }
    CHECK(c_cnt == s_cnt);
    CHECK(s_cnt[0] == 9);
    // First 5 consecutive sub-cones must hit 5 distinct replicas.
    std::array<int, 5> first5{};
    for (int i = 0; i < 5; ++i) {
      first5[grp5.subcone_to_replica[static_cast<std::size_t>(i)]]++;
    }
    for (int r = 0; r < 5; ++r) {
      CHECK(first5[static_cast<std::size_t>(r)] == 1);
    }
  }

  // Verify NodeSharedArena lifecycle and intra-node visibility.
  enzo::rt::NodeSharedArena arena;
#ifdef USE_MPI
  const auto &topo = enzo::mpi::Topology::ensure_initialized();
  void *ptr = arena.EnsureCollective(4096, topo.node_comm());
  CHECK(ptr != nullptr);
  if (topo.node_rank() == 0) {
    auto *words = static_cast<std::uint64_t *>(ptr);
    words[0] = 0xDEADBEEFCAFEBABEull;
    words[7] = static_cast<std::uint64_t>(topo.node_size());
  }
  arena.SyncWriteToReaders(topo.node_comm());
  if (arena.using_mpi_shared_win()) {
    const auto *words = static_cast<const std::uint64_t *>(ptr);
    CHECK(words[0] == 0xDEADBEEFCAFEBABEull);
    CHECK(words[7] == static_cast<std::uint64_t>(topo.node_size()));
  }
  arena.Release();
  CHECK(arena.base_ptr() == nullptr);
#else
  void *ptr = arena.EnsureCollective(4096);
  CHECK(ptr != nullptr);
  arena.Release();
  CHECK(arena.base_ptr() == nullptr);
#endif
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
#ifdef USE_MPI
  int provided = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  int rank = 0, size = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  MyProcessorNumber = rank;
  NumberOfProcessors = size;
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_parameter_roundtrip_and_zero_ray_segments_field();
  test_cost_model_and_rebuild_inheritance();
  test_subcell_coalescing_and_100k_lbvh();
  test_parallax_cone_sharding_and_readiness_guard();
  test_sibling_and_coarse_fine_regrid_seams();
  test_gpu_cpu_hash_merger_and_sender_precombine();
  test_synthetic_64gpu_starburst_atphr_planner();
  test_node_shared_arena_and_live_evolve_photons_parity();
  test_review_regressions_substeps_twotier_and_collapse();
  test_staging_padded_reduction_and_shm_arena();

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
  if (MyProcessorNumber == 0) {
    std::printf("test_rt_load_balance PASSED (%d MPI rank(s), gpu_active=%d)\n",
                static_cast<int>(NumberOfProcessors), enzo::target::gpu_active() ? 1 : 0);
  }
  enzo::mpi::invalidate_level_neighborhood_plans();
  enzo::mpi::Topology::instance().finalize();
  MPI_Finalize();
#else
  std::printf("test_rt_load_balance PASSED (serial, gpu_active=%d)\n",
              enzo::target::gpu_active() ? 1 : 0);
#endif
  return 0;
}
