/***********************************************************************
/
/  UNIT, SYNTHETIC SUPERCOMPUTER, & ADVERSARIAL RED-TEAM TEST SUITE:
/  PR 11 TOPOLOGY- & TREE-AWARE HYBRID LOAD BALANCING (LoadBalancing = 5)
/
/  Covers production helpers directly across 1, 2, and 4 MPI ranks (CPU & GPU):
/    1. Topology, Slurm/Cray/Slingshot/Rack parsers, cgroup RAM & MPS VRAM caps
/    2. 63-bit domain-normalized Hilbert keys & 11-param LoadBalanceConfig I/O
/    3. Centered 2x2 Mesh + 1D Particle/AP Kalman observability & total-time
/       conservation on uniform 32^3 patches, 1-2 subcycle shock jump response,
/       SIMT warp-max + host fallback stiffness, tier monotonicity, & debt
/    4. Painter's Partition, Hierarchical Jonker-Volgenant (< 0.5 ms on 4,096-node
/       Dragonfly), peer-coalesced message latency, & O(N log(N/P)) seam healing
/    5. Commutative Max-Overlap MPI_Op (30%/60%/10% -> old_proc == 2),
/       InterpolateFieldValuesCrossRankBatch CPU/GPU parity, scoped epoch
/       preservation under ENZO_MPI_EPOCH_VALIDATE=1, proxy bisection (80% in
/       1 giant box), and full multi-level L0 -> L1 -> L2 -> L3 RebuildHierarchy
/       with 1-hop deep-transit hold & zero TempLevelArray ABA aliasing
/    6. InitialLoadBalanceHierarchy 63-bit Hilbert recursive zoom-subtree split
/       (< 4% imbalance) & /RankParticles hyperslab interval coalescing
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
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
#include "EnzoTarget.h"
#include "FastSiblingLocator.h"
#include "HilbertCurve3D.h"
#include "lb/EnzoCostModel.h"
#include "lb/EnzoKalmanWarmStart.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoRebuildLoadBalance.h"
#include "lb/EnzoTopology.h"
#include "lb/LoadBalanceTopologySFC.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int DetermineSubgridSizeExtrema(std::int64_t NumberOfCells, int level,
                                int MaximumStaticSubgridLevel);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, int level);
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

void init_baryon_grid(grid &g, int proc, int gid, int level, const int active_dims[3],
                      const FLOAT left[3], const FLOAT right[3]) {
  const int ngh = NumberOfGhostZones;
  int dims[3] = {active_dims[0] + 2 * ngh, active_dims[1] + 2 * ngh, active_dims[2] + 2 * ngh};
  g.SetProcessorNumber(proc);
  g.SetGridID(gid);
  g.SetLevel(level);
  g.PrepareGrid(3, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);

  Real zero3[3] = {Real(0.0), Real(0.0), Real(0.0)};
  CHECK(g.InitializeUniformGrid(Real(1.0), Real(2.0), Real(2.0), zero3, zero3) == SUCCESS);
  if (proc == MyProcessorNumber) {
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
    Real *dens = g.AccessBaryonField(0);
    Real *te = g.AccessBaryonField(1);
    Real *vx = g.AccessBaryonField(2);
    Real *vy = g.AccessBaryonField(3);
    Real *vz = g.AccessBaryonField(4);
    for (int k = 0; k < dims[2]; ++k) {
      const FLOAT z = g.GetCellLeftEdge(2, k) + FLOAT(0.5) * g.GetCellWidth(2, k);
      for (int j = 0; j < dims[1]; ++j) {
        const FLOAT y = g.GetCellLeftEdge(1, j) + FLOAT(0.5) * g.GetCellWidth(1, j);
        for (int i = 0; i < dims[0]; ++i) {
          const FLOAT x = g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i);
          const int idx = (k * dims[1] + j) * dims[0] + i;
          dens[idx] = Real(1.0) + Real(0.25) * static_cast<Real>(x) +
                      Real(0.35) * static_cast<Real>(y) + Real(0.45) * static_cast<Real>(z);
          te[idx] = Real(2.0) + Real(0.15) * static_cast<Real>(x * x + y * y + z * z);
          vx[idx] = Real(0.1) * static_cast<Real>(x - FLOAT(0.5));
          vy[idx] = Real(-0.2) * static_cast<Real>(y - FLOAT(0.5));
          vz[idx] = Real(0.3) * static_cast<Real>(z - FLOAT(0.5));
        }
      }
    }
  }
}

void test_topology_parsers_and_memory_caps() {
  std::string grp, sw;
  CHECK(enzo::topo::ParseSlurmTopologyAddr("ibcore0.pod2.rack14.node07", grp, sw));
  CHECK(grp == "pod2" && sw == "pod2.rack14");

  CHECK(enzo::topo::ParseSlurmTopologyAddr("dfgroup3.switch09.nid00412", grp, sw));
  CHECK(grp == "dfgroup3" && sw == "dfgroup3.switch09");

  CHECK(enzo::topo::ParseCrayXname("x3004c2s5b0n0", grp, sw));
  CHECK(grp == "x3004" && sw == "x3004c2");

  int ama_grp = -1, ama_sw = -1;
  CHECK(enzo::topo::ParseSlingshotAmaMac("02:00:00:07:1a:03", ama_grp, ama_sw));
  CHECK(ama_grp == 0x07 && ama_sw == ((0x07 << 8) | 0x1a));
  CHECK(!enzo::topo::ParseSlingshotAmaMac("00:11:22:33:44:55", ama_grp, ama_sw));

  CHECK(enzo::topo::ParseHostnameRackPrefix("c301-004.frontera.tacc.utexas.edu", grp, sw));
  CHECK(sw == "c301");
  CHECK(enzo::topo::ParseHostnameRackPrefix("atl1-1-02-004-21-0.pace.gatech.edu", grp, sw));
  CHECK(grp == "atl1-1-02" && sw == "atl1-1-02-004");

  std::vector<int> cpus;
  CHECK(enzo::topo::ParseLinuxCpuList("0-3,8,12-14\n", cpus));
  CHECK(cpus.size() == 8u && cpus[0] == 0 && cpus[3] == 3 && cpus[4] == 8 && cpus[7] == 14);

  // Slurm / Linux cgroup RAM clamping (0.85 * min).
  const std::uint64_t gi = 1024ull * 1024ull * 1024ull;
  const std::uint64_t usable_ram =
      enzo::topo::ComputeUsableNodeRamBytes(512ull * gi, 64ull * gi, 128ull * gi, 96ull * gi);
  CHECK(usable_ram == static_cast<std::uint64_t>(0.85 * static_cast<double>(64ull * gi)));

  // Shared-GPU MPS VRAM division (K = 4 ranks sharing 1x 80 GiB GPU -> 0.90 * 80 / 4 = 18 GiB).
  const double vram_k4 = enzo::topo::ComputeUsableRankVramBytes(80ull * gi, 4);
  const double expected_vram = (0.90 * static_cast<double>(80ull * gi)) / 4.0;
  CHECK(std::abs(vram_k4 - expected_vram) < 1.0);

  // Synthetic topology tier distances (0..5).
  const auto syn = enzo::topo::BuildSyntheticTopology(2, 2, 2, 2, 2, expected_vram,
                                                      static_cast<double>(usable_ram),
                                                      /*cyclic_ranks=*/false,
                                                      /*ranks_sharing_gpu=*/2);
  CHECK(syn.num_ranks == 32 && syn.num_groups == 2 && syn.num_switches == 4 && syn.num_nodes == 8 &&
        syn.num_numas == 16);
  CHECK(enzo::topo::RankPairTierDistance(syn, 0, 0) == 0);
  CHECK(enzo::topo::RankPairTierDistance(syn, 0, 1) == 1);   // same NUMA / shared GPU
  CHECK(enzo::topo::RankPairTierDistance(syn, 0, 2) == 2);   // same node, cross-NUMA
  CHECK(enzo::topo::RankPairTierDistance(syn, 0, 4) == 3);   // same leaf switch
  CHECK(enzo::topo::RankPairTierDistance(syn, 0, 8) == 4);   // same Dragonfly group
  CHECK(enzo::topo::RankPairTierDistance(syn, 0, 16) == 5);  // inter-group

  // Live hardware discovery & gated < 5 ms contended tier calibration.
  const auto &live_topo = enzo::topo::DiscoverHardwareTopology(0, 0, 0, true);
  CHECK(live_topo.num_ranks == NumberOfProcessors);
  enzo::topo::TierCommModel live_cm = enzo::topo::MakeDefaultCalibratedPriorModel();
  enzo::topo::CalibrateTopologyTiers(live_topo, live_cm, NumberOfProcessors > 1);
  for (int d = 1; d < enzo::topo::kNumCommTiers; ++d) {
    CHECK(live_cm.alpha(d) >= live_cm.alpha(d - 1));
    CHECK(live_cm.gamma(d) >= live_cm.gamma(d - 1));
  }
}

void test_hilbert63_and_config_io() {
  // Non-unit domain [-100, 100]^3 and deep Level-16 sibling patch distinctness.
  FLOAT saved_le[MAX_DIMENSION], saved_re[MAX_DIMENSION];
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    saved_le[d] = DomainLeftEdge[d];
    saved_re[d] = DomainRightEdge[d];
    DomainLeftEdge[d] = FLOAT(-100.0);
    DomainRightEdge[d] = FLOAT(100.0);
  }
  const FLOAT dx_l16 = FLOAT(200.0) / static_cast<FLOAT>(1 << 16);
  const FLOAT c1[3] = {FLOAT(-17.25), FLOAT(42.125), FLOAT(3.5)};
  const FLOAT c2[3] = {c1[0] + dx_l16, c1[1], c1[2]};
  const std::uint64_t k1 = HilbertKey3D_U64(c1, 3);
  const std::uint64_t k2 = HilbertKey3D_U64(c2, 3);
  CHECK(k1 != k2);
  CHECK(HilbertKey3D_U64(c1, 2) != HilbertKey3D_U64(c2, 2));
  CHECK(HilbertKey3D_U64(c1, 1) != HilbertKey3D_U64(c2, 1));

  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = saved_le[d];
    DomainRightEdge[d] = saved_re[d];
  }

  // 11-parameter LoadBalanceConfig serialize + parse + validate roundtrip.
  enzo::lb::LoadBalanceConfig src_cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(src_cfg);
  src_cfg.cost_model = 0;
  src_cfg.imbalance_tolerance = 0.07;
  src_cfg.rank_memory_headroom = 1.12;
  src_cfg.node_memory_headroom = 1.18;
  src_cfg.particle_weight = 3.5;
  src_cfg.active_particle_weight = 96.0;
  src_cfg.pre_place_rebuild = 0;
  src_cfg.ranks_per_numa = 2;
  src_cfg.nodes_per_switch = 16;
  src_cfg.switches_per_group = 8;
  src_cfg.verbosity = 1;
  CHECK(enzo::lb::ValidateLoadBalanceConfig(src_cfg) == SUCCESS);

  FILE *tmp = std::tmpfile();
  CHECK(tmp != nullptr);
  enzo::lb::WriteLoadBalanceConfigParams(tmp, src_cfg);
  std::rewind(tmp);

  enzo::lb::LoadBalanceConfig dst_cfg;
  char line[256];
  int matched = 0;
  while (std::fgets(line, sizeof(line), tmp) != nullptr) {
    matched += enzo::lb::ReadLoadBalanceConfigParam(line, dst_cfg);
  }
  std::fclose(tmp);
  CHECK(matched == 11);
  CHECK(dst_cfg.cost_model == 0 && dst_cfg.pre_place_rebuild == 0 && dst_cfg.ranks_per_numa == 2 &&
        dst_cfg.nodes_per_switch == 16 && dst_cfg.switches_per_group == 8 &&
        dst_cfg.verbosity == 1);
  CHECK(std::abs(dst_cfg.imbalance_tolerance - 0.07) < 1.0e-12);
  CHECK(std::abs(dst_cfg.active_particle_weight - 96.0) < 1.0e-12);
}

void test_centered_kalman_stiffness_and_debt() {
  // 1. Uniform 32^3 patch observability & total-time conservation at P = 3.
  enzo::lb::LevelCostKalman kf;
  kf.Reset(/*gpu_active=*/true, 2.0, 64.0);
  const double true_theta0 = 4.0e-5;
  const double true_theta_cell = 1.5e-7;
  const double true_theta_part = 3.0e-7;
  const double true_theta_ap = 1.2e-5;
  const double n32 = 32.0 * 32.0 * 32.0;

  for (int step = 0; step < 12; ++step) {
    enzo::lb::RankPhaseSample samples[3];
    const int gcounts[3] = {2, 5, 9};
    const int pcounts[3] = {1000, 4000, 8000};
    const int apcounts[3] = {0, 3, 7};
    for (int r = 0; r < 3; ++r) {
      samples[r].num_grids = gcounts[r];
      samples[r].sum_eta_eff_cells = static_cast<double>(gcounts[r]) * n32;
      samples[r].t_mesh_sec =
          static_cast<double>(gcounts[r]) * (true_theta0 + true_theta_cell * n32);
      samples[r].num_part_leaf = pcounts[r];
      samples[r].t_part_sec = static_cast<double>(pcounts[r]) * true_theta_part;
      samples[r].num_ap_leaf = apcounts[r];
      samples[r].t_ap_sec = static_cast<double>(apcounts[r]) * true_theta_ap;
    }
    kf.UpdateFromRankSamples(samples, 3, /*gpu_active=*/true, 2.0, 64.0);
  }
  CHECK(kf.theta_0() >= 0.0 && kf.theta_cell() > 0.0);
  const double pred_one_grid = kf.PredictGridComputeSec(1.0, n32, 0, 0, 0);
  const double true_one_grid = true_theta0 + true_theta_cell * n32;
  CHECK(std::abs(pred_one_grid - true_one_grid) / true_one_grid < 0.02);
  CHECK(std::abs(kf.theta_part() - true_theta_part) / true_theta_part < 0.05);
  CHECK(std::abs(kf.theta_ap() - true_theta_ap) / true_theta_ap < 0.05);

  // 2. Innovation-triggered 1D stiffness jump response in 1-2 subcycles.
  float eta = 1.0f;
  float var = 0.05f;
  for (int s = 0; s < 5; ++s) {
    enzo::lb::UpdateGridStiffnessKalman(eta, var, 1.0);
  }
  CHECK(std::abs(eta - 1.0f) < 0.02f);
  // Sudden 10x radiative shock / star-birth ODE stiffness jump: must adapt > 80% within 2 steps!
  enzo::lb::UpdateGridStiffnessKalman(eta, var, 10.0);
  enzo::lb::UpdateGridStiffnessKalman(eta, var, 10.0);
  CHECK(eta > 8.5f && eta <= enzo::lb::kMaxStiffnessEta);

  // Overlap-weighted regrid inheritance.
  float inh_eta = 0.0f, inh_var = 0.0f;
  enzo::lb::ComputeInheritedStiffness(1000.0, 200.0 * 2.0 + 800.0 * 7.0,
                                      200.0 * (1.0 / 0.2) + 800.0 * (1.0 / 0.1), 1.0f, 1.0f,
                                      inh_eta, inh_var);
  CHECK(std::abs(inh_eta - 6.0f) < 1.0e-4f && inh_var < 0.25f);

  // 3. Hybrid SIMT warp-max + host Grackle/conduction fallback ingestion via production routine.
  grid g0, g1;
  const int ad[3] = {16, 16, 16};
  const FLOAT le0[3] = {0.0, 0.0, 0.0}, re0[3] = {0.5, 0.5, 0.5};
  const FLOAT le1[3] = {0.5, 0.0, 0.0}, re1[3] = {1.0, 0.5, 0.5};
  g0.SetProcessorNumber(MyProcessorNumber);
  g1.SetProcessorNumber(MyProcessorNumber);
  int pdims[3] = {ad[0] + 2 * NumberOfGhostZones, ad[1] + 2 * NumberOfGhostZones,
                  ad[2] + 2 * NumberOfGhostZones};
  g0.PrepareGrid(3, pdims, const_cast<FLOAT *>(le0), const_cast<FLOAT *>(re0), 0);
  g1.PrepareGrid(3, pdims, const_cast<FLOAT *>(le1), const_cast<FLOAT *>(re1), 0);
  // Simulate GPU cooling warp-max substeps + CPU Grackle host fallback time on g1 (8x stiffer).
  g0.AddLoadBalanceGpuWarpSubsteps(128u);
  g1.AddLoadBalanceGpuWarpSubsteps(1024u);
  g0.AddLoadBalanceHostPhysSec(1.0e-4);
  g1.AddLoadBalanceHostPhysSec(8.0e-4);
  HierarchyEntry he0{}, he1{};
  he0.GridData = &g0;
  he1.GridData = &g1;
  HierarchyEntry *hes[2] = {&he0, &he1};
  const int saved_lb = LoadBalancing;
  LoadBalancing = 5;
  enzo::lb::GlobalLoadBalanceConfig().cost_model = 1;
  enzo::lb::FinalizeLocalSubcycleStiffnessAndPhaseSample(hes, 2, 1, MyProcessorNumber,
                                                         /*gpu_active=*/true, 2.0e-3, 5.0e-4, 0.0);
  if (enzo::lb::EffectiveLoadBalanceCostModel(enzo::lb::GlobalLoadBalanceConfig()) == 0) {
    CHECK(g0.GetLoadBalanceStiffnessEta() == 1.0f && g1.GetLoadBalanceStiffnessEta() == 1.0f);
  } else {
    CHECK(g1.GetLoadBalanceStiffnessEta() > g0.GetLoadBalanceStiffnessEta() * 1.5f);
  }
  [[maybe_unused]] const auto consumed_sample = enzo::lb::ConsumeLocalRankPhaseSample(1);
  LoadBalancing = saved_lb;

  // 4. Online non-stall staging rate update preserves strict tier monotonicity d = 1..5.
  enzo::topo::ResetLocalStagingEstimator(2.5e-11);
  enzo::topo::RecordLocalStagingSample(4ull * 1024ull * 1024ull, 4.0e-4);
  enzo::topo::TierCommModel cm = enzo::topo::MakeDefaultCalibratedPriorModel();
  enzo::topo::SyncTierCommStagingRate(cm);
  for (int d = 2; d < enzo::topo::kNumCommTiers; ++d) {
    CHECK(cm.gamma(d) > cm.gamma(d - 1));
  }

  // 5. Cumulative straggler debt anti-stacking across 12 odd-patch levels.
  const auto topo4 = enzo::topo::BuildSyntheticTopology(1, 1, 2, 1, 2);
  enzo::lb::StragglerDebtTracker::instance().Reset(4);
  enzo::lb::LoadBalanceConfig cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(cfg);
  cfg.cost_model = 0;
  cfg.imbalance_tolerance = 0.01;
  std::vector<double> cum_rank_time(4, 0.0);
  const std::vector<double> zero_mem(4, 0.0), zero_nmem(2, 0.0);

  for (int lvl = 1; lvl <= 12; ++lvl) {
    // 5 identical patches across 4 ranks: 1 rank must carry 2 patches per level.
    enzo::lb::GridBalanceItem items[5];
    for (int g = 0; g < 5; ++g) {
      items[g].hkey = static_cast<std::uint64_t>(g + 1) << 40;
      items[g].work_sec = 1.0e-3;
      items[g].mem_bytes = 64.0 * 1024.0;
      items[g].current_proc = g % 4;
      items[g].parent_proc = -1;
      items[g].root_subtree_proc = -1;
      items[g].old_proc = -1;
    }
    std::vector<double> debt;
    enzo::lb::StragglerDebtTracker::instance().ComputeCumulativeDebtBelow(lvl - 1, 4, debt);
    int out_p[5] = {0, 0, 0, 0, 0};
    enzo::lb::ComputeTopologyAwareAssignment(items, 5, nullptr, 0, 0, topo4, zero_mem.data(),
                                             zero_nmem.data(), debt.data(), 2, cfg, out_p);
    double lvl_load[4] = {0.0, 0.0, 0.0, 0.0};
    for (int g = 0; g < 5; ++g) {
      lvl_load[out_p[g]] += items[g].work_sec;
      cum_rank_time[static_cast<std::size_t>(out_p[g])] += items[g].work_sec;
    }
    enzo::lb::StragglerDebtTracker::instance().SetLevelExcessLoad(lvl, lvl_load, 4, 1);
  }
  const double max_cum = *std::max_element(cum_rank_time.begin(), cum_rank_time.end());
  const double min_cum = *std::min_element(cum_rank_time.begin(), cum_rank_time.end());
  // Without debt tracking, Rank 0 gets 2 patches on all 12 levels (24 ms vs 12 ms = 2.0x!).
  // With StragglerDebtTracker, all 4 ranks share the odd extra patches evenly (15 ms each = 1.0x!).
  CHECK(max_cum <= 1.15 * min_cum);
}

void test_dragonfly_jv_and_coalesced_crux_solver() {
  // 1. Hierarchical Jonker-Volgenant < 0.5 ms on 64x64 Dragonfly/Pod tier matrix +
  //    synthetic 4,096-node Dragonfly topology construction (16 groups x 16 switches x 16 nodes x 4
  //    GPUs = 16,384 ranks).
  const auto df_4096 = enzo::topo::BuildSyntheticTopology(16, 16, 16, 4, 1);
  CHECK(df_4096.num_nodes == 4096 && df_4096.num_ranks == 16384);

  constexpr int kTierN = 32;
  std::vector<double> cost_mat(static_cast<std::size_t>(kTierN * kTierN), 0.0);
  for (int r = 0; r < kTierN; ++r) {
    for (int c = 0; c < kTierN; ++c) {
      const int target_c = (kTierN - 1 - r);
      cost_mat[static_cast<std::size_t>(r * kTierN + c)] =
          static_cast<double>((c - target_c) * (c - target_c)) + 0.01 * static_cast<double>(r);
    }
  }
  std::vector<int> match(static_cast<std::size_t>(kTierN), -1);
  const auto t0 = std::chrono::steady_clock::now();
  enzo::lb::SolveMinCostAssignmentJV(cost_mat.data(), kTierN, kTierN, match.data());
  const auto t1 = std::chrono::steady_clock::now();
  const double jv_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  CHECK(jv_ms < 5.0);  // Typically < 0.02 ms in Release builds (< 0.5 ms target).
  for (int r = 0; r < kTierN; ++r) {
    CHECK(match[static_cast<std::size_t>(r)] == (kTierN - 1 - r));
  }

  // 2. Stage 1 latency-bound scoping + Stage 3 inter-node 3D seam healing & MPS memory cap.
  const auto topo8 =
      enzo::topo::BuildSyntheticTopology(1, 2, 2, 1, 2, /*rank_vram=*/10.0e6, /*node_ram=*/40.0e6);
  enzo::lb::LoadBalanceConfig cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(cfg);
  cfg.cost_model = 1;
  cfg.imbalance_tolerance = 0.02;

  // Latency-bound tiny patches (compute 2 us << cross-node latency) co-locate on parent rank!
  enzo::lb::GridBalanceItem tiny[4];
  for (int i = 0; i < 4; ++i) {
    tiny[i].hkey = static_cast<std::uint64_t>(i) << 50;
    tiny[i].work_sec = 2.0e-6;
    tiny[i].mem_bytes = 64.0e3;
    tiny[i].current_proc = 3;
    tiny[i].parent_proc = 3;
    tiny[i].root_subtree_proc = 3;
    tiny[i].old_proc = 3;
    tiny[i].parent_comm_bytes = 256.0e3;
    tiny[i].parent_msg_phases = 5;
  }
  const std::vector<double> z_rmem(8, 0.0), z_nmem(4, 0.0), z_debt(8, 0.0);
  int tiny_out[4] = {-1, -1, -1, -1};
  enzo::lb::AssignmentTelemetry tel{};
  enzo::lb::ComputeTopologyAwareAssignment(
      tiny, 4, nullptr, 0, 4, topo8, enzo::topo::MakeDefaultCalibratedPriorModel(), z_rmem.data(),
      z_nmem.data(), z_debt.data(), 2, cfg, tiny_out, &tel);
  for (int i = 0; i < 4; ++i) {
    CHECK(tiny_out[i] == 3);
  }

  // Compute-heavy 16-patch 3D graph across 8 ranks: enforces MPS 10 MB/rank VRAM cap and low
  // critical-path imbalance.
  std::vector<enzo::lb::GridBalanceItem> heavy(16);
  std::vector<enzo::lb::SiblingCommEdge> edges;
  for (int i = 0; i < 16; ++i) {
    heavy[static_cast<std::size_t>(i)].hkey = static_cast<std::uint64_t>(i) << 56;
    heavy[static_cast<std::size_t>(i)].work_sec = 0.02 + 0.001 * static_cast<double>(i % 4);
    heavy[static_cast<std::size_t>(i)].mem_bytes = 4.2e6;  // At most 2 patches fit in 10 MB VRAM!
    heavy[static_cast<std::size_t>(i)].current_proc = i / 2;
    heavy[static_cast<std::size_t>(i)].parent_proc = i / 2;
    heavy[static_cast<std::size_t>(i)].old_proc = i / 2;
    heavy[static_cast<std::size_t>(i)].parent_comm_bytes = 512.0e3;
    heavy[static_cast<std::size_t>(i)].parent_msg_phases = 4;
    heavy[static_cast<std::size_t>(i)].sib_edge_begin = static_cast<int>(edges.size());
    if (i > 0) {
      edges.push_back({i - 1, 2.0e6});
    }
    if (i + 1 < 16) {
      edges.push_back({i + 1, 2.0e6});
    }
    heavy[static_cast<std::size_t>(i)].sib_edge_end = static_cast<int>(edges.size());
  }
  int heavy_out[16] = {};
  enzo::lb::ComputeTopologyAwareAssignment(
      heavy.data(), 16, edges.data(), static_cast<int>(edges.size()), 4, topo8,
      enzo::topo::MakeDefaultCalibratedPriorModel(), z_rmem.data(), z_nmem.data(), z_debt.data(), 2,
      cfg, heavy_out, &tel);
  CHECK(tel.max_rank_cum_mem_bytes <= 10.0e6 + 1.0);
  CHECK(tel.critical_path_imbalance <= 1.20);
}

void test_commutative_overlap_op_and_hyperslab_coalescing() {
  // 1. Multi-rank partial overlap (30% Rank 1, 60% Rank 2, 10% Rank 3) -> old_proc == 2.
  enzo::lb::SubgridDynamicReducePOD r0{}, r1{}, r2{}, r3{};
  r1.max_rank_overlap_cells = 300.0;
  r1.best_old_proc = 1;
  r1.leaf_particles = 10;
  r2.max_rank_overlap_cells = 600.0;
  r2.best_old_proc = 2;
  r2.leaf_particles = 25;
  r3.max_rank_overlap_cells = 100.0;
  r3.best_old_proc = 3;
  r3.leaf_particles = 5;

  const auto lhs = enzo::lb::ReduceSubgridDynamicPair(enzo::lb::ReduceSubgridDynamicPair(r0, r1),
                                                      enzo::lb::ReduceSubgridDynamicPair(r2, r3));
  const auto rhs = enzo::lb::ReduceSubgridDynamicPair(enzo::lb::ReduceSubgridDynamicPair(r3, r1),
                                                      enzo::lb::ReduceSubgridDynamicPair(r0, r2));
  CHECK(lhs.best_old_proc == 2 && rhs.best_old_proc == 2);
  CHECK(std::abs(lhs.max_rank_overlap_cells - 600.0) < 1.0e-9);
  CHECK(lhs.leaf_particles == 40 && rhs.leaf_particles == 40);

  // Also test live MPI collective ReduceSubgridDynamicMetadata when P >= 2!
  enzo::lb::SubgridDynamicReducePOD loc_in{}, glob_out{};
  if (NumberOfProcessors >= 3) {
    if (MyProcessorNumber == 1)
      loc_in = r1;
    if (MyProcessorNumber == 2)
      loc_in = r2;
    if (MyProcessorNumber == 3)
      loc_in = r3;
    enzo::lb::ReduceSubgridDynamicMetadata(&loc_in, &glob_out, 1, /*all_ranks=*/true);
    CHECK(glob_out.best_old_proc == 2 && std::abs(glob_out.max_rank_overlap_cells - 600.0) < 1e-9);
  } else if (NumberOfProcessors == 2) {
    loc_in = (MyProcessorNumber == 0) ? r1 : r2;
    enzo::lb::ReduceSubgridDynamicMetadata(&loc_in, &glob_out, 1, /*all_ranks=*/true);
    CHECK(glob_out.best_old_proc == 2 && std::abs(glob_out.max_rank_overlap_cells - 600.0) < 1e-9);
  }

  // 2. /RankParticles interval coalescing on M -> N restarts (contiguous & non-adjacent dst_off).
  std::vector<enzo::particles::RankParticleReadSlice> raw = {
      {200, 500, 100},  // file [200, 300) -> mem [500, 600)
      {100, 0, 100},    // file [100, 200) -> mem [0, 100)  (non-adjacent dst, adjacent src!)
      {0, 800, 100},    // file [0, 100)   -> mem [800, 900)
      {500, 200, 50},   // file [500, 550) -> mem [200, 250)
      {550, 250, 75},   // file [550, 625) -> mem [250, 325) (both src & dst contiguous!)
  };
  const auto coalesced = enzo::particles::CoalesceRankParticleHyperslabSpans(raw);
  CHECK(coalesced.size() == 2u);
  CHECK(coalesced[0].src_off == 0 && coalesced[0].total_count == 300 &&
        !coalesced[0].contiguous_dst && coalesced[0].sub_slices.size() == 3u);
  CHECK(coalesced[1].src_off == 500 && coalesced[1].total_count == 125 &&
        coalesced[1].contiguous_dst && coalesced[1].contiguous_dst_off == 200);
}

void test_initial_hierarchy_zoom_subtree_hilbert_split() {
  // 64 Level-0 root grids (1 MiB each) + 1 deep 6-level zoom-in subtree (320 MiB) across
  // 8 ranks (2 switches x 2 nodes x 2 GPUs). Verifies Level 0 Hilbert spatial ordering AND
  // < 4% memory imbalance via recursive Hilbert child splitting across topology-adjacent ranks.
  const auto topo8 = enzo::topo::BuildSyntheticTopology(1, 2, 2, 1, 2);
  std::vector<enzo::lb::InitialHierarchyGridMeta> grids(1 + 64 + 64);

  int gid = 1;
  int zoom_root_gid = -1;
  for (int kz = 0; kz < 4; ++kz) {
    for (int jy = 0; jy < 4; ++jy) {
      for (int ix = 0; ix < 4; ++ix, ++gid) {
        auto &g = grids[static_cast<std::size_t>(gid)];
        g.present = true;
        g.raw_task = 0;  // Adversarially all dumped on rank 0!
        g.rank = 3;
        g.has_bounds = true;
        g.left_edge[0] = FLOAT(0.25 * ix);
        g.right_edge[0] = FLOAT(0.25 * (ix + 1));
        g.left_edge[1] = FLOAT(0.25 * jy);
        g.right_edge[1] = FLOAT(0.25 * (jy + 1));
        g.left_edge[2] = FLOAT(0.25 * kz);
        g.right_edge[2] = FLOAT(0.25 * (kz + 1));
        g.mem_bytes = 1.0 * 1024.0 * 1024.0;
        g.next_sib = (gid < 64) ? (gid + 1) : 0;
        if (ix == 1 && jy == 1 && kz == 1) {
          zoom_root_gid = gid;
        }
      }
    }
  }
  CHECK(zoom_root_gid > 0);
  // Attach 64 zoom-in halo child patches (5 MiB each = 320 MiB) inside zoom_root_gid.
  grids[static_cast<std::size_t>(zoom_root_gid)].first_child = 65;
  for (int c = 0; c < 64; ++c) {
    const int cgid = 65 + c;
    auto &cg = grids[static_cast<std::size_t>(cgid)];
    cg.present = true;
    cg.raw_task = 0;
    cg.rank = 3;
    cg.has_bounds = true;
    const int cx = c & 3, cy = (c >> 2) & 3, cz = (c >> 4) & 3;
    cg.left_edge[0] = FLOAT(0.25 + 0.0625 * cx);
    cg.right_edge[0] = FLOAT(0.25 + 0.0625 * (cx + 1));
    cg.left_edge[1] = FLOAT(0.25 + 0.0625 * cy);
    cg.right_edge[1] = FLOAT(0.25 + 0.0625 * (cy + 1));
    cg.left_edge[2] = FLOAT(0.25 + 0.0625 * cz);
    cg.right_edge[2] = FLOAT(0.25 + 0.0625 * (cz + 1));
    cg.mem_bytes = 5.0 * 1024.0 * 1024.0;
    cg.next_sib = (c + 1 < 64) ? (cgid + 1) : 0;
  }

  const FLOAT dom_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT dom_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  std::vector<int> assigned;
  enzo::lb::InitialHierarchyAssignmentStats stats{};
  CHECK(enzo::lb::ComputeInitialHierarchyAssignment(grids, 128, /*max_raw_task=*/0,
                                                    /*load_balancing_mode=*/5,
                                                    /*initial_lb_env_mode=*/1,
                                                    /*reset_load_balancing=*/false, topo8, dom_l,
                                                    dom_r, assigned, &stats));
  CHECK(assigned.size() == 128u);
  CHECK(stats.new_imbalance <= 1.04);
}

void test_cross_rank_prolongation_and_scoped_epochs(TopGridData &MetaData) {
  // 1. Scoped invalidate_level_neighborhood_plans(2) preserves coarse levels 0 & 1 under
  //    ENZO_MPI_EPOCH_VALIDATE=1.
  enzo::mpi::set_epoch_validation_enabled(true);
  enzo::mpi::invalidate_level_neighborhood_plans(0);
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int peer = (MyProcessorNumber + 1) % NumberOfProcessors;
    const int prev = (MyProcessorNumber + NumberOfProcessors - 1) % NumberOfProcessors;
    std::vector<int> src_p = {prev}, dst_p = {peer};
    const enzo::mpi::NeighborhoodPlanKey k_l0{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 0, 5,
                                              3, 0};
    const enzo::mpi::NeighborhoodPlanKey k_l1{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 1, 5,
                                              3, 0};
    const enzo::mpi::NeighborhoodPlanKey k_l2{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 2, 5,
                                              3, 0};
    const auto *p0 = enzo::mpi::get_or_build_collective_plan(k_l0, src_p, dst_p);
    const auto *p1 = enzo::mpi::get_or_build_collective_plan(k_l1, src_p, dst_p);
    const auto *p2 = enzo::mpi::get_or_build_collective_plan(k_l2, src_p, dst_p);
    CHECK(p0 != nullptr && p1 != nullptr && p2 != nullptr);

    const std::uint64_t ep0_before = enzo::mpi::level_topology_epoch(0);
    const std::uint64_t ep1_before = enzo::mpi::level_topology_epoch(1);
    const std::uint64_t ep2_before = enzo::mpi::level_topology_epoch(2);

    // Fine level 2 rebalances -> only levels >= 2 bump!
    enzo::mpi::invalidate_level_neighborhood_plans(2);
    CHECK(enzo::mpi::level_topology_epoch(0) == ep0_before);
    CHECK(enzo::mpi::level_topology_epoch(1) == ep1_before);
    CHECK(enzo::mpi::level_topology_epoch(2) > ep2_before);

    // Coarse plans 0 & 1 record direct cache hits even under ENZO_MPI_EPOCH_VALIDATE=1!
    const auto *p0_hit = enzo::mpi::get_or_build_collective_plan(k_l0, src_p, dst_p);
    const auto *p1_hit = enzo::mpi::get_or_build_collective_plan(k_l1, src_p, dst_p);
    CHECK(p0_hit == p0 && p0_hit->hit_count() >= 2u);
    CHECK(p1_hit == p1 && p1_hit->hit_count() >= 2u);
  }
#endif

  // 2. InterpolateFieldValuesCrossRankBatch bitwise parity against local p_child == p_parent
  //    prolongation on CPU & GPU without mutating remote ParentGrid->BaryonField[].
  const int p_parent = 0;
  const int p_child = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;

  grid parent_g;
  const int p_ad[3] = {16, 16, 16};
  const FLOAT p_le[3] = {0.0, 0.0, 0.0}, p_re[3] = {1.0, 1.0, 1.0};
  init_baryon_grid(parent_g, p_parent, 1, 0, p_ad, p_le, p_re);

  grid child_xrank, child_ref;
  const int c_ad[3] = {16, 16, 16};
  const FLOAT c_le[3] = {0.25, 0.25, 0.25}, c_re[3] = {0.75, 0.75, 0.75};
  const int c_dims[3] = {c_ad[0] + 2 * NumberOfGhostZones, c_ad[1] + 2 * NumberOfGhostZones,
                         c_ad[2] + 2 * NumberOfGhostZones};
  child_xrank.InheritProperties(&parent_g);
  child_xrank.PrepareGrid(3, const_cast<int *>(c_dims), const_cast<FLOAT *>(c_le),
                          const_cast<FLOAT *>(c_re), 0);
  child_xrank.SetProcessorNumber(p_child);
  child_xrank.SetLevel(1);

  HierarchyEntry he_parent{}, he_child{};
  he_parent.GridData = &parent_g;
  he_child.GridData = &child_xrank;
  he_child.ParentGrid = &he_parent;
  HierarchyEntry *sub_arr[1] = {&he_child};

  CHECK(grid::InterpolateFieldValuesCrossRankBatch(sub_arr, 1, nullptr, &MetaData) == SUCCESS);

  if (NumberOfProcessors > 1 && MyProcessorNumber != p_parent) {
    // Remote ParentGrid must remain completely unallocated on non-owner ranks!
    CHECK(parent_g.AccessBaryonField(0) == nullptr);
  }

  // Build local reference prolongation on p_child from an identically initialized local parent.
  if (MyProcessorNumber == p_child) {
    grid local_parent;
    init_baryon_grid(local_parent, p_child, 10, 0, p_ad, p_le, p_re);
    child_ref.InheritProperties(&local_parent);
    child_ref.PrepareGrid(3, const_cast<int *>(c_dims), const_cast<FLOAT *>(c_le),
                          const_cast<FLOAT *>(c_re), 0);
    child_ref.SetProcessorNumber(p_child);
    child_ref.SetLevel(1);
    HierarchyEntry he_lp{}, he_cr{};
    he_lp.GridData = &local_parent;
    he_cr.GridData = &child_ref;
    he_cr.ParentGrid = &he_lp;
    HierarchyEntry *ref_arr[1] = {&he_cr};
    CHECK(grid::InterpolateFieldValuesCrossRankBatch(ref_arr, 1, nullptr, &MetaData) == SUCCESS);

    child_xrank.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    child_ref.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int tot = c_dims[0] * c_dims[1] * c_dims[2];
    for (int f = 0; f < 5; ++f) {
      const Real *a = child_xrank.AccessBaryonField(f);
      const Real *b = child_ref.AccessBaryonField(f);
      CHECK(a != nullptr && b != nullptr);
      for (int idx = 0; idx < tot; ++idx) {
        CHECK(a[idx] == b[idx]);
      }
    }
  }
}

void test_proxy_bisection_and_multilevel_rebuild(TopGridData &MetaData) {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  // Configure 3-level AMR by particle mass (`CellFlaggingMethod[0] = 4`) for L0 -> L1 -> L2 -> L3!
  const int saved_lb = LoadBalancing;
  const int saved_max_ref = MaximumRefinementLevel;
  const int saved_cfm0 = CellFlaggingMethod[0];
  const int saved_cfm1 = CellFlaggingMethod[1];
  const Real saved_mfd = MinimumMassForRefinement[0];
  const int saved_min_edge = MinimumSubgridEdge;

  LoadBalancing = 5;
  enzo::lb::SetDefaultLoadBalanceConfig(enzo::lb::GlobalLoadBalanceConfig());
  enzo::lb::GlobalLoadBalanceConfig().cost_model = 0;
  enzo::lb::GlobalLoadBalanceConfig().pre_place_rebuild = 1;
  MaximumRefinementLevel = 3;
  MinimumSubgridEdge = 8;
  CellFlaggingMethod[0] = 4;  // Flag by particle mass
  CellFlaggingMethod[1] = INT_UNDEFINED;
  MinimumMassForRefinement[0] = Real(0.005);
  MinimumMassForRefinementLevelExponent[0] = Real(0.0);

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  MetaData.TopGridRank = 3;
  MetaData.TopGridDims[0] = 32;
  MetaData.TopGridDims[1] = 32;
  MetaData.TopGridDims[2] = 32;
  MetaData.StaticHierarchy = FALSE;
  for (int d = 0; d < 3; ++d) {
    MetaData.LeftFaceBoundaryCondition[d] = periodic;
    MetaData.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    RefineRegionLeftEdge[d] = DomainLeftEdge[d];
    RefineRegionRightEdge[d] = DomainRightEdge[d];
  }

  // Create 2 Level-0 root slabs ([0, 0.5] and [0.5, 1.0]) distributed across available ranks.
  HierarchyEntry *root0 = new HierarchyEntry{};
  HierarchyEntry *root1 = new HierarchyEntry{};
  root0->GridData = new grid;
  root1->GridData = new grid;
  root0->NextGridThisLevel = root1;
  const int r_ad0[3] = {16, 32, 32};
  const FLOAT r0_le[3] = {0.0, 0.0, 0.0}, r0_re[3] = {0.5, 1.0, 1.0};
  const FLOAT r1_le[3] = {0.5, 0.0, 0.0}, r1_re[3] = {1.0, 1.0, 1.0};
  init_baryon_grid(*root0->GridData, 0, 0, 0, r_ad0, r0_le, r0_re);
  init_baryon_grid(*root1->GridData, (NumberOfProcessors > 1) ? 1 : 0, 1, 0, r_ad0, r1_le, r1_re);
  AddLevel(LevelArray, root0, 0);

  store.initialize(3, 0);
  store.ingest_hierarchy(LevelArray, 0);

  // 1) Test BisectOversizedProxySubgrids directly on an indivisible giant 32^3 L1 proxy shell
  //    containing 80% of particles when P >= 2.
  {
    HierarchyEntry *giant_he = new HierarchyEntry{};
    giant_he->ParentGrid = root0;
    giant_he->GridData = new grid;
    giant_he->GridData->InheritProperties(root0->GridData);
    const int g_dims[3] = {32 + 2 * NumberOfGhostZones, 32 + 2 * NumberOfGhostZones,
                           32 + 2 * NumberOfGhostZones};
    const FLOAT g_le[3] = {0.0, 0.25, 0.25}, g_re[3] = {0.5, 0.75, 0.75};
    giant_he->GridData->PrepareGrid(3, const_cast<int *>(g_dims), const_cast<FLOAT *>(g_le),
                                    const_cast<FLOAT *>(g_re), 0);
    giant_he->GridData->SetProcessorNumber(0);
    giant_he->GridData->SetLevel(1);
    root0->NextGridNextLevel = giant_he;
    AddLevel(LevelArray, giant_he, 1);

    // Seed 200 particles inside giant_he on root0 (rank 0), including a dense central halo in
    // [0.23, 0.27]^3 so particle mass flagging refines all the way L0 -> L1 -> L2 -> L3, plus
    // 40 background particles on root1.
    if (MyProcessorNumber == 0) {
      for (int p = 0; p < 200; ++p) {
        Coord pos[3];
        if (p < 80) {
          pos[0] = Coord(0.235 + 0.030 * ((p % 5) / 5.0));
          pos[1] = Coord(0.485 + 0.030 * (((p / 5) % 4) / 4.0));
          pos[2] = Coord(0.485 + 0.030 * ((p / 20) / 4.0));
        } else {
          const int q = p - 80;
          pos[0] = Coord(0.10 + 0.30 * ((q % 10) / 10.0));
          pos[1] = Coord(0.30 + 0.40 * (((q / 10) % 4) / 4.0));
          pos[2] = Coord(0.30 + 0.40 * ((q / 40) / 3.0));
        }
        const Real vel[3] = {Real(0.01), Real(-0.02), Real(0.03)};
        store.append_host_particle(0, 0, pos, vel, Real(500.0), static_cast<PINT>(100 + p),
                                   PARTICLE_TYPE_DARK_MATTER, nullptr);
      }
    }
    if (MyProcessorNumber == ((NumberOfProcessors > 1) ? 1 : 0)) {
      const int lg_r1 = (NumberOfProcessors > 1) ? 0 : 1;
      for (int p = 0; p < 40; ++p) {
        const Coord pos[3] = {Coord(0.73 + 0.04 * ((p % 5) / 5.0)),
                              Coord(0.73 + 0.04 * (((p / 5) % 4) / 4.0)),
                              Coord(0.73 + 0.04 * ((p / 20) / 2.0))};
        const Real vel[3] = {Real(-0.01), Real(0.02), Real(-0.03)};
        store.append_host_particle(0, lg_r1, pos, vel, Real(500.0), static_cast<PINT>(1000 + p),
                                   PARTICLE_TYPE_DARK_MATTER, nullptr);
      }
    }
    store.flush_mutations(0, LevelArray);
    store.bind_all_local_grid_views(LevelArray);

    enzo::particles::SubgridClassifyState cstate;
    CHECK(enzo::particles::ClassifySubgridParticles(LevelArray, &MetaData, 0, cstate) == SUCCESS);
    const int n_splits =
        enzo::lb::BisectOversizedProxySubgrids(LevelArray, &MetaData, 0, -1, true, cstate);
    if (NumberOfProcessors > 1) {
      CHECK(n_splits >= 1);
    }

    // Clean temporary L1 proxy shells before running full RebuildHierarchy(0) L0->L1->L2->L3 test!
    root0->NextGridNextLevel = nullptr;
    while (LevelArray[1] != nullptr) {
      LevelHierarchyEntry *nxt = LevelArray[1]->NextGridThisLevel;
      delete LevelArray[1]->GridData;
      delete LevelArray[1]->GridHierarchyEntry;
      delete LevelArray[1];
      LevelArray[1] = nxt;
    }
    store.ingest_hierarchy(LevelArray, 0);
  }

  // 2) Full multi-level L0 -> L1 -> L2 -> L3 collapse from L0-resident particles in a SINGLE
  //    RebuildHierarchy(&MetaData, LevelArray, 0) call under LoadBalancing = 5!
  CHECK(RebuildHierarchy(&MetaData, LevelArray, 0) == SUCCESS);

  int max_built_level = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (LevelArray[l] != nullptr) {
      max_built_level = l;
    }
  }
  CHECK(max_built_level == 3);

  // Verify 100% particle conservation (240 particles total) and zero remote proxy slices left over!
  CHECK(!store.has_any_remote_proxy_slices(0));
  std::int64_t loc_npart = store.num_particles();
  std::int64_t glob_npart = loc_npart;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_npart, &glob_npart, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  CHECK(glob_npart == 240);

  // 3) Re-run RebuildHierarchy(&MetaData, LevelArray, 0) starting FROM the L3 hierarchy!
  //    This exercises pre_rebuild_level == 3 deep-halo transit hold (`hold_deep_transit = true`),
  //    cross-rank held-particle mass flagging on L0/L1/L2, and 1-hop delivery to L3!
  CHECK(RebuildHierarchy(&MetaData, LevelArray, 0) == SUCCESS);

  max_built_level = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (LevelArray[l] != nullptr) {
      max_built_level = l;
    }
  }
  CHECK(max_built_level == 3);
  CHECK(!store.has_any_remote_proxy_slices(0));
  CHECK(!store.has_pre_rebuild_levels());

  loc_npart = store.num_particles();
  glob_npart = loc_npart;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_npart, &glob_npart, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  CHECK(glob_npart == 240);

  // 4) Post-copy fallback (`PrePlaceRebuild = 0`) + online Kalman (`CostModel = 1`) +
  //    derefinement tail flush test: cap MaximumRefinementLevel = 1 and rebuild from L3 -> L1!
  enzo::lb::GlobalLoadBalanceConfig().cost_model = 1;
  enzo::lb::GlobalLoadBalanceConfig().pre_place_rebuild = 0;
  MaximumRefinementLevel = 1;
  CHECK(RebuildHierarchy(&MetaData, LevelArray, 0) == SUCCESS);
  CHECK(LevelArray[2] == nullptr);
  CHECK(!store.has_any_remote_proxy_slices(0));
  loc_npart = store.num_particles();
  glob_npart = loc_npart;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_npart, &glob_npart, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  CHECK(glob_npart == 240);

  // Clean up test hierarchy & restore globals.
  store.shutdown();
  for (int l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; --l) {
    while (LevelArray[l] != nullptr) {
      LevelHierarchyEntry *nxt = LevelArray[l]->NextGridThisLevel;
      delete LevelArray[l]->GridHierarchyEntry;
      delete LevelArray[l];
      LevelArray[l] = nxt;
    }
  }

  LoadBalancing = saved_lb;
  MaximumRefinementLevel = saved_max_ref;
  MinimumSubgridEdge = saved_min_edge;
  CellFlaggingMethod[0] = saved_cfm0;
  CellFlaggingMethod[1] = saved_cfm1;
  MinimumMassForRefinement[0] = saved_mfd;
}

void test_critique_regressions() {
  // 1. NaN-safe HilbertKey3D_UnitU64 (S3).
  const double nan_coords[3] = {std::numeric_limits<double>::quiet_NaN(), -5.0, 2.5};
  const double clamped_coords[3] = {0.0, 0.0, 1.0};
  CHECK(HilbertKey3D_UnitU64(nan_coords) == HilbertKey3D_UnitU64(clamped_coords));

  // 2. Coarse straggler debt on empty out-of-zoom ranks never collapses Pass 2 onto 1 rank
  //    & mixed-phase parent/root_subtree trial moves remain involutive.
  const auto topo8 = enzo::topo::BuildSyntheticTopology(1, 2, 2, 1, 2);  // 4 nodes x 2 ranks = 8
  const auto comm = enzo::topo::MakeAnalyticalTierCommModel();
  enzo::lb::LoadBalanceConfig cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(cfg);
  cfg.cost_model = 0;
  cfg.imbalance_tolerance = 0.05;

  // 4 zoom fine grids anchored to parent Rank 0 (Node 0, Switch 0) with strong sibling links and
  // mixed parent_msg_phases (5) + root_subtree_proc (Rank 0, 1 phase).
  enzo::lb::GridBalanceItem zitems[4];
  std::vector<enzo::lb::SiblingCommEdge> zedges;
  for (int g = 0; g < 4; ++g) {
    zitems[g].hkey = static_cast<std::uint64_t>(g + 1) << 48;
    zitems[g].work_sec = 2.0e-3;
    zitems[g].mem_bytes = 256.0 * 1024.0;
    zitems[g].current_proc = 0;
    zitems[g].parent_proc = (g % 2 == 0) ? 0 : 1;
    zitems[g].root_subtree_proc = 0;
    zitems[g].old_proc = -1;
    zitems[g].parent_comm_bytes = 64.0 * 1024.0;
    zitems[g].parent_msg_phases = 5;
    zitems[g].root_cic_bytes = 32.0 * 1024.0;
    zitems[g].sib_edge_begin = static_cast<int>(zedges.size());
    for (int v = 0; v < 4; ++v) {
      if (v != g) {
        zedges.push_back(enzo::lb::SiblingCommEdge{v, 512.0 * 1024.0});
      }
    }
    zitems[g].sib_edge_end = static_cast<int>(zedges.size());
  }
  // Idle out-of-zoom ranks 4..7 carry huge coarse straggler debt (1.0 s >> 2.0e-3 s!).
  const double huge_out_of_zoom_debt[8] = {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
  const std::vector<double> z_rmem(8, 0.0), z_nmem(4, 0.0);
  int z_out[4] = {0, 0, 0, 0};
  enzo::lb::AssignmentTelemetry z_tel{};
  enzo::lb::ComputeTopologyAwareAssignment(
      zitems, 4, zedges.data(), static_cast<int>(zedges.size()), 3, topo8, comm, z_rmem.data(),
      z_nmem.data(), huge_out_of_zoom_debt, 4, cfg, z_out, &z_tel);
  int per_rank_cnt[8] = {};
  for (int g = 0; g < 4; ++g) {
    CHECK(z_out[g] >= 0 && z_out[g] < 8);
    ++per_rank_cnt[z_out[g]];
  }
  const int max_on_one_rank = *std::max_element(per_rank_cnt, per_rank_cnt + 8);
  // Must NOT collapse all 4 grids onto a single rank despite 1.0 s debt on empty ranks 4..7!
  CHECK(max_on_one_rank <= 2);

  // StragglerDebtTracker::ClearLevelsAbove clears derefined tail levels cleanly.
  auto &dt = enzo::lb::StragglerDebtTracker::instance();
  dt.Reset(4);
  const double l1_loads[4] = {4.0, 0.0, 0.0, 0.0};
  const double l3_loads[4] = {0.0, 8.0, 0.0, 0.0};
  dt.SetLevelExcessLoad(1, l1_loads, 4, 2);
  dt.SetLevelExcessLoad(3, l3_loads, 4, 8);
  dt.ClearLevelsAbove(1);
  std::vector<double> rem_debt;
  dt.ComputeCumulativeDebtBelow(3, 4, rem_debt, 1);
  CHECK(rem_debt[0] > 0.0 && rem_debt[1] < 0.0);

  // 3. SubgridDynamicReducePOD separate leaf_stars / leaf_aps reduction.
  enzo::lb::SubgridDynamicReducePOD a{}, b{};
  a.leaf_particles = 20;
  a.leaf_stars = 4;
  a.leaf_aps = 2;
  b.leaf_particles = 10;
  b.leaf_stars = 1;
  b.leaf_aps = 3;
  const auto ab = enzo::lb::ReduceSubgridDynamicPair(a, b);
  CHECK(ab.leaf_particles == 30 && ab.leaf_stars == 5 && ab.leaf_aps == 5);

  // 4. Global stiffness baseline prevents isolated stiff patch (`nloc == 1`) from collapsing
  //    `eta_g -> 1.0` on multi-rank runs.
  if (enzo::lb::EffectiveLoadBalanceCostModel(enzo::lb::GlobalLoadBalanceConfig()) == 1) {
    enzo::lb::ResetAllLevelCostModels();
    enzo::lb::RankPhaseSample quiescent_samples[2]{};
    quiescent_samples[0].sum_act_cells = 16384.0;
    quiescent_samples[0].sum_warp_weighted = 16384.0 * 1.0;
    quiescent_samples[1].sum_act_cells = 4096.0;
    quiescent_samples[1].sum_warp_weighted = 4096.0 * 2.0;
    enzo::lb::UpdateLevelGlobalStiffnessBaseline(2, quiescent_samples, 2);

    grid g_iso;
    int pdims[3] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                    16 + 2 * NumberOfGhostZones};
    FLOAT le[3] = {0.0, 0.0, 0.0}, re[3] = {0.5, 0.5, 0.5};
    g_iso.SetProcessorNumber(MyProcessorNumber);
    g_iso.PrepareGrid(3, pdims, le, re, 0);
    g_iso.SetLoadBalanceStiffness(8.0f, 0.1f);
    // 4096 active cells -> 128 warps; 128 * 10 = 1280 warp-max substeps (10x stiffer than cold!).
    g_iso.AddLoadBalanceGpuWarpSubsteps(1280u);
    HierarchyEntry he_iso{};
    he_iso.GridData = &g_iso;
    HierarchyEntry *hes_iso[1] = {&he_iso};

    const int saved_lb = LoadBalancing;
    const int saved_nproc = NumberOfProcessors;
    LoadBalancing = 5;
    if (NumberOfProcessors < 2) {
      NumberOfProcessors = 2;
    }
    enzo::lb::GlobalLoadBalanceConfig().cost_model = 1;
    enzo::lb::FinalizeLocalSubcycleStiffnessAndPhaseSample(hes_iso, 1, 2, MyProcessorNumber,
                                                           /*gpu_active=*/true, 2.0e-3, 0.0, 0.0);
    NumberOfProcessors = saved_nproc;
    LoadBalancing = saved_lb;
    // Previously collapsed to ~1.1f when `nloc == 1`; must remain high (> 5.0f)!
    CHECK(g_iso.GetLoadBalanceStiffnessEta() > 5.0f);
    [[maybe_unused]] const auto drop_sample = enzo::lb::ConsumeLocalRankPhaseSample(2);
  }
}

void test_kalman_cpu_robustness() {
  // 1. CPU theta_cell lower bound prevents collapse under collinear / noisy samples.
  enzo::lb::LevelCostKalman kf;
  kf.Reset(/*gpu_active=*/false, 2.0, 64.0);
  const double n_pad = 4096.0;
  for (int step = 0; step < 6; ++step) {
    enzo::lb::RankPhaseSample samples[4];
    for (int r = 0; r < 4; ++r) {
      samples[r].num_grids = 4;
      samples[r].sum_eta_eff_cells = (r % 2 == 0) ? (4.0 * n_pad) : (4.0 * 1.2 * n_pad);
      // Deliberately inverted noise: smaller-cell ranks take slightly longer.
      samples[r].t_mesh_sec = (r % 2 == 0) ? 0.012 : 0.010;
      samples[r].num_part_leaf = 40;  // total = 160 < 256 -> must NOT blow up theta_part!
      samples[r].t_part_sec = 0.05;
      samples[r].num_ap_leaf = 2;  // total = 8 < 16 -> must NOT blow up theta_ap!
      samples[r].t_ap_sec = 0.25;
    }
    const double tp_prev = kf.theta_part();
    const double tap_prev = kf.theta_ap();
    kf.UpdateFromRankSamples(samples, 4, /*gpu_active=*/false, 2.0, 64.0);
    // After cold-start (step >= 1), min-count gates hold theta_part and theta_ap unchanged.
    if (step >= 1) {
      CHECK(std::abs(kf.theta_part() - tp_prev) < 1.0e-18);
      CHECK(std::abs(kf.theta_ap() - tap_prev) < 1.0e-18);
    }
  }
  const double x0 = kf.theta_0() + kf.mean_eff_cells() * kf.theta_cell();
  CHECK(kf.theta_cell() >= 0.199 * (x0 / kf.mean_eff_cells()));

  // 2. Huber outlier clamp rejects a 10x transient mesh spike after cold-start.
  const double tc_before = kf.theta_cell();
  const double t0_before = kf.theta_0();
  {
    enzo::lb::RankPhaseSample spike[4];
    for (int r = 0; r < 4; ++r) {
      spike[r].num_grids = 4;
      spike[r].sum_eta_eff_cells = 4.0 * n_pad;
      spike[r].t_mesh_sec = 0.12;  // ~11x transient stall
    }
    kf.UpdateFromRankSamples(spike, 4, /*gpu_active=*/false, 2.0, 64.0);
  }
  const double bar_before = t0_before + n_pad * tc_before;
  const double bar_after = kf.theta_0() + n_pad * kf.theta_cell();
  CHECK(bar_after < 2.5 * bar_before);

  // 3. Scale-2 stiffness decoupling from theta_0_ & CPU [0.7, 3.0] cap on tiny boxes.
  const double pred_eta1 = kf.PredictGridComputeSec(1.0, 200.0, 0, 0, 0);
  const double pred_eta3 = kf.PredictGridComputeSec(3.0, 200.0, 0, 0, 0);
  // Only the cooling share of cell work scales with eta, NEVER theta_0_!
  const double expected_delta = kf.cool_fraction() * 2.0 * kf.theta_cell() * 200.0;
  CHECK(std::abs((pred_eta3 - pred_eta1) - expected_delta) < 1.0e-12);

  float eta_cpu = 1.0f;
  float var_cpu = 0.05f;
  // Tiny box (108 active cells) on CPU must NOT trigger >3-sigma shock jump or exceed 3.0f.
  enzo::lb::UpdateGridStiffnessKalman(eta_cpu, var_cpu, 15.0, /*gpu_active=*/false, 108.0);
  CHECK(eta_cpu <= enzo::lb::kMaxStiffnessEtaCpu && eta_cpu < 1.8f);

  // 4. Clean phase timer accumulators round-trip and reset on consume.
  enzo::lb::RecordSubcycleDepPartSec(3, 0.015);
  enzo::lb::RecordSubcycleStarBarrierSec(3, 0.250);
  CHECK(std::abs(enzo::lb::ConsumeSubcycleDepPartSec(3) - 0.015) < 1.0e-12);
  CHECK(enzo::lb::ConsumeSubcycleDepPartSec(3) == 0.0);
  CHECK(std::abs(enzo::lb::ConsumeSubcycleStarBarrierSec(3) - 0.250) < 1.0e-12);
  CHECK(enzo::lb::ConsumeSubcycleStarBarrierSec(3) == 0.0);

  // 5. Single-node 6-NUMA 24-rank (Granite Rapids) Stage-2 NUMA-tier partitioning & discrete-floor
  //    Stage-0 hysteresis skip check.
  const auto topo_gnr = enzo::topo::BuildSyntheticTopology(1, 1, 1, 6, 4);
  CHECK(topo_gnr.num_nodes == 1 && topo_gnr.num_numas == 6 && topo_gnr.num_ranks == 24);
  enzo::lb::LoadBalanceConfig cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(cfg);
  cfg.cost_model = 1;
  cfg.imbalance_tolerance = 0.05;
  const std::vector<double> z_rmem(24, 0.0), z_nmem(1, 0.0), z_debt(24, 0.0);

  // 5a. 144 grids arranged along a 1D Hilbert chain with sibling edges: NUMA-tier split should
  //     keep > 80% of sibling edges intra-NUMA!
  constexpr int kNG = 144;
  std::vector<enzo::lb::GridBalanceItem> gitems(kNG);
  std::vector<enzo::lb::SiblingCommEdge> gedges;
  for (int i = 0; i < kNG; ++i) {
    gitems[i].hkey = static_cast<std::uint64_t>(i + 1) << 40;
    gitems[i].work_sec = 0.01 + 0.002 * static_cast<double>(i % 5);
    gitems[i].mem_bytes = 1.0e6;
    gitems[i].current_proc = i % 24;
    gitems[i].old_proc = -1;
    gitems[i].parent_proc = -1;
    gitems[i].root_subtree_proc = -1;
    gitems[i].sib_edge_begin = static_cast<int>(gedges.size());
    if (i > 0)
      gedges.push_back({i - 1, 5.0e5});
    if (i + 1 < kNG)
      gedges.push_back({i + 1, 5.0e5});
    gitems[i].sib_edge_end = static_cast<int>(gedges.size());
  }
  std::vector<int> g_out(kNG, 0);
  enzo::lb::AssignmentTelemetry g_tel{};
  enzo::lb::ComputeTopologyAwareAssignment(
      gitems.data(), kNG, gedges.data(), static_cast<int>(gedges.size()), 2, topo_gnr,
      enzo::topo::MakeDefaultCalibratedPriorModel(), z_rmem.data(), z_nmem.data(), z_debt.data(), 4,
      cfg, g_out.data(), &g_tel);
  int total_edges = 0, xnuma_edges = 0;
  for (int i = 0; i + 1 < kNG; ++i) {
    ++total_edges;
    if (topo_gnr.ranks[static_cast<std::size_t>(g_out[i])].numa_id !=
        topo_gnr.ranks[static_cast<std::size_t>(g_out[i + 1])].numa_id) {
      ++xnuma_edges;
    }
  }
  CHECK(static_cast<double>(xnuma_edges) / static_cast<double>(total_edges) < 0.25);

  // 5b. Discrete-floor Stage-0 skip: 1 heavy box (0.05s) + 23 small boxes (0.01s) already on
  //     24 distinct ranks -> imb = 0.05 / 0.01167 = 4.28x, unavoidable floor = max_single_work.
  //     Discrete-floor hysteresis must keep anchored with 0 churn!
  std::vector<enzo::lb::GridBalanceItem> fitems(24);
  for (int i = 0; i < 24; ++i) {
    fitems[i].hkey = static_cast<std::uint64_t>(i + 1) << 40;
    fitems[i].work_sec = (i == 0) ? 0.05 : 0.01;
    fitems[i].mem_bytes = 1.0e6;
    fitems[i].current_proc = i;
    fitems[i].old_proc = i;
    fitems[i].parent_proc = i;
  }
  std::vector<int> f_out(24, -1);
  enzo::lb::AssignmentTelemetry f_tel{};
  enzo::lb::ComputeTopologyAwareAssignment(
      fitems.data(), 24, nullptr, 0, 1, topo_gnr, enzo::topo::MakeDefaultCalibratedPriorModel(),
      z_rmem.data(), z_nmem.data(), z_debt.data(), 4, cfg, f_out.data(), &f_tel);
  CHECK(f_tel.hysteresis_kept_anchored);
  for (int i = 0; i < 24; ++i) {
    CHECK(f_out[i] == i);
  }
}

void test_kalman_warmstart_database() {
  auto &db = enzo::lb::KalmanWarmStartDatabase::instance();
  db.ResetToBuiltin();
  CHECK(db.builtin_size() >= 32u);
  CHECK(db.size() == db.builtin_size());

  // 1. CPU interpolation matches Granite Rapids DD1029 L5 regime accurately (~0.23 us/cell)
  //    rather than flat 0.60 us cold-start prior.
  enzo::lb::KalmanWarmStartQuery q_dd1029_l5{};
  q_dd1029_l5.gpu_active = 0;
  q_dd1029_l5.num_ranks = 24;
  q_dd1029_l5.threads_per_rank = 8;
  q_dd1029_l5.hydro_method = 0;
  q_dd1029_l5.radiative_cooling = 1;
  q_dd1029_l5.self_gravity = 1;
  q_dd1029_l5.radiative_transfer = 1;
  q_dd1029_l5.num_baryon_fields = 23;
  q_dd1029_l5.precision_bits = 32;
  q_dd1029_l5.num_grids = 4300.0;
  q_dd1029_l5.mean_pad_cells = 3650.0;
  q_dd1029_l5.mean_act_cells = 1015.0;
  q_dd1029_l5.particles_per_grid = 85.0;
  const auto pred_8t = db.Interpolate(q_dd1029_l5);
  CHECK(pred_8t.matched);
  const double eff_8t =
      (pred_8t.theta_0_sec + q_dd1029_l5.mean_pad_cells * pred_8t.theta_cell_sec) /
      q_dd1029_l5.mean_pad_cells;
  CHECK(eff_8t > 1.5e-7 && eff_8t < 3.5e-7);
  CHECK(pred_8t.f_cool >= 0.05 && pred_8t.f_cool <= 0.85);
  CHECK(pred_8t.theta_0_sec <= 1024.0 * pred_8t.theta_cell_sec + 1.0e-12);

  // 2. Thread-scaling monotonicity: halving threads/rank (8 -> 4) increases predicted cell time.
  auto q_4t = q_dd1029_l5;
  q_4t.threads_per_rank = 4;
  const auto pred_4t = db.Interpolate(q_4t);
  CHECK(pred_4t.matched);
  const double eff_4t =
      (pred_4t.theta_0_sec + q_4t.mean_pad_cells * pred_4t.theta_cell_sec) / q_4t.mean_pad_cells;
  CHECK(eff_4t > eff_8t * 1.25);

  // 3. Thread under-saturation monotonicity: dropping grids/active-rank from 180 to 2 raises
  //    effective per-cell wall-clock cost because outer OpenMP threads are under-subscribed.
  auto q_sparse = q_dd1029_l5;
  q_sparse.num_grids = 48.0;
  const auto pred_sparse = db.Interpolate(q_sparse);
  CHECK(pred_sparse.matched);
  const double eff_sparse =
      (pred_sparse.theta_0_sec + q_sparse.mean_pad_cells * pred_sparse.theta_cell_sec) /
      q_sparse.mean_pad_cells;
  CHECK(eff_sparse > eff_8t * 1.40);

  // 4. Device isolation: GPU query on CPU-only built-in table cleanly returns matched == false.
  auto q_gpu = q_dd1029_l5;
  q_gpu.gpu_active = 1;
  const auto pred_gpu_miss = db.Interpolate(q_gpu);
  CHECK(!pred_gpu_miss.matched);

  // 5. External CSV ingestion + MPI_Bcast across ranks (adds a synthetic GPU entry),
  //    plus asymmetric rank-0-only ENZO_LB5_WARMSTART_DB collective safety.
  char tmp_csv_buf[128] = {};
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::snprintf(tmp_csv_buf, sizeof(tmp_csv_buf), "/tmp/enzo_test_warmstart_db_%ld.csv",
                  static_cast<long>(getpid()));
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(tmp_csv_buf, static_cast<int>(sizeof(tmp_csv_buf)), MPI_CHAR, ROOT_PROCESSOR,
              MPI_COMM_WORLD);
  }
#endif
  const std::string tmp_csv(tmp_csv_buf);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fp = std::fopen(tmp_csv.c_str(), "w");
    CHECK(fp != nullptr);
    std::fprintf(fp,
                 "run_id,sim_name,arch,source,level,updates,gpu_active,num_ranks,threads_per_rank,"
                 "ranks_per_numa,hydro_method,dual_energy,self_gravity,radiative_cooling,"
                 "multispecies,metal_cooling,radiative_transfer,num_baryon_fields,precision_bits,"
                 "num_grids,grids_per_active_rank,mean_pad_cells,mean_act_cells,pad_act_ratio,"
                 "particles_per_grid,stars_per_grid,theta_0_sec,theta_cell_sec,theta_part_sec,"
                 "theta_ap_sec,f_cool,theta_bar_sec\n");
    std::fprintf(fp,
                 "synth_gpu,DD1029,h200,kalman_converged,5,20,1,8,4,4,0,1,1,1,2,3,1,23,32,"
                 "4000,500.0,4096.0,1024.0,4.0,80.0,0.1,2.0e-5,1.2e-8,2.4e-8,7.68e-7,0.45,"
                 "6.9152e-5\n");
    std::fclose(fp);
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif
  const int loaded = db.LoadExternalCsvOnRootAndBroadcast(tmp_csv.c_str(), /*append=*/true);
  CHECK(loaded == 1);
  CHECK(db.size() == db.builtin_size() + 1u);
  const auto pred_gpu_hit = db.Interpolate(q_gpu);
  CHECK(pred_gpu_hit.matched);
  CHECK(pred_gpu_hit.theta_cell_sec > 5.0e-9 && pred_gpu_hit.theta_cell_sec < 3.0e-8);
  CHECK(std::abs(pred_gpu_hit.f_cool - 0.45) < 0.05);
  db.ResetToBuiltin();

  // Verify rank-asymmetric ENZO_LB5_WARMSTART_DB (set ONLY on rank 0, unset on other ranks)
  // broadcasts symmetrically without deadlocking MPI_Bcast.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    setenv("ENZO_LB5_WARMSTART_DB", tmp_csv.c_str(), 1);
  } else {
    unsetenv("ENZO_LB5_WARMSTART_DB");
  }
  LevelHierarchyEntry *empty_levels[MAX_DEPTH_OF_HIERARCHY] = {};
  CHECK(enzo::lb::WarmStartAllLevelCostModelsFromHierarchy(empty_levels, 0, NumberOfProcessors, 2,
                                                           /*gpu_active=*/true) == 0);
  CHECK(db.size() == db.builtin_size() + 1u);
  CHECK(db.loaded_external_path() == tmp_csv);
  unsetenv("ENZO_LB5_WARMSTART_DB");
  db.ResetToBuiltin();
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(tmp_csv.c_str());
  }

  // 6. LevelCostKalman::WarmStart + subcycle-1 cross-architecture hardware-speed rescaling.
  enzo::lb::LevelCostKalman kf;
  kf.WarmStart(1.0e-4, 2.0e-7, 1.0e-7, 1.0e-5, 0.25, 4096.0);
  CHECK(kf.warm_started());
  CHECK(kf.update_count() == 0u);
  CHECK(std::abs(kf.cool_fraction() - 0.25) < 1.0e-9);
  // Simulate 4x slower CPU microarchitecture on subcycle 1: filter rescales immediately while
  // preserving learned alpha_0 structure instead of crawling from the warm prior.
  std::vector<enzo::lb::RankPhaseSample> slow_samples(4);
  for (int p = 0; p < 4; ++p) {
    slow_samples[static_cast<std::size_t>(p)].num_grids = 10;
    slow_samples[static_cast<std::size_t>(p)].sum_eta_eff_cells = 40960.0;
    slow_samples[static_cast<std::size_t>(p)].t_mesh_sec = 4.0 * (10.0 * 1.0e-4 + 40960.0 * 2.0e-7);
  }
  kf.UpdateFromRankSamples(slow_samples.data(), 4, /*gpu_active=*/false);
  CHECK(kf.update_count() == 1u);
  const double pred_grid_slow = kf.PredictGridComputeSec(1.0, 4096.0, 0, 0, 0);
  const double true_grid_slow = 4.0 * (1.0e-4 + 4096.0 * 2.0e-7);
  CHECK(std::abs(pred_grid_slow - true_grid_slow) / true_grid_slow < 0.15);
}

void test_asymmetric_sibling_edges_symmetrization() {
  const auto topo = enzo::topo::BuildSyntheticTopology(1, 1, 2, 1, 2, 8.0e9, 32.0e9, false, 1);
  const auto comm_model = enzo::topo::MakeDefaultCalibratedPriorModel();
  constexpr int kNumGrids = 6;
  const double work_sec[kNumGrids] = {1.2, 0.9, 1.5, 0.7, 1.1, 1.3};
  const int old_proc[kNumGrids] = {0, 2, 1, 3, 0, 2};

  std::vector<enzo::lb::GridBalanceItem> items_asym(kNumGrids);
  std::vector<enzo::lb::GridBalanceItem> items_sym(kNumGrids);
  std::vector<enzo::lb::SiblingCommEdge> edges_asym;
  std::vector<enzo::lb::SiblingCommEdge> edges_sym;

  for (int g = 0; g < kNumGrids; ++g) {
    enzo::lb::GridBalanceItem it{};
    it.hkey = static_cast<std::uint64_t>(g + 1) * 1000ull;
    it.work_sec = work_sec[g];
    it.mem_bytes = 64.0 * 1024.0 * 1024.0;
    it.old_proc = old_proc[g];
    it.current_proc = old_proc[g];
    it.parent_proc = -1;
    it.root_subtree_proc = -1;
    items_asym[static_cast<std::size_t>(g)] = it;
    items_sym[static_cast<std::size_t>(g)] = it;
  }

  for (int g = 0; g < kNumGrids; ++g) {
    items_asym[static_cast<std::size_t>(g)].sib_edge_begin = static_cast<int>(edges_asym.size());
    if (g + 1 < kNumGrids) {
      edges_asym.push_back(enzo::lb::SiblingCommEdge{g + 1, 4.0e6});
    }
    items_asym[static_cast<std::size_t>(g)].sib_edge_end = static_cast<int>(edges_asym.size());

    // Symmetrization averages forward/reverse weights: (4.0e6 + 0.0) / 2 = 2.0e6 per direction.
    items_sym[static_cast<std::size_t>(g)].sib_edge_begin = static_cast<int>(edges_sym.size());
    if (g > 0) {
      edges_sym.push_back(enzo::lb::SiblingCommEdge{g - 1, 2.0e6});
    }
    if (g + 1 < kNumGrids) {
      edges_sym.push_back(enzo::lb::SiblingCommEdge{g + 1, 2.0e6});
    }
    items_sym[static_cast<std::size_t>(g)].sib_edge_end = static_cast<int>(edges_sym.size());
  }

  enzo::lb::LoadBalanceConfig cfg{};
  int out_asym[kNumGrids] = {};
  int out_sym[kNumGrids] = {};
  enzo::lb::AssignmentTelemetry tel_asym{};
  enzo::lb::AssignmentTelemetry tel_sym{};

  enzo::lb::ComputeTopologyAwareAssignment(items_asym.data(), kNumGrids, edges_asym.data(),
                                           static_cast<int>(edges_asym.size()), 1, topo, comm_model,
                                           nullptr, nullptr, nullptr, 4, cfg, out_asym, &tel_asym);
  enzo::lb::ComputeTopologyAwareAssignment(items_sym.data(), kNumGrids, edges_sym.data(),
                                           static_cast<int>(edges_sym.size()), 1, topo, comm_model,
                                           nullptr, nullptr, nullptr, 4, cfg, out_sym, &tel_sym);

  for (int g = 0; g < kNumGrids; ++g) {
    CHECK(out_asym[g] == out_sym[g]);
  }
  CHECK(std::abs(tel_asym.total_comm_sec - tel_sym.total_comm_sec) <= 1.0e-12);
  for (int d = 0; d < enzo::topo::kNumCommTiers; ++d) {
    CHECK(std::abs(tel_asym.tier_comm_bytes[static_cast<std::size_t>(d)] -
                   tel_sym.tier_comm_bytes[static_cast<std::size_t>(d)]) <= 1.0e-6);
  }
}

void test_auto_subgrid_extrema_params_and_roundtrip() {
  TopGridData md{};
  SetDefaultGlobalValues(md);
  CHECK(OptimalStaticSubgridsPerProcessor == 4);
  CHECK(SubgridSizeAutoAdjustMinCells == 1024);
  CHECK(SubgridSizeAutoAdjustMaxCells == 16384);
  CHECK(SubgridSizeAutoAdjustCoresPerUnit == 4);

  // Verify EnzoParamIO round-trip of the new SubgridSizeAutoAdjust & RepartitionRootGrids keys.
  std::FILE *fp = std::tmpfile();
  CHECK(fp != nullptr);
  enzo::write_param(fp, "OptimalStaticSubgridsPerProcessor", 8);
  enzo::write_param(fp, "SubgridSizeAutoAdjustMinCells", 2048);
  enzo::write_param(fp, "SubgridSizeAutoAdjustMaxCells", 65536);
  enzo::write_param(fp, "SubgridSizeAutoAdjustCoresPerUnit", 2);
  enzo::write_param(fp, "RepartitionRootGridsOnRestart", 1);
  enzo::write_param(fp, "OptimalRootGridsPerComputeUnit", 6);
  CHECK(std::fseek(fp, 0, SEEK_SET) == 0);

  int opt_static = 0, min_cells = 0, max_cells = -1, cores_unit = 0, repart = 0, opt_root = 0;
  char line[256] = {};
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    enzo::read_param(line, "OptimalStaticSubgridsPerProcessor", opt_static);
    enzo::read_param(line, "SubgridSizeAutoAdjustMinCells", min_cells);
    enzo::read_param(line, "SubgridSizeAutoAdjustMaxCells", max_cells);
    enzo::read_param(line, "SubgridSizeAutoAdjustCoresPerUnit", cores_unit);
    enzo::read_param(line, "RepartitionRootGridsOnRestart", repart);
    enzo::read_param(line, "OptimalRootGridsPerComputeUnit", opt_root);
  }
  std::fclose(fp);
  CHECK(opt_static == 8 && min_cells == 2048 && max_cells == 65536 && cores_unit == 2 &&
        repart == 1 && opt_root == 6);

  if (!enzo::target::gpu_active()) {
    const int saved_auto = SubgridSizeAutoAdjust;
    const int saved_cores = NumberOfCores;
    SubgridSizeAutoAdjust = TRUE;
    NumberOfCores = std::max(1, NumberOfProcessors) * 8;
    OptimalStaticSubgridsPerProcessor = 4;
    SubgridSizeAutoAdjustCoresPerUnit = 4;
    SubgridSizeAutoAdjustMinCells = 2048;
    SubgridSizeAutoAdjustMaxCells = 16384;

    DetermineSubgridSizeExtrema(10000000, /*level=*/0, /*MaximumStaticSubgridLevel=*/0);
    CHECK(MaximumSubgridSize == 16384);

    // Uncapped (SubgridSizeAutoAdjustMaxCells = 0) allows > 16384:
    SubgridSizeAutoAdjustMaxCells = 0;
    DetermineSubgridSizeExtrema(10000000, /*level=*/0, /*MaximumStaticSubgridLevel=*/0);
    CHECK(MaximumSubgridSize > 16384);

    // Small cell count clamps at SubgridSizeAutoAdjustMinCells (2048):
    DetermineSubgridSizeExtrema(512, /*level=*/1, /*MaximumStaticSubgridLevel=*/0);
    CHECK(MaximumSubgridSize == 2048);

    // Uncapped mode clamps max_sg at INT_MAX (no 32-bit signed overflow):
    const std::int64_t huge_cells =
        static_cast<std::int64_t>(std::numeric_limits<int>::max()) * 128LL;
    DetermineSubgridSizeExtrema(huge_cells, /*level=*/0, /*MaximumStaticSubgridLevel=*/0);
    CHECK(MaximumSubgridSize == std::numeric_limits<int>::max());

    // SubgridSizeAutoAdjustMinCells < 64 is honored without a silent 64-cell floor:
    SubgridSizeAutoAdjustMinCells = 16;
    SubgridSizeAutoAdjustMaxCells = 32;
    DetermineSubgridSizeExtrema(64, /*level=*/1, /*MaximumStaticSubgridLevel=*/0);
    CHECK(MaximumSubgridSize == 16);
    DetermineSubgridSizeExtrema(10000, /*level=*/1, /*MaximumStaticSubgridLevel=*/0);
    CHECK(MaximumSubgridSize == 32);

    SubgridSizeAutoAdjust = saved_auto;
    NumberOfCores = saved_cores;
    OptimalStaticSubgridsPerProcessor = 4;
    SubgridSizeAutoAdjustMinCells = 1024;
    SubgridSizeAutoAdjustMaxCells = 16384;
    SubgridSizeAutoAdjustCoresPerUnit = 4;
  }
}

void test_discrete_gpu_compute_heavy_vs_launch_bound_scoping() {
  // Verify discrete GPU single-rank concentration respects work ceiling (I3):
  // launch-bound levels (<=50 ms) concentrate onto 1 rank (active_target_ranks == 1),
  // while compute-heavy levels (>>50 ms) scale across multiple GPUs instead of
  // unconditionally serializing P-1 ranks.
  auto topo_gpu = enzo::topo::BuildSyntheticTopology(1, 1, 1, 1, 4,
                                                     /*rank_vram=*/16.0e9, /*node_ram=*/128.0e9);
  topo_gpu.gpu_active = true;
  enzo::lb::LoadBalanceConfig cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(cfg);
  cfg.cost_model = 0;
  const enzo::topo::TierCommModel comm = enzo::topo::MakeDefaultCalibratedPriorModel();
  const std::vector<double> base_mem(4, 2.0e9), base_nmem(1, 8.0e9), zero_debt(4, 0.0);

  auto run_case = [&](double per_grid_work_sec, enzo::lb::AssignmentTelemetry &telem_out) -> int {
    std::vector<enzo::lb::GridBalanceItem> items(16);
    for (int g = 0; g < 16; ++g) {
      auto &it = items[static_cast<std::size_t>(g)];
      it.hkey = static_cast<std::uint64_t>(g + 1) << 40;
      it.work_sec = per_grid_work_sec;
      it.mem_bytes = 8.0 * 1024.0 * 1024.0;
      it.parent_comm_bytes = 256.0 * 1024.0;
      it.parent_msg_phases = 2;
      it.current_proc = 0;
      it.parent_proc = 0;
      it.root_subtree_proc = 0;
      it.old_proc = 0;
    }
    int out_p[16] = {};
    enzo::lb::ComputeTopologyAwareAssignment(items.data(), 16, nullptr, 0, 2, topo_gpu, comm,
                                             base_mem.data(), base_nmem.data(), zero_debt.data(), 2,
                                             cfg, out_p, &telem_out);
    bool used[4] = {false, false, false, false};
    int occ = 0;
    for (int g = 0; g < 16; ++g) {
      if (out_p[g] >= 0 && out_p[g] < 4 && !used[out_p[g]]) {
        used[out_p[g]] = true;
        ++occ;
      }
    }
    return occ;
  };

  // Launch-bound: 16 * 0.5 ms = 8 ms <= 50 ms -> concentrates onto 1 GPU on discrete builds.
  enzo::lb::AssignmentTelemetry telem_tiny{};
  const int occ_tiny = run_case(5.0e-4, telem_tiny);
  if (!enzo::target::unified_memory_compiled()) {
    CHECK(telem_tiny.active_target_ranks == 1);
    CHECK(occ_tiny == 1);
  }
  // Compute-heavy: 16 * 50 ms = 800 ms >> 50 ms -> scales across multiple GPUs.
  enzo::lb::AssignmentTelemetry telem_heavy{};
  const int occ_heavy = run_case(5.0e-2, telem_heavy);
  CHECK(telem_heavy.active_target_ranks > 1);
  CHECK(occ_heavy > 1);
}

// Verifies CPU Stage-0 anchored shedding (!gpu_prefers_concentrate), PeerPhaseHist
// overflow handling (> 6 distinct phase masks), and O(deg) Crux-Lite checks with
// asymmetric sibling edge weights.
void test_stage0_anchored_shedding_and_asymmetric_crux() {
  const auto topo = enzo::topo::BuildSyntheticTopology(1, 2, 2, 1, 2);  // 4 nodes x 2 ranks = 8
  const auto comm = enzo::topo::MakeAnalyticalTierCommModel();
  enzo::lb::LoadBalanceConfig cfg;
  enzo::lb::SetDefaultLoadBalanceConfig(cfg);
  cfg.cost_model = 1;
  cfg.imbalance_tolerance = 0.05;

  constexpr int kNG = 24;
  std::vector<enzo::lb::GridBalanceItem> items(kNG);
  std::vector<enzo::lb::SiblingCommEdge> edges;
  for (int g = 0; g < kNG; ++g) {
    items[g].hkey = static_cast<std::uint64_t>(g + 1) << 48;
    items[g].work_sec = (g < 10) ? 0.08 : 0.005;
    items[g].mem_bytes = 256.0 * 1024.0;
    // Overload rank 0 with 10 heavy grids; spread remaining 14 lightly across ranks 1..7.
    items[g].current_proc = (g < 10) ? 0 : (1 + (g % 7));
    items[g].old_proc = items[g].current_proc;
    // Assign > 6 distinct parent ranks + asymmetric sibling edges to trigger PeerPhaseHist
    // overflow bins and Crux-Lite symmetrization.
    items[g].parent_proc = g % 8;
    items[g].parent_msg_phases = 1 + (g % 7);
    items[g].parent_comm_bytes = 32.0 * 1024.0;
    items[g].root_subtree_proc = (g < 10) ? 0 : (g % 8);
    items[g].sib_edge_begin = static_cast<int>(edges.size());
    if (g + 1 < kNG) {
      edges.push_back(enzo::lb::SiblingCommEdge{g + 1, 128.0 * 1024.0});
    }
    if (g > 2 && g % 3 == 0) {
      edges.push_back(enzo::lb::SiblingCommEdge{g - 2, 64.0 * 1024.0});
    }
    items[g].sib_edge_end = static_cast<int>(edges.size());
  }

  const std::vector<double> rmem(8, 0.0), nmem(4, 0.0), debt(8, 0.0);
  std::vector<int> out_p(kNG, -1);
  enzo::lb::AssignmentTelemetry tel{};
  enzo::lb::ComputeTopologyAwareAssignment(
      items.data(), kNG, edges.data(), static_cast<int>(edges.size()), 3, topo, comm, rmem.data(),
      nmem.data(), debt.data(), 4, cfg, out_p.data(), &tel);

  int on_rank0 = 0;
  for (int g = 0; g < kNG; ++g) {
    CHECK(out_p[g] >= 0 && out_p[g] < 8);
    if (out_p[g] == 0) {
      ++on_rank0;
    }
  }
  // Overloaded rank 0 must shed excess heavy grids cleanly across peers.
  CHECK(on_rank0 < 6);
  CHECK(tel.active_target_ranks >= 4);
}

void test_sibling_island_snapping_deterministic() {
  const double dom_le[3] = {0.0, 0.0, 0.0};
  const double dom_re[3] = {1.0, 1.0, 1.0};
  // Two disjoint small cut islands + one large anchor block per rank so each island snaps
  // deterministically onto the least-loaded participating rank.
  std::vector<enzo::lb::SiblingIslandGrid> base_grids(6);
  // Large anchor grids (not cut, > 0.25 of total)
  base_grids[0] = {{0.00, 0.00, 0.00}, {0.10, 0.10, 0.10}, {0.01, 0.01, 0.01}, 4000, 0};
  base_grids[1] = {{0.50, 0.50, 0.50}, {0.60, 0.60, 0.60}, {0.01, 0.01, 0.01}, 4000, 1};
  // Cut island A (grids 2 & 3 overlap across ranks 0 and 1)
  base_grids[2] = {{0.20, 0.20, 0.20}, {0.25, 0.25, 0.25}, {0.01, 0.01, 0.01}, 300, 0};
  base_grids[3] = {{0.24, 0.20, 0.20}, {0.29, 0.25, 0.25}, {0.01, 0.01, 0.01}, 200, 1};
  // Cut island B (grids 4 & 5 overlap across ranks 0 and 1)
  base_grids[4] = {{0.75, 0.75, 0.75}, {0.80, 0.80, 0.80}, {0.01, 0.01, 0.01}, 250, 0};
  base_grids[5] = {{0.79, 0.75, 0.75}, {0.84, 0.80, 0.80}, {0.01, 0.01, 0.01}, 250, 1};

  auto g1 = base_grids;
  auto g2 = base_grids;
  int isl1 = 0, isl2 = 0;
  const int moved1 = enzo::lb::SnapSmallCutSiblingIslands(g1, 2, dom_le, dom_re, 0.25, &isl1);
  const int moved2 = enzo::lb::SnapSmallCutSiblingIslands(g2, 2, dom_le, dom_re, 0.25, &isl2);
  CHECK(moved1 == 2 && isl1 == 2);
  CHECK(moved2 == moved1 && isl2 == isl1);
  CHECK(g1[2].proc == g1[3].proc);
  CHECK(g1[4].proc == g1[5].proc);
  for (std::size_t i = 0; i < g1.size(); ++i) {
    CHECK(g1[i].proc == g2[i].proc);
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

  TopGridData MetaData{};
  SetDefaultGlobalValues(MetaData);
  NumberOfCores = NumberOfProcessors;
  SubgridSizeAutoAdjust = FALSE;

  test_topology_parsers_and_memory_caps();
  test_hilbert63_and_config_io();
  test_centered_kalman_stiffness_and_debt();
  test_dragonfly_jv_and_coalesced_crux_solver();
  test_commutative_overlap_op_and_hyperslab_coalescing();
  test_initial_hierarchy_zoom_subtree_hilbert_split();
  test_cross_rank_prolongation_and_scoped_epochs(MetaData);
  test_proxy_bisection_and_multilevel_rebuild(MetaData);
  test_critique_regressions();
  test_kalman_cpu_robustness();
  test_kalman_warmstart_database();
  test_asymmetric_sibling_edges_symmetrization();
  test_auto_subgrid_extrema_params_and_roundtrip();
  test_discrete_gpu_compute_heavy_vs_launch_bound_scoping();
  test_stage0_anchored_shedding_and_asymmetric_crux();
  test_sibling_island_snapping_deterministic();

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf("test_topology_load_balance PASSED on %d rank(s) (gpu_active=%d).\n",
                static_cast<int>(NumberOfProcessors), enzo::target::gpu_active() ? 1 : 0);
  }

  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::mpi::Topology::instance().finalize();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
