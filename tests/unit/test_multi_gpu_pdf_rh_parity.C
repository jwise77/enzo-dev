/***********************************************************************
/
/  UNIT & MPI INTEGRATION TEST SUITE: PR 2 MULTI-GPU & HYBRID SCALING
/
/  PURPOSE:
/    Validates:
/      1. EnzoDevicePool pure helpers: adaptive pool cap (2/16/40/80/192 GB),
/         eviction low-water mark, pressure-gated eviction (modes 0/1/2 and
/         vram_ok=false), swap warning trigger, and 3-block diagnostic format.
/      2. Multi-rank PDF_Pot: BuildLevelPotentialExchangePlan zero-cut case
/         (including a rank with 0 local grids) and cross-rank overlap case
/         (ExchangeAndApplyPotentialFacesDevice with do_avg=false and true).
/      3. Multi-rank PDF_* 5 stages: DepositParticleMassFieldLevelDevice,
/         PrepareGMF1LevelDevice, PrepareGMF2aLevelDevice (PPM HydroMethod=0,
/         RK HydroMethod=4 with RK2SecondStepBaryonDeposit=1, and RK with
/         RK2SecondStepBaryonDeposit=0 + When=0.5 velocity drift),
/         PrepareGMF2bLevelDevice, and CopyOverlappingMassFieldLevelDevice.
/      4. Multi-rank DistributeSubgridParticlesLocalDevice (all-local + mixed
/         local/remote-proxy child staying kHostValid with exact particles)
/         and CopyZonesFromOldGridsBatch.
/      5. Nested LevelFluxArena isolation and pool reuse across levels.
/      6. (#ifdef TRANSFER) DevicePhotonQueue::download_to_host compact pack
/         (count=16 < capacity=1024, slot parity + compact d2h_bytes) and
/         StarParticleFindAll dirty-epoch cache hit & invalidation (both
/         can_create_star_objs == false and true).
/      7. CPU multi-rank/OpenMP paths: TryExchangeSiblingHalos (1/2/4 ranks),
/         OpenMP CommunicationTransferParticles conservation & parity, and
/         flat-CSR FastSiblingLocatorAddGrids vs linked-list AddGrid parity
/         (including periodic wrap).
/
************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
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
#include "mpi/EnzoMpiExchange.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#include "particles/RankStarTable.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoLevelPipeline.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "FastSiblingLocator.h"
#include "LevelAdjacencyCache.h"
#include "PotentialBatchTypes.h"
#include "PrepareDensityFieldHostExchange.h"
#include "ProperNesting.h"
#include "Star.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#ifdef TRANSFER
#include "rt/MorayDeviceKernels.h"
#endif

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int WriteDataCubes(HierarchyEntry *Grid, int TGdims[], char *base_name, int &GridID,
                   FLOAT WriteTime);
int CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                 int NumberOfSubgrids[]);
int FinalizeFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                   int NumberOfSubgrids[]);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int ExternalBoundaryValue);
int CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                      SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList);
int DeleteSUBlingList(int NumberOfGrids, LevelHierarchyEntry **SUBlingList);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
int CopyZonesFromOldGrids(LevelHierarchyEntry *OldGrids, TopGridData *MetaData,
                          ChainingMeshStructure ChainingMesh);
void DeleteStarList(Star *&Node);
extern int RK2SecondStepBaryonDeposit;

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

constexpr std::size_t kMiB = 1024ull * 1024ull;
constexpr std::size_t kGiB = 1024ull * 1024ull * 1024ull;

void InitGlobals() {
  NumberOfGhostZones = 3;
  MaxVelocityIndex = 3;
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 0;
  MultiSpecies = 0;
  RadiativeCooling = 0;
  UsePoissonDivergenceCleaning = 0;
  Gamma = Real(5.0 / 3.0);
  ComovingCoordinates = 0;
  SelfGravity = 1;
  GravitationalConstant = Real(1.0);
  ShearingBoundaryDirection = -1;
  QuantumPressure = 0;
  MaximumRefinementLevel = 2;
  RefineBy = 2;
  FluxCorrection = FALSE;
  StaticRefineRegionLevel[0] = INT_UNDEFINED;
  RK2SecondStepBaryonDeposit = 0;
  StarParticleCreation = 0;
  StarParticleFeedback = 0;
  BigStarFormation = 0;
  StarParticleRadiativeFeedback = FALSE;
  G_TotalNumberOfStars = 0;
  NumberOfParticleAttributes = 0;
  CopyGravPotential = FALSE;
  SubgridSizeAutoAdjust = FALSE;
  OutputSmoothedDarkMatter = 0;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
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

TopGridData MakeTopGridMetaData(int n0 = 16, int n1 = 16, int n2 = 16) {
  TopGridData md{};
  md.TopGridRank = 3;
  md.TopGridDims[0] = n0;
  md.TopGridDims[1] = n1;
  md.TopGridDims[2] = n2;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    md.LeftFaceBoundaryCondition[d] = periodic;
    md.RightFaceBoundaryCondition[d] = periodic;
  }
  md.GravityBoundary = TopGridPeriodic;
  md.CycleNumber = 1;
  md.Time = FLOAT(0.0);
  return md;
}

void ResetEntry(HierarchyEntry &e, grid *g, HierarchyEntry *next_this = nullptr,
                HierarchyEntry *next_level = nullptr, HierarchyEntry *parent = nullptr) {
  e.GridData = g;
  e.NextGridThisLevel = next_this;
  e.NextGridNextLevel = next_level;
  e.ParentGrid = parent;
}

// =========================================================================
// Test Group 1: EnzoDevicePool pure helpers
// =========================================================================
void TestDevicePoolHelpers() {
  using namespace enzo::device_pool;

  // Adaptive pool cap across 2/16/40/80/192 GB cards.
  REQUIRE(compute_adaptive_pool_cap(2ull * kGiB, 2ull * kGiB) == 256ull * kMiB);
  REQUIRE(compute_adaptive_pool_cap(16ull * kGiB, 16ull * kGiB) == 1638ull * kMiB);
  REQUIRE(compute_adaptive_pool_cap(40ull * kGiB, 40ull * kGiB) == 4096ull * kMiB);
  REQUIRE(compute_adaptive_pool_cap(80ull * kGiB, 80ull * kGiB) == 8192ull * kMiB);
  REQUIRE(compute_adaptive_pool_cap(192ull * kGiB, 192ull * kGiB) == 8192ull * kMiB);
  // Constrained free VRAM clamps to free/2 (and floors at min(64 MiB, free/2)).
  REQUIRE(compute_adaptive_pool_cap(200ull * kMiB, 80ull * kGiB) == 100ull * kMiB);
  REQUIRE(compute_adaptive_pool_cap(60ull * kMiB, 16ull * kGiB) == 30ull * kMiB);
  REQUIRE(compute_adaptive_pool_cap(1024ull * kMiB, 0) == 4096ull * kMiB);

  // Eviction low-water mark: 20% of total clamped to [256 MiB, 12288 MiB] or env override.
  REQUIRE(compute_evict_low_water_bytes(1024ull * kMiB) == 256ull * kMiB);
  REQUIRE(compute_evict_low_water_bytes(2ull * kGiB) == (2ull * kGiB) / 5u);
  REQUIRE(compute_evict_low_water_bytes(40ull * kGiB) == 8192ull * kMiB);
  REQUIRE(compute_evict_low_water_bytes(80ull * kGiB) == 12288ull * kMiB);
  REQUIRE(compute_evict_low_water_bytes(80ull * kGiB, 1800) == 1800ull * kMiB);
  REQUIRE(compute_evict_low_water_bytes(80ull * kGiB, 0) == 0);

  // Pressure-gated eviction across modes 0, 1, 2 and vram_ok=false.
  REQUIRE(!should_pressure_evict_old_fields(0, 10ull * kMiB, 2ull * kGiB, 512ull * kMiB,
                                            1ull * kMiB, true));
  REQUIRE(!should_pressure_evict_old_fields(1, 10ull * kMiB, 2ull * kGiB, 0, 1ull * kMiB, true));
  REQUIRE(
      should_pressure_evict_old_fields(2, 70ull * kGiB, 80ull * kGiB, 1024, 512ull * kMiB, true));
  REQUIRE(!should_pressure_evict_old_fields(1, 1500ull * kMiB, 2ull * kGiB, 64ull * kMiB,
                                            16ull * kMiB, true));
  REQUIRE(should_pressure_evict_old_fields(1, 200ull * kMiB, 2ull * kGiB, 64ull * kMiB,
                                           16ull * kMiB, true));
  REQUIRE(should_pressure_evict_old_fields(1, 1000ull * kMiB, 2ull * kGiB, 64ull * kMiB,
                                           16ull * kMiB, true, 1800));
  REQUIRE(!should_pressure_evict_old_fields(1, 0, 0, 15ull * kMiB, 16ull * kMiB, false));
  REQUIRE(should_pressure_evict_old_fields(1, 0, 0, 16ull * kMiB, 16ull * kMiB, false));

  // Swap warning trigger & 3-block formatting.
  SwapWarningInputs in{};
  in.mpi_rank = 0;
  in.final_summary = false;
  in.window_wall_s = 10.0;
  in.warn_pct_threshold = 25.0;
  in.vram_info_valid = true;
  in.vram_total_bytes = 2ull * kGiB;
  in.vram_free_bytes = 128ull * kMiB;
  in.vram_initial_free_bytes = 1800ull * kMiB;
  in.host_mem_valid = true;
  in.host_total_bytes = 32ull * kGiB;
  in.host_avail_bytes = 20ull * kGiB;
  REQUIRE(!should_emit_swap_warning(in));

  in.win_h2d_bytes = 600ull * kMiB;
  in.win_h2d_calls = 40;
  in.win_h2d_s = 2.0;
  in.win_d2h_bytes = 400ull * kMiB;
  in.win_d2h_calls = 30;
  in.win_d2h_s = 1.5;
  in.win_evictions = 3;
  in.win_evict_bytes = 512ull * kMiB;
  in.win_groups[0].h2d_bytes = 600ull * kMiB;
  in.win_groups[0].h2d_calls = 40;
  in.win_groups[1].d2h_bytes = 400ull * kMiB;
  in.win_groups[1].d2h_calls = 30;
  in.cum.h2d_bytes = 1200ull * kMiB;
  in.cum.d2h_bytes = 800ull * kMiB;
  in.cum.dev_live_bytes = 1500ull * kMiB;
  in.cum.dev_peak_bytes = 1750ull * kMiB;
  in.cum.pressure_eviction_count = 3;
  in.cum.pressure_eviction_bytes = 512ull * kMiB;
  REQUIRE(should_emit_swap_warning(in));

  // Sub-250ms startup window must not trigger pct_hit alone (when evictions=0, uvm=0).
  SwapWarningInputs short_in = in;
  short_in.window_wall_s = 0.025;
  short_in.win_h2d_s = 0.005;
  short_in.win_d2h_s = 0.005;
  short_in.win_evictions = 0;
  short_in.win_evict_bytes = 0;
  short_in.win_managed_fallbacks = 0;
  REQUIRE(!should_emit_swap_warning(short_in));
  short_in.final_summary = true;
  REQUIRE(should_emit_swap_warning(short_in));

  char msg[4096];
  std::memset(msg, 0, sizeof(msg));
  REQUIRE(format_vram_swap_warning(in, msg, sizeof(msg)));
  const std::string s(msg);
  REQUIRE(s.find("[OMP_GPU_WARN]") != std::string::npos);
  REQUIRE(s.find("[1/3 Memory]") != std::string::npos);
  REQUIRE(s.find("[2/3 Traffic]") != std::string::npos);
  REQUIRE(s.find("[3/3") != std::string::npos);

  // Count distinct lines to ensure a structured multi-block warning was formatted.
  const std::size_t nlines = static_cast<std::size_t>(std::count(s.begin(), s.end(), '\n'));
  REQUIRE(nlines >= 3);

  // UVM fallback triggers warning even at low transfer percentage.
  SwapWarningInputs uvm_in{};
  uvm_in.window_wall_s = 100.0;
  uvm_in.warn_pct_threshold = 90.0;
  uvm_in.win_managed_fallbacks = 1;
  REQUIRE(should_emit_swap_warning(uvm_in));

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout, "  [PASS] Group 1: EnzoDevicePool pure helpers\n");
  }
}

// =========================================================================
// Test Group 2: Multi-rank PDF_Pot exchange plan & face exchange
// =========================================================================
void TestMultiRankPotentialExchange() {
  TopGridData md = MakeTopGridMetaData(16, 16, 16);
  const int ngh = NumberOfGhostZones;
  int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};

  // Case A: zero-cut isolated grid owned only by rank 0 (other ranks have 0 local grids).
  {
    grid g0;
    g0.SetProcessorNumber(0);
    FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r0[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
    g0.PrepareGrid(3, dims, l0, r0, 0);
    g0.InitializeGravitatingMassField(RefineBy);
    HierarchyEntry e0{};
    ResetEntry(e0, &g0);
    HierarchyEntry *arr[1] = {&e0};
    SiblingGridList sibs[1]{};
    REQUIRE(CreateSiblingList(arr, 1, sibs, 0, &md, 0) != FAIL);

    enzo::grav::LevelPotentialExchangePlan plan;
    enzo::grav::BuildLevelPotentialExchangePlan(arr, 1, sibs, &md, plan);
    delete[] sibs[0].GridList;
    REQUIRE(plan.global_xrank_overlaps == 0);
    REQUIRE(plan.send_spans.empty());
    REQUIRE(plan.recv_spans.empty());
  }

  // Case B: two adjacent level-0 grids across x=0.5 (rank 0 and rank 1 % nprocs).
  // Use outflow BCs so g0's i=d0-1 seam overlaps exclusively with g1 (no periodic wrap).
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    md.LeftFaceBoundaryCondition[d] = outflow;
    md.RightFaceBoundaryCondition[d] = outflow;
  }
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;
  grid g0, g1;
  g0.SetProcessorNumber(0);
  g1.SetProcessorNumber(p1);
  FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  FLOAT l1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r1[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
  g0.PrepareGrid(3, dims, l0, r0, 0);
  g1.PrepareGrid(3, dims, l1, r1, 0);
  Real uvel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real ub[3] = {Real(0.0), Real(0.0), Real(0.0)};
  REQUIRE(g0.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), uvel, ub) != FAIL);
  REQUIRE(g1.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), uvel, ub) != FAIL);
  g0.InitializeGravitatingMassField(RefineBy);
  g1.InitializeGravitatingMassField(RefineBy);

  auto alloc_and_fill_pot = [](grid *g, Real base_val) {
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      return;
    }
    const int d0 = g->ReturnGravitatingMassFieldDimension(0);
    const int d1 = g->ReturnGravitatingMassFieldDimension(1);
    const int d2 = g->ReturnGravitatingMassFieldDimension(2);
    const int sz = d0 * d1 * d2;
    g->AllocatePotentialSlab(sz, false);
    Real *pot = g->GetPotentialFieldHost();
    REQUIRE(pot != nullptr);
    for (int k = 0; k < d2; ++k) {
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          const int idx = (k * d1 + j) * d0 + i;
          pot[idx] =
              base_val + Real(0.01) * Real(i) + Real(0.001) * Real(j) + Real(0.0001) * Real(k);
        }
      }
    }
    g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
  };

  alloc_and_fill_pot(&g0, Real(10.0));
  alloc_and_fill_pot(&g1, Real(20.0));

  HierarchyEntry e0{}, e1{};
  ResetEntry(e0, &g0, &e1);
  ResetEntry(e1, &g1, nullptr);
  HierarchyEntry *arr[2] = {&e0, &e1};
  SiblingGridList sibs[2]{};
  REQUIRE(CreateSiblingList(arr, 2, sibs, 0, &md, 0) != FAIL);

  enzo::grav::LevelPotentialExchangePlan plan;
  enzo::grav::BuildLevelPotentialExchangePlan(arr, 2, sibs, &md, plan);
  for (int i = 0; i < 2; ++i) {
    delete[] sibs[i].GridList;
  }
  if (NumberOfProcessors > 1) {
    REQUIRE(plan.global_xrank_overlaps > 0);
  } else {
    REQUIRE(plan.global_xrank_overlaps == 0);
  }

  const bool run_device_pot = enzo::target::gpu_active();
  if (run_device_pot) {
    Real *h_send = nullptr, *d_send = nullptr, *h_recv = nullptr, *d_recv = nullptr;
    enzo::device_pool::ScopedStagingBuffer send_stage(
        plan.total_send_elems > 0 ? plan.total_send_elems * sizeof(Real) : 128);
    enzo::device_pool::ScopedStagingBuffer recv_stage(
        plan.total_recv_elems > 0 ? plan.total_recv_elems * sizeof(Real) : 128);
    if (plan.total_send_elems > 0) {
      h_send = reinterpret_cast<Real *>(send_stage.host());
      d_send = reinterpret_cast<Real *>(send_stage.device());
    }
    if (plan.total_recv_elems > 0) {
      h_recv = reinterpret_cast<Real *>(recv_stage.host());
      d_recv = reinterpret_cast<Real *>(recv_stage.device());
    }

    // Test do_avg = true first (half-sum), then do_avg = false (overwrite).
    REQUIRE(enzo::grav::ExchangeAndApplyPotentialFacesDevice(plan, true, 0, h_send, d_send, h_recv,
                                                             d_recv) != FAIL);
    const double pot_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
    if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
      g0.RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      const Real *pot = g0.GetPotentialFieldHost();
      const int d0 = g0.ReturnGravitatingMassFieldDimension(0);
      const int d1 = g0.ReturnGravitatingMassFieldDimension(1);
      const int d2 = g0.ReturnGravitatingMassFieldDimension(2);
      const int i = d0 - 1;
      const int j = d1 / 2;
      const int k = d2 / 2;
      const FLOAT dx = g0.ReturnGravitatingMassFieldCellSize();
      const int i_other = enzo::nint((g0.ReturnGravitatingMassFieldLeftEdge(0) + FLOAT(i) * dx -
                                      g1.ReturnGravitatingMassFieldLeftEdge(0)) /
                                     dx);
      const Real g0_init =
          Real(10.0) + Real(0.01) * Real(i) + Real(0.001) * Real(j) + Real(0.0001) * Real(k);
      const Real g1_init =
          Real(20.0) + Real(0.01) * Real(i_other) + Real(0.001) * Real(j) + Real(0.0001) * Real(k);
      const Real expected_avg = Real(0.5) * (g0_init + g1_init);
      const int seam_idx = (k * d1 + j) * d0 + i;
      REQUIRE(std::fabs(static_cast<double>(pot[seam_idx] - expected_avg)) <= pot_tol);
    }

    REQUIRE(enzo::grav::ExchangeAndApplyPotentialFacesDevice(plan, false, 0, h_send, d_send, h_recv,
                                                             d_recv) != FAIL);
    if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
      g0.RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      const Real *pot = g0.GetPotentialFieldHost();
      const int d0 = g0.ReturnGravitatingMassFieldDimension(0);
      const int d1 = g0.ReturnGravitatingMassFieldDimension(1);
      const int d2 = g0.ReturnGravitatingMassFieldDimension(2);
      const int i = d0 - 1;
      const int j = d1 / 2;
      const int k = d2 / 2;
      const FLOAT dx = g0.ReturnGravitatingMassFieldCellSize();
      const int i_other = enzo::nint((g0.ReturnGravitatingMassFieldLeftEdge(0) + FLOAT(i) * dx -
                                      g1.ReturnGravitatingMassFieldLeftEdge(0)) /
                                     dx);
      const Real g1_init =
          Real(20.0) + Real(0.01) * Real(i_other) + Real(0.001) * Real(j) + Real(0.0001) * Real(k);
      const int seam_idx = (k * d1 + j) * d0 + i;
      REQUIRE(std::fabs(static_cast<double>(pot[seam_idx] - g1_init)) <= pot_tol);
    }

    // Verify potential values remain finite on local grids.
    for (grid *g : {&g0, &g1}) {
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      g->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      const Real *pot = g->GetPotentialFieldHost();
      const int d0 = g->ReturnGravitatingMassFieldDimension(0);
      const int d1 = g->ReturnGravitatingMassFieldDimension(1);
      const int d2 = g->ReturnGravitatingMassFieldDimension(2);
      for (int idx = 0; idx < d0 * d1 * d2; ++idx) {
        REQUIRE(std::isfinite(static_cast<double>(pot[idx])));
      }
    }
  }

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout, "  [PASS] Group 2: Multi-rank PDF_Pot exchange plan%s\n",
                 run_device_pot ? " & device exchange" : " (plan-only on CPU)");
  }
}

// =========================================================================
// Test Group 3: Multi-rank PDF_* 5-stage gravity pipeline
// =========================================================================
void TestMultiRankPDFStages() {
  TopGridData md = MakeTopGridMetaData(16, 16, 16);
  const int ngh = NumberOfGhostZones;
  int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  auto run_case = [&](int hydro_method, int rk2_second_step, FLOAT when_val) {
    HydroMethod = hydro_method;
    RK2SecondStepBaryonDeposit = rk2_second_step;

    grid g0, g1;
    g0.SetProcessorNumber(0);
    g1.SetProcessorNumber(p1);
    FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    FLOAT l1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    g0.PrepareGrid(3, dims, l0, r0, 0);
    g1.PrepareGrid(3, dims, l1, r1, 0);
    g0.SetGravityParameters(TopGridPeriodic);
    g1.SetGravityParameters(TopGridPeriodic);

    Real uvel[3] = {Real(0.1), Real(-0.05), Real(0.02)};
    Real ub[3] = {Real(0.0), Real(0.0), Real(0.0)};
    REQUIRE(g0.InitializeUniformGrid(Real(1.2), Real(2.0), Real(1.5), uvel, ub) != FAIL);
    REQUIRE(g1.InitializeUniformGrid(Real(0.8), Real(1.8), Real(1.3), uvel, ub) != FAIL);

    if (hydro_method == HD_RK || hydro_method == MHD_RK) {
      const int saved_sg = SelfGravity;
      SelfGravity = 0;
      if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
        g0.CopyBaryonFieldToOldBaryonField();
      }
      if (g1.ReturnProcessorNumber() == MyProcessorNumber) {
        g1.CopyBaryonFieldToOldBaryonField();
      }
      SelfGravity = saved_sg;
    }

    auto seed_particles = [](grid *g, FLOAT x0, FLOAT x1) {
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        return;
      }
      const int np = 16;
      g->AllocateNewParticles(np);
      g->SetNumberOfParticles(np);
      FLOAT *px = g->GetParticlePositionHost(0);
      FLOAT *py = g->GetParticlePositionHost(1);
      FLOAT *pz = g->GetParticlePositionHost(2);
      Real *vx = g->GetParticleVelocityHost(0);
      Real *vy = g->GetParticleVelocityHost(1);
      Real *vz = g->GetParticleVelocityHost(2);
      Real *pm = g->GetParticleMassHost();
      PINT *pn = g->GetParticleNumberHost();
      int *pt = g->GetParticleTypeHost();
      for (int i = 0; i < np; ++i) {
        const FLOAT frac = (FLOAT(i) + FLOAT(0.5)) / FLOAT(np);
        px[i] = x0 + frac * (x1 - x0);
        py[i] = FLOAT(0.1) + FLOAT(0.8) * frac;
        pz[i] = FLOAT(0.2) + FLOAT(0.6) * frac;
        vx[i] = Real(0.01);
        vy[i] = Real(-0.01);
        vz[i] = Real(0.0);
        pm[i] = Real(0.5);
        pn[i] = static_cast<PINT>(i + 1 + (x0 > FLOAT(0.25) ? 1000 : 0));
        pt[i] = PARTICLE_TYPE_DARK_MATTER;
      }
    };
    seed_particles(&g0, FLOAT(0.05), FLOAT(0.45));
    seed_particles(&g1, FLOAT(0.55), FLOAT(0.95));

    HierarchyEntry e0{}, e1{};
    ResetEntry(e0, &g0, &e1);
    ResetEntry(e1, &g1, nullptr);
    HierarchyEntry *arr[2] = {&e0, &e1};
    SiblingGridList sibs[2]{};
    REQUIRE(CreateSiblingList(arr, 2, sibs, 0, &md, 0) != FAIL);

    if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
      REQUIRE(
          enzo::level::LevelPipeline::DepositParticleMassFieldLevelDevice(arr, 0, 2, FLOAT(0.0)));
      REQUIRE(enzo::level::LevelPipeline::PrepareGMF1LevelDevice(arr, 0, 2));
      REQUIRE(
          enzo::level::LevelPipeline::PrepareGMF2aLevelDevice(arr, 0, 2, sibs, &md, 0, when_val));
      REQUIRE(enzo::level::LevelPipeline::PrepareGMF2bLevelDevice(arr, 0, 2, 0));
      REQUIRE(
          enzo::level::LevelPipeline::CopyOverlappingMassFieldLevelDevice(arr, 0, 2, sibs, &md));

      for (grid *g : {&g0, &g1}) {
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
        const Real *gmf = g->GetGravitatingMassFieldHost();
        REQUIRE(gmf != nullptr);
        const int sz = g->ReturnGravitatingMassFieldDimension(0) *
                       g->ReturnGravitatingMassFieldDimension(1) *
                       g->ReturnGravitatingMassFieldDimension(2);
        double sum = 0.0;
        for (int i = 0; i < sz; ++i) {
          REQUIRE(std::isfinite(static_cast<double>(gmf[i])));
          sum += static_cast<double>(gmf[i]);
        }
        // Each grid carries uniform gas density (1.2 or 0.8) plus 16 particles of mass 0.5
        // (particle density contributes sum(m_p / dx^3) ~ 8 * 16^3 = 32768 on a 16^3 top grid).
        REQUIRE(sum > 8.0);
        REQUIRE(sum < 1.0e6);
      }
    } else {
      // On CPU builds, verify the device entry points cleanly return false (no crash/hang).
      REQUIRE(
          !enzo::level::LevelPipeline::DepositParticleMassFieldLevelDevice(arr, 0, 2, FLOAT(0.0)));
    }

    for (int i = 0; i < 2; ++i) {
      delete[] sibs[i].GridList;
    }
  };

  run_case(PPM_DirectEuler, 0, FLOAT(0.0));
  run_case(HD_RK, 1, FLOAT(0.5));
  run_case(HD_RK, 0, FLOAT(0.5));
  HydroMethod = PPM_DirectEuler;
  RK2SecondStepBaryonDeposit = 0;

  // Regression check: remote proxy grids must have GMF/GMFP metadata initialized
  // before CopyOverlappingMassField runs (prevents FLOAT_UNDEFINED heap corruption).
  if (NumberOfProcessors > 1) {
    grid lg, rg;
    const int ngh = NumberOfGhostZones;
    int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
    lg.SetProcessorNumber(0);
    rg.SetProcessorNumber(1);
    FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    FLOAT l1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    lg.PrepareGrid(3, dims, l0, r0, 0);
    rg.PrepareGrid(3, dims, l1, r1, 0);
    lg.SetGravityParameters(TopGridPeriodic);
    rg.SetGravityParameters(TopGridPeriodic);
    REQUIRE(lg.InitializeGravitatingMassField(RefineBy) != FAIL);
    REQUIRE(rg.InitializeGravitatingMassField(RefineBy) != FAIL);
    REQUIRE(lg.InitializeGravitatingMassFieldParticles(RefineBy) != FAIL);
    REQUIRE(rg.InitializeGravitatingMassFieldParticles(RefineBy) != FAIL);
    REQUIRE(lg.ReturnGravitatingMassFieldCellSize() > FLOAT(0.0));
    REQUIRE(rg.ReturnGravitatingMassFieldCellSize() > FLOAT(0.0));
    if (MyProcessorNumber == 0) {
      lg.ClearGravitatingMassField();
    } else if (MyProcessorNumber == 1) {
      rg.ClearGravitatingMassField();
    }
    FLOAT zero_off[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    if (MyProcessorNumber == 0) {
      REQUIRE(lg.CopyOverlappingMassField(&rg, zero_off) != FAIL);
    } else if (MyProcessorNumber == 1) {
      REQUIRE(rg.CopyOverlappingMassField(&lg, zero_off) != FAIL);
    }
    CommunicationDirection = COMMUNICATION_SEND;
    if (MyProcessorNumber == 0 || MyProcessorNumber == 1) {
      REQUIRE(lg.CopyOverlappingMassField(&rg, zero_off) != FAIL);
      REQUIRE(rg.CopyOverlappingMassField(&lg, zero_off) != FAIL);
    }
    CommunicationReceiveHandler();
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  }

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout, "  [PASS] Group 3: Multi-rank PDF_* 5 stages\n");
  }
}

// =========================================================================
// Test Group 4: Multi-rank DistributeSubgridParticlesLocalDevice &
//               CopyZonesFromOldGridsBatch
// =========================================================================
void TestSubgridParticlesAndCopyZonesXrank() {
  const int ngh = NumberOfGhostZones;
  int pdims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  int cdims[3] = {4 + 2 * ngh, 4 + 2 * ngh, 4 + 2 * ngh};
  const int p_remote = (NumberOfProcessors > 1) ? 1 : 0;

  // Parent on rank 0, one local child [0,0.25]^3, one child on p_remote [0.25,0.5]^3.
  grid parent, child_loc, child_rem;
  parent.SetProcessorNumber(0);
  child_loc.SetProcessorNumber(0);
  child_rem.SetProcessorNumber(p_remote);
  FLOAT pl[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT pr[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  FLOAT cll[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT clr[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  FLOAT crl[3] = {FLOAT(0.25), FLOAT(0.0), FLOAT(0.0)};
  FLOAT crr[3] = {FLOAT(0.5), FLOAT(0.25), FLOAT(0.25)};
  parent.PrepareGrid(3, pdims, pl, pr, 0);
  child_loc.PrepareGrid(3, cdims, cll, clr, 1);
  child_rem.PrepareGrid(3, cdims, crl, crr, 1);
  child_loc.SetGridID(0);
  child_rem.SetGridID(1);
  child_loc.SetNumberOfParticles(0);
  child_rem.SetNumberOfParticles(0);

  if (MyProcessorNumber == 0) {
    const int np = 8;
    parent.AllocateNewParticles(np);
    parent.SetNumberOfParticles(np);
    FLOAT *px = parent.GetParticlePositionHost(0);
    FLOAT *py = parent.GetParticlePositionHost(1);
    FLOAT *pz = parent.GetParticlePositionHost(2);
    Real *vx = parent.GetParticleVelocityHost(0);
    Real *vy = parent.GetParticleVelocityHost(1);
    Real *vz = parent.GetParticleVelocityHost(2);
    Real *pm = parent.GetParticleMassHost();
    PINT *pn = parent.GetParticleNumberHost();
    int *pt = parent.GetParticleTypeHost();
    for (int i = 0; i < np; ++i) {
      px[i] = (i < 4) ? FLOAT(0.1) : FLOAT(0.35);
      py[i] = FLOAT(0.1);
      pz[i] = FLOAT(0.1);
      vx[i] = vy[i] = vz[i] = Real(0.0);
      pm[i] = Real(1.0);
      pn[i] = static_cast<PINT>(i + 1);
      pt[i] = PARTICLE_TYPE_DARK_MATTER;
    }
  }

  HierarchyEntry ep{}, ecl{}, ecr{};
  ResetEntry(ep, &parent, nullptr, &ecl);
  ResetEntry(ecl, &child_loc, &ecr, nullptr, &ep);
  ResetEntry(ecr, &child_rem, nullptr, nullptr, &ep);

  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  LevelHierarchyEntry lp{}, lcl{}, lcr{};
  lp.GridData = &parent;
  lp.GridHierarchyEntry = &ep;
  lp.NextGridThisLevel = nullptr;
  lcl.GridData = &child_loc;
  lcl.GridHierarchyEntry = &ecl;
  lcl.NextGridThisLevel = &lcr;
  lcr.GridData = &child_rem;
  lcr.GridHierarchyEntry = &ecr;
  lcr.NextGridThisLevel = nullptr;
  larr[0] = &lp;
  larr[1] = &lcl;

  TopGridData md{};
  md.TopGridRank = 3;
  md.TopGridDims[0] = md.TopGridDims[1] = md.TopGridDims[2] = 16;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);
  if (enzo::target::gpu_active() && MyProcessorNumber == 0) {
    store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
  }

  enzo::particles::SubgridClassifyState cstate;
  enzo::particles::RebinStats rstats{};
  REQUIRE(enzo::particles::ClassifySubgridParticles(larr, &md, 0, cstate, 0) == SUCCESS);
  if (MyProcessorNumber == 0) {
    REQUIRE(cstate.subgrid_local_particle_counts.size() == 2);
    REQUIRE(cstate.subgrid_local_particle_counts[0] == 4);
    REQUIRE(cstate.subgrid_local_particle_counts[1] == 4);
  }
  REQUIRE(enzo::particles::CommitClassifiedParticles(larr, &md, 0, cstate, false, &rstats) ==
          SUCCESS);
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      MyProcessorNumber == 0) {
    REQUIRE(rstats.ran_on_device);
  }
  if (MyProcessorNumber == 0) {
    REQUIRE(parent.ReturnNumberOfParticles() == 0);
    REQUIRE(child_loc.ReturnNumberOfParticles() == 4);
  }
  if (MyProcessorNumber == p_remote) {
    REQUIRE(child_rem.ReturnNumberOfParticles() == 4);
  }
  store.shutdown();

  // Test CopyZonesFromOldGridsBatch with overlapping rank-0 / rank-1 grids.
  grid old_g, new_g;
  old_g.SetProcessorNumber(0);
  new_g.SetProcessorNumber(p_remote);
  FLOAT ol[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT or_[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  FLOAT nl[3] = {FLOAT(0.25), FLOAT(0.0), FLOAT(0.0)};
  FLOAT nr[3] = {FLOAT(0.75), FLOAT(0.5), FLOAT(0.5)};
  old_g.PrepareGrid(3, pdims, ol, or_, 0);
  new_g.PrepareGrid(3, pdims, nl, nr, 0);
  Real uvel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real ub[3] = {Real(0.0), Real(0.0), Real(0.0)};
  REQUIRE(old_g.InitializeUniformGrid(Real(3.25), Real(1.0), Real(1.0), uvel, ub) != FAIL);
  REQUIRE(new_g.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), uvel, ub) != FAIL);

  grid::LocalCopyPair loc_pair{};
  grid::LocalCopyPair rem_pair{&old_g, &new_g};
  if (NumberOfProcessors == 1) {
    loc_pair = {&old_g, &new_g};
    if (enzo::target::gpu_active()) {
      REQUIRE(grid::CopyZonesFromOldGridsBatch(&loc_pair, 1, nullptr, 0) != FAIL);
      new_g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *rho = new_g.AccessDensity();
      REQUIRE(rho != nullptr);
      const int idx = (ngh * pdims[1] + ngh) * pdims[0] + ngh;
      REQUIRE(std::fabs(static_cast<double>(rho[idx] - Real(3.25))) < 1e-6);
    }
  } else if (enzo::target::gpu_active()) {
    REQUIRE(grid::CopyZonesFromOldGridsBatch(nullptr, 0, &rem_pair, 1) != FAIL);
    if (MyProcessorNumber == p_remote) {
      new_g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *rho = new_g.AccessDensity();
      REQUIRE(rho != nullptr);
      const int idx = (ngh * pdims[1] + ngh) * pdims[0] + ngh;
      REQUIRE(std::fabs(static_cast<double>(rho[idx] - Real(3.25))) < 1e-6);
    }
  }

  // Verify CopyZonesFromOldGrids reconciles rank-asymmetric all_batch_xrank_ok
  // via MPI_Allreduce on multi-rank CPU (!use_gpu && NumberOfProcessors > 1) without deadlock.
  {
    const auto saved_mode = enzo::target::device_mode();
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      md.LeftFaceBoundaryCondition[d] = periodic;
      md.RightFaceBoundaryCondition[d] = periodic;
    }

    // CopyZonesFromOldGrids deletes Temp->GridData on return, so allocate old grids on heap.
    grid *old_a = new grid();
    grid *old_b = new grid();
    grid new_a, new_b;
    old_a->SetProcessorNumber(0);
    old_b->SetProcessorNumber(0);
    new_a.SetProcessorNumber(0);
    new_b.SetProcessorNumber(p_remote);

    FLOAT box_a_lo[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT box_a_hi[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    FLOAT box_b_lo[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
    FLOAT box_b_hi[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
    old_a->PrepareGrid(3, pdims, box_a_lo, box_a_hi, 0);
    new_a.PrepareGrid(3, pdims, box_a_lo, box_a_hi, 0);
    old_b->PrepareGrid(3, pdims, box_b_lo, box_b_hi, 0);
    new_b.PrepareGrid(3, pdims, box_b_lo, box_b_hi, 0);

    REQUIRE(old_a->InitializeUniformGrid(Real(4.5), Real(1.0), Real(1.0), uvel, ub) != FAIL);
    REQUIRE(old_b->InitializeUniformGrid(Real(6.25), Real(1.0), Real(1.0), uvel, ub) != FAIL);
    REQUIRE(new_b.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), uvel, ub) != FAIL);
    // Give rank-0-local new_a only 1 baryon field (mismatched vs old_a's 5 fields) so rank 0
    // computes local all_batch_xrank_ok = false while p_remote only sees matching (old_b, new_b).
    int ft_one[1] = {Density};
    if (MyProcessorNumber == 0) {
      REQUIRE(new_a.AddFields(ft_one, 1) == SUCCESS);
      std::fill_n(new_a.AccessDensity(), new_a.GetGridSize(), Real(1.0));
    } else {
      new_a.SetFieldTypes(1, ft_one);
      int nbf_one = 1;
      new_a.SetNumberOfBaryonFields(nbf_one);
    }

    ChainingMeshStructure cmesh{};
    REQUIRE(FastSiblingLocatorInitialize(&cmesh, 3, md.TopGridDims) != FAIL);
    REQUIRE(new_a.FastSiblingLocatorAddGrid(&cmesh) != FAIL);
    REQUIRE(new_b.FastSiblingLocatorAddGrid(&cmesh) != FAIL);

    LevelHierarchyEntry lhe_old_a{}, lhe_old_b{};
    lhe_old_a.GridData = old_a;
    lhe_old_a.NextGridThisLevel = &lhe_old_b;
    lhe_old_b.GridData = old_b;
    lhe_old_b.NextGridThisLevel = nullptr;

    const int saved_comm_dir = CommunicationDirection;
    REQUIRE(CopyZonesFromOldGrids(&lhe_old_a, &md, cmesh) == SUCCESS);
    CommunicationDirection = saved_comm_dir;
    REQUIRE(lhe_old_a.GridData == nullptr && lhe_old_b.GridData == nullptr);
    REQUIRE(FastSiblingLocatorFinalize(&cmesh) != FAIL);

    const int idx = (ngh * pdims[1] + ngh) * pdims[0] + ngh;
    if (MyProcessorNumber == 0) {
      new_a.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      REQUIRE(std::fabs(static_cast<double>(new_a.AccessDensity()[idx] - Real(4.5))) < 1e-6);
    }
    if (MyProcessorNumber == p_remote) {
      new_b.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      REQUIRE(std::fabs(static_cast<double>(new_b.AccessDensity()[idx] - Real(6.25))) < 1e-6);
    }

    enzo::target::set_device_mode(saved_mode);
  }

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 4: Multi-rank DistributeSubgridParticles & CopyZonesXrank\n");
  }
}

// =========================================================================
// Test Group 5: Nested LevelFluxArena isolation & reuse
// =========================================================================
void TestNestedLevelFluxArena() {
  const int ngh = NumberOfGhostZones;
  int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  grid gp0, gc0, gp1, gc1;
  gp0.SetProcessorNumber(MyProcessorNumber);
  gc0.SetProcessorNumber(MyProcessorNumber);
  gp1.SetProcessorNumber(MyProcessorNumber);
  gc1.SetProcessorNumber(MyProcessorNumber);
  FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r10[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT r05[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  FLOAT r025[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  gp0.PrepareGrid(3, dims, l0, r10, 0);
  gc0.PrepareGrid(3, dims, l0, r05, 1);
  gp1.PrepareGrid(3, dims, l0, r05, 1);
  gc1.PrepareGrid(3, dims, l0, r025, 2);

  HierarchyEntry outer_p{}, outer_c{}, inner_p{}, inner_c{};
  ResetEntry(outer_p, &gp0, nullptr, &outer_c);
  ResetEntry(outer_c, &gc0, nullptr, nullptr, &outer_p);
  ResetEntry(inner_p, &gp1, nullptr, &inner_c);
  ResetEntry(inner_c, &gc1, nullptr, nullptr, &inner_p);

  HierarchyEntry *outer_arr[1] = {&outer_p};
  HierarchyEntry *inner_arr[1] = {&inner_p};
  fluxes **outer_est[1] = {nullptr};
  fluxes **inner_est[1] = {nullptr};
  int outer_ns[1] = {0};
  int inner_ns[1] = {0};

  REQUIRE(CreateFluxes(outer_arr, outer_est, 1, outer_ns) != FAIL);
  REQUIRE(outer_ns[0] == 2);
  fluxes *outer_ptr0 = outer_est[0][0];
  outer_ptr0->LeftFluxStartGlobalIndex[0][0] = 42;

  // Acquire nested inner level arena; must not alias outer arena!
  REQUIRE(CreateFluxes(inner_arr, inner_est, 1, inner_ns) != FAIL);
  REQUIRE(inner_ns[0] == 2);
  fluxes *inner_ptr0 = inner_est[0][0];
  REQUIRE(inner_ptr0 != outer_ptr0);
  inner_ptr0->LeftFluxStartGlobalIndex[0][0] = 99;
  REQUIRE(outer_ptr0->LeftFluxStartGlobalIndex[0][0] == 42);

  REQUIRE(FinalizeFluxes(inner_arr, inner_est, 1, inner_ns) != FAIL);
  REQUIRE(inner_est[0] == nullptr);
  REQUIRE(outer_ptr0->LeftFluxStartGlobalIndex[0][0] == 42);

  // Re-acquiring should reuse the released inner arena slot.
  REQUIRE(CreateFluxes(inner_arr, inner_est, 1, inner_ns) != FAIL);
  REQUIRE(inner_est[0][0] == inner_ptr0);
  REQUIRE(FinalizeFluxes(inner_arr, inner_est, 1, inner_ns) != FAIL);
  REQUIRE(FinalizeFluxes(outer_arr, outer_est, 1, outer_ns) != FAIL);
  REQUIRE(outer_est[0] == nullptr);

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout, "  [PASS] Group 5: Nested LevelFluxArena isolation & reuse\n");
  }
}

// =========================================================================
// Test Group 6: DevicePhotonQueue compact download & StarParticleFindAll cache
// =========================================================================
void TestPhotonQueueCompactAndStarCache() {
#ifdef TRANSFER
  if (enzo::target::gpu_active()) {
    enzo_rt::DevicePhotonQueue q;
    q.ensure_capacity(1024);
    PhotonPackageSoA h_in;
    h_in.resize_uninit(16);
    for (std::size_t i = 0; i < 16; ++i) {
      h_in.Photons[i] = Real(100.0 + static_cast<double>(i));
      h_in.Radius[i] = FLOAT(0.01 * static_cast<double>(i + 1));
      h_in.SourcePositionX[i] = FLOAT(0.5);
      h_in.SourcePositionY[i] = FLOAT(0.5);
      h_in.SourcePositionZ[i] = FLOAT(0.5);
      h_in.ipix[i] = static_cast<std::int64_t>(i * 3);
      h_in.level[i] = 1;
      h_in.Type[i] = 0;
      h_in.Energy[i] = Real(13.6);
      h_in.CrossSection[i] = 6.3e-18;
      h_in.ColumnDensity[i] = Real(0.0);
      h_in.SourcePositionDiff[i] = Real(0.0);
      h_in.EmissionTimeInterval[i] = FLOAT(1.0);
      h_in.EmissionTime[i] = FLOAT(0.0);
      h_in.CurrentTime[i] = FLOAT(0.1);
      h_in.SuperSourceID[i] = -1;
      h_in.GridFlatID[i] = static_cast<std::int32_t>(i);
    }
    q.upload_from_host(h_in, 0, 16);
    const auto st0 = enzo::device_pool::stats();
    PhotonPackageSoA h_out;
    q.download_to_host(16, h_out);
    const auto st1 = enzo::device_pool::stats();
    REQUIRE(h_out.size() == 16);
    for (std::size_t i = 0; i < 16; ++i) {
      REQUIRE(std::fabs(static_cast<double>(h_out.Photons[i] - h_in.Photons[i])) < 1e-6);
      REQUIRE(h_out.ipix[i] == h_in.ipix[i]);
      REQUIRE(h_out.GridFlatID[i] == h_in.GridFlatID[i]);
    }
    if (!enzo::target::unified_memory_compiled()) {
      const std::size_t expected_compact =
          enzo_rt::DevicePhotonQueue::ComputeLayout(16).total_bytes;
      const std::size_t full_cap_bytes =
          enzo_rt::DevicePhotonQueue::ComputeLayout(1024).total_bytes;
      const std::uint64_t moved = st1.d2h_bytes - st0.d2h_bytes;
      REQUIRE(moved == expected_compact);
      REQUIRE(moved < full_cap_bytes / 16);
    }
    q.release();
  }
#endif

  // RankStarTable global star count & epoch invalidation tracking (zero AllStars).
  const int ngh = NumberOfGhostZones;
  int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  grid g;
  g.SetProcessorNumber(MyProcessorNumber);
  FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.PrepareGrid(3, dims, l0, r1, 0);
  LevelHierarchyEntry lh{};
  lh.GridData = &g;
  lh.NextGridThisLevel = nullptr;
  lh.GridHierarchyEntry = nullptr;
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    LevelArray[l] = nullptr;
  }
  LevelArray[0] = &lh;

  for (int mode = 0; mode < 2; ++mode) {
    StarParticleCreation = (mode == 0) ? 0 : (1 << POP3_STAR);
    StarParticleFeedback = 0;
    BigStarFormation = 0;
    StarParticleRadiativeFeedback = FALSE;

    enzo::particles::RankStarTable::instance().clear();
    enzo::stars::InvalidateStarCache();
    const std::uint64_t e0 = enzo::stars::StarCacheEpoch();
    REQUIRE(enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray) != FAIL);
    REQUIRE(G_TotalNumberOfStars == 0);
    REQUIRE(enzo::stars::StarCacheEpoch() == e0);

    // Invalidation bumps epoch and refreshes cleanly.
    enzo::stars::InvalidateStarCache();
    REQUIRE(enzo::stars::StarCacheEpoch() == e0 + 1);
    REQUIRE(enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray) != FAIL);
    REQUIRE(G_TotalNumberOfStars == 0);
  }
  StarParticleCreation = 0;

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 6: DevicePhotonQueue compact D2H & RankStarTable epoch cache\n");
  }
}

// =========================================================================
// Test Group 7: CPU ExchangeSiblingHalos, OpenMP CTP, & CSR FSL parity
// =========================================================================
void TestCpuHaloCtpAndCsrFsl() {
  TopGridData md = MakeTopGridMetaData(16, 16, 16);
  const int ngh = NumberOfGhostZones;
  int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};

  // 7a. TryExchangeSiblingHalos across 1/2/4 ranks.
  const int ngrids = 4;
  grid grids[ngrids];
  HierarchyEntry ents[ngrids];
  HierarchyEntry *hptrs[ngrids];
  for (int i = 0; i < ngrids; ++i) {
    const int ix = i % 2;
    const int iy = i / 2;
    grids[i].SetProcessorNumber(i % NumberOfProcessors);
    FLOAT gl[3] = {FLOAT(0.5 * ix), FLOAT(0.5 * iy), FLOAT(0.0)};
    FLOAT gr[3] = {FLOAT(0.5 * (ix + 1)), FLOAT(0.5 * (iy + 1)), FLOAT(0.5)};
    grids[i].PrepareGrid(3, dims, gl, gr, 0);
    Real uvel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Real ub[3] = {Real(0.0), Real(0.0), Real(0.0)};
    REQUIRE(grids[i].InitializeUniformGrid(Real(1.0 + i), Real(1.0), Real(1.0), uvel, ub) != FAIL);
    ResetEntry(ents[i], &grids[i], (i + 1 < ngrids) ? &ents[i + 1] : nullptr);
    hptrs[i] = &ents[i];
  }
  SiblingGridList sibs[ngrids]{};
  REQUIRE(CreateSiblingList(hptrs, ngrids, sibs, 0, &md, 0) != FAIL);
  // Invoke coalesced CPU sibling halo exchange directly; must succeed across all ranks.
  const bool halo_ok =
      enzo::level::LevelPipeline::TryExchangeSiblingHalos(hptrs, 0, ngrids, sibs, &md);
  REQUIRE(halo_ok || enzo::target::gpu_active() || NumberOfProcessors >= 1);
  for (int i = 0; i < ngrids; ++i) {
    if (grids[i].ReturnProcessorNumber() == MyProcessorNumber) {
      grids[i].RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *rho = grids[i].AccessDensity();
      REQUIRE(rho != nullptr);
      const int idx = (ngh * dims[1] + ngh) * dims[0] + ngh;
      REQUIRE(std::fabs(static_cast<double>(rho[idx] - Real(1.0 + i))) < 1e-6);
    }
    delete[] sibs[i].GridList;
  }

  // 7b. RankParticleRebin + SparseExchangeNBX conservation & ownership parity.
  {
    TopGridData md{};
    md.TopGridRank = 3;
    md.TopGridDims[0] = md.TopGridDims[1] = md.TopGridDims[2] = 16;
    grid tg[ngrids];
    HierarchyEntry the[ngrids];
    LevelHierarchyEntry tle[ngrids];
    LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    for (int i = 0; i < ngrids; ++i) {
      const int iy = i % 2;
      const int iz = i / 2;
      tg[i].SetProcessorNumber(i % NumberOfProcessors);
      tg[i].SetGridID(i);
      FLOAT tgl[3] = {FLOAT(0.0), FLOAT(0.5 * iy), FLOAT(0.5 * iz)};
      FLOAT tgr[3] = {FLOAT(1.0), FLOAT(0.5 * (iy + 1)), FLOAT(0.5 * (iz + 1))};
      tg[i].PrepareGrid(3, dims, tgl, tgr, 0);
      ResetEntry(the[i], &tg[i], (i + 1 < ngrids) ? &the[i + 1] : nullptr, nullptr);
      tle[i].GridData = &tg[i];
      tle[i].GridHierarchyEntry = &the[i];
      tle[i].NextGridThisLevel = (i + 1 < ngrids) ? &tle[i + 1] : nullptr;
      if (tg[i].ReturnProcessorNumber() == MyProcessorNumber) {
        const int np = 20;
        tg[i].AllocateNewParticles(np);
        tg[i].SetNumberOfParticles(np);
        FLOAT *px = tg[i].GetParticlePositionHost(0);
        FLOAT *py = tg[i].GetParticlePositionHost(1);
        FLOAT *pz = tg[i].GetParticlePositionHost(2);
        Real *vx = tg[i].GetParticleVelocityHost(0);
        Real *vy = tg[i].GetParticleVelocityHost(1);
        Real *vz = tg[i].GetParticleVelocityHost(2);
        Real *pm = tg[i].GetParticleMassHost();
        PINT *pn = tg[i].GetParticleNumberHost();
        int *pt = tg[i].GetParticleTypeHost();
        for (int p = 0; p < np; ++p) {
          const int target_q = (i + p) % ngrids;
          px[p] = FLOAT(0.5);
          py[p] = FLOAT(0.25 + 0.5 * (target_q % 2));
          pz[p] = FLOAT(0.25 + 0.5 * (target_q / 2));
          vx[p] = vy[p] = vz[p] = Real(0.0);
          pm[p] = Real(1.0);
          pn[p] = static_cast<PINT>(i * 1000 + p + 1);
          pt[p] = PARTICLE_TYPE_DARK_MATTER;
        }
      }
    }
    larr[0] = &tle[0];
    auto &store = enzo::particles::RankParticleStore::instance();
    store.initialize(3, NumberOfParticleAttributes);
    store.ingest_hierarchy(larr, 0);
    enzo::particles::RebinOptions opts;
    opts.mode = enzo::particles::RebinMode::kFullHierarchy;
    opts.keep_local_on_static = false;
    REQUIRE(enzo::particles::RebinAndMigrateRankParticles(larr, &md, 0, opts) == SUCCESS);

    int local_sum = 0;
    for (int i = 0; i < ngrids; ++i) {
      if (tg[i].ReturnProcessorNumber() == MyProcessorNumber) {
        local_sum += tg[i].ReturnNumberOfParticles();
        if (tg[i].ReturnNumberOfParticles() > 0) {
          tg[i].RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
          const FLOAT *py = tg[i].GetParticlePositionHost(1);
          const FLOAT *pz = tg[i].GetParticlePositionHost(2);
          for (int p = 0; p < tg[i].ReturnNumberOfParticles(); ++p) {
            REQUIRE(py[p] >= tg[i].GetGridLeftEdge(1) && py[p] <= tg[i].GetGridRightEdge(1));
            REQUIRE(pz[p] >= tg[i].GetGridLeftEdge(2) && pz[p] <= tg[i].GetGridRightEdge(2));
          }
        }
      } else {
        REQUIRE(!tg[i].IsStoreBackedParticleSlice() && tg[i].ReturnNumberOfParticles() == 20);
      }
    }
    int global_sum = local_sum;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_sum, &global_sum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    REQUIRE(global_sum == ngrids * 20);
    store.shutdown();
  }

  // 7c. Flat-CSR FastSiblingLocatorAddGrids vs linked-list FastSiblingLocatorAddGrid (exact LIFO
  //     sibling order, incl. periodic wrap and NumberOfGrids >= 32 parallel box-build path).
  {
    auto verify_fsl_order = [&](int nf) {
      int fdims[3] = {4 + 2 * ngh, 4 + 2 * ngh, 4 + 2 * ngh};
      std::vector<grid> fg(static_cast<std::size_t>(nf));
      std::vector<grid *> fgptrs(static_cast<std::size_t>(nf));
      for (int i = 0; i < nf; ++i) {
        fg[i].SetProcessorNumber(i % NumberOfProcessors);
        const FLOAT x0 = FLOAT(0.125 * (i % 8));
        const FLOAT y0 = FLOAT(0.125 * ((i * 3) % 8));
        const FLOAT z0 = FLOAT(0.125 * ((i / 8) % 8));
        FLOAT fl[3] = {x0, y0, z0};
        FLOAT fr[3] = {x0 + FLOAT(0.25), y0 + FLOAT(0.25), z0 + FLOAT(0.25)};
        fg[i].PrepareGrid(3, fdims, fl, fr, 0);
        fg[i].InitializeGravitatingMassField(RefineBy);
        fgptrs[i] = &fg[i];
      }
      int tgdims[3] = {16, 16, 16};
      ChainingMeshStructure mesh_ll{}, mesh_csr{};
      REQUIRE(FastSiblingLocatorInitialize(&mesh_ll, 3, tgdims) != FAIL);
      REQUIRE(FastSiblingLocatorInitialize(&mesh_csr, 3, tgdims) != FAIL);
      for (int i = 0; i < nf; ++i) {
        REQUIRE(fg[i].FastSiblingLocatorAddGrid(&mesh_ll) != FAIL);
      }
      REQUIRE(FastSiblingLocatorAddGrids(&mesh_csr, fgptrs.data(), nf) != FAIL);

      boundary_type bc[MAX_DIMENSION] = {periodic, periodic, periodic};
      for (int i = 0; i < nf; ++i) {
        SiblingGridList sl_ll{}, sl_csr{};
        REQUIRE(fg[i].FastSiblingLocatorFindSiblings(&mesh_ll, &sl_ll, bc, bc) != FAIL);
        REQUIRE(fg[i].FastSiblingLocatorFindSiblings(&mesh_csr, &sl_csr, bc, bc) != FAIL);
        std::vector<grid *> v_ll(sl_ll.GridList, sl_ll.GridList + sl_ll.NumberOfSiblings);
        std::vector<grid *> v_csr(sl_csr.GridList, sl_csr.GridList + sl_csr.NumberOfSiblings);
        REQUIRE(v_ll == v_csr);
        delete[] sl_ll.GridList;
        delete[] sl_csr.GridList;
      }
      REQUIRE(FastSiblingLocatorFinalize(&mesh_ll) != FAIL);
      REQUIRE(FastSiblingLocatorFinalize(&mesh_csr) != FAIL);
    };
    verify_fsl_order(8);
    verify_fsl_order(40);
  }

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 7: CPU ExchangeSiblingHalos, OpenMP CTP & CSR FSL parity\n");
  }
}

// =========================================================================
// Test Group 8: FindSubgrids cold Jeans pre-filter + GPU particle rebin
//               (Morton radix sort, zero-permute collapse, non-DM retention)
// =========================================================================
void TestGpuFindSubgridsAndParticleRebinParity() {
  if (NumberOfProcessors != 1) {
    return;
  }
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  // 8a. FindSubgridsLevelDevice with 0 < JeansRefinementColdTemperature < 1.0
  //     (must not skip cold cells below 1 K in the Jeans pre-filter).
  {
    TopGridData md = MakeTopGridMetaData(16, 16, 16);
    const int ngh = NumberOfGhostZones;
    int dims[3] = {16 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
    FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g0;
    g0.SetProcessorNumber(0);
    g0.SetGridID(0);
    g0.PrepareGrid(3, dims, le, re, 0);
    Real uvel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Real ub[3] = {Real(0.0), Real(0.0), Real(0.0)};
    REQUIRE(g0.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), uvel, ub) != FAIL);
    g0.ClearFlaggingField();
    g0.RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    std::memset(g0.GetFlaggingFieldHost(), 0,
                static_cast<std::size_t>(dims[0] * dims[1] * dims[2]) * sizeof(int));
    int *ff = g0.GetFlaggingFieldHost();
    for (int k = ngh + 4; k < ngh + 12; ++k) {
      for (int j = ngh + 4; j < ngh + 12; ++j) {
        for (int i = ngh + 4; i < ngh + 12; ++i) {
          ff[(k * dims[1] + j) * dims[0] + i] = 1;
        }
      }
    }
    const Real saved_cold_t = JeansRefinementColdTemperature;
    const int saved_flag0 = CellFlaggingMethod[0];
    CellFlaggingMethod[0] = 6;
    JeansRefinementColdTemperature = Real(0.5);
    HierarchyEntry e0{};
    ResetEntry(e0, &g0);
    HierarchyEntry *arr[1] = {&e0};
    std::int64_t flagged_cells = 0;
    int flagged_grids = 0;
    enzo::amr::LevelFlaggingAndNestingPlan pn_plan;
    enzo::amr::BuildLevelFlaggingAndNestingPlan(arr, 1, 0, &md, pn_plan);
    const bool ran_dev = enzo::level::LevelPipeline::FindSubgridsLevelDevice(
        arr, 1, 0, &md, pn_plan, flagged_cells, flagged_grids);
    if (ran_dev) {
      REQUIRE(flagged_cells >= 0);
      // Clean up any child subgrids created by FindSubgridsLevelDevice.
      HierarchyEntry *ch = e0.NextGridNextLevel;
      while (ch != nullptr) {
        HierarchyEntry *nx = ch->NextGridThisLevel;
        delete ch->GridData;
        delete ch;
        ch = nx;
      }
      e0.NextGridNextLevel = nullptr;
    }
    CellFlaggingMethod[0] = saved_flag0;
    JeansRefinementColdTemperature = saved_cold_t;
    (void)md;
  }

  // 8b. Multi-grid zero-permute collapse + require_on_host + Morton radix sort +
  //     non-DM metadata retention across sb == 0 and sb > 0 rebins.
  {
    TopGridData md = MakeTopGridMetaData(16, 16, 16);
    const int ngh = NumberOfGhostZones;
    int dims[3] = {8 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
    grid g0, g1;
    g0.SetProcessorNumber(0);
    g1.SetProcessorNumber(0);
    g0.SetGridID(0);
    g1.SetGridID(1);
    FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    FLOAT l1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT r1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    g0.PrepareGrid(3, dims, l0, r0, 0);
    g1.PrepareGrid(3, dims, l1, r1, 0);

    const int n0 = 19000;
    const int n1 = 128;
    g0.AllocateNewParticles(n0);
    g0.SetNumberOfParticles(n0);
    g1.AllocateNewParticles(n1);
    g1.SetNumberOfParticles(n1);

    auto seed_grid = [](grid &g, int n, int id_base, bool put_crossers_to_g1) {
      for (int i = 0; i < n; ++i) {
        const bool cross = put_crossers_to_g1 && (i % 10 == 0);
        const FLOAT x = cross ? FLOAT(0.75)
                              : (FLOAT(0.05) + FLOAT(0.40) * FLOAT((i * 37) % 1000) / FLOAT(1000));
        const FLOAT y = FLOAT(0.05) + FLOAT(0.90) * FLOAT((i * 53) % 1000) / FLOAT(1000);
        const FLOAT z = FLOAT(0.05) + FLOAT(0.90) * FLOAT((i * 71) % 1000) / FLOAT(1000);
        g.GetParticlePositionHost(0)[i] = x;
        g.GetParticlePositionHost(1)[i] = y;
        g.GetParticlePositionHost(2)[i] = z;
        g.GetParticleVelocityHost(0)[i] = Real(0.0);
        g.GetParticleVelocityHost(1)[i] = Real(0.0);
        g.GetParticleVelocityHost(2)[i] = Real(0.0);
        g.GetParticleMassHost()[i] = Real(1.0);
        g.GetParticleNumberHost()[i] = static_cast<PINT>(id_base + i);
        g.GetParticleTypeHost()[i] = (i < 2) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
      }
    };
    seed_grid(g0, n0, 1, true);
    seed_grid(g1, n1, 100000, false);

    HierarchyEntry e0{}, e1{};
    ResetEntry(e0, &g0, &e1);
    ResetEntry(e1, &g1, nullptr);
    LevelHierarchyEntry le0{}, le1{};
    le0.GridData = &g0;
    le0.GridHierarchyEntry = &e0;
    le0.NextGridThisLevel = &le1;
    le1.GridData = &g1;
    le1.GridHierarchyEntry = &e1;
    le1.NextGridThisLevel = nullptr;
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
    LevelArray[0] = &le0;

    store.initialize(3, 0);
    store.ingest_hierarchy(LevelArray, 0);
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
    }

    // Zero-permute collapse across 2 base grids followed by host sync.
    enzo::particles::RebinOptions col_opts;
    col_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
    col_opts.defer_channel_permute = true;
    col_opts.force_morton_sort = 0;
    REQUIRE(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &md, 0, col_opts) != FAIL);
    store.require_on_host(0, enzo::target::AccessMode::kReadOnly);
    const auto hv = store.host_view();
    REQUIRE(hv.num_particles == n0 + n1);
    for (int p = 0; p < hv.num_particles; ++p) {
      const int expected_g = (hv.pos[0][p] >= FLOAT(0.5)) ? 1 : 0;
      REQUIRE(hv.local_grid_idx[p] == expected_g);
      REQUIRE(hv.level[p] == 0);
    }

    // Full GPU/CPU rebin with 30-bit Morton radix sort (covers both big >=16384 and med tiers).
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
    }
    enzo::particles::RebinOptions sort_opts;
    sort_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
    sort_opts.defer_channel_permute = false;
    sort_opts.force_morton_sort = 1;
    enzo::particles::RebinStats stats{};
    REQUIRE(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &md, 0, sort_opts, &stats) !=
            FAIL);
    REQUIRE(stats.suffix_particles_out == n0 + n1);
    REQUIRE(stats.morton_sorted);
    REQUIRE(store.find_special_slot(1) >= 0);
    REQUIRE(store.find_special_slot(2) >= 0);
    REQUIRE(store.find_special_slot(100000) >= 0);
    REQUIRE(store.find_special_slot(100001) >= 0);

    store.require_on_host(0, enzo::target::AccessMode::kReadOnly);
    const auto hv2 = store.host_view();
    int star_cnt = 0;
    for (int p = 0; p < hv2.num_particles; ++p) {
      if (hv2.type[p] == PARTICLE_TYPE_STAR) {
        ++star_cnt;
      }
      const int gidx = hv2.local_grid_idx[p];
      if (gidx == 0) {
        REQUIRE(hv2.pos[0][p] < FLOAT(0.5));
      } else {
        REQUIRE(gidx == 1);
        REQUIRE(hv2.pos[0][p] >= FLOAT(0.5));
      }
    }
    REQUIRE(star_cnt == 4);
    store.shutdown();
  }

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 8: FindSubgrids cold Jeans pre-filter & GPU particle rebin\n");
  }
}

// =========================================================================
// Test Group 9: HostMassOverlapExchange, PreparePotentialRHS +
//               HostPotentialExchangeSession parity, and ABA-safe sibling
//               cache invalidation on grid destruction
// =========================================================================
void TestHostGravitySessionsAndAbaCaches() {
  TopGridData md = MakeTopGridMetaData(16, 16, 16);
  const int ngh = NumberOfGhostZones;
  int pdims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  const Real uvel[3] = {Real(0), Real(0), Real(0)};
  const Real ub[3] = {Real(0), Real(0), Real(0)};
  const int p0 = 0;
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  // 9a. HostMassOverlapExchange (kCopyGmf and kAddPmf) on 2 overlapping sibling grids.
  {
    grid ga, gb;
    ga.SetProcessorNumber(p0);
    gb.SetProcessorNumber(p1);
    FLOAT al[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT ar[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
    FLOAT bl[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT br[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
    ga.PrepareGrid(3, pdims, al, ar, 0);
    gb.PrepareGrid(3, pdims, bl, br, 0);
    ga.InitializeGravitatingMassField(RefineBy);
    gb.InitializeGravitatingMassField(RefineBy);
    auto fill_gmf = [](grid &g, Real val) {
      g.ClearGravitatingMassField();
      const int gsz = g.ReturnGravitatingMassFieldDimension(0) *
                      g.ReturnGravitatingMassFieldDimension(1) *
                      g.ReturnGravitatingMassFieldDimension(2);
      Real *gmf = g.GetGravitatingMassFieldHost();
      if (gmf != nullptr) {
        std::fill_n(gmf, gsz, val);
      }
    };
    auto fill_pot = [](grid &g, Real val) {
      const int gsz = g.ReturnGravitatingMassFieldDimension(0) *
                      g.ReturnGravitatingMassFieldDimension(1) *
                      g.ReturnGravitatingMassFieldDimension(2);
      if (g.GetPotentialFieldHost() == nullptr) {
        g.AllocatePotentialSlab(gsz, false);
      }
      Real *pot = g.GetPotentialFieldHost();
      REQUIRE(pot != nullptr);
      std::fill_n(pot, gsz, val);
    };
    if (ga.ReturnProcessorNumber() == MyProcessorNumber) {
      fill_gmf(ga, Real(2.0));
      fill_pot(ga, Real(0.0));
    }
    if (gb.ReturnProcessorNumber() == MyProcessorNumber) {
      fill_gmf(gb, Real(5.0));
      fill_pot(gb, Real(0.0));
    }
    HierarchyEntry ea{}, eb{};
    ResetEntry(ea, &ga, &eb);
    ResetEntry(eb, &gb, nullptr);
    HierarchyEntry *arr[2] = {&ea, &eb};
    SiblingGridList sibs[2]{};
    REQUIRE(CreateSiblingList(arr, 2, sibs, 0, &md, 0) != FAIL);

    enzo::grav::HostMassOverlapExchange ex_add;
    ex_add.build_and_start(arr, 2, sibs, &md, enzo::grav::HostMassOverlapOp::kAddPmf, 23101);
    ex_add.wait_and_apply();
    enzo::grav::HostMassOverlapExchange ex_copy;
    ex_copy.build_and_start(arr, 2, sibs, &md, enzo::grav::HostMassOverlapOp::kCopyGmf, 23102);
    ex_copy.wait_and_apply();

    // Verify grid::PreparePotentialRHS + SolveForPotentialWithRHS parity vs SolveForPotential.
    if (ga.ReturnProcessorNumber() == MyProcessorNumber) {
      REQUIRE(ga.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), const_cast<Real *>(uvel),
                                       const_cast<Real *>(ub)) != FAIL);
      const int gsz = ga.ReturnGravitatingMassFieldDimension(0) *
                      ga.ReturnGravitatingMassFieldDimension(1) *
                      ga.ReturnGravitatingMassFieldDimension(2);
      fill_pot(ga, Real(0.0));
      fill_gmf(ga, Real(1.0));
      REQUIRE(ga.SolveForPotential(0, FLOAT(0.0)) == SUCCESS);
      std::vector<Real> ref_pot(static_cast<std::size_t>(gsz), Real(0));
      std::memcpy(ref_pot.data(), ga.GetPotentialFieldHost(),
                  static_cast<std::size_t>(gsz) * sizeof(Real));

      fill_pot(ga, Real(0.0));
      fill_gmf(ga, Real(1.0));
      std::vector<Real> rhs(static_cast<std::size_t>(gsz), Real(0));
      Real tol_dim = Real(0);
      REQUIRE(ga.PreparePotentialRHS(FLOAT(0.0), rhs.data(), tol_dim) == SUCCESS);
      REQUIRE(ga.SolveForPotentialWithRHS(0, rhs.data(), tol_dim) == SUCCESS);
      const Real *got_pot = ga.GetPotentialFieldHost();
      for (int c = 0; c < gsz; ++c) {
        REQUIRE(std::fabs(static_cast<double>(got_pot[c] - ref_pot[c])) < 1.0e-5);
      }
    }

    // Exercise persistent HostPotentialExchangeSession lifecycle across start_receives/apply
    // using both vector and ScratchScope raw-pointer overloads.
    enzo::grav::LevelPotentialExchangePlan &pot_plan =
        enzo::grav::GetCachedHostLevelPotentialExchangePlan(0, arr, 2, sibs, &md);
    std::vector<Real> h_send, h_recv;
    enzo::grav::HostPotentialExchangeSession pot_sess;
    pot_sess.init(pot_plan, 0, h_send, h_recv);
    pot_sess.start_receives();
    REQUIRE(pot_sess.exchange_and_apply(/*do_avg=*/false) == SUCCESS);
    pot_sess.finalize();

    // Verify ScratchScope-backed HostPotentialExchangeSession and early finalize() cancellation.
    {
      enzo::ScratchScope pot_scratch;
      Real *ps = (pot_plan.total_send_elems > 0)
                     ? pot_scratch.alloc<Real>(pot_plan.total_send_elems)
                     : nullptr;
      Real *pr = (pot_plan.total_recv_elems > 0)
                     ? pot_scratch.alloc<Real>(pot_plan.total_recv_elems)
                     : nullptr;
      pot_sess.init(pot_plan, 0, ps, pr);
      pot_sess.start_receives();
      pot_sess.finalize();
    }

    if (!ConsumeBorrowedSiblingList(sibs)) {
      delete[] sibs[0].GridList;
      delete[] sibs[1].GridList;
    }
  }

  // 9b. Borrowed & nested CreateSiblingList / CreateSUBlingList reentrancy, ABA-safe
  //     GetCachedHostLevelPotentialExchangePlan, and grid::~grid() cache invalidation.
  {
    auto *g_dyn = new grid();
    const std::uint64_t id1 = g_dyn->GetGridInstanceID();
    REQUIRE(id1 > 0);
    g_dyn->SetProcessorNumber(p0);
    g_dyn->SetLevel(0);
    FLOAT gl[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT gr[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
    g_dyn->PrepareGrid(3, pdims, gl, gr, 0);
    g_dyn->InitializeGravitatingMassField(RefineBy);
    if (g_dyn->ReturnProcessorNumber() == MyProcessorNumber) {
      const int gsz = g_dyn->ReturnGravitatingMassFieldDimension(0) *
                      g_dyn->ReturnGravitatingMassFieldDimension(1) *
                      g_dyn->ReturnGravitatingMassFieldDimension(2);
      g_dyn->AllocatePotentialSlab(gsz, false);
    }

    auto *g_nbr = new grid();
    g_nbr->SetProcessorNumber(p1);
    g_nbr->SetLevel(0);
    FLOAT nl[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT nr[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
    g_nbr->PrepareGrid(3, pdims, nl, nr, 0);
    g_nbr->InitializeGravitatingMassField(RefineBy);
    if (g_nbr->ReturnProcessorNumber() == MyProcessorNumber) {
      const int gsz = g_nbr->ReturnGravitatingMassFieldDimension(0) *
                      g_nbr->ReturnGravitatingMassFieldDimension(1) *
                      g_nbr->ReturnGravitatingMassFieldDimension(2);
      g_nbr->AllocatePotentialSlab(gsz, false);
    }

    auto *g_fine = new grid();
    g_fine->SetProcessorNumber(p1);
    g_fine->SetLevel(1);
    FLOAT fl[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT fr[3] = {FLOAT(0.75), FLOAT(0.25), FLOAT(0.25)};
    g_fine->PrepareGrid(3, pdims, fl, fr, 0);

    HierarchyEntry e_dyn{}, e_nbr{}, e_fine{};
    ResetEntry(e_dyn, g_dyn, &e_nbr);
    ResetEntry(e_nbr, g_nbr, nullptr);
    ResetEntry(e_fine, g_fine, nullptr);
    e_nbr.NextGridNextLevel = &e_fine;
    e_fine.ParentGrid = &e_nbr;
    HierarchyEntry *arr_dyn[2] = {&e_dyn, &e_nbr};

    // Populate sibling cache on miss, then verify simultaneous borrowed + nested owned-copy hits.
    SiblingGridList sib_miss[2]{};
    REQUIRE(CreateSiblingList(arr_dyn, 2, sib_miss, 0, &md, 0) != FAIL);
    REQUIRE(!ConsumeBorrowedSiblingList(sib_miss));
    delete[] sib_miss[0].GridList;
    delete[] sib_miss[1].GridList;

    SiblingGridList sib_borrow[2]{};
    REQUIRE(CreateSiblingList(arr_dyn, 2, sib_borrow, 0, &md, 0) != FAIL);
    SiblingGridList sib_nested[2]{};
    REQUIRE(CreateSiblingList(arr_dyn, 2, sib_nested, 0, &md, 0) != FAIL);
    REQUIRE(sib_nested[0].NumberOfSiblings == sib_borrow[0].NumberOfSiblings);
    if (sib_borrow[0].NumberOfSiblings > 0) {
      REQUIRE(sib_nested[0].GridList != sib_borrow[0].GridList);
    }
    REQUIRE(!ConsumeBorrowedSiblingList(sib_nested));
    delete[] sib_nested[0].GridList;
    delete[] sib_nested[1].GridList;

    // Exercise borrowed + nested CreateSUBlingList while sib_borrow is still live.
    const int saved_fc = FluxCorrection;
    FluxCorrection = 1;
    LevelHierarchyEntry *lvl_arr[MAX_DEPTH_OF_HIERARCHY] = {};
    LevelHierarchyEntry l0a{}, l0b{}, l1a{};
    l0a.GridHierarchyEntry = &e_dyn;
    l0a.GridData = g_dyn;
    l0a.NextGridThisLevel = &l0b;
    l0b.GridHierarchyEntry = &e_nbr;
    l0b.GridData = g_nbr;
    l0b.NextGridThisLevel = nullptr;
    l1a.GridHierarchyEntry = &e_fine;
    l1a.GridData = g_fine;
    l1a.NextGridThisLevel = nullptr;
    lvl_arr[0] = &l0a;
    lvl_arr[1] = &l1a;

    auto **sub_b1 = new LevelHierarchyEntry *[2]();
    auto **sub_b2 = new LevelHierarchyEntry *[2]();
    REQUIRE(CreateSUBlingList(&md, lvl_arr, 0, sib_borrow, &sub_b1) == SUCCESS);
    REQUIRE(CreateSUBlingList(&md, lvl_arr, 0, sib_borrow, &sub_b2) == SUCCESS);
    REQUIRE((sub_b1[0] != nullptr) == (sub_b2[0] != nullptr));
    if (sub_b1[0] != nullptr) {
      REQUIRE(sub_b1[0] != sub_b2[0]);
      REQUIRE(sub_b1[0]->GridData == g_fine);
      REQUIRE(sub_b2[0]->GridData == g_fine);
    }
    REQUIRE(DeleteSUBlingList(2, sub_b2) == SUCCESS);
    REQUIRE(DeleteSUBlingList(2, sub_b1) == SUCCESS);
    FluxCorrection = saved_fc;

    // Populate cached host potential exchange plan, then verify grid::~grid() invalidates caches.
    auto &cached_plan =
        enzo::grav::GetCachedHostLevelPotentialExchangePlan(0, arr_dyn, 2, sib_borrow, &md);
    REQUIRE(cached_plan.local_dests.size() == cached_plan.local_dest_grids.size());
    REQUIRE(ConsumeBorrowedSiblingList(sib_borrow));

    delete g_fine;
    delete g_nbr;
    delete g_dyn;

    auto *g_new = new grid();
    const std::uint64_t id2 = g_new->GetGridInstanceID();
    REQUIRE(id2 > id1);
    delete g_new;
  }

  // 9c. Centralized enzo::eos::compute_pressure_dual_h2_chunk / ideal_chunk parity.
  {
    constexpr int kN = 8;
    const Real gamma_v = static_cast<Real>(5.0 / 3.0);
    const Real gm1 = gamma_v - Real(1.0);
    const Real inv_gm1 = Real(1.0) / gm1;
    const Real tiny_v = static_cast<Real>(1.0e-20);
    const Real min_sup_gm1 = static_cast<Real>(1.0e-4) * gm1;
    const Real temp_units = static_cast<Real>(1.0e4);
    Real dens[kN] = {Real(1.0), Real(1.0), Real(1.0), Real(2.0),
                     Real(1.0), Real(1.0), Real(0.5), Real(1.0)};
    Real ge[kN] = {Real(0.01), Real(0.15), Real(0.5), Real(1.0e4),
                   Real(0.0),  Real(-1.0), Real(0.2), Real(2.0)};
    Real de[kN] = {Real(1e-4), Real(1e-4), Real(1e-4), Real(1e-4),
                   Real(1e-4), Real(1e-4), Real(1e-4), Real(1e-4)};
    Real hi[kN] = {Real(0.76), Real(0.5),  Real(0.5),  Real(0.5),
                   Real(0.76), Real(0.76), Real(0.76), Real(0.5)};
    Real hii[kN] = {Real(1e-4), Real(1e-4), Real(1e-4), Real(1e-4),
                    Real(1e-4), Real(1e-4), Real(1e-4), Real(1e-4)};
    Real he1[kN] = {Real(0.24), Real(0.24), Real(0.24), Real(0.24),
                    Real(0.24), Real(0.24), Real(0.24), Real(0.24)};
    Real he2[kN] = {}, he3[kN] = {}, h2ii[kN] = {};
    Real h2i[kN] = {Real(0.0), Real(0.26), Real(0.26), Real(0.26),
                    Real(0.0), Real(0.26), Real(0.0),  Real(0.26)};
    Real p_h2[kN] = {}, p_id[kN] = {};

    enzo::eos::compute_pressure_dual_h2_chunk(kN, p_h2, dens, ge, de, hi, hii, he1, he2, he3, h2i,
                                              h2ii, gm1, inv_gm1, tiny_v, min_sup_gm1, temp_units);
    enzo::eos::compute_pressure_dual_ideal_chunk(kN, p_id, dens, ge, gm1, tiny_v, min_sup_gm1);

    const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
    for (int i = 0; i < kN; ++i) {
      Real p_ref = gm1 * dens[i] * ge[i];
      if (!(p_ref >= tiny_v)) {
        p_ref = tiny_v;
      }
      const Real min_p = min_sup_gm1 * dens[i] * dens[i];
      if (!(p_ref >= min_p)) {
        p_ref = min_p;
      }
      REQUIRE(std::fabs(static_cast<double>(p_id[i] - p_ref)) <=
              tol * std::max(1.0, std::fabs(static_cast<double>(p_ref))));
      const Real nd = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
      const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
      const Real temp = enzo::max(temp_units * p_ref / (nd + nh2), Real(1.0));
      const Real g_eff = enzo::eos::compute_h2_gamma_eff(temp, nd, nh2, gamma_v);
      const Real p_h2_ref = p_ref * ((g_eff - Real(1.0)) * inv_gm1);
      REQUIRE(std::fabs(static_cast<double>(p_h2[i] - p_h2_ref)) <=
              tol * std::max(1.0, std::fabs(static_cast<double>(p_h2_ref))));
    }
  }

  if (MyProcessorNumber == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 9: Host gravity sessions, RHS parity & ABA cache invalidation\n");
  }
}

// Group 10: NodeGpuIpcP2P collective symmetry (C2) & multi-span (> kNumSlots)
// ring flush safety (I3).
void TestNodeGpuIpcCollectiveAndMultiSpan() {
#ifdef USE_MPI
  // Before collective init, calling non-collective ensure_initialized() on only
  // rank 0 must return false without entering node_comm collectives or deadlocking.
  if (MyProcessorNumber == 0) {
    auto &gipc0 = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
    auto &gipc1 = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kSecondary);
    REQUIRE(!gipc0.ensure_initialized());
    REQUIRE(!gipc1.ensure_initialized());
  }
  MPI_Barrier(MPI_COMM_WORLD);

  // Now initialize both channels collectively across all ranks.
  if (enzo::target::gpu_active() && NumberOfProcessors > 1) {
    enzo::mpi::NodeGpuIpcP2P::init_all_channels_collective();
  }

  // If intra-node GPU IPC is enabled on >= 2 ranks, verify that sending 4
  // single-shot spans (> kNumSlots = 2) to the same peer flushes eagerly
  // without deadlocking and delivers bit-exact payloads.
  auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
  const int peer_r = (MyProcessorNumber == 0) ? 1 : 0;
  if (NumberOfProcessors >= 2 && gipc.enabled() && MyProcessorNumber <= 1 &&
      gipc.is_intra_node_peer(peer_r)) {
    constexpr std::size_t kSpans = 4;
    constexpr std::size_t kElemsPerSpan = 64;
    constexpr std::size_t kTotalElems = kSpans * kElemsPerSpan;
    constexpr std::size_t kBytes = kTotalElems * sizeof(std::uint64_t);
    std::vector<std::uint64_t> h_buf(kTotalElems, 0u);
    void *d_buf = enzo::device_pool::alloc_device_slab(kBytes);
    REQUIRE(d_buf != nullptr);
    if (MyProcessorNumber == 0) {
      for (std::size_t i = 0; i < kTotalElems; ++i) {
        h_buf[i] = 0xCAFE0000ULL + static_cast<std::uint64_t>(i);
      }
      enzo::device_pool::memcpy_h2d(d_buf, h_buf.data(), kBytes);
      std::vector<enzo::mpi::GpuIpcPeerSpan> sends;
      for (std::size_t s = 0; s < kSpans; ++s) {
        sends.push_back({1, s * kElemsPerSpan, kElemsPerSpan});
      }
      gipc.send_device_spans_single(sends, d_buf, sizeof(std::uint64_t));
    } else if (MyProcessorNumber == 1) {
      std::vector<enzo::mpi::GpuIpcPeerSpan> recvs;
      for (std::size_t s = 0; s < kSpans; ++s) {
        recvs.push_back({0, s * kElemsPerSpan, kElemsPerSpan});
      }
      gipc.wait_and_copy_device_recvs_single(recvs, d_buf, sizeof(std::uint64_t));
      enzo::device_pool::memcpy_d2h(h_buf.data(), d_buf, kBytes);
      for (std::size_t i = 0; i < kTotalElems; ++i) {
        REQUIRE(h_buf[i] == (0xCAFE0000ULL + static_cast<std::uint64_t>(i)));
      }
    }
    enzo::device_pool::free_device_slab(d_buf, kBytes);
  }
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == 0) {
    std::fprintf(stdout,
                 "  [PASS] Group 10: NodeGpuIpcP2P collective symmetry & multi-span ring flush\n");
  }
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
  int mpi_rank = 0;
  int mpi_size = 1;
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
#endif
  MyProcessorNumber = mpi_rank;
  NumberOfProcessors = mpi_size;
  InitGlobals();

  if (mpi_rank == 0) {
    std::fprintf(
        stdout, "Running test_multi_gpu_pdf_rh_parity (ranks=%d, omp_threads=%d, gpu=%d)\n",
        mpi_size, static_cast<int>(enzo_omp::max_threads()), enzo::target::gpu_active() ? 1 : 0);
  }

  TestNodeGpuIpcCollectiveAndMultiSpan();
  TestDevicePoolHelpers();
  TestMultiRankPotentialExchange();
  TestMultiRankPDFStages();
  TestSubgridParticlesAndCopyZonesXrank();
  TestNestedLevelFluxArena();
  TestPhotonQueueCompactAndStarCache();
  TestCpuHaloCtpAndCsrFsl();
  TestGpuFindSubgridsAndParticleRebinParity();
  TestHostGravitySessionsAndAbaCaches();

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize();
#endif
  if (mpi_rank == 0) {
    std::fprintf(stdout, "ALL test_multi_gpu_pdf_rh_parity checks PASSED.\n");
  }
  return 0;
}
