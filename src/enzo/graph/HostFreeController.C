/***********************************************************************
/
/  HOST-FREE SUBTREE CONTROLLER, LIFECYCLE, TELEMETRY, & PURE-PPM PATH
/
/  PURPOSE:
/    Owns the process-wide `HostFreeRuntimeState`, cache lifecycle
/    registration (`GraphCacheLifecycle`), `[OMP_GPU_GRAPH_HF]` profile
/    telemetry, global physics blocker detection, adaptive cutoff
/    evaluation (`evaluate_host_free_subtree_controller`), and the
/    legacy pure-PPM subtree executor (`try_evolve_level_host_free`).
/
************************************************************************/

#include "preincludes.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoHydroConfig.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "Grid.h"
#include "LevelHierarchy.h"
#include "RadiativeTransferParameters.h"
#include "StarParticleData.h"
#include "TopGridData.h"
#include "cooling/CoupledDust.h"
#include "graph/AdaptiveHostFreeController.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/EvolveLevelHostFree.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphCacheUtils.h"
#include "graph/HostFreeInternal.h"
#include "graph/HostFreeSubtreeEngine.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "ppm/PpmStageHelpers.h"

namespace enzo::graph {

namespace hf_internal {

std::mutex &hf_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

GraphCacheLifecycle &hf_lifecycle() noexcept {
  static GraphCacheLifecycle lc;
  return lc;
}

std::atomic<bool> &hf_state_alive() noexcept {
  static std::atomic<bool> alive{false};
  return alive;
}

std::atomic<std::uint64_t> &hf_eligible_mask() noexcept {
  static std::atomic<std::uint64_t> mask{0u};
  return mask;
}

HostFreeRuntimeState &hf_state() noexcept {
  static HostFreeRuntimeState st;
  return st;
}

}  // namespace hf_internal

namespace {

using hf_internal::hf_eligible_mask;
using hf_internal::hf_lifecycle;
using hf_internal::hf_mutex;
using hf_internal::hf_state;
using hf_internal::hf_state_alive;
using hf_internal::LevelGpuStage;

std::string format_blocker_mask(std::uint32_t mask) {
  if (mask == kHfBlockNone) {
    return "NONE";
  }
  std::string out;
  auto add = [&](std::uint32_t bit, const char *label) {
    if ((mask & bit) != 0u) {
      if (!out.empty()) {
        out += ",";
      }
      out += label;
    }
  };
  add(kHfBlockMultiRankMpi, "MultiRankMPI");
  add(kHfBlockSelfGravity, "SelfGravity");
  add(kHfBlockCooling, "Cooling");
  add(kHfBlockParticles, "Particles");
  add(kHfBlockStars, "Stars");
  add(kHfBlockRT, "RT");
  add(kHfBlockNonPpmHydro, "NonPpmHydro");
  add(kHfBlockBoundarySync, "SBC_Parent/Sib");
  add(kHfBlockBackend, "NoTierA/B+Backend");
  return out;
}

void print_host_free_profile() noexcept {
  if (!hf_lifecycle().is_alive() || !hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  const auto &st = hf_state();
  HostFreeEvalSummary sum = st.summary;
#ifdef USE_MPI
  int mpi_inited = 0;
  MPI_Initialized(&mpi_inited);
  if (mpi_inited && NumberOfProcessors > 1) {
    std::uint64_t loc_u64[28 + kHfSummaryMaxDepth * 13] = {};
    std::uint64_t red_u64[28 + kHfSummaryMaxDepth * 13] = {};
    int idx = 0;
    loc_u64[idx++] = sum.epochs_built;
    loc_u64[idx++] = sum.epoch_rebuilds;
    for (int k = 0; k < 6; ++k)
      loc_u64[idx++] = sum.ep_reb_rsn[k];
    loc_u64[idx++] = sum.subflux_patches;
    loc_u64[idx++] = sum.subtrees_completed;
    loc_u64[idx++] = sum.subtrees_bailed;
    loc_u64[idx++] = sum.subcycles_gpu;
    loc_u64[idx++] = sum.leaf_burst_launches;
    loc_u64[idx++] = sum.wcycle_launches;
    loc_u64[idx++] = sum.wcycle_subcycles_gpu;
    loc_u64[idx++] = sum.leaf_rt_bailouts;
    loc_u64[idx++] = sum.leaf_star_bailouts;
    for (int k = 0; k < 12; ++k)
      loc_u64[idx++] = sum.leaf_rej[k];
    for (int l = 0; l < kHfSummaryMaxDepth; ++l) {
      loc_u64[idx++] = sum.subcycles_gpu_lvl[l];
      for (int k = 0; k < 12; ++k)
        loc_u64[idx++] = sum.leaf_rej_lvl[l][k];
    }
    MPI_Reduce(loc_u64, red_u64, idx, MPI_UINT64_T, MPI_SUM, ROOT_PROCESSOR, MPI_COMM_WORLD);
    std::uint32_t loc_masks[2] = {sum.star_rej_mask, sum.pdf_rej_mask};
    std::uint32_t red_masks[2] = {0u, 0u};
    MPI_Reduce(loc_masks, red_masks, 2, MPI_UINT32_T, MPI_BOR, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (MyProcessorNumber != ROOT_PROCESSOR) {
      return;
    }
    idx = 0;
    sum.epochs_built = red_u64[idx++];
    sum.epoch_rebuilds = red_u64[idx++];
    for (int k = 0; k < 6; ++k)
      sum.ep_reb_rsn[k] = red_u64[idx++];
    sum.subflux_patches = red_u64[idx++];
    sum.subtrees_completed = red_u64[idx++];
    sum.subtrees_bailed = red_u64[idx++];
    sum.subcycles_gpu = red_u64[idx++];
    sum.leaf_burst_launches = red_u64[idx++];
    sum.wcycle_launches = red_u64[idx++];
    sum.wcycle_subcycles_gpu = red_u64[idx++];
    sum.leaf_rt_bailouts = red_u64[idx++];
    sum.leaf_star_bailouts = red_u64[idx++];
    for (int k = 0; k < 12; ++k)
      sum.leaf_rej[k] = red_u64[idx++];
    for (int l = 0; l < kHfSummaryMaxDepth; ++l) {
      sum.subcycles_gpu_lvl[l] = red_u64[idx++];
      for (int k = 0; k < 12; ++k)
        sum.leaf_rej_lvl[l][k] = red_u64[idx++];
    }
    sum.star_rej_mask = red_masks[0];
    sum.pdf_rej_mask = red_masks[1];
  } else if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
#endif
  if (!sum.evaluated) {
    return;
  }
  const std::string blk = format_blocker_mask(sum.global_blockers);
  const std::uint64_t tot_sc = sum.subcycles_total_all + sum.subcycles_gpu;
  const double hf_pct =
      (tot_sc > 0) ? (100.0 * static_cast<double>(sum.subcycles_gpu) / static_cast<double>(tot_sc))
                   : 0.0;
  std::printf(
      "[OMP_GPU_GRAPH_HF] mode=%d l_max=%d active_l_crit=%d rec_l_cut=%d "
      "free_vram=%.1fMiB SMs=%d evals=%llu epochs=%llu "
      "ep_reb=%llu(v=%llu,g=%llu,c=%llu,p=%llu,s=%llu,b=%llu) sf_patch=%llu done=%llu "
      "bailed=%llu gpu_subcyc=%llu tot_subcyc=%llu hf_pct=%.2f%% bursts=%llu wcycle=%llu(sc=%llu) "
      "rt_bail=%llu star_bail=%llu blockers=[%s]\n",
      sum.mode, sum.l_max, sum.active_l_crit, sum.rec_l_cut,
      static_cast<double>(st.last_free_vram) / (1024.0 * 1024.0), st.last_num_sms,
      static_cast<unsigned long long>(sum.eval_count),
      static_cast<unsigned long long>(sum.epochs_built),
      static_cast<unsigned long long>(sum.epoch_rebuilds),
      static_cast<unsigned long long>(sum.ep_reb_rsn[0]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[1]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[2]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[3]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[4]),
      static_cast<unsigned long long>(sum.ep_reb_rsn[5]),
      static_cast<unsigned long long>(sum.subflux_patches),
      static_cast<unsigned long long>(sum.subtrees_completed),
      static_cast<unsigned long long>(sum.subtrees_bailed),
      static_cast<unsigned long long>(sum.subcycles_gpu), static_cast<unsigned long long>(tot_sc),
      hf_pct, static_cast<unsigned long long>(sum.leaf_burst_launches),
      static_cast<unsigned long long>(sum.wcycle_launches),
      static_cast<unsigned long long>(sum.wcycle_subcycles_gpu),
      static_cast<unsigned long long>(sum.leaf_rt_bailouts),
      static_cast<unsigned long long>(sum.leaf_star_bailouts), blk.c_str());
  std::printf(
      "[OMP_GPU_GRAPH_HF_REJ] gate=%llu star=%llu(0x%x) cfl=%llu ppm=%llu sbc=%llu dep=%llu "
      "pdf=%llu(0x%x) mg=%llu grav=%llu sab=%llu sf=%llu bld=%llu\n",
      static_cast<unsigned long long>(sum.leaf_rej[0]),
      static_cast<unsigned long long>(sum.leaf_rej[1]), sum.star_rej_mask,
      static_cast<unsigned long long>(sum.leaf_rej[2]),
      static_cast<unsigned long long>(sum.leaf_rej[3]),
      static_cast<unsigned long long>(sum.leaf_rej[4]),
      static_cast<unsigned long long>(sum.leaf_rej[5]),
      static_cast<unsigned long long>(sum.leaf_rej[6]), sum.pdf_rej_mask,
      static_cast<unsigned long long>(sum.leaf_rej[7]),
      static_cast<unsigned long long>(sum.leaf_rej[8]),
      static_cast<unsigned long long>(sum.leaf_rej[9]),
      static_cast<unsigned long long>(sum.leaf_rej[10]),
      static_cast<unsigned long long>(sum.leaf_rej[11]));
  for (int l = 0; l <= sum.l_max && l < kMaxGraphHierarchyDepth; ++l) {
    if (st.level_ng[l] <= 0) {
      continue;
    }
    const std::string lblk = format_blocker_mask(st.level_blockers[l]);
    const bool in_rec = (sum.rec_l_cut >= 0 && l >= sum.rec_l_cut);
    const bool in_act = (sum.active_l_crit >= 0 && l >= sum.active_l_crit);
    const std::uint64_t gsc = (l < kHfSummaryMaxDepth) ? sum.subcycles_gpu_lvl[l] : 0u;
    const std::uint64_t hsc = (l < kHfSummaryMaxDepth) ? sum.subcycles_host_lvl[l] : 0u;
    std::printf(
        "[OMP_GPU_GRAPH_HF_LVL] L%d: grids=%d active_cells=%zu est_vram=%.1fMiB "
        "host_free=%s rec_cut=%s gpu_sc=%llu host_sc=%llu blockers=[%s]",
        l, st.level_ng[l], st.level_active_cells[l],
        static_cast<double>(st.level_est_vram[l]) / (1024.0 * 1024.0), in_act ? "ACTIVE" : "HOST",
        in_rec ? "YES" : "NO", static_cast<unsigned long long>(gsc),
        static_cast<unsigned long long>(hsc), lblk.c_str());
    if (in_act && l < kHfSummaryMaxDepth) {
      const auto &rl = sum.leaf_rej_lvl[l];
      std::printf(
          " rej(g=%llu,st=%llu,cfl=%llu,ppm=%llu,sbc=%llu,dep=%llu,pdf=%llu,mg=%llu,gr=%llu,sab=%"
          "llu,sf=%llu,bld=%llu)",
          static_cast<unsigned long long>(rl[0]), static_cast<unsigned long long>(rl[1]),
          static_cast<unsigned long long>(rl[2]), static_cast<unsigned long long>(rl[3]),
          static_cast<unsigned long long>(rl[4]), static_cast<unsigned long long>(rl[5]),
          static_cast<unsigned long long>(rl[6]), static_cast<unsigned long long>(rl[7]),
          static_cast<unsigned long long>(rl[8]), static_cast<unsigned long long>(rl[9]),
          static_cast<unsigned long long>(rl[10]), static_cast<unsigned long long>(rl[11]));
    }
    std::printf("\n");
  }
}

void invalidate_hf_from_level(int min_level) noexcept {
  if (!hf_lifecycle().is_alive() || !hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  if (!hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  auto &st = hf_state();
  ++st.topology_epoch;
  const int cur_lc = global_host_free_controller().current_l_crit();
  if (cur_lc < 0 || min_level <= st.summary.l_max) {
    st.invalidate_levels(min_level);
  }
}

void evict_hf_vram_cache() noexcept {
  if (!hf_lifecycle().is_alive() || !hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  std::unique_lock<std::mutex> lock(hf_mutex(), std::try_to_lock);
  if (!lock.owns_lock() || !hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  hf_state().release_epoch();
}

#if defined(ENZO_GPU_GRAPHS)
HostFreeConfig query_host_free_config() noexcept {
  HostFreeConfig cfg{};
  // Default mode=1 (adaptive) when GPU graphs are active so eligible pure-PPM
  // subtrees activate automatically and full-physics runs still report exact
  // hardware-optimal L_cut + blocker diagnostics. Override with
  // ENZO_HOST_FREE_SUBTREE_MODE=0 (off), 1 (adaptive), or 2 (fixed).
  cfg.mode = parse_env_int("ENZO_HOST_FREE_SUBTREE_MODE", 1);
  if (cfg.mode < 0 || cfg.mode > 2) {
    cfg.mode = 1;
  }
  cfg.min_level = std::max(1, parse_env_int("ENZO_HOST_FREE_MIN_LEVEL", 1));
  cfg.vram_budget_frac = parse_env_double("ENZO_HOST_FREE_VRAM_FRAC", 0.25);
  cfg.launch_bound_cells_per_sm =
      static_cast<std::size_t>(std::max(1024, parse_env_int("ENZO_HOST_FREE_CELLS_PER_SM", 65536)));
  cfg.tune_interval = std::max(1, parse_env_int("ENZO_HOST_FREE_TUNE_INTERVAL", 1));
  return cfg;
}

std::uint32_t detect_global_physics_blockers(GpuGraphBackend *be) noexcept {
  std::uint32_t mask = kHfBlockNone;
  if (be == nullptr || !be->is_available() ||
      (!be->supports_conditional_nodes() && !be->supports_indirect_dispatch())) {
    mask |= kHfBlockBackend;
  }
  if (SelfGravity != 0) {
    mask |= kHfBlockSelfGravity;
  }
  if (RadiativeCooling != 0 || MultiSpecies > 0) {
    mask |= kHfBlockCooling;
  }
  if (StarParticleCreation != 0 || StarParticleFeedback != 0 || G_TotalNumberOfStars > 0) {
    mask |= kHfBlockStars;
  }
#ifdef TRANSFER
  if (RadiativeTransfer != 0) {
    mask |= kHfBlockRT;
  }
#endif
  if (HydroMethod != PPM_DirectEuler || EOSType != 0 || enzo::hydro::is_mhd_ct(HydroMethod) ||
      CRModel != 0 || ShockMethod != 0 || MCTracerParams.Enabled != 0 ||
      UseMinimumPressureSupport != 0) {
    mask |= kHfBlockNonPpmHydro;
  }
  return mask;
}

std::unique_ptr<LevelGpuStage> build_pure_ppm_level_stage(LevelHierarchyEntry *LevelArray[], int l,
                                                          const TopGridData *MetaData) {
  auto stage = std::make_unique<LevelGpuStage>();
  std::vector<LevelGridDeviceDesc> h_lg;
  std::vector<enzo::ppm::PpmGridDesc> h_pgd;
  std::vector<std::size_t> h_offs;
  std::vector<Real> h_cw;
  h_offs.push_back(0);
  std::size_t total_cells = 0;

  for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
    grid *g = tmp->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      return nullptr;
    }
    const int rank = g->GetGridRank();
    const int nf = g->ReturnNumberOfBaryonFields();
    int sz = 1;
    for (int d = 0; d < rank; ++d) {
      sz *= g->GetGridDimension(d);
    }
    g->EnsureOldBaryonSlab(nf, sz);
    g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
    Real *d_b = g->GetDeviceBaryonSlab();
    Real *d_ob = g->GetDeviceOldBaryonSlab();
    if (d_b == nullptr || d_ob == nullptr) {
      return nullptr;
    }

    int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
      return nullptr;
    }

    LevelGridDeviceDesc lg{};
    lg.baryon_slab = d_b;
    lg.old_baryon_slab = d_ob;
    lg.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    lg.old_baryon_stride = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
    lg.rank = rank;
    lg.nfields = nf;
    lg.fb.dens = DensNum;
    lg.fb.te = TENum;
    lg.fb.ge = GENum;
    lg.fb.vel1 = Vel1Num;
    lg.fb.vel2 = Vel2Num;
    lg.fb.vel3 = Vel3Num;
    lg.eos_p.rank = rank;
    lg.eos_p.hydro_method = HydroMethod;
    lg.eos_p.dual_energy = DualEnergyFormalism;
    lg.eos_p.gamma = Gamma;
    lg.eos_p.tiny_val = tiny_number;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      lg.dims[d] = (d < rank) ? g->GetGridDimension(d) : 1;
      lg.start[d] = (d < rank) ? g->GetGridStartIndex(d) : 0;
      lg.end[d] = (d < rank) ? g->GetGridEndIndex(d) : 0;
      lg.dx[d] = (d < rank) ? static_cast<Real>(g->GetCellWidthSafe(d)) : Real(1.0);
    }
    h_lg.push_back(lg);

    enzo::ppm::PpmGridDesc pgd{};
    pgd.baryon_slab = d_b;
    pgd.baryon_stride = lg.baryon_stride;
    pgd.cell_offset = total_cells;
    pgd.total_cells = static_cast<std::size_t>(sz);
    pgd.rank = rank;
    pgd.gravity_on = 0;
    pgd.ncolors = 0;
    pgd.fb = lg.fb;
    pgd.eos_p = lg.eos_p;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      pgd.dims[d] = lg.dims[d];
      pgd.start[d] = lg.start[d];
      pgd.end[d] = lg.end[d];
      pgd.active[d] = (d < rank && lg.end[d] > lg.start[d]) ? 1 : 0;
      pgd.uniform_dx[d] = 1;
      pgd.cw_offset[d] = h_cw.size();
      h_cw.insert(h_cw.end(), static_cast<std::size_t>(std::max(1, lg.dims[d])), lg.dx[d]);
    }
    h_pgd.push_back(pgd);
    total_cells += static_cast<std::size_t>(sz);
    h_offs.push_back(total_cells);
    stage->grids.push_back(g);
  }

  if (h_lg.empty() || total_cells == 0) {
    return nullptr;
  }

  enzo::ppm::PpmSweepParams bsp{};
  bsp.gamma = Gamma;
  bsp.eta1 = DualEnergyFormalismEta1;
  bsp.eta2 = DualEnergyFormalismEta2;
  bsp.small_rho = tiny_number;
  bsp.tiny_val = tiny_number;
  bsp.min_pressure = tiny_number;
  bsp.rank = h_lg[0].rank;
  bsp.dual_energy = DualEnergyFormalism;
  bsp.gravity_on = 0;
  bsp.pressure_free = PressureFree;
  bsp.ppm_diffusion = MetaData->PPMDiffusionParameter;
  bsp.ppm_flattening = MetaData->PPMFlatteningParameter;
  bsp.ppm_steepening = MetaData->PPMSteepeningParameter;
  bsp.riemann_solver = RiemannSolver;
  bsp.riemann_fallback = RiemannSolverFallback;
  bsp.reconstruction_method = ReconstructionMethod;
  bsp.problem_type = ProblemType;

  auto build_toffs = [&](int dir, int lo, int hi, int tile) {
    return enzo::batch::build_tile_offsets(
        h_pgd.size(),
        [&](std::size_t gi) -> std::int32_t {
          const auto b = enzo::ppm::ppm_sweep_subbox(h_pgd[gi], dir, -1, -1, lo, hi);
          return b.sz[0] * b.sz[1] * b.sz[2];
        },
        tile);
  };

  std::vector<std::int32_t> h_pad1[MAX_DIMENSION], h_if128[MAX_DIMENSION], h_s5[MAX_DIMENSION],
      h_s6[MAX_DIMENSION];
  for (int d = 0; d < bsp.rank; ++d) {
    h_pad1[d] = build_toffs(d, -1, 1, 256);
    h_if128[d] = build_toffs(d, 0, 1, 128);
    h_s5[d] = build_toffs(d, -3, 3, 128);
    if (bsp.dual_energy == 1) {
      h_s6[d] = build_toffs(d, -3, 3, 256);
    }
  }

  stage->ws_bytes =
      static_cast<std::size_t>(enzo::ppm::kWsTotalFields) * total_cells * sizeof(Real);
  stage->d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(stage->ws_bytes));
  if (stage->d_ws == nullptr) {
    return nullptr;
  }

  auto &pk = stage->pack.emplace();
  const auto sl_lg = pk.reserve(h_lg);
  const auto sl_wg = pk.reserve<Real>(h_lg.size() * 256u);
  const auto sl_gdt = pk.reserve<Real>(h_lg.size());
  const auto sl_pgd = pk.reserve(h_pgd);
  const auto sl_offs = pk.reserve(h_offs);
  const auto sl_cw = pk.reserve(h_cw);
  const auto sl_bsp = pk.reserve<enzo::ppm::PpmSweepParams>(1);
  enzo::staging::Slice<std::int32_t> sl_pad1[MAX_DIMENSION]{}, sl_if128[MAX_DIMENSION]{},
      sl_s5[MAX_DIMENSION]{}, sl_s6[MAX_DIMENSION]{};
  for (int d = 0; d < bsp.rank; ++d) {
    sl_pad1[d] = pk.reserve(h_pad1[d]);
    sl_if128[d] = pk.reserve(h_if128[d]);
    sl_s5[d] = pk.reserve(h_s5[d]);
    if (!h_s6[d].empty()) {
      sl_s6[d] = pk.reserve(h_s6[d]);
    }
  }
  pk.allocate();
  pk.copy_in(sl_lg, h_lg);
  pk.zero_in(sl_wg);
  pk.zero_in(sl_gdt);
  pk.copy_in(sl_pgd, h_pgd);
  pk.copy_in(sl_offs, h_offs);
  pk.copy_in(sl_cw, h_cw);
  pk.copy_in_scalar(sl_bsp, bsp);
  for (int d = 0; d < bsp.rank; ++d) {
    pk.copy_in(sl_pad1[d], h_pad1[d]);
    pk.copy_in(sl_if128[d], h_if128[d]);
    pk.copy_in(sl_s5[d], h_s5[d]);
    if (!sl_s6[d].empty()) {
      pk.copy_in(sl_s6[d], h_s6[d]);
    }
  }
  pk.upload(0, enzo::target::FieldGroupIndex::kCount);

  LevelStepGraphInputs lin{};
  lin.level = l;
  lin.d_grids = pk.device_ptr(sl_lg);
  lin.ng = static_cast<int>(h_lg.size());
  lin.d_wg_scr = pk.device_ptr(sl_wg);
  lin.d_grid_dt = pk.device_ptr(sl_gdt);
  lin.enable_copy_old = true;
  lin.enable_accel = false;
  lin.enable_comoving = false;
  lin.ppm.enabled = true;
  lin.ppm.base_sp = bsp;
  lin.ppm.d_descs = pk.device_ptr(sl_pgd);
  lin.ppm.d_offs = pk.device_ptr(sl_offs);
  lin.ppm.d_cw = pk.device_ptr(sl_cw);
  lin.ppm.d_ws = stage->d_ws;
  lin.ppm.d_base_sp = pk.device_ptr(sl_bsp);
  lin.ppm.ng = lin.ng;
  lin.ppm.total_cells = total_cells;
  lin.ppm.max_rank = bsp.rank;
  lin.ppm.ixyz = LevelCycleCount[l] % std::max(1, bsp.rank);
  for (int d = 0; d < bsp.rank; ++d) {
    lin.ppm.d_pad1_256[d] = pk.device_ptr(sl_pad1[d]);
    lin.ppm.n_pad1_256[d] = h_pad1[d].back();
    lin.ppm.d_iface_128[d] = pk.device_ptr(sl_if128[d]);
    lin.ppm.n_iface_128[d] = h_if128[d].back();
    lin.ppm.d_s5_128[d] = pk.device_ptr(sl_s5[d]);
    lin.ppm.n_s5_128[d] = h_s5[d].back();
    if (!sl_s6[d].empty()) {
      lin.ppm.d_s6_256[d] = pk.device_ptr(sl_s6[d]);
      lin.ppm.n_s6_256[d] = h_s6[d].back();
    }
    lin.ppm.all_unif_dir[d] = true;
    lin.ppm.any_active_dir[d] = true;
  }
  stage->inputs = lin;
  return stage;
}
#endif  // ENZO_GPU_GRAPHS

}  // namespace

namespace hf_internal {

void ensure_hf_lifecycle_registered() noexcept {
  hf_lifecycle().register_once(&invalidate_host_free_subtree_cache, &invalidate_hf_from_level,
                               &evict_hf_vram_cache, nullptr);
  enzo_omp::register_collective_profile_reporter(&print_host_free_profile);
}

}  // namespace hf_internal

void invalidate_host_free_subtree_cache() noexcept {
  if (!hf_lifecycle().is_alive() || !hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  if (!hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  auto &st = hf_state();
  ++st.topology_epoch;
  st.release_epoch();
#if defined(ENZO_GPU_GRAPHS)
  st.leaf_kt.release();
#endif
  st.engine.shutdown();
  st.engine_init = false;
  global_host_free_controller().reset();
  st.rec_ctrl.reset();
}

void record_host_subcycle_executed(int level) noexcept {
  if (!hf_lifecycle().is_alive() || !hf_state_alive().load(std::memory_order_acquire)) {
    return;
  }
  auto &sum = hf_state().summary;
  ++sum.subcycles_total_all;
  if (level >= 0 && level < kHfSummaryMaxDepth) {
    ++sum.subcycles_host_lvl[level];
  }
}

HostFreeEvalSummary get_host_free_eval_summary() noexcept {
  std::lock_guard<std::mutex> lock(hf_mutex());
  return hf_state().summary;
}

bool is_level_host_free_eligible(int level) noexcept {
  if (level <= 0 || level >= 64) {
    return false;
  }
  return (hf_eligible_mask().load(std::memory_order_acquire) &
          (std::uint64_t(1) << static_cast<unsigned>(level))) != 0u;
}

void evaluate_host_free_subtree_controller([[maybe_unused]] LevelHierarchyEntry *LevelArray[],
                                           [[maybe_unused]] const TopGridData *MetaData) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return;
#else
  if (!graphs_enabled() || LevelArray == nullptr || MetaData == nullptr) {
    return;
  }
  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  hf_internal::ensure_hf_lifecycle_registered();
  if (!st.configured) {
    st.cfg = query_host_free_config();
    global_host_free_controller().configure(st.cfg);
    HostFreeConfig rec_cfg = st.cfg;
    if (rec_cfg.mode == 0) {
      rec_cfg.mode = 1;
    }
    st.rec_ctrl.configure(rec_cfg);
    st.configured = true;
  }

  int l_max = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY && l < kMaxGraphHierarchyDepth; ++l) {
    if (LevelArray[l] != nullptr) {
      l_max = l;
    } else {
      break;
    }
  }

  GpuGraphBackend *be = active_backend();
  const std::uint32_t g_block = detect_global_physics_blockers(be);
  const bool allow_uncoupled_bc = (parse_env_int("ENZO_HOST_FREE_ALLOW_UNCOUPLED_BC", 0) != 0);

  const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  std::size_t free_b = 0;
  std::size_t total_b = 0;
  if (!enzo::device_pool::query_vram_info_cached(0u, &free_b, &total_b) || free_b == 0) {
    free_b = std::size_t(1024) * 1024u * 1024u;
  }
  st.last_num_sms = num_sms;
  st.last_free_vram = free_b;

  LevelTelemetry act_lvls[kMaxGraphHierarchyDepth]{};
  LevelTelemetry rec_lvls[kMaxGraphHierarchyDepth]{};
  std::uint32_t any_lvl_block = g_block;

  const bool fp_opt_in = (parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS", 1) != 0);
  const int fp_min_level = std::max(1, parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS_MIN_LEVEL", 1));
  const int fp_max_grids = std::min(
      kHfLeafMaxGrids,
      std::max(1, parse_env_int("ENZO_HOST_FREE_FULL_PHYSICS_MAX_GRIDS", kHfLeafMaxGrids)));
  const std::size_t max_fp_cells =
      st.cfg.launch_bound_cells_per_sm * static_cast<std::size_t>(num_sms);

  for (int l = 0; l <= l_max; ++l) {
    int ng = 0;
    bool rank_local = true;
    bool any_particles = false;
    bool all_device_valid = true;
    std::size_t active_cells = 0;
    std::size_t total_cells = 0;

    for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      ++ng;
      const bool owned_here = (g->ReturnProcessorNumber() == MyProcessorNumber);
      if (!owned_here) {
        rank_local = false;
      }
      if (owned_here && g->ReturnNumberOfParticles() > 0) {
        any_particles = true;
      }
      const int rank = g->GetGridRank();
      std::size_t act = 1;
      std::size_t tot = 1;
      for (int d = 0; d < rank; ++d) {
        const int dim_n = g->GetGridDimension(d);
        const int act_n = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
        tot *= static_cast<std::size_t>(std::max(0, dim_n));
        act *= static_cast<std::size_t>(std::max(0, act_n));
      }
      active_cells += act;
      total_cells += tot;
      if (owned_here && g->GetDeviceBaryonSlab() == nullptr) {
        all_device_valid = false;
      }
    }

    std::uint32_t lblk = g_block;
    if (!rank_local || NumberOfProcessors > 1) {
      lblk |= kHfBlockMultiRankMpi;
    }
    if (any_particles) {
      lblk |= kHfBlockParticles;
    }
    if (!allow_uncoupled_bc && (ng > 1 || l > 0)) {
      lblk |= kHfBlockBoundarySync;
    }
    if (!all_device_valid) {
      lblk |= kHfBlockBackend;
    }
    // Full-physics Tier A SharedHfGraph clears SelfGravity, Cooling, Particles, Stars,
    // RT (via pre-step bailout), and SBC_Parent/Sib on fine levels (L_min..L_max)
    // whenever grids <= fp_max_grids and AdaptiveHostFreeController's hardware SM/VRAM gates pass.
    // On multi-rank MPI runs, live single-owner consolidation (all grids + parents on 1 rank) is
    // verified dynamically at burst entry and synchronized via one compact MPI_Bcast.
    const bool allow_multirank_fp =
        (NumberOfProcessors <= 1 && rank_local) ||
        (NumberOfProcessors > 1 && parse_env_int("ENZO_HOST_FREE_MULTIRANK_SINGLE_OWNER", 1) != 0);
    const bool fp_lvl_ok =
        (fp_opt_in && l >= fp_min_level && l <= l_max && ng > 0 && ng <= fp_max_grids &&
         active_cells < max_fp_cells && st.cfg.mode != 0 && allow_multirank_fp &&
         all_device_valid && be != nullptr && be->supports_conditional_nodes() &&
         !enzo::target::unified_memory_compiled() && (g_block & kHfBlockNonPpmHydro) == 0u &&
         (g_block & kHfBlockBackend) == 0u && MetaData->TopGridRank == 3 &&
         !StarFormationOncePerRootGridTimeStep && !GadgetEquilibriumCooling &&
         !IsotropicConduction && !AnisotropicConduction && EnabledActiveParticlesCount == 0 &&
         !UsePoissonDivergenceCleaning && !UseGasDrag && (MetalCooling != CEN_METAL_COOLING) &&
         !ChemistryStrangSplit && (ChemistrySolver == 0) && !enzo::dust::IsCoupledDustEnabled() &&
         (ProblemType != 62) && (RadiationFieldType == 0 || RadiationFieldType == 14));
    if (fp_lvl_ok) {
      lblk = kHfBlockNone;
    }
    if (l >= 1) {
      any_lvl_block |= lblk;
    }

    const std::size_t ppm_ws_bytes =
        static_cast<std::size_t>(enzo::ppm::kWsTotalFields) * total_cells * sizeof(Real);
    const std::size_t ctrl_overhead =
        static_cast<std::size_t>(ng) * 1024u + std::size_t(64) * 1024u;
    const std::size_t est_vram = ppm_ws_bytes + ctrl_overhead;

    st.level_blockers[l] = lblk;
    st.level_active_cells[l] = active_cells;
    st.level_est_vram[l] = est_vram;
    st.level_ng[l] = ng;

    const int burst = (l <= 0) ? 1 : std::min(64, 1 << std::min(l, 6));

    LevelTelemetry lt{};
    lt.level = l;
    lt.rank_local = (rank_local || fp_lvl_ok);
    lt.physics_eligible = (lblk == kHfBlockNone);
    lt.total_active_cells = active_cells;
    lt.est_vram_bytes = est_vram;
    lt.expected_burst_steps = burst;
    act_lvls[l] = lt;

    LevelTelemetry rlt = lt;
    rlt.physics_eligible = true;
    rec_lvls[l] = rlt;
  }

  SubtreeSystemTelemetry act_sys{l_max, num_sms, free_b, MetaData->CycleNumber, act_lvls};
  const AdaptiveDecision act_dec = global_host_free_controller().evaluate(act_sys);

  SubtreeSystemTelemetry rec_sys{l_max, num_sms, free_b, MetaData->CycleNumber, rec_lvls};
  const AdaptiveDecision rec_dec = st.rec_ctrl.evaluate(rec_sys);

  st.summary.evaluated = true;
  st.summary.mode = st.cfg.mode;
  st.summary.l_max = l_max;
  st.summary.active_l_crit = act_dec.active ? act_dec.l_crit : -1;
  st.summary.rec_l_cut = rec_dec.active ? rec_dec.l_crit : -1;
  st.summary.global_blockers = any_lvl_block;
  st.pure_ppm_active_l_crit = (g_block == kHfBlockNone && act_dec.active) ? act_dec.l_crit : -1;
  std::uint64_t elig_mask = 0u;
  for (int l = 0; l < kMaxGraphHierarchyDepth; ++l) {
    const bool ok_l = (st.cfg.mode != 0 && g_block != kHfBlockNone && act_dec.active &&
                       l >= act_dec.l_crit && l <= l_max && st.level_blockers[l] == kHfBlockNone);
    st.full_physics_level_eligible[l] = ok_l;
    if (ok_l && l < 64) {
      elig_mask |= (std::uint64_t(1) << static_cast<unsigned>(l));
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::uint64_t global_elig_mask = elig_mask;
    MPI_Allreduce(&elig_mask, &global_elig_mask, 1, MPI_UINT64_T, MPI_BAND, MPI_COMM_WORLD);
    elig_mask = global_elig_mask;
    for (int l = 0; l < kMaxGraphHierarchyDepth; ++l) {
      st.full_physics_level_eligible[l] =
          (l < 64) && ((elig_mask & (std::uint64_t(1) << static_cast<unsigned>(l))) != 0u);
    }
  }
#endif
  hf_eligible_mask().store(elig_mask, std::memory_order_release);
  ++st.summary.eval_count;
#endif
}

bool try_evolve_level_host_free([[maybe_unused]] TopGridData *MetaData,
                                [[maybe_unused]] LevelHierarchyEntry *LevelArray[],
                                [[maybe_unused]] int level, [[maybe_unused]] Real dtLevelAbove) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!graphs_enabled() || MetaData == nullptr || LevelArray == nullptr || level <= 0 ||
      CheckpointRestart == TRUE || dtLevelAbove <= Real(0.0)) {
    return false;
  }
  if (!global_host_free_controller().is_active_at(level)) {
    return false;
  }

  std::unique_lock<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  if (st.pure_ppm_active_l_crit != level) {
    return false;
  }
  const int l_crit = global_host_free_controller().current_l_crit();
  const int l_max = global_host_free_controller().current_l_max();
  if (l_crit != level || l_max < l_crit || l_max >= kMaxGraphHierarchyDepth) {
    return false;
  }
  for (int l = l_crit; l <= l_max; ++l) {
    if (st.level_blockers[l] != kHfBlockNone || LevelArray[l] == nullptr) {
      return false;
    }
  }

  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }
  if (!st.engine_init) {
    st.engine_init = st.engine.init(be, /*load_ppm=*/true);
    if (!st.engine_init) {
      return false;
    }
  }

  const int n_levels = l_max - l_crit + 1;
  if (!st.engine.is_epoch_valid(l_crit, l_max, st.topology_epoch)) {
    st.release_epoch();
    SubtreeEpochBuildSpec spec{};
    spec.l_crit = l_crit;
    spec.l_max = l_max;
    spec.burst_ticks = GraphTuningConfig::host_free_burst_ticks_pure_ppm();
    spec.topology_epoch = st.topology_epoch;
    spec.levels.resize(static_cast<std::size_t>(n_levels));
    st.level_stages.resize(static_cast<std::size_t>(n_levels));

    for (int s = 0; s < n_levels; ++s) {
      auto stage = build_pure_ppm_level_stage(LevelArray, l_crit + s, MetaData);
      if (!stage) {
        st.release_epoch();
        return false;
      }
      spec.levels[static_cast<std::size_t>(s)] = stage->inputs;
      st.level_stages[static_cast<std::size_t>(s)] = std::move(stage);
    }

    if (!st.engine.build_epoch(spec)) {
      st.release_epoch();
      return false;
    }
    ++st.summary.epochs_built;
  }

  const Coord t0 = LevelArray[l_crit]->GridData->ReturnTime();
  DeviceSubtreeState io_state{};
  init_subtree_state(io_state, l_crit, l_max, t0, static_cast<Coord>(dtLevelAbove),
                     MetaData->CourantSafetyNumber, Gamma, DualEnergyFormalism);
  io_state.hydro_method = HydroMethod;
  io_state.stop_time = MetaData->StopTime;
  for (int l = l_crit; l <= l_max; ++l) {
    io_state.level_cycle_count[l] = LevelCycleCount[l];
    io_state.steps_since_rebuild[l] = StepsSinceRebuildHierarchy[l];
    io_state.rebuild_cycle_skip[l] = std::max(1, RebuildHierarchyCycleSkip[l]);
    io_state.ppm_ixyz[l] = LevelCycleCount[l] % 3;
    io_state.grid_count[l] = st.level_ng[l];
    io_state.has_finer[l] = (l < l_max) ? 1 : 0;
  }

  const SubtreeRunResult res = st.engine.run_until_bailout(io_state, /*max_launches=*/64);
  st.summary.last_bailout_mask = res.bailout_mask;
  if (!res.ok || (res.bailout_mask != kBailoutDone)) {
    ++st.summary.subtrees_bailed;
    return false;
  }

  for (int s = 0; s < n_levels; ++s) {
    const int l = l_crit + s;
    LevelCycleCount[l] = io_state.level_cycle_count[l];
    StepsSinceRebuildHierarchy[l] = io_state.steps_since_rebuild[l];
    for (grid *g : st.level_stages[static_cast<std::size_t>(s)]->grids) {
      g->SetTime(io_state.time[l]);
      g->SetTimeStep(static_cast<Real>(io_state.dt[l]));
    }
  }
  MetaData->SubcycleNumber += res.subcycles_executed;
  dtThisLevelSoFar[level] = dtLevelAbove;
  ++st.summary.subtrees_completed;
  st.summary.subcycles_gpu += static_cast<std::uint64_t>(res.subcycles_executed);
  return true;
#endif
}

}  // namespace enzo::graph
