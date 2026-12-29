/***********************************************************************
/
/  OPT-IN HOST-FREE FINE-LEVEL AMR SUBTREE INTEGRATION IMPLEMENTATION
/
************************************************************************/

#include "preincludes.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyDevice.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "ppm/PpmStageHelpers.h"
#include "graph/AdaptiveHostFreeController.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/EvolveLevelHostFree.h"
#include "graph/GpuGraphBackend.h"
#include "graph/HostFreeSubtreeEngine.h"

namespace enzo::graph {

namespace {

std::mutex &hf_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

#if defined(ENZO_GPU_GRAPHS)
int parse_env_int(const char *name, int fallback) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return fallback;
  }
  char *end = nullptr;
  const long v = std::strtol(env, &end, 10);
  if (end == env) {
    return fallback;
  }
  return static_cast<int>(v);
}

double parse_env_double(const char *name, double fallback) noexcept {
  const char *env = std::getenv(name);
  if (env == nullptr || env[0] == '\0') {
    return fallback;
  }
  char *end = nullptr;
  const double v = std::strtod(env, &end);
  if (end == env) {
    return fallback;
  }
  return v;
}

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
#endif  // defined(ENZO_GPU_GRAPHS)

struct LevelGpuStage {
  std::optional<enzo::staging::StagingPack> pack;
  Real *d_ws = nullptr;
  std::size_t ws_bytes = 0;
  LevelStepGraphInputs inputs{};
  std::vector<grid *> grids;

  void release() noexcept {
    if (d_ws != nullptr) {
      enzo::device_pool::free_device_slab(d_ws, ws_bytes);
      d_ws = nullptr;
      ws_bytes = 0;
    }
    pack.reset();
    grids.clear();
  }

  ~LevelGpuStage() { release(); }
};

std::atomic<bool> g_hf_state_alive{false};

struct HostFreeRuntimeState {
  bool registered = false;
  bool configured = false;
  HostFreeConfig cfg{};
  AdaptiveHostFreeController rec_ctrl{};
  HostFreeEvalSummary summary{};
  std::uint32_t level_blockers[kMaxGraphHierarchyDepth] = {};
  std::size_t level_active_cells[kMaxGraphHierarchyDepth] = {};
  std::size_t level_est_vram[kMaxGraphHierarchyDepth] = {};
  int level_ng[kMaxGraphHierarchyDepth] = {};
  int last_num_sms = 1;
  std::size_t last_free_vram = 0;
  std::uint64_t topology_epoch = 1;

  HostFreeSubtreeEngine engine;
  bool engine_init = false;
  std::vector<std::unique_ptr<LevelGpuStage>> level_stages;

  HostFreeRuntimeState() noexcept { g_hf_state_alive.store(true, std::memory_order_release); }

  void release_epoch() noexcept {
    engine.invalidate_epoch();
    for (auto &ls : level_stages) {
      if (ls) {
        ls->release();
      }
    }
    level_stages.clear();
  }

  ~HostFreeRuntimeState() {
    g_hf_state_alive.store(false, std::memory_order_release);
    release_epoch();
    engine.shutdown();
    engine_init = false;
  }
};

HostFreeRuntimeState &hf_state() noexcept {
  static HostFreeRuntimeState st;
  return st;
}

#if defined(ENZO_GPU_GRAPHS)
void print_host_free_profile() noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  const auto &st = hf_state();
  if (!st.summary.evaluated) {
    return;
  }
  const std::string blk = format_blocker_mask(st.summary.global_blockers);
  std::printf(
      "[OMP_GPU_GRAPH_HF] mode=%d l_max=%d active_l_crit=%d rec_l_cut=%d "
      "free_vram=%.1fMiB SMs=%d evals=%llu epochs=%llu done=%llu bailed=%llu "
      "gpu_subcyc=%llu blockers=[%s]\n",
      st.summary.mode, st.summary.l_max, st.summary.active_l_crit, st.summary.rec_l_cut,
      static_cast<double>(st.last_free_vram) / (1024.0 * 1024.0), st.last_num_sms,
      static_cast<unsigned long long>(st.summary.eval_count),
      static_cast<unsigned long long>(st.summary.epochs_built),
      static_cast<unsigned long long>(st.summary.subtrees_completed),
      static_cast<unsigned long long>(st.summary.subtrees_bailed),
      static_cast<unsigned long long>(st.summary.subcycles_gpu), blk.c_str());
  for (int l = 0; l <= st.summary.l_max && l < kMaxGraphHierarchyDepth; ++l) {
    if (st.level_ng[l] <= 0) {
      continue;
    }
    const std::string lblk = format_blocker_mask(st.level_blockers[l]);
    const bool in_rec = (st.summary.rec_l_cut >= 0 && l >= st.summary.rec_l_cut);
    const bool in_act = (st.summary.active_l_crit >= 0 && l >= st.summary.active_l_crit);
    std::printf(
        "[OMP_GPU_GRAPH_HF_LVL] L%d: grids=%d active_cells=%zu est_vram=%.1fMiB "
        "host_free=%s rec_cut=%s blockers=[%s]\n",
        l, st.level_ng[l], st.level_active_cells[l],
        static_cast<double>(st.level_est_vram[l]) / (1024.0 * 1024.0), in_act ? "ACTIVE" : "HOST",
        in_rec ? "YES" : "NO", lblk.c_str());
  }
}

void invalidate_hf_from_level(int min_level) noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = hf_state();
  ++st.topology_epoch;
  const int cur_lc = global_host_free_controller().current_l_crit();
  if (cur_lc < 0 || min_level <= st.summary.l_max) {
    st.release_epoch();
  }
}

void evict_hf_vram_cache() noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::unique_lock<std::mutex> lock(hf_mutex(), std::try_to_lock);
  if (!lock.owns_lock() || !g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  hf_state().release_epoch();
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
#endif  // defined(ENZO_GPU_GRAPHS)

}  // namespace

void invalidate_host_free_subtree_cache() noexcept {
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  if (!g_hf_state_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = hf_state();
  ++st.topology_epoch;
  st.release_epoch();
  st.engine.shutdown();
  st.engine_init = false;
  global_host_free_controller().reset();
  st.rec_ctrl.reset();
}

HostFreeEvalSummary get_host_free_eval_summary() noexcept {
  std::lock_guard<std::mutex> lock(hf_mutex());
  return hf_state().summary;
}

void evaluate_host_free_subtree_controller([[maybe_unused]] LevelHierarchyEntry *LevelArray[],
                                           [[maybe_unused]] const TopGridData *MetaData) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return;
#else
  if (!graphs_enabled() || LevelArray == nullptr || MetaData == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  if (!st.registered) {
    st.registered = true;
    register_cache_invalidator(&invalidate_host_free_subtree_cache);
    register_level_cache_invalidator(&invalidate_hf_from_level);
    enzo::device_pool::register_vram_cache_evictor(&evict_hf_vram_cache);
    enzo_omp::register_profile_reporter(&print_host_free_profile);
  }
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

  for (int l = 0; l <= l_max; ++l) {
    int ng = 0;
    bool rank_local = true;
    bool any_particles = false;
    bool all_device_valid = true;
    std::size_t active_cells = 0;
    std::size_t total_cells = 0;
    int max_nfields = 0;

    for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      ++ng;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        rank_local = false;
        continue;
      }
      if (g->ReturnNumberOfParticles() > 0) {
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
      max_nfields = std::max(max_nfields, g->ReturnNumberOfBaryonFields());
      if (g->GetDeviceBaryonSlab() == nullptr) {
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
      // Multi-grid levels require sibling halo exchange (`SBC_Sib`) and child
      // levels require parent time-interpolated ghost fills (`SBC_Parent`) plus
      // conservative refluxing (`UFG_Flux`), none of which are graph nodes yet.
      lblk |= kHfBlockBoundarySync;
    }
    if (!all_device_valid) {
      lblk |= kHfBlockBackend;
    }
    if (l >= 1) {
      any_lvl_block |= lblk;
    }

    // Estimated per-level host-free graph VRAM footprint:
    //   PPM scratch workspace (`kWsTotalFields`) + Baryon/Old slabs if staged.
    const std::size_t ppm_ws_bytes =
        static_cast<std::size_t>(enzo::ppm::kWsTotalFields) * total_cells * sizeof(Real);
    const std::size_t ctrl_overhead =
        static_cast<std::size_t>(ng) * 1024u + std::size_t(64) * 1024u;
    const std::size_t est_vram = ppm_ws_bytes + ctrl_overhead;

    st.level_blockers[l] = lblk;
    st.level_active_cells[l] = active_cells;
    st.level_est_vram[l] = est_vram;
    st.level_ng[l] = ng;

    // Conservative AMR subcycle burst count: ~2^l steps per root cycle (capped at 64).
    const int burst = (l <= 0) ? 1 : std::min(64, 1 << std::min(l, 6));

    LevelTelemetry lt{};
    lt.level = l;
    lt.rank_local = rank_local;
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

  std::lock_guard<std::mutex> lock(hf_mutex());
  auto &st = hf_state();
  const int l_crit = global_host_free_controller().current_l_crit();
  const int l_max = global_host_free_controller().current_l_max();
  if (l_crit != level || l_max < l_crit || l_max >= kMaxGraphHierarchyDepth) {
    return false;
  }
  // Re-verify zero blockers across `[l_crit..l_max]` before launching.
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
    spec.burst_ticks = std::max(1, parse_env_int("ENZO_HOST_FREE_BURST_TICKS", 16));
    spec.topology_epoch = st.topology_epoch;
    spec.levels.resize(static_cast<std::size_t>(n_levels));
    st.level_stages.resize(static_cast<std::size_t>(n_levels));

    for (int s = 0; s < n_levels; ++s) {
      const int l = l_crit + s;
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
          st.release_epoch();
          return false;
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
          st.release_epoch();
          return false;
        }

        int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
        if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
            FAIL) {
          st.release_epoch();
          return false;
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
        st.release_epoch();
        return false;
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

      std::vector<std::int32_t> h_pad1[MAX_DIMENSION], h_if128[MAX_DIMENSION],
          h_s5[MAX_DIMENSION], h_s6[MAX_DIMENSION];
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
        st.release_epoch();
        return false;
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
      spec.levels[static_cast<std::size_t>(s)] = lin;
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

  // Synchronize updated level clocks & cycle counters back to host Grid objects.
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
