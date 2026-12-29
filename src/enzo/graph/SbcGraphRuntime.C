/***********************************************************************
/
/  SHARED RUNTIME DISPATCHER FOR `enzo_sbc_blob` DIRECT & GRAPH KERNELS
/
************************************************************************/

#include "graph/SbcGraphRuntime.h"

#include <atomic>
#include <cstdio>

#include "EnzoOpenMP.h"

#if defined(ENZO_GPU_GRAPHS)
namespace enzo::graph::blobs {
extern const unsigned char enzo_sbc_blob[];
extern const std::size_t enzo_sbc_blob_size;
}  // namespace enzo::graph::blobs
#endif

namespace enzo::sbc::runtime {

namespace {

#if defined(ENZO_GPU_GRAPHS)

struct SbcRuntimeStats {
  std::uint64_t sbc_graph_hits = 0;
  std::uint64_t sbc_graph_builds = 0;
  std::uint64_t sbc_direct = 0;
  std::uint64_t sib_direct = 0;
  std::uint64_t grav_pot_direct = 0;
  std::uint64_t grav_rp_direct = 0;
};

static SbcRuntimeStats g_stats{};
static std::atomic<bool> g_mod_alive{false};
static void (*g_slot_invalidator)() noexcept = nullptr;

struct SbcRuntimeModule {
  enzo::graph::GpuGraphBackend *backend = nullptr;
  enzo::graph::ModuleHandle mod{};
  enzo::graph::KernelHandle k_prolong_new{};
  enzo::graph::KernelHandle k_prolong_interp_scalar{};
  enzo::graph::KernelHandle k_restore_de{};
  enzo::graph::KernelHandle k_sib_d2d{};
  enzo::graph::KernelHandle k_grav_pot_grad{};
  enzo::graph::KernelHandle k_grav_rad_pres{};
  bool ready = false;
  bool attempted = false;

  SbcRuntimeModule() noexcept { g_mod_alive.store(true, std::memory_order_release); }
  ~SbcRuntimeModule() {
    g_mod_alive.store(false, std::memory_order_release);
    shutdown();
  }

  void shutdown() noexcept {
    if (backend != nullptr) {
      if (k_prolong_new) {
        backend->destroy_kernel(k_prolong_new);
        k_prolong_new = enzo::graph::KernelHandle{};
      }
      if (k_prolong_interp_scalar) {
        backend->destroy_kernel(k_prolong_interp_scalar);
        k_prolong_interp_scalar = enzo::graph::KernelHandle{};
      }
      if (k_restore_de) {
        backend->destroy_kernel(k_restore_de);
        k_restore_de = enzo::graph::KernelHandle{};
      }
      if (k_sib_d2d) {
        backend->destroy_kernel(k_sib_d2d);
        k_sib_d2d = enzo::graph::KernelHandle{};
      }
      if (k_grav_pot_grad) {
        backend->destroy_kernel(k_grav_pot_grad);
        k_grav_pot_grad = enzo::graph::KernelHandle{};
      }
      if (k_grav_rad_pres) {
        backend->destroy_kernel(k_grav_rad_pres);
        k_grav_rad_pres = enzo::graph::KernelHandle{};
      }
      if (mod) {
        backend->unload_module(mod);
        mod = enzo::graph::ModuleHandle{};
      }
    }
    backend = nullptr;
    ready = false;
    attempted = false;
  }

  bool ensure_init();
};

static SbcRuntimeModule &runtime_mod() noexcept {
  static SbcRuntimeModule inst;
  return inst;
}

static void print_sbc_runtime_profile() noexcept {
  const std::uint64_t total = g_stats.sbc_graph_hits + g_stats.sbc_direct + g_stats.sib_direct +
                              g_stats.grav_pot_direct + g_stats.grav_rp_direct;
  if (total == 0) {
    return;
  }
  auto *gbe = enzo::graph::active_backend();
  const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
  std::printf(
      "[OMP_GPU_GRAPH] SBC/Sib/Grav (%s): sbc_graph=%llu (builds=%llu) sbc_direct=%llu "
      "sib_direct=%llu grav_pot=%llu grav_rp=%llu\n",
      bname, static_cast<unsigned long long>(g_stats.sbc_graph_hits),
      static_cast<unsigned long long>(g_stats.sbc_graph_builds),
      static_cast<unsigned long long>(g_stats.sbc_direct),
      static_cast<unsigned long long>(g_stats.sib_direct),
      static_cast<unsigned long long>(g_stats.grav_pot_direct),
      static_cast<unsigned long long>(g_stats.grav_rp_direct));
}

static void invalidate_all() noexcept {
  if (g_slot_invalidator != nullptr) {
    g_slot_invalidator();
  }
  if (g_mod_alive.load(std::memory_order_acquire)) {
    runtime_mod().shutdown();
  }
}

bool SbcRuntimeModule::ensure_init() {
  if (ready) {
    return true;
  }
  if (attempted) {
    return false;
  }
  attempted = true;
  auto *gbe = enzo::graph::active_backend();
  if (gbe == nullptr || !gbe->is_available() || enzo::graph::blobs::enzo_sbc_blob_size == 0) {
    return false;
  }
  backend = gbe;
  if (!backend->load_module(enzo::graph::blobs::enzo_sbc_blob,
                            enzo::graph::blobs::enzo_sbc_blob_size, mod)) {
    shutdown();
    attempted = true;
    return false;
  }
  bool ok = true;
  ok &= backend->get_kernel(mod, "enzo_sbc_prolong_r2_new", k_prolong_new);
  ok &= backend->get_kernel(mod, "enzo_sbc_prolong_r2_interp_scalar", k_prolong_interp_scalar);
  ok &= backend->get_kernel(mod, "enzo_sbc_restore_de", k_restore_de);
  ok &= backend->get_kernel(mod, "enzo_sbc_sib_d2d", k_sib_d2d);
  ok &= backend->get_kernel(mod, "enzo_grav_pot_grad", k_grav_pot_grad);
  ok &= backend->get_kernel(mod, "enzo_grav_rad_pres", k_grav_rad_pres);
  if (!ok) {
    shutdown();
    attempted = true;
    return false;
  }
  [[maybe_unused]] static const bool s_reg = []() {
    enzo::graph::register_cache_invalidator(&invalidate_all);
    enzo_omp::register_profile_reporter(&print_sbc_runtime_profile);
    return true;
  }();
  ready = true;
  return true;
}

#endif  // ENZO_GPU_GRAPHS

}  // namespace

void register_slot_graph_invalidator(void (*fn)() noexcept) {
#if defined(ENZO_GPU_GRAPHS)
  g_slot_invalidator = fn;
#else
  (void)fn;
#endif
}

enzo::graph::GpuGraphBackend *backend_if_ready() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_mod_alive.load(std::memory_order_acquire)) {
    return nullptr;
  }
  auto &m = runtime_mod();
  return m.ready ? m.backend : nullptr;
#else
  return nullptr;
#endif
}

bool try_launch_sbc_prolong_r2_direct(const enzo::sbc::InterpSubDesc *d_subs,
                                      const enzo::sbc::InterpFieldMeta *d_metas,
                                      const std::int32_t *d_toffs, const std::int32_t *d_toffs_f,
                                      std::int32_t *d_err, std::int32_t nb, std::int32_t ntiles_f,
                                      std::int32_t ntiles_de, bool all_only_new, bool any_de,
                                      bool use_ov_coef, Real ov_c1, Real ov_c2, Real tiny_val,
                                      Real eps_denom) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nb <= 0 || ntiles_f <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  bool ok = false;
  if (all_only_new) {
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(d_subs),   enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_toffs_f), enzo::graph::KernelArg::from(d_err),
        enzo::graph::KernelArg::from(nb),       enzo::graph::KernelArg::from(ntiles_f),
        enzo::graph::KernelArg::from(tiny_val), enzo::graph::KernelArg::from(eps_denom),
    };
    ok = m.backend->launch_kernel(
        m.k_prolong_new, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
        enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 8u);
  } else {
    const std::int32_t use_ov_i32 = use_ov_coef ? 1 : 0;
    const enzo::graph::KernelArg args[] = {
        enzo::graph::KernelArg::from(d_subs),     enzo::graph::KernelArg::from(d_metas),
        enzo::graph::KernelArg::from(d_toffs_f),  enzo::graph::KernelArg::from(d_err),
        enzo::graph::KernelArg::from(nb),         enzo::graph::KernelArg::from(ntiles_f),
        enzo::graph::KernelArg::from(use_ov_i32), enzo::graph::KernelArg::from(ov_c1),
        enzo::graph::KernelArg::from(ov_c2),      enzo::graph::KernelArg::from(tiny_val),
        enzo::graph::KernelArg::from(eps_denom),
    };
    ok = m.backend->launch_kernel(
        m.k_prolong_interp_scalar, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
        enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 11u);
  }
  if (!ok) {
    return false;
  }
  if (any_de && ntiles_de > 0) {
    const enzo::graph::KernelArg de_args[] = {
        enzo::graph::KernelArg::from(d_subs),
        enzo::graph::KernelArg::from(d_toffs),
        enzo::graph::KernelArg::from(nb),
        enzo::graph::KernelArg::from(ntiles_de),
    };
    if (!m.backend->launch_kernel(
            m.k_restore_de, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_de), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, de_args, 4u)) {
      m.backend->sync();
      return false;
    }
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.sbc_direct;
  return true;
#else
  (void)d_subs;
  (void)d_metas;
  (void)d_toffs;
  (void)d_toffs_f;
  (void)d_err;
  (void)nb;
  (void)ntiles_f;
  (void)ntiles_de;
  (void)all_only_new;
  (void)any_de;
  (void)use_ov_coef;
  (void)ov_c1;
  (void)ov_c2;
  (void)tiny_val;
  (void)eps_denom;
  return false;
#endif
}

bool try_build_sbc_new_graph(const enzo::sbc::InterpSubDesc *d_subs,
                             const enzo::sbc::InterpFieldMeta *d_metas, const std::int32_t *d_toffs,
                             const std::int32_t *d_toffs_f, std::int32_t *d_err, std::int32_t nb,
                             std::int32_t ntiles_f, std::int32_t ntiles_de, Real tiny_val,
                             Real eps_denom, enzo::graph::GraphExecHandle &out_exec) {
  out_exec = enzo::graph::GraphExecHandle{};
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nb <= 0 || ntiles_f <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  enzo::graph::GraphHandle g{};
  if (!m.backend->create_graph(g)) {
    return false;
  }
  enzo::graph::NodeHandle n_prolong{};
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_subs),   enzo::graph::KernelArg::from(d_metas),
      enzo::graph::KernelArg::from(d_toffs_f), enzo::graph::KernelArg::from(d_err),
      enzo::graph::KernelArg::from(nb),       enzo::graph::KernelArg::from(ntiles_f),
      enzo::graph::KernelArg::from(tiny_val), enzo::graph::KernelArg::from(eps_denom),
  };
  bool ok = m.backend->add_kernel_node(
      g, m.k_prolong_new, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
      enzo::graph::Dim3{128u, 1u, 1u}, 0u, args, 8u, nullptr, 0u, n_prolong);
  if (ok && ntiles_de > 0) {
    enzo::graph::NodeHandle n_de{};
    const enzo::graph::KernelArg de_args[] = {
        enzo::graph::KernelArg::from(d_subs),
        enzo::graph::KernelArg::from(d_toffs),
        enzo::graph::KernelArg::from(nb),
        enzo::graph::KernelArg::from(ntiles_de),
    };
    ok &= m.backend->add_kernel_node(
        g, m.k_restore_de, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_de), 1u, 1u},
        enzo::graph::Dim3{256u, 1u, 1u}, 0u, de_args, 4u, &n_prolong, 1u, n_de);
  }
  if (ok) {
    ok = m.backend->instantiate(g, out_exec);
  }
  m.backend->destroy_graph(g);
  if (!ok) {
    out_exec = enzo::graph::GraphExecHandle{};
    return false;
  }
  ++g_stats.sbc_graph_builds;
  return true;
#else
  (void)d_subs;
  (void)d_metas;
  (void)d_toffs;
  (void)d_toffs_f;
  (void)d_err;
  (void)nb;
  (void)ntiles_f;
  (void)ntiles_de;
  (void)tiny_val;
  (void)eps_denom;
  return false;
#endif
}

bool try_launch_sbc_graph(enzo::graph::GraphExecHandle exec) {
#if defined(ENZO_GPU_GRAPHS)
  if (!exec || !enzo::graph::graphs_enabled()) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ready || m.backend == nullptr) {
    return false;
  }
  if (!m.backend->launch(exec) || !m.backend->sync()) {
    return false;
  }
  ++g_stats.sbc_graph_hits;
  return true;
#else
  (void)exec;
  return false;
#endif
}

bool try_launch_sib_d2d_direct(const enzo::amr::HaloCopyBlock *d_blocks,
                               const std::int32_t *d_toffs, std::size_t nblk,
                               std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || nblk == 0 || total_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_blocks),
      enzo::graph::KernelArg::from(d_toffs),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(total_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_sib_d2d, enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (!m.backend->sync()) {
    return false;
  }
  ++g_stats.sib_direct;
  return true;
#else
  (void)d_blocks;
  (void)d_toffs;
  (void)nblk;
  (void)total_tiles;
  return false;
#endif
}

bool try_launch_grav_pot_grad_direct(const enzo::accel::GravPotAccelGridDesc *d_pg,
                                     const std::int32_t *d_pt, std::size_t n_pg,
                                     std::int32_t pt_tiles, Real a_scale, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!enzo::graph::graphs_enabled() || n_pg == 0 || pt_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_pg);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_pg),
      enzo::graph::KernelArg::from(d_pt),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(pt_tiles),
      enzo::graph::KernelArg::from(a_scale),
  };
  if (!m.backend->launch_kernel(
          m.k_grav_pot_grad, enzo::graph::Dim3{static_cast<std::uint32_t>(pt_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 5u)) {
    return false;
  }
  if (do_sync && !m.backend->sync()) {
    return false;
  }
  ++g_stats.grav_pot_direct;
  return true;
#else
  (void)d_pg;
  (void)d_pt;
  (void)n_pg;
  (void)pt_tiles;
  (void)a_scale;
  (void)do_sync;
  return false;
#endif
}

bool try_launch_grav_rad_pres_direct(const enzo::accel::GravRadPresGridDesc *d_rg,
                                     const std::int32_t *d_rt, std::size_t n_rg,
                                     std::int32_t rt_tiles, bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled() || n_rg == 0 || rt_tiles <= 0) {
    return false;
  }
  auto &m = runtime_mod();
  if (!m.ensure_init() || m.backend == nullptr) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_rg);
  const enzo::graph::KernelArg args[] = {
      enzo::graph::KernelArg::from(d_rg),
      enzo::graph::KernelArg::from(d_rt),
      enzo::graph::KernelArg::from(nb_i32),
      enzo::graph::KernelArg::from(rt_tiles),
  };
  if (!m.backend->launch_kernel(
          m.k_grav_rad_pres, enzo::graph::Dim3{static_cast<std::uint32_t>(rt_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args, 4u)) {
    return false;
  }
  if (do_sync && !m.backend->sync()) {
    return false;
  }
  ++g_stats.grav_rp_direct;
  return true;
#else
  (void)d_rg;
  (void)d_rt;
  (void)n_rg;
  (void)rt_tiles;
  (void)do_sync;
  return false;
#endif
}

}  // namespace enzo::sbc::runtime
