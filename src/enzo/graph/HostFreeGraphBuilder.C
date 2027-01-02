/***********************************************************************
/
/  SINGLE-SOURCE HOST-FREE SHARED COMMAND GRAPH RECORDER (SINGLE & W-CYCLE)
/
/  PURPOSE:
/    Records topology-independent Tier A CUDA WHILE/IF executable command
/    graphs (`SharedHfGraph` and `SharedHfWCycleGraph`) using
/    `GraphRecorder` and `emit_ppm_shared_indirect_sweep` from
/    `PpmGraphRecorder.h`, eliminating duplicated CFL/step/tail node
/    wiring between single-level and multi-level W-cycle execution.
/
************************************************************************/

#include "preincludes.h"

#include <algorithm>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoDevicePool.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphLaunchHelpers.h"
#include "graph/HostFreeInternal.h"
#include "graph/PpmGraphRecorder.h"

#if defined(ENZO_GPU_GRAPHS)

namespace enzo::graph::hf_internal {

namespace {

inline std::uint32_t hf_indirect_grid_blocks_256() noexcept {
  const int hw_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  return static_cast<std::uint32_t>(std::max(128, std::min(1024, 4 * hw_sms)));
}

inline std::uint32_t hf_indirect_grid_blocks_128() noexcept {
  const int hw_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  return static_cast<std::uint32_t>(std::max(256, std::min(2048, 8 * hw_sms)));
}

void record_hf_cfl_body(GraphRecorder &rec, const HfLeafKernelTable &kt, HfLeafLiveState *d_live,
                        const HfStepBind *d_bind, CondHandle wh, CondHandle sh, CondHandle th,
                        std::uint32_t g256) noexcept {
  const Dim3 grid256{g256, 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kOne{1u, 1u, 1u};
  const std::uint64_t wh_v = wh.value;
  const std::uint64_t sh_v = sh.value;
  const std::uint64_t th_v = th.value;

  rec.add_kernel(kt.init_cfl, kOne, kOne, 0u, d_live);
  rec.add_kernel(kt.cfl_mesh_hf, grid256, kBlk256, 0u, d_bind);
  rec.add_kernel(kt.cfl_part_hf, grid256, kBlk256, 0u, d_bind);
  rec.add_kernel(kt.clock_and_patch, kOne, kBlk256, 0u, d_live, wh_v, sh_v, th_v);
}

void record_hf_step_body(GraphRecorder &rec, const HfLeafKernelTable &kt,
                         const SharedHfGraphKey &key, HfLeafLiveState *d_live,
                         const HfStepBind *d_bind, const enzo::grav::MgGraphLiveBind *d_mg_bind,
                         const enzo::ppm::PpmGraphLiveBind *d_ppm_bind,
                         const enzo::cooling::HfCoolBind *d_cool_bind, CondHandle wh, CondHandle th,
                         std::uint32_t g256, std::uint32_t g128, bool wcycle_hybrid_mg) noexcept {
  const Dim3 grid256{g256, 1u, 1u};
  const Dim3 grid128{g128, 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kBlk128{128u, 1u, 1u};
  constexpr Dim3 kBlk1024{1024u, 1u, 1u};
  constexpr Dim3 kOne{1u, 1u, 1u};
  constexpr std::int32_t kIsSab = 1;

  if (key.self_grav) {
    rec.add_kernel(kt.pdf_zero_gmfp_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_dep_part_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_pgm1_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_bary_dep_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_ovl_add_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_comov_sub_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_pot_prolong_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.pdf_comf_copy_hf, grid256, kBlk256, 0u, d_bind);

    if (rec.ok() && key.mg_outer_launches > 0) {
      constexpr std::int32_t kScrSt = 1024;
      const bool emit_persist = (key.mg_use_persistent && key.mg_persist_teams > 0);
      const bool emit_static_persist = (key.mg_use_static_persistent && key.mg_static_teams > 0 &&
                                        static_cast<bool>(kt.mg_persist_1024_static_nowf_ind));
      const bool emit_generic_light =
          wcycle_hybrid_mg ? !key.mg_all_persistent : (!emit_persist && !emit_static_persist);
      if (!key.mg_all_persistent || emit_persist || emit_generic_light) {
        rec.add_kernel(kt.mg_zero_flags_ind, kOne, kOne, 0u, d_mg_bind);
      }
      if (emit_persist) {
        const KernelHandle mg_pk =
            key.mg_use_nowf ? kt.mg_persist_1024_nowf_ind : kt.mg_persist_1024_ind;
        const Dim3 pers_grid{static_cast<std::uint32_t>(key.mg_persist_teams), 1u, 1u};
        rec.add_kernel(mg_pk, pers_grid, kBlk1024, 0u, d_mg_bind, kScrSt);
      }
      if (emit_static_persist && (wcycle_hybrid_mg || !emit_persist)) {
        const Dim3 stat_grid{static_cast<std::uint32_t>(key.mg_static_teams), 1u, 1u};
        rec.add_kernel(kt.mg_persist_1024_static_nowf_ind, stat_grid, kBlk1024, 0u, d_mg_bind,
                       kScrSt);
      }
      if (emit_generic_light) {
        const KernelHandle mg_lp_k = key.mg_use_nowf ? kt.mg_light_1024_nowf : kt.mg_light_ind;
        const Dim3 mg_grid{static_cast<std::uint32_t>(key.mg_bucket_patches), 1u, 1u};
        for (int it = 0; rec.ok() && it < key.mg_outer_launches; ++it) {
          const std::int32_t it_arg = (it == 0) ? 0 : -1;
          const std::int32_t use_sh = (it == 0) ? 0 : 1;
          const std::int32_t wp = (it == 0) ? 0 : 1;
          rec.add_kernel(mg_lp_k, mg_grid, kBlk1024, 0u, d_mg_bind, it_arg, use_sh, kScrSt);
          rec.add_kernel(kt.mg_pot_shell_ind, grid256, kBlk256, 0u, d_mg_bind, wp);
          if (it + 1 < key.mg_outer_launches) {
            rec.add_kernel(kt.mg_step_iter_ind, kOne, kOne, 0u, d_mg_bind);
          }
        }
      }
    }

    rec.add_kernel(kt.grav_pot_grad_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.part_acc_gather_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.grav_rad_pres_hf, grid256, kBlk256, 0u, d_bind);
    rec.add_kernel(kt.sbc_prolong_hf, grid128, kBlk128, 0u, d_bind, kIsSab);
    rec.add_kernel(kt.sbc_sib_hf, grid256, kBlk256, 0u, d_bind, kIsSab);
  }

  // Zero subflux arena + single-source 3-axis indirect PPM_DE sweep.
  rec.add_kernel(kt.zero_slabs_hf, grid256, kBlk256, 0u, d_bind);
  PpmSharedIndirectSweepOpts ppm_opts{};
  ppm_opts.riemann_solver = key.riemann_solver;
  ppm_opts.run_prep_step = false;
  ppm_opts.has_copy_old = true;
  ppm_opts.init_pressure = true;
  ppm_opts.has_colors = key.ppm_colors;
  ppm_opts.dual_energy = key.ppm_de;
  ppm_opts.do_fb = key.ppm_fb;
  ppm_opts.has_subfaces = true;
  ppm_opts.allow_cond_fb = false;
  ppm_opts.g_256 = g256;
  ppm_opts.g_128 = g128;
  emit_ppm_shared_indirect_sweep(rec, kt.ppm_kt, d_ppm_bind, ppm_opts);

  // Particle KDK advance + RateCool + StarFilter + StarGate.
  rec.add_kernel(kt.part_adv_hf, grid256, kBlk256, 0u, d_bind);
  if (key.use_cool) {
    rec.add_kernel(kt.cool_r1_hf[key.cool_rslot], grid128, kBlk128, 0u, d_cool_bind);
    rec.add_kernel(kt.cool_r2_hf[key.cool_rslot], grid128, kBlk128, 0u, d_cool_bind);
  }
  if (key.use_star_filt) {
    rec.add_kernel(kt.star_filter_hf, grid256, kBlk256, 0u, d_bind);
  }
  const std::uint64_t wh_v = wh.value;
  const std::uint64_t th_v = th.value;
  rec.add_kernel(kt.star_gate, kOne, kOne, 0u, d_live, wh_v, th_v);
  if (!wcycle_hybrid_mg && key.use_comov) {
    rec.add_kernel(kt.comoving_h2_hf_step, grid256, kBlk256, 0u, d_bind);
  }
}

void record_hf_tail_body(GraphRecorder &rec, const HfLeafKernelTable &kt,
                         const SharedHfGraphKey &key, const HfStepBind *d_bind, std::uint32_t g256,
                         std::uint32_t g128) noexcept {
  const Dim3 grid256{g256, 1u, 1u};
  const Dim3 grid128{g128, 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kBlk128{128u, 1u, 1u};
  constexpr std::int32_t kIsSbc = 0;
  constexpr std::int32_t kIsUfg0 = 0;

  if (key.use_comov) {
    rec.add_kernel(kt.comoving_h2_hf, grid256, kBlk256, 0u, d_bind);
  }
  rec.add_kernel(kt.sbc_prolong_hf, grid128, kBlk128, 0u, d_bind, kIsSbc);
  rec.add_kernel(kt.sbc_restore_de_hf, grid256, kBlk256, 0u, d_bind);
  rec.add_kernel(kt.sbc_sib_hf, grid256, kBlk256, 0u, d_bind, kIsSbc);
  rec.add_kernel(kt.flux_add_hf, grid256, kBlk256, 0u, d_bind, kIsUfg0);
}

}  // namespace

SharedHfGraph *ensure_shared_hf_graph(GpuGraphBackend *be, const HfLeafKernelTable &kt,
                                      std::vector<std::unique_ptr<SharedHfGraph>> &cache,
                                      const SharedHfGraphKey &key,
                                      std::uint64_t &epochs_built_out) {
  for (auto &up : cache) {
    if (up && up->valid && up->be == be && up->key == key) {
      return up.get();
    }
  }
  auto sg = std::make_unique<SharedHfGraph>();
  sg->be = be;
  sg->key = key;
  auto &bp = sg->bind_pack.emplace();
  sg->sl_live = bp.reserve<HfLeafLiveState>(1);
  sg->sl_bind = bp.reserve<HfStepBind>(1);
  sg->sl_mg_bind = bp.reserve<enzo::grav::MgGraphLiveBind>(1);
  sg->sl_ppm_bind = bp.reserve<enzo::ppm::PpmGraphLiveBind>(1);
  sg->sl_cool_bind = bp.reserve<enzo::cooling::HfCoolBind>(1);
  bp.allocate();
  sg->d_live = bp.device_ptr(sg->sl_live);
  sg->d_bind = bp.device_ptr(sg->sl_bind);
  sg->d_mg_bind = bp.device_ptr(sg->sl_mg_bind);
  sg->d_ppm_bind = bp.device_ptr(sg->sl_ppm_bind);
  sg->d_cool_bind = bp.device_ptr(sg->sl_cool_bind);

  GraphHandle root{};
  if (!be->create_graph(root)) {
    return nullptr;
  }
  CondHandle wh{}, sh{}, th{};
  bool ok = be->create_conditional_handle(root, 1u, wh) &&
            be->create_conditional_handle(root, 0u, sh) &&
            be->create_conditional_handle(root, 0u, th);

  const std::uint32_t g256 = hf_indirect_grid_blocks_256();
  const std::uint32_t g128 = hf_indirect_grid_blocks_128();
  constexpr Dim3 kOne{1u, 1u, 1u};

  if (ok) {
    GraphRecorder root_rec(be, root);
    GraphRecorder w_rec = root_rec.add_while_node(wh);
    record_hf_cfl_body(w_rec, kt, sg->d_live, sg->d_bind, wh, sh, th, g256);

    // Sibling IF(step_handle): PDF -> MG -> Grav/SAB -> PPM -> PartAdv -> Cool -> StarFilter.
    GraphRecorder s_rec = w_rec.add_if_node(sh);
    record_hf_step_body(s_rec, kt, key, sg->d_live, sg->d_bind, sg->d_mg_bind, sg->d_ppm_bind,
                        sg->d_cool_bind, wh, th, g256, g128, /*wcycle_hybrid_mg=*/false);
    if (!s_rec.ok()) {
      w_rec.fail();
    }

    // Sibling IF(tail_handle): Comoving -> SBC_Parent -> RestoreDE -> SBC_Sib -> FluxAdd -> Clock.
    GraphRecorder t_rec = w_rec.add_if_node(th);
    record_hf_tail_body(t_rec, kt, key, sg->d_bind, g256, g128);
    const std::uint64_t wh_v = wh.value;
    t_rec.add_kernel(kt.advance_clock, kOne, kOne, 0u, sg->d_live, wh_v);
    if (!t_rec.ok()) {
      w_rec.fail();
    }

    ok = root_rec.ok() && w_rec.ok();
  }

  if (ok) {
    ok = be->instantiate(root, sg->exec);
  }
  be->destroy_graph(root);
  if (!ok) {
    return nullptr;
  }
  sg->valid = true;
  ++epochs_built_out;
  SharedHfGraph *raw = sg.get();
  cache.push_back(std::move(sg));
  return raw;
}

SharedHfWCycleGraph *ensure_shared_hf_wcycle_graph(
    GpuGraphBackend *be, const HfLeafKernelTable &kt,
    std::vector<std::unique_ptr<SharedHfWCycleGraph>> &cache, const SharedHfGraphKey &key,
    std::uint64_t &epochs_built_out) {
  for (auto &up : cache) {
    if (up && up->valid && up->be == be && up->key == key) {
      return up.get();
    }
  }
  auto wg = std::make_unique<SharedHfWCycleGraph>();
  wg->be = be;
  wg->key = key;
  auto &bp = wg->bind_pack.emplace();
  wg->sl_wstate = bp.reserve<HfWCycleState>(1);
  wg->sl_live = bp.reserve<HfLeafLiveState>(1);
  wg->sl_bind = bp.reserve<HfStepBind>(1);
  wg->sl_mg_bind = bp.reserve<enzo::grav::MgGraphLiveBind>(1);
  wg->sl_ppm_bind = bp.reserve<enzo::ppm::PpmGraphLiveBind>(1);
  wg->sl_cool_bind = bp.reserve<enzo::cooling::HfCoolBind>(1);
  wg->sl_lvl_live = bp.reserve<HfLeafLiveState>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  wg->sl_lvl_bind = bp.reserve<HfStepBind>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  wg->sl_lvl_mg_bind =
      bp.reserve<enzo::grav::MgGraphLiveBind>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  wg->sl_lvl_cool_bind =
      bp.reserve<enzo::cooling::HfCoolBind>(static_cast<std::size_t>(kHfWCycleMaxLevels));
  bp.allocate();
  wg->d_wstate = bp.device_ptr(wg->sl_wstate);
  wg->d_live = bp.device_ptr(wg->sl_live);
  wg->d_bind = bp.device_ptr(wg->sl_bind);
  wg->d_mg_bind = bp.device_ptr(wg->sl_mg_bind);
  wg->d_ppm_bind = bp.device_ptr(wg->sl_ppm_bind);
  wg->d_cool_bind = bp.device_ptr(wg->sl_cool_bind);
  wg->d_lvl_live = bp.device_ptr(wg->sl_lvl_live);
  wg->d_lvl_bind = bp.device_ptr(wg->sl_lvl_bind);
  wg->d_lvl_mg_bind = bp.device_ptr(wg->sl_lvl_mg_bind);
  wg->d_lvl_cool_bind = bp.device_ptr(wg->sl_lvl_cool_bind);

  GraphHandle root{};
  if (!be->create_graph(root)) {
    return nullptr;
  }
  CondHandle wh{}, init_h{}, cfl_h{}, step_h{}, tail_h{}, ufg_h{};
  bool ok = be->create_conditional_handle(root, 1u, wh) &&
            be->create_conditional_handle(root, 0u, init_h) &&
            be->create_conditional_handle(root, 0u, cfl_h) &&
            be->create_conditional_handle(root, 0u, step_h) &&
            be->create_conditional_handle(root, 0u, tail_h) &&
            be->create_conditional_handle(root, 0u, ufg_h);

  const std::uint32_t g256 = hf_indirect_grid_blocks_256();
  const std::uint32_t g128 = hf_indirect_grid_blocks_128();
  const Dim3 grid256{g256, 1u, 1u};
  const Dim3 grid128{g128, 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kBlk128{128u, 1u, 1u};
  constexpr Dim3 kBlk64{64u, 1u, 1u};
  constexpr Dim3 kOne{1u, 1u, 1u};
  constexpr std::int32_t kIsSbc = 0;
  constexpr std::int32_t kIsUfg1 = 1;

  if (ok) {
    GraphRecorder root_rec(be, root);
    GraphRecorder w_rec = root_rec.add_while_node(wh);
    const std::uint64_t wh_v = wh.value;
    const std::uint64_t ih_v = init_h.value;
    const std::uint64_t ch_v = cfl_h.value;
    const std::uint64_t sh_v = step_h.value;
    const std::uint64_t th_v = tail_h.value;
    const std::uint64_t uh_v = ufg_h.value;
    w_rec.add_kernel(kt.wcycle_dispatch, kOne, kBlk128, 0u, wg->d_wstate, wh_v, ih_v, ch_v, sh_v,
                     th_v, uh_v);

    // Sibling 1: IF(init_h) -> Phase 0 Step-2 ClearBoundaryFluxes + SetBoundaryConditions.
    GraphRecorder i_rec = w_rec.add_if_node(init_h);
    i_rec.add_kernel(kt.zero_bf_hf, grid256, kBlk256, 0u, wg->d_bind);
    i_rec.add_kernel(kt.sbc_prolong_hf, grid128, kBlk128, 0u, wg->d_bind, kIsSbc);
    i_rec.add_kernel(kt.sbc_restore_de_hf, grid256, kBlk256, 0u, wg->d_bind);
    i_rec.add_kernel(kt.sbc_sib_hf, grid256, kBlk256, 0u, wg->d_bind, kIsSbc);
    if (!i_rec.ok()) {
      w_rec.fail();
    }

    // Sibling 2: IF(cfl_h) -> Phase 1 CFL + clock_and_patch.
    GraphRecorder c_rec = w_rec.add_if_node(cfl_h);
    record_hf_cfl_body(c_rec, kt, wg->d_live, wg->d_bind, wh, step_h, tail_h, g256);
    if (!c_rec.ok()) {
      w_rec.fail();
    }

    // Sibling 3: IF(step_h) -> Full physics step body.
    GraphRecorder s_rec = w_rec.add_if_node(step_h);
    record_hf_step_body(s_rec, kt, key, wg->d_live, wg->d_bind, wg->d_mg_bind, wg->d_ppm_bind,
                        wg->d_cool_bind, wh, tail_h, g256, g128, /*wcycle_hybrid_mg=*/true);
    if (!s_rec.ok()) {
      w_rec.fail();
    }

    // Sibling 4: IF(tail_h) -> Comov -> SBC -> FluxAdd(is_ufg=0) -> wcycle_after_tail.
    GraphRecorder t_rec = w_rec.add_if_node(tail_h);
    record_hf_tail_body(t_rec, kt, key, wg->d_bind, g256, g128);
    t_rec.add_kernel(kt.wcycle_after_tail, kOne, kOne, 0u, wg->d_wstate, wh_v);
    if (!t_rec.ok()) {
      w_rec.fail();
    }

    // Sibling 5: IF(ufg_h) -> Phase 2 UFG_Flux (BF + 12 waves) -> UFG_Proj -> FluxAdd(ufg).
    GraphRecorder u_rec = w_rec.add_if_node(ufg_h);
    u_rec.add_kernel(kt.ufg_bf_pass_hf, grid256, kBlk64, 0u, wg->d_bind);
    for (std::int32_t w = 0; u_rec.ok() && w < 12; ++w) {
      u_rec.add_kernel(kt.ufg_cell_wave_hf, grid256, kBlk64, 0u, wg->d_bind, w);
    }
    u_rec.add_kernel(kt.ufg_proj_restrict_hf, grid256, kBlk256, 0u, wg->d_bind);
    u_rec.add_kernel(kt.ufg_proj_post_hf, grid256, kBlk256, 0u, wg->d_bind);
    u_rec.add_kernel(kt.flux_add_hf, grid256, kBlk256, 0u, wg->d_bind, kIsUfg1);
    u_rec.add_kernel(kt.wcycle_after_ufg, kOne, kOne, 0u, wg->d_wstate, wh_v);
    if (!u_rec.ok()) {
      w_rec.fail();
    }

    ok = root_rec.ok() && w_rec.ok();
  }

  if (ok) {
    ok = be->instantiate(root, wg->exec);
  }
  be->destroy_graph(root);
  if (!ok) {
    return nullptr;
  }
  wg->valid = true;
  ++epochs_built_out;
  SharedHfWCycleGraph *raw = wg.get();
  cache.push_back(std::move(wg));
  return raw;
}

}  // namespace enzo::graph::hf_internal

#endif  // ENZO_GPU_GRAPHS
