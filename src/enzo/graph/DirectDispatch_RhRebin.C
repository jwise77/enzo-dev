/***********************************************************************
/
/  DIRECT DISPATCHERS: REBUILD HIERARCHY & PARTICLE REBINNING
/
************************************************************************/

#include "graph/DirectBlobRegistry.h"
#include "graph/SbcGraphRuntime.h"

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <utility>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "graph/GraphLaunchHelpers.h"

namespace enzo::sbc::runtime {

#if defined(ENZO_GPU_GRAPHS)
namespace {

enzo::device_pool::MappedDeviceErrorFlag g_ifv_err_flag{};

void release_rh_rebin_resources() noexcept {
  g_ifv_err_flag.release();
}

void register_rh_cleanup_once() noexcept {
  static std::once_flag once;
  std::call_once(once, []() { detail::register_internal_cleanup(&release_rh_rebin_resources); });
}

bool launch_dilate_3d_passes(enzo::graph::GpuGraphBackend *be,
                             const enzo::rh_dev::FlagGridDesc *d_gp, const std::int32_t *d_tx_off,
                             const std::int32_t *d_ty_off, const std::int32_t *d_tz_off, int nloc,
                             int b, std::int32_t n_tx_tiles, std::int32_t n_ty_tiles,
                             std::int32_t n_tz_tiles, const std::uint8_t *d_in, std::uint8_t *d_tx,
                             std::uint8_t *d_ty, std::uint8_t *d_out,
                             bool sync_on_first_fail) noexcept {
  using detail::DirectKernelId;
  const std::int32_t nl_i32 = static_cast<std::int32_t>(nloc);
  const std::int32_t b_i32 = static_cast<std::int32_t>(b);
  const enzo::graph::Dim3 block{64u, 1u, 1u};
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kRhDilateX),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(n_tx_tiles), 1u, 1u},
                                 block, 0u, d_gp, d_tx_off, nl_i32, n_tx_tiles, b_i32, d_in,
                                 d_tx)) {
    if (sync_on_first_fail) {
      be->sync();
    }
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kRhDilateY),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(n_ty_tiles), 1u, 1u},
                                 block, 0u, d_gp, d_ty_off, nl_i32, n_ty_tiles, b_i32, d_tx,
                                 d_ty)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kRhDilateZ),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(n_tz_tiles), 1u, 1u},
                                 block, 0u, d_gp, d_tz_off, nl_i32, n_tz_tiles, b_i32, d_ty,
                                 d_out)) {
    be->sync();
    return false;
  }
  return true;
}

}  // namespace
#endif  // ENZO_GPU_GRAPHS

bool try_launch_rh_copy_zones_direct([[maybe_unused]] void *d_pack,
                                     [[maybe_unused]] const void *h_pack,
                                     [[maybe_unused]] std::size_t h2d_bytes,
                                     [[maybe_unused]] const enzo::rh_dev::CopyZoneBoxDesc *d_boxes,
                                     [[maybe_unused]] const std::int32_t *d_toffs,
                                     [[maybe_unused]] std::size_t n_boxes,
                                     [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (d_boxes == nullptr || d_toffs == nullptr || n_boxes == 0 || total_tiles <= 0 ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_pack, h_pack, h2d_bytes)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_boxes);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kRhCopyZones),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_boxes, d_toffs, nb_i32,
                                 total_tiles)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhCopyDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_dilate_3d_direct(
    [[maybe_unused]] const enzo::rh_dev::FlagGridDesc *d_gp,
    [[maybe_unused]] const std::int32_t *d_tx_off, [[maybe_unused]] const std::int32_t *d_ty_off,
    [[maybe_unused]] const std::int32_t *d_tz_off, [[maybe_unused]] int nloc,
    [[maybe_unused]] int b, [[maybe_unused]] std::int32_t n_tx_tiles,
    [[maybe_unused]] std::int32_t n_ty_tiles, [[maybe_unused]] std::int32_t n_tz_tiles,
    [[maybe_unused]] const std::uint8_t *d_pad, [[maybe_unused]] std::uint8_t *d_tx,
    [[maybe_unused]] std::uint8_t *d_ty, [[maybe_unused]] std::uint8_t *d_dilated) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (d_gp == nullptr || d_tx_off == nullptr || d_ty_off == nullptr || d_tz_off == nullptr ||
      nloc <= 0 || n_tx_tiles <= 0 || n_ty_tiles <= 0 || n_tz_tiles <= 0 ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  if (!launch_dilate_3d_passes(be, d_gp, d_tx_off, d_ty_off, d_tz_off, nloc, b, n_tx_tiles,
                               n_ty_tiles, n_tz_tiles, d_pad, d_tx, d_ty, d_dilated, false)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhDilateDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_ifv_prolong_direct(
    [[maybe_unused]] void *d_pack, [[maybe_unused]] const void *h_pack,
    [[maybe_unused]] std::size_t h2d_bytes, [[maybe_unused]] const enzo::rh_dev::IfvSubDesc *d_subs,
    [[maybe_unused]] const enzo::rh_dev::IfvFieldMeta *d_metas,
    [[maybe_unused]] const enzo::rh_dev::IfvBatchTilePOD *d_t1, [[maybe_unused]] std::size_t n_t1,
    [[maybe_unused]] const enzo::rh_dev::IfvBatchTilePOD *d_t2, [[maybe_unused]] std::size_t n_t2,
    [[maybe_unused]] std::int32_t *d_err, [[maybe_unused]] std::int32_t *h_err_pinned,
    [[maybe_unused]] Real tiny_val, [[maybe_unused]] Real eps_denom) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if ((n_t1 == 0 && n_t2 == 0) || d_subs == nullptr || d_metas == nullptr || d_err == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_pack, h_pack, h2d_bytes)) {
    return false;
  }
  register_rh_cleanup_once();
  g_ifv_err_flag.ensure(enzo::target::target_device());
  const bool use_zc_err = g_ifv_err_flag.is_zero_copy() && enzo::graph::async_pipeline_enabled();
  std::int32_t *const err_dev = use_zc_err ? g_ifv_err_flag.device_ptr() : d_err;
  if (use_zc_err) {
    if (const std::int32_t prev_err = g_ifv_err_flag.read_and_clear(); prev_err != 0) {
      if (h_err_pinned != nullptr) {
        *h_err_pinned = prev_err;
      }
      be->sync();
      return true;
    }
  }
  if (n_t1 > 0 && d_t1 != nullptr) {
    const std::int32_t nt1_i32 = static_cast<std::int32_t>(n_t1);
    if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kIfvProlongK1),
                                   enzo::graph::Dim3{static_cast<std::uint32_t>(n_t1), 1u, 1u},
                                   enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_subs, d_metas, d_t1,
                                   nt1_i32, err_dev, tiny_val, eps_denom)) {
      be->sync();
      return false;
    }
  }
  if (n_t2 > 0 && d_t2 != nullptr) {
    const std::int32_t nt2_i32 = static_cast<std::int32_t>(n_t2);
    if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kIfvProlongK2),
                                   enzo::graph::Dim3{static_cast<std::uint32_t>(n_t2), 1u, 1u},
                                   enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_subs, d_metas, d_t2,
                                   nt2_i32)) {
      be->sync();
      return false;
    }
  }
  if (use_zc_err) {
    if (h_err_pinned != nullptr) {
      *h_err_pinned = g_ifv_err_flag.read_and_clear();
    }
  } else {
    if (!detail::stage_d2h(be, h_err_pinned, d_err, sizeof(std::int32_t))) {
      be->sync();
      return false;
    }
    if (!enzo::graph::finish_direct_launch(be, true)) {
      return false;
    }
  }
  detail::record_stat(detail::DirectStatId::kRhIfvDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_pmff_flag_direct(
    [[maybe_unused]] void *d_pmff_base, [[maybe_unused]] std::size_t pmff_bytes,
    [[maybe_unused]] void *d_pack, [[maybe_unused]] const void *h_pack,
    [[maybe_unused]] std::size_t pack_bytes, [[maybe_unused]] const Coord *px,
    [[maybe_unused]] const Coord *py, [[maybe_unused]] const Coord *pz,
    [[maybe_unused]] const Real *pm, [[maybe_unused]] const int *ptype,
    [[maybe_unused]] const int *pgidx,
    [[maybe_unused]] const enzo::part_dev::PmffRankGridDescPOD *d_descs,
    [[maybe_unused]] const enzo::part_dev::StarFilterTilePOD *d_wt,
    [[maybe_unused]] std::size_t n_wtiles, [[maybe_unused]] std::int32_t *d_any,
    [[maybe_unused]] std::int32_t *h_any_out, [[maybe_unused]] std::size_t n_descs,
    [[maybe_unused]] int lvl_begin, [[maybe_unused]] int n_lvl, [[maybe_unused]] int g_first,
    [[maybe_unused]] int num_store_lvl_grids, [[maybe_unused]] int deleted_type,
    [[maybe_unused]] Real thresh4, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (d_pmff_base == nullptr || pmff_bytes == 0u || d_descs == nullptr || d_wt == nullptr ||
      n_wtiles == 0u || d_any == nullptr || (do_sync && h_any_out == nullptr) || n_descs == 0u ||
      n_lvl <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!be->memset_d8_async(d_pmff_base, 0u, pmff_bytes)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_pack, h_pack, pack_bytes)) {
    return false;
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(num_store_lvl_grids);
  const std::int32_t dt_i32 = static_cast<std::int32_t>(deleted_type);
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kPmffDepRank),
                                 enzo::graph::make_grid_1d(static_cast<std::size_t>(n_lvl), 256u),
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, px, py, pz, pm, ptype, pgidx,
                                 d_descs, lb_i32, nl_i32, gf_i32, ng_i32, dt_i32)) {
    return false;
  }
  const std::int32_t nwt_i32 = static_cast<std::int32_t>(n_wtiles);
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kPmffThreshBits),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(n_wtiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_wt, nwt_i32, d_descs, d_any,
                                 thresh4)) {
    return false;
  }
  if (do_sync) {
    if (!detail::stage_d2h(be, h_any_out, d_any, n_descs * sizeof(std::int32_t))) {
      be->sync();
      return false;
    }
  }
  if (!enzo::graph::finish_direct_launch(be, /*force_sync=*/do_sync)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhPmffDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_flag_chain_direct(
    [[maybe_unused]] void *d_pack, [[maybe_unused]] const void *h_pack,
    [[maybe_unused]] std::size_t pack_bytes, [[maybe_unused]] std::uint8_t *d_act,
    [[maybe_unused]] std::size_t total_act_bytes, [[maybe_unused]] std::uint8_t *d_act_raw,
    [[maybe_unused]] std::uint8_t *d_leg_tx, [[maybe_unused]] std::uint8_t *d_leg_ty,
    [[maybe_unused]] const enzo::rh_dev::FlagGridDesc *d_grids,
    [[maybe_unused]] const std::int32_t *d_t1, [[maybe_unused]] std::int32_t n_t1_tiles,
    [[maybe_unused]] const std::int32_t *d_t2, [[maybe_unused]] std::int32_t n_t2_tiles,
    [[maybe_unused]] const std::int32_t *d_ltx, [[maybe_unused]] std::int32_t n_ltx_tiles,
    [[maybe_unused]] const std::int32_t *d_lty, [[maybe_unused]] std::int32_t n_lty_tiles,
    [[maybe_unused]] const std::int32_t *d_ltz, [[maybe_unused]] std::int32_t n_ltz_tiles,
    [[maybe_unused]] int nloc, [[maybe_unused]] bool do_legacy_dilate,
    [[maybe_unused]] const std::uint32_t *d_bits,
    [[maybe_unused]] const enzo::rh_dev::StaticBoxDesc *d_stboxes,
    [[maybe_unused]] const enzo::rh_dev::GpuFlagForbBoxDesc *d_forb, [[maybe_unused]] int *d_counts,
    [[maybe_unused]] int *h_counts_out, [[maybe_unused]] const enzo::rh_dev::RhFlagK1Params &k1_prm,
    [[maybe_unused]] const enzo::rh_dev::RhFlagK2Params &k2_prm) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nloc <= 0 || d_grids == nullptr || d_act == nullptr || d_act_raw == nullptr ||
      d_counts == nullptr || h_counts_out == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  if (total_act_bytes > 0u && !be->memset_d8_async(d_act, 0u, total_act_bytes)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_pack, h_pack, pack_bytes)) {
    return false;
  }
  const std::int32_t nl_i32 = static_cast<std::int32_t>(nloc);
  if (n_t1_tiles > 0) {
    if (!enzo::graph::launch_typed(
            be, detail::kernel(DirectKernelId::kRhFlagK1),
            enzo::graph::Dim3{static_cast<std::uint32_t>(n_t1_tiles), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_grids, d_t1, nl_i32, n_t1_tiles, d_bits,
            d_act_raw, k1_prm)) {
      return false;
    }
  }
  if (do_legacy_dilate && n_ltz_tiles > 0) {
    if (!launch_dilate_3d_passes(be, d_grids, d_ltx, d_lty, d_ltz, nloc, k1_prm.nbuf, n_ltx_tiles,
                                 n_lty_tiles, n_ltz_tiles, d_act_raw, d_leg_tx, d_leg_ty, d_act,
                                 true)) {
      return false;
    }
  }
  if (n_t2_tiles > 0) {
    if (!enzo::graph::launch_typed(
            be, detail::kernel(DirectKernelId::kRhFlagK2),
            enzo::graph::Dim3{static_cast<std::uint32_t>(n_t2_tiles), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_grids, d_t2, nl_i32, n_t2_tiles, d_stboxes,
            d_forb, d_act, d_counts, k2_prm)) {
      be->sync();
      return false;
    }
  }
  const std::size_t cnt_bytes = static_cast<std::size_t>(nloc) * sizeof(int);
  if (!detail::stage_d2h(be, h_counts_out, d_counts, cnt_bytes)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhFlagDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_subtree_complete_direct(
    [[maybe_unused]] void *d_roots_dst, [[maybe_unused]] const void *h_roots_src,
    [[maybe_unused]] std::size_t roots_bytes, [[maybe_unused]] const std::uint8_t *d_act,
    [[maybe_unused]] const enzo::rh_dev::GpuSubtreeNode *d_roots, [[maybe_unused]] int num_boxes,
    [[maybe_unused]] const enzo::rh_dev::GpuSubtreeParams &prm,
    [[maybe_unused]] enzo::rh_dev::GpuSubtreeNode *d_q_all, [[maybe_unused]] int *d_sig_all,
    [[maybe_unused]] int *d_d2_all, [[maybe_unused]] int *d_out_cnt,
    [[maybe_unused]] void *h_dl_dst, [[maybe_unused]] const void *d_dl_src,
    [[maybe_unused]] std::size_t dl_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (num_boxes <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kern = detail::kernel(detail::DirectKernelId::kRhSubtreeComplete);
  if (!kern) {
    return false;
  }
  if (!detail::stage_h2d(be, d_roots_dst, h_roots_src, roots_bytes)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(num_boxes);
  if (!enzo::graph::launch_typed(be, kern,
                                 enzo::graph::make_grid_1d(static_cast<std::size_t>(num_boxes), 4u),
                                 enzo::graph::Dim3{128u, 1u, 1u}, 0u, d_act, d_roots, nb_i32, prm,
                                 d_q_all, d_sig_all, d_d2_all, d_out_cnt)) {
    be->sync();
    return false;
  }
  if (!detail::stage_d2h(be, h_dl_dst, d_dl_src, dl_bytes)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhSubDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_proto_box_sig_direct(
    [[maybe_unused]] void *d_in_dst, [[maybe_unused]] const void *h_in_src,
    [[maybe_unused]] std::size_t in_bytes, [[maybe_unused]] const std::uint8_t *d_act,
    [[maybe_unused]] const enzo::rh_dev::GpuProtoBoxDesc *d_boxes,
    [[maybe_unused]] const std::int32_t *d_team_offs, [[maybe_unused]] int num_boxes,
    [[maybe_unused]] int total_teams, [[maybe_unused]] int *d_sigs,
    [[maybe_unused]] bool need_zero_sigs, [[maybe_unused]] void *h_sigs_dst,
    [[maybe_unused]] std::size_t sig_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (num_boxes <= 0 || total_teams <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kern = detail::kernel(detail::DirectKernelId::kRhProtoBoxSig);
  if (!kern) {
    return false;
  }
  if (!detail::stage_h2d(be, d_in_dst, h_in_src, in_bytes)) {
    return false;
  }
  if (need_zero_sigs && sig_bytes > 0u && !be->memset_d8_async(d_sigs, 0u, sig_bytes)) {
    be->sync();
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(num_boxes);
  const std::int32_t tt_i32 = static_cast<std::int32_t>(total_teams);
  if (!enzo::graph::launch_typed(be, kern,
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_teams), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_act, d_boxes, d_team_offs,
                                 nb_i32, tt_i32, d_sigs)) {
    be->sync();
    return false;
  }
  if (!detail::stage_d2h(be, h_sigs_dst, d_sigs, sig_bytes)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhSigDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_permute_direct([[maybe_unused]] const enzo::part_dev::RebinPermuteArgs &args,
                                     [[maybe_unused]] void *h_dl_dst,
                                     [[maybe_unused]] const void *d_dl_src,
                                     [[maybe_unused]] std::size_t dl_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (args.n_new <= 0 || args.d_stage_a == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const enzo::graph::Dim3 grid =
      enzo::graph::make_grid_1d(static_cast<std::size_t>(args.n_new), 256u);
  const enzo::graph::Dim3 block{256u, 1u, 1u};
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kRebinGatherLocal), grid, block,
                                 0u, args)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kRebinWriteback), grid, block,
                                 0u, args)) {
    be->sync();
    return false;
  }
  const bool need_dl =
      (dl_bytes > 0u && h_dl_dst != nullptr && d_dl_src != nullptr && h_dl_dst != d_dl_src);
  if (need_dl && !detail::stage_d2h(be, h_dl_dst, d_dl_src, dl_bytes)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, need_dl)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinPermDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_classify_direct(
    [[maybe_unused]] void *d_stage_dst, [[maybe_unused]] const void *h_stage_src,
    [[maybe_unused]] std::size_t stage_bytes,
    [[maybe_unused]] const enzo::rebin_dev::RebinClassifyArgs &args,
    [[maybe_unused]] void *h_dl_dst, [[maybe_unused]] const void *d_dl_src,
    [[maybe_unused]] std::size_t dl_bytes, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (args.n_cls_blocks <= 0 || args.n_suf <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kern = detail::kernel(detail::DirectKernelId::kRebinClassifyWarp);
  if (!kern) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage_dst, h_stage_src, stage_bytes)) {
    return false;
  }
  if (!enzo::graph::launch_typed(
          be, kern, enzo::graph::Dim3{static_cast<std::uint32_t>(args.n_cls_blocks), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args)) {
    be->sync();
    return false;
  }
  if (!detail::stage_d2h(be, h_dl_dst, d_dl_src, dl_bytes)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, /*force_sync=*/do_sync)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinClsDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_inplace_collapse_direct(
    [[maybe_unused]] void *d_stage_dst, [[maybe_unused]] const void *h_stage_src,
    [[maybe_unused]] std::size_t stage_bytes,
    [[maybe_unused]] const enzo::rebin_dev::RebinInplaceCollapseArgs &args,
    [[maybe_unused]] void *h_dl_dst, [[maybe_unused]] const void *d_dl_src,
    [[maybe_unused]] std::size_t dl_bytes) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (args.n_cls_blocks <= 0 || args.n_suf <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kern = detail::kernel(detail::DirectKernelId::kRebinInplaceCollapse);
  if (!kern) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage_dst, h_stage_src, stage_bytes)) {
    return false;
  }
  if (!enzo::graph::launch_typed(
          be, kern, enzo::graph::Dim3{static_cast<std::uint32_t>(args.n_cls_blocks), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, args)) {
    be->sync();
    return false;
  }
  if (!detail::stage_d2h(be, h_dl_dst, d_dl_src, dl_bytes)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinClsDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_histogram_direct(
    [[maybe_unused]] void *d_gprocs_dst, [[maybe_unused]] const void *h_gprocs_src,
    [[maybe_unused]] std::size_t gprocs_bytes, [[maybe_unused]] int beff, [[maybe_unused]] int n_in,
    [[maybe_unused]] int clen, [[maybe_unused]] int G, [[maybe_unused]] int check_remote,
    [[maybe_unused]] int my_proc, [[maybe_unused]] const int *d_dst,
    [[maybe_unused]] const int *d_gprocs, [[maybe_unused]] int *d_bhist,
    [[maybe_unused]] int *d_gcnts, [[maybe_unused]] int *d_brem, [[maybe_unused]] int *h_gcnts_out,
    [[maybe_unused]] int *h_brem_out, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (beff <= 0 || G <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto k_fused = detail::kernel(DirectKernelId::kRebinHistFused1blk);
  const auto k_warp = detail::kernel(DirectKernelId::kRebinHistWarp);
  const auto k_scan = detail::kernel(DirectKernelId::kRebinColScan);
  if (!k_fused || !k_warp || !k_scan) {
    return false;
  }
  if (!detail::stage_h2d(be, d_gprocs_dst, h_gprocs_src, gprocs_bytes)) {
    return false;
  }
  const std::int32_t beff_i32 = static_cast<std::int32_t>(beff);
  const std::int32_t nin_i32 = static_cast<std::int32_t>(n_in);
  const std::int32_t clen_i32 = static_cast<std::int32_t>(clen);
  const std::int32_t G_i32 = static_cast<std::int32_t>(G);
  const std::int32_t cr_i32 = static_cast<std::int32_t>(check_remote);
  const std::int32_t mp_i32 = static_cast<std::int32_t>(my_proc);
  const enzo::graph::Dim3 block{256u, 1u, 1u};
  const int n_hist_blocks = (beff + 7) / 8;
  if (n_hist_blocks == 1) {
    if (!enzo::graph::launch_typed(be, k_fused, enzo::graph::Dim3{1u, 1u, 1u}, block, 0u, beff_i32,
                                   nin_i32, clen_i32, G_i32, cr_i32, mp_i32, d_dst, d_gprocs,
                                   d_bhist, d_gcnts, d_brem)) {
      be->sync();
      return false;
    }
  } else {
    if (!enzo::graph::launch_typed(
            be, k_warp, enzo::graph::Dim3{static_cast<std::uint32_t>(n_hist_blocks), 1u, 1u}, block,
            0u, beff_i32, nin_i32, clen_i32, G_i32, cr_i32, mp_i32, d_dst, d_gprocs, d_bhist,
            d_brem)) {
      be->sync();
      return false;
    }
    if (!enzo::graph::launch_typed(be, k_scan,
                                   enzo::graph::make_grid_1d(static_cast<std::size_t>(G), 256u),
                                   block, 0u, G_i32, beff_i32, d_bhist, d_gcnts)) {
      be->sync();
      return false;
    }
  }
  if (!detail::stage_d2h(be, h_gcnts_out, d_gcnts, static_cast<std::size_t>(G) * sizeof(int))) {
    be->sync();
    return false;
  }
  if (check_remote != 0 &&
      !detail::stage_d2h(be, h_brem_out, d_brem, static_cast<std::size_t>(beff) * sizeof(int))) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, /*force_sync=*/do_sync)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinHistDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_stage_a_and_sort_direct(
    [[maybe_unused]] void *d_cstage_dst, [[maybe_unused]] const void *h_cstage_src,
    [[maybe_unused]] std::size_t upload_bytes, [[maybe_unused]] bool single_grid_no_recv,
    [[maybe_unused]] bool need_stage_a_scatter, [[maybe_unused]] int beff,
    [[maybe_unused]] int clen, [[maybe_unused]] int n_in, [[maybe_unused]] int G,
    [[maybe_unused]] int check_remote, [[maybe_unused]] int my_proc,
    [[maybe_unused]] const int *d_dst, [[maybe_unused]] const int *d_dlbase,
    [[maybe_unused]] const int *d_gprocs, [[maybe_unused]] int *d_bhist,
    [[maybe_unused]] int *d_stage_a, [[maybe_unused]] const std::uint32_t *d_umk,
    [[maybe_unused]] int num_med, [[maybe_unused]] const enzo::rebin_dev::MedSortGridDescPOD *d_md,
    [[maybe_unused]] std::uint64_t *d_med_pa, [[maybe_unused]] std::uint64_t *d_med_pb,
    [[maybe_unused]] int *d_mhist, [[maybe_unused]] int num_big,
    [[maybe_unused]] int total_big_warps, [[maybe_unused]] int global_max_big_shift,
    [[maybe_unused]] const enzo::rebin_dev::BigSortGridDescPOD *d_bd,
    [[maybe_unused]] const int *d_bwg, [[maybe_unused]] std::uint64_t *d_big_pa,
    [[maybe_unused]] std::uint64_t *d_big_pb, [[maybe_unused]] int *d_rhist,
    [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (!detail::acquire_runtime(be)) {
    return false;
  }
  const auto k_id = detail::kernel(DirectKernelId::kRebinStageAIdentity);
  const auto k_sc = detail::kernel(DirectKernelId::kRebinStageAScatter);
  const auto k_med = detail::kernel(DirectKernelId::kRebinMedRadixSort);
  const auto k_bp = detail::kernel(DirectKernelId::kRebinBigPack);
  const auto k_bh = detail::kernel(DirectKernelId::kRebinBigHist);
  const auto k_bs = detail::kernel(DirectKernelId::kRebinBigScan);
  const auto k_bsc = detail::kernel(DirectKernelId::kRebinBigScatter);
  const auto k_bu = detail::kernel(DirectKernelId::kRebinBigUnpack);
  if (!k_id || !k_sc || !k_med || !k_bp || !k_bh || !k_bs || !k_bsc || !k_bu) {
    return false;
  }
  if (!detail::stage_h2d(be, d_cstage_dst, h_cstage_src, upload_bytes)) {
    return false;
  }
  const enzo::graph::Dim3 block{256u, 1u, 1u};
  if (single_grid_no_recv && n_in > 0) {
    const std::int32_t nin_i32 = static_cast<std::int32_t>(n_in);
    if (!enzo::graph::launch_typed(be, k_id,
                                   enzo::graph::make_grid_1d(static_cast<std::size_t>(n_in), 256u),
                                   block, 0u, nin_i32, d_stage_a)) {
      be->sync();
      return false;
    }
  } else if (need_stage_a_scatter && beff > 0) {
    const std::int32_t beff_i32 = static_cast<std::int32_t>(beff);
    const std::int32_t clen_i32 = static_cast<std::int32_t>(clen);
    const std::int32_t nin_i32 = static_cast<std::int32_t>(n_in);
    const std::int32_t G_i32 = static_cast<std::int32_t>(G);
    const std::int32_t cr_i32 = static_cast<std::int32_t>(check_remote);
    const std::int32_t mp_i32 = static_cast<std::int32_t>(my_proc);
    if (!enzo::graph::launch_typed(be, k_sc,
                                   enzo::graph::make_grid_1d(static_cast<std::size_t>(beff), 8u),
                                   block, 0u, beff_i32, clen_i32, nin_i32, G_i32, cr_i32, mp_i32,
                                   d_dst, d_dlbase, d_gprocs, d_bhist, d_stage_a)) {
      be->sync();
      return false;
    }
  }
  if (num_med > 0) {
    const std::int32_t nm_i32 = static_cast<std::int32_t>(num_med);
    if (!enzo::graph::launch_typed(
            be, k_med, enzo::graph::make_grid_1d(static_cast<std::size_t>(num_med), 8u), block, 0u,
            nm_i32, d_md, d_stage_a, d_umk, d_med_pa, d_med_pb, d_mhist)) {
      be->sync();
      return false;
    }
  }
  if (num_big > 0 && total_big_warps > 0) {
    const std::int32_t nb_i32 = static_cast<std::int32_t>(num_big);
    const std::int32_t tbw_i32 = static_cast<std::int32_t>(total_big_warps);
    const enzo::graph::Dim3 bw_grid =
        enzo::graph::make_grid_1d(static_cast<std::size_t>(total_big_warps), 8u);
    if (!enzo::graph::launch_typed(be, k_bp, bw_grid, block, 0u, tbw_i32, d_bd, d_bwg, d_stage_a,
                                   d_umk, d_big_pa)) {
      be->sync();
      return false;
    }
    std::uint64_t *p_src = d_big_pa;
    std::uint64_t *p_dst = d_big_pb;
    for (int shift = 0; shift <= global_max_big_shift; shift += 10) {
      const std::int32_t sh_i32 = static_cast<std::int32_t>(shift);
      const std::int32_t sh32_i32 = static_cast<std::int32_t>(32 + shift);
      if (!enzo::graph::launch_typed(be, k_bh, bw_grid, block, 0u, tbw_i32, sh32_i32, d_bd, d_bwg,
                                     p_src, d_rhist)) {
        be->sync();
        return false;
      }
      if (!enzo::graph::launch_typed(be, k_bs,
                                     enzo::graph::Dim3{static_cast<std::uint32_t>(num_big), 1u, 1u},
                                     block, 0u, nb_i32, sh_i32, d_bd, d_rhist)) {
        be->sync();
        return false;
      }
      if (!enzo::graph::launch_typed(be, k_bsc, bw_grid, block, 0u, tbw_i32, sh32_i32, d_bd, d_bwg,
                                     p_src, p_dst, d_rhist)) {
        be->sync();
        return false;
      }
      std::swap(p_src, p_dst);
    }
    if (!enzo::graph::launch_typed(be, k_bu, bw_grid, block, 0u, tbw_i32, d_bd, d_bwg, d_big_pa,
                                   d_big_pb, d_stage_a)) {
      be->sync();
      return false;
    }
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinSortDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_pack_xrank_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes, [[maybe_unused]] const enzo::rh_dev::XrankPackDesc *d_p,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] Real *d_out,
    [[maybe_unused]] std::size_t n_descs, [[maybe_unused]] std::int32_t total_tiles,
    [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs == 0u || total_tiles <= 0 || d_p == nullptr || d_toffs == nullptr ||
      d_out == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kRhPackXrank),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_p, d_toffs, d_out, nd_i32,
                                 total_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhCopyDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rh_unpack_xrank_direct([[maybe_unused]] void *d_stage,
                                       [[maybe_unused]] const void *h_stage,
                                       [[maybe_unused]] std::size_t h2d_bytes,
                                       [[maybe_unused]] const enzo::rh_dev::XrankUnpackDesc *d_u,
                                       [[maybe_unused]] const std::int32_t *d_toffs,
                                       [[maybe_unused]] const Real *d_in,
                                       [[maybe_unused]] std::size_t n_descs,
                                       [[maybe_unused]] std::int32_t total_tiles,
                                       [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs == 0u || total_tiles <= 0 || d_u == nullptr || d_toffs == nullptr ||
      d_in == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kRhUnpackXrank),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_u, d_toffs, d_in, nd_i32,
                                 total_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRhCopyDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_count_wire_peers_direct([[maybe_unused]] int n_rem,
                                              [[maybe_unused]] int n_procs,
                                              [[maybe_unused]] const int *d_rprocs,
                                              [[maybe_unused]] int *d_peer_cnts,
                                              [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_rem <= 0 || n_procs <= 0 || d_rprocs == nullptr || d_peer_cnts == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const enzo::graph::KernelHandle k = detail::kernel(detail::DirectKernelId::kRebinCountWirePeers);
  if (!k) {
    return false;
  }
  const std::int32_t nr_i32 = static_cast<std::int32_t>(n_rem);
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_procs);
  if (!enzo::graph::launch_typed(
          be, k, enzo::graph::make_grid_1d(static_cast<std::size_t>(nr_i32), 256u),
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, nr_i32, np_i32, d_rprocs, d_peer_cnts) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinHistDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_bucket_wire_by_peer_direct(
    [[maybe_unused]] int num_tiles, [[maybe_unused]] int tile_len, [[maybe_unused]] int n_rem,
    [[maybe_unused]] int n_procs, [[maybe_unused]] const int *d_rprocs,
    [[maybe_unused]] const void *d_src_bytes, [[maybe_unused]] void *d_dst_bytes,
    [[maybe_unused]] int wire_bytes, [[maybe_unused]] const int *d_peer_base,
    [[maybe_unused]] int *d_tile_offs, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (num_tiles <= 0 || tile_len <= 0 || n_rem <= 0 || n_procs <= 0 || wire_bytes <= 0 ||
      d_rprocs == nullptr || d_src_bytes == nullptr || d_dst_bytes == nullptr ||
      d_peer_base == nullptr || d_tile_offs == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const enzo::graph::KernelHandle k_cnt =
      detail::kernel(detail::DirectKernelId::kRebinBucketWireTileCount);
  const enzo::graph::KernelHandle k_scn =
      detail::kernel(detail::DirectKernelId::kRebinBucketWirePeerScan);
  const enzo::graph::KernelHandle k_sct =
      detail::kernel(detail::DirectKernelId::kRebinBucketWireTileScatter);
  if (!k_cnt || !k_scn || !k_sct) {
    return false;
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(num_tiles);
  const std::int32_t tl_i32 = static_cast<std::int32_t>(tile_len);
  const std::int32_t nr_i32 = static_cast<std::int32_t>(n_rem);
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_procs);
  const std::int32_t wb_i32 = static_cast<std::int32_t>(wire_bytes);
  const auto *src_c = static_cast<const char *>(d_src_bytes);
  auto *dst_c = static_cast<char *>(d_dst_bytes);
  const enzo::graph::Dim3 grid_t =
      enzo::graph::make_grid_1d(static_cast<std::size_t>(nt_i32), 256u);
  const enzo::graph::Dim3 grid_p =
      enzo::graph::make_grid_1d(static_cast<std::size_t>(np_i32), 256u);
  const enzo::graph::Dim3 blk{256u, 1u, 1u};
  if (!enzo::graph::launch_typed(be, k_cnt, grid_t, blk, 0u, nt_i32, tl_i32, nr_i32, np_i32,
                                 d_rprocs, d_tile_offs) ||
      !enzo::graph::launch_typed(be, k_scn, grid_p, blk, 0u, nt_i32, np_i32, d_peer_base,
                                 d_tile_offs) ||
      !enzo::graph::launch_typed(be, k_sct, grid_t, blk, 0u, nt_i32, tl_i32, nr_i32, np_i32,
                                 d_rprocs, src_c, dst_c, wb_i32, d_tile_offs) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/true))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinPermDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rebin_extract_wire_dst_idx_direct([[maybe_unused]] int n_recv,
                                                  [[maybe_unused]] const void *d_wire_bytes,
                                                  [[maybe_unused]] int wire_stride,
                                                  [[maybe_unused]] int off_dst_idx,
                                                  [[maybe_unused]] int *d_dst_out,
                                                  [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_recv <= 0 || wire_stride <= 0 || d_wire_bytes == nullptr || d_dst_out == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const enzo::graph::KernelHandle k =
      detail::kernel(detail::DirectKernelId::kRebinExtractWireDstIdx);
  if (!k) {
    return false;
  }
  const std::int32_t nr_i32 = static_cast<std::int32_t>(n_recv);
  const std::int32_t ws_i32 = static_cast<std::int32_t>(wire_stride);
  const std::int32_t off_i32 = static_cast<std::int32_t>(off_dst_idx);
  const auto *w_c = static_cast<const char *>(d_wire_bytes);
  if (!enzo::graph::launch_typed(
          be, k, enzo::graph::make_grid_1d(static_cast<std::size_t>(nr_i32), 256u),
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, nr_i32, w_c, ws_i32, off_i32, d_dst_out) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRebinPermDirect);
  return true;
#else
  return false;
#endif
}

}  // namespace enzo::sbc::runtime
