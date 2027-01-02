/***********************************************************************
/
/  DIRECT GPU KERNELS: REBUILD HIERARCHY & PARTICLE REBINNING
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points for RebuildHierarchy zone
/    copies, active-cell flagging (K1/K2 with SM-portable warp-coalesced
/    bucket counting), 3-axis separable dilation, IFV prolongation,
/    Berger-Rigoutsos wave-BFS / 1-warp subtree splitting, and particle
/    rebinning classification, histogramming, Morton radix sort, and
/    SoA channel gather/writeback.
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_DIRECT_KERNELS_RH_REBIN_H_
#define ENZO_GRAPH_KERNELS_DIRECT_KERNELS_RH_REBIN_H_

#include "EnzoDeviceIntrinsics.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "graph/RebinDeviceKernels.h"
#include "graph/RhDeviceKernels.h"
#include "graph/RhSubtreeDeviceKernels.h"

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_copy_zones(ENZO_GRAPH_CPTR(enzo::rh_dev::CopyZoneBoxDesc) d_boxes,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                          std::int32_t n_boxes, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_boxes, total_tiles, [&](std::int32_t box_idx, std::int32_t cell_idx) noexcept {
        enzo::rh_dev::copy_zone_box_item(d_boxes, box_idx, cell_idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_flag_k1(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_grids,
                                       ENZO_GRAPH_CPTR(std::int32_t) d_t1, std::int32_t nloc,
                                       std::int32_t n_t1_tiles,
                                       ENZO_GRAPH_CPTR(std::uint32_t) d_bits,
                                       ENZO_GRAPH_PTR(std::uint8_t) d_act_raw,
                                       enzo::rh_dev::RhFlagK1Params prm) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_t1, nloc, n_t1_tiles, [&](std::int32_t grid_idx, std::int32_t aidx) noexcept {
        enzo::rh_dev::rh_flag_k1_item(d_grids, d_bits, d_act_raw, grid_idx, aidx, prm);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_flag_k2(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_grids,
                                       ENZO_GRAPH_CPTR(std::int32_t) d_t2, std::int32_t nloc,
                                       std::int32_t n_t2_tiles,
                                       ENZO_GRAPH_CPTR(enzo::rh_dev::StaticBoxDesc) d_stboxes,
                                       ENZO_GRAPH_CPTR(enzo::rh_dev::GpuFlagForbBoxDesc) d_forb,
                                       ENZO_GRAPH_PTR(std::uint8_t) d_act,
                                       ENZO_GRAPH_PTR(int) d_counts,
                                       enzo::rh_dev::RhFlagK2Params prm) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_t2, nloc, n_t2_tiles, [&](std::int32_t grid_idx, std::int32_t aidx) noexcept {
        // Every lane reaches `warp_increment_bucket_if` uniformly (out-of-range cells yield
        // `hit_val == 0`), keeping SM < 7.0 `warp_match_any_i32` completely divergence-free.
        const int hit_val = enzo::rh_dev::rh_flag_k2_eval_cell(d_grids, d_stboxes, d_forb, d_act,
                                                               grid_idx, aidx, prm);
        enzo::device::warp_increment_bucket_if(d_counts, static_cast<std::int32_t>(grid_idx),
                                               hit_val != 0);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
ENZO_GRAPH_GLOBAL void enzo_rh_dilate_x(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_gp,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_tx_off, std::int32_t nloc,
                                        std::int32_t n_tx_tiles, std::int32_t b,
                                        ENZO_GRAPH_CPTR(std::uint8_t) d_pad,
                                        ENZO_GRAPH_PTR(std::uint8_t) d_tx) {
  enzo::graph_kern::dispatch_single_tile<64>(
      d_tx_off, nloc, n_tx_tiles, [&](std::int32_t grid_idx, std::int32_t line_i32) noexcept {
        enzo::rh_dev::dilate_x_line_item(d_gp, grid_idx, line_i32, b, d_pad, d_tx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
ENZO_GRAPH_GLOBAL void enzo_rh_dilate_y(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_gp,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_ty_off, std::int32_t nloc,
                                        std::int32_t n_ty_tiles, std::int32_t b,
                                        ENZO_GRAPH_CPTR(std::uint8_t) d_tx,
                                        ENZO_GRAPH_PTR(std::uint8_t) d_ty) {
  enzo::graph_kern::dispatch_single_tile<64>(
      d_ty_off, nloc, n_ty_tiles, [&](std::int32_t grid_idx, std::int32_t line_i32) noexcept {
        enzo::rh_dev::dilate_y_line_item(d_gp, grid_idx, line_i32, b, d_tx, d_ty);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
ENZO_GRAPH_GLOBAL void enzo_rh_dilate_z(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_gp,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_tz_off, std::int32_t nloc,
                                        std::int32_t n_tz_tiles, std::int32_t b,
                                        ENZO_GRAPH_CPTR(std::uint8_t) d_ty,
                                        ENZO_GRAPH_PTR(std::uint8_t) d_dilated) {
  enzo::graph_kern::dispatch_single_tile<64>(
      d_tz_off, nloc, n_tz_tiles, [&](std::int32_t grid_idx, std::int32_t line_i32) noexcept {
        enzo::rh_dev::dilate_z_line_item(d_gp, grid_idx, line_i32, b, d_ty, d_dilated);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_ifv_prolong_k1(ENZO_GRAPH_CPTR(enzo::rh_dev::IfvSubDesc) d_subs,
                                           ENZO_GRAPH_CPTR(enzo::rh_dev::IfvFieldMeta) d_metas,
                                           ENZO_GRAPH_CPTR(enzo::rh_dev::IfvBatchTilePOD) d_tiles,
                                           std::int32_t n_tiles, ENZO_GRAPH_PTR(std::int32_t) d_err,
                                           enzo::Real tiny_val, enzo::Real eps_denom) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::rh_dev::IfvBatchTilePOD t = d_tiles[tile_id];
  const std::int64_t local_i64 = t.elem_start + static_cast<std::int64_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::ifv_prolong_k1_item(d_subs, d_metas, d_err, t.item_idx, local_i64, tiny_val,
                                    eps_denom);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ifv_prolong_k2(ENZO_GRAPH_CPTR(enzo::rh_dev::IfvSubDesc) d_subs,
                                           ENZO_GRAPH_CPTR(enzo::rh_dev::IfvFieldMeta) d_metas,
                                           ENZO_GRAPH_CPTR(enzo::rh_dev::IfvBatchTilePOD) d_tiles,
                                           std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::rh_dev::IfvBatchTilePOD t = d_tiles[tile_id];
  const std::int64_t cidx_i64 = t.elem_start + static_cast<std::int64_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::ifv_prolong_k2_item(d_subs, d_metas, t.item_idx, cidx_i64);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_gather_local(enzo::part_dev::RebinPermuteArgs args) {
  const int dst = ENZO_GRAPH_GID_X();
  enzo::part_dev::rebin_gather_local_item(args, dst);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_writeback(enzo::part_dev::RebinPermuteArgs args) {
  const int i = ENZO_GRAPH_GID_X();
  enzo::part_dev::rebin_writeback_item(args, i);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_subtree_complete(
    ENZO_GRAPH_CPTR(std::uint8_t) d_act, ENZO_GRAPH_CPTR(enzo::rh_dev::GpuSubtreeNode) d_roots,
    std::int32_t num_boxes, enzo::rh_dev::GpuSubtreeParams prm,
    ENZO_GRAPH_PTR(enzo::rh_dev::GpuSubtreeNode) d_q_all, ENZO_GRAPH_PTR(int) d_sig_all,
    ENZO_GRAPH_PTR(int) d_d2_all, ENZO_GRAPH_PTR(int) d_out_cnt) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rh_dev::gpu_subtree_warp_spmd_body(gtid, static_cast<int>(num_boxes), d_act, d_roots, prm,
                                           d_q_all, d_sig_all, d_d2_all, d_out_cnt);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_proto_box_sig(ENZO_GRAPH_CPTR(std::uint8_t) d_act,
                                             ENZO_GRAPH_CPTR(enzo::rh_dev::GpuProtoBoxDesc) d_boxes,
                                             ENZO_GRAPH_CPTR(std::int32_t) d_team_offs,
                                             std::int32_t num_boxes, std::int32_t total_teams,
                                             ENZO_GRAPH_PTR(int) d_sigs) {
  const std::int32_t team_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (team_id >= total_teams) {
    return;
  }
  ENZO_GRAPH_SHARED int s_sig[enzo::rh_dev::kMaxTeamSigInts];
  const std::int32_t bi = enzo::graph_kern::warp_find_tile_segment(d_team_offs, num_boxes, team_id);
  const enzo::rh_dev::GpuProtoBoxDesc bd = d_boxes[bi];
  const int local_team = static_cast<int>(team_id - d_team_offs[bi]);
  const int sig_len = bd.dim0 + bd.dim1 + bd.dim2;
  const bool use_shared = (sig_len <= enzo::rh_dev::kMaxTeamSigInts);
  int *const sx = use_shared ? s_sig : (d_sigs + bd.sig_off0);
  int *const sy = use_shared ? (s_sig + bd.dim0) : (d_sigs + bd.sig_off1);
  int *const sz = use_shared ? (s_sig + bd.dim0 + bd.dim1) : (d_sigs + bd.sig_off2);
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  if (use_shared) {
    for (int t = tid; t < sig_len; t += 256) {
      s_sig[t] = 0;
    }
    enzo::device::team_barrier();
  }
  enzo::rh_dev::proto_box_sig_thread_accumulate(tid, 256, d_act, bd, local_team, sx, sy, sz);
  if (use_shared) {
    enzo::device::team_barrier();
    enzo::rh_dev::proto_box_sig_thread_flush(tid, 256, bd, sx, sy, sz, d_sigs);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_rebin_classify_warp(enzo::rebin_dev::RebinClassifyArgs a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  if (blk >= a.n_cls_blocks) {
    return;
  }
  enzo::rebin_dev::classify_warp_team_body(
      blk, tid, a.n_cls_blocks, a.n_suf, a.sb, *a.d_hdr, a.d_grids, a.d_cb, a.d_cbo, a.d_cbi,
      a.d_old, a.d_l0s, a.d_l0m, a.d_co, a.d_cg, a.d_mt, a.d_px, a.d_py, a.d_pz, a.d_og, a.d_ol,
      a.d_dst, a.d_mk, a.d_ms, a.d_sgc, a.do_dev_sg_tally, a.do_dev_stayed, a.sg_beg_dev,
      a.sg_end_dev, a.stayed_off_dev);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_rebin_inplace_collapse(enzo::rebin_dev::RebinInplaceCollapseArgs a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  if (blk >= a.n_cls_blocks) {
    return;
  }
  enzo::rebin_dev::inplace_collapse_warp_team_body(
      blk, tid, a.n_cls_blocks, a.n_suf, a.sb, a.prefix_grids, a.min_level_val, a.num_base_grids,
      *a.d_hdr, a.d_grids, a.d_cb, a.d_cbo, a.d_cbi, a.d_old, a.d_l0s, a.d_l0m, a.d_co, a.d_cg,
      a.d_mt, a.d_px, a.d_py, a.d_pz, a.d_mass, a.d_og, a.d_ol, a.d_sgc, a.do_dev_stayed,
      a.stayed_off_dev);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_hist_fused_1blk(
    std::int32_t beff, std::int32_t n_in, std::int32_t clen, std::int32_t G,
    std::int32_t check_remote, std::int32_t my_proc, ENZO_GRAPH_CPTR(int) d_dst,
    ENZO_GRAPH_CPTR(int) d_gprocs, ENZO_GRAPH_PTR(int) d_bhist, ENZO_GRAPH_PTR(int) d_gcnts,
    ENZO_GRAPH_PTR(int) d_brem) {
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::rebin_hist_team_body(0, tid, beff, n_in, clen, G, check_remote, my_proc, d_dst,
                                        d_gprocs, d_bhist, d_brem);
  enzo::device::team_barrier();
  enzo::rebin_dev::rebin_col_scan_team_body(tid, G, beff, d_bhist, d_gcnts);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_hist_warp(std::int32_t beff, std::int32_t n_in, std::int32_t clen,
                                            std::int32_t G, std::int32_t check_remote,
                                            std::int32_t my_proc, ENZO_GRAPH_CPTR(int) d_dst,
                                            ENZO_GRAPH_CPTR(int) d_gprocs,
                                            ENZO_GRAPH_PTR(int) d_bhist,
                                            ENZO_GRAPH_PTR(int) d_brem) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::rebin_hist_team_body(blk, tid, beff, n_in, clen, G, check_remote, my_proc, d_dst,
                                        d_gprocs, d_bhist, d_brem);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_col_scan(std::int32_t G, std::int32_t beff,
                                           ENZO_GRAPH_PTR(int) d_bhist,
                                           ENZO_GRAPH_PTR(int) d_gcnts) {
  const int dl = static_cast<int>(ENZO_GRAPH_GID_X());
  if (dl >= G) {
    return;
  }
  int run = 0;
  for (int b = 0; b < beff; ++b) {
    const std::size_t idx =
        static_cast<std::size_t>(b) * static_cast<std::size_t>(G) + static_cast<std::size_t>(dl);
    const int c = d_bhist[idx];
    d_bhist[idx] = run;
    run += c;
  }
  d_gcnts[dl] = run;
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_stage_a_identity(std::int32_t n_in,
                                                   ENZO_GRAPH_PTR(int) d_stage_a) {
  const int s = static_cast<int>(ENZO_GRAPH_GID_X());
  if (s < n_in) {
    d_stage_a[s] = s;
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_stage_a_scatter(
    std::int32_t beff, std::int32_t clen, std::int32_t n_in, std::int32_t G,
    std::int32_t check_remote, std::int32_t my_proc, ENZO_GRAPH_CPTR(int) d_dst,
    ENZO_GRAPH_CPTR(int) d_dlbase, ENZO_GRAPH_CPTR(int) d_gprocs, ENZO_GRAPH_PTR(int) d_bhist,
    ENZO_GRAPH_PTR(int) d_stage_a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::stage_a_scatter_team_body(blk, tid, beff, clen, n_in, G, check_remote, my_proc,
                                             d_dst, d_dlbase, d_gprocs, d_bhist, d_stage_a);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_med_radix_sort(
    std::int32_t num_med, ENZO_GRAPH_CPTR(enzo::rebin_dev::MedSortGridDescPOD) d_md,
    ENZO_GRAPH_PTR(int) d_stage_a, ENZO_GRAPH_CPTR(std::uint32_t) d_umk,
    ENZO_GRAPH_PTR(std::uint64_t) d_pa_all, ENZO_GRAPH_PTR(std::uint64_t) d_pb_all,
    ENZO_GRAPH_PTR(int) d_mhist) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rebin_dev::med_radix_sort_spmd_body(gtid, num_med, d_md, d_stage_a, d_umk, d_pa_all,
                                            d_pb_all, d_mhist);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_pack(
    std::int32_t total_warps, ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd,
    ENZO_GRAPH_CPTR(int) d_wgrid, ENZO_GRAPH_CPTR(int) d_stage_a,
    ENZO_GRAPH_CPTR(std::uint32_t) d_umk, ENZO_GRAPH_PTR(std::uint64_t) d_pa) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::big_batched_pack_team_body(blk, tid, total_warps, d_bd, d_wgrid, d_stage_a,
                                              d_umk, d_pa);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_hist(std::int32_t total_warps, std::int32_t sh32,
                                           ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD)
                                               d_bd,
                                           ENZO_GRAPH_CPTR(int) d_wgrid,
                                           ENZO_GRAPH_CPTR(std::uint64_t) p_src_all,
                                           ENZO_GRAPH_PTR(int) d_rhist) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rebin_dev::big_batched_hist_spmd_body(gtid, total_warps, sh32, d_bd, d_wgrid, p_src_all,
                                              d_rhist);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_scan(std::int32_t num_big, std::int32_t shift,
                                           ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD)
                                               d_bd,
                                           ENZO_GRAPH_PTR(int) d_rhist) {
  ENZO_GRAPH_SHARED int s_bkt_tot[1024];
  ENZO_GRAPH_SHARED int s_warp_sum[32];
  enzo::rebin_dev::rebin_big_scan_team_body(ENZO_GRAPH_BID_X(), ENZO_GRAPH_LID_X(), num_big, shift,
                                            d_bd, d_rhist, s_bkt_tot, s_warp_sum);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_scatter(std::int32_t total_warps, std::int32_t sh32,
                                              ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD)
                                                  d_bd,
                                              ENZO_GRAPH_CPTR(int) d_wgrid,
                                              ENZO_GRAPH_CPTR(std::uint64_t) p_src_all,
                                              ENZO_GRAPH_PTR(std::uint64_t) p_dst_all,
                                              ENZO_GRAPH_PTR(int) d_rhist) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rebin_dev::big_batched_scatter_spmd_body(gtid, total_warps, sh32, d_bd, d_wgrid, p_src_all,
                                                 p_dst_all, d_rhist);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_unpack(
    std::int32_t total_warps, ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd,
    ENZO_GRAPH_CPTR(int) d_wgrid, ENZO_GRAPH_CPTR(std::uint64_t) d_pa_all,
    ENZO_GRAPH_CPTR(std::uint64_t) d_pb_all, ENZO_GRAPH_PTR(int) d_stage_a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::big_batched_unpack_team_body(blk, tid, total_warps, d_bd, d_wgrid, d_pa_all,
                                                d_pb_all, d_stage_a);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_pack_xrank(ENZO_GRAPH_CPTR(enzo::rh_dev::XrankPackDesc) d_p,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                          ENZO_GRAPH_PTR(enzo::Real) out_buf, std::int32_t n_descs,
                                          std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_descs, total_tiles, [&](std::int32_t desc_idx, std::int32_t elem) noexcept {
        enzo::rh_dev::rh_xrank_pack_item(d_p, out_buf, desc_idx, elem);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_unpack_xrank(ENZO_GRAPH_CPTR(enzo::rh_dev::XrankUnpackDesc) d_u,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                            ENZO_GRAPH_CPTR(enzo::Real) in_buf,
                                            std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_descs, total_tiles, [&](std::int32_t desc_idx, std::int32_t elem) noexcept {
        enzo::rh_dev::rh_xrank_unpack_item(d_u, in_buf, desc_idx, elem);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_count_wire_peers(std::int32_t n_rem, std::int32_t n_procs,
                                                   ENZO_GRAPH_CPTR(int) d_rprocs,
                                                   ENZO_GRAPH_PTR(int) d_peer_cnts) {
  enzo::rebin_dev::rebin_count_wire_peer_item(ENZO_GRAPH_GID_X(), n_rem, n_procs, d_rprocs,
                                              d_peer_cnts);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_bucket_wire_tile_count(std::int32_t num_tiles,
                                                         std::int32_t tile_len, std::int32_t n_rem,
                                                         std::int32_t n_procs,
                                                         ENZO_GRAPH_CPTR(int) d_rprocs,
                                                         ENZO_GRAPH_PTR(int) d_tile_offs) {
  enzo::rebin_dev::rebin_bucket_wire_tile_count_item(ENZO_GRAPH_GID_X(), num_tiles, tile_len, n_rem,
                                                     n_procs, d_rprocs, d_tile_offs);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_bucket_wire_peer_scan(std::int32_t num_tiles,
                                                        std::int32_t n_procs,
                                                        ENZO_GRAPH_CPTR(int) d_peer_base,
                                                        ENZO_GRAPH_PTR(int) d_tile_offs) {
  enzo::rebin_dev::rebin_bucket_wire_peer_scan_item(ENZO_GRAPH_GID_X(), num_tiles, n_procs,
                                                    d_peer_base, d_tile_offs);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_bucket_wire_tile_scatter(
    std::int32_t num_tiles, std::int32_t tile_len, std::int32_t n_rem, std::int32_t n_procs,
    ENZO_GRAPH_CPTR(int) d_rprocs, ENZO_GRAPH_CPTR(char) d_src_bytes,
    ENZO_GRAPH_PTR(char) d_dst_bytes, std::int32_t wire_bytes, ENZO_GRAPH_PTR(int) d_tile_offs) {
  enzo::rebin_dev::rebin_bucket_wire_tile_scatter_item(ENZO_GRAPH_GID_X(), num_tiles, tile_len,
                                                       n_rem, n_procs, d_rprocs, d_src_bytes,
                                                       d_dst_bytes, wire_bytes, d_tile_offs);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_extract_wire_dst_idx(std::int32_t n_recv,
                                                       ENZO_GRAPH_CPTR(char) d_wire_bytes,
                                                       std::int32_t wire_stride,
                                                       std::int32_t off_dst_idx,
                                                       ENZO_GRAPH_PTR(int) d_dst_out) {
  enzo::rebin_dev::rebin_extract_wire_dst_idx_item(ENZO_GRAPH_GID_X(), n_recv, d_wire_bytes,
                                                   wire_stride, off_dst_idx, d_dst_out);
}
#endif

#endif  // ENZO_GRAPH_KERNELS_DIRECT_KERNELS_RH_REBIN_H_
