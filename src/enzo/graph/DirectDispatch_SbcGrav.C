/***********************************************************************
/
/  DIRECT & GRAPH DISPATCHERS: SBC, SIBLING HALO, GRAVITY, & SLAB ZERO
/
************************************************************************/

#include "graph/DirectBlobRegistry.h"
#include "graph/SbcGraphRuntime.h"

#include <cstddef>
#include <cstdint>

#include "EnzoDevicePool.h"
#include "graph/GraphLaunchHelpers.h"

namespace enzo::sbc::runtime {

void ScopedSbcGraphExec::reset(enzo::graph::GraphExecHandle next) noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (exec_) {
    if (auto *be = backend_if_ready(); be != nullptr) {
      be->destroy_exec(exec_);
    }
  }
#endif
  exec_ = next;
}

bool ScopedSbcGraphExec::launch() const noexcept {
  return try_launch_sbc_graph(exec_);
}

bool ScopedSbcGraphExec::build_new(const enzo::sbc::InterpSubDesc *d_subs,
                                   const enzo::sbc::InterpFieldMeta *d_metas,
                                   const std::int32_t *d_toffs, const std::int32_t *d_toffs_f,
                                   std::int32_t *d_err, std::int32_t nb, std::int32_t ntiles_f,
                                   std::int32_t ntiles_de, Real tiny_val, Real eps_denom) {
  reset();
  enzo::graph::GraphExecHandle built{};
  if (!try_build_sbc_new_graph(d_subs, d_metas, d_toffs, d_toffs_f, d_err, nb, ntiles_f, ntiles_de,
                               tiny_val, eps_denom, built)) {
    return false;
  }
  exec_ = built;
  return true;
}

bool try_launch_sbc_prolong_r2_direct(
    [[maybe_unused]] const enzo::sbc::InterpSubDesc *d_subs,
    [[maybe_unused]] const enzo::sbc::InterpFieldMeta *d_metas,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] const std::int32_t *d_toffs_f,
    [[maybe_unused]] std::int32_t *d_err, [[maybe_unused]] std::int32_t nb,
    [[maybe_unused]] std::int32_t ntiles_f, [[maybe_unused]] std::int32_t ntiles_de,
    [[maybe_unused]] bool all_only_new, [[maybe_unused]] bool any_de,
    [[maybe_unused]] bool use_ov_coef, [[maybe_unused]] Real ov_c1, [[maybe_unused]] Real ov_c2,
    [[maybe_unused]] Real tiny_val, [[maybe_unused]] Real eps_denom) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  using detail::DirectStatId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nb <= 0 || ntiles_f <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const bool eff_only_new =
      all_only_new || (use_ov_coef && ov_c1 == enzo::Real(0.0) && ov_c2 == enzo::Real(1.0));
  const bool eff_only_old =
      !eff_only_new && use_ov_coef && ov_c2 == enzo::Real(0.0) && ov_c1 == enzo::Real(1.0);
  const enzo::graph::Dim3 grid_f{static_cast<std::uint32_t>(ntiles_f), 1u, 1u};
  bool ok = false;
  if (eff_only_new || eff_only_old) {
    const auto kid = eff_only_new ? DirectKernelId::kProlongNew : DirectKernelId::kProlongOld;
    ok = enzo::graph::launch_typed(be, detail::kernel(kid), grid_f, enzo::graph::Dim3{128u, 1u, 1u},
                                   0u, d_subs, d_metas, d_toffs_f, d_err, nb, ntiles_f, tiny_val,
                                   eps_denom);
  } else {
    const std::int32_t use_ov_i32 = use_ov_coef ? 1 : 0;
    ok = enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kProlongInterpScalar), grid_f,
                                   enzo::graph::Dim3{128u, 1u, 1u}, 0u, d_subs, d_metas, d_toffs_f,
                                   d_err, nb, ntiles_f, use_ov_i32, ov_c1, ov_c2, tiny_val,
                                   eps_denom);
  }
  if (!ok) {
    return false;
  }
  if (any_de && ntiles_de > 0) {
    if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kRestoreDe),
                                   enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_de), 1u, 1u},
                                   enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_subs, d_toffs, nb,
                                   ntiles_de)) {
      be->sync();
      return false;
    }
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(DirectStatId::kSbcDirect);
  return true;
#else
  return false;
#endif
}

bool try_build_sbc_new_graph([[maybe_unused]] const enzo::sbc::InterpSubDesc *d_subs,
                             [[maybe_unused]] const enzo::sbc::InterpFieldMeta *d_metas,
                             [[maybe_unused]] const std::int32_t *d_toffs,
                             [[maybe_unused]] const std::int32_t *d_toffs_f,
                             [[maybe_unused]] std::int32_t *d_err, [[maybe_unused]] std::int32_t nb,
                             [[maybe_unused]] std::int32_t ntiles_f,
                             [[maybe_unused]] std::int32_t ntiles_de,
                             [[maybe_unused]] Real tiny_val, [[maybe_unused]] Real eps_denom,
                             enzo::graph::GraphExecHandle &out_exec) {
  out_exec = enzo::graph::GraphExecHandle{};
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  using detail::DirectStatId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nb <= 0 || ntiles_f <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  enzo::graph::GraphHandle g{};
  if (!be->create_graph(g)) {
    return false;
  }
  enzo::graph::GraphRecorder rec(be, g);
  rec.add_kernel(detail::kernel(DirectKernelId::kProlongNew),
                 enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_f), 1u, 1u},
                 enzo::graph::Dim3{128u, 1u, 1u}, 0u, d_subs, d_metas, d_toffs_f, d_err, nb,
                 ntiles_f, tiny_val, eps_denom);
  if (rec.ok() && ntiles_de > 0) {
    rec.add_kernel(detail::kernel(DirectKernelId::kRestoreDe),
                   enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles_de), 1u, 1u},
                   enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_subs, d_toffs, nb, ntiles_de);
  }
  const bool ok = rec.ok() && be->instantiate(g, out_exec);
  be->destroy_graph(g);
  if (!ok) {
    out_exec = enzo::graph::GraphExecHandle{};
    return false;
  }
  detail::record_stat(DirectStatId::kSbcGraphBuilds);
  return true;
#else
  return false;
#endif
}

bool try_launch_sbc_graph([[maybe_unused]] enzo::graph::GraphExecHandle exec) {
#if defined(ENZO_GPU_GRAPHS)
  if (!exec || !enzo::graph::graphs_enabled()) {
    return false;
  }
  auto *be = backend_if_ready();
  if (be == nullptr || !be->launch(exec)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kSbcGraphHits);
  return true;
#else
  return false;
#endif
}

bool try_launch_sib_d2d_direct([[maybe_unused]] const enzo::amr::HaloCopyBlock *d_blocks,
                               [[maybe_unused]] const std::int32_t *d_toffs,
                               [[maybe_unused]] std::size_t nblk,
                               [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nblk == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kSibD2d),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_blocks, d_toffs, nb_i32,
                                 total_tiles)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kSibDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_grav_pot_grad_direct([[maybe_unused]] const enzo::accel::GravPotAccelGridDesc *d_pg,
                                     [[maybe_unused]] const std::int32_t *d_pt,
                                     [[maybe_unused]] std::size_t n_pg,
                                     [[maybe_unused]] std::int32_t pt_tiles,
                                     [[maybe_unused]] Real a_scale, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_pg == 0 || pt_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_pg);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kGravPotGrad),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(pt_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_pg, d_pt, nb_i32, pt_tiles,
                                 a_scale)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kGravPotDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_grav_rad_pres_direct([[maybe_unused]] const enzo::accel::GravRadPresGridDesc *d_rg,
                                     [[maybe_unused]] const std::int32_t *d_rt,
                                     [[maybe_unused]] std::size_t n_rg,
                                     [[maybe_unused]] std::int32_t rt_tiles,
                                     [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_rg == 0 || rt_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(n_rg);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kGravRadPres),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(rt_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_rg, d_rt, nb_i32,
                                 rt_tiles)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kGravRpDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pot_copy_shell_direct([[maybe_unused]] const enzo::grav::PotDestDesc *d_dests,
                                      [[maybe_unused]] const enzo::grav::PotOverlapDesc *d_overlaps,
                                      [[maybe_unused]] const std::int32_t *d_toffs,
                                      [[maybe_unused]] std::size_t nd,
                                      [[maybe_unused]] std::int32_t total_tiles,
                                      [[maybe_unused]] bool override_do_avg,
                                      [[maybe_unused]] bool do_avg_override) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nd == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(nd);
  const std::int32_t ov_i32 = override_do_avg ? 1 : 0;
  const std::int32_t avg_i32 = do_avg_override ? 1 : 0;
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPotCopyShell),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_dests, d_overlaps, d_toffs,
                                 nd_i32, total_tiles, ov_i32, avg_i32)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPotCopyDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pot_pack_faces_direct([[maybe_unused]] const enzo::grav::PotFacePackDesc *d_faces,
                                      [[maybe_unused]] const std::int32_t *d_toffs,
                                      [[maybe_unused]] enzo::Real *out_buf,
                                      [[maybe_unused]] std::size_t n_faces,
                                      [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_faces == 0 || total_tiles <= 0 || out_buf == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nf_i32 = static_cast<std::int32_t>(n_faces);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPotPackFaces),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_faces, d_toffs, out_buf,
                                 nf_i32, total_tiles)) {
    return false;
  }
  return enzo::graph::finish_direct_launch(be, /*force_sync=*/false);
#else
  return false;
#endif
}

bool try_launch_sbc_pack_parent_boxes_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::sbc::ParentPackDesc *d_descs,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] enzo::Real *d_send,
    [[maybe_unused]] std::size_t n_items, [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_items == 0 || total_tiles <= 0 || d_send == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  const std::int32_t ni32 = static_cast<std::int32_t>(n_items);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kSbcPackParentBoxes),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, d_send,
                                 ni32, total_tiles)) {
    return false;
  }
  return enzo::graph::finish_direct_launch(be, /*force_sync=*/false);
#else
  return false;
#endif
}

bool try_launch_zero_slabs_batch_direct([[maybe_unused]] void *d_stage,
                                        [[maybe_unused]] const void *h_stage,
                                        [[maybe_unused]] std::size_t h2d_bytes,
                                        [[maybe_unused]] const enzo::pdf::ZeroSlabDesc *d_descs,
                                        [[maybe_unused]] const std::size_t *d_offs,
                                        [[maybe_unused]] std::size_t n_slabs,
                                        [[maybe_unused]] std::size_t total_items) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_slabs == 0 || total_items == 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  const std::size_t blocks_64 = (total_items + 255u) / 256u;
  const std::uint32_t gx = (blocks_64 > 65535u) ? 65535u : static_cast<std::uint32_t>(blocks_64);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kZeroSlabsBatch),
                                 enzo::graph::Dim3{gx, 1u, 1u}, enzo::graph::Dim3{256u, 1u, 1u}, 0u,
                                 d_descs, d_offs, n_slabs, total_items)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kZeroSlabsDirect);
  return true;
#else
  return false;
#endif
}

#if defined(ENZO_GPU_GRAPHS)
namespace {

bool launch_zero_slabs_erased(void *d_stage, const void *h_stage, std::size_t pack_bytes,
                              const void *d_descs, const std::size_t *d_offs, std::size_t n_slabs,
                              std::size_t total_items) {
  return try_launch_zero_slabs_batch_direct(d_stage, h_stage, pack_bytes,
                                            static_cast<const enzo::pdf::ZeroSlabDesc *>(d_descs),
                                            d_offs, n_slabs, total_items);
}

struct RegisterBatchZeroHook {
  RegisterBatchZeroHook() noexcept {
    enzo::device_pool::register_batch_zero_launcher(&launch_zero_slabs_erased);
  }
};

[[maybe_unused]] static const RegisterBatchZeroHook g_register_batch_zero_hook{};

}  // namespace
#endif

bool try_launch_sib_pack_direct([[maybe_unused]] void *d_stage,
                                [[maybe_unused]] const void *h_stage,
                                [[maybe_unused]] std::size_t h2d_bytes,
                                [[maybe_unused]] const enzo::amr::HaloCopyBlock *d_blocks,
                                [[maybe_unused]] const std::int32_t *d_toffs,
                                [[maybe_unused]] Real *d_sbuf, [[maybe_unused]] std::size_t nblk,
                                [[maybe_unused]] std::int32_t total_tiles,
                                [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nblk == 0u || total_tiles <= 0 || d_blocks == nullptr || d_toffs == nullptr ||
      d_sbuf == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kSibPack),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_blocks, d_toffs, d_sbuf,
                                 nb_i32, total_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kSibDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_sib_unpack_direct([[maybe_unused]] void *d_stage,
                                  [[maybe_unused]] const void *h_stage,
                                  [[maybe_unused]] std::size_t h2d_bytes,
                                  [[maybe_unused]] const enzo::amr::HaloCopyBlock *d_blocks,
                                  [[maybe_unused]] const std::int32_t *d_toffs,
                                  [[maybe_unused]] const Real *d_sbuf,
                                  [[maybe_unused]] std::size_t nblk,
                                  [[maybe_unused]] std::int32_t total_tiles,
                                  [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nblk == 0u || total_tiles <= 0 || d_blocks == nullptr || d_toffs == nullptr ||
      d_sbuf == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nblk);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kSibUnpack),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_blocks, d_toffs, d_sbuf,
                                 nb_i32, total_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kSibDirect);
  return true;
#else
  return false;
#endif
}

}  // namespace enzo::sbc::runtime
