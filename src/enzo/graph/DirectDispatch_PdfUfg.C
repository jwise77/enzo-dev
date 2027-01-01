/***********************************************************************
/
/  DIRECT DISPATCHERS: PDF, UFG, D2D BATCH COPY, & COMOVING EXPANSION
/
************************************************************************/

#include "graph/DirectBlobRegistry.h"
#include "graph/SbcGraphRuntime.h"

#include <cstddef>
#include <cstdint>

#include "graph/GraphLaunchHelpers.h"

namespace enzo::sbc::runtime {

bool try_launch_pdf_pgm1_direct([[maybe_unused]] const enzo::pdf::Pgm1Desc *d_descs,
                                [[maybe_unused]] const std::int32_t *d_toffs,
                                [[maybe_unused]] std::int32_t n_descs,
                                [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs <= 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPdfPgm1),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, n_descs,
                                 total_tiles)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pdf_pot_prolong_direct([[maybe_unused]] const enzo::pdf::PotProlongDesc *d_descs,
                                       [[maybe_unused]] const std::int32_t *d_toffs,
                                       [[maybe_unused]] std::int32_t n_descs,
                                       [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs <= 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPdfPotProlong),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, n_descs,
                                 total_tiles)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pdf_overlap_direct([[maybe_unused]] const enzo::pdf::GravOverlapBoxDesc *d_ov,
                                   [[maybe_unused]] const std::int32_t *d_ot,
                                   [[maybe_unused]] std::int32_t n_descs,
                                   [[maybe_unused]] std::int32_t total_tiles,
                                   [[maybe_unused]] bool overwrite, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs <= 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kid = overwrite ? DirectKernelId::kPdfOverlapCopy : DirectKernelId::kPdfOverlapAdd;
  if (!enzo::graph::launch_typed(be, detail::kernel(kid),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_ov, d_ot, n_descs,
                                 total_tiles)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pdf_baryon_dep_direct([[maybe_unused]] const enzo::pdf::BaryDepDesc *d_bd,
                                      [[maybe_unused]] const std::int32_t *d_toffs,
                                      [[maybe_unused]] const enzo::pdf::SubCoverBox *d_bx,
                                      [[maybe_unused]] std::int32_t n_descs,
                                      [[maybe_unused]] std::int32_t total_tiles,
                                      [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs <= 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPdfBaryonDep),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_bd, d_toffs, d_bx, n_descs,
                                 total_tiles)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pdf_comov_sub_direct([[maybe_unused]] const enzo::pdf::ComovSubDesc *d_cm,
                                     [[maybe_unused]] const std::int32_t *d_ct,
                                     [[maybe_unused]] std::int32_t n_descs,
                                     [[maybe_unused]] std::int32_t total_tiles,
                                     [[maybe_unused]] Real avg_dens,
                                     [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs <= 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPdfComovSub),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_cm, d_ct, n_descs,
                                 total_tiles, avg_dens)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_ufg_proj_direct([[maybe_unused]] const enzo::ufg::ProjPairDesc *d_pairs,
                                [[maybe_unused]] const enzo::ufg::ProjFieldMeta *d_metas,
                                [[maybe_unused]] const std::int32_t *d_nbf_offs,
                                [[maybe_unused]] const std::int32_t *d_cell_offs,
                                [[maybe_unused]] std::size_t nb,
                                [[maybe_unused]] std::int32_t total_nbf_tiles,
                                [[maybe_unused]] std::int32_t total_cell_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (nb == 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nb_i32 = static_cast<std::int32_t>(nb);
  bool launched_any = false;
  if (total_nbf_tiles > 0) {
    if (!enzo::graph::launch_typed(
            be, detail::kernel(DirectKernelId::kUfgProjRestrict),
            enzo::graph::Dim3{static_cast<std::uint32_t>(total_nbf_tiles), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_pairs, d_metas, d_nbf_offs, nb_i32,
            total_nbf_tiles)) {
      return false;
    }
    launched_any = true;
  }
  if (total_cell_tiles > 0) {
    if (!enzo::graph::launch_typed(
            be, detail::kernel(DirectKernelId::kUfgProjPost),
            enzo::graph::Dim3{static_cast<std::uint32_t>(total_cell_tiles), 1u, 1u},
            enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_pairs, d_metas, d_cell_offs, nb_i32,
            total_cell_tiles)) {
      if (launched_any) {
        be->sync();
      }
      return false;
    }
    launched_any = true;
  }
  if (launched_any && !enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kUfgProjDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_ufg_flux_direct(
    [[maybe_unused]] const enzo::ufg::FluxCorrectMeta *d_meta,
    [[maybe_unused]] const enzo::ufg::UfgBfTask *d_bft, [[maybe_unused]] const std::int32_t *d_bfo,
    [[maybe_unused]] const enzo::ufg::UfgCellTask *d_ct, [[maybe_unused]] const std::int32_t *d_co,
    [[maybe_unused]] std::size_t n_bf_tasks, [[maybe_unused]] std::int32_t total_bf_tiles,
    [[maybe_unused]] std::size_t n_waves, [[maybe_unused]] const int *wave_t_beg,
    [[maybe_unused]] const int *wave_t_end, [[maybe_unused]] const std::size_t *wave_off_beg,
    [[maybe_unused]] const std::int32_t *wave_tiles,
    [[maybe_unused]] const enzo::ufg::UfgWaveScalarParams &sp) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (!detail::acquire_runtime(be)) {
    return false;
  }
  bool launched_any = false;
  if (total_bf_tiles > 0 && n_bf_tasks > 0) {
    const std::int32_t nbf_i32 = static_cast<std::int32_t>(n_bf_tasks);
    if (!enzo::graph::launch_typed(
            be, detail::kernel(DirectKernelId::kUfgBfPass),
            enzo::graph::Dim3{static_cast<std::uint32_t>(total_bf_tiles), 1u, 1u},
            enzo::graph::Dim3{64u, 1u, 1u}, 0u, d_meta, d_bft, d_bfo, nbf_i32, total_bf_tiles)) {
      return false;
    }
    launched_any = true;
  }
  const auto k_wave = detail::kernel(DirectKernelId::kUfgCellWave);
  for (std::size_t w = 0; w < n_waves; ++w) {
    const std::int32_t ntiles = wave_tiles[w];
    if (ntiles <= 0) {
      continue;
    }
    const std::int32_t n_seg = static_cast<std::int32_t>(wave_t_end[w] - wave_t_beg[w]);
    const enzo::ufg::UfgCellTask *d_ct_b = d_ct + wave_t_beg[w];
    const std::int32_t *d_co_b = d_co + wave_off_beg[w];
    if (!enzo::graph::launch_typed(
            be, k_wave, enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles), 1u, 1u},
            enzo::graph::Dim3{64u, 1u, 1u}, 0u, d_meta, d_ct_b, d_co_b, n_seg, ntiles, sp)) {
      if (launched_any) {
        be->sync();
      }
      return false;
    }
    launched_any = true;
  }
  if (launched_any && !enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kUfgFluxDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_flux_add_direct([[maybe_unused]] void *d_buf, [[maybe_unused]] const void *h_buf,
                                [[maybe_unused]] std::size_t h2d_bytes,
                                [[maybe_unused]] const enzo::pdf::FluxAddDesc *d_descs,
                                [[maybe_unused]] const std::int32_t *d_toffs,
                                [[maybe_unused]] std::size_t ng,
                                [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (ng == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_buf, h_buf, h2d_bytes)) {
    return false;
  }
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kFluxAdd),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, ng_i32,
                                 total_tiles)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kFluxAddDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_d2d_copy_batch_direct([[maybe_unused]] const enzo::pdf::D2DCopyDesc *d_descs,
                                      [[maybe_unused]] const std::int32_t *d_toffs,
                                      [[maybe_unused]] std::size_t n_descs,
                                      [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kD2dCopyBatch),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, nd_i32,
                                 total_tiles)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kD2dCopyDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_comoving_fast_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::pdf::ComovingFastGridDesc *d_descs,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] std::size_t ng,
    [[maybe_unused]] std::int32_t total_tiles, [[maybe_unused]] int idual_l,
    [[maybe_unused]] int icr_l) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (ng == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);
  const std::int32_t idual_i32 = static_cast<std::int32_t>(idual_l);
  const std::int32_t icr_i32 = static_cast<std::int32_t>(icr_l);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kComovingFast),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, ng_i32,
                                 total_tiles, idual_i32, icr_i32)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kComovingDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_comoving_full_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::pdf::ComovingGridDesc *d_descs,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] std::size_t ng,
    [[maybe_unused]] std::int32_t total_tiles, [[maybe_unused]] const enzo::eos::EOSParams &ep,
    [[maybe_unused]] Real gterm, [[maybe_unused]] bool need_p, [[maybe_unused]] int idual_l,
    [[maybe_unused]] int imethod_l, [[maybe_unused]] int icr_l, [[maybe_unused]] bool has_dense) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  using detail::DirectStatId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (ng == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (h2d_bytes > 0u && d_stage != nullptr && h_stage != nullptr && d_stage != h_stage) {
    if (!enzo::graph::upload_h2d_ring_async(be, d_stage, h_stage, h2d_bytes) &&
        !detail::stage_h2d(be, d_stage, h_stage, h2d_bytes)) {
      return false;
    }
  }
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);
  const enzo::graph::Dim3 grid{static_cast<std::uint32_t>(total_tiles), 1u, 1u};
  const enzo::graph::Dim3 block{256u, 1u, 1u};
  const bool fast_ideal_de =
      (!has_dense && need_p && idual_l == 1 && icr_l == 0 && ep.equation_of_state == 0 &&
       ep.eos_type == 0 && ep.use_mhd == 0 && ep.use_mhd_ct == 0 && ep.pressure_free == 0 &&
       ep.cr_model == 0 && ep.include_crs == 0 && imethod_l != enzo::eos::kHydroMethodZeus &&
       ep.hydro_method != enzo::eos::kHydroMethodMhdRk);
  if (fast_ideal_de) {
    const auto k_fast = detail::kernel((ep.multi_species > 1) ? DirectKernelId::kComovingIdealDeH2
                                                              : DirectKernelId::kComovingIdealDe);
    if (k_fast) {
      if (!enzo::graph::launch_typed(be, k_fast, grid, block, 0u, d_descs, d_toffs, ng_i32,
                                     total_tiles, ep.gamma, ep.tiny_val, ep.min_support_coeff,
                                     ep.temp_units, gterm)) {
        return false;
      }
      if (!enzo::graph::finish_direct_launch(be, false)) {
        return false;
      }
      detail::record_stat(DirectStatId::kComovingDirect);
      return true;
    }
  }
  const std::int32_t need_p_i32 = need_p ? 1 : 0;
  const std::int32_t idual_i32 = static_cast<std::int32_t>(idual_l);
  const std::int32_t imethod_i32 = static_cast<std::int32_t>(imethod_l);
  const std::int32_t icr_i32 = static_cast<std::int32_t>(icr_l);
  if (!enzo::graph::launch_typed(be, detail::kernel(DirectKernelId::kComovingFull), grid, block, 0u,
                                 d_descs, d_toffs, ng_i32, total_tiles, ep, gterm, need_p_i32,
                                 idual_i32, imethod_i32, icr_i32)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(DirectStatId::kComovingDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_ufg_pack_flux_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes, [[maybe_unused]] const enzo::ufg::UfgFluxPackTask *d_pt,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] std::size_t n_tasks,
    [[maybe_unused]] std::int32_t total_tiles, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_tasks == 0u || total_tiles <= 0 || d_pt == nullptr || d_toffs == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(n_tasks);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kUfgPackFlux),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_pt, d_toffs, nt_i32,
                                 total_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kUfgFluxDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_ufg_proj_unpack_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes, [[maybe_unused]] const enzo::ufg::ProjUnpackDesc *d_u,
    [[maybe_unused]] const enzo::ufg::ProjFieldMeta *d_m,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] std::size_t n_descs,
    [[maybe_unused]] std::int32_t total_tiles, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs == 0u || total_tiles <= 0 || d_u == nullptr || d_m == nullptr || d_toffs == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kUfgProjUnpack),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_u, d_m, d_toffs, nd_i32,
                                 total_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kUfgProjDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pdf_pack_subboxes_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::grav_xrank::SubBoxPackDesc *d_p,
    [[maybe_unused]] const enzo::pdf::SubBoxBatchTilePOD *d_tiles, [[maybe_unused]] Real *d_out,
    [[maybe_unused]] std::int32_t n_tiles, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_tiles <= 0 || d_p == nullptr || d_tiles == nullptr || d_out == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPdfPackSubboxes),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(n_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_p, d_tiles, d_out,
                                 n_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_pdf_add_subboxes_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::grav_xrank::SubBoxAddDesc *d_a,
    [[maybe_unused]] const enzo::pdf::SubBoxBatchTilePOD *d_tiles,
    [[maybe_unused]] const Real *d_in, [[maybe_unused]] std::int32_t n_tiles,
    [[maybe_unused]] bool overwrite, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_tiles <= 0 || d_a == nullptr || d_tiles == nullptr || d_in == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const detail::DirectKernelId kid = overwrite ? detail::DirectKernelId::kPdfAddSubboxesCopy
                                               : detail::DirectKernelId::kPdfAddSubboxesAtomic;
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(
          be, detail::kernel(kid), enzo::graph::Dim3{static_cast<std::uint32_t>(n_tiles), 1u, 1u},
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_a, d_tiles, d_in, n_tiles) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, false))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPdfDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_rt_find_max_rad_level_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::pdf::RadCountDescPOD *d_descs,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] std::int32_t *d_hit,
    [[maybe_unused]] std::int32_t *h_hit_out, [[maybe_unused]] std::size_t n_descs,
    [[maybe_unused]] std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs == 0u || total_tiles <= 0 || d_descs == nullptr || d_toffs == nullptr ||
      d_hit == nullptr || h_hit_out == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !be->memset_d8_async(d_hit, 0u, sizeof(std::int32_t)) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kRtFindMaxRadLevel),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, d_hit,
                                 nd_i32, total_tiles) ||
      !detail::stage_d2h(be, h_hit_out, d_hit, sizeof(std::int32_t)) ||
      !enzo::graph::finish_direct_launch(be, /*force_sync=*/true)) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kRtMaxRadDirect);
  return true;
#else
  return false;
#endif
}

}  // namespace enzo::sbc::runtime
