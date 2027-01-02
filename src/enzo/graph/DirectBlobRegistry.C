/***********************************************************************
/
/  DIRECT-LAUNCH BLOB MODULE REGISTRY, STATS, & STREAM UTILITIES
/
************************************************************************/

#include "graph/DirectBlobRegistry.h"
#include "graph/SbcGraphRuntime.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <mutex>

#include "graph/GraphCacheUtils.h"

#if defined(ENZO_GPU_GRAPHS)
namespace enzo::graph::blobs {
extern const unsigned char enzo_sbc_blob[];
extern const std::size_t enzo_sbc_blob_size;
}  // namespace enzo::graph::blobs
#endif

namespace enzo::sbc::runtime {

#if defined(ENZO_GPU_GRAPHS)
namespace {

using detail::DirectKernelId;
using detail::DirectStatId;

constexpr std::size_t kKernelCount = static_cast<std::size_t>(DirectKernelId::kCount);
constexpr std::size_t kStatCount = static_cast<std::size_t>(DirectStatId::kCount);
constexpr std::size_t kMaxInternalCleanups = 32u;

struct KernelSpec {
  DirectKernelId id;
  const char *symbol;
  bool optional;
};

constexpr KernelSpec kKernelSpecs[] = {
    {DirectKernelId::kProlongNew, "enzo_sbc_prolong_r2_new", false},
    {DirectKernelId::kProlongOld, "enzo_sbc_prolong_r2_old", false},
    {DirectKernelId::kProlongInterpScalar, "enzo_sbc_prolong_r2_interp_scalar", false},
    {DirectKernelId::kRestoreDe, "enzo_sbc_restore_de", false},
    {DirectKernelId::kSibD2d, "enzo_sbc_sib_d2d", false},
    {DirectKernelId::kGravPotGrad, "enzo_grav_pot_grad", false},
    {DirectKernelId::kGravRadPres, "enzo_grav_rad_pres", false},
    {DirectKernelId::kZeroSlabsBatch, "enzo_zero_slabs_batch", false},
    {DirectKernelId::kPdfPgm1, "enzo_pdf_pgm1", false},
    {DirectKernelId::kPdfPotProlong, "enzo_pdf_pot_prolong", false},
    {DirectKernelId::kPdfOverlapCopy, "enzo_pdf_overlap_copy", false},
    {DirectKernelId::kPdfOverlapAdd, "enzo_pdf_overlap_add", false},
    {DirectKernelId::kPdfBaryonDep, "enzo_pdf_baryon_dep", false},
    {DirectKernelId::kPdfComovSub, "enzo_pdf_comov_sub", false},
    {DirectKernelId::kUfgProjRestrict, "enzo_ufg_proj_restrict", false},
    {DirectKernelId::kUfgProjPost, "enzo_ufg_proj_post", false},
    {DirectKernelId::kUfgBfPass, "enzo_ufg_bf_pass", false},
    {DirectKernelId::kUfgCellWave, "enzo_ufg_cell_wave", false},
    {DirectKernelId::kFluxAdd, "enzo_flux_add", false},
    {DirectKernelId::kD2dCopyBatch, "enzo_d2d_copy_batch", false},
    {DirectKernelId::kPotCopyShell, "enzo_pot_copy_shell", false},
    {DirectKernelId::kPotPackFaces, "enzo_pot_pack_faces", false},
    {DirectKernelId::kSbcPackParentBoxes, "enzo_sbc_pack_parent_boxes", false},
    {DirectKernelId::kComovingFast, "enzo_comoving_fast", false},
    {DirectKernelId::kComovingFull, "enzo_comoving_full", false},
    {DirectKernelId::kComovingIdealDe, "enzo_comoving_ideal_de", true},
    {DirectKernelId::kComovingIdealDeH2, "enzo_comoving_ideal_de_h2", true},
    {DirectKernelId::kCflMeshMin, "enzo_cfl_mesh_min", true},
    {DirectKernelId::kCflPartUniformMin, "enzo_cfl_part_uniform_min", true},
    {DirectKernelId::kPartAdvUniform, "enzo_part_adv_uniform", false},
    {DirectKernelId::kPartAdvHetero, "enzo_part_adv_hetero", false},
    {DirectKernelId::kPartAccGather, "enzo_part_acc_gather", false},
    {DirectKernelId::kPartZeroGmfp, "enzo_part_zero_gmfp", false},
    {DirectKernelId::kPartDepRank, "enzo_part_dep_rank", false},
    {DirectKernelId::kStarFilterBatch, "enzo_star_filter_batch", false},
    {DirectKernelId::kStarGatherStates, "enzo_star_gather_states", false},
    {DirectKernelId::kRhCopyZones, "enzo_rh_copy_zones", false},
    {DirectKernelId::kRhDilateX, "enzo_rh_dilate_x", false},
    {DirectKernelId::kRhDilateY, "enzo_rh_dilate_y", false},
    {DirectKernelId::kRhDilateZ, "enzo_rh_dilate_z", false},
    {DirectKernelId::kIfvProlongK1, "enzo_ifv_prolong_k1", false},
    {DirectKernelId::kIfvProlongK2, "enzo_ifv_prolong_k2", false},
    {DirectKernelId::kRebinGatherLocal, "enzo_rebin_gather_local", false},
    {DirectKernelId::kRebinWriteback, "enzo_rebin_writeback", false},
    {DirectKernelId::kDseSourceSubbricks, "enzo_dse_source_subbricks", false},
    {DirectKernelId::kPmffDepRank, "enzo_pmff_dep_rank", false},
    {DirectKernelId::kPmffThreshBits, "enzo_pmff_thresh_bits", false},
    {DirectKernelId::kRhFlagK1, "enzo_rh_flag_k1", false},
    {DirectKernelId::kRhFlagK2, "enzo_rh_flag_k2", false},
    {DirectKernelId::kRhSubtreeComplete, "enzo_rh_subtree_complete", true},
    {DirectKernelId::kRhProtoBoxSig, "enzo_rh_proto_box_sig", true},
    {DirectKernelId::kRebinClassifyWarp, "enzo_rebin_classify_warp", true},
    {DirectKernelId::kRebinInplaceCollapse, "enzo_rebin_inplace_collapse", true},
    {DirectKernelId::kRebinHistFused1blk, "enzo_rebin_hist_fused_1blk", true},
    {DirectKernelId::kRebinHistWarp, "enzo_rebin_hist_warp", true},
    {DirectKernelId::kRebinColScan, "enzo_rebin_col_scan", true},
    {DirectKernelId::kRebinStageAIdentity, "enzo_rebin_stage_a_identity", true},
    {DirectKernelId::kRebinStageAScatter, "enzo_rebin_stage_a_scatter", true},
    {DirectKernelId::kRebinMedRadixSort, "enzo_rebin_med_radix_sort", true},
    {DirectKernelId::kRebinBigPack, "enzo_rebin_big_pack", true},
    {DirectKernelId::kRebinBigHist, "enzo_rebin_big_hist", true},
    {DirectKernelId::kRebinBigScan, "enzo_rebin_big_scan", true},
    {DirectKernelId::kRebinBigScatter, "enzo_rebin_big_scatter", true},
    {DirectKernelId::kRebinBigUnpack, "enzo_rebin_big_unpack", true},
    {DirectKernelId::kSibPack, "enzo_sbc_sib_pack", false},
    {DirectKernelId::kSibUnpack, "enzo_sbc_sib_unpack", false},
    {DirectKernelId::kUfgPackFlux, "enzo_ufg_pack_flux", false},
    {DirectKernelId::kUfgProjUnpack, "enzo_ufg_proj_unpack", false},
    {DirectKernelId::kPdfPackSubboxes, "enzo_pdf_pack_subboxes", false},
    {DirectKernelId::kPdfAddSubboxesCopy, "enzo_pdf_add_subboxes_copy", false},
    {DirectKernelId::kPdfAddSubboxesAtomic, "enzo_pdf_add_subboxes_atomic", false},
    {DirectKernelId::kRtFindMaxRadLevel, "enzo_rt_find_max_rad_level", false},
    {DirectKernelId::kDseRadialShell, "enzo_dse_radial_shell", false},
    {DirectKernelId::kPartSparseScatter, "enzo_part_sparse_scatter", false},
    {DirectKernelId::kPartApplyMirrorPatches, "enzo_part_apply_mirror_patches", false},
    {DirectKernelId::kRhPackXrank, "enzo_rh_pack_xrank", false},
    {DirectKernelId::kRhUnpackXrank, "enzo_rh_unpack_xrank", false},
    {DirectKernelId::kRebinCountWirePeers, "enzo_rebin_count_wire_peers", true},
    {DirectKernelId::kRebinBucketWireTileCount, "enzo_rebin_bucket_wire_tile_count", true},
    {DirectKernelId::kRebinBucketWirePeerScan, "enzo_rebin_bucket_wire_peer_scan", true},
    {DirectKernelId::kRebinBucketWireTileScatter, "enzo_rebin_bucket_wire_tile_scatter", true},
    {DirectKernelId::kRebinExtractWireDstIdx, "enzo_rebin_extract_wire_dst_idx", true},
};
static_assert(sizeof(kKernelSpecs) / sizeof(kKernelSpecs[0]) == kKernelCount,
              "kKernelSpecs must cover every DirectKernelId");

struct StatPrintSpec {
  DirectStatId id;
  const char *label;
};

constexpr StatPrintSpec kFlatStatSpecs[] = {
    {DirectStatId::kSbcDirect, "sbc"},
    {DirectStatId::kSibDirect, "sib"},
    {DirectStatId::kGravPotDirect, "grav_pot"},
    {DirectStatId::kGravRpDirect, "grav_rp"},
    {DirectStatId::kZeroSlabsDirect, "zero_batch"},
    {DirectStatId::kPdfDirect, "pdf"},
    {DirectStatId::kUfgProjDirect, "ufg_proj"},
    {DirectStatId::kUfgFluxDirect, "ufg_flux"},
    {DirectStatId::kFluxAddDirect, "flux_add"},
    {DirectStatId::kD2dCopyDirect, "d2d_copy"},
    {DirectStatId::kPotCopyDirect, "pot_copy"},
    {DirectStatId::kComovingDirect, "comov"},
    {DirectStatId::kCflMeshDirect, "cfl_mesh"},
    {DirectStatId::kCflPartDirect, "cfl_part"},
    {DirectStatId::kPartAdvDirect, "p_adv"},
    {DirectStatId::kPartAccDirect, "p_acc"},
    {DirectStatId::kPartZeroDirect, "p_zero"},
    {DirectStatId::kPartDepDirect, "p_dep"},
    {DirectStatId::kStarFltDirect, "s_flt"},
    {DirectStatId::kStarGthDirect, "s_gth"},
    {DirectStatId::kPartMirrorDirect, "p_mir"},
    {DirectStatId::kRhCopyDirect, "rh_cp"},
    {DirectStatId::kRhDilateDirect, "rh_dil"},
    {DirectStatId::kRhIfvDirect, "rh_ifv"},
    {DirectStatId::kDseSrcDirect, "dse"},
    {DirectStatId::kRhPmffDirect, "pmff"},
    {DirectStatId::kRhFlagDirect, "rflag"},
    {DirectStatId::kRhSubDirect, "rsub"},
    {DirectStatId::kRhSigDirect, "rsig"},
    {DirectStatId::kRtMaxRadDirect, "rt_mrl"},
};

std::atomic<std::uint64_t> g_stats[kStatCount]{};
std::atomic<bool> g_state_alive{false};
void (*g_slot_invalidator)() noexcept = nullptr;

std::mutex g_cleanup_mu;
void (*g_internal_cleanups[kMaxInternalCleanups])() noexcept = {};
std::size_t g_num_internal_cleanups = 0;

inline std::uint64_t load_stat(DirectStatId id) noexcept {
  return g_stats[static_cast<std::size_t>(id)].load(std::memory_order_relaxed);
}

void run_internal_cleanups() noexcept {
  void (*snapshot[kMaxInternalCleanups])() noexcept = {};
  std::size_t n = 0;
  {
    std::lock_guard<std::mutex> lock(g_cleanup_mu);
    n = g_num_internal_cleanups;
    for (std::size_t i = 0; i < n; ++i) {
      snapshot[i] = g_internal_cleanups[i];
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (snapshot[i] != nullptr) {
      snapshot[i]();
    }
  }
}

void print_sbc_runtime_profile() noexcept {
  std::uint64_t total = 0;
  for (std::size_t i = 0; i < kStatCount; ++i) {
    if (i == static_cast<std::size_t>(DirectStatId::kSbcGraphBuilds)) {
      continue;
    }
    total += g_stats[i].load(std::memory_order_relaxed);
  }
  if (total == 0) {
    return;
  }
  auto *gbe = enzo::graph::active_backend();
  const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
  char buf[1024];
  int pos =
      std::snprintf(buf, sizeof(buf), "[OMP_GPU_GRAPH] Direct (%s): sbc_graph=%llu(b=%llu)", bname,
                    static_cast<unsigned long long>(load_stat(DirectStatId::kSbcGraphHits)),
                    static_cast<unsigned long long>(load_stat(DirectStatId::kSbcGraphBuilds)));
  for (const auto &spec : kFlatStatSpecs) {
    if (pos < 0 || static_cast<std::size_t>(pos) >= sizeof(buf)) {
      break;
    }
    if (spec.id == DirectStatId::kDseSrcDirect) {
      const int added =
          std::snprintf(buf + pos, sizeof(buf) - static_cast<std::size_t>(pos),
                        " rebin=%llu(cls=%llu,h=%llu,ab=%llu)",
                        static_cast<unsigned long long>(load_stat(DirectStatId::kRebinPermDirect)),
                        static_cast<unsigned long long>(load_stat(DirectStatId::kRebinClsDirect)),
                        static_cast<unsigned long long>(load_stat(DirectStatId::kRebinHistDirect)),
                        static_cast<unsigned long long>(load_stat(DirectStatId::kRebinSortDirect)));
      if (added < 0) {
        break;
      }
      pos += added;
      if (static_cast<std::size_t>(pos) >= sizeof(buf)) {
        break;
      }
    }
    const int added =
        std::snprintf(buf + pos, sizeof(buf) - static_cast<std::size_t>(pos), " %s=%llu",
                      spec.label, static_cast<unsigned long long>(load_stat(spec.id)));
    if (added < 0) {
      break;
    }
    pos += added;
  }
  std::printf("%s\n", buf);
}

void invalidate_all() noexcept;

struct DirectBlobState {
  enzo::graph::GpuGraphBackend *backend = nullptr;
  enzo::graph::BlobModuleLoader loader{};
  enzo::graph::KernelHandle kernels[kKernelCount]{};
  enzo::graph::GraphCacheLifecycle lifecycle{};
  bool ready = false;
  bool attempted = false;

  DirectBlobState() noexcept { g_state_alive.store(true, std::memory_order_release); }
  ~DirectBlobState() noexcept {
    g_state_alive.store(false, std::memory_order_release);
    shutdown();
  }

  void fill_bindings(enzo::graph::KernelBinding (&out)[kKernelCount]) noexcept {
    for (std::size_t i = 0; i < kKernelCount; ++i) {
      const auto &spec = kKernelSpecs[i];
      out[i] = enzo::graph::KernelBinding{spec.symbol, &kernels[static_cast<std::size_t>(spec.id)],
                                          spec.optional, false};
    }
  }

  void shutdown() noexcept {
    run_internal_cleanups();
    enzo::graph::KernelBinding bindings[kKernelCount]{};
    fill_bindings(bindings);
    loader.unload(backend, bindings);
    backend = nullptr;
    ready = false;
    attempted = false;
  }

  bool ensure_init() noexcept {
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
    enzo::graph::KernelBinding bindings[kKernelCount]{};
    fill_bindings(bindings);
    if (!loader.load(gbe, enzo::graph::blobs::enzo_sbc_blob, enzo::graph::blobs::enzo_sbc_blob_size,
                     bindings)) {
      backend = nullptr;
      ready = false;
      attempted = true;
      return false;
    }
    backend = gbe;
    lifecycle.register_once(&invalidate_all, nullptr, nullptr, &print_sbc_runtime_profile);
    ready = true;
    return true;
  }
};

DirectBlobState &blob_state() noexcept {
  static DirectBlobState inst;
  return inst;
}

void invalidate_all() noexcept {
  if (g_slot_invalidator != nullptr) {
    g_slot_invalidator();
  }
  run_internal_cleanups();
  if (g_state_alive.load(std::memory_order_acquire)) {
    blob_state().shutdown();
  }
}

}  // namespace
#endif  // ENZO_GPU_GRAPHS

namespace detail {

bool acquire_runtime(enzo::graph::GpuGraphBackend *&out_be) noexcept {
  out_be = nullptr;
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  auto &st = blob_state();
  if (!st.ensure_init() || st.backend == nullptr) {
    return false;
  }
  out_be = st.backend;
  return true;
#else
  return false;
#endif
}

enzo::graph::KernelHandle kernel([[maybe_unused]] DirectKernelId id) noexcept {
#if defined(ENZO_GPU_GRAPHS)
  const auto idx = static_cast<std::size_t>(id);
  if (idx >= kKernelCount || !g_state_alive.load(std::memory_order_acquire)) {
    return enzo::graph::KernelHandle{};
  }
  return blob_state().kernels[idx];
#else
  return enzo::graph::KernelHandle{};
#endif
}

void record_stat([[maybe_unused]] DirectStatId id) noexcept {
#if defined(ENZO_GPU_GRAPHS)
  const auto idx = static_cast<std::size_t>(id);
  if (idx < kStatCount) {
    g_stats[idx].fetch_add(1u, std::memory_order_relaxed);
  }
#endif
}

void register_internal_cleanup([[maybe_unused]] void (*fn)() noexcept) {
#if defined(ENZO_GPU_GRAPHS)
  if (fn == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> lock(g_cleanup_mu);
  for (std::size_t i = 0; i < g_num_internal_cleanups; ++i) {
    if (g_internal_cleanups[i] == fn) {
      return;
    }
  }
  if (g_num_internal_cleanups < kMaxInternalCleanups) {
    g_internal_cleanups[g_num_internal_cleanups++] = fn;
  }
#endif
}

}  // namespace detail

void register_slot_graph_invalidator([[maybe_unused]] void (*fn)() noexcept) {
#if defined(ENZO_GPU_GRAPHS)
  g_slot_invalidator = fn;
#endif
}

enzo::graph::GpuGraphBackend *backend_if_ready() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_state_alive.load(std::memory_order_acquire)) {
    return nullptr;
  }
  auto &st = blob_state();
  return st.ready ? st.backend : nullptr;
#else
  return nullptr;
#endif
}

bool try_upload_staging_async([[maybe_unused]] void *d_dst, [[maybe_unused]] const void *h_src,
                              [[maybe_unused]] std::size_t bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  if (bytes == 0 || d_dst == nullptr || h_src == nullptr || d_dst == h_src) {
    return true;
  }
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (!detail::acquire_runtime(be)) {
    return false;
  }
  return be->memcpy_h2d_async(d_dst, h_src, bytes);
#else
  return false;
#endif
}

bool try_download_staging_async([[maybe_unused]] void *h_dst, [[maybe_unused]] const void *d_src,
                                [[maybe_unused]] std::size_t bytes) {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  if (bytes == 0 || h_dst == nullptr || d_src == nullptr || h_dst == d_src) {
    return true;
  }
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (!detail::acquire_runtime(be)) {
    return false;
  }
  return be->memcpy_d2h_async(h_dst, d_src, bytes);
#else
  return false;
#endif
}

bool sync_direct_stream() {
#if defined(ENZO_GPU_GRAPHS)
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  auto *be = backend_if_ready();
  if (be == nullptr) {
    return false;
  }
  return be->sync();
#else
  return false;
#endif
}

}  // namespace enzo::sbc::runtime
