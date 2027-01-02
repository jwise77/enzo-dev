/***********************************************************************
/
/  INTERNAL KERNEL REGISTRY, STATS, & LIFECYCLE FOR `enzo_sbc_blob`
/
/  PURPOSE:
/    Centralizes offline-blob loading (`BlobModuleLoader`), kernel handle
/    lookup (`DirectKernelId`), atomic telemetry (`DirectStatId`), and
/    cache-invalidation cleanup hooks shared across `DirectDispatch_*.C`.
/
************************************************************************/

#ifndef ENZO_GRAPH_DIRECT_BLOB_REGISTRY_H_
#define ENZO_GRAPH_DIRECT_BLOB_REGISTRY_H_

#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphLaunchHelpers.h"

namespace enzo::sbc::runtime::detail {

enum class DirectKernelId : std::uint16_t {
  kProlongNew = 0,
  kProlongOld,
  kProlongInterpScalar,
  kRestoreDe,
  kSibD2d,
  kGravPotGrad,
  kGravRadPres,
  kZeroSlabsBatch,
  kPdfPgm1,
  kPdfPotProlong,
  kPdfOverlapCopy,
  kPdfOverlapAdd,
  kPdfBaryonDep,
  kPdfComovSub,
  kUfgProjRestrict,
  kUfgProjPost,
  kUfgBfPass,
  kUfgCellWave,
  kFluxAdd,
  kD2dCopyBatch,
  kPotCopyShell,
  kPotPackFaces,
  kSbcPackParentBoxes,
  kComovingFast,
  kComovingFull,
  kComovingIdealDe,
  kComovingIdealDeH2,
  kCflMeshMin,
  kCflPartUniformMin,
  kPartAdvUniform,
  kPartAdvHetero,
  kPartAccGather,
  kPartZeroGmfp,
  kPartDepRank,
  kStarFilterBatch,
  kStarGatherStates,
  kRhCopyZones,
  kRhDilateX,
  kRhDilateY,
  kRhDilateZ,
  kIfvProlongK1,
  kIfvProlongK2,
  kRebinGatherLocal,
  kRebinWriteback,
  kDseSourceSubbricks,
  kPmffDepRank,
  kPmffThreshBits,
  kRhFlagK1,
  kRhFlagK2,
  kRhSubtreeComplete,
  kRhProtoBoxSig,
  kRebinClassifyWarp,
  kRebinInplaceCollapse,
  kRebinHistFused1blk,
  kRebinHistWarp,
  kRebinColScan,
  kRebinStageAIdentity,
  kRebinStageAScatter,
  kRebinMedRadixSort,
  kRebinBigPack,
  kRebinBigHist,
  kRebinBigScan,
  kRebinBigScatter,
  kRebinBigUnpack,
  kSibPack,
  kSibUnpack,
  kUfgPackFlux,
  kUfgProjUnpack,
  kPdfPackSubboxes,
  kPdfAddSubboxesCopy,
  kPdfAddSubboxesAtomic,
  kRtFindMaxRadLevel,
  kDseRadialShell,
  kPartSparseScatter,
  kPartApplyMirrorPatches,
  kRhPackXrank,
  kRhUnpackXrank,
  kRebinCountWirePeers,
  kRebinBucketWireTileCount,
  kRebinBucketWirePeerScan,
  kRebinBucketWireTileScatter,
  kRebinExtractWireDstIdx,
  kCount
};

enum class DirectStatId : std::uint16_t {
  kSbcGraphHits = 0,
  kSbcGraphBuilds,
  kSbcDirect,
  kSibDirect,
  kGravPotDirect,
  kGravRpDirect,
  kZeroSlabsDirect,
  kPdfDirect,
  kUfgProjDirect,
  kUfgFluxDirect,
  kFluxAddDirect,
  kD2dCopyDirect,
  kPotCopyDirect,
  kComovingDirect,
  kCflMeshDirect,
  kCflPartDirect,
  kPartAdvDirect,
  kPartAccDirect,
  kPartZeroDirect,
  kPartDepDirect,
  kStarFltDirect,
  kStarGthDirect,
  kPartMirrorDirect,
  kRhCopyDirect,
  kRhDilateDirect,
  kRhIfvDirect,
  kRebinPermDirect,
  kRebinClsDirect,
  kRebinHistDirect,
  kRebinSortDirect,
  kDseSrcDirect,
  kRhPmffDirect,
  kRhFlagDirect,
  kRhSubDirect,
  kRhSigDirect,
  kRtMaxRadDirect,
  kCount
};

// Ensures GPU graphs are enabled and `enzo_sbc_blob` is loaded, writing the active
// backend to `out_be`. Returns false when graphs are disabled or module load failed.
bool acquire_runtime(enzo::graph::GpuGraphBackend *&out_be) noexcept;

// Returns the resolved kernel handle for `id` (or an empty handle if unavailable/optional).
enzo::graph::KernelHandle kernel(DirectKernelId id) noexcept;

// Atomically increments the telemetry counter identified by `id`.
void record_stat(DirectStatId id) noexcept;

// Registers an idempotent domain-resource cleanup callback invoked on cache invalidation
// and runtime shutdown before the device module is unloaded.
void register_internal_cleanup(void (*fn)() noexcept);

// Stream-ordered async H2D copy when `d_dst` and `h_src` are distinct non-null buffers
// (delegates to `stage_h2d_if_needed`, which preserves distinct-buffer copies under USM).
inline bool stage_h2d(enzo::graph::GpuGraphBackend *be, void *d_dst, const void *h_src,
                      std::size_t bytes) noexcept {
  return enzo::graph::stage_h2d_if_needed(be, d_dst, h_src, bytes);
}

// Stream-ordered async D2H copy when `h_dst` and `d_src` are distinct non-null buffers
// (delegates to `stage_d2h_if_needed`, which preserves distinct-buffer copies under USM).
inline bool stage_d2h(enzo::graph::GpuGraphBackend *be, void *h_dst, const void *d_src,
                      std::size_t bytes) noexcept {
  return enzo::graph::stage_d2h_if_needed(be, h_dst, d_src, bytes);
}

}  // namespace enzo::sbc::runtime::detail

#endif  // ENZO_GRAPH_DIRECT_BLOB_REGISTRY_H_
