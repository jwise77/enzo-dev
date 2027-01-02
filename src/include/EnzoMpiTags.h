/***********************************************************************
/
/  STANDALONE MPI TAG REGISTRY (SHARED ACROSS ENZO & AUXILIARY TOOLS)
/
/  PURPOSE:
/    Single source of truth for MPI tags across `src/enzo/` and
/    `src/P-GroupFinder/` (`enzo_core`-only linkage) without pulling in
/    `macros_and_parameters.h` or colliding with tool-local macros.
/
************************************************************************/

#ifndef ENZO_MPI_TAGS_H_
#define ENZO_MPI_TAGS_H_

namespace enzo::mpi::Tag {
enum : int {
  kTranspose = 10,
  kSendRegion,
  kFlux,
  kPhoton,
  kPhotonGroup,
  kSendStar,
  kSendPmFlag,
  kSendPart,
  kSendMarker,
  kSendActiveParticle,
  kCoalescedHalo,
  kPotentialFace,
  kDepositParticleMass,
  kPrepareGmf1,
  kPrepareGmf2aBaryon,
  kPrepareGmf2aSibling,
  kPrepareGmf2b,
  kCopyOverlappingMass,
  kCopyZonesFromOldGrids,
  kParticleRebinNbx,
  kParticleLoadBalanceNbx,
  kShareStarsNbx,
  kStarAccrOverflowNbx,
  kShareActiveParticlesNbx,
  kDepositPmFlagNbx,
  kSphereRadialQueryNbx,
  kSphereRadialReplyNbx,
  kSphereSinkClaimNbx,
  kSphereSinkReplyNbx,
  kSphereSourceNbx,
  kStarMergeHaloNbx,
  kStarMergeChainNbx,
  kLwLetRequestNbx,
  kLwLetReplyNbx,
  kFldEmissivityNbx,
  kActiveParticleMergeHaloNbx,
  kActiveParticleMergeMigrateNbx,
  kActiveParticleAccrQueryNbx,
  kActiveParticleAccrReplyNbx,
  kFofRingRight,
  kFofRingLeft,
  kFofGroupParticlesNbx,
  kFofCatalogueGather,
  kFofSubfindMeta,
  kFofSubfindPayload,
  kFofInputScatterNbx,
  kEnzoVectorAll,
  kEnzoVectorComponent,
  kTopologyCalibrate,
  kInterpolateCrossRankBatch,
  kRtOverlayTier1SetupNbx,
  kRtOverlayEmittersNbx,
  kRtOverlayTier2AbsorbersNbx,
  kRtOverlayTier2AbsorbersNodeNbx,
  kRtOverlayTier2RatesNodeNbx,
  kRtOverlayTier2RatesNbx,
  kRtOverlayFinalizeNbx,
  kParentBoundary,
  kShareMCTracersNbx,
  kMCTracerCoarseInflowReqNbx,
  kMCTracerCoarseInflowRepNbx,
  kSendMCTracers,
  kStarIndivSidecarNbx,
  kStarChemHeaderNbx,
  kIndivStarMustRefineNbx,
  kUfgFlux,
  kUfgProject,
  kRtIpcWaveMeta,
  kRtIpcRegridMeta,
  kRtIpcMergeMeta,
  kRtAsyncLeaderTerm,
  kKnownPeerP2p,
  kFlaggingHalo,
  kGpuCommBulk,
  // Multi-field base tag (kSendPartFieldBase + field); must remain last.
  kSendPartFieldBase,
};
}  // namespace enzo::mpi::Tag

#endif  // ENZO_MPI_TAGS_H_
