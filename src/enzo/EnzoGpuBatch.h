#ifndef ENZO_GPU_BATCH_H_
#define ENZO_GPU_BATCH_H_

#include "macros_and_parameters.h"
#include "typedefs.h"

struct HierarchyEntry;
struct LevelHierarchyEntry;
struct SiblingGridList;
struct TopGridData;
struct fluxes;
class grid;
class ProtoSubgrid;

struct EnzoGpuBatch {
  /* Batched GPU RebuildHierarchy::FindSubgrids (Methods 2/4/6/8 + FlagBufferZones + StaticRegions).
     Returns true if handled on GPU, false to fall back to the host FindSubgrids path. */
  static bool FindSubgridsLevelDevice(HierarchyEntry *Grids[], Eint count, Eint level,
                                      Eint &TotalFlaggedCells, Eint &FlaggedGrids);

  /* Populate a ProtoSubgrid's active GridFlaggingField directly from a compact 1-byte active mask. */
  static void InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g, const std::uint8_t *mask);

  /* Batched GPU PrepareDensityField level operations (zero GravMass/Baryons D2H). */
  static bool DepositParticleMassFieldLevelDevice(HierarchyEntry *Grids[], Eint StartGrid,
                                                  Eint EndGrid, FLOAT EvaluateTime);
  static bool PrepareGMF1LevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid);
  static bool PrepareGMF2aLevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                      SiblingGridList SiblingList[], TopGridData *MetaData,
                                      Eint level, FLOAT When);
  static bool PrepareGMF2bLevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                      Eint level);
  static bool CopyOverlappingMassFieldLevelDevice(HierarchyEntry *Grids[], Eint StartGrid,
                                                  Eint EndGrid, SiblingGridList SiblingList[],
                                                  TopGridData *MetaData);

  /* Batched GPU UpdateFromFinerGrids fused projection + refined flux correction. */
  static bool UpdateFromFinerGridsFluxLevelDevice(HierarchyEntry *Grids[],
                                                  const Eint *local_flux_grids, Eint nloc_flux,
                                                  Eint NumberOfSubgrids[],
                                                  fluxes **SubgridFluxesEstimate[],
                                                  LevelHierarchyEntry *SUBlingList[],
                                                  TopGridData *MetaData);

  /* Batched GPU scan of device-resident ParticleType arrays for new Star candidates.
     out_status[i]: 0 = GPU-scanned, no candidate; 1 = GPU-scanned, candidate(s) found;
                    2 = not device-resident (caller should scan on host). */
  static void ScanNewStarParticleCandidatesDevice(grid *const *grids, Eint ngrids,
                                                  std::uint8_t *out_status);

  /* Batched GPU fused particle position/velocity update across all local grids on a level.
     Returns true if handled on GPU, false to fall back to per-grid UpdateParticlePositions. */
  static bool UpdateParticlePositionsLevelDevice(HierarchyEntry *Grids[], Eint NumberOfGrids);

  /* Batched GPU comoving expansion terms across all local grids on a level (1 launch/level). */
  static bool ComovingExpansionTermsLevelDevice(HierarchyEntry *Grids[], Eint NumberOfGrids);

  /* Batched GPU AddToBoundaryFluxes across all local grids on a level (1 launch/level). */
  static bool AddToBoundaryFluxesLevelDevice(HierarchyEntry *Grids[],
                                             fluxes **SubgridFluxesEstimate[], Eint NumberOfGrids,
                                             Eint NumberOfSubgrids[]);

  /* Batched GPU RebuildHierarchy::DepositParticleMassFlaggingField (Method 4 CIC + 1-bit
     packed device PMFF bitmask consumed directly by FindSubgridsLevelDevice, 0 B kParticles D2H). */
  static bool DepositParticleMassFlaggingFieldLevelDevice(LevelHierarchyEntry *LevelArray[],
                                                          Eint level, Eint ParticleMassMethod,
                                                          Eint MustRefineMethod);
  static bool TryConsumeDevicePMFFBitmask(Eint level, grid *const *grids, Eint ngrids,
                                          const std::uint32_t *&d_bits_out,
                                          std::int64_t *per_grid_word_off_out);
  static void ReleaseDevicePMFFBitmask() noexcept;

  /* Batched GPU RebuildHierarchy::MoveAllParticles (RH_MoveUp) directly device-to-device.
     Keeps kParticles kDeviceValid on parents with 0 B kParticles D2H/H2D. */
  static bool MoveAllParticlesLevelDevice(grid *const *parents, const Eint *child_offsets,
                                          const Eint *child_counts, grid *const *children,
                                          Eint ngroups);

  /* Batched GPU scan of device-resident ParticlePosition arrays for sibling boundary crossers.
     out_status[i]: 0 = GPU-scanned, all particles inside active box (no sibling transfer needed);
                    1 = GPU-scanned, >=1 particle outside active box;
                    2 = not device-resident (caller should check on host). */
  static void ScanSiblingParticleCrossersDevice(grid *const *grids, Eint ngrids,
                                                std::uint8_t *out_status);

  /* Batched GPU RebuildHierarchy::CommunicationCollectParticles (SUBGRIDS_LOCAL, single-rank)
     scattering parent particles into new child subgrids device-to-device (0 B kParticles D2H/H2D). */
  static bool DistributeSubgridParticlesLocalDevice(HierarchyEntry *GridHierarchyPointer[],
                                                    Eint NumberOfGrids, grid *SubgridPointers[],
                                                    Eint NumberOfSubgrids);
};

#endif  // ENZO_GPU_BATCH_H_
