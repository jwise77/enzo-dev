/***********************************************************************
/
/  SHARED RUNTIME DISPATCHER FOR `enzo_sbc_blob` DIRECT & GRAPH KERNELS
/
/  PURPOSE:
/    Loads the offline-compiled `enzo_sbc_blob` module once per process
/    and dispatches AMR parent boundary prolongation, local sibling halo
/    D2D copies, and gravity potential-gradient / radiation-pressure
/    kernels directly on `GpuGraphBackend`'s driver stream (zero OpenMP
/    `libomptarget` / `cuLaunchHostFunc` overhead, zero `cuGraphInstantiate`
/    overhead on single-shot launches).
/
************************************************************************/

#ifndef ENZO_GRAPH_SBC_GRAPH_RUNTIME_H_
#define ENZO_GRAPH_SBC_GRAPH_RUNTIME_H_

#include <cstddef>
#include <cstdint>

#include "EnzoAccelKernels.h"
#include "EnzoHaloCopyBlock.h"
#include "EnzoTypes.h"
#include "PotentialBatchTypes.h"
#include "graph/CflDeviceKernels.h"
#include "graph/GpuGraphBackend.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/RhDeviceKernels.h"
#include "graph/RhSubtreeDeviceKernels.h"
#include "graph/RebinDeviceKernels.h"
#include "graph/SbcDeviceKernels.h"
#include "graph/UfgDeviceKernels.h"
#include "particles/DistributedSphereDeviceKernels.h"

namespace enzo::sbc::runtime {

// Registers a caller-owned slot-graph invalidator invoked before module unload.
void register_slot_graph_invalidator(void (*fn)() noexcept);

// Returns the active backend owning `enzo_sbc_blob` (or nullptr if unavailable).
enzo::graph::GpuGraphBackend *backend_if_ready() noexcept;

// Enqueues an asynchronous H2D staging upload on the direct-launch driver stream.
// Returns true iff the upload was enqueued asynchronously (caller must either execute
// a synchronizing direct launch or call `sync_direct_stream()` before using OpenMP/host).
bool try_upload_staging_async(void *d_dst, const void *h_src, std::size_t bytes);

// Enqueues an asynchronous D2H staging download on the direct-launch driver stream.
bool try_download_staging_async(void *h_dst, const void *d_src, std::size_t bytes);

// Synchronizes the direct-launch driver stream (no-op if backend is inactive).
bool sync_direct_stream();

// Direct stream-ordered launch of r=2 non-conservative prolongation (+ optional DualEnergy
// restore) via `GpuGraphBackend::launch_kernel` + `sync()`. Passes `(ov_c1, ov_c2)` directly
// by value with zero H2D transfer and zero graph instantiation overhead.
bool try_launch_sbc_prolong_r2_direct(const enzo::sbc::InterpSubDesc *d_subs,
                                      const enzo::sbc::InterpFieldMeta *d_metas,
                                      const std::int32_t *d_toffs, const std::int32_t *d_toffs_f,
                                      std::int32_t *d_err, std::int32_t nb, std::int32_t ntiles_f,
                                      std::int32_t ntiles_de, bool all_only_new, bool any_de,
                                      bool use_ov_coef, Real ov_c1, Real ov_c2, Real tiny_val,
                                      Real eps_denom);

// Builds a reusable 2-node executable CUDA/L0 graph (`prolong_r2_new` -> `restore_de`)
// for repeatedly replayed `all_only_new && any_de` cached slots.
bool try_build_sbc_new_graph(const enzo::sbc::InterpSubDesc *d_subs,
                             const enzo::sbc::InterpFieldMeta *d_metas, const std::int32_t *d_toffs,
                             const std::int32_t *d_toffs_f, std::int32_t *d_err, std::int32_t nb,
                             std::int32_t ntiles_f, std::int32_t ntiles_de, Real tiny_val,
                             Real eps_denom, enzo::graph::GraphExecHandle &out_exec);

// Launches a previously instantiated SBC graph executable and synchronizes.
bool try_launch_sbc_graph(enzo::graph::GraphExecHandle exec);

// RAII owner for a cached SBC executable graph handle (`enzo::graph::GraphExecHandle`).
// Automatically destroys the executable via `backend_if_ready()` on reset or destruction
// so callers never touch raw `GraphExecHandle` or `destroy_exec(...)`.
class ScopedSbcGraphExec {
 public:
  ScopedSbcGraphExec() noexcept = default;
  explicit ScopedSbcGraphExec(enzo::graph::GraphExecHandle exec) noexcept : exec_(exec) {}
  ~ScopedSbcGraphExec() noexcept { reset(); }

  ScopedSbcGraphExec(const ScopedSbcGraphExec &) = delete;
  ScopedSbcGraphExec &operator=(const ScopedSbcGraphExec &) = delete;

  ScopedSbcGraphExec(ScopedSbcGraphExec &&other) noexcept : exec_(other.exec_) {
    other.exec_ = enzo::graph::GraphExecHandle{};
  }
  ScopedSbcGraphExec &operator=(ScopedSbcGraphExec &&other) noexcept {
    if (this != &other) {
      reset();
      exec_ = other.exec_;
      other.exec_ = enzo::graph::GraphExecHandle{};
    }
    return *this;
  }

  bool valid() const noexcept { return static_cast<bool>(exec_); }
  explicit operator bool() const noexcept { return valid(); }

  enzo::graph::GraphExecHandle get() const noexcept { return exec_; }

  // Destroys any currently owned executable and adopts `next` (default empty).
  void reset(enzo::graph::GraphExecHandle next = enzo::graph::GraphExecHandle{}) noexcept;

  // Launches the owned executable via `try_launch_sbc_graph`.
  bool launch() const noexcept;

  // Builds a reusable 2-node executable graph (`prolong_r2_new` -> `restore_de`) into this slot.
  bool build_new(const enzo::sbc::InterpSubDesc *d_subs, const enzo::sbc::InterpFieldMeta *d_metas,
                 const std::int32_t *d_toffs, const std::int32_t *d_toffs_f, std::int32_t *d_err,
                 std::int32_t nb, std::int32_t ntiles_f, std::int32_t ntiles_de, Real tiny_val,
                 Real eps_denom);

 private:
  enzo::graph::GraphExecHandle exec_{};
};

// Direct stream-ordered launch of batched local sibling D2D halo copies (+ `sync()`).
bool try_launch_sib_d2d_direct(const enzo::amr::HaloCopyBlock *d_blocks,
                               const std::int32_t *d_toffs, std::size_t nblk,
                               std::int32_t total_tiles);

// Direct stream-ordered launch of batched gravitational potential-gradient acceleration
// (2nd-order stencil) with optional stream synchronization.
bool try_launch_grav_pot_grad_direct(const enzo::accel::GravPotAccelGridDesc *d_pg,
                                     const std::int32_t *d_pt, std::size_t n_pg,
                                     std::int32_t pt_tiles, Real a_scale, bool do_sync = true);

// Direct stream-ordered launch of batched radiation-pressure acceleration accumulation
// with optional stream synchronization.
bool try_launch_grav_rad_pres_direct(const enzo::accel::GravRadPresGridDesc *d_rg,
                                     const std::int32_t *d_rt, std::size_t n_rg,
                                     std::int32_t rt_tiles, bool do_sync = true);

// Direct stream-ordered launch of batched device slab zeroing (optional async H2D + `sync()`).
bool try_launch_zero_slabs_batch_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                        const enzo::pdf::ZeroSlabDesc *d_descs,
                                        const std::size_t *d_offs, std::size_t n_slabs,
                                        std::size_t total_items);

// Direct stream-ordered launch of PrepareGMF1 initialization (+ `sync()`).
bool try_launch_pdf_pgm1_direct(const enzo::pdf::Pgm1Desc *d_descs, const std::int32_t *d_toffs,
                                std::int32_t n_descs, std::int32_t total_tiles);

// Direct stream-ordered launch of coarse-to-fine gravitational potential prolongation (+ `sync()`).
bool try_launch_pdf_pot_prolong_direct(const enzo::pdf::PotProlongDesc *d_descs,
                                       const std::int32_t *d_toffs, std::int32_t n_descs,
                                       std::int32_t total_tiles);

// Direct stream-ordered launch of local GMF overlap copy/accumulate (optional `sync()`).
bool try_launch_pdf_overlap_direct(const enzo::pdf::GravOverlapBoxDesc *d_ov,
                                   const std::int32_t *d_ot, std::int32_t n_descs,
                                   std::int32_t total_tiles, bool overwrite, bool do_sync = true);

// Direct stream-ordered launch of masked baryon density deposition (optional `sync()`).
bool try_launch_pdf_baryon_dep_direct(const enzo::pdf::BaryDepDesc *d_bd,
                                      const std::int32_t *d_toffs,
                                      const enzo::pdf::SubCoverBox *d_bx, std::int32_t n_descs,
                                      std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered launch of comoving mean-density subtraction (optional `sync()`).
bool try_launch_pdf_comov_sub_direct(const enzo::pdf::ComovSubDesc *d_cm, const std::int32_t *d_ct,
                                     std::int32_t n_descs, std::int32_t total_tiles, Real avg_dens,
                                     bool do_sync = true);

// Direct stream-ordered chained launch of UFG restriction + DualEnergy restore (single `sync()`).
bool try_launch_ufg_proj_direct(const enzo::ufg::ProjPairDesc *d_pairs,
                                const enzo::ufg::ProjFieldMeta *d_metas,
                                const std::int32_t *d_nbf_offs, const std::int32_t *d_cell_offs,
                                std::size_t nb, std::int32_t total_nbf_tiles,
                                std::int32_t total_cell_tiles);

// Direct stream-ordered chained launch of UFG Pass 0 (BF) + all race-free cell waves
// (single `sync()` at the end of all waves).
bool try_launch_ufg_flux_direct(const enzo::ufg::FluxCorrectMeta *d_meta,
                                const enzo::ufg::UfgBfTask *d_bft, const std::int32_t *d_bfo,
                                const enzo::ufg::UfgCellTask *d_ct, const std::int32_t *d_co,
                                std::size_t n_bf_tasks, std::int32_t total_bf_tiles,
                                std::size_t n_waves, const int *wave_t_beg, const int *wave_t_end,
                                const std::size_t *wave_off_beg, const std::int32_t *wave_tiles,
                                const enzo::ufg::UfgWaveScalarParams &sp);

// Direct stream-ordered launch of boundary-flux accumulation (optional async H2D + `sync()`).
bool try_launch_flux_add_direct(void *d_buf, const void *h_buf, std::size_t h2d_bytes,
                                const enzo::pdf::FluxAddDesc *d_descs, const std::int32_t *d_toffs,
                                std::size_t ng, std::int32_t total_tiles);

// Direct stream-ordered launch of batched D2D OldBaryon/OldAccel copy (+ `sync()`).
bool try_launch_d2d_copy_batch_direct(const enzo::pdf::D2DCopyDesc *d_descs,
                                      const std::int32_t *d_toffs, std::size_t n_descs,
                                      std::int32_t total_tiles);

// Direct stream-ordered launch of outer-shell potential copy/average (+ `sync()`).
bool try_launch_pot_copy_shell_direct(const enzo::grav::PotDestDesc *d_dests,
                                      const enzo::grav::PotOverlapDesc *d_overlaps,
                                      const std::int32_t *d_toffs, std::size_t nd,
                                      std::int32_t total_tiles, bool override_do_avg,
                                      bool do_avg_override);

// Direct stream-ordered launch of outbound multi-rank potential boundary face packing.
bool try_launch_pot_pack_faces_direct(const enzo::grav::PotFacePackDesc *d_faces,
                                      const std::int32_t *d_toffs, enzo::Real *out_buf,
                                      std::size_t n_faces, std::int32_t total_tiles);

// Direct stream-ordered async upload + pack/time-blend of outbound cross-rank parent boxes.
bool try_launch_sbc_pack_parent_boxes_direct(void *d_stage, const void *h_stage,
                                             std::size_t h2d_bytes,
                                             const enzo::sbc::ParentPackDesc *d_descs,
                                             const std::int32_t *d_toffs, enzo::Real *d_send,
                                             std::size_t n_items, std::int32_t total_tiles);

// Direct stream-ordered launch of fast-path comoving Hubble expansion (optional async H2D + sync).
bool try_launch_comoving_fast_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::pdf::ComovingFastGridDesc *d_descs,
                                     const std::int32_t *d_toffs, std::size_t ng,
                                     std::int32_t total_tiles, int idual_l, int icr_l);

// Direct stream-ordered launch of full comoving Hubble expansion (with EOS pressure work &
// optional dense-output slopes; optional async H2D + single `sync()`).
bool try_launch_comoving_full_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::pdf::ComovingGridDesc *d_descs,
                                     const std::int32_t *d_toffs, std::size_t ng,
                                     std::int32_t total_tiles, const enzo::eos::EOSParams &ep,
                                     Real gterm, bool need_p, int idual_l, int imethod_l, int icr_l,
                                     bool has_dense = true);

// Direct stream-ordered min-reduction for batched mesh CFL timestep (optional deferred sync
// when fused with the subsequent uniform particle CFL reduction into one D2H + sync).
bool try_launch_cfl_mesh_min_direct(const enzo::cfl::CflGridDesc *d_descs,
                                    const std::int32_t *d_toffs, std::size_t n_descs,
                                    std::int32_t total_tiles, const enzo::cfl::CflScalarParams &sp,
                                    Real &out_dt, bool do_sync = true);

// Finishes a deferred-sync `try_launch_cfl_mesh_min_direct(..., do_sync=false)` when no
// uniform GPU particle CFL launch merged its download.
bool finish_cfl_mesh_min_direct(Real &out_dt);

// Direct stream-ordered min-reduction for uniform-cell rank particle CFL timestep (single `sync()`).
// When `out_merged_mesh_dt != nullptr`, also downloads the pending mesh CFL slot in the same D2H.
bool try_launch_cfl_part_uniform_min_direct(const Real *vx, const Real *vy, const Real *vz,
                                            const int *ptype, int lvl_begin, int n_lvl, int ndim,
                                            int deleted_type, Real dc0, Real dc1, Real dc2,
                                            Real tiny_v, Real huge_v, Real &out_dt,
                                            Real *out_merged_mesh_dt = nullptr);

// Direct stream-ordered uniform KDK rank-particle advance (+ `sync()`).
bool try_launch_part_adv_uniform_direct(Coord *px, Coord *py, Coord *pz, Real *vx, Real *vy,
                                        Real *vz, const Real *ax, const Real *ay, const Real *az,
                                        const int *ptype, int lvl_begin, int n_lvl, int ndim,
                                        int deleted_type, bool has_acc, bool comov, Real hdt,
                                        Real pcoef, Coord c1, Coord c2);

// Direct stream-ordered heterogeneous KDK rank-particle advance (optional async H2D + `sync()`).
bool try_launch_part_adv_hetero_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                       Coord *px, Coord *py, Coord *pz, Real *vx, Real *vy,
                                       Real *vz, const Real *ax, const Real *ay, const Real *az,
                                       const int *ptype, const int *pgidx,
                                       const enzo::part_dev::AdvGridParamPOD *d_gp, int lvl_begin,
                                       int n_lvl, int g_first, int num_lvl_grids, int ndim,
                                       int deleted_type);

// Direct stream-ordered CIC particle acceleration gather with persistent runtime descriptor
// staging (safe with `do_sync = false` for chaining between `grav_pot_grad` and `grav_rad_pres`).
bool try_launch_part_acc_gather_direct(const enzo::part_dev::AccGatherGridDescPOD *h_gd,
                                       int num_lvl_grids, const Coord *px, const Coord *py,
                                       const Coord *pz, const Real *vx, const Real *vy,
                                       const Real *vz, Real *pax, Real *pay, Real *paz,
                                       const int *ptype, const int *pgidx, int lvl_begin, int n_lvl,
                                       int g_first, int deleted_type, bool do_sync = true);

// Direct stream-ordered GMFP zeroing for cached deposit targets (optional `sync()`).
bool try_launch_part_zero_gmfp_direct(const enzo::part_dev::ZeroGmfpDescPOD *d_zd,
                                      const std::int32_t *d_toffs, std::int32_t n_descs,
                                      std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered flat rank-slice atomic CIC/NGP particle deposit (optional async H2D + sync).
bool try_launch_part_dep_rank_direct(void *d_sd_dst, const void *h_sd_src, std::size_t h2d_bytes,
                                     const Coord *px, const Coord *py, const Coord *pz,
                                     const Real *vx, const Real *vy, const Real *vz, const Real *pm,
                                     const int *ptype, const int *pgidx,
                                     const enzo::part_dev::DepSourceGridDescPOD *d_sd, int p_begin,
                                     int n_dep_particles, int g_first, int num_src_grids,
                                     int deleted_type, bool do_sync = true);

// Direct stream-ordered batched star-candidate pre-filter (async H2D + launch + async D2H + sync).
bool try_launch_star_filter_batch_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                         const enzo::part_dev::StarFilterTilePOD *d_tiles,
                                         std::size_t ntiles,
                                         const enzo::part_dev::StarCandidateBatchGridPOD *d_grids,
                                         const enzo::part_dev::SubgridBoxPOD *d_subs,
                                         std::uint8_t *d_flags, std::uint8_t *h_flags_out,
                                         std::size_t n_flags, bool zero_flags_async = false,
                                         Real rho_thresh_override = Real(-1.0),
                                         int check_div_override = -1);

// Direct stream-ordered special star SoA gather (async H2D + launch + async D2H, optional sync).
bool try_launch_star_gather_states_direct(
    void *d_slots_dst, const void *h_slots_src, std::size_t idx_bytes, int num_slots, int nattr,
    const Coord *px, const Coord *py, const Coord *pz, const Real *vx, const Real *vy,
    const Real *vz, const Real *d_mass, const Real *a0, const Real *a1, const Real *a2,
    enzo::part_dev::SpecialStarStatePOD *d_out, enzo::part_dev::SpecialStarStatePOD *h_out_stage,
    std::size_t out_bytes, bool do_sync = true);

// Direct stream-ordered RH old-to-new baryon zone copy (async H2D + launch + single sync).
bool try_launch_rh_copy_zones_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                     const enzo::rh_dev::CopyZoneBoxDesc *d_boxes,
                                     const std::int32_t *d_toffs, std::size_t n_boxes,
                                     std::int32_t total_tiles);

// Direct stream-ordered chained 3-pass X->Y->Z separable dilation (single sync at end).
bool try_launch_rh_dilate_3d_direct(const enzo::rh_dev::FlagGridDesc *d_gp,
                                    const std::int32_t *d_tx_off, const std::int32_t *d_ty_off,
                                    const std::int32_t *d_tz_off, int nloc, int b,
                                    std::int32_t n_tx_tiles, std::int32_t n_ty_tiles,
                                    std::int32_t n_tz_tiles, const std::uint8_t *d_pad,
                                    std::uint8_t *d_tx, std::uint8_t *d_ty,
                                    std::uint8_t *d_dilated);

// Direct stream-ordered chained IFV prolongation K1 -> K2 (+ async H2D + async 4B err D2H + sync).
bool try_launch_rh_ifv_prolong_direct(void *d_pack, const void *h_pack, std::size_t h2d_bytes,
                                      const enzo::rh_dev::IfvSubDesc *d_subs,
                                      const enzo::rh_dev::IfvFieldMeta *d_metas,
                                      const enzo::rh_dev::IfvBatchTilePOD *d_t1, std::size_t n_t1,
                                      const enzo::rh_dev::IfvBatchTilePOD *d_t2, std::size_t n_t2,
                                      std::int32_t *d_err, std::int32_t *h_err_pinned,
                                      Real tiny_val, Real eps_denom);

// Direct stream-ordered chained particle rebinning gather -> writeback (+ optional async D2H
// of inline non-DM slots + single sync).
bool try_launch_rebin_permute_direct(const enzo::part_dev::RebinPermuteArgs &args, void *h_dl_dst,
                                     const void *d_dl_src, std::size_t dl_bytes);

// Direct stream-ordered launch of distributed spherical source sub-brick deposition (async).
bool try_launch_dse_source_subbricks_direct(
    const enzo::particles::SourceSubBrickTilePOD *d_tiles, int num_tiles,
    const enzo::particles::SourceGridDescriptorPOD *d_grids, const std::int32_t *d_csr_indices,
    const enzo::particles::SphereSourceProxyPOD *d_proxies, const double *d_proxy_yields,
    std::int64_t total_cells, int ndim, Coord dw0, Coord dw1, Coord dw2, std::uint8_t p0,
    std::uint8_t p1, std::uint8_t p2, int overlap_mode);

// Direct stream-ordered chained RH particle-mass flagging (async memset + H2D + CIC deposit
// + bitmask threshold + optional D2H of per-grid hit flags & sync when do_sync == true).
bool try_launch_rh_pmff_flag_direct(
    void *d_pmff_base, std::size_t pmff_bytes, void *d_pack, const void *h_pack,
    std::size_t pack_bytes, const Coord *px, const Coord *py, const Coord *pz, const Real *pm,
    const int *ptype, const int *pgidx, const enzo::part_dev::PmffRankGridDescPOD *d_descs,
    const enzo::part_dev::StarFilterTilePOD *d_wt, std::size_t n_wtiles, std::int32_t *d_any,
    std::int32_t *h_any_out, std::size_t n_descs, int lvl_begin, int n_lvl, int g_first,
    int num_store_lvl_grids, int deleted_type, Real thresh4, bool do_sync = true);

// Direct stream-ordered chained FindSubgrids flagging pipeline:
// async memset(d_act) + H2D(h2d_pack) + K1 + optional legacy 3D dilation (X->Y->Z) + K2
// + async D2H(h_counts) + single sync.
bool try_launch_rh_flag_chain_direct(
    void *d_pack, const void *h_pack, std::size_t pack_bytes, std::uint8_t *d_act,
    std::size_t total_act_bytes, std::uint8_t *d_act_raw, std::uint8_t *d_leg_tx,
    std::uint8_t *d_leg_ty, const enzo::rh_dev::FlagGridDesc *d_grids, const std::int32_t *d_t1,
    std::int32_t n_t1_tiles, const std::int32_t *d_t2, std::int32_t n_t2_tiles,
    const std::int32_t *d_ltx, std::int32_t n_ltx_tiles, const std::int32_t *d_lty,
    std::int32_t n_lty_tiles, const std::int32_t *d_ltz, std::int32_t n_ltz_tiles, int nloc,
    bool do_legacy_dilate, const std::uint32_t *d_bits,
    const enzo::rh_dev::StaticBoxDesc *d_stboxes, const enzo::rh_dev::GpuFlagForbBoxDesc *d_forb,
    int *d_counts, int *h_counts_out, const enzo::rh_dev::RhFlagK1Params &k1_prm,
    const enzo::rh_dev::RhFlagK2Params &k2_prm);

// Direct stream-ordered 1-warp Berger-Rigoutsos subtree completion (async H2D + launch
// + async D2H + single sync).
bool try_launch_rh_subtree_complete_direct(void *d_roots_dst, const void *h_roots_src,
                                           std::size_t roots_bytes, const std::uint8_t *d_act,
                                           const enzo::rh_dev::GpuSubtreeNode *d_roots,
                                           int num_boxes, const enzo::rh_dev::GpuSubtreeParams &prm,
                                           enzo::rh_dev::GpuSubtreeNode *d_q_all, int *d_sig_all,
                                           int *d_d2_all, int *d_out_cnt, void *h_dl_dst,
                                           const void *d_dl_src, std::size_t dl_bytes);

// Direct stream-ordered multi-team ProtoSubgrid axis signature projection (async H2D
// + optional async memset + launch + async D2H + single sync).
bool try_launch_rh_proto_box_sig_direct(void *d_in_dst, const void *h_in_src, std::size_t in_bytes,
                                        const std::uint8_t *d_act,
                                        const enzo::rh_dev::GpuProtoBoxDesc *d_boxes,
                                        const std::int32_t *d_team_offs, int num_boxes,
                                        int total_teams, int *d_sigs, bool need_zero_sigs,
                                        void *h_sigs_dst, std::size_t sig_bytes);

// Direct stream-ordered warp-aggregated particle classification (async H2D + launch
// + optional async D2H of compact tallies + optional sync).
bool try_launch_rebin_classify_direct(void *d_stage_dst, const void *h_stage_src,
                                      std::size_t stage_bytes,
                                      const enzo::rebin_dev::RebinClassifyArgs &args,
                                      void *h_dl_dst, const void *d_dl_src, std::size_t dl_bytes,
                                      bool do_sync = true);

// Direct stream-ordered zero-permute in-place collapse (async H2D + launch + optional D2H + sync).
bool try_launch_rebin_inplace_collapse_direct(void *d_stage_dst, const void *h_stage_src,
                                              std::size_t stage_bytes,
                                              const enzo::rebin_dev::RebinInplaceCollapseArgs &args,
                                              void *h_dl_dst, const void *d_dl_src,
                                              std::size_t dl_bytes);

// Direct stream-ordered particle rebinning warp-histogram + column scan (optional async H2D
// + 1-block fused or 2-kernel launch + async D2H of gcnts [+ brem] + optional sync).
bool try_launch_rebin_histogram_direct(void *d_gprocs_dst, const void *h_gprocs_src,
                                       std::size_t gprocs_bytes, int beff, int n_in, int clen,
                                       int G, int check_remote, int my_proc, const int *d_dst,
                                       const int *d_gprocs, int *d_bhist, int *d_gcnts, int *d_brem,
                                       int *h_gcnts_out, int *h_brem_out, bool do_sync = true);

// Direct stream-ordered Stage-A scatter + 2-tier Morton radix sort (async H2D of cstage
// + Stage-A + optional medium/big radix sort; leave `do_sync=false` to chain directly into
// `try_launch_rebin_permute_direct` with zero intermediate syncs).
bool try_launch_rebin_stage_a_and_sort_direct(
    void *d_cstage_dst, const void *h_cstage_src, std::size_t upload_bytes,
    bool single_grid_no_recv, bool need_stage_a_scatter, int beff, int clen, int n_in, int G,
    int check_remote, int my_proc, const int *d_dst, const int *d_dlbase, const int *d_gprocs,
    int *d_bhist, int *d_stage_a, const std::uint32_t *d_umk, int num_med,
    const enzo::rebin_dev::MedSortGridDescPOD *d_md, std::uint64_t *d_med_pa,
    std::uint64_t *d_med_pb, int *d_mhist, int num_big, int total_big_warps,
    int global_max_big_shift, const enzo::rebin_dev::BigSortGridDescPOD *d_bd, const int *d_bwg,
    std::uint64_t *d_big_pa, std::uint64_t *d_big_pb, int *d_rhist, bool do_sync = false);

// Direct stream-ordered cross-rank sibling halo pack (`src_slab` -> `d_sbuf`).
bool try_launch_sib_pack_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                const enzo::amr::HaloCopyBlock *d_blocks,
                                const std::int32_t *d_toffs, Real *d_sbuf, std::size_t nblk,
                                std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered cross-rank sibling halo unpack (`d_sbuf` -> `dst_slab`).
bool try_launch_sib_unpack_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                  const enzo::amr::HaloCopyBlock *d_blocks,
                                  const std::int32_t *d_toffs, const Real *d_sbuf, std::size_t nblk,
                                  std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered UFG cross-rank flux packing (`d_pt` -> `d_dst`).
bool try_launch_ufg_pack_flux_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::ufg::UfgFluxPackTask *d_pt,
                                     const std::int32_t *d_toffs, std::size_t n_tasks,
                                     std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered UFG cross-rank projection unpack into parent slabs.
bool try_launch_ufg_proj_unpack_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                       const enzo::ufg::ProjUnpackDesc *d_u,
                                       const enzo::ufg::ProjFieldMeta *d_m,
                                       const std::int32_t *d_toffs, std::size_t n_descs,
                                       std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered PDF cross-rank sub-box packing.
bool try_launch_pdf_pack_subboxes_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                         const enzo::grav_xrank::SubBoxPackDesc *d_p,
                                         const enzo::pdf::SubBoxBatchTilePOD *d_tiles, Real *d_out,
                                         std::int32_t n_tiles, bool do_sync = true);

// Direct stream-ordered PDF cross-rank sub-box copy or atomic accumulation.
bool try_launch_pdf_add_subboxes_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                        const enzo::grav_xrank::SubBoxAddDesc *d_a,
                                        const enzo::pdf::SubBoxBatchTilePOD *d_tiles,
                                        const Real *d_in, std::int32_t n_tiles, bool overwrite,
                                        bool do_sync = true);

// Direct stream-ordered max-radiation-level scan (`kph > 1`) with synchronous 4B D2H hit flag.
bool try_launch_rt_find_max_rad_level_direct(void *d_stage, const void *h_stage,
                                             std::size_t h2d_bytes,
                                             const enzo::pdf::RadCountDescPOD *d_descs,
                                             const std::int32_t *d_toffs, std::int32_t *d_hit,
                                             std::int32_t *h_hit_out, std::size_t n_descs,
                                             std::int32_t total_tiles);

// Direct stream-ordered DSE radial shell histogram accumulation with synchronous D2H readback.
bool try_launch_dse_radial_shell_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                        const enzo::particles::GpuRadialTaskPOD *d_tasks,
                                        const enzo::particles::RadialCoverBoxPOD *d_covers,
                                        const std::int32_t *d_toffs,
                                        enzo::particles::RadialShellHistogram *d_hists,
                                        void *h_hists_out, std::size_t hist_bytes,
                                        std::size_t n_tasks, std::int32_t total_tiles, int ndim,
                                        Coord dw0, Coord dw1, Coord dw2, int p0, int p1, int p2);

// Direct stream-ordered batched sparse GMFP atomic scatter.
bool try_launch_part_sparse_scatter_direct(void *d_stage, const void *h_stage,
                                           std::size_t h2d_bytes,
                                           const enzo::part_dev::SparseScatterEntryPOD *d_entries,
                                           int n_entries, bool do_sync = true);

// Direct stream-ordered special-particle mirror patch scatter onto store SoA channels.
bool try_launch_part_apply_mirror_patches_direct(
    void *d_stage, const void *h_stage, std::size_t h2d_bytes,
    const enzo::part_dev::PendingMirrorPatchPOD *d_patches, int n_patches, int ndim, int nattr,
    Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_vx, Real *d_vy, Real *d_vz, Real *d_mass,
    int *d_type, Real *d_a0, Real *d_a1, Real *d_a2, bool do_sync = true);

// Direct stream-ordered RebuildHierarchy cross-rank box pack (`src_slab` -> `d_out`).
bool try_launch_rh_pack_xrank_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                     const enzo::rh_dev::XrankPackDesc *d_p,
                                     const std::int32_t *d_toffs, Real *d_out, std::size_t n_descs,
                                     std::int32_t total_tiles, bool do_sync = true);

// Direct stream-ordered RebuildHierarchy cross-rank box unpack (`d_in` -> `dst_slab`).
bool try_launch_rh_unpack_xrank_direct(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                                       const enzo::rh_dev::XrankUnpackDesc *d_u,
                                       const std::int32_t *d_toffs, const Real *d_in,
                                       std::size_t n_descs, std::int32_t total_tiles,
                                       bool do_sync = true);

// Direct stream-ordered cross-rank ParticleWirePOD peer histogram, bucketing, and dst extraction.
bool try_launch_rebin_count_wire_peers_direct(int n_rem, int n_procs, const int *d_rprocs,
                                              int *d_peer_cnts, bool do_sync = true);

bool try_launch_rebin_bucket_wire_by_peer_direct(int num_tiles, int tile_len, int n_rem,
                                                 int n_procs, const int *d_rprocs,
                                                 const void *d_src_bytes, void *d_dst_bytes,
                                                 int wire_bytes, const int *d_peer_base,
                                                 int *d_tile_offs, bool do_sync = true);

bool try_launch_rebin_extract_wire_dst_idx_direct(int n_recv, const void *d_wire_bytes,
                                                  int wire_stride, int off_dst_idx, int *d_dst_out,
                                                  bool do_sync = true);

}  // namespace enzo::sbc::runtime

#endif  // ENZO_GRAPH_SBC_GRAPH_RUNTIME_H_
