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
#include "graph/GpuGraphBackend.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/SbcDeviceKernels.h"

namespace enzo::sbc::runtime {

// Registers a caller-owned slot-graph invalidator invoked before module unload.
void register_slot_graph_invalidator(void (*fn)() noexcept);

// Returns the active backend owning `enzo_sbc_blob` (or nullptr if unavailable).
enzo::graph::GpuGraphBackend *backend_if_ready() noexcept;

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

// Direct stream-ordered launch of batched device slab zeroing (+ `sync()`).
bool try_launch_zero_slabs_batch_direct(const enzo::pdf::ZeroSlabDesc *d_descs,
                                        const std::size_t *d_offs, std::size_t n_slabs,
                                        std::size_t total_items);

// Direct stream-ordered launch of PrepareGMF1 initialization (+ `sync()`).
bool try_launch_pdf_pgm1_direct(const enzo::pdf::Pgm1Desc *d_descs, const std::int32_t *d_toffs,
                                std::int32_t n_descs, std::int32_t total_tiles);

// Direct stream-ordered launch of coarse-to-fine gravitational potential prolongation (+ `sync()`).
bool try_launch_pdf_pot_prolong_direct(const enzo::pdf::PotProlongDesc *d_descs,
                                       const std::int32_t *d_toffs, std::int32_t n_descs,
                                       std::int32_t total_tiles);

// Direct stream-ordered launch of local GMF overlap copy/accumulate (+ `sync()`).
bool try_launch_pdf_overlap_direct(const enzo::pdf::GravOverlapBoxDesc *d_ov,
                                   const std::int32_t *d_ot, std::int32_t n_descs,
                                   std::int32_t total_tiles, bool overwrite);

// Direct stream-ordered launch of masked baryon density deposition (+ `sync()`).
bool try_launch_pdf_baryon_dep_direct(const enzo::pdf::BaryDepDesc *d_bd,
                                      const std::int32_t *d_toffs,
                                      const enzo::pdf::SubCoverBox *d_bx, std::int32_t n_descs,
                                      std::int32_t total_tiles);

// Direct stream-ordered launch of comoving mean-density subtraction (+ `sync()`).
bool try_launch_pdf_comov_sub_direct(const enzo::pdf::ComovSubDesc *d_cm, const std::int32_t *d_ct,
                                     std::int32_t n_descs, std::int32_t total_tiles, Real avg_dens);

}  // namespace enzo::sbc::runtime

#endif  // ENZO_GRAPH_SBC_GRAPH_RUNTIME_H_
