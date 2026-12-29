/***********************************************************************
/
/  READ-ONLY SNAPSHOT ACCESSORS FOR PER-LEVEL PERSISTENT VRAM CACHES
/
/  PURPOSE:
/    Exposes lightweight, non-owning device-pointer snapshots from Enzo's
/    already-warmed per-level persistent VRAM epoch caches (CFL, particle
/    deposition, PDF GMF1/2a/2b/COMF, MG gravity, gravity acceleration,
/    SBC parent prolongation, sibling halo exchange, PPM hydro, and star
/    pre-filter) so the full-physics host-free GPU burst engine reuses
/    100% single-source descriptors without duplicating geometry logic.
/
************************************************************************/

#ifndef ENZO_GRAPH_HF_LEVEL_CACHE_SNAPSHOTS_H_
#define ENZO_GRAPH_HF_LEVEL_CACHE_SNAPSHOTS_H_

#include <cstddef>
#include <cstdint>
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <vector>
#endif

#include "CosmologyDevice.h"
#include "EnzoAccelKernels.h"
#include "EnzoHaloCopyBlock.h"
#include "EnzoTypes.h"
#include "PotentialBatchTypes.h"
#include "cooling/RateCoolTypes.h"
#include "graph/CflDeviceKernels.h"
#include "graph/MgDeviceKernels.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/SbcDeviceKernels.h"
#include "ppm/PpmStageHelpers.h"

class grid;
struct HierarchyEntry;

namespace enzo::cooling {
struct CloudyGridCache;
}  // namespace enzo::cooling

namespace enzo::graph {

// ---------------------------------------------------------------------------
// Device-resident live control & scalar patch state for Full-Physics Leaf Burst
// ---------------------------------------------------------------------------

inline constexpr int kHfLeafMaxGrids = 128;

// Device-visible live state updated once per GPU subcycle by
// `enzo_hf_leaf_clock_and_patch` and `enzo_hf_leaf_advance_clock`.
struct HfLeafLiveState {
  // Cosmology & units constants (initialized once per epoch).
  enzo::cosmo::CosmologyDeviceTable cosmo{};
  Real initial_redshift = Real(0.0);
  Real uaye = Real(1.0);
  Real cool_comp_coeff = Real(0.0);
  Real time_units_cgs = Real(1.0);
  Real cool_f3 = Real(0.0);
  Real rad_field_redshift = Real(-1.0);
  Real pop3_od_thresh = Real(0.0);
  Real sm_od_thresh = Real(0.0);
  Real part_cfl_safety = Real(0.8);
  Real dx_part[3] = {Real(1.0), Real(1.0), Real(1.0)};
  Real huge_val = Real(1.0e20);
  Real tiny_val = Real(1.0e-20);
  int rad_field_type = 0;
  int has_indiv_star = 0;
  int has_pop3_or_cl = 0;
  int star_check_div = 0;

  // Parent & level clock state (initialized per EvolveLevel entry, mutated on device).
  Coord t_cur = Coord(0.0);
  Coord old_time = Coord(0.0);
  Coord dt_so_far = Coord(0.0);
  Coord next_dt_so_far = Coord(0.0);
  Coord dt_parent = Coord(0.0);
  Coord parent_time = Coord(0.0);
  Coord parent_old_time = Coord(0.0);
  Coord photon_time = Coord(1.0e20);
  Coord stop_time = Coord(1.0e20);
  Real dt_cur = Real(0.0);
  Real dt_last_completed = Real(0.0);
  std::int32_t rt_enabled = 0;
  std::int32_t level_cycle_count = 0;
  std::int32_t steps_since_rebuild = 0;
  std::int32_t subcycles_done = 0;
  std::int32_t max_burst_steps = 64;
  std::uint32_t bailout_mask = 0u;

  // Live per-substep scalars written by init_cfl / clock_and_patch and read by _ind kernels.
  Real a_cur = Real(1.0);
  Real a_half = Real(1.0);
  Real dadt_half = Real(0.0);
  Real part_half_dt = Real(0.0);
  Real part_pos_coef = Real(0.0);
  Coord part_c1 = Coord(1.0);
  Coord part_c2 = Coord(1.0);
  Real star_rho_thresh = Real(1.0e20);
  Real dt_min_scratch = Real(1.0e20);

  // Target device pointers patched in-place by `enzo_hf_leaf_clock_and_patch`.
  enzo::part_dev::DepSourceGridDescPOD *d_dep_sd = nullptr;
  std::int32_t n_dep_sd = 0;

  Real *d_mg_rhs_c = nullptr;
  const Real *d_mg_rhs_c_base = nullptr;
  std::int32_t n_mg_patches = 0;
  enzo::grav::MGPersistentCtrl *d_mg_ctrl = nullptr;

  enzo::part_dev::AccGatherGridDescPOD *d_acc_gather = nullptr;
  std::int32_t n_acc_gather = 0;

  enzo::ppm::PpmGraphLiveBind *d_ppm_bind = nullptr;
  const enzo::ppm::PpmGraphLiveBind *d_ppm_perm_binds = nullptr;  // length 3 (ixyz = 0,1,2)
  enzo::ppm::PpmStepControl *d_ppm_ctrl = nullptr;
  Real *d_ppm_cw = nullptr;
  const Real *d_ppm_cw_base = nullptr;
  std::int32_t n_ppm_cw = 0;

  const enzo::cooling::RateCoolTableView *d_cool_tv = nullptr;
  enzo::cooling::RateCoolBatchItem *d_cool_items = nullptr;
  enzo::cooling::CloudyGridCache *d_cool_gc = nullptr;
  std::int32_t *d_cool_stiff_cnt = nullptr;
  std::int32_t n_cool_items = 0;

  std::uint8_t *d_star_flags = nullptr;
  std::int32_t n_star_grids = 0;

  enzo::pdf::ComovingGridDesc *d_comov_descs = nullptr;
  std::int32_t n_comov_descs = 0;

  Real *d_sab_ov_coefs = nullptr;
  Real *d_sbc_ov_coefs = nullptr;
  std::int32_t *d_sbc_err = nullptr;
  std::int32_t *d_sab_err = nullptr;
};

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// ---------------------------------------------------------------------------
// Read-only cache snapshot PODs (populated by existing cache translation units)
// ---------------------------------------------------------------------------

struct CflCacheSnap {
  bool valid = false;
  const enzo::cfl::CflGridDesc *d_descs = nullptr;
  const std::int32_t *d_toffs = nullptr;
  std::int32_t n_descs = 0;
  std::int32_t total_tiles = 0;
  bool full_grid = false;
  bool check_accel = false;
};

struct DepPartCacheSnap {
  bool valid = false;
  const enzo::part_dev::ZeroGmfpDescPOD *d_zd = nullptr;
  const std::int32_t *d_ztoffs = nullptr;
  std::int32_t n_zero_descs = 0;
  std::int32_t zero_total_tiles = 0;
  enzo::part_dev::DepSourceGridDescPOD *d_sd = nullptr;
  std::int32_t g_first = 0;
  std::int32_t num_src_grids = 0;
  std::int32_t p_begin = 0;
  std::int32_t n_dep_particles = 0;
};

struct PdfCachesSnap {
  bool valid = false;
  // GMF1
  const enzo::pdf::Pgm1Desc *d_pgm1_descs = nullptr;
  const std::int32_t *d_pgm1_toffs = nullptr;
  std::int32_t n_pgm1 = 0;
  std::int32_t pgm1_tiles = 0;
  // GMF2a
  bool run_bary = false;
  bool run_ovl = false;
  bool run_comov = false;
  const enzo::pdf::BaryDepDesc *d_bd = nullptr;
  const std::int32_t *d_bt = nullptr;
  const enzo::pdf::SubCoverBox *d_bx = nullptr;
  std::int32_t n_bd = 0;
  std::int32_t bt_tiles = 0;
  const enzo::pdf::GravOverlapBoxDesc *d_ov = nullptr;
  const std::int32_t *d_ot = nullptr;
  std::int32_t n_ov = 0;
  std::int32_t ot_tiles = 0;
  const enzo::pdf::ComovSubDesc *d_cm = nullptr;
  const std::int32_t *d_ct = nullptr;
  std::int32_t n_cm = 0;
  std::int32_t ct_tiles = 0;
  Real avg_dens = Real(0.0);
  // GMF2b
  const enzo::pdf::PotProlongDesc *d_pgm2b_descs = nullptr;
  const std::int32_t *d_pgm2b_toffs = nullptr;
  std::int32_t n_pgm2b = 0;
  std::int32_t pgm2b_tiles = 0;
  // COMF
  const enzo::pdf::GravOverlapBoxDesc *d_comf_boxes = nullptr;
  const std::int32_t *d_comf_toffs = nullptr;
  std::int32_t n_comf = 0;
  std::int32_t comf_tiles = 0;
};

struct MgCacheSnap {
  bool valid = false;
  enzo::grav::MGPersistentCtrl *d_ctrl = nullptr;
  const enzo::grav::PotDestDesc *d_pot_dests = nullptr;
  const enzo::grav::PotOverlapDesc *d_pot_overlaps = nullptr;
  const enzo::grav::PotShellTile *d_shell_tiles = nullptr;
  const std::int32_t *d_dest_to_patch = nullptr;
  Real *d_rhs_c = nullptr;
  std::vector<Real> rhs_c_last;
  std::int32_t num_patches = 0;
  std::int32_t num_light = 0;
  std::int32_t num_light_shell = 0;
  std::int32_t num_shell_tiles = 0;
  std::int32_t outer_launches = 1;
  std::int32_t max_patch_size = 0;
  bool has_pot_shell = false;
  bool has_rhs_scales = false;
  bool skip_final_shell_copy = false;
};

struct GravAccelCacheSnap {
  bool valid = false;
  const enzo::accel::GravPotAccelGridDesc *d_pg = nullptr;
  const std::int32_t *d_pt = nullptr;
  std::int32_t n_pg = 0;
  std::int32_t pt_tiles = 0;
  const enzo::accel::GravRadPresGridDesc *d_rg = nullptr;
  const std::int32_t *d_rt = nullptr;
  std::int32_t n_rg = 0;
  std::int32_t rt_tiles = 0;
  bool do_rpres = false;
};

struct SbcParentCacheSnap {
  bool valid = false;
  const enzo::sbc::InterpSubDesc *d_subs = nullptr;
  const enzo::sbc::InterpFieldMeta *d_metas = nullptr;
  const std::int32_t *d_toffs = nullptr;
  const std::int32_t *d_toffs_f = nullptr;
  std::int32_t *d_err = nullptr;
  Real *d_ov_coefs = nullptr;
  std::int32_t count = 0;
  bool any_de = false;
  std::int32_t ntiles_f = 0;
  std::int32_t ntiles_de = 0;
};

struct SibHaloCacheSnap {
  bool valid = false;
  const enzo::amr::HaloCopyBlock *d_blocks = nullptr;
  const std::int32_t *d_toffs = nullptr;
  std::int32_t nblk = 0;
  std::int32_t total_tiles = 0;
};

struct PpmCacheSnap {
  bool valid = false;
  const enzo::ppm::PpmGridDesc *d_descs = nullptr;
  const std::size_t *d_offs = nullptr;
  Real *d_cw = nullptr;
  const int *d_colnum = nullptr;
  const enzo::ppm::PpmSweepParams *d_base_sp = nullptr;
  enzo::ppm::PpmStepControl *d_ctrl = nullptr;
  Real *d_ws = nullptr;
  Real *d_col_ws = nullptr;
  std::int32_t ng = 0;
  std::uint64_t total_cells = 0;
  std::int32_t cw_count = 0;
  std::int32_t max_rank = 3;
  std::int32_t max_ncolors = 0;
  std::int32_t n_copy_old = 0;
  std::int32_t n_copy_old_tiles = 0;
  std::int32_t riemann_solver = 0;
  bool dual_energy = false;
  bool do_fb = false;
  bool uniform_level_dt = false;
  int prob_type = 0;
  int self_grav = 0;
  enzo::ppm::PpmGraphLiveBind perm_binds[3];
  std::vector<enzo::ppm::PpmSubgridFaceDesc> h_subfaces[3];
  const std::size_t *d_subface_offs[3] = {nullptr, nullptr, nullptr};
  std::uint64_t total_face_elems[3] = {0, 0, 0};
};

struct StarFilterCacheSnap {
  bool valid = false;
  const enzo::part_dev::StarCandidateBatchGridPOD *d_grids = nullptr;
  const enzo::part_dev::StarFilterTilePOD *d_tiles = nullptr;
  const enzo::part_dev::SubgridBoxPOD *d_subs = nullptr;
  std::uint8_t *d_flags = nullptr;
  std::int32_t ntiles = 0;
  std::int32_t nb = 0;
};

// Lookup helpers implemented in the respective cache translation units.
bool get_cached_cfl_level(int level, int num_grids, const grid *first_local,
                          CflCacheSnap &out) noexcept;
bool get_cached_dep_part_level(int level, int num_grids, const grid *first_grid,
                               DepPartCacheSnap &out) noexcept;
bool get_cached_pdf_levels(int level, int num_grids, const grid *first_grid,
                           PdfCachesSnap &out) noexcept;
bool get_cached_mg_level(int level, int num_grids, std::uint64_t level_epoch,
                         MgCacheSnap &out) noexcept;
bool get_cached_grav_accel_level(int level, int num_grids, const grid *first_grid,
                                 GravAccelCacheSnap &out) noexcept;
bool get_cached_sbc_parent_level(int level, int num_grids, const grid *first_child,
                                 bool accel_target, SbcParentCacheSnap &out) noexcept;
bool get_cached_sib_halo_level(int level, int num_grids, const grid *first_grid,
                               bool accel_target, SibHaloCacheSnap &out) noexcept;
bool get_cached_ppm_level(int level, int num_grids, std::uint64_t level_epoch,
                          PpmCacheSnap &out);
bool get_cached_star_filter_level(int level, int num_grids, const grid *first_grid,
                                  StarFilterCacheSnap &out) noexcept;
const enzo::cooling::RateCoolTableView *get_cached_rate_cool_device_tv() noexcept;

#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_HF_LEVEL_CACHE_SNAPSHOTS_H_
