/***********************************************************************
/
/  LIGHTWEIGHT POD DESCRIPTORS & API TYPES FOR SINGLE-SOURCE RK HYDRO/MHD
/
/  PURPOSE:
/    Declares flat, trivially-copyable descriptors and session state used
/    by src/enzo/rk/Grid_SolveRK2_Batch.C, Grid_NonIdealMHD_Device.C,
/    and LevelPipeline::AdvanceLevelRK2Stage without leaking heavy device
/    kernel headers (RkKernels.h) into Grid.h or EnzoLevelPipeline.h.
/
************************************************************************/

#ifndef ENZO_RK_TYPES_H_
#define ENZO_RK_TYPES_H_

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <vector>

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::rk {

enum class RkRegionMode : int {
  kFull = 0,
  kInteriorOnly = 1,
  kBoundaryAndUpdate = 2,
};

enum class RkReconMode : int {
  kZero = 0,
  kPLM = 1,
  kConsPLM = 2,
  kPPM = 3,
};

enum class RkRiemannMode : int {
  kLLF = 0,
  kHLL = 1,
  kHLLC = 2,
  kHLLD = 3,
};

/* Core equation-slot constants packed into RkStageParams (zero device globals). */
struct RkEqLayout {
  int is_mhd = 0;
  int dual_energy = 0;
  int cr_model = 0;
  int neq = 5;
  int nspecies = 0;
  int ncolor = 0;
  int ntotal = 5;
  int nprim_core = 5;
  int nprim_total = 5;
  int nspecies_renorm = 0;
  int no_ms_but_colors = 0;
  int iD = 0;
  int iS1 = 1;
  int iS2 = 2;
  int iS3 = 3;
  int iEtot = 4;
  int iEint = -1;
  int iBx = -1;
  int iBy = -1;
  int iBz = -1;
  int iPhi = -1;
  int iCR = -1;
  int iden = 0;
  int ivx = 1;
  int ivy = 2;
  int ivz = 3;
  int ietot = 4;
  int ieint = -1;
};

struct RkStageParams {
  RkEqLayout eq{};
  enzo::eos::Params eos_p{};
  int stage = 0;           /* 0 = 1st step, 1 = 2nd step */
  int recon = 1;           /* RkReconMode */
  int riemann = 1;         /* RkRiemannMode */
  int coordinate = 0;      /* Cartesian=0, Spherical=1, Cylindrical=2 */
  int comoving = 0;
  int flux_correction = 1;
  int nghost = 3;
  int problem_type = 0;
  int fallback = 0;
  int has_gravity_src = 0;
  int has_const_accel = 0;
  int has_gas_drag = 0;
  int has_driving = 0;
  int has_shearing = 0;
  int shearing_dir = -1;
  int shearing_other_dir = -1;
  int cr_heating = 0;
  int multispecies = 0;
  Real c1 = Real(1.0);
  Real c2 = Real(1.0);
  Real flux_coef = Real(0.5);
  Real gamma = Real(5.0 / 3.0);
  Real theta_limiter = Real(1.5);
  Real small_rho = Real(1.0e-20);
  Real small_t = Real(1.0);
  Real mu = Real(0.6);
  Real emin = Real(0.0);
  Real de_eta1 = Real(1.0e-3);
  Real small_x = Real(1.0e-20);
  Real c_h = Real(0.0);
  Real c_p = Real(0.0);
  double ch_over_cp_sq = 0.0; /* precomputed in double on host */
  Real cr_gamma = Real(4.0 / 3.0);
  Real cr_dens_floor = Real(1.0e-20);
  Real cr_stream_factor = Real(1.0);
  Real const_accel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real gas_drag_coeff = Real(0.0);
  Real driving_efficiency = Real(1.0);
  Real angular_velocity = Real(0.0);
  Real velocity_gradient = Real(0.0);
  Real domain_len[3] = {Real(1.0), Real(1.0), Real(1.0)};
};

struct RkGridDesc {
  int rank = 3;
  int dims[3] = {1, 1, 1};
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int active[3] = {1, 1, 1};
  int active_size = 1;
  int total_size = 1;
  int flux_dims[3] = {1, 1, 1};
  int flux_size = 1;
  std::size_t active_cell_offset = 0;
  std::size_t flux_cell_offset = 0;
  std::size_t du_offset = 0;
  std::size_t flux_offset = 0;
  std::size_t baryon_stride = 0;
  std::size_t old_baryon_stride = 0;
  std::size_t accel_stride = 0;
  FLOAT left_edge[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT cell_width[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT a = FLOAT(1.0);
  FLOAT dadt = FLOAT(0.0);
  Real dt = Real(0.0);
  Real min_coeff = Real(0.0);
  Real phi_damp = Real(1.0);
  int bf_map[MAX_NUMBER_OF_BARYON_FIELDS];
  int drive_map[3] = {-1, -1, -1};
  int de_idx = -1;
  int hi_idx = -1;
  int hii_idx = -1;
  int hei_idx = -1;
  int heii_idx = -1;
  int heiii_idx = -1;
  int hm_idx = -1;
  int h2i_idx = -1;
  int h2ii_idx = -1;
  int di_idx = -1;
  int dii_idx = -1;
  int hdi_idx = -1;
  int subface_offset[3] = {0, 0, 0};
  int subface_count[3] = {0, 0, 0};
  int nbf = 0;
  int has_accel = 0;
  Real *baryon_slab = nullptr;
  const Real *old_baryon_slab = nullptr;
  const Real *accel_slab = nullptr;
};

struct RkSubgridFaceDesc {
  int grid_idx = 0;
  int axis = 0;
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int fdim[3] = {1, 1, 1};
  int face_size = 1;
  int right_flux_offset = 0;
  int nbf = 0;
  Real dtdx = Real(0.0);
  Real *left_base = nullptr;
  Real *right_base = nullptr;
};

/* Holds device workspace and metadata across kInteriorOnly -> kBoundaryAndUpdate. */
struct RkOverlapSession {
  bool active = false;
  int num_grids = 0;
  int num_subfaces[3] = {0, 0, 0};
  std::size_t total_active_cells = 0;
  std::size_t total_flux_cells = 0;
  std::size_t du_bytes = 0;
  std::size_t flux_bytes = 0;
  std::size_t meta_bytes = 0;
  Real *d_du = nullptr;
  Real *d_flux = nullptr;
  void *d_meta = nullptr;
  void *h_meta = nullptr;
  std::size_t off_params = 0;
  std::size_t off_descs = 0;
  std::size_t off_du_offs = 0;
  std::size_t off_flux_offs = 0;
  std::size_t off_subfaces[3] = {0, 0, 0};
  std::size_t off_flags = 0;
  std::size_t off_grid_fail = 0;
  std::vector<RkGridDesc> h_descs;
  std::vector<int> grid_order_idx;
  RkStageParams stage_params{};
  int level = 0;
  int stage = 0;
  int stencil_r = 2;

  void release() noexcept;
  ~RkOverlapSession() noexcept { release(); }
};

struct NonIdealGridDesc {
  int rank = 3;
  int dims[3] = {1, 1, 1};
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int active[3] = {1, 1, 1};
  int active_size = 1;
  int total_size = 1;
  int dens = -1;
  int te = -1;
  int ge = -1;
  int v1 = -1;
  int v2 = -1;
  int v3 = -1;
  int b1 = -1;
  int b2 = -1;
  int b3 = -1;
  int is_mhd = 0;
  int dual_energy = 0;
  std::size_t baryon_stride = 0;
  FLOAT left_edge[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  Real dx[3] = {Real(1.0), Real(1.0), Real(1.0)};
  Real inv_dx2[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real inv_4dxdy = Real(0.0);
  Real inv_4dxdz = Real(0.0);
  Real inv_4dydz = Real(0.0);
  Real dx_min = Real(1.0);
  Real dt_fixed = Real(0.0);
  Real *baryon_slab = nullptr;
};

struct NonIdealMHDParams {
  enzo::eos::Params eos_p{};
  int use_viscosity = 0;
  int external_gravity = 0;
  Real viscosity_coeff = Real(0.0);
  Real tiny_val = Real(1.0e-20);
  Real mu = Real(0.6);
  /* Double-precomputed unit prefactors to prevent FP32 overflow on zoom grids. */
  double nH2_pref = 1.0;        /* DensityUnits / (Mu * mh) */
  double temp_units = 1.0;
  double inv_res_units = 1.0;   /* TimeUnits / LengthUnits^2 */
  double ad_pref = 1.0;         /* (1.4/(3.5e13*3e-16)) / (TimeUnits * sqrt(DensityUnits)) */
  double omega_gm_len3 = 0.0;   /* GravConst * M / LengthUnits^3 */
  double time_units = 1.0;
};

inline bool HaloOverlapEnabled() noexcept {
  static const bool enabled = []() {
    const char *env = std::getenv("ENZO_HALO_OVERLAP");
    if (env == nullptr || env[0] == '\0') {
      return true;
    }
    return env[0] != '0';
  }();
  return enabled;
}

}  // namespace enzo::rk

#endif  // ENZO_RK_TYPES_H_
