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
#include "typedefs.h"

namespace enzo::rk {

// 1D grids omit Velocity2/Velocity3 from BaryonField while RkEqLayout keeps 3 momentum slots,
// so eq.ntotal can reach MAX_NUMBER_OF_BARYON_FIELDS + 2 on a full 1D baryon slab.
inline constexpr int kMaxRkEquations = MAX_NUMBER_OF_BARYON_FIELDS + 2;

enum class RkRegionMode : int {
  kFull = 0,
  kInteriorOnly = 1,
  kBoundaryAndUpdate = 2,
};

enum class RkFallbackMode : int {
  kInternal = 0,
  kDefer = 1,
  kRevertAndRetry = 2,
};

/* Core equation-slot constants packed into RkStageParams (zero device globals). */
struct RkEqLayout {
  int is_mhd = 0;
  int is_mhd_ct = 0;
  int dual_energy = 0;
  int cr_model = 0;
  int neq = 5;
  int nspecies = 0;
  int ncolor = 0;
  int ntotal = 5;
  int nprim_core = 5;
  int nprim_total = 5;
  int nspecies_renorm = 0;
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

// Builds flat equation and primitive slot indices for HD_RK/MHD_RK/MHD_Li(UCT) from feature
// flags and species/color counts (use_cr requires is_mhd && !is_mhd_ct). When is_mhd_ct is
// true, Dedner Phi is omitted (iPhi = -1, neq = 8 base). Returned POD is constexpr and safe
// to copy into RkStageParams without device globals.
inline constexpr RkEqLayout make_rk_eq_layout(bool is_mhd, bool dual_energy, bool cr_model,
                                              int nspecies = 0, int ncolor = 0,
                                              int nspecies_renorm = 0,
                                              bool is_mhd_ct = false) noexcept {
  RkEqLayout eq{};
  const bool eff_mhd = is_mhd || is_mhd_ct;
  const bool use_cr = eff_mhd && !is_mhd_ct && cr_model;
  eq.is_mhd = eff_mhd ? 1 : 0;
  eq.is_mhd_ct = is_mhd_ct ? 1 : 0;
  eq.dual_energy = dual_energy ? 1 : 0;
  eq.cr_model = use_cr ? 1 : 0;
  const int mhd_base_eq = is_mhd_ct ? 8 : 9;
  eq.neq = (eff_mhd ? mhd_base_eq : 5) + (dual_energy ? 1 : 0) + (use_cr ? 1 : 0);
  eq.nspecies = nspecies;
  eq.ncolor = ncolor;
  eq.ntotal = eq.neq + nspecies + ncolor;
  eq.nprim_core = eq.neq - (dual_energy ? 1 : 0);
  eq.nprim_total = eq.ntotal - (dual_energy ? 1 : 0);
  eq.nspecies_renorm = nspecies_renorm;
  eq.iD = 0;
  eq.iS1 = 1;
  eq.iS2 = 2;
  eq.iS3 = 3;
  eq.iEtot = 4;
  eq.iEint = dual_energy ? 5 : -1;
  const int mhd_base = dual_energy ? 6 : 5;
  eq.iBx = eff_mhd ? mhd_base : -1;
  eq.iBy = eff_mhd ? (mhd_base + 1) : -1;
  eq.iBz = eff_mhd ? (mhd_base + 2) : -1;
  eq.iPhi = (eff_mhd && !is_mhd_ct) ? (mhd_base + 3) : -1;
  eq.iCR = use_cr ? (mhd_base + 4) : -1;
  eq.iden = 0;
  eq.ivx = 1;
  eq.ivy = 2;
  eq.ivz = 3;
  eq.ietot = 4;
  eq.ieint = dual_energy ? 5 : -1;
  return eq;
}

/* Low-storage SSP-RK stage weights (Gottlieb, Shu & Tadmor 2001; Spiteri & Ruuth 2002;
   Ketcheson 2008). Preserves OldBaryonField (U^n) untouched across all stages via one
   transient accumulator register A for TimeStepping = 4 (SSP-RK(5,4)):
     if acc_init_u != 0:   A  = acc_init_u * U^{(s)}
     if acc_add_u  != 0:   A += acc_add_u  * U^{(s)} + acc_add_du * dU^{(s)}
     U^{next} = c1 * (use_acc_as_base ? A : U^n) + u_cur_coef * U^{(s)} + c2 * dU^{(s)}
     if acc_set_new != 0:  A  = acc_set_new * U^{next}    (fallback recovery on stages 2, 3)
     SubgridFluxes += flux_coef * dt * F(U^{(s)})
     S0 += dense_d0 * dq^{(s)},   S1 += dense_d1 * dq^{(s)}
     when = stage evaluation abscissa in [0, 1]. */
struct RkStageWeights {
  Real c1 = Real(1.0);
  Real u_cur_coef = Real(0.0);
  Real c2 = Real(1.0);
  Real flux_coef = Real(0.5);
  FLOAT when = FLOAT(0.0);
  int final_stage = 1;
  Real acc_init_u = Real(0.0);
  Real acc_add_u = Real(0.0);
  Real acc_add_du = Real(0.0);
  Real acc_set_new = Real(0.0);
  bool use_acc_as_base = false;
  Real dense_d0 = Real(0.0);
  Real dense_d1 = Real(0.0);
};

// OpenMP target region for SSP-RK stage weight & CFL lookup (no device globals).
ENZO_BEGIN_DECLARE_TARGET

// Returns SSP CFL multiplier for explicit RK time-stepping: 1.50818004918983 for SSP-RK(5,4)
// (TimeStepping == 4, Spiteri & Ruuth 2002) and 1.0 for TimeStepping = 1..3 so legacy runs
// remain bit-exact.
inline constexpr Real rk_ssp_cfl_factor(int time_stepping) noexcept {
  return (time_stepping == 4) ? Real(1.50818004918983) : Real(1.0);
}

// Returns effective CFL safety number for RK solvers under TimeStepping = 4, capped at
// max(cfl, 0.95) for single-step wave-speed safety while leaving TimeStepping = 1..3 bit-exact.
inline Real effective_rk_cfl(Real cfl, bool is_rk_solver, int time_stepping) noexcept {
  if (!is_rk_solver || time_stepping != 4) {
    return cfl;
  }
  return enzo::min(cfl * rk_ssp_cfl_factor(time_stepping), enzo::max(cfl, Real(0.95)));
}

// Returns SSP-RK stage coefficients, accumulator weights, dense-output weights, gravity abscissa
// when in [0, 1], and final_stage index for Euler (1), SSP-RK2 Heun (2, default), SSP-RK3
// Shu-Osher (3), or 5-stage 4th-order SSP-RK(5,4) (4, Spiteri & Ruuth 2002 / Ketcheson 2008).
inline constexpr RkStageWeights rk_stage_weights(int time_stepping, int stage) noexcept {
  if (time_stepping == 4) {
    /* 5-stage, 4th-order low-storage SSP-RK(5,4) with exact 16-digit IEEE754 weights. */
    if (stage == 0) {
      return {Real(1.0),
              Real(0.0),
              Real(0.391752226571890),
              Real(0.146811876084787),
              FLOAT(0.0),
              4,
              Real(0.0),
              Real(0.0),
              Real(0.0),
              Real(0.0),
              false,
              Real(1.0),
              Real(0.106780443818230)};
    }
    if (stage == 1) {
      return {Real(0.444370493651235),
              Real(0.555629506348765),
              Real(0.368410593050371),
              Real(0.248482909444976),
              FLOAT(0.391752226571890),
              4,
              Real(0.0),
              Real(0.0),
              Real(0.0),
              Real(0.0),
              false,
              Real(0.0),
              Real(-0.269878801803560)};
    }
    // Stage 2: snapshot A = 0.517231671970585 * U^(2) before overwriting U^(2).
    if (stage == 2) {
      return {Real(0.620101851488403),
              Real(0.379898148511597),
              Real(0.251891774271694),
              Real(0.104258830331981),
              FLOAT(0.586079689311540),
              4,
              Real(0.517231671970585),
              Real(0.0),
              Real(0.0),
              Real(0.0),
              false,
              Real(0.0),
              Real(0.028042101885690)};
    }
    if (stage == 3) {
      return {Real(0.178079954393132),
              Real(0.821920045606868),
              Real(0.544974750228521),
              Real(0.274438900901351),
              FLOAT(0.474542363121400),
              4,
              Real(0.0),
              Real(0.096059710526147),
              Real(0.063692468666290),
              Real(0.0),
              false,
              Real(0.0),
              Real(-0.060809942630259)};
    }
    // Stage 4: final combination from accumulator A and U^(4); sum(flux_coef) == 1.0.
    return {Real(1.0),
            Real(0.386708617503268),
            Real(0.226007483236906),
            Real(0.226007483236906),
            FLOAT(0.935010630967653),
            4,
            Real(0.0),
            Real(0.0),
            Real(0.0),
            Real(0.0),
            true,
            Real(0.0),
            Real(1.195866198729899)};
  }
  if (time_stepping == 3) {
    /* Shu-Osher 3-stage, 3rd-order SSP-RK3 (flux weights: 1/6, 1/6, 2/3). */
    if (stage == 0) {
      return {Real(1.0), Real(0.0), Real(1.0), Real(1.0 / 6.0), FLOAT(0.0), 2,         Real(0.0),
              Real(0.0), Real(0.0), Real(0.0), false,           Real(1.0),  Real(-0.5)};
    }
    if (stage == 1) {
      return {Real(0.75), Real(0.25), Real(0.25), Real(1.0 / 6.0), FLOAT(1.0), 2,        Real(0.0),
              Real(0.0),  Real(0.0),  Real(0.0),  false,           Real(0.0),  Real(0.5)};
    }
    return {
        Real(1.0 / 3.0), Real(2.0 / 3.0), Real(2.0 / 3.0), Real(2.0 / 3.0), FLOAT(0.5), 2,
        Real(0.0),       Real(0.0),       Real(0.0),       Real(0.0),       false,      Real(0.0),
        Real(1.0)};
  }
  if (time_stepping == 1) {
    return {Real(1.0), Real(0.0), Real(1.0), Real(1.0), FLOAT(0.0), 0,        Real(0.0),
            Real(0.0), Real(0.0), Real(0.0), false,     Real(0.0),  Real(0.0)};
  }
  /* Default: 2-stage SSP-RK2 (Heun). */
  if (stage == 0) {
    return {Real(1.0), Real(0.0), Real(1.0), Real(0.5), FLOAT(0.0), 1,        Real(0.0),
            Real(0.0), Real(0.0), Real(0.0), false,     Real(1.0),  Real(0.0)};
  }
  return {Real(0.5), Real(0.5), Real(0.5), Real(0.5), FLOAT(0.5), 1,        Real(0.0),
          Real(0.0), Real(0.0), Real(0.0), false,     Real(0.0),  Real(1.0)};
}

// Returns exact SSP-positive, flux-conserving fallback stage weights after reverting to U^n
// and zeroing SubgridFluxes/ElectricField/mctp_mass_flux on positivity failure. Every branch
// satisfies c2 <= 1 and telescopes sum(flux_coef) == 1.0 to machine precision across remaining
// stages.
inline constexpr RkStageWeights rk_fallback_stage_weights(int time_stepping, int stage) noexcept {
  const RkStageWeights sw = rk_stage_weights(time_stepping, stage);
  if (time_stepping == 4) {
    if (stage == 0) {
      return sw;
    }
    if (stage == 1) {
      return {Real(1.0),
              Real(0.0),
              Real(0.586079689311540),
              Real(0.395294785529763),
              FLOAT(0.0),
              4,
              Real(0.0),
              Real(0.0),
              Real(0.0),
              Real(0.0),
              false,
              Real(0.0),
              Real(0.0)};
    }
    // Stage 2/3 fallback: advance from U^n and overwrite accumulator A from U_next.
    if (stage == 2) {
      return {Real(1.0),
              Real(0.0),
              Real(0.536499695832808),
              Real(0.499553615861744),
              FLOAT(0.0),
              4,
              Real(0.0),
              Real(0.0),
              Real(0.0),
              Real(0.517231671970585),
              false,
              Real(0.0),
              Real(0.0)};
    }
    if (stage == 3) {
      return {Real(1.0),
              Real(0.0),
              Real(0.773992516763094),
              Real(0.773992516763094),
              FLOAT(0.0),
              4,
              Real(0.0),
              Real(0.0),
              Real(0.0),
              Real(0.613291382496732),
              false,
              Real(0.0),
              Real(0.0)};
    }
    return {Real(1.0), Real(0.0), Real(1.0), Real(1.0), FLOAT(0.0), 4,        Real(0.0),
            Real(0.0), Real(0.0), Real(0.0), false,     Real(0.0),  Real(0.0)};
  }
  if (stage == sw.final_stage) {
    return {Real(1.0), Real(0.0), Real(1.0), Real(1.0), FLOAT(0.0), sw.final_stage, Real(0.0),
            Real(0.0), Real(0.0), Real(0.0), false,     Real(0.0),  Real(0.0)};
  }
  if (time_stepping == 3 && stage == 1) {
    return {Real(1.0), Real(0.0), Real(0.5), Real(1.0 / 3.0), FLOAT(0.0), 2,        Real(0.0),
            Real(0.0), Real(0.0), Real(0.0), false,           Real(0.0),  Real(0.0)};
  }
  return sw;
}

// Returns the target stage completion abscissa c_{s+1} in [0, 1] for half-comoving CT scaling.
inline constexpr FLOAT rk_stage_next_when(int time_stepping, int stage) noexcept {
  if (time_stepping == 4) {
    if (stage == 0) {
      return FLOAT(0.391752226571890);
    }
    if (stage == 1) {
      return FLOAT(0.586079689311540);
    }
    if (stage == 2) {
      return FLOAT(0.474542363121400);
    }
    if (stage == 3) {
      return FLOAT(0.935010630967653);
    }
    return FLOAT(1.0);
  }
  if (time_stepping == 3) {
    return (stage == 1) ? FLOAT(0.5) : FLOAT(1.0);
  }
  return FLOAT(1.0);
}
ENZO_END_DECLARE_TARGET

struct RkStageParams {
  RkEqLayout eq{};
  enzo::eos::Params eos_p{};
  int time_stepping = 2; /* 1 = Euler, 2 = SSP-RK2, 3 = SSP-RK3 */
  int stage = 0;         /* 0 .. final_stage */
  int final_stage = 1;
  int recon = PLM;             /* typedefs.h enum: PLM, PPM, WENO3, WENO5, ZERO, PPM5, MP5 */
  int cons_plm = 0;            /* ConservativeReconstruction modifier for MHD_RK PLM */
  int riemann = HLL;           /* typedefs.h enum: HLL, LLF, HLLC, HLLD */
  int ct_method = CT_None;     /* MHD_CT_Method: CT_UCT_HLL (6), CT_UCT_HLLD (7), CT_FourthOrder */
  int is_mhd_ct = 0;           /* 1 when running MHD_Li on the single-source RK UCT/CT engine */
  int ppm_diffusion = 0;       /* MetaData.PPMDiffusionParameter (CW84 Sec. 4.1 viscosity) */
  int ppm_flattening = 1;      /* MetaData.PPMFlatteningParameter */
  int ppm_steepening = 1;      /* MetaData.PPMSteepeningParameter */
  int use_char_proj = 0;       /* HPCharacteristicProjection (5/7+2-wave) */
  int use_transverse_lap = 0;  /* HPUseTransverseLaplacian (4th-order FV) */
  int use_fofc = 0;            /* HPUseFOFC (a posteriori first-order flux correction) */
  int use_species_fofc = 0;    /* HPUseSpeciesFOFC (FOFC on negative/NaN species & colors) */
  int use_shock_flat = 0;      /* HPUseShockFlattening (CW84 in WENO3/5, PPM5, MP5) */
  int cell_shock_fallback = 0; /* HPCellShockFallback: cell-local PLM on shocked faces */
  int low_mach_fix = 0;        /* RiemannLowMachFix: 0=off, 1=Galilean, 2=lab-frame */
  int carbuncle_fix = 0;       /* RiemannCarbuncleFix: 0=off, 1=multidim HLL blend */
  int conservative_grav_energy = 0;   /* ConservativeGravityEnergyFlux (0/1) */
  int well_balanced_gravity = 0;      /* WellBalancedGravity (0/1) */
  int has_non_self_gravity_accel = 0; /* Uniform/PointSource/Disk/External/RadPressure */
  int grav_diff_type = 1;             /* DIFFERENCE_TYPE_NORMAL (1) for potential gradient */
  int coordinate = Cartesian;
  int comoving = 0;
  int flux_correction = 1;
  int nghost = 3;
  int problem_type = 0;
  int fallback = 0;
  int fb_substeps = 1;
  int fb_sub_idx = 0;
  int has_gravity_src = 0;
  int has_gas_drag = 0;
  int has_driving = 0;
  int has_shearing = 0;
  int shearing_dir = -1;
  int shearing_other_dir = -1;
  int cr_heating = 0;
  int multispecies = 0;
  Real c1 = Real(1.0);
  Real u_cur_coef = Real(0.0);
  Real c2 = Real(1.0);
  Real flux_coef = Real(0.5);
  Real acc_init_u = Real(0.0);
  Real acc_add_u = Real(0.0);
  Real acc_add_du = Real(0.0);
  Real acc_set_new = Real(0.0);
  int use_acc_as_base = 0;
  int record_dense_output = 0;
  Real dense_d0 = Real(0.0);
  Real dense_d1 = Real(0.0);
  Real gamma = Real(5.0 / 3.0);
  Real theta_limiter = Real(1.5);
  Real low_mach_ceiling = Real(0.3); /* RiemannLowMachCeiling in (0, 1] */
  Real small_rho = Real(1.0e-20);
  Real small_t = Real(1.0);
  Real p_floor = Real(1.0e-20);
  Real cell_shock_threshold = Real(0.45); /* HPShockThreshold for cell-local PLM fallback */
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
  Real gas_drag_coeff = Real(0.0);
  Real driving_efficiency = Real(1.0);
  Real angular_velocity = Real(0.0);
  Real velocity_gradient = Real(0.0);
  int use_adaptive_boris = 0;     /* UseAdaptiveBoris (0/1, He 2026) */
  Real c_boris_floor = Real(0.0); /* AdaptiveBorisSpeedFloorKmS * 1e5 / VelocityUnits */
  Real domain_len[3] = {Real(1.0), Real(1.0), Real(1.0)};
};

struct RkGridDesc {
  int rank = 3;
  int eff_nghost = 3;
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
  int bf_map[kMaxRkEquations];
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
  int pot_dims[3] = {1, 1, 1};
  int pot_offset[3] = {0, 0, 0};
  Real pot_cell_size[3] = {Real(1.0), Real(1.0), Real(1.0)};
  Real *baryon_slab = nullptr;
  const Real *old_baryon_slab = nullptr;
  const Real *accel_slab = nullptr;
  const Real *pot_slab = nullptr;
  Real *mctp_mass_flux[3] = {nullptr, nullptr, nullptr};
  /* Staggered Constrained Transport fields and padded face-EMF scratch metadata. */
  int mag_dims[3][3] = {};
  int mag_size[3] = {0, 0, 0};
  int elec_dims[3][3] = {};
  int elec_size[3] = {0, 0, 0};
  int ct_emf_dims[3][3] = {};
  int ct_emf_size[3] = {0, 0, 0};
  int ct_emf_pad = 1;
  FLOAT a_n = FLOAT(1.0);
  FLOAT a_stage = FLOAT(1.0);
  FLOAT dadt_stage = FLOAT(0.0);
  FLOAT a_cur = FLOAT(1.0);
  FLOAT a_next = FLOAT(1.0);
  Real *mag_slab[3] = {nullptr, nullptr, nullptr};
  const Real *old_mag_slab[3] = {nullptr, nullptr, nullptr};
  Real *elec_slab[3] = {nullptr, nullptr, nullptr};
  Real *u_acc_slab = nullptr;
  Real *b_acc_slab[3] = {nullptr, nullptr, nullptr};
  Real *dense_s0_slab = nullptr;
  Real *dense_s1_slab = nullptr;
  std::size_t dense_stride = 0;
  Real *dense_mag_s0_slab[3] = {nullptr, nullptr, nullptr};
  Real *dense_mag_s1_slab[3] = {nullptr, nullptr, nullptr};
  Real *boris_rho_a_slab = nullptr;
  Real boris_s_star = Real(0.0);
  std::size_t ct_emf_offset[3] = {0, 0, 0};
  std::size_t ct_estage_offset[3] = {0, 0, 0};
};

struct RkSubgridFaceDesc {
  int grid_idx = 0;
  int axis = 0;
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int fdim[3] = {1, 1, 1};
  int face_size = 1;
  std::size_t cell_offset = 0;
  int right_flux_offset = 0;
  int right_axis_idx = 0;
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
  std::size_t total_subface_cells[3] = {0, 0, 0};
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
  std::size_t total_ct_emf = 0;
  std::size_t total_ct_ept = 0;
  std::size_t total_ct_est = 0;
  std::size_t total_ct_mag = 0;
  std::size_t total_ct_halo[3] = {0, 0, 0};
  std::size_t off_ct_halo_offs[3] = {0, 0, 0};
  std::size_t off_ct_ept_offs = 0;
  std::size_t off_ct_est_offs = 0;
  std::size_t off_ct_mag_offs = 0;
  int ct_pt_pad_long = 0;
  std::vector<RkGridDesc> h_descs;
  std::uint8_t *async_dep_tok = nullptr;
  bool async_pending = false;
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
  Real viscosity_coeff = Real(0.0);
  Real tiny_val = Real(1.0e-20);
  Real mu = Real(0.6);
  /* Double-precomputed unit prefactors to prevent FP32 overflow on zoom grids. */
  double nH2_pref = 1.0; /* DensityUnits / (Mu * mh) */
  double temp_units = 1.0;
  double inv_res_units = 1.0; /* TimeUnits / LengthUnits^2 */
  double ad_pref = 1.0;       /* (1.4/(3.5e13*3e-16)) / (TimeUnits * sqrt(DensityUnits)) */
  double omega_gm_len3 = 0.0; /* GravConst * M / LengthUnits^3 */
  double time_units = 1.0;
};

// Returns whether halo-exchange / interior-kernel overlap is enabled, caching the first read
// of ENZO_HALO_OVERLAP on the host (defaults to true unless set to '0').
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
