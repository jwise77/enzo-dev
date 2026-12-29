/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU BATCHED RK2 HYDRO & DEDNER-MHD SOLVER
/
/  PURPOSE:
/    Implements grid::SolveRK2_Batch (HD_RK and MHD_RK, stages 0 and 1)
/    using pure-value kernels in src/enzo/rk/RkKernels.h:
/      - GPU Target Path (OpenMP 5.x pure-SPMD, zero host lambdas):
/          VRAM-headroom-gated sub-batching, pooled dU & per-axis Flux3D
/          device workspaces, lazy FluxDeviceSlab accumulation, zero-sync
/          atomic fallback latch, optional `target nowait depend(...)`
/          interior/boundary overlap for multi-rank halo hiding.
/      - CPU OpenMP + SIMD Path:
/          Reuses exact same RkKernels.h pointwise functions with
/          ScratchScope per-grid workspaces and full SGS/SN-seed hooks.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "phys_constants.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoBatchExec.h"
#include "EnzoHydroConfig.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoGridContext.h"
#include "EnzoHydroStageCommon.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "SuperNova.h"
#include "mctp/RankMCTracerStore.h"
#include "rk/RkCTKernels.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

namespace enzo::rk {

// Releases pooled device/host slabs and resets session metadata after draining any pending
// async overlap task tied to `async_dep_tok`. Host-only; idempotent and safe when inactive.
void RkOverlapSession::release() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (async_pending && async_dep_tok != nullptr) {
#pragma omp taskwait depend(in : *async_dep_tok)
  }
#endif
  async_pending = false;
  async_dep_tok = nullptr;
  if (d_du != nullptr) {
    enzo::device_pool::free_device_slab(d_du, du_bytes);
    d_du = nullptr;
  }
  if (d_flux != nullptr) {
    enzo::device_pool::free_device_slab(d_flux, flux_bytes);
    d_flux = nullptr;
  }
  if (d_meta != nullptr) {
    enzo::device_pool::free_device_slab(d_meta, meta_bytes);
    d_meta = nullptr;
  }
  if (h_meta != nullptr) {
    enzo::device_pool::free_host_slab(h_meta, meta_bytes);
    h_meta = nullptr;
  }
  du_bytes = 0;
  flux_bytes = 0;
  meta_bytes = 0;
  active = false;
  num_grids = 0;
  h_descs.clear();
}

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
inline std::size_t align_up_64(std::size_t n) noexcept {
  return (n + std::size_t(63)) & ~std::size_t(63);
}
#endif

ENZO_BEGIN_DECLARE_TARGET
inline constexpr int kMaxCorePlusSpecies = enzo::rk::kMaxRkCoreEq + 12;
ENZO_END_DECLARE_TARGET
static_assert(kMaxCorePlusSpecies >= enzo::rk::kMaxRkCoreEq + 11,
              "kMaxCorePlusSpecies must fit core RK equations + MultiSpecies == 3");

// Returns the primordial species count included in RK mass-fraction renormalization
// (5/8/11 for MultiSpecies 1/2/3, 0 otherwise). Host-only mirror of RkKernels.h layout.
inline int compute_species_renorm_count_host() noexcept {
  switch (MultiSpecies) {
    case 1:
      return 5;
    case 2:
      return 8;
    case 3:
      return 11;
    default:
      return 0;
  }
}

// Builds an immutable per-stage RkStageParams snapshot in code units for CPU or GPU dispatch.
// `ref_time` is the stage evaluation epoch (code time) for EOS lookup; `ppm_*` are grid-level
// PPM knobs, and `recon_override >= 0` overrides global ReconstructionMethod. When
// `fallback > 0`, forces ZERO reconstruction, LLF fluxes, and a full Euler step on final_stage.
// Host-only; call once per stage or reconstruction bucket before launching sweeps or kernels.
RkStageParams build_stage_params(int stage, int level, int fallback, FLOAT ref_time, int ppm_diff,
                                 int ppm_flat, int ppm_steep, int recon_override = -1) {
  RkStageParams sp{};
  const bool is_mhd_ct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  const bool is_mhd = (HydroMethod == MHD_RK) || is_mhd_ct;
  const bool use_de = (DualEnergyFormalism != 0);
  const bool use_cr = (is_mhd && !is_mhd_ct && CRModel != 0);

  sp.eq = enzo::rk::make_rk_eq_layout(is_mhd, use_de, use_cr, NSpecies, NColor,
                                      compute_species_renorm_count_host(), is_mhd_ct);
  sp.ct_method = is_mhd_ct ? MHD_CT_Method : CT_None;
  sp.is_mhd_ct = is_mhd_ct ? 1 : 0;
  if (sp.eq.neq + sp.eq.nspecies > kMaxCorePlusSpecies) {
    ENZO_VFAIL("SolveRK2_Batch: eq.neq ({}) + eq.nspecies ({}) exceeds kMaxCorePlusSpecies ({}).\n",
               sp.eq.neq, sp.eq.nspecies, kMaxCorePlusSpecies);
  }
  if (sp.eq.ntotal > kMaxRkEquations) {
    ENZO_VFAIL("SolveRK2_Batch: eq.ntotal ({}) exceeds kMaxRkEquations ({}).\n", sp.eq.ntotal,
               kMaxRkEquations);
  }

  // Populate SSP-RK stage weights, low-storage accumulator flags, and dense-output controls.
  sp.eos_p = enzo::eos::make_params_at_time(EOSType, ref_time);
  const enzo::rk::RkStageWeights sw = (fallback > 0)
                                          ? enzo::rk::rk_fallback_stage_weights(TimeStepping, stage)
                                          : enzo::rk::rk_stage_weights(TimeStepping, stage);
  sp.time_stepping = TimeStepping;
  sp.stage = stage;
  sp.final_stage = sw.final_stage;
  sp.fallback = fallback;
  sp.c1 = sw.c1;
  sp.u_cur_coef = sw.u_cur_coef;
  sp.c2 = sw.c2;
  sp.flux_coef = sw.flux_coef;
  sp.acc_init_u = sw.acc_init_u;
  sp.acc_add_u = sw.acc_add_u;
  sp.acc_add_du = sw.acc_add_du;
  sp.acc_set_new = sw.acc_set_new;
  sp.use_acc_as_base = sw.use_acc_as_base ? 1 : 0;
  sp.record_dense_output = (fallback == 0 && HighOrderParams.amr_high_order_time_interp != 0 &&
                            TimeStepping >= 2 && level < MaximumRefinementLevel)
                               ? 1
                               : 0;
  sp.dense_d0 = sw.dense_d0;
  sp.dense_d1 = sw.dense_d1;
  const int eff_recon = (recon_override >= 0) ? recon_override : ReconstructionMethod;
  sp.recon = (fallback > 0) ? ZERO : eff_recon;
  sp.conservative_grav_energy = HighOrderParams.conservative_grav_energy;
  sp.well_balanced_gravity = (fallback == 0) ? HighOrderParams.well_balanced_gravity : 0;
  // WellBalancedGravity = 1 takes precedence over conserved-variable reconstruction paths
  // (ConservativeReconstruction = 1 and HPUseTransverseLaplacian = 1) so every smooth and
  // shocked face uses a consistent hydrostatic primitive reconstruction.
  sp.cons_plm = (fallback == 0 && sp.well_balanced_gravity == 0 && is_mhd && eff_recon == PLM &&
                 ConservativeReconstruction == 1)
                    ? 1
                    : 0;
  sp.riemann = (fallback > 0) ? LLF : RiemannSolver;
  sp.ppm_diffusion = (!is_mhd && fallback == 0 &&
                      (eff_recon == PLM || eff_recon == PPM || eff_recon == WENO3 ||
                       eff_recon == WENO5 || eff_recon == PPM5 || eff_recon == MP5) &&
                      ppm_diff != 0 && ppm_diff != INT_UNDEFINED)
                         ? ppm_diff
                         : 0;
  sp.ppm_flattening = (ppm_flat == INT_UNDEFINED) ? 0 : ppm_flat;
  sp.ppm_steepening = (eff_recon == PPM) ? ((ppm_steep == INT_UNDEFINED) ? 1 : ppm_steep) : 0;
  /* Honor explicit HPCharacteristicProjection (0=prim, 1=5/7+2-wave); when set to -1 (auto),
     default to 1 for ideal-gas HD_RK and 0 for MHD_RK. */
  sp.use_char_proj = (fallback == 0) ? enzo::hp::effective_char_projection(
                                           HPParams, is_mhd, EOSType, Gamma, eff_recon)
                                     : 0;
  sp.use_transverse_lap = (fallback == 0 && sp.well_balanced_gravity == 0 &&
                           (eff_recon == WENO5 || eff_recon == PPM5 || eff_recon == MP5))
                              ? HPParams.use_transverse_laplacian
                              : 0;
  sp.use_fofc = (fallback == 0) ? HPParams.use_fofc : 0;
  sp.use_species_fofc = (fallback == 0 && sp.use_fofc != 0) ? HPParams.use_species_fofc : 0;
  sp.use_shock_flat =
      (fallback == 0 && (HPParams.use_ppm_flattening != 0 || sp.ppm_flattening != 0)) ? 1 : 0;
  sp.cell_shock_fallback = (fallback == 0) ? HPParams.cell_shock_fallback : 0;
  sp.cell_shock_threshold = HPParams.shock_threshold;
  sp.low_mach_fix = (fallback == 0) ? HighOrderParams.riemann_low_mach_fix : 0;
  sp.low_mach_ceiling = HighOrderParams.riemann_low_mach_ceiling;
  sp.carbuncle_fix = (fallback == 0) ? HighOrderParams.riemann_carbuncle_fix : 0;

  // Copy runtime geometry, source-term enables, and shearing-box flags from global state.
  sp.coordinate = static_cast<int>(Coordinate);
  sp.comoving = ComovingCoordinates ? 1 : 0;
  sp.flux_correction = FluxCorrection ? 1 : 0;
  sp.nghost = NumberOfGhostZones;
  sp.problem_type = ProblemType;
#ifdef TRANSFER
  const bool has_rad_press = (RadiationPressure != 0);
#else
  const bool has_rad_press = false;
#endif
  sp.has_non_self_gravity_accel =
      (UniformGravity || PointSourceGravity > 0 || DiskGravity || ExternalGravity || has_rad_press)
          ? 1
          : 0;
  sp.has_gravity_src = (SelfGravity || sp.has_non_self_gravity_accel != 0) ? 1 : 0;
  sp.has_gas_drag = (UseGasDrag != 0 && GasDragCoefficient != 0.0) ? 1 : 0;
  sp.has_driving = UseDrivingField ? 1 : 0;
  sp.has_shearing =
      ((ProblemType == 35 || ProblemType == 36 || ProblemType == 37) && ShearingBoxProblemType != 0)
          ? 1
          : 0;
  sp.shearing_dir = ShearingBoundaryDirection;
  sp.shearing_other_dir = ShearingOtherDirection;
  sp.cr_heating = CRHeating ? 1 : 0;
  sp.multispecies = MultiSpecies;
  // Cache EOS floors and Dedner GLM damping ratio (C_h / C_p)^2 (dimensionless) in code units.
  sp.gamma = Gamma;
  sp.theta_limiter = Theta_Limiter;
  sp.small_rho = DensityFloor;
  sp.small_t = TemperatureFloor;
  sp.mu = Mu;
  sp.emin = (Gamma > Real(1.0)) ? (TemperatureFloor / (Mu * (Gamma - Real(1.0)))) : Real(0.0);
  sp.p_floor = (Gamma > Real(1.0)) ? (DensityFloor * sp.emin * (Gamma - Real(1.0))) : Real(1.0e-30);
  sp.de_eta1 = DualEnergyFormalismEta1;
  sp.small_x = Real(1.0e-20);
  sp.c_h = C_h;
  sp.c_p = C_p;
  if (is_mhd && !is_mhd_ct && C_p != Real(0.0)) {
    const double ratio = static_cast<double>(C_h) / static_cast<double>(C_p);
    sp.ch_over_cp_sq = ratio * ratio;
  } else {
    sp.ch_over_cp_sq = 0.0;
  }
  sp.cr_gamma = CRgamma;
  sp.cr_dens_floor = CRdensFloor;
  sp.cr_stream_factor = CRStreamVelocityFactor;
  sp.gas_drag_coeff = GasDragCoefficient;
  sp.driving_efficiency = DrivingEfficiency;
  sp.angular_velocity = AngularVelocity;
  sp.velocity_gradient = VelocityGradient;
  for (int d = 0; d < 3; ++d) {
    sp.domain_len[d] = static_cast<Real>(DomainRightEdge[d] - DomainLeftEdge[d]);
  }
  return sp;
}

// Populates a POD RkGridDesc and collects AMR subgrid flux-register descriptors for one grid.
//
// Evaluates cosmological expansion factors (a, dadt) at the midpoint epoch Time + 0.5*dt and
// the Dedner GLM damping factor exp(-c2 * dt * (C_h / C_p)^2) in code units. Validates that
// grid passive-scalar counts match the cached stage layout before binding SoA baryon, old,
// acceleration, and MCTP mass-flux slabs.
//
// Algorithm steps:
//   Step 1: Populate grid geometry, active/flux extents, expansion factor, and GLM damping.
//   Step 2: Resolve core, MHD/CR, species, passive-scalar, and driving field indices.
//   Step 3: Bind host or device SoA slabs via RequireOnDevice / RequireOnHost.
//   Step 4: Stage rank-local Monte Carlo tracer face mass-flux buffers when MCTP is active.
//   Step 5: Pack AMR subgrid flux face descriptors matching Grid_SaveSubgridFluxes.C.
//
// Residency & invariants: `on_device` controls host vs device slab binding and lazy
// FluxDeviceSlab residency. Absent Vel2/Vel3 on 1D/2D grids map to -1 (never 0 / Density).
bool populate_grid_desc(grid *g, const RkStageParams &sp, int level, bool on_device, RkGridDesc &gd,
                        std::vector<RkSubgridFaceDesc> subfaces_out[3], int grid_desc_idx, int nsub,
                        fluxes *const *sflux) {
  // Step 1: Populate grid extents, active/flux dimensions, and code-unit cell geometry.
  gd = RkGridDesc{};
  for (int i = 0; i < kMaxRkEquations; ++i) {
    gd.bf_map[i] = -1;
  }

  const bool is_mhd = (sp.eq.is_mhd != 0);
  const bool is_mhd_ct = (sp.eq.is_mhd_ct != 0);
  gd.rank = g->GetGridRank();
  gd.eff_nghost = (g->GetEffectiveGhostZones() > 0) ? g->GetEffectiveGhostZones() : sp.nghost;
  gd.nbf = g->ReturnNumberOfBaryonFields();
  gd.total_size = 1;
  gd.active_size = 1;
  gd.flux_size = 1;
  for (int d = 0; d < 3; ++d) {
    gd.dims[d] = g->GetGridDimension(d);
    gd.start[d] = g->GetGridStartIndex(d);
    gd.end[d] = g->GetGridEndIndex(d);
    gd.active[d] = (d < gd.rank) ? (gd.end[d] - gd.start[d] + 1) : 1;
    gd.flux_dims[d] = (d < gd.rank) ? (gd.active[d] + 1) : 1;
    gd.total_size *= gd.dims[d];
    gd.active_size *= gd.active[d];
    gd.flux_size *= gd.flux_dims[d];
    gd.left_edge[d] = g->GetGridLeftEdge(d);
    gd.cell_width[d] = (d < gd.rank) ? g->GetCellWidth(d, 0) : FLOAT(1.0);
  }
  gd.dt = g->ReturnTimeStep();

  // Evaluate expansion factor at t + 0.5*dt and GLM parabolic damping in code units.
  FLOAT a = FLOAT(1.0), dadt = FLOAT(0.0);
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(g->ReturnTime() + FLOAT(0.5) * gd.dt, &a, &dadt) == FAIL) {
      ENZO_FAIL("SolveRK2_Batch: Error in CosmologyComputeExpansionFactor.\n");
    }
  }
  gd.a = a;
  gd.dadt = dadt;

  Real min_coeff = Real(0.0);
  if (UseMinimumPressureSupport && level == MaximumRefinementLevel) {
    if (g->SetMinimumSupport(min_coeff) == FAIL) {
      ENZO_FAIL("SolveRK2_Batch: Error in grid->SetMinimumSupport.\n");
    }
  }
  gd.min_coeff = min_coeff;
  gd.phi_damp = (is_mhd && !is_mhd_ct)
                    ? static_cast<Real>(std::exp(-static_cast<double>(sp.c2) *
                                                 static_cast<double>(gd.dt) * sp.ch_over_cp_sq))
                    : Real(1.0);

  // Step 2: Resolve core hydro/MHD/CR field indices through shared PhysicsContext builder.
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = is_mhd;
  opts.require_phi_for_mhd_rk = is_mhd && !is_mhd_ct;
  opts.include_cr = (sp.eq.cr_model != 0);
  opts.include_species = (MultiSpecies != 0);
  opts.include_colours = true;
  opts.include_units = false;
  const auto ctx = g->BuildPhysicsContext(opts);

  gd.bf_map[sp.eq.iD] = ctx.hydro.Dens;
  gd.bf_map[sp.eq.iS1] = ctx.hydro.Vel1;
  /* Normalize absent Vel2/Vel3 on 1D/2D pure-hydro grids to -1 (never 0, which aliases Density). */
  gd.bf_map[sp.eq.iS2] = (ctx.hydro.Vel2 > 0) ? ctx.hydro.Vel2 : -1;
  gd.bf_map[sp.eq.iS3] = (ctx.hydro.Vel3 > 0) ? ctx.hydro.Vel3 : -1;
  gd.bf_map[sp.eq.iEtot] = ctx.hydro.TE;
  if (sp.eq.dual_energy) {
    gd.bf_map[sp.eq.iEint] = ctx.hydro.GE;
  }
  if (is_mhd) {
    gd.bf_map[sp.eq.iBx] = ctx.mhd.B1;
    gd.bf_map[sp.eq.iBy] = ctx.mhd.B2;
    gd.bf_map[sp.eq.iBz] = ctx.mhd.B3;
    if (!is_mhd_ct) {
      gd.bf_map[sp.eq.iPhi] = ctx.mhd.Phi;
    }
    if (sp.eq.cr_model) {
      gd.bf_map[sp.eq.iCR] = ctx.hydro.CR;
    }
  }

  // Record primordial species indices and verify passive-scalar layout matches stage cache.
  int nf = sp.eq.neq;
  if (MultiSpecies) {
    gd.de_idx = ctx.species.De;
    gd.hi_idx = ctx.species.HI;
    gd.hii_idx = ctx.species.HII;
    gd.hei_idx = ctx.species.HeI;
    gd.heii_idx = ctx.species.HeII;
    gd.heiii_idx = ctx.species.HeIII;
    if (MultiSpecies > 1) {
      gd.hm_idx = ctx.species.HM;
      gd.h2i_idx = ctx.species.H2I;
      gd.h2ii_idx = ctx.species.H2II;
    }
    if (MultiSpecies > 2) {
      gd.di_idx = ctx.species.DI;
      gd.dii_idx = ctx.species.DII;
      gd.hdi_idx = ctx.species.HDI;
    }
  }
  // Verify passive-scalar count matches stage layout and populate driving-field indices.
  int passive_slots[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int nsp_chk = 0;
  int ncol_chk = 0;
  if (g->CollectRKPassiveScalarFields(nsp_chk, ncol_chk, passive_slots,
                                      MAX_NUMBER_OF_BARYON_FIELDS) == FAIL) {
    ENZO_FAIL("SolveRK2_Batch: Error in CollectRKPassiveScalarFields.\n");
  }
  if (nsp_chk != sp.eq.nspecies || ncol_chk != sp.eq.ncolor) {
    ENZO_VFAIL(
        "SolveRK2_Batch: grid passive-scalar layout (NSpecies={}, NColor={}) mismatches cached "
        "stage layout (NSpecies={}, NColor={}).\n",
        nsp_chk, ncol_chk, sp.eq.nspecies, sp.eq.ncolor);
  }
  if (nf + nsp_chk + ncol_chk > kMaxRkEquations) {
    ENZO_VFAIL("SolveRK2_Batch: grid equation count ({}) exceeds kMaxRkEquations ({}).\n",
               nf + nsp_chk + ncol_chk, kMaxRkEquations);
  }
  for (int idx = 0; idx < nsp_chk + ncol_chk; ++idx) {
    gd.bf_map[nf++] = passive_slots[idx];
  }

  if (UseDrivingField) {
    int d1 = -1, d2 = -1, d3 = -1;
    if (g->IdentifyDrivingFields(d1, d2, d3) == FAIL) {
      ENZO_FAIL("SolveRK2_Batch: cannot identify driving fields.\n");
    }
    gd.drive_map[0] = d1;
    gd.drive_map[1] = d2;
    gd.drive_map[2] = d3;
  }

  // Step 3: Bind baryon, old-baryon, acceleration, and optional potential slabs for residency.
  const bool has_acc = ((sp.has_gravity_src != 0) || (sp.well_balanced_gravity != 0)) &&
                       (g->HasAccelerationField(0) != false);
  gd.has_accel = has_acc ? 1 : 0;
  const bool want_pot =
      (sp.conservative_grav_energy != 0) && (SelfGravity != 0) &&
      (level <= MaximumGravityRefinementLevel) &&
      (g->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) &&
      (g->GetPotentialFieldHost() != nullptr || g->GetDevicePotentialField() != nullptr);
  bool has_pot = false;
  if (want_pot) {
#if defined(GRAVITY_6S)
    constexpr int kGravMargin = 3;
#elif defined(GRAVITY_4S)
    constexpr int kGravMargin = 2;
#else
    constexpr int kGravMargin = 1;
#endif
    const int pot_margin = (sp.has_non_self_gravity_accel != 0) ? kGravMargin : 1;
    has_pot = true;
    for (int d = 0; d < gd.rank; ++d) {
      gd.pot_dims[d] = g->ReturnGravitatingMassFieldDimension(d);
      // Match Grid_ComputeAccelerationField.C:73 using CellLeftEdge[d][0], not GridLeftEdge[d].
      gd.pot_offset[d] =
          enzo::nint((g->GetCellLeftEdgeOrigin(d) - g->ReturnGravitatingMassFieldLeftEdge(d)) /
                     g->GetCellWidth(d, 0));
      gd.pot_cell_size[d] = static_cast<Real>(gd.a * g->ReturnGravitatingMassFieldCellSize());
      if (gd.pot_dims[d] <= 0 || gd.start[d] + gd.pot_offset[d] - pot_margin < 0 ||
          gd.end[d] + gd.pot_offset[d] + pot_margin >= gd.pot_dims[d]) {
        has_pot = false;
        break;
      }
    }
  }

  if (on_device) {
    std::uint32_t rmask = enzo::target::kOldBaryons;
    if (has_acc) {
      rmask |= enzo::target::kAccel;
    }
    if (has_pot) {
      rmask |= enzo::target::kPotential;
    }
    g->RequireOnDevice(rmask, enzo::target::AccessMode::kReadOnly);
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    gd.baryon_slab = g->GetDeviceBaryonSlab();
    gd.old_baryon_slab = g->GetDeviceOldBaryonSlab();
    gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.old_baryon_stride = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
    gd.accel_slab = has_acc ? g->GetDeviceAccelSlab() : nullptr;
    gd.accel_stride = has_acc ? static_cast<std::size_t>(g->GetAccelFieldStride()) : 0;
    gd.pot_slab = has_pot ? g->GetDevicePotentialField() : nullptr;
  } else {
    std::uint32_t hmask = enzo::target::kBaryons | enzo::target::kOldBaryons;
    if (has_acc) {
      hmask |= enzo::target::kAccel;
    }
    if (has_pot) {
      hmask |= enzo::target::kPotential;
    }
    g->RequireOnHost(hmask, enzo::target::AccessMode::kReadWrite);
    gd.baryon_slab = g->GetBaryonSlabHost();
    gd.old_baryon_slab = g->GetOldBaryonSlabHost();
    gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.old_baryon_stride = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
    gd.accel_slab = has_acc ? g->GetAccelSlabHost() : nullptr;
    gd.accel_stride = has_acc ? static_cast<std::size_t>(g->GetAccelFieldStride()) : 0;
    gd.pot_slab = has_pot ? g->GetPotentialFieldHost() : nullptr;
  }

  // Bind staggered Constrained Transport slabs and padded face-EMF metadata for RK UCT MHD_Li.
  if (is_mhd_ct) {
    g->EnsureMHDSlabAdopted();
    if (g->GetMHDSlabHost() == nullptr) {
      g->AllocateMHDSlab(true);
    }
    g->EnsureOldMHDSlab();
    if (on_device) {
      g->RequireOnDevice(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
      g->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    } else {
      g->RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
      g->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    }
    Real *mhd_base = on_device ? g->GetDeviceMHDSlab() : g->GetMHDSlabHost();
    const Real *old_mhd_base = on_device ? g->GetDeviceOldMHDSlab() : g->GetOldMHDSlabHost();
    for (int f = 0; f < 3; ++f) {
      gd.mag_size[f] = g->GetMagneticSize(f);
      gd.elec_size[f] = g->GetElectricSize(f);
      for (int d = 0; d < 3; ++d) {
        gd.mag_dims[f][d] = g->GetMagneticDim(f, d);
        gd.elec_dims[f][d] = g->GetElectricDim(f, d);
      }
      gd.mag_slab[f] = (mhd_base != nullptr && gd.mag_size[f] > 0)
                           ? (mhd_base + g->GetMHDFieldOffset(f))
                           : nullptr;
      gd.old_mag_slab[f] = (old_mhd_base != nullptr && gd.mag_size[f] > 0)
                               ? (old_mhd_base + g->GetOldMHDFieldOffset(f))
                               : nullptr;
      gd.elec_slab[f] = (mhd_base != nullptr && gd.elec_size[f] > 0)
                            ? (mhd_base + g->GetMHDFieldOffset(3 + f))
                            : nullptr;
    }
    const int eff_g_ct = (gd.eff_nghost > 0) ? gd.eff_nghost : sp.nghost;
    gd.ct_emf_pad = (sp.ct_method == CT_FourthOrder && sp.fallback == 0 && eff_g_ct >= 3) ? 2 : 1;
    // Compute padded face-EMF dimensions covering transverse halo edges.
    for (int ax = 0; ax < 3; ++ax) {
      if (ax >= gd.rank) {
        gd.ct_emf_dims[ax][0] = 0;
        gd.ct_emf_dims[ax][1] = 0;
        gd.ct_emf_dims[ax][2] = 0;
        gd.ct_emf_size[ax] = 0;
        continue;
      }
      int sz = 1;
      for (int d = 0; d < 3; ++d) {
        const int dim_len = (d == ax) ? (gd.active[d] + 1)
                                      : ((d < gd.rank) ? (gd.active[d] + 2 * gd.ct_emf_pad) : 1);
        gd.ct_emf_dims[ax][d] = dim_len;
        sz *= dim_len;
      }
      gd.ct_emf_size[ax] = sz;
    }
    // Precompute expansion factors across the SSP-RK stage for half-comoving CT.
    if (ComovingCoordinates) {
      const FLOAT tN = g->ReturnTime();
      const FLOAT tNp1 = tN + gd.dt;
      const FLOAT tMid = tN + FLOAT(0.5) * gd.dt;
      FLOAT aN = FLOAT(1.0), aNp1 = FLOAT(1.0), aMid = FLOAT(1.0);
      FLOAT dadtN = FLOAT(0.0), dadtNp1 = FLOAT(0.0), dadtMid = FLOAT(0.0);
      if (CosmologyComputeExpansionFactor(tN, &aN, &dadtN) == FAIL ||
          CosmologyComputeExpansionFactor(tNp1, &aNp1, &dadtNp1) == FAIL ||
          CosmologyComputeExpansionFactor(tMid, &aMid, &dadtMid) == FAIL) {
        ENZO_FAIL("SolveRK2_Batch: Error in CT CosmologyComputeExpansionFactor.\n");
      }
      if (sp.time_stepping == 4) {
        const FLOAT cur_when =
            (sp.fallback > 0) ? FLOAT(0.0) : enzo::rk::rk_stage_weights(4, sp.stage).when;
        const FLOAT next_when = enzo::rk::rk_stage_next_when(4, sp.stage);
        FLOAT aCur = aN, dadtCur = dadtN, aNext = aNp1, dummy = FLOAT(0.0);
        if (CosmologyComputeExpansionFactor(tN + cur_when * gd.dt, &aCur, &dadtCur) == FAIL ||
            CosmologyComputeExpansionFactor(tN + next_when * gd.dt, &aNext, &dummy) == FAIL) {
          ENZO_FAIL("SolveRK2_Batch: Error in RK4 CT CosmologyComputeExpansionFactor.\n");
        }
        gd.a_n = aN;
        gd.a_cur = aCur;
        gd.a_stage = aCur;
        gd.dadt_stage = dadtCur;
        gd.a_next = aNext;
      } else {
        // RK1/RK2/RK3 comoving scale factors for half-comoving CT curl updates.
        const auto sw = enzo::rk::rk_stage_weights(sp.time_stepping, sp.stage);
        FLOAT aSt = aMid;
        FLOAT dadtSt = dadtMid;
        if (sp.fallback > 0 && sp.time_stepping == 3 && sp.stage == 1) {
          aSt = aN;
          dadtSt = dadtN;
        } else if (!(sp.fallback > 0 && sp.stage == sp.final_stage)) {
          if (CosmologyComputeExpansionFactor(tN + sw.when * gd.dt, &aSt, &dadtSt) == FAIL) {
            ENZO_FAIL("SolveRK2_Batch: Error in CT stage CosmologyComputeExpansionFactor.\n");
          }
        }
        gd.a_n = aN;
        gd.a_stage = aSt;
        gd.dadt_stage = dadtSt;
        if (sp.stage == 0) {
          gd.a_cur = aN;
          gd.a_next = aNp1;
        } else if (sp.time_stepping == 3 && sp.stage == 1) {
          gd.a_cur = (sp.fallback > 0) ? aN : aNp1;
          gd.a_next = aMid;
        } else if (sp.time_stepping == 3 && sp.stage == 2) {
          gd.a_cur = aMid;
          gd.a_next = aNp1;
        } else {
          gd.a_cur = aNp1;
          gd.a_next = aNp1;
        }
      }
    } else {
      gd.a_n = FLOAT(1.0);
      gd.a_stage = FLOAT(1.0);
      gd.dadt_stage = FLOAT(0.0);
      gd.a_cur = FLOAT(1.0);
      gd.a_next = FLOAT(1.0);
    }
  }

  // Bind transient SSP-RK(5,4) low-storage accumulator slabs across stages 2..4.
  // Skip on final-stage fallback because rk_fallback_stage_weights(4, 4) does not read u_acc.
  if (sp.time_stepping == 4 && sp.stage >= 2 && !(sp.fallback > 0 && sp.stage == sp.final_stage)) {
    const std::size_t u_acc_elems =
        static_cast<std::size_t>(sp.eq.ntotal) * static_cast<std::size_t>(gd.active_size);
    const int b_acc_elems[3] = {is_mhd_ct ? gd.mag_size[0] : 0, is_mhd_ct ? gd.mag_size[1] : 0,
                                is_mhd_ct ? gd.mag_size[2] : 0};
    g->AllocateRk4Accumulator(u_acc_elems, is_mhd_ct ? b_acc_elems : nullptr, on_device);
    gd.u_acc_slab = g->GetRk4UAccSlab();
    for (int f = 0; f < 3; ++f) {
      gd.b_acc_slab[f] = is_mhd_ct ? g->GetRk4BAccSlab(f) : nullptr;
    }
  }

  // Bind transient RK dense-output endpoint-slope slabs when AMRHighOrderTimeInterp == 1.
  if (sp.record_dense_output != 0) {
    if (sp.stage == 0) {
      g->AllocateDenseOutputSlopes(on_device, /*zero_init=*/true);
    } else if (g->HasValidDenseOutputSlopes()) {
      if (on_device) {
        g->EnsureDenseOutputSlopesOnDevice();
      } else {
        g->EnsureDenseOutputSlopesOnHost();
      }
    }
    if (g->HasValidDenseOutputSlopes()) {
      gd.dense_s0_slab =
          on_device ? g->GetDeviceDenseOutputSlope0() : g->GetDenseOutputSlope0Host();
      gd.dense_s1_slab =
          on_device ? g->GetDeviceDenseOutputSlope1() : g->GetDenseOutputSlope1Host();
      gd.dense_stride = static_cast<std::size_t>(g->GetDenseOutputSlopeStride());
    }
    if (is_mhd_ct && g->HasValidDenseMagSlopes()) {
      for (int f = 0; f < 3; ++f) {
        gd.dense_mag_s0_slab[f] =
            on_device ? g->GetDeviceDenseMagSlope0(f) : g->GetDenseMagSlope0Host(f);
        gd.dense_mag_s1_slab[f] =
            on_device ? g->GetDeviceDenseMagSlope1(f) : g->GetDenseMagSlope1Host(f);
      }
    }
  }

  // Step 4: Prepare per-axis Monte Carlo tracer mass-flux buffers; zero on stage 0/fallback.
  if (enzo::mctp::RankMCTracerStore::instance().is_active()) {
    const bool zero_mctp = (sp.stage == 0 || sp.fallback != 0);
    for (int d = 0; d < gd.rank; ++d) {
      gd.mctp_mass_flux[d] =
          on_device ? enzo::mctp::RankMCTracerStore::instance().prepare_grid_mass_flux_device(
                          g, d, zero_mctp)
                    : enzo::mctp::RankMCTracerStore::instance().prepare_grid_mass_flux_host(
                          g, d, zero_mctp);
    }
  }

  // Step 5: Pack subgrid flux face descriptors (matches Grid_SaveSubgridFluxes.C exactly).
  if (FluxCorrection && nsub > 0 && sflux != nullptr) {
    for (int axis = 0; axis < gd.rank; ++axis) {
      gd.subface_offset[axis] = static_cast<int>(subfaces_out[axis].size());
      const Real dtdx = static_cast<Real>(gd.dt / (gd.a * gd.cell_width[axis]));
      int cnt = 0;
      for (int s = 0; s < nsub; ++s) {
        fluxes *sf = sflux[s];
        if (sf == nullptr) {
          continue;
        }
        RkSubgridFaceDesc fd{};
        fd.grid_idx = grid_desc_idx;
        fd.axis = axis;
        fd.nbf = gd.nbf;
        fd.dtdx = dtdx;
        for (int d = 0; d < 3; ++d) {
          fd.start[d] = 0;
          fd.end[d] = 0;
          fd.fdim[d] = 1;
        }
        // Convert global subgrid bounds to local flux offsets and compute right-face delta.
        for (int d = 0; d < gd.rank; ++d) {
          const std::int64_t g_off =
              enzo::nint<std::int64_t>((gd.left_edge[d] - DomainLeftEdge[d]) / gd.cell_width[d]);
          fd.start[d] = static_cast<int>(sf->LeftFluxStartGlobalIndex[axis][d] - g_off);
          fd.end[d] = static_cast<int>(sf->LeftFluxEndGlobalIndex[axis][d] - g_off);
          fd.end[axis] = fd.start[axis];
        }
        fd.face_size = 1;
        for (int d = 0; d < 3; ++d) {
          fd.fdim[d] = fd.end[d] - fd.start[d] + 1;
          fd.face_size *= fd.fdim[d];
        }
        const int right_axis_delta = static_cast<int>(sf->RightFluxStartGlobalIndex[axis][axis] -
                                                      sf->LeftFluxStartGlobalIndex[axis][axis] + 1);
        int r_off = right_axis_delta;
        for (int d = 0; d < axis; ++d) {
          r_off *= gd.flux_dims[d];
        }
        fd.right_flux_offset = r_off;
        fd.right_axis_idx = fd.start[axis] + right_axis_delta;
        // Bind lazy device slab offset or host Left/RightFluxes base pointer for this axis.
        if (on_device) {
          RequireFluxesOnDevice(sf, gd.rank, gd.nbf, enzo::target::AccessMode::kReadWrite);
          fd.left_base = (sf->FluxDeviceSlab != nullptr)
                             ? (sf->FluxDeviceSlab + FluxFieldOffset(sf, axis, 0, false))
                             : nullptr;
          fd.right_base = (sf->FluxDeviceSlab != nullptr)
                              ? (sf->FluxDeviceSlab + FluxFieldOffset(sf, axis, 0, true))
                              : nullptr;
        } else {
          RequireFluxesOnHost(sf, enzo::target::AccessMode::kReadWrite);
          fd.left_base = sf->LeftFluxes[0][axis];
          fd.right_base = sf->RightFluxes[0][axis];
        }
        if (fd.left_base != nullptr && fd.right_base != nullptr) {
          subfaces_out[axis].push_back(fd);
          ++cnt;
        }
      }
      gd.subface_count[axis] = cnt;
    }
  }
  return true;
}

ENZO_BEGIN_DECLARE_TARGET

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
inline int find_segment_rk(const std::size_t *offs, int nseg, std::size_t idx) noexcept {
  return static_cast<int>(
      enzo::batch::upper_bound_segment(offs, static_cast<std::size_t>(nseg), idx));
}

// Returns true if 0-based active cell (ai, aj, ak) lies at least `stencil_r` cells inside
// every active grid face (eligible for async kInteriorOnly overlap execution).
inline bool is_interior_cell_rk(const RkGridDesc &gd, int ai, int aj, int ak,
                                int stencil_r) noexcept {
  const int c[3] = {ai, aj, ak};
  for (int d = 0; d < gd.rank; ++d) {
    if (gd.active[d] <= 2 * stencil_r || c[d] < stencil_r || c[d] >= gd.active[d] - stencil_r) {
      return false;
    }
  }
  return true;
}

// Returns true if face `(axis, f_idx, t1, t2)` borders at least one active cell inset by
// `stencil_r` along all active axes. `f_idx` is 0-based active face index; `t1`/`t2` are
// padded transverse cell indices. Used to filter the async kInteriorOnly face pass.
inline bool is_face_for_interior_cells(const RkGridDesc &gd, int axis, int f_idx, int t1, int t2,
                                       int stencil_r) noexcept {
  const int n_act = gd.active[axis];
  if (n_act <= 2 * stencil_r || f_idx < stencil_r || f_idx > n_act - stencil_r) {
    return false;
  }
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  if (t1_a < gd.rank && gd.active[t1_a] > 1) {
    const int o1 = t1 - gd.start[t1_a];
    if (gd.active[t1_a] <= 2 * stencil_r || o1 < stencil_r || o1 >= gd.active[t1_a] - stencil_r) {
      return false;
    }
  }
  if (t2_a < gd.rank && gd.active[t2_a] > 1) {
    const int o2 = t2 - gd.start[t2_a];
    if (gd.active[t2_a] <= 2 * stencil_r || o2 < stencil_r || o2 >= gd.active[t2_a] - stencil_r) {
      return false;
    }
  }
  return true;
}

/* True if face `f_idx` is strictly interior to the cell-level interior region
   so no boundary cell reads it (seam faces f_idx == stencil_r or n_act - stencil_r
   are recomputed in kBoundaryAndUpdate, or all faces if subgrid fluxes exist). */
inline bool is_face_strictly_interior_only(const RkGridDesc &gd, int axis, int f_idx, int t1,
                                           int t2, int stencil_r) noexcept {
  const int n_act = gd.active[axis];
  if (n_act <= 2 * stencil_r || f_idx <= stencil_r || f_idx >= n_act - stencil_r) {
    return false;
  }
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  if (t1_a < gd.rank && gd.active[t1_a] > 1) {
    const int o1 = t1 - gd.start[t1_a];
    if (gd.active[t1_a] <= 2 * stencil_r || o1 < stencil_r || o1 >= gd.active[t1_a] - stencil_r) {
      return false;
    }
  }
  if (t2_a < gd.rank && gd.active[t2_a] > 1) {
    const int o2 = t2 - gd.start[t2_a];
    if (gd.active[t2_a] <= 2 * stencil_r || o2 < stencil_r || o2 >= gd.active[t2_a] - stencil_r) {
      return false;
    }
  }
  return true;
}
#endif

// ENZO_NOINLINE wrapper keeping species-flux register live ranges out of GPU face kernels
// so NVPTX SROA stays spill-free in compute_one_rk_face(_fast).
ENZO_NOINLINE inline void eval_interface_species_flux_outofline(const RkGridDesc &gd, int base_i,
                                                                int base_j, int base_k, int axis,
                                                                int f_idx, const RkStageParams &sp,
                                                                Real flux_dens, Real *flux_dst,
                                                                std::size_t flux_stride,
                                                                bool force_plm = false) noexcept {
  eval_interface_species_flux(gd, base_i, base_j, base_k, axis, f_idx, sp, flux_dens, flux_dst,
                              flux_stride, force_plm);
}

// Compile-time specialized host/device RK face-flux evaluator for ideal-gas Hydro/MHD paths
// (no CR or transverse Laplacian). Writes `kBaseEq` (+ dual energy), out-of-line species/color
// fluxes, and optional CW84 Lapidus diffusion into SoA `d_flux` (code units); atomically latches
// `*d_grid_fail_slot = 1` on Riemann failure without aborting inside GPU target regions.
template <bool IsMHD, int ReconMode, int RiemannMode, bool CharProj = false>
inline void compute_one_rk_face_fast(const RkGridDesc &gd, const RkStageParams &sp, int axis,
                                     int f_idx, int t1, int t2, Real *d_flux,
                                     std::int32_t *d_grid_fail_slot) noexcept {
  const auto &eq = sp.eq;
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  int base[3] = {0, 0, 0};
  base[t1_a] = t1;
  base[t2_a] = t2;

  int fcoord[3] = {0, 0, 0};
  fcoord[axis] = f_idx;
  fcoord[t1_a] = t1 - gd.start[t1_a];
  fcoord[t2_a] = t2 - gd.start[t2_a];
  const std::size_t iflux =
      static_cast<std::size_t>(fcoord[0]) +
      static_cast<std::size_t>(gd.flux_dims[0]) *
          (static_cast<std::size_t>(fcoord[1]) +
           static_cast<std::size_t>(gd.flux_dims[1]) * static_cast<std::size_t>(fcoord[2]));

  Real core_flux[kMaxRkCoreEq] = {};
  bool force_plm = false;
  const int err = eval_interface_core_flux_fast<IsMHD, ReconMode, RiemannMode, CharProj>(
      gd, base[0], base[1], base[2], axis, f_idx, sp, core_flux, &force_plm);
  if (err != 0 && d_grid_fail_slot != nullptr) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
    *d_grid_fail_slot = 1;
  }

  // Store core fluxes, optional dual energy, passive species, and CW84 Lapidus diffusion.
  const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
  Real *dst = d_flux + gd.flux_offset + iflux;
  constexpr int kBaseEq = IsMHD ? 9 : 5;
  for (int f = 0; f < kBaseEq; ++f) {
    dst[static_cast<std::size_t>(f) * fstride] = core_flux[f];
  }
  if (eq.dual_energy) {
    dst[static_cast<std::size_t>(kBaseEq) * fstride] = core_flux[kBaseEq];
  }
  if (eq.nspecies > 0 || eq.ncolor > 0) {
    eval_interface_species_flux_outofline(gd, base[0], base[1], base[2], axis, f_idx, sp,
                                          core_flux[eq.iD], dst, fstride, force_plm);
  }
  if (sp.ppm_diffusion != 0) {
    apply_cw84_lapidus_flux_strided(gd, sp, axis, base[0], base[1], base[2], f_idx, dst, fstride);
  }
}

// General host/device RK face-flux evaluator supporting transverse WENO5/PPM5/MP5 Laplacian,
// conservative PLM, CR, non-ideal EOS, and fallback. Stores `eq.neq` core fluxes, passive
// species/colors, and optional CW84 Lapidus diffusion in SoA `d_flux` (code units); atomically
// latches `*d_grid_fail_slot = 1` on Riemann failure without aborting inside target regions.
inline void compute_one_rk_face(const RkGridDesc &gd, const RkStageParams &sp, int axis, int f_idx,
                                int t1, int t2, Real *d_flux,
                                std::int32_t *d_grid_fail_slot) noexcept {
  const auto &eq = sp.eq;
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  int base[3] = {0, 0, 0};
  base[t1_a] = t1;
  base[t2_a] = t2;

  int fcoord[3] = {0, 0, 0};
  fcoord[axis] = f_idx;
  fcoord[t1_a] = t1 - gd.start[t1_a];
  fcoord[t2_a] = t2 - gd.start[t2_a];
  const std::size_t iflux =
      static_cast<std::size_t>(fcoord[0]) +
      static_cast<std::size_t>(gd.flux_dims[0]) *
          (static_cast<std::size_t>(fcoord[1]) +
           static_cast<std::size_t>(gd.flux_dims[1]) * static_cast<std::size_t>(fcoord[2]));

  // Dispatch transverse-Laplacian path only for 2D/3D WENO5/PPM5/MP5 outside fallback mode.
  Real core_flux[kMaxRkCoreEq] = {};
  bool force_plm = false;
  const bool use_trans = (sp.fallback == 0) && (sp.use_transverse_lap != 0) && (gd.rank >= 2) &&
                         (sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5);
  const int err = use_trans
                      ? eval_interface_core_flux_transverse(gd, base[0], base[1], base[2], axis,
                                                            f_idx, sp, core_flux, &force_plm)
                      : eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_idx, sp,
                                                 core_flux, &force_plm);
  if (err != 0 && d_grid_fail_slot != nullptr) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
    *d_grid_fail_slot = 1;
  }

  // Store core fluxes, optional dual energy, passive species, and CW84 Lapidus diffusion.
  const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
  Real *dst = d_flux + gd.flux_offset + iflux;
  for (int f = 0; f < eq.neq; ++f) {
    dst[static_cast<std::size_t>(f) * fstride] = core_flux[f];
  }
  if (eq.nspecies > 0 || eq.ncolor > 0) {
    eval_interface_species_flux_outofline(gd, base[0], base[1], base[2], axis, f_idx, sp,
                                          core_flux[eq.iD], dst, fstride, force_plm);
  }
  if (sp.ppm_diffusion != 0) {
    apply_cw84_lapidus_flux_strided(gd, sp, axis, base[0], base[1], base[2], f_idx, dst, fstride);
  }
}

// Computes face-area ratios (geofacl, geofacr) and comoving CFL prefactor dt / (a * dx_axis)
// in code units. `scale_d` keeps FLOAT precision for MHD cancellation; `scale_r` is Real for
// HD. Handles Cartesian, spherical HD (coordinate == 1), and cylindrical MHD (coordinate == 2).
// `i`, `j` are padded cell indices; `gd.a` is evaluated at t + 0.5*dt.
inline void compute_axis_geo_factors(const RkGridDesc &gd, const RkStageParams &sp, int axis, int i,
                                     int j, Real &geofacl, Real &geofacr, FLOAT &scale_d,
                                     Real &scale_r) noexcept {
  const auto &eq = sp.eq;
  const FLOAT dtdx_d = gd.dt / (gd.a * gd.cell_width[axis]);
  geofacl = Real(1.0);
  geofacr = Real(1.0);
  scale_d = dtdx_d;
  scale_r = static_cast<Real>(dtdx_d);

  // Spherical HD (coordinate == 1): r^2 and sin(theta) face-area scaling at padded (i, j).
  if (!eq.is_mhd && sp.coordinate == 1) {
    if (axis == 0) {
      const FLOAT xl = gd.left_edge[0] + FLOAT(i) * gd.cell_width[0];
      const FLOAT xc = xl + FLOAT(0.5) * gd.cell_width[0];
      const FLOAT xr = xl + gd.cell_width[0];
      geofacr = static_cast<Real>(xr * xr / (xc * xc));
      geofacl = static_cast<Real>(xl * xl / (xc * xc));
    } else if (axis == 1) {
      const FLOAT yl = gd.left_edge[1] + FLOAT(j) * gd.cell_width[1];
      const FLOAT yc = yl + FLOAT(0.5) * gd.cell_width[1];
      const FLOAT yr = yl + gd.cell_width[1];
      const FLOAT xc = gd.left_edge[0] + (FLOAT(i) + FLOAT(0.5)) * gd.cell_width[0];
      const FLOAT syc = std::sin(yc);
      geofacr = static_cast<Real>(std::sin(yr) / (xc * syc));
      geofacl = static_cast<Real>(std::sin(yl) / (xc * syc));
    } else {
      const FLOAT xc = gd.left_edge[0] + (FLOAT(i) + FLOAT(0.5)) * gd.cell_width[0];
      const FLOAT yc = gd.left_edge[1] + (FLOAT(j) + FLOAT(0.5)) * gd.cell_width[1];
      scale_r = static_cast<Real>(dtdx_d / (xc * std::sin(yc)));
    }
    // Cylindrical MHD (coordinate == 2): radial r ratio and azimuthal 1/r inverse cell metric.
  } else if (eq.is_mhd && sp.coordinate == 2) {
    if (axis == 0) {
      const FLOAT xl = gd.left_edge[0] + FLOAT(i) * gd.cell_width[0];
      const FLOAT xc = xl + FLOAT(0.5) * gd.cell_width[0];
      const FLOAT xr = xl + gd.cell_width[0];
      geofacr = static_cast<Real>(xr / xc);
      geofacl = static_cast<Real>(xl / xc);
    } else if (axis == 2) {
      const FLOAT xc = gd.left_edge[0] + (FLOAT(i) + FLOAT(0.5)) * gd.cell_width[0];
      scale_d = dtdx_d / xc;
    }
  }
}

// Accumulates -dt/(a*dx) * (geofacr * F_R - geofacl * F_L) from SoA `d_flux` into `d_du`
// for padded cell (i, j, k) at `active_idx`, overwriting on axis 0 and subtracting on axis > 0.
// Also accumulates sp.flux_coef-scaled MCTP mass fluxes (including the outer end[axis] face).
// MHD performs the flux difference times `scale_d` in FLOAT before narrowing to Real.
inline void accumulate_axis_divergence(const RkGridDesc &gd, const RkStageParams &sp, int axis,
                                       int i, int j, int k, std::size_t active_idx,
                                       const Real *d_flux, Real *d_du) noexcept {
  const auto &eq = sp.eq;
  const int ai = i - gd.start[0];
  const int aj = j - gd.start[1];
  const int ak = k - gd.start[2];
  const int fx0 = gd.flux_dims[0];
  const int fx1 = gd.flux_dims[1];
  const std::size_t iflux = static_cast<std::size_t>(ai) +
                            static_cast<std::size_t>(fx0) *
                                (static_cast<std::size_t>(aj) +
                                 static_cast<std::size_t>(fx1) * static_cast<std::size_t>(ak));
  const std::size_t f_off =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(fx0)
                                 : static_cast<std::size_t>(fx0) * static_cast<std::size_t>(fx1));
  const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  const Real *fbase = d_flux + gd.flux_offset;
  Real *dubase = d_du + gd.du_offset + active_idx;

  Real geofacl = Real(1.0);
  Real geofacr = Real(1.0);
  FLOAT scale_d = FLOAT(0.0);
  Real scale_r = Real(0.0);
  compute_axis_geo_factors(gd, sp, axis, i, j, geofacl, geofacr, scale_d, scale_r);

  // Apply geometric flux difference from SoA d_flux into d_du (FLOAT-accurate for MHD).
  for (int f = 0; f < eq.ntotal; ++f) {
    const Real fl = fbase[static_cast<std::size_t>(f) * fstride + iflux];
    const Real fr = fbase[static_cast<std::size_t>(f) * fstride + iflux + f_off];
    const Real delta = eq.is_mhd ? static_cast<Real>((geofacr * fr - geofacl * fl) * scale_d)
                                 : ((geofacr * fr - geofacl * fl) * scale_r);
    if (axis == 0) {
      dubase[static_cast<std::size_t>(f) * du_stride] = -delta;
    } else {
      dubase[static_cast<std::size_t>(f) * du_stride] -= delta;
    }
  }
  if (sp.conservative_grav_energy != 0 && gd.pot_slab != nullptr) {
    const Real fl_d = fbase[static_cast<std::size_t>(eq.iD) * fstride + iflux];
    const Real fr_d = fbase[static_cast<std::size_t>(eq.iD) * fstride + iflux + f_off];
    dubase[static_cast<std::size_t>(eq.iEtot) * du_stride] += eval_potential_grav_work_axis(
        gd, sp, axis, i, j, k, geofacl, geofacr, scale_d, scale_r, fl_d, fr_d);
  }

  // Accumulate density flux into MCTP face buffer; add upper end[axis] face on last cell.
  if (gd.mctp_mass_flux[axis] != nullptr) {
    Real *mf = gd.mctp_mass_flux[axis];
    const Real fl_d = fbase[static_cast<std::size_t>(eq.iD) * fstride + iflux];
    const Real df_l = sp.flux_coef * (eq.is_mhd ? static_cast<Real>((geofacl * fl_d) * scale_d)
                                                : ((geofacl * fl_d) * scale_r));
    const std::size_t ig_l = (static_cast<std::size_t>(k) * static_cast<std::size_t>(gd.dims[1]) +
                              static_cast<std::size_t>(j)) *
                                 static_cast<std::size_t>(gd.dims[0]) +
                             static_cast<std::size_t>(i);
    mf[ig_l] += df_l;
    const int coord_axis = (axis == 0) ? i : ((axis == 1) ? j : k);
    if (coord_axis == gd.end[axis]) {
      const Real fr_d = fbase[static_cast<std::size_t>(eq.iD) * fstride + iflux + f_off];
      const Real df_r = sp.flux_coef * (eq.is_mhd ? static_cast<Real>((geofacr * fr_d) * scale_d)
                                                  : ((geofacr * fr_d) * scale_r));
      const std::size_t st_axis = (axis == 0)
                                      ? std::size_t(1)
                                      : ((axis == 1) ? static_cast<std::size_t>(gd.dims[0])
                                                     : static_cast<std::size_t>(gd.dims[0]) *
                                                           static_cast<std::size_t>(gd.dims[1]));
      mf[ig_l + st_axis] += df_r;
    }
  }
}

// Projects one flat subgrid-face element `iflux` from SoA `d_flux` into paired AMR coarse-fine
// registers `sf.left_base` / `sf.right_base` (scaled by sp.flux_coef * sf.dtdx, code units).
// Host/device safe; disjoint `iflux` indices execute without atomics across GPU threads.
inline void accumulate_subgrid_face_cell(const RkGridDesc &gd, const RkSubgridFaceDesc &sf,
                                         const RkStageParams &sp, const Real *d_flux,
                                         std::size_t iflux) noexcept {
  const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
  const Real *fbase = d_flux + gd.flux_offset;
  const Real coef_dtdx = sp.flux_coef * sf.dtdx;
  const int fx0 = gd.flux_dims[0];
  const int fx1 = gd.flux_dims[1];
  const int fd0 = sf.fdim[0];
  const int fd1 = sf.fdim[1];
  const std::size_t face_sz = static_cast<std::size_t>(sf.face_size);
  const int fk = static_cast<int>(iflux / static_cast<std::size_t>(fd0 * fd1));
  const int rem = static_cast<int>(iflux - static_cast<std::size_t>(fk) * fd0 * fd1);
  const int fj = rem / fd0;
  const int fi = rem - fj * fd0;
  const int i = sf.start[0] + fi;
  const int j = sf.start[1] + fj;
  const int k = sf.start[2] + fk;
  const std::size_t igf = static_cast<std::size_t>(i + j * fx0 + k * fx0 * fx1);
  for (int rf = 0; rf < sp.eq.ntotal; ++rf) {
    const int bf = gd.bf_map[rf];
    if (bf < 0 || bf >= sf.nbf) {
      continue;
    }
    const std::size_t dst_off = static_cast<std::size_t>(bf) * face_sz + iflux;
    sf.left_base[dst_off] += coef_dtdx * fbase[static_cast<std::size_t>(rf) * fstride + igf];
    sf.right_base[dst_off] += coef_dtdx * fbase[static_cast<std::size_t>(rf) * fstride + igf +
                                                static_cast<std::size_t>(sf.right_flux_offset)];
  }
}

inline void accumulate_subgrid_face_flux(const RkGridDesc &gd, const RkSubgridFaceDesc &sf,
                                         const RkStageParams &sp, const Real *d_flux) noexcept {
  for (std::size_t iflux = 0; iflux < static_cast<std::size_t>(sf.face_size); ++iflux) {
    accumulate_subgrid_face_cell(gd, sf, sp, d_flux, iflux);
  }
}

/* ---------- A Posteriori First-Order Flux Correction (FOFC) Helpers ---------- */
/* Clain et al. (2011) / Dumbser et al. (2014): checks provisional conservative state;
   for every face touching a troubled cell, applies conservative delta dF = F_LLF - F_HO
   directly to both neighboring cells' dU (and subgrid fluxes when present). */
inline int check_fofc_cell(const RkGridDesc &gd, std::size_t igrid, std::size_t aidx,
                           const RkStageParams &sp, const Real *dU_all) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const Real *old_slab = gd.old_baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const std::size_t ofs = gd.old_baryon_stride;
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  const Real *du_base = dU_all + gd.du_offset + aidx;

  const int f_d = gd.bf_map[eq.iden];
  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_te = gd.bf_map[eq.ietot];
  const int f_ge = eq.dual_energy ? gd.bf_map[eq.ieint] : -1;

  // Load old (t^n) and current stage primitive states at padded cell `igrid`.
  const Real rho_o = old_slab[static_cast<std::size_t>(f_d) * ofs + igrid];
  const Real vx_o = old_slab[static_cast<std::size_t>(f_v1) * ofs + igrid];
  const Real vy_o = (f_v2 >= 0) ? old_slab[static_cast<std::size_t>(f_v2) * ofs + igrid] : Real(0);
  const Real vz_o = (f_v3 >= 0) ? old_slab[static_cast<std::size_t>(f_v3) * ofs + igrid] : Real(0);
  const Real te_o = old_slab[static_cast<std::size_t>(f_te) * ofs + igrid];
  const Real ge_o =
      eq.dual_energy ? old_slab[static_cast<std::size_t>(f_ge) * ofs + igrid] : Real(0);

  const Real rho = slab[static_cast<std::size_t>(f_d) * fs + igrid];
  const Real vx = slab[static_cast<std::size_t>(f_v1) * fs + igrid];
  const Real vy = (f_v2 >= 0) ? slab[static_cast<std::size_t>(f_v2) * fs + igrid] : Real(0);
  const Real vz = (f_v3 >= 0) ? slab[static_cast<std::size_t>(f_v3) * fs + igrid] : Real(0);
  const Real te = slab[static_cast<std::size_t>(f_te) * fs + igrid];
  const Real ge = eq.dual_energy ? slab[static_cast<std::size_t>(f_ge) * fs + igrid] : Real(0);

  // Form provisional conserved state U* = c1*(use_acc ? A : U_old) + u_cur_coef*U_cur + c2*dU.
  const Real c1 = sp.c1;
  const Real omc1 = sp.u_cur_coef;
  const Real c2 = sp.c2;
  const bool use_acc = (sp.use_acc_as_base != 0 && gd.u_acc_slab != nullptr);
  const Real *acc_base = use_acc ? (gd.u_acc_slab + aidx) : nullptr;

  const Real D_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iD) * du_stride] : rho_o;
  const Real S1_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iS1) * du_stride] : (rho_o * vx_o);
  const Real S2_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iS2) * du_stride] : (rho_o * vy_o);
  const Real S3_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iS3) * du_stride] : (rho_o * vz_o);
  const Real Tau_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iEtot) * du_stride] : (rho_o * te_o);
  const Real Eint_base =
      eq.dual_energy
          ? (use_acc ? acc_base[static_cast<std::size_t>(eq.iEint) * du_stride] : (rho_o * ge_o))
          : Real(0.0);

  const Real D_p =
      c1 * D_base + omc1 * rho + c2 * du_base[static_cast<std::size_t>(eq.iD) * du_stride];
  const Real S1_p =
      c1 * S1_base + omc1 * rho * vx + c2 * du_base[static_cast<std::size_t>(eq.iS1) * du_stride];
  const Real S2_p =
      c1 * S2_base + omc1 * rho * vy + c2 * du_base[static_cast<std::size_t>(eq.iS2) * du_stride];
  const Real S3_p =
      c1 * S3_base + omc1 * rho * vz + c2 * du_base[static_cast<std::size_t>(eq.iS3) * du_stride];
  const Real Tau_p = c1 * Tau_base + omc1 * rho * te +
                     c2 * du_base[static_cast<std::size_t>(eq.iEtot) * du_stride];
  const Real Eint_p = eq.dual_energy
                          ? (c1 * Eint_base + omc1 * rho * ge +
                             c2 * du_base[static_cast<std::size_t>(eq.iEint) * du_stride])
                          : Real(0.0);

  // Include MHD magnetic, Dedner Phi, and cosmic-ray provisional states before positivity test.
  Real B1_p = Real(0.0), B2_p = Real(0.0), B3_p = Real(0.0);
  Real Phi_p = Real(0.0), Ecr_p = Real(0.0);
  if (eq.is_mhd) {
    const int f_b1 = gd.bf_map[eq.iBx];
    const int f_b2 = gd.bf_map[eq.iBy];
    const int f_b3 = gd.bf_map[eq.iBz];
    if (eq.is_mhd_ct && use_acc && gd.b_acc_slab[0] != nullptr) {
      const int ax = gd.active[0];
      const int ay = gd.active[1];
      const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
      const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      const int ci = gd.start[0] + ai;
      const int cj = gd.start[1] + aj;
      const int ck = gd.start[2] + ak;
      const Real sq_ac = (sp.comoving != 0) ? static_cast<Real>(enzo::sqrt(gd.a_cur)) : Real(1.0);
      const Real inv_sq_anext =
          (sp.comoving != 0) ? static_cast<Real>(FLOAT(1.0) / enzo::sqrt(gd.a_next)) : Real(1.0);
      const Real bx_acc_c =
          Real(0.5) *
          (gd.b_acc_slab[0][ct::mag_index(gd, 0, ci, cj, ck)] +
           gd.b_acc_slab[0][ct::mag_index(gd, 0, ci + ((gd.rank >= 1) ? 1 : 0), cj, ck)]);
      const Real by_acc_c =
          Real(0.5) *
          (gd.b_acc_slab[1][ct::mag_index(gd, 1, ci, cj, ck)] +
           gd.b_acc_slab[1][ct::mag_index(gd, 1, ci, cj + ((gd.rank >= 2) ? 1 : 0), ck)]);
      const Real bz_acc_c =
          Real(0.5) *
          (gd.b_acc_slab[2][ct::mag_index(gd, 2, ci, cj, ck)] +
           gd.b_acc_slab[2][ct::mag_index(gd, 2, ci, cj, ck + ((gd.rank >= 3) ? 1 : 0))]);
      B1_p = (c1 * bx_acc_c + omc1 * sq_ac * slab[static_cast<std::size_t>(f_b1) * fs + igrid] +
              c2 * sq_ac * du_base[static_cast<std::size_t>(eq.iBx) * du_stride]) *
             inv_sq_anext;
      B2_p = (c1 * by_acc_c + omc1 * sq_ac * slab[static_cast<std::size_t>(f_b2) * fs + igrid] +
              c2 * sq_ac * du_base[static_cast<std::size_t>(eq.iBy) * du_stride]) *
             inv_sq_anext;
      B3_p = (c1 * bz_acc_c + omc1 * sq_ac * slab[static_cast<std::size_t>(f_b3) * fs + igrid] +
              c2 * sq_ac * du_base[static_cast<std::size_t>(eq.iBz) * du_stride]) *
             inv_sq_anext;
    } else {
      // Standard cell-centered MHD (MHD_RK or non-accumulator CT stage).
      const Real B1_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iBx) * du_stride]
                                   : old_slab[static_cast<std::size_t>(f_b1) * ofs + igrid];
      const Real B2_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iBy) * du_stride]
                                   : old_slab[static_cast<std::size_t>(f_b2) * ofs + igrid];
      const Real B3_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iBz) * du_stride]
                                   : old_slab[static_cast<std::size_t>(f_b3) * ofs + igrid];
      if (eq.is_mhd_ct && sp.comoving != 0) {
        // Match update_staggered_mag_field_ct_cell half-comoving sqrt(a)*B scaling.
        const Real sq_an = static_cast<Real>(enzo::sqrt(gd.a_n));
        const Real sq_ac = static_cast<Real>(enzo::sqrt(gd.a_cur));
        const Real sq_ast = static_cast<Real>(enzo::sqrt(gd.a_stage));
        const Real inv_sq_anext = static_cast<Real>(FLOAT(1.0) / enzo::sqrt(gd.a_next));
        B1_p = (c1 * sq_an * B1_base +
                omc1 * sq_ac * slab[static_cast<std::size_t>(f_b1) * fs + igrid] +
                c2 * sq_ast * du_base[static_cast<std::size_t>(eq.iBx) * du_stride]) *
               inv_sq_anext;
        B2_p = (c1 * sq_an * B2_base +
                omc1 * sq_ac * slab[static_cast<std::size_t>(f_b2) * fs + igrid] +
                c2 * sq_ast * du_base[static_cast<std::size_t>(eq.iBy) * du_stride]) *
               inv_sq_anext;
        B3_p = (c1 * sq_an * B3_base +
                omc1 * sq_ac * slab[static_cast<std::size_t>(f_b3) * fs + igrid] +
                c2 * sq_ast * du_base[static_cast<std::size_t>(eq.iBz) * du_stride]) *
               inv_sq_anext;
      } else {
        B1_p = c1 * B1_base + omc1 * slab[static_cast<std::size_t>(f_b1) * fs + igrid] +
               c2 * du_base[static_cast<std::size_t>(eq.iBx) * du_stride];
        B2_p = c1 * B2_base + omc1 * slab[static_cast<std::size_t>(f_b2) * fs + igrid] +
               c2 * du_base[static_cast<std::size_t>(eq.iBy) * du_stride];
        B3_p = c1 * B3_base + omc1 * slab[static_cast<std::size_t>(f_b3) * fs + igrid] +
               c2 * du_base[static_cast<std::size_t>(eq.iBz) * du_stride];
      }
    }
    if (!eq.is_mhd_ct) {
      const int f_phi = gd.bf_map[eq.iPhi];
      const Real Phi_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iPhi) * du_stride]
                                    : old_slab[static_cast<std::size_t>(f_phi) * ofs + igrid];
      Phi_p = c1 * Phi_base + omc1 * slab[static_cast<std::size_t>(f_phi) * fs + igrid] +
              c2 * du_base[static_cast<std::size_t>(eq.iPhi) * du_stride];
    }
    if (eq.cr_model) {
      const int f_cr = gd.bf_map[eq.iCR];
      const Real Ecr_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iCR) * du_stride]
                                    : old_slab[static_cast<std::size_t>(f_cr) * ofs + igrid];
      Ecr_p = c1 * Ecr_base + omc1 * slab[static_cast<std::size_t>(f_cr) * fs + igrid] +
              c2 * du_base[static_cast<std::size_t>(eq.iCR) * du_stride];
    }
  }
  if (hp::is_provisional_state_troubled(
          D_p, S1_p, S2_p, S3_p, Tau_p, B1_p, B2_p, B3_p, Phi_p, Ecr_p, eq.is_mhd, eq.cr_model,
          eq.dual_energy, sp.eos_p.eos_type, Eint_p, sp.small_rho, sp.p_floor, sp.gamma)) {
    return 1;
  }
  // Optional species/color FOFC: flag negative (< 0.0 strict) or non-finite provisional values.
  if (sp.use_species_fofc != 0) {
    for (int f = eq.neq; f < eq.ntotal; ++f) {
      const int bf = gd.bf_map[f];
      if (bf < 0) {
        continue;
      }
      const Real val_base = use_acc ? acc_base[static_cast<std::size_t>(f) * du_stride]
                                    : old_slab[static_cast<std::size_t>(bf) * ofs + igrid];
      const Real val_p = c1 * val_base + omc1 * slab[static_cast<std::size_t>(bf) * fs + igrid] +
                         c2 * du_base[static_cast<std::size_t>(f) * du_stride];
      if (!enzo::is_finite_bits(val_p) || val_p < Real(0.0)) {
        return 1;
      }
    }
  }
  return 0;
}

// Builds the first-order LLF fallback stage descriptor shared by CPU and GPU FOFC passes.
inline RkStageParams make_fofc_low_order_params(const RkStageParams &sp) noexcept {
  RkStageParams sp_lo = sp;
  sp_lo.fallback = 1;
  sp_lo.recon = ZERO;
  sp_lo.riemann = LLF;
  sp_lo.use_transverse_lap = 0;
  sp_lo.use_char_proj = 0;
  sp_lo.ppm_diffusion = 0;
  sp_lo.cell_shock_fallback = 0;
  sp_lo.low_mach_fix = 0;
  sp_lo.carbuncle_fix = 0;
  sp_lo.well_balanced_gravity = 0;
  sp_lo.use_species_fofc = 0;
  return sp_lo;
}

// Applies a posteriori First-Order Flux Correction (FOFC) at one face touching a troubled
// cell by replacing the high-order flux F_HO with first-order LLF flux F_LLF in place.
//
// Governing update (Clain et al. 2011; Dumbser et al. 2014): computes dF = F_LLF - F_HO and
// applies -geofacr*dt/(a*dx)*dF to the left cell and +geofacl*dt/(a*dx)*dF to the right cell,
// keeping conservation exact across cells, MCTP face mass fluxes, and AMR flux registers.
//
// Algorithm steps:
//   Step 1: Evaluate F_HO, F_LLF, renormalized species fluxes, and optional Lapidus term.
//   Step 2: Atomically add core + species delta dF to left (f_idx - 1) and right (f_idx) cells.
//   Step 3: Update Monte Carlo tracer face mass flux if MCTP is active.
//   Step 4: Update overlapping AMR coarse-fine subgrid flux registers atomically.
//   Step 5: Stream non-renormalized passive colors one scalar register at a time.
//
// GPU/OpenMP invariants: core + primordial species use a fixed kMaxCorePlusSpecies stack
// array (0 B extra local memory from MAX_NUMBER_OF_BARYON_FIELDS); shared cells and subfaces
// use `#pragma omp atomic update` for race-free concurrent face corrections.
inline void apply_fofc_face_delta(const RkGridDesc &gd, const RkStageParams &sp,
                                  const RkStageParams &sp_lo, int axis, int f_idx, int t1, int t2,
                                  Real *dU_all, const RkSubgridFaceDesc *axis_subfaces) noexcept {
  const auto &eq = sp.eq;
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  int base[3] = {0, 0, 0};
  base[t1_a] = t1;
  base[t2_a] = t2;

  /* Fixed compile-time buffer sized strictly to core equations (<= 12) + primordial
     renormalized MultiSpecies (<= 11), keeping GPU local/stack memory at 0 B regardless of
     MAX_NUMBER_OF_BARYON_FIELDS; non-renormalized passive colours stream 1 scalar at a time. */
  const int n_core_sp = eq.neq + eq.nspecies;
  Real flx_hi[kMaxCorePlusSpecies] = {};
  Real flx_lo[kMaxCorePlusSpecies] = {};
  // Step 1: Evaluate F_HO (with optional transverse stencil) and first-order F_LLF.
  bool force_plm_hi = false;
  const bool use_trans = (sp.fallback == 0) && (sp.use_transverse_lap != 0) && (gd.rank >= 2) &&
                         (sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5);
  if (use_trans) {
    eval_interface_core_flux_transverse(gd, base[0], base[1], base[2], axis, f_idx, sp, flx_hi,
                                        &force_plm_hi);
  } else {
    eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_idx, sp, flx_hi, &force_plm_hi);
  }
  eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_idx, sp_lo, flx_lo);

  RkStageParams sp_cs = sp;
  sp_cs.eq.ncolor = 0;
  sp_cs.eq.ntotal = n_core_sp;
  RkStageParams sp_lo_cs = sp_lo;
  sp_lo_cs.eq.ncolor = 0;
  sp_lo_cs.eq.ntotal = n_core_sp;

  if (eq.nspecies > 0) {
    eval_interface_species_flux(gd, base[0], base[1], base[2], axis, f_idx, sp_cs, flx_hi[eq.iD],
                                flx_hi, 1, force_plm_hi);
    eval_interface_species_flux(gd, base[0], base[1], base[2], axis, f_idx, sp_lo_cs, flx_lo[eq.iD],
                                flx_lo, 1);
  }
  // Save pre-Lapidus density flux for passive-color advection and compute CW84 diffusion coeff.
  const Real fd_hi_pre = flx_hi[eq.iD];
  std::size_t lap_ig_l = 0, lap_ig_r = 0;
  Real lap_diffc = Real(0.0);
  if (sp.ppm_diffusion != 0) {
    apply_cw84_lapidus_flux_strided(gd, sp_cs, axis, base[0], base[1], base[2], f_idx, flx_hi, 1);
    if (eq.ncolor > 0) {
      lap_diffc = compute_cw84_lapidus_diffc(gd, sp, axis, base[0], base[1], base[2], f_idx,
                                             lap_ig_l, lap_ig_r);
    }
  }
  Real df_cs[kMaxCorePlusSpecies] = {};
  for (int f = 0; f < n_core_sp; ++f) {
    df_cs[f] = flx_lo[f] - flx_hi[f];
  }

  // Step 2: Apply core + species delta dF atomically to left/right adjacent active cells.
  const int act_x = gd.active[0];
  const int act_y = gd.active[1];
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);

  Real sc_l = Real(0.0);
  Real *dubase_l = nullptr;
  /* Left adjacent cell (axis coord = f_idx - 1; face f_idx is its RIGHT face -> geofacr). */
  if (f_idx > 0) {
    int c[3] = {0, 0, 0};
    c[axis] = f_idx - 1;
    c[t1_a] = t1 - gd.start[t1_a];
    c[t2_a] = t2 - gd.start[t2_a];
    Real gl = Real(1.0), gr = Real(1.0), sr = Real(0.0);
    FLOAT sd = FLOAT(0.0);
    compute_axis_geo_factors(gd, sp, axis, gd.start[0] + c[0], gd.start[1] + c[1], gl, gr, sd, sr);
    sc_l = eq.is_mhd ? static_cast<Real>(gr * sd) : (gr * sr);
    const std::size_t aidx = static_cast<std::size_t>(c[0] + act_x * (c[1] + act_y * c[2]));
    dubase_l = dU_all + gd.du_offset + aidx;
    for (int f = 0; f < n_core_sp; ++f) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase_l[static_cast<std::size_t>(f) * du_stride] -= sc_l * df_cs[f];
    }
  }
  Real sc_r = Real(0.0);
  Real *dubase_r = nullptr;
  /* Right adjacent cell (axis coord = f_idx; face f_idx is its LEFT face -> geofacl). */
  if (f_idx < gd.active[axis]) {
    int c[3] = {0, 0, 0};
    c[axis] = f_idx;
    c[t1_a] = t1 - gd.start[t1_a];
    c[t2_a] = t2 - gd.start[t2_a];
    Real gl = Real(1.0), gr = Real(1.0), sr = Real(0.0);
    FLOAT sd = FLOAT(0.0);
    compute_axis_geo_factors(gd, sp, axis, gd.start[0] + c[0], gd.start[1] + c[1], gl, gr, sd, sr);
    sc_r = eq.is_mhd ? static_cast<Real>(gl * sd) : (gl * sr);
    const std::size_t aidx = static_cast<std::size_t>(c[0] + act_x * (c[1] + act_y * c[2]));
    dubase_r = dU_all + gd.du_offset + aidx;
    for (int f = 0; f < n_core_sp; ++f) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase_r[static_cast<std::size_t>(f) * du_stride] += sc_r * df_cs[f];
    }
  }
  // Keep conservative gravitational energy work consistent with the FOFC mass-flux delta.
  if (sp.conservative_grav_energy != 0 && gd.pot_slab != nullptr &&
      (dubase_l != nullptr || dubase_r != nullptr)) {
    int lc_pad[3] = {0, 0, 0};
    lc_pad[axis] = gd.start[axis] + f_idx - 1;
    lc_pad[t1_a] = t1;
    lc_pad[t2_a] = t2;
    int rc_pad[3] = {lc_pad[0], lc_pad[1], lc_pad[2]};
    rc_pad[axis] = gd.start[axis] + f_idx;
    const Real dphi = load_bar_potential(gd, rc_pad[0], rc_pad[1], rc_pad[2]) -
                      load_bar_potential(gd, lc_pad[0], lc_pad[1], lc_pad[2]);
    const Real half_dphi_df = Real(0.5) * dphi * df_cs[eq.iD];
    if (dubase_l != nullptr) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase_l[static_cast<std::size_t>(eq.iEtot) * du_stride] -= sc_l * half_dphi_df;
    }
    if (dubase_r != nullptr) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase_r[static_cast<std::size_t>(eq.iEtot) * du_stride] -= sc_r * half_dphi_df;
    }
  }
  // Step 3: Keep Monte Carlo tracer face mass fluxes consistent with FOFC density flux.
  if (gd.mctp_mass_flux[axis] != nullptr) {
    int fc_pad[3] = {0, 0, 0};
    fc_pad[axis] = gd.start[axis] + f_idx;
    fc_pad[t1_a] = t1;
    fc_pad[t2_a] = t2;
    const std::size_t ig_face =
        (static_cast<std::size_t>(fc_pad[2]) * static_cast<std::size_t>(gd.dims[1]) +
         static_cast<std::size_t>(fc_pad[1])) *
            static_cast<std::size_t>(gd.dims[0]) +
        static_cast<std::size_t>(fc_pad[0]);
    Real f_scale = Real(0.0);
    if (f_idx < gd.active[axis]) {
      Real gl = Real(1.0), gr = Real(1.0), sr = Real(0.0);
      FLOAT sd = FLOAT(0.0);
      compute_axis_geo_factors(gd, sp, axis, fc_pad[0], fc_pad[1], gl, gr, sd, sr);
      f_scale = eq.is_mhd ? static_cast<Real>(gl * sd) : (gl * sr);
    } else {
      int lc_pad[3] = {fc_pad[0], fc_pad[1], fc_pad[2]};
      lc_pad[axis] = gd.end[axis];
      Real gl = Real(1.0), gr = Real(1.0), sr = Real(0.0);
      FLOAT sd = FLOAT(0.0);
      compute_axis_geo_factors(gd, sp, axis, lc_pad[0], lc_pad[1], gl, gr, sd, sr);
      f_scale = eq.is_mhd ? static_cast<Real>(gr * sd) : (gr * sr);
    }
    const Real dmf = sp.flux_coef * f_scale * df_cs[eq.iD];
#ifdef _OPENMP
#pragma omp atomic update
#endif
    gd.mctp_mass_flux[axis][ig_face] += dmf;
  }

  // Step 4: Keep AMR subgrid flux registers consistent with the FOFC-corrected face flux.
  const bool do_subface =
      (sp.flux_correction != 0 && axis_subfaces != nullptr && gd.subface_count[axis] > 0);
  int fc[3] = {0, 0, 0};
  if (do_subface) {
    fc[axis] = f_idx;
    fc[t1_a] = t1 - gd.start[t1_a];
    fc[t2_a] = t2 - gd.start[t2_a];
    const int nsf = gd.subface_count[axis];
    const RkSubgridFaceDesc *slist = axis_subfaces + gd.subface_offset[axis];
    for (int s = 0; s < nsf; ++s) {
      const RkSubgridFaceDesc &sf = slist[s];
      const bool match_left = (f_idx == sf.start[axis]);
      const bool match_right = (f_idx == sf.right_axis_idx);
      if (!match_left && !match_right) {
        continue;
      }
      if (fc[t1_a] < sf.start[t1_a] || fc[t1_a] > sf.end[t1_a] || fc[t2_a] < sf.start[t2_a] ||
          fc[t2_a] > sf.end[t2_a]) {
        continue;
      }
      // Map matching grid face into subface register index and atomically apply dF delta.
      int lo[3] = {fc[0] - sf.start[0], fc[1] - sf.start[1], fc[2] - sf.start[2]};
      lo[axis] = 0;
      const std::size_t iflux =
          static_cast<std::size_t>(lo[2] * sf.fdim[1] * sf.fdim[0] + lo[1] * sf.fdim[0] + lo[0]);
      const std::size_t face_sz = static_cast<std::size_t>(sf.face_size);
      const Real coef_dtdx = sp.flux_coef * sf.dtdx;
      for (int rf = 0; rf < n_core_sp; ++rf) {
        const int bf = gd.bf_map[rf];
        if (bf < 0 || bf >= sf.nbf) {
          continue;
        }
        const std::size_t dst_off = static_cast<std::size_t>(bf) * face_sz + iflux;
        const Real dsf = coef_dtdx * df_cs[rf];
        if (match_left) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
          sf.left_base[dst_off] += dsf;
        }
        if (match_right) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
          sf.right_base[dst_off] += dsf;
        }
      }
    }
  }

  // Step 5: Stream passive colors one register at a time (zero stack arrays), reusing
  // pre-Lapidus density flux `fd_hi_pre` and updating cells plus AMR flux registers per color.
  for (int c_i = 0; c_i < eq.ncolor; ++c_i) {
    const int f = n_core_sp + c_i;
    const int bf = gd.bf_map[f];
    Real f_hi = eval_single_color_interface_flux(gd, base[0], base[1], base[2], axis, f_idx, sp,
                                                 fd_hi_pre, bf, force_plm_hi);
    if (lap_diffc > Real(0.0) && bf >= 0) {
      f_hi += lap_diffc * (load_bf(gd.baryon_slab, gd.baryon_stride, bf, lap_ig_l) -
                           load_bf(gd.baryon_slab, gd.baryon_stride, bf, lap_ig_r));
    }
    const Real f_lo = eval_single_color_interface_flux(gd, base[0], base[1], base[2], axis, f_idx,
                                                       sp_lo, flx_lo[eq.iD], bf);
    const Real df_c = f_lo - f_hi;
    if (dubase_l != nullptr) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase_l[static_cast<std::size_t>(f) * du_stride] -= sc_l * df_c;
    }
    if (dubase_r != nullptr) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase_r[static_cast<std::size_t>(f) * du_stride] += sc_r * df_c;
    }
    // Apply per-color delta dF = f_lo - f_hi to matching AMR subgrid flux registers.
    if (do_subface && bf >= 0) {
      const int nsf = gd.subface_count[axis];
      const RkSubgridFaceDesc *slist = axis_subfaces + gd.subface_offset[axis];
      for (int s = 0; s < nsf; ++s) {
        const RkSubgridFaceDesc &sf = slist[s];
        if (bf >= sf.nbf) {
          continue;
        }
        const bool match_left = (f_idx == sf.start[axis]);
        const bool match_right = (f_idx == sf.right_axis_idx);
        if (!match_left && !match_right) {
          continue;
        }
        if (fc[t1_a] < sf.start[t1_a] || fc[t1_a] > sf.end[t1_a] || fc[t2_a] < sf.start[t2_a] ||
            fc[t2_a] > sf.end[t2_a]) {
          continue;
        }
        // Compute flat subface register index and atomically add color flux correction.
        int lo[3] = {fc[0] - sf.start[0], fc[1] - sf.start[1], fc[2] - sf.start[2]};
        lo[axis] = 0;
        const std::size_t iflux =
            static_cast<std::size_t>(lo[2] * sf.fdim[1] * sf.fdim[0] + lo[1] * sf.fdim[0] + lo[0]);
        const std::size_t dst_off =
            static_cast<std::size_t>(bf) * static_cast<std::size_t>(sf.face_size) + iflux;
        const Real dsf = (sp.flux_coef * sf.dtdx) * df_c;
        if (match_left) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
          sf.left_base[dst_off] += dsf;
        }
        if (match_right) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
          sf.right_base[dst_off] += dsf;
        }
      }
    }
  }
}

// End shared host/device target helper declarations; host-only CPU rolling-row engine follows.
ENZO_END_DECLARE_TARGET

/* ---------- High-Performance Stride-1 Rolling-Row CPU Engine ---------- */
/* Shares exact reconstruction, characteristic-projection, and Riemann formulas
   with RkKernels.h / RkReconstructHP.h while keeping inner loops stride-1 along
   x for all three sweep axes (x, y, z), reconstructing each cell once, and
   eliminating 3D Flux3D scratch buffers on host. */

// Precomputes cell pressure (or specific internal energy when gamma <= 1) over flat padded
// range [idx_beg, idx_end) in code units before stride-1 X/Y/Z CPU sweeps.
//
// Physics & floors: ideal-gas hydro evaluates p = max((gamma - 1) * rho * eint, pf), using
// DualEnergyFormalism GasEnergy when enabled and subtracting 0.5*B^2/rho in non-DE MHD.
// MinimumPressureSupport contributes min_coeff * (gamma - 1) * rho^2 to `pf`; barotropic
// EOS routes through enzo::eos::eval.
//
// Algorithm steps:
//   Step 1: Bind baryon field base pointers and effective pressure floor.
//   Step 2: Run specialized branch-free ideal-gas HD loops (DE, 1D, 2D, 3D).
//   Step 3: Fall back to general path for MHD, barotropic EOS, or gamma <= 1.
//
// Threading precondition: callers pass disjoint [idx_beg, idx_end) slices inside OpenMP.
void precompute_pressure_range_cpu(const RkGridDesc &gd, const RkStageParams &sp, Real *p_slab,
                                   int idx_beg, int idx_end) noexcept {
  // Step 1: Resolve baryon field base pointers and base pressure floor in code units.
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real *rho_p = slab + static_cast<std::size_t>(gd.bf_map[eq.iden]) * fs;
  const Real *vx_p = slab + static_cast<std::size_t>(gd.bf_map[eq.ivx]) * fs;
  const Real *vy_p = (gd.bf_map[eq.ivy] >= 0)
                         ? (slab + static_cast<std::size_t>(gd.bf_map[eq.ivy]) * fs)
                         : nullptr;
  const Real *vz_p = (gd.bf_map[eq.ivz] >= 0)
                         ? (slab + static_cast<std::size_t>(gd.bf_map[eq.ivz]) * fs)
                         : nullptr;
  const Real *te_p = slab + static_cast<std::size_t>(gd.bf_map[eq.ietot]) * fs;
  const Real *ge_p = (eq.dual_energy && gd.bf_map[eq.ieint] >= 0)
                         ? (slab + static_cast<std::size_t>(gd.bf_map[eq.ieint]) * fs)
                         : nullptr;
  const Real p_fl_base = effective_p_floor(sp);

  // Step 2: Ideal-gas hydro fast path specialized by DE/rank so inner loops stay branch-free.
  if (!eq.is_mhd && sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    const Real gm1 = sp.gamma - Real(1.0);
    const Real min_c_gm1 = gd.min_coeff * gm1;
    if (eq.dual_energy && ge_p != nullptr) {
      for (int idx = idx_beg; idx < idx_end; ++idx) {
        const Real r = rho_p[idx];
        const Real pf =
            (min_c_gm1 > Real(0.0)) ? enzo::max(min_c_gm1 * r * r, p_fl_base) : p_fl_base;
        p_slab[idx] = enzo::max(gm1 * r * ge_p[idx], pf);
      }
      return;
    }
    if (vy_p == nullptr && vz_p == nullptr) {
      for (int idx = idx_beg; idx < idx_end; ++idx) {
        const Real r = rho_p[idx];
        const Real vx = vx_p[idx];
        const Real eint = te_p[idx] - Real(0.5) * vx * vx;
        const Real pf =
            (min_c_gm1 > Real(0.0)) ? enzo::max(min_c_gm1 * r * r, p_fl_base) : p_fl_base;
        p_slab[idx] = enzo::max(gm1 * r * eint, pf);
      }
      return;
    }
    // 2D/3D ideal-gas KE subtraction without DualEnergyFormalism (unit-stride AVX2).
    if (vy_p != nullptr && vz_p == nullptr) {
      for (int idx = idx_beg; idx < idx_end; ++idx) {
        const Real r = rho_p[idx];
        const Real vx = vx_p[idx];
        const Real vy = vy_p[idx];
        const Real eint = te_p[idx] - Real(0.5) * (vx * vx + vy * vy);
        const Real pf =
            (min_c_gm1 > Real(0.0)) ? enzo::max(min_c_gm1 * r * r, p_fl_base) : p_fl_base;
        p_slab[idx] = enzo::max(gm1 * r * eint, pf);
      }
      return;
    }
    if (vy_p != nullptr && vz_p != nullptr) {
      for (int idx = idx_beg; idx < idx_end; ++idx) {
        const Real r = rho_p[idx];
        const Real vx = vx_p[idx];
        const Real vy = vy_p[idx];
        const Real vz = vz_p[idx];
        const Real eint = te_p[idx] - Real(0.5) * (vx * vx + vy * vy + vz * vz);
        const Real pf =
            (min_c_gm1 > Real(0.0)) ? enzo::max(min_c_gm1 * r * r, p_fl_base) : p_fl_base;
        p_slab[idx] = enzo::max(gm1 * r * eint, pf);
      }
      return;
    }
  }

  // Step 3: General path for MHD, barotropic EOS, or isothermal gamma <= 1.
  const Real *bx_p =
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iBx]) * fs) : nullptr;
  const Real *by_p =
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iBy]) * fs) : nullptr;
  const Real *bz_p =
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iBz]) * fs) : nullptr;
  const Real gm1 = sp.gamma - Real(1.0);
  for (int idx = idx_beg; idx < idx_end; ++idx) {
    const Real r = rho_p[idx];
    const Real vx = vx_p[idx];
    const Real vy = (vy_p != nullptr) ? vy_p[idx] : Real(0.0);
    const Real vz = (vz_p != nullptr) ? vz_p[idx] : Real(0.0);
    Real eint = (eq.dual_energy && ge_p != nullptr)
                    ? ge_p[idx]
                    : (te_p[idx] - Real(0.5) * (vx * vx + vy * vy + vz * vz));
    if (eq.is_mhd && !eq.dual_energy) {
      const Real bx = bx_p[idx];
      const Real by = by_p[idx];
      const Real bz = bz_p[idx];
      eint -= Real(0.5) * (bx * bx + by * by + bz * bz) / r;
    }
    Real p_or_e = eint;
    Real pf = gd.min_coeff * r;
    if (sp.eos_p.eos_type > 0) {
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, r, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
      p_or_e = p;
      pf = enzo::max(gd.min_coeff * r * r * gm1, p_fl_base);
    } else if (sp.gamma > Real(1.0)) {
      p_or_e = gm1 * r * eint;
      pf = enzo::max(gd.min_coeff * r * r * gm1, p_fl_base);
    }
    p_slab[idx] = enzo::max(p_or_e, pf);
  }
}

// Reconstructs left/right face states (ql_out, qr_out) for one stride-1 rolling row of
// `n_cells` cells across ZERO, PLM, PPM, WENO3, WENO5, PPM5, and MP5 in code units.
//
// Physics & discretization: supports primitive reconstruction and Stone et al. (2008)
// closed-form 5-wave HD / 7+2-wave Dedner GLM-MHD characteristic projection, CW84 contact
// steepening and shock flattening, monotonicity/bound enforcement, and density/pressure
// (or specific-energy) floor clamping.
//
// Algorithm steps:
//   Step 1: Handle ZERO piecewise-constant shortcut without limiter overhead.
//   Step 2: Run primitive-space PLM/PPM/WENO3/WENO5/PPM5/MP5 and floor rho/p.
//   Step 3: Project HD transverse shear waves and PLM 3-wave characteristic slopes.
//   Step 4: Run high-order coupled 3-wave HD with hypersonic primitive pre-scan.
//   Step 5: Run Dedner MHD 7+2-wave characteristic projection and optional CR scalar.
//
// Host/OpenMP invariants: consumes thread-local unit-stride row pointers; detects absent
// transverse velocity aliasing against `zero_row`; pre-scans for cold hypersonic stencils
// (p < 1e-3 * rho * v^2) so typical rows execute branch-free AVX2 loops.
template <int Recon, bool UseChar, bool IsMHD>
void reconstruct_row_cpu(int n_cells, int nc, const Real *const pm2[kMaxRkCoreEq],
                         const Real *const pm1[kMaxRkCoreEq], const Real *const p0[kMaxRkCoreEq],
                         const Real *const pp1[kMaxRkCoreEq], const Real *const pp2[kMaxRkCoreEq],
                         const Real *flat_row, const Real *steep_row,
                         Real *const ql_out[kMaxRkCoreEq], Real *const qr_out[kMaxRkCoreEq],
                         const RkStageParams &sp, std::uint8_t *shock_cell_out = nullptr,
                         const Real *gm2 = nullptr, const Real *gm1 = nullptr,
                         const Real *g0 = nullptr, const Real *gp1 = nullptr,
                         const Real *gp2 = nullptr, Real h_phys = Real(0.0)) noexcept {
  const Real small_rho = sp.small_rho;
  const bool uses_p = prim_uses_pressure(sp);
  const Real p_floor =
      uses_p ? effective_p_floor(sp) : (sp.emin > Real(0.0) ? sp.emin : Real(1.0e-30));
  const Real theta = sp.theta_limiter;
  const bool wb_active =
      (g0 != nullptr) && (gm1 != nullptr) && (gp1 != nullptr) && (h_phys > Real(0.0)) && uses_p;
  auto load_dp3 = [&](int i, Real dp5[5], Real &peq_r, Real &peq_l) noexcept {
    const Real r5[5] = {pm1[0][i], pm1[0][i], p0[0][i], pp1[0][i], pp1[0][i]};
    const Real p5[5] = {pm1[1][i], pm1[1][i], enzo::max(p0[1][i], p_floor), pp1[1][i], pp1[1][i]};
    const Real g5[5] = {gm1[i], gm1[i], g0[i], gp1[i], gp1[i]};
    hp::build_hydrostatic_dp_stencil(r5, p5, g5, h_phys, dp5, peq_r, peq_l);
  };
  auto load_dp5 = [&](int i, Real dp5[5], Real &peq_r, Real &peq_l) noexcept {
    const Real r5[5] = {pm2[0][i], pm1[0][i], p0[0][i], pp1[0][i], pp2[0][i]};
    const Real p5[5] = {pm2[1][i], pm1[1][i], enzo::max(p0[1][i], p_floor), pp1[1][i], pp2[1][i]};
    const Real g5[5] = {gm2[i], gm1[i], g0[i], gp1[i], gp2[i]};
    hp::build_hydrostatic_dp_stencil(r5, p5, g5, h_phys, dp5, peq_r, peq_l);
  };

  // Apply cell-local primitive PLM fallback on shocked cells for Recon > PLM.
  auto apply_cell_shock_fallback = [&]() noexcept {
    if constexpr (Recon == PPM || Recon == WENO3 || Recon == WENO5 || Recon == PPM5 ||
                  Recon == MP5) {
      if (sp.cell_shock_fallback == 0) {
        if (shock_cell_out != nullptr) {
          std::memset(shock_cell_out, 0, static_cast<std::size_t>(n_cells));
        }
        return;
      }
      const Real *rm2 = pm2[0], *rm1 = pm1[0], *r0 = p0[0], *rp1 = pp1[0], *rp2 = pp2[0];
      const Real *p_m2 = pm2[1], *p_m1 = pm1[1], *p_0 = p0[1], *p_p1 = pp1[1], *p_p2 = pp2[1];
      const Real *vxm1 = pm1[2], *vxp1 = pp1[2];
      const Real thresh = sp.cell_shock_threshold;
      for (int i = 0; i < n_cells; ++i) {
        const bool shk = hp::cell_shock_plm_triggered(rm2[i], rm1[i], r0[i], rp1[i], rp2[i],
                                                      p_m2[i], p_m1[i], p_0[i], p_p1[i], p_p2[i],
                                                      vxm1[i], vxp1[i], small_rho, p_floor, thresh);
        if (shock_cell_out != nullptr) {
          shock_cell_out[i] = shk ? std::uint8_t(1) : std::uint8_t(0);
        }
        if (shk) {
          for (int f = 0; f < nc; ++f) {
            Real ql = Real(0.0), qr = Real(0.0);
            if (wb_active && f == 1) {
              Real dp5[5] = {};
              Real peq_r = Real(0.0), peq_l = Real(0.0);
              load_dp3(i, dp5, peq_r, peq_l);
              hp::plm_cell(dp5[1], Real(0.0), dp5[3], theta, ql, qr);
              ql += peq_r;
              qr += peq_l;
            } else {
              hp::plm_cell(pm1[f][i], p0[f][i], pp1[f][i], theta, ql, qr);
            }
            ql_out[f][i] = ql;
            qr_out[f][i] = qr;
          }
          // Clamp reconstructed MHD density, pressure, and optional CR energy density floors.
          ql_out[0][i] = enzo::max(ql_out[0][i], small_rho);
          qr_out[0][i] = enzo::max(qr_out[0][i], small_rho);
          ql_out[1][i] = enzo::max(ql_out[1][i], p_floor);
          qr_out[1][i] = enzo::max(qr_out[1][i], p_floor);
          if (sp.eq.cr_model && nc > 9) {
            ql_out[9][i] = enzo::max(ql_out[9][i], sp.cr_dens_floor);
            qr_out[9][i] = enzo::max(qr_out[9][i], sp.cr_dens_floor);
          }
        }
      }
    } else if (shock_cell_out != nullptr) {
      std::memset(shock_cell_out, 0, static_cast<std::size_t>(n_cells));
    }
  };

  // Step 1: First-order ZERO piecewise-constant states (no slope limiting or floors needed).
  if constexpr (Recon == ZERO) {
    for (int f = 0; f < nc; ++f) {
      const Real *src = p0[f];
      Real *ql = ql_out[f];
      Real *qr = qr_out[f];
      for (int i = 0; i < n_cells; ++i) {
        const Real v = src[i];
        ql[i] = v;
        qr[i] = v;
      }
    }
    return;
  }

  // Step 2: Primitive-space reconstruction across PLM, PPM, WENO3, WENO5, PPM5, and MP5.
  if constexpr (!UseChar) {
    if constexpr (Recon == PLM) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          hp::plm_cell(sm1[i], s0[i], sp1[i], theta, ql[i], qr[i]);
        }
      }
    } else if constexpr (Recon == PPM) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        const bool do_st = (f == 0 && steep_row != nullptr);
        for (int i = 0; i < n_cells; ++i) {
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          const Real st = do_st ? steep_row[i] : Real(0.0);
          hp::ppm_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, st, ql[i], qr[i]);
        }
      }
      // WENO3 primitive reconstruction blends reconstructed faces toward cell average by fl.
    } else if constexpr (Recon == WENO3) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          hp::weno3_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], ql[i], qr[i]);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            ql[i] = fl * s0[i] + (Real(1.0) - fl) * ql[i];
            qr[i] = fl * s0[i] + (Real(1.0) - fl) * qr[i];
          }
        }
      }
      // WENO-Z5 primitive reconstruction with optional CW84 shock flattening.
    } else if constexpr (Recon == WENO5) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          hp::wenoz5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], ql[i], qr[i]);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            ql[i] = fl * s0[i] + (Real(1.0) - fl) * ql[i];
            qr[i] = fl * s0[i] + (Real(1.0) - fl) * qr[i];
          }
        }
      }
    } else if constexpr (Recon == PPM5) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          hp::ppm5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, ql[i], qr[i]);
        }
      }
      // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
    } else if constexpr (Recon == MP5) {
      // MP5 monotonic 5th-order primitive reconstruction with optional CW84 flattening.
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          hp::mp5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, ql[i], qr[i]);
        }
      }
    }
    // Enforce density and pressure (or specific-energy) positivity floors on face states.
    if (wb_active) {
      Real *ql1 = ql_out[1], *qr1 = qr_out[1];
      for (int i = 0; i < n_cells; ++i) {
        const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
        Real dp5[5] = {};
        Real peq_r = Real(0.0), peq_l = Real(0.0);
        if constexpr (Recon == PLM) {
          load_dp3(i, dp5, peq_r, peq_l);
          Real qp = Real(0.0), qm = Real(0.0);
          hp::plm_cell(dp5[1], Real(0.0), dp5[3], theta, qp, qm);
          ql1[i] = peq_r + qp;
          qr1[i] = peq_l + qm;
        } else {
          load_dp5(i, dp5, peq_r, peq_l);
          Real qp = Real(0.0), qm = Real(0.0);
          hp::reconstruct_scalar_hp(Recon, dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], fl, qp, qm,
                                    theta, Real(0.0));
          ql1[i] = peq_r + qp;
          qr1[i] = peq_l + qm;
        }
      }
    }
    Real *ql0 = ql_out[0], *qr0 = qr_out[0];
    Real *ql1 = ql_out[1], *qr1 = qr_out[1];
    for (int i = 0; i < n_cells; ++i) {
      ql0[i] = enzo::max(ql0[i], small_rho);
      qr0[i] = enzo::max(qr0[i], small_rho);
      ql1[i] = enzo::max(ql1[i], p_floor);
      qr1[i] = enzo::max(qr1[i], p_floor);
    }
    apply_cell_shock_fallback();
    return;
  }

  // Step 3: Characteristic-projected path (Stone et al. 2008 5-wave HD / 7+2-wave MHD).
  if constexpr (!IsMHD) {
    const Real gamma = sp.gamma;
    const Real *r0 = p0[0], *p_0 = p0[1], *vx0 = p0[2], *vy0 = p0[3], *vz0 = p0[4];
    const Real *rm1 = pm1[0], *p_m1 = pm1[1], *vxm1 = pm1[2], *vym1 = pm1[3], *vzm1 = pm1[4];
    const Real *rp1 = pp1[0], *p_p1 = pp1[1], *vxp1 = pp1[2], *vyp1 = pp1[3], *vzp1 = pp1[4];
    Real *ql0 = ql_out[0], *ql1 = ql_out[1], *ql2 = ql_out[2], *ql3 = ql_out[3], *ql4 = ql_out[4];
    Real *qr0 = qr_out[0], *qr1 = qr_out[1], *qr2 = qr_out[2], *qr3 = qr_out[3], *qr4 = qr_out[4];
    const bool has_vy = (vy0 != vym1);
    const bool has_vz = (vz0 != vzm1);

    /* Transverse shear waves (w2 = vt1, w3 = vt2) are decoupled primitive scalars. */
    auto reconstruct_shear = [&](const Real *sm2, const Real *sm1, const Real *s0, const Real *sp1,
                                 const Real *sp2, bool active, Real *ql, Real *qr) noexcept {
      if (!active) {
        std::memset(ql, 0, static_cast<std::size_t>(n_cells) * sizeof(Real));
        std::memset(qr, 0, static_cast<std::size_t>(n_cells) * sizeof(Real));
        return;
      }
      if constexpr (Recon == PLM) {
        for (int i = 0; i < n_cells; ++i) {
          const Real half_dq = hp::plm_enforce_prim_monotonicity(
              sm1[i], s0[i], sp1[i],
              Real(0.5) * hp::plm_slope_limited(sm1[i], s0[i], sp1[i], theta));
          ql[i] = s0[i] + half_dq;
          qr[i] = s0[i] - half_dq;
        }
      } else if constexpr (Recon == PPM) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::ppm_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], Real(0.0), Real(0.0), qp, qm);
          hp::ppm_enforce_prim_monotonicity(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
        // WENO3/WENO5/PPM5/MP5 shear limiting with primitive-bound enforcement and flattening.
      } else if constexpr (Recon == WENO3) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::weno3_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          hp::weno_enforce_prim_bounds(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
      } else if constexpr (Recon == WENO5) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::wenoz5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          hp::weno_enforce_prim_bounds(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
      } else if constexpr (Recon == PPM5) {
        // PPM5 shear parabola clamped to primitive extrema before shock flattening.
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::ppm5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], Real(0.0), qp, qm);
          hp::ppm_enforce_prim_monotonicity(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
        // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
      } else if constexpr (Recon == MP5) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          hp::mp5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, qp, qm);
          ql[i] = qp;
          qr[i] = qm;
        }
      }
    };
    reconstruct_shear(pm2[3], vym1, vy0, vyp1, pp2[3], has_vy, ql3, qr3);
    reconstruct_shear(pm2[4], vzm1, vz0, vzp1, pp2[4], has_vz, ql4, qr4);

    // HD PLM characteristic projection for coupled acoustic (w0, w4) and entropy (w1) waves.
    if constexpr (Recon == PLM) {
      for (int i = 0; i < n_cells; ++i) {
        const Real rho = enzo::max(r0[i], small_rho);
        const Real p = enzo::max(p_0[i], p_floor);
        const Real cs2 = enzo::max(gamma * p / rho, Real(1.0e-30));
        const Real cs = enzo::sqrt(cs2);
        const Real inv_cs = Real(1.0) / cs;
        const Real inv_cs2 = inv_cs * inv_cs;
        const Real rho_over_cs = rho * inv_cs;
        const Real cs_over_rho = cs / rho;

        Real dp5[5] = {};
        Real peq_r = p, peq_l = p;
        if (wb_active) {
          load_dp3(i, dp5, peq_r, peq_l);
        }
        const Real dr_l = r0[i] - rm1[i], dr_r = rp1[i] - r0[i];
        const Real dp_l = wb_active ? -dp5[1] : (p_0[i] - p_m1[i]);
        const Real dp_r = wb_active ? dp5[3] : (p_p1[i] - p_0[i]);
        const Real du_l = vx0[i] - vxm1[i], du_r = vxp1[i] - vx0[i];

        const Real pt_l = dp_l * inv_cs2, vt_l = du_l * rho_over_cs;
        const Real pt_r = dp_r * inv_cs2, vt_r = du_r * rho_over_cs;

        const Real w0 = hp::plm_slope_limited(-Real(0.5) * (pt_l - vt_l), Real(0.0),
                                              Real(0.5) * (pt_r - vt_r), theta);
        const Real w1 = hp::plm_slope_limited(-(dr_l - pt_l), Real(0.0), dr_r - pt_r, theta);
        const Real w4 = hp::plm_slope_limited(-Real(0.5) * (pt_l + vt_l), Real(0.0),
                                              Real(0.5) * (pt_r + vt_r), theta);

        // Back-project limited wave slopes to primitive space and enforce monotonicity.
        const Real half_dr =
            hp::plm_enforce_prim_monotonicity(rm1[i], r0[i], rp1[i], Real(0.5) * (w0 + w1 + w4));
        const Real half_du = hp::plm_enforce_prim_monotonicity(vxm1[i], vx0[i], vxp1[i],
                                                               Real(0.5) * cs_over_rho * (w4 - w0));
        const Real half_dp = wb_active ? hp::plm_enforce_prim_monotonicity(
                                             dp5[1], Real(0.0), dp5[3], Real(0.5) * cs2 * (w0 + w4))
                                       : hp::plm_enforce_prim_monotonicity(
                                             p_m1[i], p, p_p1[i], Real(0.5) * cs2 * (w0 + w4));

        ql0[i] = enzo::max(r0[i] + half_dr, small_rho);
        qr0[i] = enzo::max(r0[i] - half_dr, small_rho);
        ql1[i] = enzo::max(peq_r + half_dp, p_floor);
        qr1[i] = enzo::max(peq_l - half_dp, p_floor);
        ql2[i] = vx0[i] + half_du;
        qr2[i] = vx0[i] - half_du;
      }
      return;
    }

    const Real *rm2 = pm2[0], *p_m2 = pm2[1], *vxm2 = pm2[2];
    const Real *rp2 = pp2[0], *p_p2 = pp2[1], *vxp2 = pp2[2];
    const bool has_steep_hd = (Recon == PPM && steep_row != nullptr);
    // Step 4: Pre-scan for cold hypersonic stencils (WENO3/WENO5) so normal rows stay
    // branch-free and AVX2-vectorizable across coupled 3-wave characteristic projection.
    bool row_has_hypersonic = false;
    if constexpr (Recon == WENO3 || Recon == WENO5) {
      for (int i = 0; i < n_cells; ++i) {
        const Real rho_chk = enzo::max(r0[i], small_rho);
        const Real p_chk = enzo::max(p_0[i], p_floor);
        const Real v2_c = vx0[i] * vx0[i] + vy0[i] * vy0[i] + vz0[i] * vz0[i];
        if (p_chk < Real(1.0e-3) * rho_chk * v2_c) {
          row_has_hypersonic = true;
          break;
        }
      }
    }
    auto run_coupled3 = [&](auto flat_tag, auto steep_tag, auto hyp_tag) noexcept {
      constexpr bool kHasFlat = decltype(flat_tag)::value;
      constexpr bool kHasSteep = decltype(steep_tag)::value;
      constexpr bool kCheckHyp = decltype(hyp_tag)::value;
      for (int i = 0; i < n_cells; ++i) {
        const Real rho_c = r0[i];
        const Real rho = enzo::max(rho_c, small_rho);
        const Real p_c = enzo::max(p_0[i], p_floor);
        const Real vx_c = vx0[i];
        Real qp0 = rho_c, qm0 = rho_c;
        Real qp1 = p_c, qm1 = p_c;
        Real qp2 = vx_c, qm2 = vx_c;
        Real dp5[5] = {};
        Real peq_r = p_c, peq_l = p_c;
        if (wb_active) {
          load_dp5(i, dp5, peq_r, peq_l);
        }
        bool use_prim_hypersonic = false;
        if constexpr (kCheckHyp && (Recon == WENO3 || Recon == WENO5)) {
          const Real p_st_max =
              enzo::max(enzo::max(p_m2[i], p_m1[i]), enzo::max(p_c, enzo::max(p_p1[i], p_p2[i])));
          const Real v2_c = vx_c * vx_c + vy0[i] * vy0[i] + vz0[i] * vz0[i];
          use_prim_hypersonic = (p_st_max < Real(1.0e-3) * rho * v2_c);
        }
        // Fall back to primitive WENO when stencil pressure is negligible relative to rho*v^2.
        if constexpr (kCheckHyp && (Recon == WENO3 || Recon == WENO5)) {
          if (use_prim_hypersonic) {
            if constexpr (Recon == WENO3) {
              hp::weno3_cell(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
              if (wb_active) {
                hp::weno3_cell(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp1, qm1);
              } else {
                hp::weno3_cell(p_m2[i], p_m1[i], p_c, p_p1[i], p_p2[i], qp1, qm1);
              }
              hp::weno3_cell(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
            } else if constexpr (Recon == WENO5) {
              hp::wenoz5_cell(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
              if (wb_active) {
                hp::wenoz5_cell(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp1, qm1);
              } else {
                hp::wenoz5_cell(p_m2[i], p_m1[i], p_c, p_p1[i], p_p2[i], qp1, qm1);
              }
              hp::wenoz5_cell(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
            }
          }
        }
        if (!use_prim_hypersonic) {
          // Project 5-point primitive differences into acoustic/entropy waves around cell i.
          const Real inv_rho = Real(1.0) / rho;
          const Real cs2 = enzo::max(gamma * p_c * inv_rho, Real(1.0e-30));
          const Real cs = enzo::sqrt(cs2);
          const Real inv_cs = Real(1.0) / cs;
          const Real inv_cs2 = inv_cs * inv_cs;
          const Real rho_over_cs = rho * inv_cs;
          const Real cs_over_rho = cs * inv_rho;

          const Real drm2 = rm2[i] - rho_c, drm1 = rm1[i] - rho_c;
          const Real drp1 = rp1[i] - rho_c, drp2 = rp2[i] - rho_c;
          const Real ptm2 = (wb_active ? dp5[0] : (p_m2[i] - p_c)) * inv_cs2;
          const Real ptm1 = (wb_active ? dp5[1] : (p_m1[i] - p_c)) * inv_cs2;
          const Real ptp1 = (wb_active ? dp5[3] : (p_p1[i] - p_c)) * inv_cs2;
          const Real ptp2 = (wb_active ? dp5[4] : (p_p2[i] - p_c)) * inv_cs2;
          const Real vtm2 = (vxm2[i] - vx_c) * rho_over_cs, vtm1 = (vxm1[i] - vx_c) * rho_over_cs;
          const Real vtp1 = (vxp1[i] - vx_c) * rho_over_cs, vtp2 = (vxp2[i] - vx_c) * rho_over_cs;

          const Real w0_m2 = Real(0.5) * (ptm2 - vtm2), w0_m1 = Real(0.5) * (ptm1 - vtm1);
          const Real w0_p1 = Real(0.5) * (ptp1 - vtp1), w0_p2 = Real(0.5) * (ptp2 - vtp2);
          const Real w1_m2 = drm2 - ptm2, w1_m1 = drm1 - ptm1;
          const Real w1_p1 = drp1 - ptp1, w1_p2 = drp2 - ptp2;
          const Real w4_m2 = Real(0.5) * (ptm2 + vtm2), w4_m1 = Real(0.5) * (ptm1 + vtm1);
          const Real w4_p1 = Real(0.5) * (ptp1 + vtp1), w4_p2 = Real(0.5) * (ptp2 + vtp2);

          // Reconstruct characteristic increments (w0, w1, w4) with selected high-order scheme.
          Real w0p = Real(0.0), w0m = Real(0.0);
          Real w1p = Real(0.0), w1m = Real(0.0);
          Real w4p = Real(0.0), w4m = Real(0.0);
          if constexpr (Recon == PPM) {
            hp::ppm_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), Real(0.0), w0p, w0m);
            hp::ppm_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), Real(0.0), w1p, w1m);
            hp::ppm_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), Real(0.0), w4p, w4m);
          } else if constexpr (Recon == WENO3) {
            hp::weno3_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, w0p, w0m);
            hp::weno3_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, w1p, w1m);
            hp::weno3_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, w4p, w4m);
          } else if constexpr (Recon == WENO5) {
            hp::wenoz5_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, w0p, w0m);
            hp::wenoz5_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, w1p, w1m);
            hp::wenoz5_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, w4p, w4m);
          } else if constexpr (Recon == PPM5) {
            hp::ppm5_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), w0p, w0m);
            hp::ppm5_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), w1p, w1m);
            hp::ppm5_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), w4p, w4m);
            // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
          } else if constexpr (Recon == MP5) {
            hp::mp5_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), w0p, w0m);
            hp::mp5_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), w1p, w1m);
            hp::mp5_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), w4p, w4m);
          } else {
            hp::reconstruct_scalar_hp(Recon, w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), w0p,
                                      w0m, theta, Real(0.0));
            hp::reconstruct_scalar_hp(Recon, w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), w1p,
                                      w1m, theta, Real(0.0));
            hp::reconstruct_scalar_hp(Recon, w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), w4p,
                                      w4m, theta, Real(0.0));
          }
          qp0 = rho_c + (w0p + w1p + w4p);
          qm0 = rho_c + (w0m + w1m + w4m);
          qp1 = (wb_active ? Real(0.0) : p_c) + cs2 * (w0p + w4p);
          qm1 = (wb_active ? Real(0.0) : p_c) + cs2 * (w0m + w4m);
          qp2 = vx_c + cs_over_rho * (w4p - w0p);
          qm2 = vx_c + cs_over_rho * (w4m - w0m);
        }
        // Apply CW84 contact steepening, primitive bounds/monotonicity, and shock flattening.
        if constexpr (kHasSteep) {
          const Real st =
              hp::ppm_steepen_eta(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], p_m1[i], p_p1[i], gamma);
          if (st > Real(0.0)) {
            hp::ppm_apply_contact_steepening(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], st, qp0, qm0);
          }
        }
        // Bound reconstructed primitive/dp deltas and apply optional CW84 shock flattening.
        const Real p_bnd_m2 = wb_active ? dp5[0] : p_m2[i];
        const Real p_bnd_m1 = wb_active ? dp5[1] : p_m1[i];
        const Real p_bnd_0 = wb_active ? Real(0.0) : p_c;
        const Real p_bnd_p1 = wb_active ? dp5[3] : p_p1[i];
        const Real p_bnd_p2 = wb_active ? dp5[4] : p_p2[i];
        if constexpr (Recon == WENO3 || Recon == WENO5) {
          hp::weno_enforce_prim_bounds(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
          hp::weno_enforce_prim_bounds(p_bnd_m2, p_bnd_m1, p_bnd_0, p_bnd_p1, p_bnd_p2, qp1, qm1);
          hp::weno_enforce_prim_bounds(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
          // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
        } else if constexpr (Recon == MP5) {
          hp::mp5_enforce_prim_bounds(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
          hp::mp5_enforce_prim_bounds(p_bnd_m2, p_bnd_m1, p_bnd_0, p_bnd_p1, p_bnd_p2, qp1, qm1);
          hp::mp5_enforce_prim_bounds(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
        } else {
          hp::ppm_enforce_prim_monotonicity(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
          hp::ppm_enforce_prim_monotonicity(p_bnd_m2, p_bnd_m1, p_bnd_0, p_bnd_p1, p_bnd_p2, qp1,
                                            qm1);
          hp::ppm_enforce_prim_monotonicity(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
        }
        if constexpr (kHasFlat) {
          const Real fl = flat_row[i];
          if (fl > Real(0.0)) {
            const Real omf = Real(1.0) - fl;
            qp0 = fl * rho_c + omf * qp0;
            qm0 = fl * rho_c + omf * qm0;
            qp1 = fl * p_bnd_0 + omf * qp1;
            qm1 = fl * p_bnd_0 + omf * qm1;
            qp2 = fl * vx_c + omf * qp2;
            qm2 = fl * vx_c + omf * qm2;
          }
        }
        if (wb_active) {
          qp1 += peq_r;
          qm1 += peq_l;
        }
        ql0[i] = enzo::max(qp0, small_rho);
        qr0[i] = enzo::max(qm0, small_rho);
        ql1[i] = enzo::max(qp1, p_floor);
        qr1[i] = enzo::max(qm1, p_floor);
        ql2[i] = qp2;
        qr2[i] = qm2;
      }
    };
    // Dispatch compile-time specialization over (flat, steep, hypersonic) row traits.
    auto dispatch_fs = [&](auto hyp_tag) noexcept {
      if (flat_row == nullptr) {
        if (has_steep_hd) {
          run_coupled3(std::false_type{}, std::true_type{}, hyp_tag);
        } else {
          run_coupled3(std::false_type{}, std::false_type{}, hyp_tag);
        }
      } else {
        if (has_steep_hd) {
          run_coupled3(std::true_type{}, std::true_type{}, hyp_tag);
        } else {
          run_coupled3(std::true_type{}, std::false_type{}, hyp_tag);
        }
      }
    };
    if (row_has_hypersonic) {
      dispatch_fs(std::true_type{});
    } else {
      dispatch_fs(std::false_type{});
    }
    apply_cell_shock_fallback();
    return;
  }

  // Step 5: Dedner MHD 7+2-wave characteristic projection (7 MHD + 2 GLM Bn/Phi waves).
  const Real gamma = sp.gamma;
  for (int i = 0; i < n_cells; ++i) {
    const Real rho_c = p0[0][i];
    const Real rho = enzo::max(rho_c, small_rho);
    const Real p_c = enzo::max(p0[1][i], p_floor);
    const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
    const Real st = (steep_row != nullptr) ? steep_row[i] : Real(0.0);
    const auto eig = hp::make_mhd_eigen7(rho, p_c, p0[5][i], p0[6][i], p0[7][i], gamma);
    Real dp5[5] = {};
    Real peq_r = p_c, peq_l = p_c;
    if (wb_active) {
      if constexpr (Recon == PLM) {
        load_dp3(i, dp5, peq_r, peq_l);
      } else {
        load_dp5(i, dp5, peq_r, peq_l);
      }
    }

    // Project 5-cell primitive (or hydrostatic dp) deltas onto 7 MHD + 2 GLM waves.
    const Real *src_s[5][kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      src_s[0][f] = pm2[f];
      src_s[1][f] = pm1[f];
      src_s[2][f] = p0[f];
      src_s[3][f] = pp1[f];
      src_s[4][f] = pp2[f];
    }
    Real w_st[5][7] = {};
    Real wm_st[5] = {};
    Real wp_st[5] = {};
    for (int m = 0; m < 5; ++m) {
      if (m == 2) {
        continue;
      }
      if constexpr (Recon == PLM) {
        if (m == 0 || m == 4) {
          continue;
        }
      }
      const Real dp_m = wb_active ? dp5[m] : (src_s[m][1][i] - p_c);
      const Real dW[7] = {src_s[m][0][i] - rho_c,
                          src_s[m][2][i] - p0[2][i],
                          src_s[m][3][i] - p0[3][i],
                          src_s[m][4][i] - p0[4][i],
                          dp_m,
                          src_s[m][6][i] - p0[6][i],
                          src_s[m][7][i] - p0[7][i]};
      hp::mhd_prim_to_char7(dW, eig, w_st[m]);
      hp::glm_prim_to_char2(src_s[m][5][i] - p0[5][i], src_s[m][8][i] - p0[8][i], sp.c_h, wm_st[m],
                            wp_st[m]);
    }
    // Reconstruct 7 MHD + 2 GLM wave families, then transform increments back to primitives.
    Real w_plus[7], w_minus[7];
    for (int c = 0; c < 7; ++c) {
      hp::reconstruct_scalar_hp(Recon, w_st[0][c], w_st[1][c], Real(0.0), w_st[3][c], w_st[4][c],
                                Real(0.0), w_plus[c], w_minus[c], theta, Real(0.0));
    }
    Real wm_p = Real(0.0), wm_m = Real(0.0), wp_p = Real(0.0), wp_m = Real(0.0);
    hp::reconstruct_scalar_hp(Recon, wm_st[0], wm_st[1], Real(0.0), wm_st[3], wm_st[4], Real(0.0),
                              wm_p, wm_m, theta);
    hp::reconstruct_scalar_hp(Recon, wp_st[0], wp_st[1], Real(0.0), wp_st[3], wp_st[4], Real(0.0),
                              wp_p, wp_m, theta);
    Real dWp[7], dWm[7];
    hp::mhd_char7_to_prim(w_plus, eig, dWp);
    hp::mhd_char7_to_prim(w_minus, eig, dWm);
    Real dBn_p = Real(0.0), dPhi_p = Real(0.0), dBn_m = Real(0.0), dPhi_m = Real(0.0);
    hp::glm_char2_to_prim(wm_p, wp_p, sp.c_h, dBn_p, dPhi_p);
    hp::glm_char2_to_prim(wm_m, wp_m, sp.c_h, dBn_m, dPhi_m);

    // Enforce reconstruction-specific monotonicity/bounds, floors, and optional CR scalar.
    const Real dp_all[9] = {dWp[0], dWp[4], dWp[1], dWp[2], dWp[3], dBn_p, dWp[5], dWp[6], dPhi_p};
    const Real dm_all[9] = {dWm[0], dWm[4], dWm[1], dWm[2], dWm[3], dBn_m, dWm[5], dWm[6], dPhi_m};
    if constexpr (Recon == PLM) {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          const Real hdq = hp::plm_enforce_prim_monotonicity(dp5[1], Real(0.0), dp5[3], dp_all[1]);
          ql_out[1][i] = peq_r + hdq;
          qr_out[1][i] = peq_l - hdq;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          const Real hdq = hp::plm_enforce_prim_monotonicity(pm1[f][i], q_c, pp1[f][i], dp_all[f]);
          ql_out[f][i] = q_c + hdq;
          qr_out[f][i] = q_c - hdq;
        }
      }
      // Apply WENO3/WENO5 bounds and flattening to characteristic MHD deltas.
    } else if constexpr (Recon == WENO3 || Recon == WENO5) {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          Real qp = dp_all[1];
          Real qm = dm_all[1];
          hp::weno_enforce_prim_bounds(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp, qm);
          if (fl > Real(0.0)) {
            qp *= (Real(1.0) - fl);
            qm *= (Real(1.0) - fl);
          }
          ql_out[1][i] = peq_r + qp;
          qr_out[1][i] = peq_l + qm;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          Real qp = q_c + dp_all[f];
          Real qm = q_c + dm_all[f];
          hp::weno_enforce_prim_bounds(pm2[f][i], pm1[f][i], q_c, pp1[f][i], pp2[f][i], qp, qm);
          if (fl > Real(0.0)) {
            qp = fl * q_c + (Real(1.0) - fl) * qp;
            qm = fl * q_c + (Real(1.0) - fl) * qm;
          }
          ql_out[f][i] = qp;
          qr_out[f][i] = qm;
        }
      }
      // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
    } else if constexpr (Recon == MP5) {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          Real qp = dp_all[1];
          Real qm = dm_all[1];
          hp::mp5_enforce_prim_bounds(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp, qm);
          if (fl > Real(0.0)) {
            qp *= (Real(1.0) - fl);
            qm *= (Real(1.0) - fl);
          }
          ql_out[1][i] = peq_r + qp;
          qr_out[1][i] = peq_l + qm;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          Real qp = q_c + dp_all[f];
          Real qm = q_c + dm_all[f];
          hp::mp5_enforce_prim_bounds(pm2[f][i], pm1[f][i], q_c, pp1[f][i], pp2[f][i], qp, qm);
          if (fl > Real(0.0)) {
            qp = fl * q_c + (Real(1.0) - fl) * qp;
            qm = fl * q_c + (Real(1.0) - fl) * qm;
          }
          ql_out[f][i] = qp;
          qr_out[f][i] = qm;
        }
      }
      // Enforce PPM/PPM5 monotonicity bounds and flattening on characteristic MHD deltas.
    } else {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          Real qp = dp_all[1];
          Real qm = dm_all[1];
          hp::ppm_enforce_prim_monotonicity(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp, qm);
          if (fl > Real(0.0)) {
            qp *= (Real(1.0) - fl);
            qm *= (Real(1.0) - fl);
          }
          ql_out[1][i] = peq_r + qp;
          qr_out[1][i] = peq_l + qm;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          Real qp = q_c + dp_all[f];
          Real qm = q_c + dm_all[f];
          if (f == 0 && st > Real(0.0)) {
            hp::ppm_apply_contact_steepening(pm2[0][i], pm1[0][i], q_c, pp1[0][i], pp2[0][i], st,
                                             qp, qm);
          }
          hp::ppm_enforce_prim_monotonicity(pm2[f][i], pm1[f][i], q_c, pp1[f][i], pp2[f][i], qp,
                                            qm);
          if (fl > Real(0.0)) {
            qp = fl * q_c + (Real(1.0) - fl) * qp;
            qm = fl * q_c + (Real(1.0) - fl) * qm;
          }
          ql_out[f][i] = qp;
          qr_out[f][i] = qm;
        }
      }
    }
    // Clamp reconstructed MHD density, pressure, and optional CR energy density floors.
    ql_out[0][i] = enzo::max(ql_out[0][i], small_rho);
    qr_out[0][i] = enzo::max(qr_out[0][i], small_rho);
    ql_out[1][i] = enzo::max(ql_out[1][i], p_floor);
    qr_out[1][i] = enzo::max(qr_out[1][i], p_floor);
    if (sp.eq.cr_model) {
      Real cr_p = Real(0.0), cr_m = Real(0.0);
      hp::reconstruct_scalar_hp(Recon, pm2[9][i], pm1[9][i], p0[9][i], pp1[9][i], pp2[9][i], fl,
                                cr_p, cr_m, theta);
      ql_out[9][i] = enzo::max(cr_p, sp.cr_dens_floor);
      qr_out[9][i] = enzo::max(cr_m, sp.cr_dens_floor);
    }
  }
  apply_cell_shock_fallback();
}

// Dispatches runtime `(recon, do_char, is_mhd)` to the matching compile-time
// `reconstruct_row_cpu<Recon, UseChar, IsMHD>` specialization so inner loops remain free of
// reconstruction-method branches. Unknown `recon` values fall back to ZERO.
void dispatch_reconstruct_row_cpu(
    int recon, bool do_char, bool is_mhd, int n_cells, int nc, const Real *const pm2[kMaxRkCoreEq],
    const Real *const pm1[kMaxRkCoreEq], const Real *const p0[kMaxRkCoreEq],
    const Real *const pp1[kMaxRkCoreEq], const Real *const pp2[kMaxRkCoreEq], const Real *flat_row,
    const Real *steep_row, Real *const ql_out[kMaxRkCoreEq], Real *const qr_out[kMaxRkCoreEq],
    const RkStageParams &sp, std::uint8_t *shock_cell_out = nullptr, const Real *gm2 = nullptr,
    const Real *gm1 = nullptr, const Real *g0 = nullptr, const Real *gp1 = nullptr,
    const Real *gp2 = nullptr, Real h_phys = Real(0.0)) noexcept {
  auto run_for_recon = [&](auto recon_tag) noexcept {
    constexpr int R = decltype(recon_tag)::value;
    if (!is_mhd) {
      if (do_char) {
        reconstruct_row_cpu<R, true, false>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row,
                                            steep_row, ql_out, qr_out, sp, shock_cell_out, gm2, gm1,
                                            g0, gp1, gp2, h_phys);
      } else {
        reconstruct_row_cpu<R, false, false>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row,
                                             steep_row, ql_out, qr_out, sp, shock_cell_out, gm2,
                                             gm1, g0, gp1, gp2, h_phys);
      }
    } else {
      if (do_char) {
        reconstruct_row_cpu<R, true, true>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row, steep_row,
                                           ql_out, qr_out, sp, shock_cell_out, gm2, gm1, g0, gp1,
                                           gp2, h_phys);
      } else {
        reconstruct_row_cpu<R, false, true>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row,
                                            steep_row, ql_out, qr_out, sp, shock_cell_out, gm2, gm1,
                                            g0, gp1, gp2, h_phys);
      }
    }
  };
  // Route runtime reconstruction enum through integral_constant tags for full inlining.
  switch (recon) {
    case PLM:
      run_for_recon(std::integral_constant<int, PLM>{});
      break;
    case PPM:
      run_for_recon(std::integral_constant<int, PPM>{});
      break;
    case WENO3:
      run_for_recon(std::integral_constant<int, WENO3>{});
      break;
    case WENO5:
      run_for_recon(std::integral_constant<int, WENO5>{});
      break;
    case PPM5:
      run_for_recon(std::integral_constant<int, PPM5>{});
      break;
    case MP5:
      run_for_recon(std::integral_constant<int, MP5>{});
      break;
    default:
      run_for_recon(std::integral_constant<int, ZERO>{});
      break;
  }
}

/* Vectorizable stride-1 Riemann flux evaluation over n_faces faces.
   Writes directly to globally-unpermuted flux row pointers flx_out[0..neq-1].
   Optional carb_alpha[0..n_faces-1] blends HLLC/HLLD smoothly toward HLL on shocks. */
int eval_riemann_row_cpu(int n_faces, int axis, const Real *const ql[kMaxRkCoreEq],
                         const Real *const qr[kMaxRkCoreEq], Real *const flx_out[kMaxRkCoreEq],
                         const RkStageParams &sp, const Real *carb_alpha = nullptr) noexcept {
  const auto &eq = sp.eq;
  const int riemann = (sp.fallback > 0) ? LLF : sp.riemann;

  /* Pure ideal-gas hydro fast path (zero per-face branching, zero unpermutation overhead). */
  if (!eq.is_mhd && sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    const Real gamma = sp.gamma;
    const Real gm1 = gamma - Real(1.0);
    const Real inv_gm1 = Real(1.0) / gm1;
    const Real *rl = ql[0], *pl = ql[1], *vxl = ql[2], *vyl = ql[3], *vzl = ql[4];
    const Real *rr = qr[0], *pr = qr[1], *vxr = qr[2], *vyr = qr[3], *vzr = qr[4];
    const int s_idx[3] = {eq.iS1, eq.iS2, eq.iS3};
    Real *fd = flx_out[eq.iD];
    Real *fs_n = flx_out[s_idx[kRkCyclicMap[axis][0]]];
    Real *fs_t1 = flx_out[s_idx[kRkCyclicMap[axis][1]]];
    Real *fs_t2 = flx_out[s_idx[kRkCyclicMap[axis][2]]];
    Real *fe = flx_out[eq.iEtot];
    Real *fge = eq.dual_energy ? flx_out[eq.iEint] : nullptr;

    // HLLC ideal-gas solver: compute Roe-averaged sound speed and wave-speed bounds S_l/S_r.
    if (riemann == HLLC) {
      int err = 0;
      const bool use_lm = (sp.low_mach_fix != 0);
      for (int i = 0; i < n_faces; ++i) {
        const Real r_l = rl[i], p_l = pl[i], vx_l = vxl[i], vy_l = vyl[i], vz_l = vzl[i];
        const Real r_r = rr[i], p_r = pr[i], vx_r = vxr[i], vy_r = vyr[i], vz_r = vzr[i];
        const Real sq_l = enzo::sqrt(r_l);
        const Real sq_r = enzo::sqrt(r_r);
        const Real inv_sql = Real(1.0) / sq_l;
        const Real inv_sqr = Real(1.0) / sq_r;
        const Real inv_rl = inv_sql * inv_sql;
        const Real inv_rr = inv_sqr * inv_sqr;
        const Real cs_l = enzo::sqrt(gamma * p_l * inv_rl);
        const Real cs_r = enzo::sqrt(gamma * p_r * inv_rr);
        const Real el_vol =
            p_l * inv_gm1 + Real(0.5) * r_l * (vx_l * vx_l + vy_l * vy_l + vz_l * vz_l);
        const Real er_vol =
            p_r * inv_gm1 + Real(0.5) * r_r * (vx_r * vx_r + vy_r * vy_r + vz_r * vz_r);

        const Real inv_sq = Real(1.0) / (sq_l + sq_r);
        const Real v_roe = (sq_l * vx_l + sq_r * vx_r) * inv_sq;
        const Real vy_roe = (sq_l * vy_l + sq_r * vy_r) * inv_sq;
        const Real vz_roe = (sq_l * vz_l + sq_r * vz_r) * inv_sq;
        const Real h_roe = ((el_vol + p_l) * inv_sql + (er_vol + p_r) * inv_sqr) * inv_sq;
        const Real cs_roe = enzo::sqrt(enzo::max(
            gm1 * (h_roe - Real(0.5) * (v_roe * v_roe + vy_roe * vy_roe + vz_roe * vz_roe)),
            Real(0.0)));
        const Real S_l = enzo::min(vx_l - cs_l, v_roe - cs_roe);
        const Real S_r = enzo::max(vx_r + cs_r, v_roe + cs_roe);

        // Supersonic left (S_l >= 0) or right (S_r <= 0) pure upwind flux states.
        if (S_l >= Real(0.0)) {
          const Real m_l = r_l * vx_l;
          fd[i] = m_l;
          fs_n[i] = m_l * vx_l + p_l;
          fs_t1[i] = m_l * vy_l;
          fs_t2[i] = m_l * vz_l;
          fe[i] = (el_vol + p_l) * vx_l;
          if (fge != nullptr) {
            fge[i] = p_l * inv_gm1 * vx_l;
          }
        } else if (S_r <= Real(0.0)) {
          const Real m_r = r_r * vx_r;
          fd[i] = m_r;
          fs_n[i] = m_r * vx_r + p_r;
          fs_t1[i] = m_r * vy_r;
          fs_t2[i] = m_r * vz_r;
          fe[i] = (er_vol + p_r) * vx_r;
          if (fge != nullptr) {
            fge[i] = p_r * inv_gm1 * vx_r;
          }
        } else {
          // Subsonic star region: compute contact speed S_m and p_star; latch invalid denom.
          const Real vf_l = vx_l - S_l;
          const Real vf_r = vx_r - S_r;
          const Real mom_l = r_l * vf_l;
          const Real mom_r = -(r_r * vf_r);
          const Real denom_m = mom_l + mom_r;
          if (!(denom_m > Real(0.0))) {
            err = 1;
            continue;
          }
          const Real inv_mom = Real(1.0) / denom_m;
          const Real p_l_term = p_l + mom_l * vx_l;
          const Real p_r_term = p_r - mom_r * vx_r;
          const Real S_m = (p_l_term - p_r_term) * inv_mom;
          Real p_star = (mom_l * p_r_term + mom_r * p_l_term) * inv_mom;
          if (use_lm) {
            p_star =
                eval_low_mach_pstar(sp.low_mach_fix, sp.low_mach_ceiling, mom_l, mom_r, inv_mom,
                                    p_l, p_r, vx_l, vy_l, vz_l, vx_r, vy_r, vz_r, cs_l, cs_r);
          }

          // Select left-star (S_m >= 0) or right-star (S_m < 0) HLLC interface flux.
          if (S_m >= Real(0.0)) {
            const Real inv_d = Real(1.0) / (S_m - S_l);
            const Real s_l = S_m * inv_d;
            const Real s_m = -S_l * inv_d;
            const Real fd_v = s_l * mom_l;
            fd[i] = fd_v;
            fs_n[i] = use_lm ? (fd_v * S_m + p_star) : (s_l * (mom_l * vx_l + p_l) + s_m * p_star);
            fs_t1[i] = fd_v * vy_l;
            fs_t2[i] = fd_v * vz_l;
            fe[i] = s_l * (el_vol * vf_l + p_l * vx_l) + s_m * p_star * S_m;
            if (fge != nullptr) {
              fge[i] = fd_v * (p_l * inv_gm1 * inv_rl);
            }
          } else {
            const Real inv_d = Real(1.0) / (S_r - S_m);
            const Real s_r = -S_m * inv_d;
            const Real s_m = S_r * inv_d;
            const Real m1_r = r_r * vf_r;
            const Real fd_v = s_r * m1_r;
            fd[i] = fd_v;
            fs_n[i] = use_lm ? (fd_v * S_m + p_star) : (s_r * (m1_r * vx_r + p_r) + s_m * p_star);
            fs_t1[i] = fd_v * vy_r;
            fs_t2[i] = fd_v * vz_r;
            fe[i] = s_r * (er_vol * vf_r + p_r * vx_r) + s_m * p_star * S_m;
            if (fge != nullptr) {
              fge[i] = fd_v * (p_r * inv_gm1 * inv_rr);
            }
          }
        }
        // Optional multidimensional shock carbuncle guard: blend smoothly toward HLL.
        if (carb_alpha != nullptr && carb_alpha[i] > Real(0.0)) {
          const Real alpha = carb_alpha[i];
          const Real oma = Real(1.0) - alpha;
          const Real ap = enzo::max(Real(0.0), S_r);
          const Real am = enzo::max(Real(0.0), -S_l);
          const Real denom = ap + am;
          const Real ml = r_l * vx_l, mr = r_r * vx_r;
          Real hD = Real(0.0), hSn = Real(0.0), hSt1 = Real(0.0), hSt2 = Real(0.0);
          Real hE = Real(0.0), hGe = Real(0.0);
          if (denom <= Real(0.0)) {
            hD = Real(0.5) * (ml + mr);
            hSn = Real(0.5) * (ml * vx_l + p_l + mr * vx_r + p_r);
            hSt1 = Real(0.5) * (ml * vy_l + mr * vy_r);
            hSt2 = Real(0.5) * (ml * vz_l + mr * vz_r);
            hE = Real(0.5) * ((el_vol + p_l) * vx_l + (er_vol + p_r) * vx_r);
            if (fge != nullptr) {
              hGe = Real(0.5) * (p_l * inv_gm1 * vx_l + p_r * inv_gm1 * vx_r);
            }
          } else {
            // Compute HLL diffusive flux for shock-blended faces, then mix with HLLC flux.
            const Real inv_d = Real(1.0) / denom;
            const Real ap_am = ap * am;
            hD = (ap * ml + am * mr - ap_am * (r_r - r_l)) * inv_d;
            hSn = (ap * (ml * vx_l + p_l) + am * (mr * vx_r + p_r) - ap_am * (mr - ml)) * inv_d;
            hSt1 =
                (ap * (ml * vy_l) + am * (mr * vy_r) - ap_am * (r_r * vy_r - r_l * vy_l)) * inv_d;
            hSt2 =
                (ap * (ml * vz_l) + am * (mr * vz_r) - ap_am * (r_r * vz_r - r_l * vz_l)) * inv_d;
            hE = (ap * (el_vol + p_l) * vx_l + am * (er_vol + p_r) * vx_r -
                  ap_am * (er_vol - el_vol)) *
                 inv_d;
            if (fge != nullptr) {
              const Real gel_v = p_l * inv_gm1;
              const Real ger_v = p_r * inv_gm1;
              hGe = (ap * gel_v * vx_l + am * ger_v * vx_r - ap_am * (ger_v - gel_v)) * inv_d;
            }
          }
          fd[i] = oma * fd[i] + alpha * hD;
          fs_n[i] = oma * fs_n[i] + alpha * hSn;
          fs_t1[i] = oma * fs_t1[i] + alpha * hSt1;
          fs_t2[i] = oma * fs_t2[i] + alpha * hSt2;
          fe[i] = oma * fe[i] + alpha * hE;
          if (fge != nullptr) {
            fge[i] = oma * fge[i] + alpha * hGe;
          }
        }
        if (rk_flux_nonfinite(fd[i], fs_n[i], fe[i]) != 0) {
          err = 1;
        }
      }
      return err;
    }

    // HLL ideal-gas solver: Roe-averaged wave speeds ap >= 0 and am >= 0.
    if (riemann == HLL) {
      for (int i = 0; i < n_faces; ++i) {
        const Real r_l = rl[i], p_l = pl[i], vx_l = vxl[i], vy_l = vyl[i], vz_l = vzl[i];
        const Real r_r = rr[i], p_r = pr[i], vx_r = vxr[i], vy_r = vyr[i], vz_r = vzr[i];
        const Real sq_l = enzo::sqrt(r_l);
        const Real sq_r = enzo::sqrt(r_r);
        const Real inv_sql = Real(1.0) / sq_l;
        const Real inv_sqr = Real(1.0) / sq_r;
        const Real cs_l = enzo::sqrt(gamma * p_l) * inv_sql;
        const Real cs_r = enzo::sqrt(gamma * p_r) * inv_sqr;
        const Real el_vol =
            p_l * inv_gm1 + Real(0.5) * r_l * (vx_l * vx_l + vy_l * vy_l + vz_l * vz_l);
        const Real er_vol =
            p_r * inv_gm1 + Real(0.5) * r_r * (vx_r * vx_r + vy_r * vy_r + vz_r * vz_r);

        const Real inv_sq = Real(1.0) / (sq_l + sq_r);
        const Real v_roe = (sq_l * vx_l + sq_r * vx_r) * inv_sq;
        const Real vy_roe = (sq_l * vy_l + sq_r * vy_r) * inv_sq;
        const Real vz_roe = (sq_l * vz_l + sq_r * vz_r) * inv_sq;
        const Real h_roe = ((el_vol + p_l) * inv_sql + (er_vol + p_r) * inv_sqr) * inv_sq;
        const Real cs_roe = enzo::sqrt(enzo::max(
            gm1 * (h_roe - Real(0.5) * (v_roe * v_roe + vy_roe * vy_roe + vz_roe * vz_roe)),
            Real(0.0)));
        const Real ap = enzo::max(Real(0.0), enzo::max(vx_r + cs_r, v_roe + cs_roe));
        const Real am = enzo::max(Real(0.0), -enzo::min(vx_l - cs_l, v_roe - cs_roe));
        const Real denom = ap + am;

        // Centered average when both wave speeds vanish; otherwise standard HLL diffusive flux.
        const Real ml = r_l * vx_l, mr = r_r * vx_r;
        if (denom <= Real(0.0)) {
          fd[i] = Real(0.5) * (ml + mr);
          fs_n[i] = Real(0.5) * (ml * vx_l + p_l + mr * vx_r + p_r);
          fs_t1[i] = Real(0.5) * (ml * vy_l + mr * vy_r);
          fs_t2[i] = Real(0.5) * (ml * vz_l + mr * vz_r);
          fe[i] = Real(0.5) * ((el_vol + p_l) * vx_l + (er_vol + p_r) * vx_r);
          if (fge != nullptr) {
            fge[i] = Real(0.5) * (p_l * inv_gm1 * vx_l + p_r * inv_gm1 * vx_r);
          }
        } else {
          const Real inv_d = Real(1.0) / denom;
          const Real ap_am = ap * am;
          fd[i] = (ap * ml + am * mr - ap_am * (r_r - r_l)) * inv_d;
          fs_n[i] = (ap * (ml * vx_l + p_l) + am * (mr * vx_r + p_r) - ap_am * (mr - ml)) * inv_d;
          fs_t1[i] =
              (ap * (ml * vy_l) + am * (mr * vy_r) - ap_am * (r_r * vy_r - r_l * vy_l)) * inv_d;
          fs_t2[i] =
              (ap * (ml * vz_l) + am * (mr * vz_r) - ap_am * (r_r * vz_r - r_l * vz_l)) * inv_d;
          fe[i] = (ap * (el_vol + p_l) * vx_l + am * (er_vol + p_r) * vx_r -
                   ap_am * (er_vol - el_vol)) *
                  inv_d;
          if (fge != nullptr) {
            const Real gel_v = p_l * inv_gm1;
            const Real ger_v = p_r * inv_gm1;
            fge[i] = (ap * gel_v * vx_l + am * ger_v * vx_r - ap_am * (ger_v - gel_v)) * inv_d;
          }
        }
      }
      return 0;
    }

    /* LLF ideal-gas fast path */
    for (int i = 0; i < n_faces; ++i) {
      const Real r_l = rl[i], p_l = pl[i], vx_l = vxl[i], vy_l = vyl[i], vz_l = vzl[i];
      const Real r_r = rr[i], p_r = pr[i], vx_r = vxr[i], vy_r = vyr[i], vz_r = vzr[i];
      const Real cs_l = enzo::sqrt(gamma * p_l / r_l);
      const Real cs_r = enzo::sqrt(gamma * p_r / r_r);
      const Real el_vol =
          p_l * inv_gm1 + Real(0.5) * r_l * (vx_l * vx_l + vy_l * vy_l + vz_l * vz_l);
      const Real er_vol =
          p_r * inv_gm1 + Real(0.5) * r_r * (vx_r * vx_r + vy_r * vy_r + vz_r * vz_r);
      const Real ap = enzo::max(Real(0.0), enzo::max(vx_l + cs_l, vx_r + cs_r));
      const Real am = enzo::max(Real(0.0), enzo::max(cs_l - vx_l, cs_r - vx_r));
      const Real a0 = enzo::max(ap, am);
      const Real ml = r_l * vx_l, mr = r_r * vx_r;
      fd[i] = Real(0.5) * (ml + mr - a0 * (r_r - r_l));
      fs_n[i] = Real(0.5) * ((ml * vx_l + p_l) + (mr * vx_r + p_r) - a0 * (mr - ml));
      fs_t1[i] = Real(0.5) * (ml * vy_l + mr * vy_r - a0 * (r_r * vy_r - r_l * vy_l));
      fs_t2[i] = Real(0.5) * (ml * vz_l + mr * vz_r - a0 * (r_r * vz_r - r_l * vz_l));
      fe[i] = Real(0.5) * ((el_vol + p_l) * vx_l + (er_vol + p_r) * vx_r - a0 * (er_vol - el_vol));
      if (fge != nullptr) {
        const Real gel_v = p_l * inv_gm1;
        const Real ger_v = p_r * inv_gm1;
        fge[i] = Real(0.5) * (gel_v * vx_l + ger_v * vx_r - a0 * (ger_v - gel_v));
      }
    }
    return 0;
  }

  /* General path: MHD or barotropic/non-ideal EOS (reuses exact eval_core_flux_from_prims). */
  int err = 0;
  const int nc = eq.nprim_core;
  for (int i = 0; i < n_faces; ++i) {
    Real priml[kMaxRkCoreEq] = {};
    Real primr[kMaxRkCoreEq] = {};
    Real core_flux[kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      priml[f] = ql[f][i];
      primr[f] = qr[f][i];
    }
    if (eval_core_flux_from_prims(priml, primr, axis, sp, riemann, core_flux,
                                  (carb_alpha != nullptr) ? carb_alpha[i] : Real(0.0)) != 0) {
      err = 1;
    }
    for (int f = 0; f < eq.neq; ++f) {
      flx_out[f][i] = core_flux[f];
    }
  }
  return err;
}

/* Evaluates species/color fluxes for a full row along x (for axis = 0, 1, or 2). */
void eval_species_row_cpu(const RkGridDesc &gd, const RkStageParams &sp, int axis, int n_faces,
                          int row_j, int row_k, int face_idx_yz, const Real *flx_dens,
                          Real *const flx_out[kMaxRkEquations],
                          const std::uint8_t *force_plm_row = nullptr) noexcept {
  const auto &eq = sp.eq;
  if (eq.nspecies <= 0 && eq.ncolor <= 0) {
    return;
  }
  Real tmp_row[kMaxRkEquations] = {};
  for (int m = 0; m < n_faces; ++m) {
    const int base_i = (axis == 0) ? 0 : (gd.start[0] + m);
    const int base_j = (axis == 1) ? 0 : row_j;
    const int base_k = (axis == 2) ? 0 : row_k;
    const int f_idx = (axis == 0) ? m : face_idx_yz;
    const bool fplm = (force_plm_row != nullptr) && (force_plm_row[m] != 0);
    eval_interface_species_flux(gd, base_i, base_j, base_k, axis, f_idx, sp, flx_dens[m], tmp_row,
                                1, fplm);
    for (int f = eq.neq; f < eq.ntotal; ++f) {
      flx_out[f][m] = tmp_row[f];
    }
  }
}

/* Adds CW84 Sec. 4.1 conservative Lapidus artificial viscosity diffc * (U_L - U_R)
   along a contiguous stride-1 row of n_faces faces when PPMDiffusionParameter != 0. */
void apply_cw84_lapidus_row_cpu(const RkGridDesc &gd, const RkStageParams &sp, int axis,
                                int n_faces, int row_j, int row_k, int face_idx_yz,
                                Real *const flx_out[kMaxRkEquations]) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t strides[3] = {std::size_t(1), static_cast<std::size_t>(d0),
                                  static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1)};
  const std::size_t s_axis = strides[axis];
  const int f_d = gd.bf_map[eq.iden];
  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_te = gd.bf_map[eq.ietot];
  const int f_ge = eq.dual_energy ? gd.bf_map[eq.ieint] : -1;

  const Real *rho_b = slab + static_cast<std::size_t>(f_d) * fs;
  const Real *v1_b = slab + static_cast<std::size_t>(f_v1) * fs;
  const Real *v2_b = (f_v2 >= 0) ? (slab + static_cast<std::size_t>(f_v2) * fs) : nullptr;
  const Real *v3_b = (f_v3 >= 0) ? (slab + static_cast<std::size_t>(f_v3) * fs) : nullptr;
  const Real *te_b = slab + static_cast<std::size_t>(f_te) * fs;
  const Real *ge_b = (f_ge >= 0) ? (slab + static_cast<std::size_t>(f_ge) * fs) : nullptr;
  const Real *vel_b[3] = {v1_b, v2_b, v3_b};

  // Bind left/right padded cell rows flanking the contiguous sweep-axis face line.
  const int i0 = (axis == 0) ? (gd.start[0] - 1) : gd.start[0];
  const int j0 = (axis == 1) ? (face_idx_yz + gd.start[1] - 1) : row_j;
  const int k0 = (axis == 2) ? (face_idx_yz + gd.start[2] - 1) : row_k;
  const std::size_t row_l =
      (static_cast<std::size_t>(k0) * static_cast<std::size_t>(d1) + static_cast<std::size_t>(j0)) *
          static_cast<std::size_t>(d0) +
      static_cast<std::size_t>(i0);
  const std::size_t row_r = row_l + s_axis;

  const Real *vn_l = vel_b[axis] + row_l;
  const Real *vn_r = vel_b[axis] + row_r;
  const Real *rho_l = rho_b + row_l, *rho_r = rho_b + row_r;
  const Real *v1_l = v1_b + row_l, *v1_r = v1_b + row_r;
  const Real *v2_l = (v2_b != nullptr) ? (v2_b + row_l) : nullptr;
  const Real *v2_r = (v2_b != nullptr) ? (v2_b + row_r) : nullptr;
  const Real *v3_l = (v3_b != nullptr) ? (v3_b + row_l) : nullptr;
  const Real *v3_r = (v3_b != nullptr) ? (v3_b + row_r) : nullptr;
  const Real *te_l = te_b + row_l, *te_r = te_b + row_r;
  const Real *ge_l = (ge_b != nullptr) ? (ge_b + row_l) : nullptr;
  const Real *ge_r = (ge_b != nullptr) ? (ge_b + row_r) : nullptr;

  /* Transverse velocity derivative terms hoisted outside the face loop. */
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  const int rc[3] = {i0, j0, k0};
  const Real *vt1_lm = nullptr, *vt1_lp = nullptr, *vt1_rm = nullptr, *vt1_rp = nullptr;
  const Real *vt2_lm = nullptr, *vt2_lp = nullptr, *vt2_rm = nullptr, *vt2_rp = nullptr;
  Real c_t1 = Real(0.0), c_t2 = Real(0.0);
  const bool t1_x_bound = (t1_a == 0);
  const bool t2_x_bound = (t2_a == 0);
  if (t1_a < gd.rank && gd.dims[t1_a] > 1 && vel_b[t1_a] != nullptr &&
      (t1_x_bound || (rc[t1_a] > 0 && rc[t1_a] < gd.dims[t1_a] - 1))) {
    const std::size_t st = strides[t1_a];
    vt1_lm = vel_b[t1_a] + row_l - st;
    vt1_lp = vel_b[t1_a] + row_l + st;
    vt1_rm = vel_b[t1_a] + row_r - st;
    vt1_rp = vel_b[t1_a] + row_r + st;
    c_t1 = Real(0.25) * static_cast<Real>(gd.cell_width[axis] / gd.cell_width[t1_a]);
  }
  if (t2_a < gd.rank && gd.dims[t2_a] > 1 && vel_b[t2_a] != nullptr &&
      (t2_x_bound || (rc[t2_a] > 0 && rc[t2_a] < gd.dims[t2_a] - 1))) {
    const std::size_t st = strides[t2_a];
    vt2_lm = vel_b[t2_a] + row_l - st;
    vt2_lp = vel_b[t2_a] + row_l + st;
    vt2_rm = vel_b[t2_a] + row_r - st;
    vt2_rp = vel_b[t2_a] + row_r + st;
    c_t2 = Real(0.25) * static_cast<Real>(gd.cell_width[axis] / gd.cell_width[t2_a]);
  }

  // Bind output flux row pointers before entering the face-compression trigger loop.
  Real *fd = flx_out[eq.iD];
  Real *fs1 = flx_out[eq.iS1];
  Real *fs2 = flx_out[eq.iS2];
  Real *fs3 = flx_out[eq.iS3];
  Real *fe = flx_out[eq.iEtot];
  Real *fge = eq.dual_energy ? flx_out[eq.iEint] : nullptr;
  const bool has_species = (eq.ntotal > eq.neq);

  for (int m = 0; m < n_faces; ++m) {
    Real diff = vn_l[m] - vn_r[m];
    if (vt1_lm != nullptr) {
      diff += c_t1 * ((vt1_lm[m] - vt1_lp[m]) + (vt1_rm[m] - vt1_rp[m]));
    }
    if (vt2_lm != nullptr) {
      diff += c_t2 * ((vt2_lm[m] - vt2_lp[m]) + (vt2_rm[m] - vt2_rp[m]));
    }
    if (!(diff > Real(0.0))) {
      continue;
    }
    // CW84 Lapidus diffusion: diffc = 0.1 * max(0, -div(v)*dx) across conserved fields.
    const Real diffc = Real(0.1) * diff;
    const Real rl = rho_l[m];
    const Real rr = rho_r[m];
    fd[m] += diffc * (rl - rr);
    fs1[m] += diffc * (rl * v1_l[m] - rr * v1_r[m]);
    if (v2_l != nullptr) {
      fs2[m] += diffc * (rl * v2_l[m] - rr * v2_r[m]);
    }
    if (v3_l != nullptr) {
      fs3[m] += diffc * (rl * v3_l[m] - rr * v3_r[m]);
    }
    fe[m] += diffc * (rl * te_l[m] - rr * te_r[m]);
    if (ge_l != nullptr && fge != nullptr) {
      fge[m] += diffc * (rl * ge_l[m] - rr * ge_r[m]);
    }
    if (has_species) {
      for (int f = eq.neq; f < eq.ntotal; ++f) {
        const int bf = gd.bf_map[f];
        if (bf >= 0) {
          const Real *sp_p = slab + static_cast<std::size_t>(bf) * fs;
          flx_out[f][m] += diffc * (sp_p[row_l + static_cast<std::size_t>(m)] -
                                    sp_p[row_r + static_cast<std::size_t>(m)]);
        }
      }
    }
  }
}

/* Fast stride-1 primitive update for a single active row (aj, ak) of ideal-gas hydro. */
inline int update_prim_ideal_hydro_row_cpu(const RkGridDesc &gd, const RkStageParams &sp,
                                           const Real *dU_buf, int aj, int ak) noexcept {
  const auto &eq = sp.eq;
  Real *slab = gd.baryon_slab;
  const Real *old_slab = gd.old_baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const std::size_t ofs = gd.old_baryon_stride;
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  const int d0 = gd.dims[0], d1 = gd.dims[1];
  const int act_x = gd.active[0], act_y = gd.active[1];
  const int s0 = gd.start[0], s1 = gd.start[1], s2 = gd.start[2];

  const int f_d = gd.bf_map[eq.iden];
  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_te = gd.bf_map[eq.ietot];

  const std::size_t ig0 = (static_cast<std::size_t>(s2 + ak) * static_cast<std::size_t>(d1) +
                           static_cast<std::size_t>(s1 + aj)) *
                              static_cast<std::size_t>(d0) +
                          static_cast<std::size_t>(s0);
  const std::size_t a0 = static_cast<std::size_t>(act_x * (aj + act_y * ak));

  // Bind unit-stride active row views across current, old-baryon, and dU slabs.
  Real *d_cur = slab + static_cast<std::size_t>(f_d) * fs + ig0;
  Real *v1_cur = slab + static_cast<std::size_t>(f_v1) * fs + ig0;
  Real *v2_cur = (f_v2 >= 0) ? (slab + static_cast<std::size_t>(f_v2) * fs + ig0) : nullptr;
  Real *v3_cur = (f_v3 >= 0) ? (slab + static_cast<std::size_t>(f_v3) * fs + ig0) : nullptr;
  Real *te_cur = slab + static_cast<std::size_t>(f_te) * fs + ig0;

  const Real *d_old = old_slab + static_cast<std::size_t>(f_d) * ofs + ig0;
  const Real *v1_old = old_slab + static_cast<std::size_t>(f_v1) * ofs + ig0;
  const Real *v2_old =
      (f_v2 >= 0) ? (old_slab + static_cast<std::size_t>(f_v2) * ofs + ig0) : nullptr;
  const Real *v3_old =
      (f_v3 >= 0) ? (old_slab + static_cast<std::size_t>(f_v3) * ofs + ig0) : nullptr;
  const Real *te_old = old_slab + static_cast<std::size_t>(f_te) * ofs + ig0;

  const Real *du_d = dU_buf + static_cast<std::size_t>(eq.iD) * du_stride + a0;
  const Real *du_s1 = dU_buf + static_cast<std::size_t>(eq.iS1) * du_stride + a0;
  const Real *du_s2 = dU_buf + static_cast<std::size_t>(eq.iS2) * du_stride + a0;
  const Real *du_s3 = dU_buf + static_cast<std::size_t>(eq.iS3) * du_stride + a0;
  const Real *du_et = dU_buf + static_cast<std::size_t>(eq.iEtot) * du_stride + a0;

  const Real c1 = sp.c1;
  const Real omc1 = Real(1.0) - c1;
  const Real c2 = sp.c2;

  // Compile-time velocity-rank specialization with non-positive density and NaN energy check.
  auto run_row = [&](auto has_v2_tag, auto has_v3_tag) noexcept -> int {
    constexpr bool kV2 = decltype(has_v2_tag)::value;
    constexpr bool kV3 = decltype(has_v3_tag)::value;
    for (int ai = 0; ai < act_x; ++ai) {
      const Real ro = d_old[ai];
      const Real rc = d_cur[ai];
      const Real dn = c1 * ro + omc1 * rc + c2 * du_d[ai];
      if (!enzo::is_finite_bits(dn) || !(dn > Real(0.0))) {
        return 1;
      }
      const Real inv_dn = Real(1.0) / dn;
      const Real s1n = c1 * ro * v1_old[ai] + omc1 * rc * v1_cur[ai] + c2 * du_s1[ai];
      const Real tn = c1 * ro * te_old[ai] + omc1 * rc * te_cur[ai] + c2 * du_et[ai];
      const Real v1n = s1n * inv_dn;
      const Real ten = tn * inv_dn;
      if (!enzo::is_finite_bits(s1n) || !enzo::is_finite_bits(tn) || !enzo::is_finite_bits(v1n) ||
          !enzo::is_finite_bits(ten)) {
        return 1;
      }
      Real v2n = Real(0.0);
      if constexpr (kV2) {
        const Real s2n = c1 * ro * v2_old[ai] + omc1 * rc * v2_cur[ai] + c2 * du_s2[ai];
        v2n = s2n * inv_dn;
        if (!enzo::is_finite_bits(s2n) || !enzo::is_finite_bits(v2n)) {
          return 1;
        }
      }
      // Apply velocity-rank-specialized conservative update with finiteness guards.
      Real v3n = Real(0.0);
      if constexpr (kV3) {
        const Real s3n = c1 * ro * v3_old[ai] + omc1 * rc * v3_cur[ai] + c2 * du_s3[ai];
        v3n = s3n * inv_dn;
        if (!enzo::is_finite_bits(s3n) || !enzo::is_finite_bits(v3n)) {
          return 1;
        }
      }
      // Write back updated density and velocities for this active cell.
      d_cur[ai] = dn;
      v1_cur[ai] = v1n;
      if constexpr (kV2) {
        v2_cur[ai] = v2n;
      }
      if constexpr (kV3) {
        v3_cur[ai] = v3n;
      }
      te_cur[ai] = ten;
    }
    return 0;
  };
  if (v2_cur != nullptr && v3_cur != nullptr) {
    return run_row(std::true_type{}, std::true_type{});
  }
  if (v2_cur != nullptr) {
    return run_row(std::true_type{}, std::false_type{});
  }
  return run_row(std::false_type{}, std::false_type{});
}

// Precomputes a 1D row of multidimensional shock carbuncle HLL blending weights alpha in [0, 1]
// matching RkKernels.h compute_carbuncle_hll_alpha using the precomputed pressure slab.
void compute_carbuncle_row_cpu(const RkGridDesc &gd, const RkStageParams &sp, const Real *p_slab,
                               const Real *const bf_vel[3], int axis, int n_faces, int row_j,
                               int row_k, int face_idx_yz, Real *alpha_out) noexcept {
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t strides[3] = {std::size_t(1), static_cast<std::size_t>(d0),
                                  static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1)};
  const Real p_fl = effective_p_floor(sp);
  int g_lo_n = 0, g_hi_n = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo_n, g_hi_n);
  int g_lo_t[2] = {0, 0}, g_hi_t[2] = {0, 0};
  int ta_arr[2] = {(axis + 1) % 3, (axis + 2) % 3};
  for (int s = 0; s < 2; ++s) {
    if (ta_arr[s] < gd.rank && gd.dims[ta_arr[s]] > 1) {
      populated_axis_bounds(gd, ta_arr[s], g_lo_t[s], g_hi_t[s]);
    }
  }
  for (int m = 0; m < n_faces; ++m) {
    int coords[3] = {(axis == 0) ? 0 : (gd.start[0] + m), (axis == 1) ? 0 : row_j,
                     (axis == 2) ? 0 : row_k};
    const int c_l = ((axis == 0) ? m : face_idx_yz) + gd.start[axis] - 1;
    coords[axis] = clamp_populated_pos(c_l, g_lo_n, g_hi_n);
    const std::size_t idx_l = (static_cast<std::size_t>(coords[2]) * static_cast<std::size_t>(d1) +
                               static_cast<std::size_t>(coords[1])) *
                                  static_cast<std::size_t>(d0) +
                              static_cast<std::size_t>(coords[0]);
    coords[axis] = clamp_populated_pos(c_l + 1, g_lo_n, g_hi_n);
    const std::size_t idx_r = (static_cast<std::size_t>(coords[2]) * static_cast<std::size_t>(d1) +
                               static_cast<std::size_t>(coords[1])) *
                                  static_cast<std::size_t>(d0) +
                              static_cast<std::size_t>(coords[0]);
    // Check normal-axis jump and compression, then scan transverse H-stencil neighbors.
    const Real p_l = p_slab[idx_l];
    const Real p_r = p_slab[idx_r];
    Real r_max = pressure_jump_ratio(p_l, p_r, p_fl);
    bool compressing = (bf_vel[axis] != nullptr) && (bf_vel[axis][idx_r] < bf_vel[axis][idx_l]);
    // Evaluate +/-1 transverse pressure jumps and compression on both sides of the face.
    for (int s = 0; s < 2; ++s) {
      const int ta = ta_arr[s];
      if (ta >= gd.rank || gd.dims[ta] <= 1) {
        continue;
      }
      const int ct = coords[ta];
      const int ct_m = clamp_populated_pos(ct - 1, g_lo_t[s], g_hi_t[s]);
      const int ct_p = clamp_populated_pos(ct + 1, g_lo_t[s], g_hi_t[s]);
      const std::ptrdiff_t dm =
          static_cast<std::ptrdiff_t>(ct_m - ct) * static_cast<std::ptrdiff_t>(strides[ta]);
      const std::ptrdiff_t dp =
          static_cast<std::ptrdiff_t>(ct_p - ct) * static_cast<std::ptrdiff_t>(strides[ta]);
      const std::size_t lm = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_l) + dm);
      const std::size_t lp = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_l) + dp);
      const std::size_t rm = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_r) + dm);
      const std::size_t rp = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_r) + dp);
      r_max = enzo::max(r_max, enzo::max(pressure_jump_ratio(p_slab[lm], p_l, p_fl),
                                         pressure_jump_ratio(p_slab[lp], p_l, p_fl)));
      r_max = enzo::max(r_max, enzo::max(pressure_jump_ratio(p_slab[rm], p_r, p_fl),
                                         pressure_jump_ratio(p_slab[rp], p_r, p_fl)));
      if (!compressing && bf_vel[ta] != nullptr) {
        compressing = (bf_vel[ta][lp] < bf_vel[ta][lm]) || (bf_vel[ta][rp] < bf_vel[ta][rm]);
      }
    }
    alpha_out[m] = carbuncle_blend_weight(r_max, compressing);
  }
}

/* Computes 1D-sweep fluxes and immediately accumulates -dt/(a*dx)*dF into dU_buf
   with 100% stride-1 innermost x loops across all three axes (no 3D Flux3D buffer).
   When do_ideal_update is true, fuses the ideal-gas primitive update into the same
   intra-grid OpenMP parallel region to minimize fork/join and barrier overhead. */
int run_cartesian_sweeps_cpu_fast(const RkGridDesc &gd, const RkStageParams &sp,
                                  const std::vector<RkSubgridFaceDesc> subfaces[3], Real *dU_buf,
                                  enzo::ScratchScope &sc, bool do_ideal_update) noexcept {
  const auto &eq = sp.eq;
  const int nc = eq.nprim_core;
  const int ntot = eq.ntotal;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int plane = d0 * d1;
  const int act_x = gd.active[0];
  const int act_y = gd.active[1];
  const int act_z = gd.active[2];
  const int n_rows_yz = act_y * act_z;
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  const std::size_t fs = gd.baryon_stride;
  const Real *slab = gd.baryon_slab;

  const int recon = (sp.fallback > 0) ? ZERO : sp.recon;
  const bool uses_p = prim_uses_pressure(sp);
  const bool do_char = (sp.fallback == 0) && (sp.use_char_proj != 0) &&
                       (recon == PLM || recon == PPM || recon == WENO3 || recon == WENO5 ||
                        recon == PPM5 || recon == MP5) &&
                       (sp.eos_p.eos_type == 0) && (sp.gamma > Real(1.0));
  const bool do_flat = ((sp.fallback == 0) && uses_p &&
                        ((recon == PPM && sp.ppm_flattening != 0) ||
                         ((recon == WENO3 || recon == WENO5 || recon == PPM5 || recon == MP5) &&
                          sp.use_shock_flat != 0)));
  const bool do_steep = (sp.fallback == 0) && uses_p && (recon == PPM && sp.ppm_steepening != 0);
  const bool do_wb = (sp.well_balanced_gravity != 0) && (sp.fallback == 0) && (gd.has_accel != 0) &&
                     (gd.accel_slab != nullptr) && uses_p;
  const bool do_cons_grav = (sp.conservative_grav_energy != 0) && (gd.pot_slab != nullptr);
  const bool do_carbuncle = (sp.fallback == 0) && uses_p && (sp.carbuncle_fix != 0) &&
                            (gd.rank > 1) && (sp.riemann == HLLC || sp.riemann == HLLD);

  /* Shared grid-level scratch (allocated once on outer ScratchScope). */
  Real *p_slab = sc.alloc<Real>(static_cast<std::size_t>(gd.total_size));
  const int row_cap = act_x + 4;
  Real *zero_row = sc.alloc_zeroed<Real>(static_cast<std::size_t>(d0) + 4);

  /* Field base pointers in canonical order; absent velocity components point to zero_row. */
  const Real *bf_rho = slab + static_cast<std::size_t>(gd.bf_map[eq.iden]) * fs;
  const Real *bf_vel[3] = {
      slab + static_cast<std::size_t>(gd.bf_map[eq.ivx]) * fs,
      (gd.bf_map[eq.ivy] >= 0) ? (slab + static_cast<std::size_t>(gd.bf_map[eq.ivy]) * fs)
                               : nullptr,
      (gd.bf_map[eq.ivz] >= 0) ? (slab + static_cast<std::size_t>(gd.bf_map[eq.ivz]) * fs)
                               : nullptr,
  };
  const Real *bf_b[3] = {
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iBx]) * fs) : nullptr,
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iBy]) * fs) : nullptr,
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iBz]) * fs) : nullptr,
  };
  const Real *bf_phi =
      eq.is_mhd ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iPhi]) * fs) : nullptr;
  const Real *bf_cr = (eq.is_mhd && eq.cr_model)
                          ? (slab + static_cast<std::size_t>(gd.bf_map[eq.iCR]) * fs)
                          : nullptr;

  // Permute velocity/B-field pointers into sweep frame (absent components use zero_row).
  auto bind_swept_ptrs = [&](int axis, std::size_t base_off,
                             const Real *out[kMaxRkCoreEq]) noexcept {
    out[0] = bf_rho + base_off;
    out[1] = p_slab + base_off;
    const Real *v0 = bf_vel[kRkCyclicMap[axis][0]];
    const Real *v1 = bf_vel[kRkCyclicMap[axis][1]];
    const Real *v2 = bf_vel[kRkCyclicMap[axis][2]];
    out[2] = (v0 != nullptr) ? (v0 + base_off) : (zero_row + 2);
    out[3] = (v1 != nullptr) ? (v1 + base_off) : (zero_row + 2);
    out[4] = (v2 != nullptr) ? (v2 + base_off) : (zero_row + 2);
    if (eq.is_mhd) {
      out[5] = bf_b[kRkCyclicMap[axis][0]] + base_off;
      out[6] = bf_b[kRkCyclicMap[axis][1]] + base_off;
      out[7] = bf_b[kRkCyclicMap[axis][2]] + base_off;
      out[8] = bf_phi + base_off;
      if (eq.cr_model) {
        out[9] = bf_cr + base_off;
      }
    }
  };

  const bool skip_s2 = (bf_vel[1] == nullptr);
  const bool skip_s3 = (bf_vel[2] == nullptr);
  if (skip_s2) {
    std::memset(dU_buf + static_cast<std::size_t>(eq.iS2) * du_stride, 0, du_stride * sizeof(Real));
  }
  if (skip_s3) {
    std::memset(dU_buf + static_cast<std::size_t>(eq.iS3) * du_stride, 0, du_stride * sizeof(Real));
  }

  int err_flag = 0;
#ifdef _OPENMP
  const bool use_intra_omp = (!omp_in_parallel()) && (omp_get_max_threads() > 1) &&
                             (gd.rank >= 2) && (gd.active_size >= 4096) && (n_rows_yz >= 16);
#pragma omp parallel if (use_intra_omp)
#endif
  {
    /* Thread-local L1-resident row scratch (zero contention via thread_local ScratchPool). */
    enzo::ScratchScope tsc;
    Real *ql_a_buf =
        tsc.alloc<Real>(static_cast<std::size_t>(nc) * static_cast<std::size_t>(row_cap));
    Real *ql_b_buf =
        tsc.alloc<Real>(static_cast<std::size_t>(nc) * static_cast<std::size_t>(row_cap));
    Real *qr_buf =
        tsc.alloc<Real>(static_cast<std::size_t>(nc) * static_cast<std::size_t>(row_cap));
    Real *flx_a_buf =
        tsc.alloc<Real>(static_cast<std::size_t>(ntot) * static_cast<std::size_t>(row_cap));
    Real *flx_b_buf =
        tsc.alloc<Real>(static_cast<std::size_t>(ntot) * static_cast<std::size_t>(row_cap));
    Real *flat_buf = do_flat ? tsc.alloc<Real>(static_cast<std::size_t>(row_cap) * 4) : nullptr;
    Real *steep_buf = do_steep ? tsc.alloc<Real>(static_cast<std::size_t>(row_cap)) : nullptr;
    Real *carb_buf = do_carbuncle ? tsc.alloc<Real>(static_cast<std::size_t>(row_cap)) : nullptr;
    const bool need_shock_sp =
        (sp.cell_shock_fallback != 0) &&
        (recon == PPM || recon == WENO3 || recon == WENO5 || recon == PPM5 || recon == MP5) &&
        (eq.nspecies > 0 || eq.ncolor > 0);
    std::uint8_t *shock_a_buf =
        need_shock_sp ? tsc.alloc<std::uint8_t>(static_cast<std::size_t>(row_cap)) : nullptr;
    std::uint8_t *shock_b_buf =
        need_shock_sp ? tsc.alloc<std::uint8_t>(static_cast<std::size_t>(row_cap)) : nullptr;
    std::uint8_t *shock_face_buf =
        need_shock_sp ? tsc.alloc<std::uint8_t>(static_cast<std::size_t>(row_cap)) : nullptr;

    Real *ql_a[kMaxRkCoreEq] = {}, *ql_b[kMaxRkCoreEq] = {}, *qr_p[kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      ql_a[f] = ql_a_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(row_cap);
      ql_b[f] = ql_b_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(row_cap);
      qr_p[f] = qr_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(row_cap);
    }
    Real *flx_a[kMaxRkEquations] = {};
    Real *flx_b[kMaxRkEquations] = {};
    for (int f = 0; f < ntot; ++f) {
      flx_a[f] = flx_a_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(row_cap);
      flx_b[f] = flx_b_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(row_cap);
    }

    /* 1. Precompute cell pressure slab once per grid across threads (stride-1 AVX2). */
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nthr = omp_get_num_threads();
#else
      const int tid = 0;
      const int nthr = 1;
#endif
      const int tot = gd.total_size;
      const int beg = static_cast<int>((static_cast<std::int64_t>(tot) * tid) / nthr);
      const int end = static_cast<int>((static_cast<std::int64_t>(tot) * (tid + 1)) / nthr);
      precompute_pressure_range_cpu(gd, sp, p_slab, beg, end);
    }
#ifdef _OPENMP
#pragma omp barrier
#endif

    /* -------------------- Axis 0 (X-sweep, stride-1 along i) -------------------- */
    {
      const Real dtdx_r = static_cast<Real>(gd.dt / (gd.a * gd.cell_width[0]));
      const FLOAT dtdx_d = gd.dt / (gd.a * gd.cell_width[0]);
      const int n_rec = act_x + 2;
      const int n_faces = act_x + 1;
      const int i_rec0 = gd.start[0] - 1;
      Real *ft_x = flat_buf;
      Real *fl_x = (flat_buf != nullptr) ? (flat_buf + row_cap) : nullptr;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
      for (int kj = 0; kj < n_rows_yz; ++kj) {
        const int ak = kj / act_y;
        const int aj = kj - ak * act_y;
        const int k = gd.start[2] + ak;
        const int j = gd.start[1] + aj;
        const std::size_t row_cell = (static_cast<std::size_t>(k) * static_cast<std::size_t>(d1) +
                                      static_cast<std::size_t>(j)) *
                                         static_cast<std::size_t>(d0) +
                                     static_cast<std::size_t>(i_rec0);
        const Real *p0[kMaxRkCoreEq] = {}, *pm1[kMaxRkCoreEq] = {}, *pm2[kMaxRkCoreEq] = {};
        const Real *pp1[kMaxRkCoreEq] = {}, *pp2[kMaxRkCoreEq] = {};
        bind_swept_ptrs(0, row_cell, p0);
        for (int f = 0; f < nc; ++f) {
          const bool is_z = (p0[f] == zero_row + 2);
          pm1[f] = is_z ? p0[f] : (p0[f] - 1);
          pm2[f] = is_z ? p0[f] : (p0[f] - 2);
          pp1[f] = is_z ? p0[f] : (p0[f] + 1);
          pp2[f] = is_z ? p0[f] : (p0[f] + 2);
        }

        // Compute CW84 shock flattening stencil along x, clamped to populated ghost bounds.
        if (do_flat) {
          int g_lo_x = 0, g_hi_x = d0 - 1;
          populated_axis_bounds(gd, 0, g_lo_x, g_hi_x);
          const int eff_gx = (gd.eff_nghost > 0) ? gd.eff_nghost : gd.start[0];
          const Real *pr = p0[1];
          const Real *vr = p0[2];
          auto pr_at = [&](int rel) noexcept {
            return pr[clamp_populated_pos(i_rec0 + rel, g_lo_x, g_hi_x) - i_rec0];
          };
          auto vr_at = [&](int rel) noexcept {
            return vr[clamp_populated_pos(i_rec0 + rel, g_lo_x, g_hi_x) - i_rec0];
          };
          for (int m = 0; m < n_rec; ++m) {
            ft_x[m + 1] = hp::cw84_flattening_factor(pr_at(m - 2), pr_at(m - 1), pr_at(m + 1),
                                                     pr_at(m + 2), vr_at(m - 1), vr_at(m + 1));
          }
          ft_x[0] = (i_rec0 - 3 >= g_lo_x)
                        ? hp::cw84_flattening_factor(pr_at(-3), pr_at(-2), pr_at(0), pr_at(1),
                                                     vr_at(-2), vr_at(0))
                        : ft_x[1];
          ft_x[n_rec + 1] =
              (i_rec0 + n_rec + 2 <= g_hi_x)
                  ? hp::cw84_flattening_factor(pr_at(n_rec - 2), pr_at(n_rec - 1), pr_at(n_rec + 1),
                                               pr_at(n_rec + 2), vr_at(n_rec - 1), vr_at(n_rec + 1))
                  : ft_x[n_rec];
          for (int m = 0; m < n_rec; ++m) {
            const int c_x = i_rec0 + m;
            fl_x[m] =
                (eff_gx < 4 && (c_x <= gd.start[0] || c_x >= gd.end[0]))
                    ? ft_x[m + 1]
                    : enzo::max(ft_x[m + 1], (pr_at(m + 1) < pr_at(m - 1)) ? ft_x[m + 2] : ft_x[m]);
          }
        }
        // Characteristic HD evaluates contact steepening inline; precompute here otherwise.
        if (do_steep && !(do_char && !eq.is_mhd)) {
          const Real *dr = p0[0];
          const Real *pr = p0[1];
          for (int m = 0; m < n_rec; ++m) {
            steep_buf[m] = hp::ppm_steepen_eta(dr[m - 2], dr[m - 1], dr[m], dr[m + 1], dr[m + 2],
                                               pr[m - 1], pr[m + 1], sp.gamma);
          }
        }

        const Real h_phys_x = do_wb ? static_cast<Real>(gd.a * gd.cell_width[0]) : Real(0.0);
        const bool x_has_g2 = do_wb && (i_rec0 - 2 >= 0) && (i_rec0 + n_rec - 1 + 2 < gd.dims[0]);
        const Real *gx0 = do_wb ? (gd.accel_slab + row_cell) : nullptr;
        const Real *gxm1 = do_wb ? (gx0 - 1) : nullptr;
        const Real *gxp1 = do_wb ? (gx0 + 1) : nullptr;
        const Real *gxm2 = x_has_g2 ? (gx0 - 2) : gx0;
        const Real *gxp2 = x_has_g2 ? (gx0 + 2) : gx0;
        dispatch_reconstruct_row_cpu(recon, do_char, eq.is_mhd != 0, n_rec, nc, pm2, pm1, p0, pp1,
                                     pp2, fl_x, steep_buf, ql_a, qr_p, sp, shock_a_buf, gxm2, gxm1,
                                     gx0, gxp1, gxp2, h_phys_x);

        /* Face f_idx in [0, act_x] has left state ql_a[f][f_idx] and right state qr_p[f][f_idx+1].
         */
        const Real *ql_face[kMaxRkCoreEq] = {}, *qr_face[kMaxRkCoreEq] = {};
        for (int f = 0; f < nc; ++f) {
          ql_face[f] = ql_a[f];
          qr_face[f] = qr_p[f] + 1;
        }
        if (do_carbuncle) {
          compute_carbuncle_row_cpu(gd, sp, p_slab, bf_vel, 0, n_faces, j, k, 0, carb_buf);
        }
        if (eval_riemann_row_cpu(n_faces, 0, ql_face, qr_face, flx_a, sp, carb_buf) != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          err_flag = 1;
          continue;
        }
        if (eq.nspecies > 0 || eq.ncolor > 0) {
          if (shock_face_buf != nullptr) {
            for (int m = 0; m < n_faces; ++m) {
              shock_face_buf[m] = (shock_a_buf[m] != 0 || shock_a_buf[m + 1] != 0)
                                      ? std::uint8_t(1)
                                      : std::uint8_t(0);
            }
          }
          eval_species_row_cpu(gd, sp, 0, n_faces, j, k, 0, flx_a[eq.iD], flx_a, shock_face_buf);
        }
        if (sp.ppm_diffusion != 0) {
          apply_cw84_lapidus_row_cpu(gd, sp, 0, n_faces, j, k, 0, flx_a);
        }

        // Overwrite dU along axis 0 with -dt/(a*dx) * dF (FLOAT precision on MHD).
        const std::size_t row_du = static_cast<std::size_t>(act_x * (aj + act_y * ak));
        for (int f = 0; f < ntot; ++f) {
          if ((f == eq.iS2 && bf_vel[1] == nullptr) || (f == eq.iS3 && bf_vel[2] == nullptr)) {
            continue;
          }
          Real *du_dst = dU_buf + static_cast<std::size_t>(f) * du_stride + row_du;
          const Real *fr_arr = flx_a[f];
          if (eq.is_mhd) {
            for (int ai = 0; ai < act_x; ++ai) {
              du_dst[ai] = -static_cast<Real>((fr_arr[ai + 1] - fr_arr[ai]) * dtdx_d);
            }
          } else {
            for (int ai = 0; ai < act_x; ++ai) {
              du_dst[ai] = -(fr_arr[ai + 1] - fr_arr[ai]) * dtdx_r;
            }
          }
        }
        if (do_cons_grav) {
          Real *du_e = dU_buf + static_cast<std::size_t>(eq.iEtot) * du_stride + row_du;
          const Real *fd_arr = flx_a[eq.iD];
          for (int ai = 0; ai < act_x; ++ai) {
            du_e[ai] += eval_potential_grav_work_axis(gd, sp, 0, gd.start[0] + ai, j, k, Real(1.0),
                                                      Real(1.0), dtdx_d, dtdx_r, fd_arr[ai],
                                                      fd_arr[ai + 1]);
          }
        }

        if (gd.mctp_mass_flux[0] != nullptr) {
          Real *mf_row = gd.mctp_mass_flux[0] +
                         (static_cast<std::size_t>(k) * static_cast<std::size_t>(d1) +
                          static_cast<std::size_t>(j)) *
                             static_cast<std::size_t>(d0) +
                         static_cast<std::size_t>(gd.start[0]);
          const Real *fd_row = flx_a[eq.iD];
          const Real coef_x = sp.flux_coef * dtdx_r;
          for (int fi = 0; fi < n_faces; ++fi) {
            mf_row[fi] += coef_x * fd_row[fi];
          }
        }

        // Accumulate axis-0 AMR subgrid face registers under critical guard across rows.
        if (sp.flux_correction && !subfaces[0].empty()) {
#ifdef _OPENMP
#pragma omp critical(rk_subface_accum)
#endif
          for (const auto &sf : subfaces[0]) {
            if (aj < sf.start[1] || aj > sf.end[1] || ak < sf.start[2] || ak > sf.end[2]) {
              continue;
            }
            const std::size_t iflux = static_cast<std::size_t>(
                (ak - sf.start[2]) * sf.fdim[1] * sf.fdim[0] + (aj - sf.start[1]) * sf.fdim[0]);
            const std::size_t face_sz = static_cast<std::size_t>(sf.face_size);
            const Real coef_dtdx = sp.flux_coef * sf.dtdx;
            const int fl_i = sf.start[0];
            const int fr_i = sf.right_axis_idx;
            for (int rf = 0; rf < ntot; ++rf) {
              const int bf = gd.bf_map[rf];
              if (bf < 0 || bf >= sf.nbf) {
                continue;
              }
              const std::size_t dst_off = static_cast<std::size_t>(bf) * face_sz + iflux;
              sf.left_base[dst_off] += coef_dtdx * flx_a[rf][fl_i];
              sf.right_base[dst_off] += coef_dtdx * flx_a[rf][fr_i];
            }
          }
        }
      }
    }

    /* -------------------- Axes 1 & 2 (Y & Z sweeps, stride-1 along i!) -------------------- */
    for (int axis = 1; axis < gd.rank; ++axis) {
      const Real dtdx_r = static_cast<Real>(gd.dt / (gd.a * gd.cell_width[axis]));
      const FLOAT dtdx_d = gd.dt / (gd.a * gd.cell_width[axis]);
      const int s_dir = (axis == 1) ? d0 : plane;
      const int line_dim = gd.dims[axis];
      const int s_start = gd.start[axis];
      const int s_end = gd.end[axis];
      const int outer_axis = (axis == 1) ? 2 : 1;
      const int outer_start = gd.start[outer_axis];
      const int outer_end = gd.end[outer_axis];

      Real *ft_m1 = flat_buf;
      Real *ft_0 = (flat_buf != nullptr) ? (flat_buf + row_cap) : nullptr;
      Real *ft_p1 = (flat_buf != nullptr) ? (flat_buf + 2 * row_cap) : nullptr;
      Real *fl_row = (flat_buf != nullptr) ? (flat_buf + 3 * row_cap) : nullptr;

      int g_lo_a = 0, g_hi_a = line_dim - 1;
      populated_axis_bounds(gd, axis, g_lo_a, g_hi_a);
      const int eff_ga = (gd.eff_nghost > 0) ? gd.eff_nghost : s_start;

      // Evaluate unit-stride CW84 flattening factor for one transverse Y/Z slice.
      auto compute_ft_yz = [&](int k_coord, int j_coord, int dir_pos, Real *dst) noexcept {
        const int c_m2 = clamp_populated_pos(dir_pos - 2, g_lo_a, g_hi_a);
        const int c_m1 = clamp_populated_pos(dir_pos - 1, g_lo_a, g_hi_a);
        const int c_p1 = clamp_populated_pos(dir_pos + 1, g_lo_a, g_hi_a);
        const int c_p2 = clamp_populated_pos(dir_pos + 2, g_lo_a, g_hi_a);
        const std::size_t b0 = (static_cast<std::size_t>(k_coord) * static_cast<std::size_t>(d1) +
                                static_cast<std::size_t>(j_coord)) *
                                   static_cast<std::size_t>(d0) +
                               static_cast<std::size_t>(gd.start[0]);
        const std::size_t b_zero =
            b0 - static_cast<std::size_t>(dir_pos) * static_cast<std::size_t>(s_dir);
        const Real *pm2_p =
            p_slab + b_zero + static_cast<std::size_t>(c_m2) * static_cast<std::size_t>(s_dir);
        const Real *pm1_p =
            p_slab + b_zero + static_cast<std::size_t>(c_m1) * static_cast<std::size_t>(s_dir);
        const Real *pp1_p =
            p_slab + b_zero + static_cast<std::size_t>(c_p1) * static_cast<std::size_t>(s_dir);
        const Real *pp2_p =
            p_slab + b_zero + static_cast<std::size_t>(c_p2) * static_cast<std::size_t>(s_dir);
        const Real *vn_base = bf_vel[kRkCyclicMap[axis][0]];
        const Real *vm1_p = (vn_base != nullptr)
                                ? (vn_base + b_zero +
                                   static_cast<std::size_t>(c_m1) * static_cast<std::size_t>(s_dir))
                                : (zero_row + 2);
        const Real *vp1_p = (vn_base != nullptr)
                                ? (vn_base + b_zero +
                                   static_cast<std::size_t>(c_p1) * static_cast<std::size_t>(s_dir))
                                : (zero_row + 2);
        for (int ai = 0; ai < act_x; ++ai) {
          dst[ai] = hp::cw84_flattening_factor(pm2_p[ai], pm1_p[ai], pp1_p[ai], pp2_p[ai],
                                               vm1_p[ai], vp1_p[ai]);
        }
      };

      /* Runs a contiguous rolling-row tile pos in [pos_lo - 1 .. pos_hi + 1], updating
         disjoint active rows [pos_lo - s_start .. pos_hi - s_start] along `axis`. */
      auto run_yz_tile = [&](int outer, int pos_lo, int pos_hi, bool first_tile) noexcept {
        Real **ql_prev = ql_a;
        Real **ql_curr = ql_b;
        Real **flx_prev = flx_a;
        Real **flx_curr = flx_b;
        std::uint8_t *shk_prev = shock_a_buf;
        std::uint8_t *shk_curr = shock_b_buf;

        if (do_flat) {
          const int p_init = pos_lo - 1;
          const int j0 = (axis == 1) ? p_init : outer;
          const int k0 = (axis == 1) ? outer : p_init;
          compute_ft_yz(k0, j0, p_init, ft_0);
          if (p_init - 3 >= g_lo_a) {
            compute_ft_yz((axis == 1) ? outer : (p_init - 1), (axis == 1) ? (p_init - 1) : outer,
                          p_init - 1, ft_m1);
          } else {
            std::memcpy(ft_m1, ft_0, static_cast<std::size_t>(act_x) * sizeof(Real));
          }
        }

        for (int pos = pos_lo - 1; pos <= pos_hi + 1; ++pos) {
          const int j_c = (axis == 1) ? pos : outer;
          const int k_c = (axis == 1) ? outer : pos;
          const std::size_t row_cell =
              (static_cast<std::size_t>(k_c) * static_cast<std::size_t>(d1) +
               static_cast<std::size_t>(j_c)) *
                  static_cast<std::size_t>(d0) +
              static_cast<std::size_t>(gd.start[0]);

          // Bind 5-point rolling stencil pointers clamped to populated axis bounds.
          const Real *p0[kMaxRkCoreEq] = {}, *pm1[kMaxRkCoreEq] = {}, *pm2[kMaxRkCoreEq] = {};
          const Real *pp1[kMaxRkCoreEq] = {}, *pp2[kMaxRkCoreEq] = {};
          bind_swept_ptrs(axis, row_cell, p0);
          const std::size_t sd_zero =
              row_cell - static_cast<std::size_t>(pos) * static_cast<std::size_t>(s_dir);
          const std::size_t off_m1 =
              static_cast<std::size_t>(clamp_populated_pos(pos - 1, g_lo_a, g_hi_a)) *
              static_cast<std::size_t>(s_dir);
          const std::size_t off_m2 =
              static_cast<std::size_t>(clamp_populated_pos(pos - 2, g_lo_a, g_hi_a)) *
              static_cast<std::size_t>(s_dir);
          const std::size_t off_p1 =
              static_cast<std::size_t>(clamp_populated_pos(pos + 1, g_lo_a, g_hi_a)) *
              static_cast<std::size_t>(s_dir);
          const std::size_t off_p2 =
              static_cast<std::size_t>(clamp_populated_pos(pos + 2, g_lo_a, g_hi_a)) *
              static_cast<std::size_t>(s_dir);
          for (int f = 0; f < nc; ++f) {
            const bool is_z = (p0[f] == zero_row + 2);
            const Real *base_f = is_z ? nullptr : (p0[f] - row_cell + sd_zero);
            pm1[f] = is_z ? p0[f] : (base_f + off_m1);
            pm2[f] = is_z ? p0[f] : (base_f + off_m2);
            pp1[f] = is_z ? p0[f] : (base_f + off_p1);
            pp2[f] = is_z ? p0[f] : (base_f + off_p2);
          }

          // Advance 3-row flattening window and optionally evaluate PPM contact steepening.
          if (do_flat) {
            if (pos + 3 <= g_hi_a) {
              compute_ft_yz((axis == 1) ? outer : (pos + 1), (axis == 1) ? (pos + 1) : outer,
                            pos + 1, ft_p1);
            } else {
              std::memcpy(ft_p1, ft_0, static_cast<std::size_t>(act_x) * sizeof(Real));
            }
            const Real *pm1_p = pm1[1];
            const Real *pp1_p = pp1[1];
            const bool wall_fl = (eff_ga < 4 && (pos <= s_start || pos >= s_end));
            if (wall_fl) {
              std::memcpy(fl_row, ft_0, static_cast<std::size_t>(act_x) * sizeof(Real));
            } else {
              for (int ai = 0; ai < act_x; ++ai) {
                fl_row[ai] = enzo::max(ft_0[ai], (pp1_p[ai] < pm1_p[ai]) ? ft_p1[ai] : ft_m1[ai]);
              }
            }
            Real *tmp_ft = ft_m1;
            ft_m1 = ft_0;
            ft_0 = ft_p1;
            ft_p1 = tmp_ft;
          }
          if (do_steep && !(do_char && !eq.is_mhd)) {
            for (int ai = 0; ai < act_x; ++ai) {
              steep_buf[ai] = hp::ppm_steepen_eta(pm2[0][ai], pm1[0][ai], p0[0][ai], pp1[0][ai],
                                                  pp2[0][ai], pm1[1][ai], pp1[1][ai], sp.gamma);
            }
          }

          const Real h_phys_a = do_wb ? static_cast<Real>(gd.a * gd.cell_width[axis]) : Real(0.0);
          const Real *ga_base =
              do_wb ? (gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride) : nullptr;
          const Real *ga0 = do_wb ? (ga_base + row_cell) : nullptr;
          const Real *ga_zero = do_wb ? (ga_base + sd_zero) : nullptr;
          const Real *gam1 = do_wb ? (ga_zero + off_m1) : nullptr;
          const Real *gam2 = do_wb ? (ga_zero + off_m2) : nullptr;
          const Real *gap1 = do_wb ? (ga_zero + off_p1) : nullptr;
          const Real *gap2 = do_wb ? (ga_zero + off_p2) : nullptr;
          dispatch_reconstruct_row_cpu(recon, do_char, eq.is_mhd != 0, act_x, nc, pm2, pm1, p0, pp1,
                                       pp2, fl_row, steep_buf, ql_curr, qr_p, sp, shk_curr, gam2,
                                       gam1, ga0, gap1, gap2, h_phys_a);

          // Solve Riemann, species, and Lapidus fluxes at face between ql_prev and qr_p.
          const int local_f = pos - pos_lo;
          if (local_f >= 0) {
            const int f_idx = pos - s_start;
            const Real *ql_face[kMaxRkCoreEq] = {}, *qr_face[kMaxRkCoreEq] = {};
            for (int f = 0; f < nc; ++f) {
              ql_face[f] = ql_prev[f];
              qr_face[f] = qr_p[f];
            }
            if (do_carbuncle) {
              compute_carbuncle_row_cpu(gd, sp, p_slab, bf_vel, axis, act_x,
                                        (axis == 1) ? 0 : outer, (axis == 1) ? outer : 0, f_idx,
                                        carb_buf);
            }
            if (eval_riemann_row_cpu(act_x, axis, ql_face, qr_face, flx_curr, sp, carb_buf) != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              err_flag = 1;
              return;
            }
            if (eq.nspecies > 0 || eq.ncolor > 0) {
              if (shock_face_buf != nullptr) {
                for (int ai = 0; ai < act_x; ++ai) {
                  shock_face_buf[ai] =
                      (shk_prev[ai] != 0 || shk_curr[ai] != 0) ? std::uint8_t(1) : std::uint8_t(0);
                }
              }
              eval_species_row_cpu(gd, sp, axis, act_x, (axis == 1) ? 0 : outer,
                                   (axis == 1) ? outer : 0, f_idx, flx_curr[eq.iD], flx_curr,
                                   shock_face_buf);
            }
            if (sp.ppm_diffusion != 0) {
              apply_cw84_lapidus_row_cpu(gd, sp, axis, act_x, (axis == 1) ? 0 : outer,
                                         (axis == 1) ? outer : 0, f_idx, flx_curr);
            }

            // Subtract axis-1/2 flux difference into dU and accumulate MCTP face mass flux.
            if (local_f > 0) {
              const int aj_du = (axis == 1) ? (f_idx - 1) : (outer - gd.start[1]);
              const int ak_du = (axis == 1) ? (outer - gd.start[2]) : (f_idx - 1);
              const std::size_t row_du = static_cast<std::size_t>(act_x * (aj_du + act_y * ak_du));
              for (int f = 0; f < ntot; ++f) {
                if ((f == eq.iS2 && bf_vel[1] == nullptr) ||
                    (f == eq.iS3 && bf_vel[2] == nullptr)) {
                  continue;
                }
                Real *du_dst = dU_buf + static_cast<std::size_t>(f) * du_stride + row_du;
                const Real *fl_arr = flx_prev[f];
                const Real *fr_arr = flx_curr[f];
                if (eq.is_mhd) {
                  for (int ai = 0; ai < act_x; ++ai) {
                    du_dst[ai] -= static_cast<Real>((fr_arr[ai] - fl_arr[ai]) * dtdx_d);
                  }
                } else {
                  for (int ai = 0; ai < act_x; ++ai) {
                    du_dst[ai] -= (fr_arr[ai] - fl_arr[ai]) * dtdx_r;
                  }
                }
              }
              if (do_cons_grav) {
                Real *du_e = dU_buf + static_cast<std::size_t>(eq.iEtot) * du_stride + row_du;
                const Real *fd_l = flx_prev[eq.iD];
                const Real *fd_r = flx_curr[eq.iD];
                const int j_du = gd.start[1] + aj_du;
                const int k_du = gd.start[2] + ak_du;
                for (int ai = 0; ai < act_x; ++ai) {
                  du_e[ai] += eval_potential_grav_work_axis(gd, sp, axis, gd.start[0] + ai, j_du,
                                                            k_du, Real(1.0), Real(1.0), dtdx_d,
                                                            dtdx_r, fd_l[ai], fd_r[ai]);
                }
              }

              // Accumulate MCTP density mass flux on left face (and right face at s_end).
              if (gd.mctp_mass_flux[axis] != nullptr) {
                const int j_du = gd.start[1] + aj_du;
                const int k_du = gd.start[2] + ak_du;
                Real *mf_l = gd.mctp_mass_flux[axis] +
                             (static_cast<std::size_t>(k_du) * static_cast<std::size_t>(d1) +
                              static_cast<std::size_t>(j_du)) *
                                 static_cast<std::size_t>(d0) +
                             static_cast<std::size_t>(gd.start[0]);
                const Real *fd_l = flx_prev[eq.iD];
                const Real coef_a = sp.flux_coef * dtdx_r;
                for (int ai = 0; ai < act_x; ++ai) {
                  mf_l[ai] += coef_a * fd_l[ai];
                }
                if (pos - 1 == s_end) {
                  Real *mf_r = mf_l + static_cast<std::size_t>(s_dir);
                  const Real *fd_r = flx_curr[eq.iD];
                  for (int ai = 0; ai < act_x; ++ai) {
                    mf_r[ai] += coef_a * fd_r[ai];
                  }
                }
              }
            }

            // Update Y/Z AMR coarse-fine flux registers; first tile includes lower seam face.
            if (sp.flux_correction && !subfaces[axis].empty() && (first_tile || local_f > 0)) {
              const int o_act = outer - outer_start;
#ifdef _OPENMP
#pragma omp critical(rk_subface_accum)
#endif
              for (const auto &sf : subfaces[axis]) {
                const bool match_l = (f_idx == sf.start[axis]);
                const bool match_r = (f_idx == sf.right_axis_idx);
                if (!match_l && !match_r) {
                  continue;
                }
                if (o_act < sf.start[outer_axis] || o_act > sf.end[outer_axis]) {
                  continue;
                }
                const std::size_t face_sz = static_cast<std::size_t>(sf.face_size);
                const Real coef_dtdx = sp.flux_coef * sf.dtdx;
                const int base_iflux = (axis == 1)
                                           ? ((o_act - sf.start[2]) * sf.fdim[1] * sf.fdim[0])
                                           : ((o_act - sf.start[1]) * sf.fdim[0]);
                // Stream mapped fields along x into left/right subface flux register rows.
                for (int rf = 0; rf < ntot; ++rf) {
                  const int bf = gd.bf_map[rf];
                  if (bf < 0 || bf >= sf.nbf) {
                    continue;
                  }
                  const std::size_t f_off_b = static_cast<std::size_t>(bf) * face_sz;
                  const Real *f_row = flx_curr[rf];
                  for (int ai = sf.start[0]; ai <= sf.end[0]; ++ai) {
                    const std::size_t dst_off =
                        f_off_b + static_cast<std::size_t>(base_iflux + (ai - sf.start[0]));
                    const Real val = coef_dtdx * f_row[ai];
                    if (match_l) {
                      sf.left_base[dst_off] += val;
                    }
                    if (match_r) {
                      sf.right_base[dst_off] += val;
                    }
                  }
                }
              }
            }

            // Rotate rolling flux row buffers (current becomes previous for next face).
            Real **tmp_f = flx_prev;
            flx_prev = flx_curr;
            flx_curr = tmp_f;
          }

          Real **tmp_q = ql_prev;
          ql_prev = ql_curr;
          ql_curr = tmp_q;
          std::uint8_t *tmp_s = shk_prev;
          shk_prev = shk_curr;
          shk_curr = tmp_s;
        }
      };

      if (axis == 1 && outer_start == outer_end) {
        /* 2D Y-sweep: tile act_y into dynamic slabs so asymmetric shocks load-balance cleanly. */
#ifdef _OPENMP
        const int nthr = omp_get_num_threads();
        const int n_tiles =
            (nthr > 1 && act_y >= 16) ? enzo::max(nthr, enzo::min(act_y / 32, 2 * nthr)) : 1;
#else
        const int n_tiles = 1;
#endif
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int tile = 0; tile < n_tiles; ++tile) {
          const int aj_lo = (act_y * tile) / n_tiles;
          const int aj_hi = (act_y * (tile + 1)) / n_tiles;
          if (aj_lo < aj_hi) {
            run_yz_tile(outer_start, s_start + aj_lo, s_start + aj_hi - 1, tile == 0);
          }
        }
        // 3D Y-sweep or Z-sweep: parallelize across outer transverse index `outer`.
      } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int outer = outer_start; outer <= outer_end; ++outer) {
          run_yz_tile(outer, s_start, s_end, true);
        }
      }
    }

    // Optional fused ideal-gas primitive update reuses the same intra-grid OpenMP team.
    if (do_ideal_update && err_flag == 0) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int kj = 0; kj < n_rows_yz; ++kj) {
        const int ak = kj / act_y;
        const int aj = kj - ak * act_y;
        if (update_prim_ideal_hydro_row_cpu(gd, sp, dU_buf, aj, ak) != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          err_flag = 1;
        }
      }
    }
  }
  return (err_flag != 0) ? FAIL : SUCCESS;
}

/* Fast stride-1 primitive update for pure ideal-gas hydro without DE/species/colors. */
int update_prim_ideal_hydro_cpu(const RkGridDesc &gd, const RkStageParams &sp,
                                const Real *dU_buf) noexcept {
  const int act_y = gd.active[1];
  const int n_rows_yz = act_y * gd.active[2];
  int fail_flag = 0;
#ifdef _OPENMP
  const bool use_omp = (!omp_in_parallel()) && (omp_get_max_threads() > 1) &&
                       (gd.active_size >= 4096) && (n_rows_yz >= 16);
#pragma omp parallel for if (use_omp) schedule(static)
#endif
  for (int kj = 0; kj < n_rows_yz; ++kj) {
    const int ak = kj / act_y;
    const int aj = kj - ak * act_y;
    if (update_prim_ideal_hydro_row_cpu(gd, sp, dU_buf, aj, ak) != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
      fail_flag = 1;
    }
  }
  return fail_flag;
}

// Computes padded edge-EMF scratch count for one component given longitudinal pad_long.
inline std::size_t ct_edge_buf_count(const RkGridDesc &gd, int edim, int pad_long) noexcept {
  int lo[3] = {}, hi[3] = {};
  ct::ct_active_edge_bounds(gd, edim, pad_long, lo, hi);
  return static_cast<std::size_t>(hi[0] - lo[0] + 1) * static_cast<std::size_t>(hi[1] - lo[1] + 1) *
         static_cast<std::size_t>(hi[2] - lo[2] + 1);
}

// Restores staggered MagneticField[0..2] from OldMagneticField[0..2] and zeroes
// ElectricField[0..2] on fallback retry so the full Euler recovery step satisfies
// B^{n+1} = (sqrt(a^n) * B^n - curl(E_total)) / sqrt(a^{n+1}) identically.
inline void ct_restore_old_mag_and_zero_elec(grid *g, bool on_device) {
  if (on_device) {
    g->RequireOnDevice(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
    g->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    const std::size_t old_bytes = g->GetOldMHDSlabBytes();
    if (old_bytes > 0 && g->GetDeviceOldMHDSlab() != nullptr && g->GetDeviceMHDSlab() != nullptr) {
      enzo::device_pool::memcpy_d2d(g->GetDeviceMHDSlab(), g->GetDeviceOldMHDSlab(), old_bytes);
    }
    Real *d_mhd = g->GetDeviceMHDSlab();
    if (d_mhd != nullptr) {
      for (int f = 0; f < 3; ++f) {
        const int esz = g->GetElectricSize(f);
        if (esz > 0) {
          enzo::device_pool::zero_device_slab(d_mhd + g->GetMHDFieldOffset(3 + f),
                                              static_cast<std::size_t>(esz) * sizeof(Real));
        }
      }
    }
    return;
  }
  g->RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
  g->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
  for (int f = 0; f < 3; ++f) {
    Real *bf = g->GetMagneticFieldHost(f);
    const Real *obf = g->GetOldMagneticFieldHost(f);
    const int msz = g->GetMagneticSize(f);
    if (bf != nullptr && obf != nullptr && msz > 0) {
      std::memcpy(bf, obf, static_cast<std::size_t>(msz) * sizeof(Real));
    }
    Real *ef = g->GetElectricFieldHost(f);
    const int esz = g->GetElectricSize(f);
    if (ef != nullptr && esz > 0) {
      std::memset(ef, 0, static_cast<std::size_t>(esz) * sizeof(Real));
    }
  }
}

// Reverts a single grid's baryon fields, staggered CT magnetic/electric fields, dense-output
// slopes, and AMR subgrid flux registers back to their pre-step (t^n) state prior to a
// zero-order LLF fallback retry. Shared across CPU, GPU, and synchronized CT component retries.
inline void revert_grid_for_rk_fallback(grid *g, bool is_mhd_ct, bool on_device, int nsub,
                                        fluxes *const *sf) {
  g->InvalidateDenseOutputSlopes();
  g->CopyOldBaryonFieldToBaryonField();
  if (is_mhd_ct) {
    ct_restore_old_mag_and_zero_elec(g, on_device);
  }
  if (sf != nullptr && nsub > 0) {
    g->ZeroFluxes(const_cast<fluxes **>(sf), nsub);
  }
}

ENZO_BEGIN_DECLARE_TARGET
// Populates one padded CT face-EMF entry (f_a, p_t1, p_t2) along `axis` by reading active
// faces straight from `d_flux` or evaluating the thin transverse halo strip directly via
// eval_interface_core_flux[_transverse]. Zero redundant solves on interior active faces.
inline void populate_one_ct_face_emf(const RkGridDesc &gd, const RkStageParams &sp, int axis,
                                     int f_a, int p_t1, int p_t2, const Real *d_flux,
                                     Real *ct_emf_buf, std::int32_t *d_grid_fail_slot) noexcept {
  const auto &eq = sp.eq;
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  const int b_idx[3] = {eq.iBx, eq.iBy, eq.iBz};
  const int ib_t1 = b_idx[t1_a];
  const int ib_t2 = b_idx[t2_a];
  const bool in_act1 = (p_t1 >= gd.start[t1_a] && p_t1 <= gd.end[t1_a]);
  const bool in_act2 = (p_t2 >= gd.start[t2_a] && p_t2 <= gd.end[t2_a]);
  if (in_act1 && in_act2) {
    int fc[3] = {0, 0, 0};
    fc[axis] = f_a;
    fc[t1_a] = p_t1 - gd.start[t1_a];
    fc[t2_a] = p_t2 - gd.start[t2_a];
    const std::size_t iflux =
        static_cast<std::size_t>(fc[0]) +
        static_cast<std::size_t>(gd.flux_dims[0]) *
            (static_cast<std::size_t>(fc[1]) +
             static_cast<std::size_t>(gd.flux_dims[1]) * static_cast<std::size_t>(fc[2]));
    const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
    const Real *src = d_flux + gd.flux_offset + iflux;
    ct::store_ct_face_emf(gd, axis, f_a, p_t1, p_t2, src[static_cast<std::size_t>(eq.iD) * fstride],
                          src[static_cast<std::size_t>(ib_t1) * fstride],
                          src[static_cast<std::size_t>(ib_t2) * fstride], ct_emf_buf);
    return;
  }
  // Thin transverse halo face outside active flux buffer: evaluate directly.
  int base[3] = {0, 0, 0};
  base[t1_a] = p_t1;
  base[t2_a] = p_t2;
  Real core_flux[kMaxRkCoreEq] = {};
  bool force_plm = false;
  const bool use_trans = (sp.fallback == 0) && (sp.use_transverse_lap != 0) && (gd.rank >= 2) &&
                         (sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5);
  const int err = use_trans
                      ? eval_interface_core_flux_transverse(gd, base[0], base[1], base[2], axis,
                                                            f_a, sp, core_flux, &force_plm)
                      : eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_a, sp,
                                                 core_flux, &force_plm);
  if (err != 0 && d_grid_fail_slot != nullptr) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
    *d_grid_fail_slot = 1;
  }
  ct::store_ct_face_emf(gd, axis, f_a, p_t1, p_t2, core_flux[eq.iD], core_flux[ib_t1],
                        core_flux[ib_t2], ct_emf_buf);
}
ENZO_END_DECLARE_TARGET

/* Host-side per-grid CPU solver (supports UseSGSModel & UseMagneticSupernovaFeedback). */
int run_single_grid_cpu(grid *g, const RkStageParams &sp, int level, int nsub,
                        fluxes *const *sflux) {
  const bool is_mhd = (sp.eq.is_mhd != 0);
  const bool is_mhd_ct = (sp.eq.is_mhd_ct != 0);
  if (sp.stage == sp.final_stage && is_mhd && !is_mhd_ct && StellarWindFeedback) {
    g->ReduceWindBoundary();
  }

  RkGridDesc gd{};
  std::vector<RkSubgridFaceDesc> subfaces[3];
  if (!populate_grid_desc(g, sp, level, /*on_device=*/false, gd, subfaces, 0, nsub, sflux)) {
    return FAIL;
  }

  enzo::ScratchScope sc;
  const int act_x = gd.active[0];
  const int act_y = gd.active[1];
  const int eff_recon = (sp.fallback > 0) ? ZERO : sp.recon;
  const int min_ghost = (eff_recon == ZERO) ? 1 : ((eff_recon == PLM) ? 2 : 3);
  const bool use_fast_sweeps = (!is_mhd_ct) && (sp.coordinate == Cartesian) &&
                               (sp.use_transverse_lap == 0 || gd.rank < 2 ||
                                (eff_recon != WENO5 && eff_recon != PPM5 && eff_recon != MP5)) &&
                               (sp.cons_plm == 0) && (sp.nghost >= min_ghost) &&
                               (gd.eff_nghost >= min_ghost);

  // Determine eligibility for fast Cartesian rolling sweeps, cell sources, and fused update.
  const bool has_cell_sources =
      (sp.eq.dual_energy != 0) || (is_mhd && sp.eq.cr_model != 0) || (sp.coordinate != Cartesian) ||
      (is_mhd && sp.has_gas_drag != 0) ||
      (sp.has_gravity_src != 0 && gd.has_accel != 0 && gd.accel_slab != nullptr) ||
      (sp.conservative_grav_energy != 0 && gd.pot_slab != nullptr) ||
      (is_mhd && !is_mhd_ct && sp.comoving != 0) || (sp.has_driving != 0 && gd.drive_map[0] >= 0) ||
      (sp.has_shearing != 0 && sp.shearing_dir >= 0 && sp.shearing_other_dir >= 0);
  const bool has_host_hooks =
      (UseSGSModel != 0) || (is_mhd && !is_mhd_ct && UseMagneticSupernovaFeedback != 0);
  const bool has_fofc = (sp.use_fofc != 0 && sp.fallback == 0);
  const bool use_fast_update = (!is_mhd) && (sp.eq.dual_energy == 0) && (sp.eos_p.eos_type == 0) &&
                               (sp.eq.nspecies == 0) && (sp.eq.ncolor == 0) &&
                               (sp.multispecies == 0) && (sp.time_stepping != 4);
  const bool fuse_ideal_update = use_fast_sweeps && use_fast_update && !has_cell_sources &&
                                 !has_host_hooks && !has_fofc && (sp.record_dense_output == 0);

  Real *dU_buf = sc.alloc<Real>(static_cast<std::size_t>(sp.eq.ntotal) *
                                static_cast<std::size_t>(gd.active_size));
  Real *ct_emf_buf = nullptr;
  Real *ct_ept_buf = nullptr;
  Real *ct_estage_buf = nullptr;
  const int ct_pt_pad_long = (is_mhd_ct && sp.ct_method == CT_FourthOrder && sp.fallback == 0 &&
                              sp.use_transverse_lap == 0)
                                 ? 1
                                 : 0;
  if (is_mhd_ct) {
    // Zero accumulated ElectricField on stage 0 (or any fallback recovery).
    if (sp.stage == 0 || sp.fallback > 0) {
      for (int f = 0; f < 3; ++f) {
        if (gd.elec_slab[f] != nullptr && gd.elec_size[f] > 0) {
          std::memset(gd.elec_slab[f], 0, static_cast<std::size_t>(gd.elec_size[f]) * sizeof(Real));
        }
      }
    }
    std::size_t emf_tot = 0;
    for (int ax = 0; ax < gd.rank; ++ax) {
      gd.ct_emf_offset[ax] = emf_tot;
      emf_tot += std::size_t(3) * static_cast<std::size_t>(gd.ct_emf_size[ax]);
    }
    std::size_t e_tot = 0;
    for (int edim = 0; edim < 3; ++edim) {
      gd.ct_estage_offset[edim] = e_tot;
      e_tot += ct_edge_buf_count(gd, edim, ct_pt_pad_long);
    }
    ct_emf_buf = sc.alloc<Real>(emf_tot > 0 ? emf_tot : std::size_t(1));
    ct_ept_buf = sc.alloc<Real>(e_tot > 0 ? e_tot : std::size_t(1));
    ct_estage_buf = sc.alloc<Real>(e_tot > 0 ? e_tot : std::size_t(1));
  }

  if (use_fast_sweeps) {
    if (run_cartesian_sweeps_cpu_fast(gd, sp, subfaces, dU_buf, sc, fuse_ideal_update) == FAIL) {
      return FAIL;
    }
    if (fuse_ideal_update) {
      return SUCCESS;
    }
    // General fallback path (non-Cartesian, transverse WENO5/PPM5/MP5, cons PLM, or thin halos).
  } else {
    std::memset(dU_buf, 0,
                static_cast<std::size_t>(sp.eq.ntotal) * static_cast<std::size_t>(gd.active_size) *
                    sizeof(Real));
    Real *flux_buf = sc.alloc_zeroed<Real>(static_cast<std::size_t>(sp.eq.ntotal) *
                                           static_cast<std::size_t>(gd.flux_size));
#ifdef _OPENMP
    const bool use_slow_omp =
        (!omp_in_parallel()) && (omp_get_max_threads() > 1) && (gd.active_size >= 1024);
#endif
    for (int axis = 0; axis < gd.rank; ++axis) {
      const int t1_a = (axis + 1) % 3;
      const int t2_a = (axis + 2) % 3;
      const int nt1 = gd.active[t1_a];
      const int nt2 = gd.active[t2_a];
      const int n_faces = gd.active[axis] + 1;
      std::int32_t err_f = 0;
#ifdef _OPENMP
#pragma omp parallel for if (use_slow_omp) collapse(2) schedule(dynamic, 4)
#endif
      for (int o2 = 0; o2 < nt2; ++o2) {
        for (int o1 = 0; o1 < nt1; ++o1) {
          const int t1 = gd.start[t1_a] + o1;
          const int t2 = gd.start[t2_a] + o2;
          for (int f_idx = 0; f_idx < n_faces; ++f_idx) {
            compute_one_rk_face(gd, sp, axis, f_idx, t1, t2, flux_buf, &err_f);
          }
        }
      }
      if (err_f != 0) {
        return FAIL;
      }
      // Accumulate axis flux divergence into dU_buf and update AMR coarse-fine flux registers.
#ifdef _OPENMP
#pragma omp parallel for if (use_slow_omp) collapse(2) schedule(static)
#endif
      for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
        for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
          for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
            const std::size_t aidx = static_cast<std::size_t>(
                (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
            accumulate_axis_divergence(gd, sp, axis, i, j, k, aidx, flux_buf, dU_buf);
          }
        }
      }
      if (FluxCorrection) {
        for (const auto &sf : subfaces[axis]) {
          accumulate_subgrid_face_flux(gd, sf, sp, flux_buf);
        }
      }
      // Populate padded CT face-EMF buffer (reusing active flux_buf entries).
      if (is_mhd_ct) {
        const int pad1 = (t1_a < gd.rank) ? gd.ct_emf_pad : 0;
        const int pad2 = (t2_a < gd.rank) ? gd.ct_emf_pad : 0;
        const int nt1_p = gd.active[t1_a] + 2 * pad1;
        const int nt2_p = gd.active[t2_a] + 2 * pad2;
        std::int32_t err_ct_f = 0;
#ifdef _OPENMP
#pragma omp parallel for if (use_slow_omp) collapse(2) schedule(static)
#endif
        for (int o2 = 0; o2 < nt2_p; ++o2) {
          for (int o1 = 0; o1 < nt1_p; ++o1) {
            const int p1 = gd.start[t1_a] - pad1 + o1;
            const int p2 = gd.start[t2_a] - pad2 + o2;
            for (int f_a = 0; f_a < n_faces; ++f_a) {
              populate_one_ct_face_emf(gd, sp, axis, f_a, p1, p2, flux_buf, ct_emf_buf, &err_ct_f);
            }
          }
        }
        if (err_ct_f != 0) {
          return FAIL;
        }
      }
    }
  }

  if (has_cell_sources) {
#ifdef _OPENMP
    const bool use_src_omp =
        (!omp_in_parallel()) && (omp_get_max_threads() > 1) && (gd.active_size >= 4096);
#pragma omp parallel for if (use_src_omp) collapse(2) schedule(static)
#endif
    for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
      for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
        for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
          const std::size_t aidx = static_cast<std::size_t>(
              (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
          apply_cell_source_terms(gd, i, j, k, sp, dU_buf, aidx);
        }
      }
    }
  }

  // Reconstruct CT stage edge EMFs while baryon_slab and mag_slab still hold untouched stage-input
  // (v^(s), B^(s)); defer ElectricField accumulation, staggered B update, and B1..B3 re-centering
  // until after FOFC so apply_fofc_face_delta subtracts exact F_HO(B^(s)).
  if (is_mhd_ct) {
    for (int edim = 0; edim < 3; ++edim) {
      int lo[3] = {}, hi[3] = {};
      ct::ct_active_edge_bounds(gd, edim, ct_pt_pad_long, lo, hi);
      for (int k = lo[2]; k <= hi[2]; ++k) {
        for (int j = lo[1]; j <= hi[1]; ++j) {
          for (int i = lo[0]; i <= hi[0]; ++i) {
            const std::size_t eidx = ct::ct_edge_buf_index(lo, hi, i, j, k);
            ct_ept_buf[gd.ct_estage_offset[edim] + eidx] =
                ct::compute_ct_edge_emf_pt(gd, sp, edim, i, j, k, ct_emf_buf);
          }
        }
      }
    }
    for (int edim = 0; edim < 3; ++edim) {
      int lo[3] = {}, hi[3] = {};
      ct::ct_active_edge_bounds(gd, edim, 0, lo, hi);
      for (int k = lo[2]; k <= hi[2]; ++k) {
        for (int j = lo[1]; j <= hi[1]; ++j) {
          for (int i = lo[0]; i <= hi[0]; ++i) {
            ct::finalize_ct_edge_emf(gd, sp, edim, i, j, k, ct_pt_pad_long, ct_ept_buf,
                                     ct_estage_buf);
          }
        }
      }
    }
  }

  /* Rare host-only source-term hooks (SGS / magnetic SN feedback). */
  if (UseSGSModel || (is_mhd && UseMagneticSupernovaFeedback)) {
    std::vector<Real *> dU_ptrs(static_cast<std::size_t>(sp.eq.ntotal));
    for (int f = 0; f < sp.eq.ntotal; ++f) {
      dU_ptrs[static_cast<std::size_t>(f)] =
          dU_buf + static_cast<std::size_t>(f) * static_cast<std::size_t>(gd.active_size);
    }
    // SGS turbulence model: compute filtered fields, Jacobians, and mixed subgrid terms.
    if (UseSGSModel) {
      if (SGSFilterWidth > 1.0) {
        if (g->SGSUtil_FilterFields() == FAIL) {
          return FAIL;
        }
        if (SGSNeedJacobians) {
          if (g->SGSUtil_ComputeJacobian(g->JacVel, g->FilteredFields[1], g->FilteredFields[2],
                                         g->FilteredFields[3]) == FAIL) {
            return FAIL;
          }
          if (is_mhd &&
              g->SGSUtil_ComputeJacobian(g->JacB, g->FilteredFields[4], g->FilteredFields[5],
                                         g->FilteredFields[6]) == FAIL) {
            return FAIL;
          }
        }
        if (SGSNeedMixedFilteredQuantities && g->SGSUtil_ComputeMixedFilteredQuantities() == FAIL) {
          return FAIL;
        }
        // Unfiltered SGS path: compute velocity and B-field Jacobians on baryon slab.
      } else {
        Real *bf_v1 =
            gd.baryon_slab + static_cast<std::size_t>(gd.bf_map[sp.eq.ivx]) * gd.baryon_stride;
        Real *bf_v2 = (gd.bf_map[sp.eq.ivy] >= 0)
                          ? (gd.baryon_slab +
                             static_cast<std::size_t>(gd.bf_map[sp.eq.ivy]) * gd.baryon_stride)
                          : nullptr;
        Real *bf_v3 = (gd.bf_map[sp.eq.ivz] >= 0)
                          ? (gd.baryon_slab +
                             static_cast<std::size_t>(gd.bf_map[sp.eq.ivz]) * gd.baryon_stride)
                          : nullptr;
        if (g->SGSUtil_ComputeJacobian(g->JacVel, bf_v1, bf_v2, bf_v3) == FAIL) {
          return FAIL;
        }
        if (is_mhd) {
          Real *bf_b1 =
              gd.baryon_slab + static_cast<std::size_t>(gd.bf_map[sp.eq.iBx]) * gd.baryon_stride;
          Real *bf_b2 =
              gd.baryon_slab + static_cast<std::size_t>(gd.bf_map[sp.eq.iBy]) * gd.baryon_stride;
          Real *bf_b3 =
              gd.baryon_slab + static_cast<std::size_t>(gd.bf_map[sp.eq.iBz]) * gd.baryon_stride;
          if (g->SGSUtil_ComputeJacobian(g->JacB, bf_b1, bf_b2, bf_b3) == FAIL) {
            return FAIL;
          }
        }
      }
      if (g->SGS_AddMomentumTerms(dU_ptrs.data()) == FAIL) {
        return FAIL;
      }
      if (is_mhd && g->SGS_AddEMFTerms(dU_ptrs.data()) == FAIL) {
        return FAIL;
      }
    }
    // Magnetic supernova feedback: convert pc radius to code length and deposit dB/dUtot.
    if (is_mhd && UseMagneticSupernovaFeedback) {
      Real denu = 1, lenu = 1, tempu = 1, tu = 1, velu = 1;
      if (GetUnits(&denu, &lenu, &tempu, &tu, &velu, g->ReturnTime()) == FAIL) {
        return FAIL;
      }
      const Real sn_radius = MagneticSupernovaRadius * pc_cm / lenu;
      const int ncx =
          static_cast<int>((sn_radius - Real(0.5) * gd.cell_width[0]) / gd.cell_width[0]);
      const int ncy =
          (gd.rank > 1)
              ? static_cast<int>((sn_radius - Real(0.5) * gd.cell_width[1]) / gd.cell_width[1])
              : 0;
      const int ncz =
          (gd.rank > 2)
              ? static_cast<int>((sn_radius - Real(0.5) * gd.cell_width[2]) / gd.cell_width[2])
              : 0;
      // Stamp each active supernova kernel clipped to this grid's active cell bounds.
      for (auto &sn : g->MagneticSupernovaList) {
        const int ci = static_cast<int>((sn.getPosition()[0] - gd.left_edge[0]) / gd.cell_width[0]);
        const int cj =
            (gd.rank > 1)
                ? static_cast<int>((sn.getPosition()[1] - gd.left_edge[1]) / gd.cell_width[1])
                : gd.start[1];
        const int ck =
            (gd.rank > 2)
                ? static_cast<int>((sn.getPosition()[2] - gd.left_edge[2]) / gd.cell_width[2])
                : gd.start[2];
        for (int k = ck - ncz; k <= ck + ncz; ++k) {
          for (int j = cj - ncy; j <= cj + ncy; ++j) {
            for (int i = ci - ncx; i <= ci + ncx; ++i) {
              if (k >= gd.start[2] && k <= gd.end[2] && j >= gd.start[1] && j <= gd.end[1] &&
                  i >= gd.start[0] && i <= gd.end[0]) {
                const Real dx_s = static_cast<Real>(gd.cell_width[0]) * static_cast<Real>(i - ci);
                const Real dy_s =
                    (gd.rank > 1)
                        ? (static_cast<Real>(gd.cell_width[1]) * static_cast<Real>(j - cj))
                        : Real(0.0);
                const Real dz_s =
                    (gd.rank > 2)
                        ? (static_cast<Real>(gd.cell_width[2]) * static_cast<Real>(k - ck))
                        : Real(0.0);
                const snsf_source_terms S = sn.getSourceTerms(dx_s, dy_s, dz_s, g->ReturnTime());
                const int n =
                    (i - gd.start[0]) + ((j - gd.start[1]) + (k - gd.start[2]) * act_y) * act_x;
                dU_ptrs[sp.eq.iBx][n] += S.dbx * gd.dt;
                dU_ptrs[sp.eq.iBy][n] += S.dby * gd.dt;
                dU_ptrs[sp.eq.iBz][n] += S.dbz * gd.dt;
                dU_ptrs[sp.eq.iEtot][n] += S.dUtot * gd.dt;
              }
            }
          }
        }
      }
    }
  }

  // Optional a posteriori First-Order Flux Correction (Clain et al. 2011; Dumbser et al. 2014).
  // Restrict face mutations to interior faces (0 < f_idx < gd.active[axis]) so abutting
  // sibling/MPI grids never apply asymmetric one-sided fluxes across shared seams, and run up to
  // 2 troubled-mask passes to resolve neighbor cascades without double-applying dF.
  if (sp.use_fofc != 0 && sp.fallback == 0) {
    std::int32_t *troubled =
        sc.alloc_zeroed<std::int32_t>(static_cast<std::size_t>(gd.active_size));
    const RkStageParams sp_lo = make_fofc_low_order_params(sp);
    for (int fofc_pass = 1; fofc_pass <= 2; ++fofc_pass) {
      int any_new = 0;
      for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
        for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
          for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
            const std::size_t aidx = static_cast<std::size_t>(
                (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
            if (troubled[aidx] != 0) {
              continue;
            }
            const std::size_t ig =
                (static_cast<std::size_t>(k) * static_cast<std::size_t>(gd.dims[1]) +
                 static_cast<std::size_t>(j)) *
                    static_cast<std::size_t>(gd.dims[0]) +
                static_cast<std::size_t>(i);
            if (check_fofc_cell(gd, ig, aidx, sp, dU_buf) != 0) {
              troubled[aidx] = fofc_pass;
              any_new = 1;
            }
          }
        }
      }
      if (any_new == 0) {
        break;
      }
      for (int axis = 0; axis < gd.rank; ++axis) {
        const int t1_a = (axis + 1) % 3;
        const int t2_a = (axis + 2) % 3;
        const int nt1 = gd.active[t1_a];
        const int nt2 = gd.active[t2_a];
        const int n_faces = gd.active[axis] + 1;
        const RkSubgridFaceDesc *sfd = subfaces[axis].empty() ? nullptr : subfaces[axis].data();
        for (int o2 = 0; o2 < nt2; ++o2) {
          for (int o1 = 0; o1 < nt1; ++o1) {
            const int t1 = gd.start[t1_a] + o1;
            const int t2 = gd.start[t2_a] + o2;
            // Apply FOFC delta on interior faces touching newly troubled cells not corrected earlier.
            for (int f_idx = 1; f_idx < n_faces - 1; ++f_idx) {
              int cl[3] = {0, 0, 0};
              cl[axis] = f_idx - 1;
              cl[t1_a] = o1;
              cl[t2_a] = o2;
              int cr[3] = {cl[0], cl[1], cl[2]};
              cr[axis] = f_idx;
              const std::int32_t ml =
                  troubled[static_cast<std::size_t>(cl[0] + act_x * (cl[1] + act_y * cl[2]))];
              const std::int32_t mr =
                  troubled[static_cast<std::size_t>(cr[0] + act_x * (cr[1] + act_y * cr[2]))];
              const bool already_done = (ml > 0 && ml < fofc_pass) || (mr > 0 && mr < fofc_pass);
              const bool newly_troubled = (ml == fofc_pass) || (mr == fofc_pass);
              if (!already_done && newly_troubled) {
                apply_fofc_face_delta(gd, sp, sp_lo, axis, f_idx, t1, t2, dU_buf, sfd);
              }
            }
          }
        }
      }
    }
  }

  // Accumulate continuous RK dense-output endpoint slopes before CT re-centering or prim update.
  if (sp.record_dense_output != 0 && gd.dense_s0_slab != nullptr && gd.dense_s1_slab != nullptr) {
#ifdef _OPENMP
    const bool use_do_omp =
        (!omp_in_parallel()) && (omp_get_max_threads() > 1) && (gd.active_size >= 4096);
#pragma omp parallel for if (use_do_omp) collapse(2) schedule(static)
#endif
    for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
      for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
        for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
          const std::size_t ig =
              (static_cast<std::size_t>(k) * static_cast<std::size_t>(gd.dims[1]) +
               static_cast<std::size_t>(j)) *
                  static_cast<std::size_t>(gd.dims[0]) +
              static_cast<std::size_t>(i);
          const std::size_t aidx = static_cast<std::size_t>(
              (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
          accumulate_dense_output_cell(gd, ig, aidx, sp, dU_buf);
        }
      }
    }
    g->MarkDenseOutputSlopesHostModified();
  }

  // Commit CT ElectricField accumulation, staggered MagneticField curl update, and B1..B3
  // re-centering after FOFC finishes and before update_prim_cell reads post-stage B^(s+1).
  if (is_mhd_ct) {
    const bool use_4th_ct = (sp.ct_method == CT_FourthOrder && sp.fallback == 0);
    for (int edim = 0; edim < 3; ++edim) {
      int lo[3] = {}, hi[3] = {};
      ct::ct_active_edge_bounds(gd, edim, 0, lo, hi);
      for (int k = lo[2]; k <= hi[2]; ++k) {
        for (int j = lo[1]; j <= hi[1]; ++j) {
          for (int i = lo[0]; i <= hi[0]; ++i) {
            ct::accum_ct_edge_emf_to_elec(gd, sp, edim, i, j, k, ct_estage_buf);
          }
        }
      }
    }
    // Update staggered face magnetic fields via curl of stage EMF, then re-center B1..B3.
    int err_ct = 0;
    for (int dimX = 0; dimX < 3; ++dimX) {
      if (gd.rank == 1 && dimX == 0) {
        continue;
      }
      const int hi0 = gd.end[0] + ((dimX == 0 && gd.rank >= 1) ? 1 : 0);
      const int hi1 = gd.end[1] + ((dimX == 1 && gd.rank >= 2) ? 1 : 0);
      const int hi2 = gd.end[2] + ((dimX == 2 && gd.rank >= 3) ? 1 : 0);
      for (int k = gd.start[2]; k <= hi2; ++k) {
        for (int j = gd.start[1]; j <= hi1; ++j) {
          for (int i = gd.start[0]; i <= hi0; ++i) {
            if (ct::update_staggered_mag_field_ct_cell(gd, sp, dimX, i, j, k, ct_estage_buf) != 0) {
              err_ct = 1;
            }
          }
        }
      }
    }
    if (err_ct != 0) {
      return FAIL;
    }
    if (sp.record_dense_output != 0 && g->HasValidDenseMagSlopes()) {
      g->MarkDenseMagSlopesHostModified();
    }
    const int f_b1 = gd.bf_map[sp.eq.iBx];
    const int f_b2 = gd.bf_map[sp.eq.iBy];
    const int f_b3 = gd.bf_map[sp.eq.iBz];
    Real *bslab = gd.baryon_slab;
    const std::size_t fs = gd.baryon_stride;
    for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
      for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
        for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
          Real bx = Real(0.0), by = Real(0.0), bz = Real(0.0);
          ct::center_mag_field_ct_cell(gd, i, j, k, use_4th_ct, bx, by, bz);
          const std::size_t ig = ct::cell_index_ct(gd, i, j, k);
          bslab[static_cast<std::size_t>(f_b1) * fs + ig] = bx;
          bslab[static_cast<std::size_t>(f_b2) * fs + ig] = by;
          bslab[static_cast<std::size_t>(f_b3) * fs + ig] = bz;
        }
      }
    }
  }

  // Finalize stage primitive variables (fast ideal-gas row loop or general cell updater).
  int fail_flag = 0;
  if (use_fast_update) {
    fail_flag = update_prim_ideal_hydro_cpu(gd, sp, dU_buf);
  } else {
#ifdef _OPENMP
    const bool use_upd_omp =
        (!omp_in_parallel()) && (omp_get_max_threads() > 1) && (gd.active_size >= 4096);
#pragma omp parallel for if (use_upd_omp) collapse(2) schedule(static)
#endif
    for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
      for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
        for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
          const std::size_t ig =
              (static_cast<std::size_t>(k) * static_cast<std::size_t>(gd.dims[1]) +
               static_cast<std::size_t>(j)) *
                  static_cast<std::size_t>(gd.dims[0]) +
              static_cast<std::size_t>(i);
          const std::size_t aidx = static_cast<std::size_t>(
              (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
          if (update_prim_cell(gd, ig, aidx, sp, dU_buf) != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            fail_flag = 1;
            break;
          }
        }
      }
    }
  }

  if (fail_flag) {
    return FAIL;
  }
  return SUCCESS;
}

// Updates global CurrentMaximumDensity across rank-local grids when density-triggered outputs
// or stopping conditions are active. Uses a device-resident reduction(max) when `on_device`
// is true and metal-enriched stopping is disabled (avoiding D2H field copies); otherwise
// delegates to UpdateMaxDensityDiagnosticsHost. Density is in code units.
void update_max_density_diagnostics_batch(grid *const grids[], int ngrids,
                                          [[maybe_unused]] bool on_device) {
  if (OutputOnDensity != 1 && StopFirstTimeAtDensity <= 0.0 &&
      StopFirstTimeAtMetalEnrichedDensity <= 0.0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && StopFirstTimeAtMetalEnrichedDensity <= 0.0) {
    enzo::exec::detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    Real max_d = CurrentMaximumDensity;
    for (int gi = 0; gi < ngrids; ++gi) {
      grid *g = grids[gi];
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *d_slab = g->GetDeviceBaryonSlab();
      int dens_f = -1, ge_f = -1, v1_f = -1, v2_f = -1, v3_f = -1, te_f = -1;
      g->IdentifyPhysicalQuantities(dens_f, ge_f, v1_f, v2_f, v3_f, te_f);
      if (d_slab == nullptr || dens_f < 0) {
        continue;
      }
      // Reduce padded density slab directly on device to avoid D2H staging of baryon fields.
      const Real *d_rho = d_slab + static_cast<std::size_t>(dens_f) *
                                       static_cast<std::size_t>(g->GetBaryonFieldStride());
      const int sz = g->GetGridSize();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_rho) reduction(max : max_d)
      for (int i = 0; i < sz; ++i) {
        if (d_rho[i] > max_d) {
          max_d = d_rho[i];
        }
      }
    }
    CurrentMaximumDensity = max_d;
    return;
  }
#endif
  enzo::ScratchScope sc;
  for (int gi = 0; gi < ngrids; ++gi) {
    grid *g = grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->UpdateMaxDensityDiagnosticsHost(sc);
  }
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
// Launches specialized GPU face-flux kernels over `total_fc` flattened faces across `ng` grids
// along `axis`. `mode_filter == 1` executes asynchronously (`nowait depend(inout : *dep_tok)`)
// on strictly interior faces to overlap MPI halo exchanges; `mode_filter == 0/2` runs
// synchronously over all or boundary/subface faces.
template <bool IsMHD, int ReconMode, int RiemannMode, bool CharProj = false>
void launch_gpu_rk_faces_spec(int dev, int ng, int axis, int mode_filter, int stencil_r,
                              std::size_t total_fc, const RkStageParams *d_sp,
                              const RkGridDesc *d_descs, const std::size_t *d_flux_offs,
                              Real *d_flux, std::int32_t *d_grid_fail,
                              std::uint8_t *dep_tok) noexcept {
  // Async interior-only kernel overlapping GPU face fluxes with MPI ghost-zone communication.
  if (mode_filter == 1 && dep_tok != nullptr) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_flux_offs, d_flux, d_grid_fail) nowait depend(inout : *dep_tok)
    for (std::size_t idx = 0; idx < total_fc; ++idx) {
      const int g = find_segment_rk(d_flux_offs, ng, idx);
      const RkGridDesc &gd = d_descs[g];
      if (axis >= gd.rank) {
        continue;
      }
      const std::size_t local = idx - gd.flux_cell_offset;
      const int fx0 = gd.flux_dims[0];
      const int fx1 = gd.flux_dims[1];
      const int fc2 = static_cast<int>(local / static_cast<std::size_t>(fx0 * fx1));
      const int rem = static_cast<int>(local - static_cast<std::size_t>(fc2) * fx0 * fx1);
      const int fc1 = rem / fx0;
      const int fc0 = rem - fc1 * fx0;
      const int fcoords[3] = {fc0, fc1, fc2};
      const int t1_a = (axis + 1) % 3;
      const int t2_a = (axis + 2) % 3;
      if (fcoords[t1_a] >= gd.active[t1_a] || fcoords[t2_a] >= gd.active[t2_a]) {
        continue;
      }
      const int t1 = gd.start[t1_a] + fcoords[t1_a];
      const int t2 = gd.start[t2_a] + fcoords[t2_a];
      if (!is_face_for_interior_cells(gd, axis, fcoords[axis], t1, t2, stencil_r)) {
        continue;
      }
      compute_one_rk_face_fast<IsMHD, ReconMode, RiemannMode, CharProj>(
          gd, *d_sp, axis, fcoords[axis], t1, t2, d_flux, &d_grid_fail[g]);
    }
    return;
  }
  // Synchronous kernel for full-grid (mode_filter == 0) or boundary/subface (mode_filter == 2).
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_flux_offs, d_flux, d_grid_fail)
  for (std::size_t idx = 0; idx < total_fc; ++idx) {
    const int g = find_segment_rk(d_flux_offs, ng, idx);
    const RkGridDesc &gd = d_descs[g];
    if (axis >= gd.rank) {
      continue;
    }
    const std::size_t local = idx - gd.flux_cell_offset;
    const int fx0 = gd.flux_dims[0];
    const int fx1 = gd.flux_dims[1];
    const int fc2 = static_cast<int>(local / static_cast<std::size_t>(fx0 * fx1));
    const int rem = static_cast<int>(local - static_cast<std::size_t>(fc2) * fx0 * fx1);
    const int fc1 = rem / fx0;
    const int fc0 = rem - fc1 * fx0;
    const int fcoords[3] = {fc0, fc1, fc2};
    const int t1_a = (axis + 1) % 3;
    const int t2_a = (axis + 2) % 3;
    if (fcoords[t1_a] >= gd.active[t1_a] || fcoords[t2_a] >= gd.active[t2_a]) {
      continue;
    }
    const int t1 = gd.start[t1_a] + fcoords[t1_a];
    const int t2 = gd.start[t2_a] + fcoords[t2_a];
    if (mode_filter == 2 && gd.subface_count[axis] == 0 &&
        is_face_strictly_interior_only(gd, axis, fcoords[axis], t1, t2, stencil_r)) {
      continue;
    }
    compute_one_rk_face_fast<IsMHD, ReconMode, RiemannMode, CharProj>(
        gd, *d_sp, axis, fcoords[axis], t1, t2, d_flux, &d_grid_fail[g]);
  }
}

/* Dispatches specialized lean GPU face-flux kernels for common ideal-gas paths
   (both async kInteriorOnly and sync kFull/kBoundaryAndUpdate); returns false to
   fall back to the general compute_one_rk_face kernel. */
bool try_launch_gpu_rk_faces_fast(const RkOverlapSession &sess, int dev, int ng, int axis,
                                  int mode_filter, int stencil_r, std::size_t total_fc,
                                  const RkStageParams *d_sp, const RkGridDesc *d_descs,
                                  const std::size_t *d_flux_offs, Real *d_flux,
                                  std::int32_t *d_grid_fail, std::uint8_t *dep_tok) noexcept {
  const auto &sp = sess.stage_params;
  if (sp.is_mhd_ct != 0 || sp.fallback != 0 || sp.cons_plm != 0 || sp.eos_p.eos_type != 0 ||
      !(sp.gamma > Real(1.0)) || sp.eq.cr_model != 0) {
    return false;
  }
  const bool use_trans =
      (sp.use_transverse_lap != 0) && (sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5);
  if (use_trans) {
    return false;
  }
  if (!sp.eq.is_mhd) {
    if (sp.riemann != HLL && sp.riemann != HLLC) {
      return false;
    }
    // Pure HD characteristic-projected specialized kernels (HLL/HLLC selected internally).
    if (sp.use_char_proj != 0) {
      switch (sp.recon) {
        case PLM:
          launch_gpu_rk_faces_spec<false, PLM, -1, true>(dev, ng, axis, mode_filter, stencil_r,
                                                         total_fc, d_sp, d_descs, d_flux_offs,
                                                         d_flux, d_grid_fail, dep_tok);
          return true;
        case PPM:
          launch_gpu_rk_faces_spec<false, PPM, -1, true>(dev, ng, axis, mode_filter, stencil_r,
                                                         total_fc, d_sp, d_descs, d_flux_offs,
                                                         d_flux, d_grid_fail, dep_tok);
          return true;
        case WENO3:
          launch_gpu_rk_faces_spec<false, WENO3, -1, true>(dev, ng, axis, mode_filter, stencil_r,
                                                           total_fc, d_sp, d_descs, d_flux_offs,
                                                           d_flux, d_grid_fail, dep_tok);
          return true;
        case WENO5:
          launch_gpu_rk_faces_spec<false, WENO5, -1, true>(dev, ng, axis, mode_filter, stencil_r,
                                                           total_fc, d_sp, d_descs, d_flux_offs,
                                                           d_flux, d_grid_fail, dep_tok);
          return true;
        case PPM5:
          launch_gpu_rk_faces_spec<false, PPM5, -1, true>(dev, ng, axis, mode_filter, stencil_r,
                                                          total_fc, d_sp, d_descs, d_flux_offs,
                                                          d_flux, d_grid_fail, dep_tok);
          return true;
        case MP5:
          launch_gpu_rk_faces_spec<false, MP5, -1, true>(dev, ng, axis, mode_filter, stencil_r,
                                                         total_fc, d_sp, d_descs, d_flux_offs,
                                                         d_flux, d_grid_fail, dep_tok);
          return true;
        default:
          return false;
      }
    }
    // Pure HD primitive-space specialized kernels (higher-order schemes share generic tag).
    switch (sp.recon) {
      case PLM:
        launch_gpu_rk_faces_spec<false, PLM, -1, false>(dev, ng, axis, mode_filter, stencil_r,
                                                        total_fc, d_sp, d_descs, d_flux_offs,
                                                        d_flux, d_grid_fail, dep_tok);
        return true;
      case PPM:
        launch_gpu_rk_faces_spec<false, PPM, -1, false>(dev, ng, axis, mode_filter, stencil_r,
                                                        total_fc, d_sp, d_descs, d_flux_offs,
                                                        d_flux, d_grid_fail, dep_tok);
        return true;
      case WENO3:
      case WENO5:
      case PPM5:
      case MP5:
        launch_gpu_rk_faces_spec<false, -1, -1, false>(dev, ng, axis, mode_filter, stencil_r,
                                                       total_fc, d_sp, d_descs, d_flux_offs, d_flux,
                                                       d_grid_fail, dep_tok);
        return true;
      default:
        return false;
    }
    // Dedner MHD specialized HLL and HLLD kernels (primitive-space reconstruction only).
  } else {
    if (sp.use_char_proj != 0) {
      return false;
    }
    if (sp.riemann == HLL) {
      if (sp.recon == PLM) {
        launch_gpu_rk_faces_spec<true, PLM, HLL, false>(dev, ng, axis, mode_filter, stencil_r,
                                                        total_fc, d_sp, d_descs, d_flux_offs,
                                                        d_flux, d_grid_fail, dep_tok);
        return true;
      }
      if (sp.recon == PPM || sp.recon == WENO3 || sp.recon == WENO5 || sp.recon == PPM5 ||
          sp.recon == MP5) {
        launch_gpu_rk_faces_spec<true, -1, HLL, false>(dev, ng, axis, mode_filter, stencil_r,
                                                       total_fc, d_sp, d_descs, d_flux_offs, d_flux,
                                                       d_grid_fail, dep_tok);
        return true;
      }
      // MHD HLLD kernels dispatch each reconstruction order to its own specialized template.
    } else if (sp.riemann == HLLD) {
      switch (sp.recon) {
        case PLM:
          launch_gpu_rk_faces_spec<true, PLM, HLLD, false>(dev, ng, axis, mode_filter, stencil_r,
                                                           total_fc, d_sp, d_descs, d_flux_offs,
                                                           d_flux, d_grid_fail, dep_tok);
          return true;
        case PPM:
          launch_gpu_rk_faces_spec<true, PPM, HLLD, false>(dev, ng, axis, mode_filter, stencil_r,
                                                           total_fc, d_sp, d_descs, d_flux_offs,
                                                           d_flux, d_grid_fail, dep_tok);
          return true;
        case WENO3:
          launch_gpu_rk_faces_spec<true, WENO3, HLLD, false>(dev, ng, axis, mode_filter, stencil_r,
                                                             total_fc, d_sp, d_descs, d_flux_offs,
                                                             d_flux, d_grid_fail, dep_tok);
          return true;
        case WENO5:
          launch_gpu_rk_faces_spec<true, WENO5, HLLD, false>(dev, ng, axis, mode_filter, stencil_r,
                                                             total_fc, d_sp, d_descs, d_flux_offs,
                                                             d_flux, d_grid_fail, dep_tok);
          return true;
        case PPM5:
          launch_gpu_rk_faces_spec<true, PPM5, HLLD, false>(dev, ng, axis, mode_filter, stencil_r,
                                                            total_fc, d_sp, d_descs, d_flux_offs,
                                                            d_flux, d_grid_fail, dep_tok);
          return true;
        case MP5:
          launch_gpu_rk_faces_spec<true, MP5, HLLD, false>(dev, ng, axis, mode_filter, stencil_r,
                                                           total_fc, d_sp, d_descs, d_flux_offs,
                                                           d_flux, d_grid_fail, dep_tok);
          return true;
        default:
          return false;
      }
    }
  }
  return false;
}

/* Launches one axis of GPU face-flux -> divergence -> subgrid-flux accumulation.
   mode_filter: 0 = kFull, 1 = kInteriorOnly (async), 2 = kBoundaryAndUpdate. */
void launch_gpu_rk_axis(const RkOverlapSession &sess, int axis, int mode_filter,
                        std::uint8_t *dep_tok) noexcept {
  enzo::exec::detail::invoke_pre_omp_offload_hook();
  const int dev = enzo::target::target_device();
  const int ng = sess.num_grids;
  const int stencil_r = sess.stencil_r;
  const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
  const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
  const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
  const std::size_t *d_flux_offs =
      reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_flux_offs);
  const std::size_t *d_du_offs = reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
  Real *d_flux = sess.d_flux;
  Real *d_du = sess.d_du;
  std::int32_t *d_grid_fail = reinterpret_cast<std::int32_t *>(
      static_cast<std::uint8_t *>(sess.d_meta) + sess.off_grid_fail);
  const std::size_t total_fc = sess.total_flux_cells;
  const std::size_t total_ac = sess.total_active_cells;

  if (mode_filter == 1 && dep_tok != nullptr) {
    if (!try_launch_gpu_rk_faces_fast(sess, dev, ng, axis, mode_filter, stencil_r, total_fc, d_sp,
                                      d_descs, d_flux_offs, d_flux, d_grid_fail, dep_tok)) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_flux_offs, d_flux, d_grid_fail) nowait depend(inout : *dep_tok)
      // Decode flat concatenated flux-cell index into (grid, axis face, padded transverse).
      for (std::size_t idx = 0; idx < total_fc; ++idx) {
        const int g = find_segment_rk(d_flux_offs, ng, idx);
        const RkGridDesc &gd = d_descs[g];
        if (axis >= gd.rank) {
          continue;
        }
        const std::size_t local = idx - gd.flux_cell_offset;
        const int fx0 = gd.flux_dims[0];
        const int fx1 = gd.flux_dims[1];
        const int fc2 = static_cast<int>(local / static_cast<std::size_t>(fx0 * fx1));
        const int rem = static_cast<int>(local - static_cast<std::size_t>(fc2) * fx0 * fx1);
        const int fc1 = rem / fx0;
        const int fc0 = rem - fc1 * fx0;
        const int fcoords[3] = {fc0, fc1, fc2};
        const int t1_a = (axis + 1) % 3;
        const int t2_a = (axis + 2) % 3;
        if (fcoords[t1_a] >= gd.active[t1_a] || fcoords[t2_a] >= gd.active[t2_a]) {
          continue;
        }
        const int t1 = gd.start[t1_a] + fcoords[t1_a];
        const int t2 = gd.start[t2_a] + fcoords[t2_a];
        if (!is_face_for_interior_cells(gd, axis, fcoords[axis], t1, t2, stencil_r)) {
          continue;
        }
        compute_one_rk_face(gd, *d_sp, axis, fcoords[axis], t1, t2, d_flux, &d_grid_fail[g]);
      }
    }

    // Async interior-only divergence accumulation chained on the same `dep_tok` stream.
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du, d_flux) nowait depend(inout : *dep_tok)
    for (std::size_t idx = 0; idx < total_ac; ++idx) {
      const int g = find_segment_rk(d_du_offs, ng, idx);
      const RkGridDesc &gd = d_descs[g];
      if (axis >= gd.rank) {
        continue;
      }
      const std::size_t aidx = idx - gd.active_cell_offset;
      const int ax = gd.active[0];
      const int ay = gd.active[1];
      const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
      const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      if (!is_interior_cell_rk(gd, ai, aj, ak, stencil_r)) {
        continue;
      }
      accumulate_axis_divergence(gd, *d_sp, axis, gd.start[0] + ai, gd.start[1] + aj,
                                 gd.start[2] + ak, aidx, d_flux, d_du);
    }
    return;
  }

  /* Synchronous face fluxes (kFull or kBoundaryAndUpdate). */
  if (!try_launch_gpu_rk_faces_fast(sess, dev, ng, axis, mode_filter, stencil_r, total_fc, d_sp,
                                    d_descs, d_flux_offs, d_flux, d_grid_fail, nullptr)) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_flux_offs, d_flux, d_grid_fail)
    for (std::size_t idx = 0; idx < total_fc; ++idx) {
      const int g = find_segment_rk(d_flux_offs, ng, idx);
      const RkGridDesc &gd = d_descs[g];
      if (axis >= gd.rank) {
        continue;
      }
      const std::size_t local = idx - gd.flux_cell_offset;
      const int fx0 = gd.flux_dims[0];
      const int fx1 = gd.flux_dims[1];
      const int fc2 = static_cast<int>(local / static_cast<std::size_t>(fx0 * fx1));
      const int rem = static_cast<int>(local - static_cast<std::size_t>(fc2) * fx0 * fx1);
      const int fc1 = rem / fx0;
      const int fc0 = rem - fc1 * fx0;
      const int fcoords[3] = {fc0, fc1, fc2};
      const int t1_a = (axis + 1) % 3;
      const int t2_a = (axis + 2) % 3;
      if (fcoords[t1_a] >= gd.active[t1_a] || fcoords[t2_a] >= gd.active[t2_a]) {
        continue;
      }
      const int t1 = gd.start[t1_a] + fcoords[t1_a];
      const int t2 = gd.start[t2_a] + fcoords[t2_a];
      if (mode_filter == 2 && gd.subface_count[axis] == 0 &&
          is_face_strictly_interior_only(gd, axis, fcoords[axis], t1, t2, stencil_r)) {
        continue;
      }
      compute_one_rk_face(gd, *d_sp, axis, fcoords[axis], t1, t2, d_flux, &d_grid_fail[g]);
    }
  }

  /* Divergence (all cells for kFull; !interior cells for kBoundaryAndUpdate). */
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du, d_flux)
  for (std::size_t idx = 0; idx < total_ac; ++idx) {
    const int g = find_segment_rk(d_du_offs, ng, idx);
    const RkGridDesc &gd = d_descs[g];
    if (axis >= gd.rank) {
      continue;
    }
    const std::size_t aidx = idx - gd.active_cell_offset;
    const int ax = gd.active[0];
    const int ay = gd.active[1];
    const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
    const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
    const int aj = rem / ax;
    const int ai = rem - aj * ax;
    if (mode_filter == 2 && is_interior_cell_rk(gd, ai, aj, ak, stencil_r)) {
      continue;
    }
    accumulate_axis_divergence(gd, *d_sp, axis, gd.start[0] + ai, gd.start[1] + aj,
                               gd.start[2] + ak, aidx, d_flux, d_du);
  }

  /* Subgrid fluxes for this axis directly into lazy FluxDeviceSlab,
     parallelized across all subgrid face cells rather than only over subface count. */
  if (sess.stage_params.flux_correction && sess.num_subfaces[axis] > 0 &&
      sess.total_subface_cells[axis] > 0) {
    const int nsf = sess.num_subfaces[axis];
    const std::size_t total_sfc = sess.total_subface_cells[axis];
    const RkSubgridFaceDesc *d_sfd =
        reinterpret_cast<const RkSubgridFaceDesc *>(d_meta_b + sess.off_subfaces[axis]);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_sfd, d_flux)
    for (std::size_t w = 0; w < total_sfc; ++w) {
      int lo = 0;
      int hi = nsf - 1;
      while (lo < hi) {
        const int mid = (lo + hi + 1) >> 1;
        if (d_sfd[mid].cell_offset <= w) {
          lo = mid;
        } else {
          hi = mid - 1;
        }
      }
      const RkSubgridFaceDesc &sf = d_sfd[lo];
      accumulate_subgrid_face_cell(d_descs[sf.grid_idx], sf, *d_sp, d_flux, w - sf.cell_offset);
    }
  }
}

// Launches the GPU cell-source kernel applying `apply_cell_source_terms` into pooled `d_du`
// over flat grid-concatenated active cells (located via `find_segment_rk`). `mode_filter`:
// 0 = full grid, 1 = async interior-only chained on `dep_tok`, 2 = sync boundary complement.
// No-op when `has_any_rk_source_terms` reports no active source terms for the stage.
void launch_gpu_rk_sources(const RkOverlapSession &sess, int mode_filter,
                           std::uint8_t *dep_tok) noexcept {
  if (!has_any_rk_source_terms(sess.stage_params)) {
    return;
  }
  enzo::exec::detail::invoke_pre_omp_offload_hook();
  const int dev = enzo::target::target_device();
  const int ng = sess.num_grids;
  const int stencil_r = sess.stencil_r;
  const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
  const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
  const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
  const std::size_t *d_du_offs = reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
  Real *d_du = sess.d_du;
  const std::size_t total_ac = sess.total_active_cells;

  // Async interior-only source pass chained via `dep_tok` to hide halo communication latency.
  if (mode_filter == 1 && dep_tok != nullptr) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du) nowait depend(inout : *dep_tok)
    for (std::size_t idx = 0; idx < total_ac; ++idx) {
      const int g = find_segment_rk(d_du_offs, ng, idx);
      const RkGridDesc &gd = d_descs[g];
      const std::size_t aidx = idx - gd.active_cell_offset;
      const int ax = gd.active[0];
      const int ay = gd.active[1];
      const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
      const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      if (!is_interior_cell_rk(gd, ai, aj, ak, stencil_r)) {
        continue;
      }
      apply_cell_source_terms(gd, gd.start[0] + ai, gd.start[1] + aj, gd.start[2] + ak, *d_sp, d_du,
                              aidx);
    }
    return;
  }

  // Synchronous full pass (mode 0) or boundary complement skipping interior cells (mode 2).
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du)
  for (std::size_t idx = 0; idx < total_ac; ++idx) {
    const int g = find_segment_rk(d_du_offs, ng, idx);
    const RkGridDesc &gd = d_descs[g];
    const std::size_t aidx = idx - gd.active_cell_offset;
    const int ax = gd.active[0];
    const int ay = gd.active[1];
    const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
    const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
    const int aj = rem / ax;
    const int ai = rem - aj * ax;
    if (mode_filter == 2 && is_interior_cell_rk(gd, ai, aj, ak, stencil_r)) {
      continue;
    }
    apply_cell_source_terms(gd, gd.start[0] + ai, gd.start[1] + aj, gd.start[2] + ak, *d_sp, d_du,
                            aidx);
  }
}

// Launches the GPU primitive update (`update_prim_cell`) over all concatenated active cells
// in `sess`, atomically latching negative-density or NaN failures per grid into `d_grid_fail`.
// Downloads only the `ng`-element int32_t latch vector into `h_grid_fail_out` and sets
// `*h_any_fail_out` without copying baryon fields back to the host.
void launch_gpu_rk_update_and_check(const RkOverlapSession &sess, int *h_any_fail_out,
                                    std::int32_t *h_grid_fail_out) noexcept {
  enzo::exec::detail::invoke_pre_omp_offload_hook();
  const int dev = enzo::target::target_device();
  const int ng = sess.num_grids;
  std::uint8_t *d_meta_b = static_cast<std::uint8_t *>(sess.d_meta);
  const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
  const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
  const std::size_t *d_du_offs = reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
  const Real *d_du = sess.d_du;
  std::int32_t *d_grid_fail = reinterpret_cast<std::int32_t *>(d_meta_b + sess.off_grid_fail);
  const std::size_t total_ac = sess.total_active_cells;

  // Decode flat active-cell index into padded (i, j, k) and latch per-grid failure atomically.
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du, d_grid_fail)
  for (std::size_t idx = 0; idx < total_ac; ++idx) {
    const int g = find_segment_rk(d_du_offs, ng, idx);
    const RkGridDesc &gd = d_descs[g];
    const std::size_t aidx = idx - gd.active_cell_offset;
    const int ax = gd.active[0];
    const int ay = gd.active[1];
    const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
    const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
    const int aj = rem / ax;
    const int ai = rem - aj * ax;
    const std::size_t igrid =
        (static_cast<std::size_t>(gd.start[2] + ak) * static_cast<std::size_t>(gd.dims[1]) +
         static_cast<std::size_t>(gd.start[1] + aj)) *
            static_cast<std::size_t>(gd.dims[0]) +
        static_cast<std::size_t>(gd.start[0] + ai);
    if (update_prim_cell(gd, igrid, aidx, *d_sp, d_du) != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
      d_grid_fail[g] = 1;
    }
  }

  /* Zero-sync steady-state per-grid latch download (single small metadata copy). */
  enzo::device_pool::memcpy_d2h(h_grid_fail_out, d_grid_fail,
                                static_cast<std::size_t>(ng) * sizeof(std::int32_t), sess.level,
                                enzo::target::FieldGroupIndex::kCount);
  int any_fail = 0;
  for (int g = 0; g < ng; ++g) {
    if (h_grid_fail_out[g] != 0) {
      any_fail = 1;
      break;
    }
  }
  *h_any_fail_out = any_fail;
}

// Allocates and uploads a pooled GPU session for one RK sub-batch and stage.
//
// Layout & alignment: packs RkStageParams, RkGridDesc[], active/flux prefix-sum offset tables,
// per-axis RkSubgridFaceDesc[], flags, and per-grid failure latches into a single 64B-aligned
// pinned host/device metadata slab (`h_meta`/`d_meta`). `stencil_r` covers reconstruction,
// transverse-Laplacian, and FOFC halo reach.
//
// Algorithm steps:
//   Step 1: Build stage parameters and compute stencil radius `stencil_r`.
//   Step 2: Populate device grid descriptors and accumulate prefix-sum cell/flux offsets.
//   Step 3: Compute 64B-aligned metadata layout and allocate pooled device/host slabs.
//   Step 4: Pack host metadata and upload via one H2D copy into `sess.d_meta`.
//
// Residency & cleanup: stages grid slabs and lazy FluxDeviceSlab on device; releases all
// partial pool allocations and returns false on any allocation failure.
bool prepare_gpu_session(grid *const grids[], const int *nsub_arr, fluxes *const *const *sflux_arr,
                         int ngrids, int level, int stage, int fallback, RkOverlapSession &sess,
                         int recon_override = -1) {
  sess.release();
  if (ngrids <= 0) {
    return true;
  }

  // Step 1: Build immutable stage parameters and compute interior-overlap stencil radius.
  const FLOAT stage_when = enzo::rk::rk_stage_weights(TimeStepping, stage).when;
  const FLOAT ref_time = grids[0]->ReturnTime() + stage_when * grids[0]->ReturnTimeStep();
  const RkStageParams sp =
      build_stage_params(stage, level, fallback, ref_time, grids[0]->ReturnPPMDiffusionParameter(),
                         grids[0]->ReturnPPMFlatteningParameter(),
                         grids[0]->ReturnPPMSteepeningParameter(), recon_override);
  sess.stage_params = sp;
  sess.level = level;
  sess.stage = stage;
  sess.stencil_r = (sp.recon == PPM || sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5 ||
                    sp.use_transverse_lap != 0 || sp.use_fofc != 0)
                       ? 4
                       : ((sp.recon == WENO3) ? 3 : ((sp.recon == PLM) ? 2 : 1));
  sess.num_grids = ngrids;

  // Step 2: Populate device grid descriptors and build prefix-sum active/flux offset tables.
  sess.h_descs.resize(static_cast<std::size_t>(ngrids));
  std::vector<RkSubgridFaceDesc> subfaces[3];
  std::vector<std::size_t> active_cell_offs(static_cast<std::size_t>(ngrids) + 1, 0);
  std::vector<std::size_t> flux_cell_offs(static_cast<std::size_t>(ngrids) + 1, 0);

  std::size_t tot_ac = 0;
  std::size_t tot_fc = 0;
  for (int gi = 0; gi < ngrids; ++gi) {
    const int nsub = (nsub_arr != nullptr) ? nsub_arr[gi] : 0;
    fluxes *const *sf = (sflux_arr != nullptr) ? sflux_arr[gi] : nullptr;
    if (!populate_grid_desc(grids[gi], sp, level, /*on_device=*/true, sess.h_descs[gi], subfaces,
                            gi, nsub, sf)) {
      return false;
    }
    sess.h_descs[gi].active_cell_offset = tot_ac;
    sess.h_descs[gi].flux_cell_offset = tot_fc;
    sess.h_descs[gi].du_offset = tot_ac * static_cast<std::size_t>(sp.eq.ntotal);
    sess.h_descs[gi].flux_offset = tot_fc * static_cast<std::size_t>(sp.eq.ntotal);
    active_cell_offs[gi] = tot_ac;
    flux_cell_offs[gi] = tot_fc;
    tot_ac += static_cast<std::size_t>(sess.h_descs[gi].active_size);
    tot_fc += static_cast<std::size_t>(sess.h_descs[gi].flux_size);
  }
  active_cell_offs[ngrids] = tot_ac;
  flux_cell_offs[ngrids] = tot_fc;
  sess.total_active_cells = tot_ac;
  sess.total_flux_cells = tot_fc;
  sess.du_bytes = tot_ac * static_cast<std::size_t>(sp.eq.ntotal) * sizeof(Real);
  sess.flux_bytes = tot_fc * static_cast<std::size_t>(sp.eq.ntotal) * sizeof(Real);

  // Step 3: Compute 64B-aligned packed metadata offsets and allocate pooled slabs.
  std::size_t cursor = 0;
  sess.off_params = cursor;
  cursor += align_up_64(sizeof(RkStageParams));
  sess.off_descs = cursor;
  cursor += align_up_64(static_cast<std::size_t>(ngrids) * sizeof(RkGridDesc));
  sess.off_du_offs = cursor;
  cursor += align_up_64(active_cell_offs.size() * sizeof(std::size_t));
  sess.off_flux_offs = cursor;
  cursor += align_up_64(flux_cell_offs.size() * sizeof(std::size_t));
  for (int axis = 0; axis < 3; ++axis) {
    std::size_t sf_off = 0;
    for (auto &sf : subfaces[axis]) {
      sf.cell_offset = sf_off;
      sf_off += static_cast<std::size_t>(sf.face_size);
    }
    sess.num_subfaces[axis] = static_cast<int>(subfaces[axis].size());
    sess.total_subface_cells[axis] = sf_off;
    sess.off_subfaces[axis] = cursor;
    cursor += align_up_64(subfaces[axis].size() * sizeof(RkSubgridFaceDesc));
  }
  sess.off_flags = cursor;
  cursor += align_up_64(sizeof(Real));
  sess.off_grid_fail = cursor;
  cursor += align_up_64(static_cast<std::size_t>(ngrids) * sizeof(std::int32_t));
  sess.meta_bytes = cursor;

  sess.d_du = static_cast<Real *>(enzo::device_pool::alloc_device_slab(sess.du_bytes));
  sess.d_flux = static_cast<Real *>(enzo::device_pool::alloc_device_slab(sess.flux_bytes));
  sess.d_meta = enzo::device_pool::alloc_device_slab(sess.meta_bytes);
  sess.h_meta = enzo::device_pool::alloc_host_slab(sess.meta_bytes);
  if (sess.d_du == nullptr || sess.d_flux == nullptr || sess.d_meta == nullptr ||
      sess.h_meta == nullptr) {
    sess.release();
    return false;
  }

  // Step 4: Pack host metadata snapshot and upload to device in a single H2D transfer.
  std::uint8_t *hm = static_cast<std::uint8_t *>(sess.h_meta);
  std::memset(hm, 0, sess.meta_bytes);
  std::memcpy(hm + sess.off_params, &sp, sizeof(RkStageParams));
  std::memcpy(hm + sess.off_descs, sess.h_descs.data(),
              static_cast<std::size_t>(ngrids) * sizeof(RkGridDesc));
  std::memcpy(hm + sess.off_du_offs, active_cell_offs.data(),
              active_cell_offs.size() * sizeof(std::size_t));
  std::memcpy(hm + sess.off_flux_offs, flux_cell_offs.data(),
              flux_cell_offs.size() * sizeof(std::size_t));
  for (int axis = 0; axis < 3; ++axis) {
    if (!subfaces[axis].empty()) {
      std::memcpy(hm + sess.off_subfaces[axis], subfaces[axis].data(),
                  subfaces[axis].size() * sizeof(RkSubgridFaceDesc));
    }
  }
  enzo::device_pool::memcpy_h2d(sess.d_meta, sess.h_meta, sess.meta_bytes, level,
                                enzo::target::FieldGroupIndex::kCount);
  sess.active = true;
  return true;
}

// Executes one VRAM-bounded GPU RK sub-batch across `kFull`, `kInteriorOnly`, or
// `kBoundaryAndUpdate` overlap modes, optional FOFC correction, and selective retry.
//
// Overlap & FOFC invariants: `kInteriorOnly` queues async `target nowait` kernels chained on
// `dep_tok` and leaves `sess` active; `kBoundaryAndUpdate` drains `taskwait` before finishing
// seam/boundary cells and AMR subgrid registers. When `use_fofc` is active outside fallback,
// provisional states are flagged in `d_mask` and F_LLF - F_HO deltas apply only at faces
// touching troubled cells.
//
// Algorithm steps:
//   Step 1: Prepare or resume session and determine maximum active grid rank in sub-batch.
//   Step 2: Dispatch interior-only async pass or sync boundary/full face + source passes.
//   Step 3: Run optional GPU a posteriori FOFC mask reduction and face-delta corrections.
//   Step 4: Run primitive update and check per-grid atomic failure latches.
//   Step 5: On failure (fallback == 0), restore only failing grids D2D and retry with LLF.
//
// Residency: releases `sess` on completion of `kFull`/`kBoundaryAndUpdate` or on any error.
int run_gpu_subbatch(grid *const grids[], const int *nsub_arr, fluxes *const *const *sflux_arr,
                     int ngrids, int level, int stage, int fallback, RkRegionMode mode,
                     std::uint8_t *dep_tok, RkOverlapSession *session_ptr, int recon_override = -1,
                     int *out_grid_fail = nullptr) {
  // Step 1: Prepare a new GPU session unless resuming an active async overlap session.
  RkOverlapSession local_sess;
  RkOverlapSession &sess = (session_ptr != nullptr) ? *session_ptr : local_sess;

  if (mode != RkRegionMode::kBoundaryAndUpdate) {
    if (!prepare_gpu_session(grids, nsub_arr, sflux_arr, ngrids, level, stage, fallback, sess,
                             recon_override)) {
      return FAIL;
    }
  } else if (!sess.active) {
    return FAIL;
  }

  int max_rank = 1;
  for (int gi = 0; gi < sess.num_grids; ++gi) {
    if (sess.h_descs[gi].rank > max_rank) {
      max_rank = sess.h_descs[gi].rank;
    }
  }

  // Step 2: Launch async interior-only overlap pass (defers update to kBoundaryAndUpdate).
  const bool is_mhd_ct = (sess.stage_params.is_mhd_ct != 0);
  if (is_mhd_ct && mode != RkRegionMode::kFull) {
    sess.release();
    return FAIL;
  }

  int any_fail = 0;
  std::vector<std::int32_t> grid_fail(static_cast<std::size_t>(sess.num_grids), 0);

  if (mode == RkRegionMode::kInteriorOnly) {
    sess.async_dep_tok = dep_tok;
    sess.async_pending = (dep_tok != nullptr);
    for (int axis = 0; axis < max_rank; ++axis) {
      launch_gpu_rk_axis(sess, axis, /*mode_filter=*/1, dep_tok);
    }
    launch_gpu_rk_sources(sess, /*mode_filter=*/1, dep_tok);
    return SUCCESS;
  }

  // Allocate transient CT scratch buffers before axis sweeps so each axis captures its face
  // EMFs directly from `sess.d_flux` before the next axis overwrites the shared flux buffer.
  Real *d_ct_emf = nullptr;
  Real *d_ct_ept = nullptr;
  Real *d_ct_estage = nullptr;
  std::size_t ct_emf_bytes = 0;
  std::size_t ct_e_bytes = 0;
  const int dev_ct = enzo::target::target_device();
  const int ng_ct = sess.num_grids;
  const int ct_pt_pad_long = (sess.stage_params.ct_method == CT_FourthOrder && fallback == 0 &&
                              sess.stage_params.use_transverse_lap == 0)
                                 ? 1
                                 : 0;
  const bool use_4th_ct = (sess.stage_params.ct_method == CT_FourthOrder && fallback == 0);
  if (is_mhd_ct) {
    // Zero accumulated ElectricField on stage 0 (or any fallback recovery).
    if (stage == 0 || fallback > 0) {
      for (int gi = 0; gi < ng_ct; ++gi) {
        const auto &gd_h = sess.h_descs[gi];
        for (int f = 0; f < 3; ++f) {
          if (gd_h.elec_slab[f] != nullptr && gd_h.elec_size[f] > 0) {
            enzo::device_pool::zero_device_slab(
                gd_h.elec_slab[f], static_cast<std::size_t>(gd_h.elec_size[f]) * sizeof(Real));
          }
        }
      }
    }
    // Pack per-grid face-EMF and edge-EMF scratch offsets into metadata slab.
    std::size_t emf_tot = 0, e_tot = 0;
    for (int gi = 0; gi < ng_ct; ++gi) {
      auto &gd_h = sess.h_descs[gi];
      for (int ax = 0; ax < gd_h.rank; ++ax) {
        gd_h.ct_emf_offset[ax] = emf_tot;
        emf_tot += std::size_t(3) * static_cast<std::size_t>(gd_h.ct_emf_size[ax]);
      }
      for (int edim = 0; edim < 3; ++edim) {
        gd_h.ct_estage_offset[edim] = e_tot;
        e_tot += ct_edge_buf_count(gd_h, edim, ct_pt_pad_long);
      }
    }
    std::memcpy(static_cast<std::uint8_t *>(sess.h_meta) + sess.off_descs, sess.h_descs.data(),
                static_cast<std::size_t>(ng_ct) * sizeof(RkGridDesc));
    enzo::device_pool::memcpy_h2d(static_cast<std::uint8_t *>(sess.d_meta) + sess.off_descs,
                                  static_cast<std::uint8_t *>(sess.h_meta) + sess.off_descs,
                                  static_cast<std::size_t>(ng_ct) * sizeof(RkGridDesc), sess.level,
                                  enzo::target::FieldGroupIndex::kCount);
    ct_emf_bytes = (emf_tot > 0 ? emf_tot : std::size_t(1)) * sizeof(Real);
    ct_e_bytes = (e_tot > 0 ? e_tot : std::size_t(1)) * sizeof(Real);
    d_ct_emf = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ct_emf_bytes));
    d_ct_ept = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ct_e_bytes));
    d_ct_estage = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ct_e_bytes));
    if (d_ct_emf == nullptr || d_ct_ept == nullptr || d_ct_estage == nullptr) {
      if (d_ct_emf != nullptr)
        enzo::device_pool::free_device_slab(d_ct_emf, ct_emf_bytes);
      if (d_ct_ept != nullptr)
        enzo::device_pool::free_device_slab(d_ct_ept, ct_e_bytes);
      if (d_ct_estage != nullptr)
        enzo::device_pool::free_device_slab(d_ct_estage, ct_e_bytes);
      sess.release();
      return FAIL;
    }
  }

  if (mode == RkRegionMode::kBoundaryAndUpdate) {
    if (dep_tok != nullptr) {
#pragma omp taskwait depend(in : *dep_tok)
    }
    sess.async_pending = false;
    sess.async_dep_tok = nullptr;
    for (int axis = 0; axis < max_rank; ++axis) {
      launch_gpu_rk_axis(sess, axis, /*mode_filter=*/2, nullptr);
    }
    launch_gpu_rk_sources(sess, /*mode_filter=*/2, nullptr);
  } else {
    const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
    const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
    const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
    const Real *d_flux = sess.d_flux;
    std::int32_t *d_grid_fail = reinterpret_cast<std::int32_t *>(
        static_cast<std::uint8_t *>(sess.d_meta) + sess.off_grid_fail);
    for (int axis = 0; axis < max_rank; ++axis) {
      launch_gpu_rk_axis(sess, axis, /*mode_filter=*/0, nullptr);
      // Capture this axis's face EMFs immediately while `sess.d_flux` holds `axis` fluxes.
      if (is_mhd_ct) {
        for (int gi = 0; gi < ng_ct; ++gi) {
          const auto &gd_h = sess.h_descs[gi];
          if (axis >= gd_h.rank) {
            continue;
          }
          const int t1_a = (axis + 1) % 3;
          const int t2_a = (axis + 2) % 3;
          const int pad1 = (t1_a < gd_h.rank) ? gd_h.ct_emf_pad : 0;
          const int pad2 = (t2_a < gd_h.rank) ? gd_h.ct_emf_pad : 0;
          const int n_faces = gd_h.active[axis] + 1;
          const int nt1_p = gd_h.active[t1_a] + 2 * pad1;
          const int nt2_p = gd_h.active[t2_a] + 2 * pad2;
          const std::size_t n_tot = static_cast<std::size_t>(n_faces) *
                                    static_cast<std::size_t>(nt1_p) *
                                    static_cast<std::size_t>(nt2_p);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_ct) \
    is_device_ptr(d_sp, d_descs, d_flux, d_ct_emf, d_grid_fail)                   \
    firstprivate(gi, axis, t1_a, t2_a, pad1, pad2, n_faces, nt1_p, n_tot)
          for (std::size_t idx = 0; idx < n_tot; ++idx) {
            const RkGridDesc &gd = d_descs[gi];
            const int f_a = static_cast<int>(idx % static_cast<std::size_t>(n_faces));
            const std::size_t r1 = idx / static_cast<std::size_t>(n_faces);
            const int o1 = static_cast<int>(r1 % static_cast<std::size_t>(nt1_p));
            const int o2 = static_cast<int>(r1 / static_cast<std::size_t>(nt1_p));
            const int p1 = gd.start[t1_a] - pad1 + o1;
            const int p2 = gd.start[t2_a] - pad2 + o2;
            populate_one_ct_face_emf(gd, *d_sp, axis, f_a, p1, p2, d_flux, d_ct_emf,
                                     &d_grid_fail[gi]);
          }
        }
      }
    }
    launch_gpu_rk_sources(sess, /*mode_filter=*/0, nullptr);
  }

  // Step 3a: Compute CT stage edge EMFs while baryon_slab and mag_slab still hold untouched
  // stage-input (v^(s), B^(s)); free d_ct_emf and d_ct_ept before FOFC and defer ElectricField,
  // MagneticField, and B1..B3 writes until Step 3c (after FOFC).
  if (is_mhd_ct) {
    const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
    const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
    const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
    for (int gi = 0; gi < ng_ct; ++gi) {
      const auto &gd_h = sess.h_descs[gi];
      // Pointwise/line-averaged edge EMFs (padded longitudinally only when use_transverse_lap == 0).
      for (int edim = 0; edim < 3; ++edim) {
        int lo[3] = {}, hi[3] = {};
        ct::ct_active_edge_bounds(gd_h, edim, ct_pt_pad_long, lo, hi);
        const int nx = hi[0] - lo[0] + 1;
        const int ny = hi[1] - lo[1] + 1;
        const std::size_t n_e = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                                static_cast<std::size_t>(hi[2] - lo[2] + 1);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_ct) \
    is_device_ptr(d_sp, d_descs, d_ct_emf, d_ct_ept) firstprivate(gi, edim, ct_pt_pad_long, n_e)
        for (std::size_t idx = 0; idx < n_e; ++idx) {
          const RkGridDesc &gd = d_descs[gi];
          int elo[3] = {}, ehi[3] = {};
          ct::ct_active_edge_bounds(gd, edim, ct_pt_pad_long, elo, ehi);
          const int enx = ehi[0] - elo[0] + 1;
          const int eny = ehi[1] - elo[1] + 1;
          const int ek = elo[2] + static_cast<int>(idx / static_cast<std::size_t>(enx * eny));
          const int rem = static_cast<int>(idx % static_cast<std::size_t>(enx * eny));
          const int ej = elo[1] + rem / enx;
          const int ei = elo[0] + rem % enx;
          d_ct_ept[gd.ct_estage_offset[edim] + idx] =
              ct::compute_ct_edge_emf_pt(gd, *d_sp, edim, ei, ej, ek, d_ct_emf);
        }
      }
      // Finalize stage edge EMFs into d_ct_estage without mutating ElectricField yet.
      for (int edim = 0; edim < 3; ++edim) {
        int lo[3] = {}, hi[3] = {};
        ct::ct_active_edge_bounds(gd_h, edim, 0, lo, hi);
        const int nx = hi[0] - lo[0] + 1;
        const int ny = hi[1] - lo[1] + 1;
        const std::size_t n_e = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                                static_cast<std::size_t>(hi[2] - lo[2] + 1);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_ct) is_device_ptr( \
        d_sp, d_descs, d_ct_ept, d_ct_estage) firstprivate(gi, edim, ct_pt_pad_long, n_e)
        for (std::size_t idx = 0; idx < n_e; ++idx) {
          const RkGridDesc &gd = d_descs[gi];
          int elo[3] = {}, ehi[3] = {};
          ct::ct_active_edge_bounds(gd, edim, 0, elo, ehi);
          const int enx = ehi[0] - elo[0] + 1;
          const int eny = ehi[1] - elo[1] + 1;
          const int ek = elo[2] + static_cast<int>(idx / static_cast<std::size_t>(enx * eny));
          const int rem = static_cast<int>(idx % static_cast<std::size_t>(enx * eny));
          const int ej = elo[1] + rem / enx;
          const int ei = elo[0] + rem % enx;
          ct::finalize_ct_edge_emf(gd, *d_sp, edim, ei, ej, ek, ct_pt_pad_long, d_ct_ept,
                                   d_ct_estage);
        }
      }
    }
    enzo::device_pool::free_device_slab(d_ct_emf, ct_emf_bytes);
    enzo::device_pool::free_device_slab(d_ct_ept, ct_e_bytes);
    d_ct_emf = nullptr;
    d_ct_ept = nullptr;
  }
  // Step 3a: Optional FOFC positivity-preserving low-order face blend on GPU.
  if (sess.stage_params.use_fofc != 0 && fallback == 0 && sess.total_active_cells > 0) {
    const std::size_t mask_bytes = sess.total_active_cells * sizeof(std::int32_t);
    std::int32_t *d_mask =
        static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(mask_bytes));
    if (d_mask == nullptr) {
      if (d_ct_estage != nullptr) {
        enzo::device_pool::free_device_slab(d_ct_estage, ct_e_bytes);
      }
      sess.release();
      return FAIL;
    }
    {
      const int dev = enzo::target::target_device();
      const int ng = sess.num_grids;
      const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
      const RkStageParams *d_sp =
          reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
      const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
      const std::size_t *d_du_offs =
          reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
      Real *d_du = sess.d_du;
      const std::size_t total_ac = sess.total_active_cells;
      // Run up to 2 troubled-mask relaxation passes; restrict FOFC deltas to interior faces so
      // abutting sibling/MPI grids never apply asymmetric one-sided fluxes across shared seams.
      const RkStageParams sp_lo = make_fofc_low_order_params(sess.stage_params);
      const std::size_t *d_flux_offs =
          reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_flux_offs);
      const std::size_t total_fc = sess.total_flux_cells;
      for (int fofc_pass = 1; fofc_pass <= 2; ++fofc_pass) {
        int any_new = 0;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr( \
        d_sp, d_descs, d_du_offs, d_du, d_mask) firstprivate(fofc_pass) reduction(| : any_new)
        for (std::size_t idx = 0; idx < total_ac; ++idx) {
          if (fofc_pass > 1 && d_mask[idx] != 0) {
            continue;
          }
          const int g = find_segment_rk(d_du_offs, ng, idx);
          const RkGridDesc &gd = d_descs[g];
          const std::size_t aidx = idx - gd.active_cell_offset;
          const int ax = gd.active[0];
          const int ay = gd.active[1];
          const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
          const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
          const int aj = rem / ax;
          const int ai = rem - aj * ax;
          const std::size_t ig =
              (static_cast<std::size_t>(gd.start[2] + ak) * static_cast<std::size_t>(gd.dims[1]) +
               static_cast<std::size_t>(gd.start[1] + aj)) *
                  static_cast<std::size_t>(gd.dims[0]) +
              static_cast<std::size_t>(gd.start[0] + ai);
          const int t = check_fofc_cell(gd, ig, aidx, *d_sp, d_du);
          d_mask[idx] = (t != 0) ? fofc_pass : 0;
          any_new |= t;
        }
        // Skip already-flagged cells and check provisional state positivity for FOFC.
        if (any_new == 0) {
          break;
        }
        // Apply FOFC flux deltas along each active axis on interior faces touching newly troubled
        // cells.
        for (int axis = 0; axis < max_rank; ++axis) {
          const bool has_sfd = (sess.stage_params.flux_correction && sess.num_subfaces[axis] > 0);
          const RkSubgridFaceDesc *d_sfd = reinterpret_cast<const RkSubgridFaceDesc *>(
              has_sfd ? (d_meta_b + sess.off_subfaces[axis]) : d_meta_b);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr( \
        d_sp, d_descs, d_flux_offs, d_du, d_mask, d_sfd) firstprivate(sp_lo, has_sfd, fofc_pass)
          for (std::size_t idx = 0; idx < total_fc; ++idx) {
            const int g = find_segment_rk(d_flux_offs, ng, idx);
            const RkGridDesc &gd = d_descs[g];
            if (axis >= gd.rank) {
              continue;
            }
            const std::size_t local = idx - gd.flux_cell_offset;
            const int fx0 = gd.flux_dims[0];
            const int fx1 = gd.flux_dims[1];
            const int fc2 = static_cast<int>(local / static_cast<std::size_t>(fx0 * fx1));
            const int rem = static_cast<int>(local - static_cast<std::size_t>(fc2) * fx0 * fx1);
            const int fc1 = rem / fx0;
            const int fc0 = rem - fc1 * fx0;
            const int fcoords[3] = {fc0, fc1, fc2};
            const int t1_a = (axis + 1) % 3;
            const int t2_a = (axis + 2) % 3;
            if (fcoords[t1_a] >= gd.active[t1_a] || fcoords[t2_a] >= gd.active[t2_a]) {
              continue;
            }
            // Skip non-interior faces so sibling/MPI seams stay strictly symmetric.
            const int f_idx = fcoords[axis];
            if (f_idx <= 0 || f_idx >= gd.active[axis]) {
              continue;
            }
            // Downgrade this face once when either adjacent cell is newly troubled.
            const int ax = gd.active[0];
            const int ay = gd.active[1];
            int cl[3] = {fc0, fc1, fc2};
            cl[axis] = f_idx - 1;
            int cr[3] = {fc0, fc1, fc2};
            const std::int32_t ml =
                d_mask[gd.active_cell_offset +
                       static_cast<std::size_t>(cl[0] + ax * (cl[1] + ay * cl[2]))];
            const std::int32_t mr =
                d_mask[gd.active_cell_offset +
                       static_cast<std::size_t>(cr[0] + ax * (cr[1] + ay * cr[2]))];
            const bool already_done = (ml > 0 && ml < fofc_pass) || (mr > 0 && mr < fofc_pass);
            const bool newly_troubled = (ml == fofc_pass) || (mr == fofc_pass);
            if (!already_done && newly_troubled) {
              apply_fofc_face_delta(gd, *d_sp, sp_lo, axis, f_idx, gd.start[t1_a] + fcoords[t1_a],
                                    gd.start[t2_a] + fcoords[t2_a], d_du,
                                    has_sfd ? d_sfd : nullptr);
            }
          }
        }
      }
      enzo::device_pool::free_device_slab(d_mask, mask_bytes);
    }
  }
  // Step 3b: Accumulate continuous RK dense-output endpoint slopes on GPU before CT/prim writes.
  if (sess.stage_params.record_dense_output != 0 && sess.total_active_cells > 0) {
    const int dev = enzo::target::target_device();
    const int ng = sess.num_grids;
    const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
    const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
    const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
    const std::size_t *d_du_offs =
        reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
    const Real *d_du = sess.d_du;
    const std::size_t total_ac = sess.total_active_cells;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du)
    for (std::size_t idx = 0; idx < total_ac; ++idx) {
      const int g = find_segment_rk(d_du_offs, ng, idx);
      const RkGridDesc &gd = d_descs[g];
      const std::size_t aidx = idx - gd.active_cell_offset;
      const int ax = gd.active[0];
      const int ay = gd.active[1];
      const int ak = static_cast<int>(aidx / static_cast<std::size_t>(ax * ay));
      const int rem = static_cast<int>(aidx - static_cast<std::size_t>(ak) * ax * ay);
      const int aj = rem / ax;
      const int ai = rem - aj * ax;
      const std::size_t ig =
          (static_cast<std::size_t>(gd.start[2] + ak) * static_cast<std::size_t>(gd.dims[1]) +
           static_cast<std::size_t>(gd.start[1] + aj)) *
              static_cast<std::size_t>(gd.dims[0]) +
          static_cast<std::size_t>(gd.start[0] + ai);
      accumulate_dense_output_cell(gd, ig, aidx, *d_sp, d_du);
    }
    for (int gi = 0; gi < ng; ++gi) {
      if (grids[gi]->HasValidDenseOutputSlopes()) {
        grids[gi]->MarkDenseOutputSlopesDeviceModified();
      }
    }
  }
  // Step 3c: Commit CT ElectricField accumulation, staggered MagneticField curl update, and
  // B1..B3 re-centering on GPU after FOFC finishes and before primitive update.
  if (is_mhd_ct) {
    const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
    const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
    const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
    std::int32_t *d_grid_fail = reinterpret_cast<std::int32_t *>(
        static_cast<std::uint8_t *>(sess.d_meta) + sess.off_grid_fail);
    for (int gi = 0; gi < ng_ct; ++gi) {
      const auto &gd_h = sess.h_descs[gi];
      for (int edim = 0; edim < 3; ++edim) {
        int lo[3] = {}, hi[3] = {};
        ct::ct_active_edge_bounds(gd_h, edim, 0, lo, hi);
        const int nx = hi[0] - lo[0] + 1;
        const int ny = hi[1] - lo[1] + 1;
        const std::size_t n_e = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                                static_cast<std::size_t>(hi[2] - lo[2] + 1);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_ct) \
    is_device_ptr(d_sp, d_descs, d_ct_estage) firstprivate(gi, edim, n_e)
        for (std::size_t idx = 0; idx < n_e; ++idx) {
          const RkGridDesc &gd = d_descs[gi];
          int elo[3] = {}, ehi[3] = {};
          ct::ct_active_edge_bounds(gd, edim, 0, elo, ehi);
          const int enx = ehi[0] - elo[0] + 1;
          const int eny = ehi[1] - elo[1] + 1;
          const int ek = elo[2] + static_cast<int>(idx / static_cast<std::size_t>(enx * eny));
          const int rem = static_cast<int>(idx % static_cast<std::size_t>(enx * eny));
          const int ej = elo[1] + rem / enx;
          const int ei = elo[0] + rem % enx;
          ct::accum_ct_edge_emf_to_elec(gd, *d_sp, edim, ei, ej, ek, d_ct_estage);
        }
      }
      // Advance staggered CT magnetic faces on GPU using half-comoving SSP-RK curl update.
      for (int dimX = 0; dimX < 3; ++dimX) {
        if (gd_h.rank == 1 && dimX == 0) {
          continue;
        }
        const int nx = gd_h.active[0] + ((dimX == 0 && gd_h.rank >= 1) ? 1 : 0);
        const int ny = gd_h.active[1] + ((dimX == 1 && gd_h.rank >= 2) ? 1 : 0);
        const int nz = gd_h.active[2] + ((dimX == 2 && gd_h.rank >= 3) ? 1 : 0);
        const std::size_t n_b = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                                static_cast<std::size_t>(nz);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_ct) \
    is_device_ptr(d_sp, d_descs, d_ct_estage, d_grid_fail) firstprivate(gi, dimX, nx, ny, n_b)
        for (std::size_t idx = 0; idx < n_b; ++idx) {
          const RkGridDesc &gd = d_descs[gi];
          const int bk = gd.start[2] + static_cast<int>(idx / static_cast<std::size_t>(nx * ny));
          const int rem = static_cast<int>(idx % static_cast<std::size_t>(nx * ny));
          const int bj = gd.start[1] + rem / nx;
          const int bi = gd.start[0] + rem % nx;
          if (ct::update_staggered_mag_field_ct_cell(gd, *d_sp, dimX, bi, bj, bk, d_ct_estage) !=
              0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_grid_fail[gi] = 1;
          }
        }
      }
      // Re-center updated face-centered magnetic fields into cell-centered B1..B3 on GPU.
      const std::size_t n_ac = static_cast<std::size_t>(gd_h.active_size);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_ct) \
    is_device_ptr(d_sp, d_descs) firstprivate(gi, use_4th_ct, n_ac)
      for (std::size_t idx = 0; idx < n_ac; ++idx) {
        const RkGridDesc &gd = d_descs[gi];
        const int ax = gd.active[0];
        const int ay = gd.active[1];
        const int ck = gd.start[2] + static_cast<int>(idx / static_cast<std::size_t>(ax * ay));
        const int rem = static_cast<int>(idx % static_cast<std::size_t>(ax * ay));
        const int cj = gd.start[1] + rem / ax;
        const int ci = gd.start[0] + rem % ax;
        Real bx = Real(0.0), by = Real(0.0), bz = Real(0.0);
        ct::center_mag_field_ct_cell(gd, ci, cj, ck, use_4th_ct, bx, by, bz);
        const std::size_t ig = ct::cell_index_ct(gd, ci, cj, ck);
        gd.baryon_slab[static_cast<std::size_t>(gd.bf_map[d_sp->eq.iBx]) * gd.baryon_stride + ig] =
            bx;
        gd.baryon_slab[static_cast<std::size_t>(gd.bf_map[d_sp->eq.iBy]) * gd.baryon_stride + ig] =
            by;
        gd.baryon_slab[static_cast<std::size_t>(gd.bf_map[d_sp->eq.iBz]) * gd.baryon_stride + ig] =
            bz;
      }
    }
    for (int gi = 0; gi < ng_ct; ++gi) {
      if (sess.stage_params.record_dense_output != 0 && grids[gi]->HasValidDenseMagSlopes()) {
        grids[gi]->MarkDenseMagSlopesDeviceModified();
      }
    }
    enzo::device_pool::free_device_slab(d_ct_estage, ct_e_bytes);
    d_ct_estage = nullptr;
  }
  // Step 4: Update primitive variables on GPU and download per-grid atomic failure latches.
  launch_gpu_rk_update_and_check(sess, &any_fail, grid_fail.data());

  // Step 5: On failure outside fallback, either report deferred failure flags to caller or
  // revert only failing grids D2D and retry with LLF.
  if (any_fail != 0) {
    if (fallback > 0) {
      sess.release();
      return FAIL;
    }
    if (out_grid_fail != nullptr) {
      for (int gi = 0; gi < sess.num_grids; ++gi) {
        if (grid_fail[gi] != 0) {
          out_grid_fail[gi] = 1;
        }
      }
      sess.release();
      return SUCCESS;
    }
    /* Zero-order LLF fallback on failed grid(s) only (device-resident D2D restore). */
    std::vector<grid *> fb_grids;
    std::vector<int> fb_nsub;
    std::vector<fluxes *const *> fb_sflux;
    for (int gi = 0; gi < sess.num_grids; ++gi) {
      if (grid_fail[gi] == 0) {
        continue;
      }
      grid *g = grids[gi];
      const int nsub_g = (nsub_arr != nullptr) ? nsub_arr[gi] : 0;
      fluxes *const *sf_g = (sflux_arr != nullptr) ? sflux_arr[gi] : nullptr;
      revert_grid_for_rk_fallback(g, sess.stage_params.is_mhd_ct != 0, /*on_device=*/true, nsub_g,
                                  sf_g);
      fb_grids.push_back(g);
      fb_nsub.push_back(nsub_g);
      fb_sflux.push_back(sf_g);
    }
    sess.release();
    if (!fb_grids.empty()) {
      return run_gpu_subbatch(fb_grids.data(), fb_nsub.data(), fb_sflux.data(),
                              static_cast<int>(fb_grids.size()), level, stage, /*fallback=*/1,
                              RkRegionMode::kFull, nullptr, nullptr);
    }
    return FAIL;
  }

  sess.release();
  return SUCCESS;
}
#endif

// Runs one grid on the host CPU solver; on failure reverts OldBaryonField to BaryonField,
// zeroes attached AMR subgrid flux registers, and retries with zero-order LLF `sp_fb`.
int run_cpu_grid_with_fallback(grid *g, const RkStageParams &sp, const RkStageParams &sp_fb,
                               int stage, int level, int nsub, fluxes *const *sf) {
  if (run_single_grid_cpu(g, sp, level, nsub, sf) == FAIL) {
    enzo::print(stderr, "SolveRK2_Batch (stage={}): Falling back to zero order\n", stage);
    revert_grid_for_rk_fallback(g, sp.is_mhd_ct != 0, /*on_device=*/false, nsub, sf);
    if (run_single_grid_cpu(g, sp_fb, level, nsub, sf) == FAIL) {
      enzo::print(stderr, "SolveRK2_Batch (stage={}): Fallback failed, give up...\n", stage);
      return FAIL;
    }
  }
  return SUCCESS;
}

}  // namespace

}  // namespace enzo::rk

// Releases transient SSP-RK(5,4) accumulator slabs and refreshes CurrentMaximumDensity once
// after the final RK stage completes (invoked directly by kInternal or after synchronized CT
// fallback consensus by deferred callers).
void grid::FinalizeRK2_BatchStage(grid *const grids[], int num_grids, int stage) {
  if (num_grids <= 0 || grids == nullptr) {
    return;
  }
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  if (stage != final_stage) {
    return;
  }
  std::vector<grid *> loc_grids;
  loc_grids.reserve(static_cast<std::size_t>(num_grids));
  for (int i = 0; i < num_grids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }
    loc_grids.push_back(g);
  }
  if (loc_grids.empty()) {
    return;
  }
  const int nloc = static_cast<int>(loc_grids.size());
  if (TimeStepping == 4) {
    for (int i = 0; i < nloc; ++i) {
      loc_grids[i]->ReleaseRk4Accumulator();
    }
  }
  const bool is_mhd_ct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  const bool is_mhd = (HydroMethod == MHD_RK) || is_mhd_ct;
  [[maybe_unused]] const bool force_cpu =
      (UseSGSModel != 0) || (is_mhd && !is_mhd_ct && UseMagneticSupernovaFeedback != 0) ||
      (is_mhd && !is_mhd_ct && stage == final_stage && StellarWindFeedback != 0);
  const bool run_on_gpu =
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      enzo::target::gpu_active() && !force_cpu;
#else
      false;
#endif
  enzo::rk::update_max_density_diagnostics_batch(loc_grids.data(), nloc, run_on_gpu);
}

// Public batched entry point for HD_RK and MHD_RK time integration (stages 0..final_stage).
//
// Execution routing & bucketing: groups rank-local active baryon grids by effective
// `LocalReconstructionOrder` (heterogeneous orders require `RkRegionMode::kFull`). When GPU
// offload is active without host-only SGS, magnetic-SN, or final-stage stellar-wind hooks,
// partitions each bucket into VRAM-budgeted sub-batches targeting 50% of free VRAM (64 MiB
// floor). Otherwise runs CPU grids via outer grid-level OpenMP (when b_count >= max_nt or
// small grids) or intra-grid fused OpenMP, guarded against escaping C++ exceptions.
//
// Synchronized CT fallback: under staggered MHD-CT with multiple grids, positivity fallback
// must revert and retry entire touching sibling components together so shared-edge EMFs remain
// single-valued across subgrid and MPI seams. Default `kInternal` mode synchronizes touching
// non-periodic sibling seams locally (`meta = nullptr`); periodic and multi-rank CT levels must
// use `LevelPipeline::AdvanceLevelRK2Stage` (or explicit `kDefer` + `ExpandTouchingGridMask`
// with `MetaData` + `kRevertAndRetry` + `FinalizeRK2_BatchStage`).
//
// Algorithm steps:
//   Step 1: Filter rank-local grids with baryon fields and detect heterogeneous recon orders.
//   Step 2: Handle synchronized CT fallback routing (`kInternal` multi-grid, `kRevertAndRetry`).
//   Step 3: Define bucket dispatcher covering VRAM-budgeted GPU and OpenMP CPU paths.
//   Step 4: Execute single uniform bucket or loop over the 7 reconstruction-order buckets.
//   Step 5: Run `FinalizeRK2_BatchStage` on `kInternal` completion (deferred callers invoke it
//           once after fallback consensus so discarded nominal states never poison diagnostics).
//
// MPI/OpenMP invariants: processes only `MyProcessorNumber` grids; `ParallelExceptionGuard`
// marshals exceptions out of OpenMP parallel regions before reporting failure.
int grid::SolveRK2_Batch(grid *const grids[], int num_grids, int stage, int level,
                         const int num_subgrids[], fluxes *const *const subgrid_fluxes[],
                         int region_mode, [[maybe_unused]] std::uint8_t *dep_tok,
                         [[maybe_unused]] void *session_void, int fallback_mode,
                         int *failed_flags) {
  const auto fb_mode = static_cast<enzo::rk::RkFallbackMode>(fallback_mode);
  const auto mode = static_cast<enzo::rk::RkRegionMode>(region_mode);
  if (fb_mode == enzo::rk::RkFallbackMode::kDefer && failed_flags == nullptr) {
    ENZO_FAIL("SolveRK2_Batch: RkFallbackMode::kDefer requires non-null failed_flags.\n");
  }
  if (fb_mode != enzo::rk::RkFallbackMode::kInternal && mode != enzo::rk::RkRegionMode::kFull) {
    ENZO_FAIL("SolveRK2_Batch: kDefer/kRevertAndRetry require RkRegionMode::kFull.\n");
  }
  if (fb_mode == enzo::rk::RkFallbackMode::kDefer && num_grids > 0) {
    std::memset(failed_flags, 0, static_cast<std::size_t>(num_grids) * sizeof(int));
  }
  if (num_grids <= 0 || grids == nullptr) {
    return SUCCESS;
  }
  [[maybe_unused]] auto *session_ptr = static_cast<enzo::rk::RkOverlapSession *>(session_void);

  // Step 1: Gather rank-local active baryon grids and track caller indices.
  std::vector<grid *> loc_grids;
  std::vector<int> loc_nsub;
  std::vector<fluxes *const *> loc_sflux;
  std::vector<int> loc_orig_idx;
  loc_grids.reserve(static_cast<std::size_t>(num_grids));
  loc_nsub.reserve(static_cast<std::size_t>(num_grids));
  loc_sflux.reserve(static_cast<std::size_t>(num_grids));
  loc_orig_idx.reserve(static_cast<std::size_t>(num_grids));
  for (int i = 0; i < num_grids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }
    loc_grids.push_back(g);
    loc_nsub.push_back((num_subgrids != nullptr) ? num_subgrids[i] : 0);
    loc_sflux.push_back((subgrid_fluxes != nullptr) ? subgrid_fluxes[i] : nullptr);
    loc_orig_idx.push_back(i);
  }
  if (loc_grids.empty()) {
    return SUCCESS;
  }

  const int nloc_all = static_cast<int>(loc_grids.size());
  const bool is_mhd_ct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  const bool is_mhd = (HydroMethod == MHD_RK) || is_mhd_ct;
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  [[maybe_unused]] const bool force_cpu =
      (UseSGSModel != 0) || (is_mhd && !is_mhd_ct && UseMagneticSupernovaFeedback != 0) ||
      (is_mhd && !is_mhd_ct && stage == final_stage && StellarWindFeedback != 0);
  const bool run_on_gpu =
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      enzo::target::gpu_active() && !force_cpu;
#else
      false;
#endif

  // Step 2: Synchronize touching CT sibling components automatically for direct multi-grid
  // callers using default kInternal mode.
  if (fb_mode == enzo::rk::RkFallbackMode::kInternal && is_mhd_ct && nloc_all > 1) {
    std::vector<int> local_fail(static_cast<std::size_t>(nloc_all), 0);
    const int nom_rc =
        grid::SolveRK2_Batch(loc_grids.data(), nloc_all, stage, level, loc_nsub.data(),
                             loc_sflux.data(), region_mode, dep_tok, session_void,
                             static_cast<int>(enzo::rk::RkFallbackMode::kDefer), local_fail.data());
    if (nom_rc == FAIL) {
      return FAIL;
    }
    bool any_failed = false;
    for (int f : local_fail) {
      if (f != 0) {
        any_failed = true;
        break;
      }
    }
    if (!any_failed) {
      grid::FinalizeRK2_BatchStage(loc_grids.data(), nloc_all, stage);
      return SUCCESS;
    }
    enzo::amr::ExpandTouchingGridMask(loc_grids.data(), nloc_all, /*meta=*/nullptr,
                                      local_fail.data());
    std::vector<grid *> fb_grids;
    std::vector<int> fb_nsub;
    std::vector<fluxes *const *> fb_sflux;
    for (int i = 0; i < nloc_all; ++i) {
      if (local_fail[static_cast<std::size_t>(i)] != 0) {
        fb_grids.push_back(loc_grids[static_cast<std::size_t>(i)]);
        fb_nsub.push_back(loc_nsub[static_cast<std::size_t>(i)]);
        fb_sflux.push_back(loc_sflux[static_cast<std::size_t>(i)]);
      }
    }
    enzo::print(stderr,
                "SolveRK2_Batch (stage={}): Falling back to zero order ({} grid(s) in CT "
                "component)\n",
                stage, fb_grids.size());
    const int fb_rc = grid::SolveRK2_Batch(
        fb_grids.data(), static_cast<int>(fb_grids.size()), stage, level, fb_nsub.data(),
        fb_sflux.data(), static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr,
        static_cast<int>(enzo::rk::RkFallbackMode::kRevertAndRetry), nullptr);
    if (fb_rc == SUCCESS) {
      grid::FinalizeRK2_BatchStage(loc_grids.data(), nloc_all, stage);
    }
    return fb_rc;
  }

  // Revert every grid in the batch back to t^n before forced zero-order LLF fallback retry.
  if (fb_mode == enzo::rk::RkFallbackMode::kRevertAndRetry) {
    for (int i = 0; i < nloc_all; ++i) {
      enzo::rk::revert_grid_for_rk_fallback(loc_grids[static_cast<std::size_t>(i)], is_mhd_ct,
                                            run_on_gpu, loc_nsub[static_cast<std::size_t>(i)],
                                            loc_sflux[static_cast<std::size_t>(i)]);
    }
  }

  /* Check if local grids use heterogeneous per-patch reconstruction orders (PR 6B buckets). */
  const bool forced_fallback = (fb_mode == enzo::rk::RkFallbackMode::kRevertAndRetry);
  const int first_recon = forced_fallback ? ZERO
                                          : enzo::hp::recon_method_for_order(
                                                loc_grids[0]->GetLocalReconstructionOrder(),
                                                ReconstructionMethod, HPParams);
  bool mixed_orders = false;
  if (!forced_fallback) {
    for (int i = 1; i < nloc_all; ++i) {
      if (enzo::hp::recon_method_for_order(loc_grids[i]->GetLocalReconstructionOrder(),
                                           ReconstructionMethod, HPParams) != first_recon) {
        mixed_orders = true;
        break;
      }
    }
  }
  const int single_recon_override = first_recon;

  // Step 3: Dispatch one homogeneous reconstruction bucket across GPU sub-batches or CPU OMP.
  auto dispatch_bucket = [&](grid *const *b_grids, const int *b_nsub, fluxes *const *const *b_sflux,
                             const int *b_orig, int b_count, int b_recon) -> int {
    const int fb_flag = forced_fallback ? 1 : 0;
    const bool defer_fb = (fb_mode == enzo::rk::RkFallbackMode::kDefer);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (run_on_gpu) {
      if (mode != enzo::rk::RkRegionMode::kFull) {
        return enzo::rk::run_gpu_subbatch(b_grids, b_nsub, b_sflux, b_count, level, stage, fb_flag,
                                          mode, dep_tok, session_ptr, b_recon);
      }
      std::size_t free_b = 0, total_b = 0;
      std::size_t budget_b = std::size_t(512) * 1024u * 1024u;
      if (enzo::device_pool::query_vram_info(&free_b, &total_b) && free_b > 0) {
        const std::size_t usable = free_b / 2u;
        const std::size_t floor_b = std::size_t(64) * 1024u * 1024u;
        budget_b = (usable > floor_b) ? usable : floor_b;
      }
      const std::size_t ntot = static_cast<std::size_t>(
          enzo::hydro::core_conserved_field_count(HydroMethod, DualEnergyFormalism != 0,
                                                  is_mhd && CRModel != 0) +
          NSpecies + NColor);
      int start = 0;
      while (start < b_count) {
        std::size_t used_b = 0;
        int end = start;
        while (end < b_count) {
          const std::size_t est_cells = static_cast<std::size_t>(b_grids[end]->GetGridSize());
          const std::size_t est_b = est_cells * ntot * std::size_t(2) * sizeof(Real);
          if (end > start && used_b + est_b > budget_b) {
            break;
          }
          used_b += est_b;
          ++end;
        }
        const int sub_n = end - start;
        std::vector<int> sub_fail;
        int *sub_fail_ptr = nullptr;
        if (defer_fb) {
          sub_fail.assign(static_cast<std::size_t>(sub_n), 0);
          sub_fail_ptr = sub_fail.data();
        }
        const int rc = enzo::rk::run_gpu_subbatch(
            b_grids + start, b_nsub + start, b_sflux + start, sub_n, level, stage, fb_flag,
            enzo::rk::RkRegionMode::kFull, nullptr, nullptr, b_recon, sub_fail_ptr);
        if (rc == FAIL) {
          if (forced_fallback) {
            enzo::print(stderr, "SolveRK2_Batch (stage={}): Fallback failed, give up...\n", stage);
          }
          return FAIL;
        }
        if (defer_fb && failed_flags != nullptr && b_orig != nullptr) {
          for (int k = 0; k < sub_n; ++k) {
            if (sub_fail[static_cast<std::size_t>(k)] != 0) {
              failed_flags[b_orig[start + k]] = 1;
            }
          }
        }
        start = end;
      }
      return SUCCESS;
    }
#endif
    // Build nominal and LLF-fallback stage parameter snapshots for CPU bucket execution.
    const FLOAT stage_when = enzo::rk::rk_stage_weights(TimeStepping, stage).when;
    const FLOAT ref_time = b_grids[0]->ReturnTime() + stage_when * b_grids[0]->ReturnTimeStep();
    const enzo::rk::RkStageParams sp = enzo::rk::build_stage_params(
        stage, level, /*fallback=*/fb_flag, ref_time, b_grids[0]->PPMDiffusionParameter,
        b_grids[0]->PPMFlatteningParameter, b_grids[0]->PPMSteepeningParameter, b_recon);
    const enzo::rk::RkStageParams sp_fb = enzo::rk::build_stage_params(
        stage, level, /*fallback=*/1, ref_time, b_grids[0]->PPMDiffusionParameter,
        b_grids[0]->PPMFlatteningParameter, b_grids[0]->PPMSteepeningParameter, b_recon);
    int any_cpu_fail = 0;
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
    const int max_nt = omp_in_parallel() ? 1 : omp_get_max_threads();
    /* Prefer outer grid-level parallelism when there are at least as many grids as
       threads (zero tile overlap and zero inner barriers); fall back to intra-grid
       fused OpenMP when b_count < max_nt (e.g., single-grid 2D/3D levels). */
    const bool use_grid_omp =
        (max_nt > 1) && (b_count >= max_nt || (b_count > 1 && b_grids[0]->GetGridSize() < 8192));
#pragma omp parallel for if (use_grid_omp) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < b_count; ++gi) {
      exc_guard.run([&]() -> int {
        int rc = SUCCESS;
        if (defer_fb) {
          if (enzo::rk::run_single_grid_cpu(b_grids[gi], sp, level, b_nsub[gi], b_sflux[gi]) ==
              FAIL) {
            if (failed_flags != nullptr && b_orig != nullptr) {
              failed_flags[b_orig[gi]] = 1;
            }
          }
        } else if (forced_fallback) {
          rc = enzo::rk::run_single_grid_cpu(b_grids[gi], sp_fb, level, b_nsub[gi], b_sflux[gi]);
          if (rc == FAIL) {
            enzo::print(stderr, "SolveRK2_Batch (stage={}): Fallback failed, give up...\n", stage);
          }
        } else {
          rc = enzo::rk::run_cpu_grid_with_fallback(b_grids[gi], sp, sp_fb, stage, level,
                                                    b_nsub[gi], b_sflux[gi]);
        }
        if (rc == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          any_cpu_fail = 1;
        }
        return SUCCESS;
      });
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      return FAIL;
    }
    return (any_cpu_fail != 0) ? FAIL : SUCCESS;
  };

  // Step 4: Route uniform batch directly or partition mixed-order patches into 7 buckets.
  if (mixed_orders && mode != enzo::rk::RkRegionMode::kFull) {
    ENZO_FAIL(
        "SolveRK2_Batch: mixed LocalReconstructionOrder is only supported with "
        "RkRegionMode::kFull.\n");
  }
  if (!mixed_orders) {
    const int rc = dispatch_bucket(loc_grids.data(), loc_nsub.data(), loc_sflux.data(),
                                   loc_orig_idx.data(), nloc_all, single_recon_override);
    if (rc == FAIL) {
      return FAIL;
    }
    // Partition heterogeneous patches into deterministic order buckets matching kReconBuckets.
  } else {
    constexpr int kReconBuckets[7] = {ZERO, PLM, PPM, WENO3, WENO5, PPM5, MP5};
    std::vector<grid *> bg;
    std::vector<int> bn;
    std::vector<fluxes *const *> bf;
    std::vector<int> bo;
    for (int b_recon : kReconBuckets) {
      bg.clear();
      bn.clear();
      bf.clear();
      bo.clear();
      for (int i = 0; i < nloc_all; ++i) {
        if (enzo::hp::recon_method_for_order(loc_grids[i]->GetLocalReconstructionOrder(),
                                             ReconstructionMethod, HPParams) == b_recon) {
          bg.push_back(loc_grids[i]);
          bn.push_back(loc_nsub[i]);
          bf.push_back(loc_sflux[i]);
          bo.push_back(loc_orig_idx[i]);
        }
      }
      if (!bg.empty()) {
        if (dispatch_bucket(bg.data(), bn.data(), bf.data(), bo.data(), static_cast<int>(bg.size()),
                            b_recon) == FAIL) {
          return FAIL;
        }
      }
    }
  }

  // Step 5: Refresh density-trigger diagnostics once after completing the final RK stage.
  if (fb_mode == enzo::rk::RkFallbackMode::kInternal &&
      (mode == enzo::rk::RkRegionMode::kFull ||
       mode == enzo::rk::RkRegionMode::kBoundaryAndUpdate)) {
    grid::FinalizeRK2_BatchStage(loc_grids.data(), nloc_all, stage);
  }
  return SUCCESS;
}
