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
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "SuperNova.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

namespace enzo::rk {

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

inline std::size_t align_up_64(std::size_t n) noexcept {
  return (n + std::size_t(63)) & ~std::size_t(63);
}

inline int compute_species_renorm_count_host() noexcept {
  if (NoMultiSpeciesButColors) {
    return NSpecies;
  }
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

RkStageParams build_stage_params(int stage, int fallback, FLOAT ref_time, int ppm_flat,
                                 int ppm_steep, int recon_override = -1) {
  RkStageParams sp{};
  const bool is_mhd = (HydroMethod == MHD_RK);
  const bool use_de = (DualEnergyFormalism != 0);
  const bool use_cr = (is_mhd && CRModel != 0);

  sp.eq = enzo::rk::make_rk_eq_layout(is_mhd, use_de, use_cr, NSpecies, NColor,
                                      compute_species_renorm_count_host(),
                                      NoMultiSpeciesButColors ? 1 : 0);

  sp.eos_p = enzo::eos::make_params_at_time(EOSType, ref_time);
  const enzo::rk::RkStageWeights sw = enzo::rk::rk_stage_weights(TimeStepping, stage);
  sp.time_stepping = TimeStepping;
  sp.stage = stage;
  sp.final_stage = sw.final_stage;
  sp.fallback = fallback;
  /* On fallback after reverting to OldBaryonField and zeroing fluxes, take a full Euler step. */
  sp.c1 = (fallback > 0 && stage == sw.final_stage) ? Real(1.0) : sw.c1;
  sp.c2 = (fallback > 0 && stage == sw.final_stage) ? Real(1.0) : sw.c2;
  sp.flux_coef = (fallback > 0 && stage == sw.final_stage) ? Real(1.0) : sw.flux_coef;
  const int eff_recon = (recon_override >= 0) ? recon_override : ReconstructionMethod;
  sp.recon = (fallback > 0) ? ZERO : eff_recon;
  sp.cons_plm =
      (fallback == 0 && is_mhd && eff_recon == PLM && ConservativeReconstruction == 1) ? 1 : 0;
  sp.riemann = (fallback > 0) ? LLF : RiemannSolver;
  sp.ppm_flattening = (ppm_flat == INT_UNDEFINED) ? 1 : ppm_flat;
  sp.ppm_steepening = (ppm_steep == INT_UNDEFINED) ? 1 : ppm_steep;
  sp.use_char_proj = (fallback == 0 && (eff_recon == WENO5 || eff_recon == PPM5))
                         ? HPParams.use_char_projection
                         : 0;
  sp.use_transverse_lap = (fallback == 0 && (eff_recon == WENO5 || eff_recon == PPM5))
                              ? HPParams.use_transverse_laplacian
                              : 0;
  sp.use_fofc = (fallback == 0) ? HPParams.use_fofc : 0;
  sp.use_shock_flat = (fallback == 0) ? HPParams.use_ppm_flattening : 0;

  sp.coordinate = static_cast<int>(Coordinate);
  sp.comoving = ComovingCoordinates ? 1 : 0;
  sp.flux_correction = FluxCorrection ? 1 : 0;
  sp.nghost = NumberOfGhostZones;
  sp.problem_type = ProblemType;
  sp.has_gravity_src =
      (SelfGravity || ExternalGravity || UniformGravity || PointSourceGravity > 0) ? 1 : 0;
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
  if (is_mhd && C_p != Real(0.0)) {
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

bool populate_grid_desc(grid *g, const RkStageParams &sp, int level, bool on_device, RkGridDesc &gd,
                        std::vector<RkSubgridFaceDesc> subfaces_out[3], int grid_desc_idx, int nsub,
                        fluxes *const *sflux) {
  gd = RkGridDesc{};
  for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
    gd.bf_map[i] = -1;
  }

  const bool is_mhd = (sp.eq.is_mhd != 0);
  gd.rank = g->GetGridRank();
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
  gd.phi_damp = is_mhd ? static_cast<Real>(std::exp(-static_cast<double>(sp.c2) *
                                                    static_cast<double>(gd.dt) * sp.ch_over_cp_sq))
                       : Real(1.0);

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = is_mhd;
  opts.require_phi_for_mhd_rk = is_mhd;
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
    gd.bf_map[sp.eq.iPhi] = ctx.mhd.Phi;
    if (sp.eq.cr_model) {
      gd.bf_map[sp.eq.iCR] = ctx.hydro.CR;
    }
  }

  int nf = sp.eq.neq;
  if (MultiSpecies) {
    gd.de_idx = ctx.species.De;
    gd.hi_idx = ctx.species.HI;
    gd.hii_idx = ctx.species.HII;
    gd.hei_idx = ctx.species.HeI;
    gd.heii_idx = ctx.species.HeII;
    gd.heiii_idx = ctx.species.HeIII;
    gd.bf_map[nf++] = ctx.species.HI;
    gd.bf_map[nf++] = ctx.species.HII;
    gd.bf_map[nf++] = ctx.species.HeI;
    gd.bf_map[nf++] = ctx.species.HeII;
    gd.bf_map[nf++] = ctx.species.HeIII;
    if (MultiSpecies > 1) {
      gd.hm_idx = ctx.species.HM;
      gd.h2i_idx = ctx.species.H2I;
      gd.h2ii_idx = ctx.species.H2II;
      gd.bf_map[nf++] = ctx.species.HM;
      gd.bf_map[nf++] = ctx.species.H2I;
      gd.bf_map[nf++] = ctx.species.H2II;
    }
    if (MultiSpecies > 2) {
      gd.di_idx = ctx.species.DI;
      gd.dii_idx = ctx.species.DII;
      gd.hdi_idx = ctx.species.HDI;
      gd.bf_map[nf++] = ctx.species.DI;
      gd.bf_map[nf++] = ctx.species.DII;
      gd.bf_map[nf++] = ctx.species.HDI;
    }
  }
  if (ctx.colours.Metal != -1) {
    gd.bf_map[nf++] = ctx.colours.Metal;
    if (StarMakerTypeIaSNe) {
      gd.bf_map[nf++] = ctx.colours.MetalIa;
    }
    if (StarMakerTypeIISNeMetalField) {
      gd.bf_map[nf++] = ctx.colours.MetalII;
    }
    if (MultiMetals || TestProblemData.MultiMetals) {
      gd.bf_map[nf++] = ctx.colours.Metal + 1;
      gd.bf_map[nf++] = ctx.colours.Metal + 2;
    }
  }
  if (ctx.colours.SNColour != -1) {
    gd.bf_map[nf++] = ctx.colours.SNColour;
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

  const bool has_acc = (sp.has_gravity_src != 0) && (g->HasAccelerationField(0) != false);
  gd.has_accel = has_acc ? 1 : 0;

  if (on_device) {
    std::uint32_t rmask = enzo::target::kOldBaryons;
    if (has_acc) {
      rmask |= enzo::target::kAccel;
    }
    g->RequireOnDevice(rmask, enzo::target::AccessMode::kReadOnly);
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    gd.baryon_slab = g->GetDeviceBaryonSlab();
    gd.old_baryon_slab = g->GetDeviceOldBaryonSlab();
    gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.old_baryon_stride = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
    gd.accel_slab = has_acc ? g->GetDeviceAccelSlab() : nullptr;
    gd.accel_stride = has_acc ? static_cast<std::size_t>(g->GetAccelFieldStride()) : 0;
  } else {
    g->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons |
                         (has_acc ? enzo::target::kAccel : enzo::target::kNone),
                     enzo::target::AccessMode::kReadWrite);
    gd.baryon_slab = g->GetBaryonSlabHost();
    gd.old_baryon_slab = g->GetOldBaryonSlabHost();
    gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.old_baryon_stride = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
    gd.accel_slab = has_acc ? g->GetAccelSlabHost() : nullptr;
    gd.accel_stride = has_acc ? static_cast<std::size_t>(g->GetAccelFieldStride()) : 0;
  }

  /* Pack subgrid flux face descriptors (matches Grid_SaveSubgridFluxes.C exactly). */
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

inline int find_segment_rk(const std::size_t *offs, int nseg, std::size_t idx) noexcept {
  return static_cast<int>(
      enzo::batch::upper_bound_segment(offs, static_cast<std::size_t>(nseg), idx));
}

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

  Real core_flux[kMaxRkCoreEq] = {};
  const bool use_trans = (sp.fallback == 0) && (sp.use_transverse_lap != 0) && (gd.rank >= 2) &&
                         (sp.recon == WENO5 || sp.recon == PPM5);
  const int err = use_trans ? eval_interface_core_flux_transverse(gd, base[0], base[1], base[2],
                                                                  axis, f_idx, sp, core_flux)
                            : eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_idx,
                                                       sp, core_flux);
  if (err != 0 && d_grid_fail_slot != nullptr) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
    *d_grid_fail_slot = 1;
  }

  const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
  Real *dst = d_flux + gd.flux_offset + iflux;
  for (int f = 0; f < eq.neq; ++f) {
    dst[static_cast<std::size_t>(f) * fstride] = core_flux[f];
  }
  eval_interface_species_flux(gd, base[0], base[1], base[2], axis, f_idx, sp, core_flux[eq.iD], dst,
                              fstride);
}

inline void compute_axis_geo_factors(const RkGridDesc &gd, const RkStageParams &sp, int axis, int i,
                                     int j, Real &geofacl, Real &geofacr, FLOAT &scale_d,
                                     Real &scale_r) noexcept {
  const auto &eq = sp.eq;
  const FLOAT dtdx_d = gd.dt / (gd.a * gd.cell_width[axis]);
  geofacl = Real(1.0);
  geofacr = Real(1.0);
  scale_d = dtdx_d;
  scale_r = static_cast<Real>(dtdx_d);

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
}

inline void accumulate_subgrid_face_flux(const RkGridDesc &gd, const RkSubgridFaceDesc &sf,
                                         const RkStageParams &sp, const Real *d_flux) noexcept {
  const std::size_t fstride = static_cast<std::size_t>(gd.flux_size);
  const Real *fbase = d_flux + gd.flux_offset;
  const Real coef_dtdx = sp.flux_coef * sf.dtdx;
  const int fx0 = gd.flux_dims[0];
  const int fx1 = gd.flux_dims[1];
  const int fd0 = sf.fdim[0];
  const int fd1 = sf.fdim[1];
  const std::size_t face_sz = static_cast<std::size_t>(sf.face_size);

  for (int k = sf.start[2]; k <= sf.end[2]; ++k) {
    for (int j = sf.start[1]; j <= sf.end[1]; ++j) {
      for (int i = sf.start[0]; i <= sf.end[0]; ++i) {
        const std::size_t iflux = static_cast<std::size_t>(
            (k - sf.start[2]) * fd1 * fd0 + (j - sf.start[1]) * fd0 + (i - sf.start[0]));
        const std::size_t igf = static_cast<std::size_t>(i + j * fx0 + k * fx0 * fx1);
        for (int rf = 0; rf < sp.eq.ntotal; ++rf) {
          const int bf = gd.bf_map[rf];
          if (bf < 0 || bf >= sf.nbf) {
            continue;
          }
          const std::size_t dst_off = static_cast<std::size_t>(bf) * face_sz + iflux;
          sf.left_base[dst_off] += coef_dtdx * fbase[static_cast<std::size_t>(rf) * fstride + igf];
          sf.right_base[dst_off] +=
              coef_dtdx * fbase[static_cast<std::size_t>(rf) * fstride + igf +
                                static_cast<std::size_t>(sf.right_flux_offset)];
        }
      }
    }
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

  const Real c1 = sp.c1;
  const Real omc1 = Real(1.0) - c1;
  const Real c2 = sp.c2;

  const Real D_p =
      c1 * rho_o + omc1 * rho + c2 * du_base[static_cast<std::size_t>(eq.iD) * du_stride];
  const Real S1_p = c1 * rho_o * vx_o + omc1 * rho * vx +
                    c2 * du_base[static_cast<std::size_t>(eq.iS1) * du_stride];
  const Real S2_p = c1 * rho_o * vy_o + omc1 * rho * vy +
                    c2 * du_base[static_cast<std::size_t>(eq.iS2) * du_stride];
  const Real S3_p = c1 * rho_o * vz_o + omc1 * rho * vz +
                    c2 * du_base[static_cast<std::size_t>(eq.iS3) * du_stride];
  const Real Tau_p = c1 * rho_o * te_o + omc1 * rho * te +
                     c2 * du_base[static_cast<std::size_t>(eq.iEtot) * du_stride];
  const Real Eint_p = eq.dual_energy
                          ? (c1 * rho_o * ge_o + omc1 * rho * ge +
                             c2 * du_base[static_cast<std::size_t>(eq.iEint) * du_stride])
                          : Real(0.0);

  Real B1_p = Real(0.0), B2_p = Real(0.0), B3_p = Real(0.0);
  Real Phi_p = Real(0.0), Ecr_p = Real(0.0);
  if (eq.is_mhd) {
    const int f_b1 = gd.bf_map[eq.iBx];
    const int f_b2 = gd.bf_map[eq.iBy];
    const int f_b3 = gd.bf_map[eq.iBz];
    const int f_phi = gd.bf_map[eq.iPhi];
    B1_p = c1 * old_slab[static_cast<std::size_t>(f_b1) * ofs + igrid] +
           omc1 * slab[static_cast<std::size_t>(f_b1) * fs + igrid] +
           c2 * du_base[static_cast<std::size_t>(eq.iBx) * du_stride];
    B2_p = c1 * old_slab[static_cast<std::size_t>(f_b2) * ofs + igrid] +
           omc1 * slab[static_cast<std::size_t>(f_b2) * fs + igrid] +
           c2 * du_base[static_cast<std::size_t>(eq.iBy) * du_stride];
    B3_p = c1 * old_slab[static_cast<std::size_t>(f_b3) * ofs + igrid] +
           omc1 * slab[static_cast<std::size_t>(f_b3) * fs + igrid] +
           c2 * du_base[static_cast<std::size_t>(eq.iBz) * du_stride];
    Phi_p = c1 * old_slab[static_cast<std::size_t>(f_phi) * ofs + igrid] +
            omc1 * slab[static_cast<std::size_t>(f_phi) * fs + igrid] +
            c2 * du_base[static_cast<std::size_t>(eq.iPhi) * du_stride];
    if (eq.cr_model) {
      const int f_cr = gd.bf_map[eq.iCR];
      Ecr_p = c1 * old_slab[static_cast<std::size_t>(f_cr) * ofs + igrid] +
              omc1 * slab[static_cast<std::size_t>(f_cr) * fs + igrid] +
              c2 * du_base[static_cast<std::size_t>(eq.iCR) * du_stride];
    }
  }
  return hp::is_provisional_state_troubled(
             D_p, S1_p, S2_p, S3_p, Tau_p, B1_p, B2_p, B3_p, Phi_p, Ecr_p, eq.is_mhd, eq.cr_model,
             eq.dual_energy, sp.eos_p.eos_type, Eint_p, sp.small_rho, sp.p_floor, sp.gamma)
             ? 1
             : 0;
}

inline void apply_fofc_face_delta(const RkGridDesc &gd, const RkStageParams &sp,
                                  const RkStageParams &sp_lo, int axis, int f_idx, int t1, int t2,
                                  Real *dU_all, const RkSubgridFaceDesc *axis_subfaces) noexcept {
  const auto &eq = sp.eq;
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  int base[3] = {0, 0, 0};
  base[t1_a] = t1;
  base[t2_a] = t2;

  Real f_hi[kMaxRkCoreEq] = {};
  Real f_lo[kMaxRkCoreEq] = {};
  const bool use_trans = (sp.fallback == 0) && (sp.use_transverse_lap != 0) && (gd.rank >= 2) &&
                         (sp.recon == WENO5 || sp.recon == PPM5);
  if (use_trans) {
    eval_interface_core_flux_transverse(gd, base[0], base[1], base[2], axis, f_idx, sp, f_hi);
  } else {
    eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_idx, sp, f_hi);
  }
  eval_interface_core_flux(gd, base[0], base[1], base[2], axis, f_idx, sp_lo, f_lo);

  Real df_all[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < eq.neq; ++f) {
    df_all[f] = f_lo[f] - f_hi[f];
  }
  if (eq.ntotal > eq.neq) {
    Real sp_hi[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    Real sp_lo_f[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    eval_interface_species_flux(gd, base[0], base[1], base[2], axis, f_idx, sp, f_hi[eq.iD], sp_hi,
                                1);
    eval_interface_species_flux(gd, base[0], base[1], base[2], axis, f_idx, sp_lo, f_lo[eq.iD],
                                sp_lo_f, 1);
    for (int f = eq.neq; f < eq.ntotal; ++f) {
      df_all[f] = sp_lo_f[f] - sp_hi[f];
    }
  }

  const int act_x = gd.active[0];
  const int act_y = gd.active[1];
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);

  /* Left adjacent cell (axis coord = f_idx - 1; face f_idx is its RIGHT face -> geofacr). */
  if (f_idx > 0) {
    int c[3] = {0, 0, 0};
    c[axis] = f_idx - 1;
    c[t1_a] = t1 - gd.start[t1_a];
    c[t2_a] = t2 - gd.start[t2_a];
    Real gl = Real(1.0), gr = Real(1.0), sr = Real(0.0);
    FLOAT sd = FLOAT(0.0);
    compute_axis_geo_factors(gd, sp, axis, gd.start[0] + c[0], gd.start[1] + c[1], gl, gr, sd, sr);
    const Real sc_l = eq.is_mhd ? static_cast<Real>(gr * sd) : (gr * sr);
    const std::size_t aidx = static_cast<std::size_t>(c[0] + act_x * (c[1] + act_y * c[2]));
    Real *dubase = dU_all + gd.du_offset + aidx;
    for (int f = 0; f < eq.ntotal; ++f) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase[static_cast<std::size_t>(f) * du_stride] -= sc_l * df_all[f];
    }
  }
  /* Right adjacent cell (axis coord = f_idx; face f_idx is its LEFT face -> geofacl). */
  if (f_idx < gd.active[axis]) {
    int c[3] = {0, 0, 0};
    c[axis] = f_idx;
    c[t1_a] = t1 - gd.start[t1_a];
    c[t2_a] = t2 - gd.start[t2_a];
    Real gl = Real(1.0), gr = Real(1.0), sr = Real(0.0);
    FLOAT sd = FLOAT(0.0);
    compute_axis_geo_factors(gd, sp, axis, gd.start[0] + c[0], gd.start[1] + c[1], gl, gr, sd, sr);
    const Real sc_r = eq.is_mhd ? static_cast<Real>(gl * sd) : (gl * sr);
    const std::size_t aidx = static_cast<std::size_t>(c[0] + act_x * (c[1] + act_y * c[2]));
    Real *dubase = dU_all + gd.du_offset + aidx;
    for (int f = 0; f < eq.ntotal; ++f) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      dubase[static_cast<std::size_t>(f) * du_stride] += sc_r * df_all[f];
    }
  }
  /* Keep AMR subgrid flux registers consistent with the FOFC-corrected face flux. */
  if (sp.flux_correction != 0 && axis_subfaces != nullptr && gd.subface_count[axis] > 0) {
    int fc[3] = {0, 0, 0};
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
      int lo[3] = {fc[0] - sf.start[0], fc[1] - sf.start[1], fc[2] - sf.start[2]};
      lo[axis] = 0;
      const std::size_t iflux =
          static_cast<std::size_t>(lo[2] * sf.fdim[1] * sf.fdim[0] + lo[1] * sf.fdim[0] + lo[0]);
      const std::size_t face_sz = static_cast<std::size_t>(sf.face_size);
      const Real coef_dtdx = sp.flux_coef * sf.dtdx;
      for (int rf = 0; rf < eq.ntotal; ++rf) {
        const int bf = gd.bf_map[rf];
        if (bf < 0 || bf >= sf.nbf) {
          continue;
        }
        const std::size_t dst_off = static_cast<std::size_t>(bf) * face_sz + iflux;
        const Real dsf = coef_dtdx * df_all[rf];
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

ENZO_END_DECLARE_TARGET

/* Host-side per-grid CPU fallback (supports UseSGSModel & UseMagneticSupernovaFeedback). */
int run_single_grid_cpu(grid *g, const RkStageParams &sp, int level, int nsub,
                        fluxes *const *sflux) {
  const bool is_mhd = (sp.eq.is_mhd != 0);
  if (sp.stage == sp.final_stage && is_mhd && StellarWindFeedback) {
    g->ReduceWindBoundary();
  }

  RkGridDesc gd{};
  std::vector<RkSubgridFaceDesc> subfaces[3];
  if (!populate_grid_desc(g, sp, level, /*on_device=*/false, gd, subfaces, 0, nsub, sflux)) {
    return FAIL;
  }

  enzo::ScratchScope sc;
  Real *dU_buf = sc.alloc_zeroed<Real>(static_cast<std::size_t>(sp.eq.ntotal) *
                                       static_cast<std::size_t>(gd.active_size));
  Real *flux_buf = sc.alloc_zeroed<Real>(static_cast<std::size_t>(sp.eq.ntotal) *
                                         static_cast<std::size_t>(gd.flux_size));

  const int act_x = gd.active[0];
  const int act_y = gd.active[1];

  for (int axis = 0; axis < gd.rank; ++axis) {
    const int t1_a = (axis + 1) % 3;
    const int t2_a = (axis + 2) % 3;
    const int nt1 = gd.active[t1_a];
    const int nt2 = gd.active[t2_a];
    const int n_faces = gd.active[axis] + 1;
    std::int32_t err_f = 0;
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
  }

  for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
    for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
      for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
        const std::size_t aidx = static_cast<std::size_t>(
            (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
        apply_cell_source_terms(gd, i, j, k, sp, dU_buf, aidx);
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

  /* Optional a posteriori First-Order Flux Correction (Clain et al. 2011; Dumbser et al. 2014). */
  if (sp.use_fofc != 0 && sp.fallback == 0) {
    int any_troubled = 0;
    std::int32_t *troubled =
        sc.alloc_zeroed<std::int32_t>(static_cast<std::size_t>(gd.active_size));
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
          const int t = check_fofc_cell(gd, ig, aidx, sp, dU_buf);
          troubled[aidx] = t;
          any_troubled |= t;
        }
      }
    }
    if (any_troubled != 0) {
      RkStageParams sp_lo = sp;
      sp_lo.fallback = 1;
      sp_lo.recon = ZERO;
      sp_lo.riemann = LLF;
      sp_lo.use_transverse_lap = 0;
      sp_lo.use_char_proj = 0;
      for (int axis = 0; axis < gd.rank; ++axis) {
        const int t1_a = (axis + 1) % 3;
        const int t2_a = (axis + 2) % 3;
        const int nt1 = gd.active[t1_a];
        const int nt2 = gd.active[t2_a];
        const int n_faces = gd.active[axis] + 1;
        for (int o2 = 0; o2 < nt2; ++o2) {
          for (int o1 = 0; o1 < nt1; ++o1) {
            const int t1 = gd.start[t1_a] + o1;
            const int t2 = gd.start[t2_a] + o2;
            for (int f_idx = 0; f_idx < n_faces; ++f_idx) {
              int cl[3] = {0, 0, 0};
              cl[axis] = f_idx - 1;
              cl[t1_a] = o1;
              cl[t2_a] = o2;
              int cr[3] = {cl[0], cl[1], cl[2]};
              cr[axis] = f_idx;
              const bool tl =
                  (f_idx > 0) &&
                  (troubled[static_cast<std::size_t>(cl[0] + act_x * (cl[1] + act_y * cl[2]))] !=
                   0);
              const bool tr =
                  (f_idx < gd.active[axis]) &&
                  (troubled[static_cast<std::size_t>(cr[0] + act_x * (cr[1] + act_y * cr[2]))] !=
                   0);
              if (tl || tr) {
                const RkSubgridFaceDesc *sfd =
                    subfaces[axis].empty() ? nullptr : subfaces[axis].data();
                apply_fofc_face_delta(gd, sp, sp_lo, axis, f_idx, t1, t2, dU_buf, sfd);
              }
            }
          }
        }
      }
    }
  }

  int fail_flag = 0;
  for (int k = gd.start[2]; k <= gd.end[2]; ++k) {
    for (int j = gd.start[1]; j <= gd.end[1]; ++j) {
      for (int i = gd.start[0]; i <= gd.end[0]; ++i) {
        const std::size_t ig = (static_cast<std::size_t>(k) * static_cast<std::size_t>(gd.dims[1]) +
                                static_cast<std::size_t>(j)) *
                                   static_cast<std::size_t>(gd.dims[0]) +
                               static_cast<std::size_t>(i);
        const std::size_t aidx = static_cast<std::size_t>(
            (i - gd.start[0]) + act_x * ((j - gd.start[1]) + act_y * (k - gd.start[2])));
        if (update_prim_cell(gd, ig, aidx, sp, dU_buf) != 0) {
          fail_flag = 1;
          break;
        }
      }
      if (fail_flag) {
        break;
      }
    }
    if (fail_flag) {
      break;
    }
  }

  if (fail_flag) {
    return FAIL;
  }
  return SUCCESS;
}

void update_max_density_diagnostics_batch(grid *const grids[], int ngrids,
                                          [[maybe_unused]] bool on_device) {
  if (OutputOnDensity != 1 && StopFirstTimeAtDensity <= 0.0 &&
      StopFirstTimeAtMetalEnrichedDensity <= 0.0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && StopFirstTimeAtMetalEnrichedDensity <= 0.0) {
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
/* Launches one axis of GPU face-flux -> divergence -> subgrid-flux accumulation.
   mode_filter: 0 = kFull, 1 = kInteriorOnly (async), 2 = kBoundaryAndUpdate. */
void launch_gpu_rk_axis(const RkOverlapSession &sess, int axis, int mode_filter,
                        std::uint8_t *dep_tok) noexcept {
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
      compute_one_rk_face(gd, *d_sp, axis, fcoords[axis], t1, t2, d_flux, &d_grid_fail[g]);
    }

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

  /* Subgrid fluxes for this axis directly into lazy FluxDeviceSlab. */
  if (sess.stage_params.flux_correction && sess.num_subfaces[axis] > 0) {
    const int nsf = sess.num_subfaces[axis];
    const RkSubgridFaceDesc *d_sfd =
        reinterpret_cast<const RkSubgridFaceDesc *>(d_meta_b + sess.off_subfaces[axis]);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_sfd, d_flux)
    for (int s = 0; s < nsf; ++s) {
      const RkSubgridFaceDesc &sf = d_sfd[s];
      accumulate_subgrid_face_flux(d_descs[sf.grid_idx], sf, *d_sp, d_flux);
    }
  }
}

void launch_gpu_rk_sources(const RkOverlapSession &sess, int mode_filter,
                           std::uint8_t *dep_tok) noexcept {
  const int dev = enzo::target::target_device();
  const int ng = sess.num_grids;
  const int stencil_r = sess.stencil_r;
  const std::uint8_t *d_meta_b = static_cast<const std::uint8_t *>(sess.d_meta);
  const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
  const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
  const std::size_t *d_du_offs = reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
  Real *d_du = sess.d_du;
  const std::size_t total_ac = sess.total_active_cells;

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

void launch_gpu_rk_update_and_check(const RkOverlapSession &sess, int *h_any_fail_out,
                                    std::int32_t *h_grid_fail_out) noexcept {
  const int dev = enzo::target::target_device();
  const int ng = sess.num_grids;
  std::uint8_t *d_meta_b = static_cast<std::uint8_t *>(sess.d_meta);
  const RkStageParams *d_sp = reinterpret_cast<const RkStageParams *>(d_meta_b + sess.off_params);
  const RkGridDesc *d_descs = reinterpret_cast<const RkGridDesc *>(d_meta_b + sess.off_descs);
  const std::size_t *d_du_offs = reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_du_offs);
  const Real *d_du = sess.d_du;
  std::int32_t *d_grid_fail = reinterpret_cast<std::int32_t *>(d_meta_b + sess.off_grid_fail);
  const std::size_t total_ac = sess.total_active_cells;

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

bool prepare_gpu_session(grid *const grids[], const int *nsub_arr, fluxes *const *const *sflux_arr,
                         int ngrids, int level, int stage, int fallback, RkOverlapSession &sess,
                         int recon_override = -1) {
  sess.release();
  if (ngrids <= 0) {
    return true;
  }

  const FLOAT stage_when = enzo::rk::rk_stage_weights(TimeStepping, stage).when;
  const FLOAT ref_time = grids[0]->ReturnTime() + stage_when * grids[0]->ReturnTimeStep();
  const RkStageParams sp =
      build_stage_params(stage, fallback, ref_time, grids[0]->ReturnPPMFlatteningParameter(),
                         grids[0]->ReturnPPMSteepeningParameter(), recon_override);
  sess.stage_params = sp;
  sess.level = level;
  sess.stage = stage;
  sess.stencil_r = (sp.recon == PPM || sp.recon == WENO5 || sp.recon == PPM5 ||
                    sp.use_transverse_lap != 0 || sp.use_fofc != 0)
                       ? 4
                       : ((sp.recon == WENO3) ? 3 : ((sp.recon == PLM) ? 2 : 1));
  sess.num_grids = ngrids;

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
    sess.num_subfaces[axis] = static_cast<int>(subfaces[axis].size());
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

int run_gpu_subbatch(grid *const grids[], const int *nsub_arr, fluxes *const *const *sflux_arr,
                     int ngrids, int level, int stage, int fallback, RkRegionMode mode,
                     std::uint8_t *dep_tok, RkOverlapSession *session_ptr,
                     int recon_override = -1) {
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

  if (mode == RkRegionMode::kInteriorOnly) {
    sess.async_dep_tok = dep_tok;
    sess.async_pending = (dep_tok != nullptr);
    for (int axis = 0; axis < max_rank; ++axis) {
      launch_gpu_rk_axis(sess, axis, /*mode_filter=*/1, dep_tok);
    }
    launch_gpu_rk_sources(sess, /*mode_filter=*/1, dep_tok);
    return SUCCESS;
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
    for (int axis = 0; axis < max_rank; ++axis) {
      launch_gpu_rk_axis(sess, axis, /*mode_filter=*/0, nullptr);
    }
    launch_gpu_rk_sources(sess, /*mode_filter=*/0, nullptr);
  }

  int any_fail = 0;
  std::vector<std::int32_t> grid_fail(static_cast<std::size_t>(sess.num_grids), 0);
  if (sess.stage_params.use_fofc != 0 && fallback == 0 && sess.total_active_cells > 0) {
    const std::size_t mask_bytes = sess.total_active_cells * sizeof(std::int32_t);
    std::int32_t *d_mask =
        static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(mask_bytes));
    if (d_mask == nullptr) {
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
      int any_troubled = 0;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_du_offs, d_du, d_mask) reduction(| : any_troubled)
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
        const int t = check_fofc_cell(gd, ig, aidx, *d_sp, d_du);
        d_mask[idx] = t;
        any_troubled |= t;
      }
      if (any_troubled != 0) {
        RkStageParams sp_lo = sess.stage_params;
        sp_lo.fallback = 1;
        sp_lo.recon = ZERO;
        sp_lo.riemann = LLF;
        sp_lo.use_transverse_lap = 0;
        sp_lo.use_char_proj = 0;
        const std::size_t *d_flux_offs =
            reinterpret_cast<const std::size_t *>(d_meta_b + sess.off_flux_offs);
        const std::size_t total_fc = sess.total_flux_cells;
        for (int axis = 0; axis < max_rank; ++axis) {
          const bool has_sfd = (sess.stage_params.flux_correction && sess.num_subfaces[axis] > 0);
          const RkSubgridFaceDesc *d_sfd = reinterpret_cast<const RkSubgridFaceDesc *>(
              has_sfd ? (d_meta_b + sess.off_subfaces[axis]) : d_meta_b);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_sp, d_descs, d_flux_offs, d_du, d_mask, d_sfd) firstprivate(sp_lo, has_sfd)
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
            const int f_idx = fcoords[axis];
            const int ax = gd.active[0];
            const int ay = gd.active[1];
            int cl[3] = {fc0, fc1, fc2};
            cl[axis] = f_idx - 1;
            int cr[3] = {fc0, fc1, fc2};
            const bool tl =
                (f_idx > 0) &&
                (d_mask[gd.active_cell_offset +
                        static_cast<std::size_t>(cl[0] + ax * (cl[1] + ay * cl[2]))] != 0);
            const bool tr =
                (f_idx < gd.active[axis]) &&
                (d_mask[gd.active_cell_offset +
                        static_cast<std::size_t>(cr[0] + ax * (cr[1] + ay * cr[2]))] != 0);
            if (tl || tr) {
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
  launch_gpu_rk_update_and_check(sess, &any_fail, grid_fail.data());

  if (any_fail != 0) {
    if (fallback > 0) {
      sess.release();
      return FAIL;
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
      g->CopyOldBaryonFieldToBaryonField();
      if (nsub_arr != nullptr && sflux_arr != nullptr) {
        g->ZeroFluxes(const_cast<fluxes **>(sflux_arr[gi]), nsub_arr[gi]);
      }
      fb_grids.push_back(g);
      fb_nsub.push_back((nsub_arr != nullptr) ? nsub_arr[gi] : 0);
      fb_sflux.push_back((sflux_arr != nullptr) ? sflux_arr[gi] : nullptr);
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

int run_cpu_grid_with_fallback(grid *g, const RkStageParams &sp, const RkStageParams &sp_fb,
                               int stage, int level, int nsub, fluxes *const *sf) {
  if (run_single_grid_cpu(g, sp, level, nsub, sf) == FAIL) {
    enzo::print(stderr, "SolveRK2_Batch (stage={}): Falling back to zero order\n", stage);
    g->CopyOldBaryonFieldToBaryonField();
    if (sf != nullptr && nsub > 0) {
      g->ZeroFluxes(const_cast<fluxes **>(sf), nsub);
    }
    if (run_single_grid_cpu(g, sp_fb, level, nsub, sf) == FAIL) {
      enzo::print(stderr, "SolveRK2_Batch (stage={}): Fallback failed, give up...\n", stage);
      return FAIL;
    }
  }
  return SUCCESS;
}

}  // namespace

}  // namespace enzo::rk

int grid::SolveRK2_Batch(grid *const grids[], int num_grids, int stage, int level,
                         const int num_subgrids[], fluxes *const *const subgrid_fluxes[],
                         [[maybe_unused]] int region_mode, [[maybe_unused]] std::uint8_t *dep_tok,
                         [[maybe_unused]] void *session_void) {
  if (num_grids <= 0 || grids == nullptr) {
    return SUCCESS;
  }
  [[maybe_unused]] const auto mode = static_cast<enzo::rk::RkRegionMode>(region_mode);
  [[maybe_unused]] auto *session_ptr = static_cast<enzo::rk::RkOverlapSession *>(session_void);

  /* Gather rank-local active baryon grids. */
  std::vector<grid *> loc_grids;
  std::vector<int> loc_nsub;
  std::vector<fluxes *const *> loc_sflux;
  loc_grids.reserve(static_cast<std::size_t>(num_grids));
  loc_nsub.reserve(static_cast<std::size_t>(num_grids));
  loc_sflux.reserve(static_cast<std::size_t>(num_grids));
  for (int i = 0; i < num_grids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }
    loc_grids.push_back(g);
    loc_nsub.push_back((num_subgrids != nullptr) ? num_subgrids[i] : 0);
    loc_sflux.push_back((subgrid_fluxes != nullptr) ? subgrid_fluxes[i] : nullptr);
  }
  if (loc_grids.empty()) {
    return SUCCESS;
  }

  /* Check if local grids use heterogeneous per-patch reconstruction orders (PR 6B buckets). */
  const int nloc_all = static_cast<int>(loc_grids.size());
  const int first_recon = enzo::hp::recon_method_for_order(
      loc_grids[0]->GetLocalReconstructionOrder(), ReconstructionMethod, HPParams);
  bool mixed_orders = false;
  for (int i = 1; i < nloc_all; ++i) {
    if (enzo::hp::recon_method_for_order(loc_grids[i]->GetLocalReconstructionOrder(),
                                         ReconstructionMethod, HPParams) != first_recon) {
      mixed_orders = true;
      break;
    }
  }
  const int single_recon_override = first_recon;

  const bool is_mhd = (HydroMethod == MHD_RK);
  const int final_stage = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage;
  [[maybe_unused]] const bool force_cpu =
      (UseSGSModel != 0) || (is_mhd && UseMagneticSupernovaFeedback != 0) ||
      (is_mhd && stage == final_stage && StellarWindFeedback != 0);

  auto dispatch_bucket = [&](grid *const *b_grids, const int *b_nsub, fluxes *const *const *b_sflux,
                             int b_count, int b_recon) -> int {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active() && !force_cpu) {
      if (mode != enzo::rk::RkRegionMode::kFull) {
        return enzo::rk::run_gpu_subbatch(b_grids, b_nsub, b_sflux, b_count, level, stage,
                                          /*fallback=*/0, mode, dep_tok, session_ptr, b_recon);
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
        const int rc = enzo::rk::run_gpu_subbatch(
            b_grids + start, b_nsub + start, b_sflux + start, end - start, level, stage,
            /*fallback=*/0, enzo::rk::RkRegionMode::kFull, nullptr, nullptr, b_recon);
        if (rc == FAIL) {
          return FAIL;
        }
        start = end;
      }
      return SUCCESS;
    }
#endif
    const FLOAT stage_when = enzo::rk::rk_stage_weights(TimeStepping, stage).when;
    const FLOAT ref_time = b_grids[0]->ReturnTime() + stage_when * b_grids[0]->ReturnTimeStep();
    const enzo::rk::RkStageParams sp = enzo::rk::build_stage_params(
        stage, /*fallback=*/0, ref_time, b_grids[0]->PPMFlatteningParameter,
        b_grids[0]->PPMSteepeningParameter, b_recon);
    const enzo::rk::RkStageParams sp_fb = enzo::rk::build_stage_params(
        stage, /*fallback=*/1, ref_time, b_grids[0]->PPMFlatteningParameter,
        b_grids[0]->PPMSteepeningParameter, b_recon);
    int any_cpu_fail = 0;
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (b_count > 1 && !omp_in_parallel()) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < b_count; ++gi) {
      exc_guard.run([&]() -> int {
        const int rc = enzo::rk::run_cpu_grid_with_fallback(b_grids[gi], sp, sp_fb, stage, level,
                                                            b_nsub[gi], b_sflux[gi]);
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

  if (mixed_orders && mode != enzo::rk::RkRegionMode::kFull) {
    ENZO_FAIL(
        "SolveRK2_Batch: mixed LocalReconstructionOrder is only supported with "
        "RkRegionMode::kFull.\n");
  }
  if (!mixed_orders) {
    const int rc = dispatch_bucket(loc_grids.data(), loc_nsub.data(), loc_sflux.data(), nloc_all,
                                   single_recon_override);
    if (rc == FAIL) {
      return FAIL;
    }
  } else {
    constexpr int kReconBuckets[6] = {ZERO, PLM, PPM, WENO3, WENO5, PPM5};
    std::vector<grid *> bg;
    std::vector<int> bn;
    std::vector<fluxes *const *> bf;
    for (int b_recon : kReconBuckets) {
      bg.clear();
      bn.clear();
      bf.clear();
      for (int i = 0; i < nloc_all; ++i) {
        if (enzo::hp::recon_method_for_order(loc_grids[i]->GetLocalReconstructionOrder(),
                                             ReconstructionMethod, HPParams) == b_recon) {
          bg.push_back(loc_grids[i]);
          bn.push_back(loc_nsub[i]);
          bf.push_back(loc_sflux[i]);
        }
      }
      if (!bg.empty()) {
        if (dispatch_bucket(bg.data(), bn.data(), bf.data(), static_cast<int>(bg.size()),
                            b_recon) == FAIL) {
          return FAIL;
        }
      }
    }
  }

  const bool ran_gpu =
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      enzo::target::gpu_active() && !force_cpu;
#else
      false;
#endif
  if (stage == final_stage && (mode == enzo::rk::RkRegionMode::kFull ||
                               mode == enzo::rk::RkRegionMode::kBoundaryAndUpdate)) {
    enzo::rk::update_max_density_diagnostics_batch(loc_grids.data(), nloc_all, ran_gpu);
  }
  return SUCCESS;
}
