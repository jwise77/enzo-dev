/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU DISTRIBUTED SPHERE SOURCE KERNELS
/
/  PURPOSE:
/    Pure-POD descriptors and single-source cell-parallel spherical
/    source feedback kernels shared verbatim between:
/      - OpenMP target offload & CPU (`DistributedSphereEngine.C`)
/      - NVIDIA CUDA / AMD HIP / Intel Level Zero direct/graph blobs
/        (`EnzoGraphKernels_SBC_Impl.h`)
/
************************************************************************/

#ifndef ENZO_PARTICLES_DISTRIBUTED_SPHERE_DEVICE_KERNELS_H_
#define ENZO_PARTICLES_DISTRIBUTED_SPHERE_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

#ifndef __max_baryons
#define __max_baryons 30
#endif

#if defined(__CUDACC__) || defined(__HIP__)
#define ENZO_DSE_FORCEINLINE __host__ __device__ __forceinline__
#elif defined(ENZO_GRAPH_OPENCL_CPP)
#define ENZO_DSE_FORCEINLINE inline
#elif defined(__clang__) || defined(__GNUC__)
#define ENZO_DSE_FORCEINLINE __attribute__((always_inline)) inline
#else
#define ENZO_DSE_FORCEINLINE inline
#endif

namespace enzo::particles {

ENZO_BEGIN_DECLARE_TARGET
inline constexpr int kMaxDseBaryons = __max_baryons;
inline constexpr int kNumColourChannels = enzo::subgrid::kNumColourChannels;
inline constexpr int kMaxRadialBins = 16;

struct RadialShellHistogram {
  double vol_code[kMaxRadialBins] = {};
  double mass_msun[kMaxRadialBins] = {};
  double cold_mass_msun[kMaxRadialBins] = {};
  double metal_z2_msun[kMaxRadialBins] = {};
  double colour_z3_msun[kMaxRadialBins] = {};
  double colour_mass_msun[kNumColourChannels][kMaxRadialBins] = {};
  double mom_msun_codevel[3][kMaxRadialBins] = {};
  double inv_r2_sum[kMaxRadialBins] = {};
};

struct RadialCoverBoxPOD {
  int lo[3];
  int hi[3];
};

struct GpuRadialTaskPOD {
  const Real *d_slab;
  std::int64_t stride;
  int dims[3];
  int start_index[3];
  int ilo[3];
  int ext[3];
  int ext01;
  int n_cells;
  int q_slot;
  int num_bins;
  int need_inv_r2;
  int cover_off;
  int n_cover;
  std::int16_t dens_f;
  std::int16_t ge_f;
  std::int16_t vel_f[3];
  std::int16_t col_f[kNumColourChannels];
  Coord left_edge[3];
  Coord dx[3];
  Coord q_pos[3];
  double edge_sq[kMaxRadialBins + 1];
  double cell_vol_code;
  double mass_conv;
  double inv_r2_cap;
  Real cold_thresh;
};

enum class DistributedSourceMode : std::int32_t {
  kSupernova = 0,         // SUPERNOVA or CONT_SUPERNOVA
  kMbhThermal = 1,        // MBH_THERMAL (volumetric thermal energy d(rho*e_int))
  kStroemgren = 2,        // STROEMGREN
  kFormation = 3,         // FORMATION
  kColorField = 4,        // COLOR_FIELD
  kThermalSpecific = 5,   // Specific thermal energy injection d(e_int) = ramp * factor * u_spec
  kThermalOverwrite = 6,  // Legacy HII thermal overwrite e_int = min(max_ge, u_target) inside 1.2*R
  kIndividualStarFeedback =
      7,  // Exact normalized overlap + conserved momentum & multi-element yields
};

struct SphereSourceProxyPOD {
  Coord pos[3];
  Real vel[3];
  double ejecta_density;        // kIndividualStarFeedback: total ejecta mass [code mass]
  double ejecta_metal_density;  // kIndividualStarFeedback: total metal mass [code mass]
  double
      ejecta_thermal_energy;  // kIndividualStarFeedback: thermal share (1-f_kin)*E_fb [code energy]
  double mass_volume_scale;   // <= 0 => auto-calibrated V0 / V_leaf across [min_level, max_level]
  double energy_volume_scale;  // <= 0 => auto-calibrated V0 / V_ramp across [min_level, max_level]
  double formation_colour_dens[kNumColourChannels];
  double ejecta_h_mass;         // kIndividualStarFeedback: H ejecta mass [code mass]
  double ejecta_he_mass;        // kIndividualStarFeedback: He ejecta mass [code mass]
  double ejecta_vrad;           // kIndividualStarFeedback: radial ejecta speed [code vel]
  double inv_effective_volume;  // kIndividualStarFeedback: 1 / sum_{leaf} V_c f_ov(c) [code len^-3]
  double mean_u[3];             // zero-net-momentum unit-vector shift across leaf stencil
  double inv_rms_u;             // 1 / sqrt(mean |u - mean_u|^2) across leaf stencil
  Real radius;
  PINT source_id;
  std::int32_t star_type;
  std::int32_t mode;       // DistributedSourceMode
  std::int32_t min_level;  // applies to levels [min_level, max_level]
  std::int32_t max_level;
  std::int32_t use_homogenized_formation_metals;
  std::int32_t yield_offset;     // -1 when none; else offset into flat proxy_yields (code masses)
  std::int32_t overlap_nsample;  // sub-cell midpoint quadrature samples per axis (e.g. 16)
  std::int32_t pad32;
};

struct SourceGridDescriptorPOD {
  Real *baryon_slab;
  std::int64_t field_stride;
  Coord grid_left[3];
  Coord dx[3];
  std::int32_t dims[3];
  std::int32_t gs[3];
  std::int32_t proxy_begin;
  std::int32_t proxy_end;
  Real max_ge;
  Real fh;
  Real d_to_h;
  Real velocity_units;
  Real whalen_max_vel;
  Real tiny_val;
  std::int32_t dual_energy;
  std::int32_t is_zeus;
  std::int32_t use_mhd;
  std::int32_t multi_species;
  std::int32_t metallicity_field;
  std::int16_t f_dens;
  std::int16_t f_te;
  std::int16_t f_ge;
  std::int16_t f_vx;
  std::int16_t f_vy;
  std::int16_t f_vz;
  std::int16_t f_bx;
  std::int16_t f_by;
  std::int16_t f_bz;
  std::int16_t f_de;
  std::int16_t f_hi;
  std::int16_t f_hii;
  std::int16_t f_hei;
  std::int16_t f_heii;
  std::int16_t f_heiii;
  std::int16_t f_hm;
  std::int16_t f_h2i;
  std::int16_t f_h2ii;
  std::int16_t f_di;
  std::int16_t f_dii;
  std::int16_t f_hdi;
  std::int16_t f_metal;
  std::int16_t f_sn_colour;
  std::int16_t f_mbh_col;
  std::int16_t f_color_forbid;
  std::int16_t legacy_colour_fields[kNumColourChannels];
  std::int16_t pad16;
  std::int32_t num_color_fields;
  std::int16_t color_fields[kMaxDseBaryons];
  std::int32_t num_yield_fields;
  std::int16_t yield_fields[kMaxDseBaryons];
};

struct SourceSubBrickTilePOD {
  std::int64_t cell_offset;
  std::int32_t grid_desc_idx;
  std::int32_t i0, j0, k0;
  std::int32_t nx, ny, nz;
  std::int32_t pad32;
};


namespace dse_detail {

ENZO_DSE_FORCEINLINE Real dse_load_field(const Real *bslab, std::int64_t fs, std::int16_t fidx,
                                         std::int64_t idx) noexcept {
  return (fidx >= 0) ? bslab[static_cast<std::int64_t>(fidx) * fs + idx] : static_cast<Real>(0);
}

// Scales active primordial MultiSpecies density fields (levels 1/2/3: H/He/e-, H-/H2/H2+,
// and D/D+/HD) at cell `idx` in SoA slab `bslab` (stride `fs`) by dimensionless `scale`.
// Callers enforce mass and charge-neutrality invariants after calling this kernel.
ENZO_DSE_FORCEINLINE void dse_scale_multispecies_cell(Real *bslab, std::int64_t fs,
                                                      std::int64_t idx,
                                                      const SourceGridDescriptorPOD &gd,
                                                      double scale) noexcept {
  const Real s = static_cast<Real>(scale);
  if (gd.multi_species > 0) {
    if (gd.f_de >= 0)
      bslab[static_cast<std::int64_t>(gd.f_de) * fs + idx] *= s;
    if (gd.f_hi >= 0)
      bslab[static_cast<std::int64_t>(gd.f_hi) * fs + idx] *= s;
    if (gd.f_hii >= 0)
      bslab[static_cast<std::int64_t>(gd.f_hii) * fs + idx] *= s;
    if (gd.f_hei >= 0)
      bslab[static_cast<std::int64_t>(gd.f_hei) * fs + idx] *= s;
    if (gd.f_heii >= 0)
      bslab[static_cast<std::int64_t>(gd.f_heii) * fs + idx] *= s;
    if (gd.f_heiii >= 0)
      bslab[static_cast<std::int64_t>(gd.f_heiii) * fs + idx] *= s;
  }
  if (gd.multi_species > 1) {
    if (gd.f_hm >= 0)
      bslab[static_cast<std::int64_t>(gd.f_hm) * fs + idx] *= s;
    if (gd.f_h2i >= 0)
      bslab[static_cast<std::int64_t>(gd.f_h2i) * fs + idx] *= s;
    if (gd.f_h2ii >= 0)
      bslab[static_cast<std::int64_t>(gd.f_h2ii) * fs + idx] *= s;
  }
  if (gd.multi_species > 2) {
    if (gd.f_di >= 0)
      bslab[static_cast<std::int64_t>(gd.f_di) * fs + idx] *= s;
    if (gd.f_dii >= 0)
      bslab[static_cast<std::int64_t>(gd.f_dii) * fs + idx] *= s;
    if (gd.f_hdi >= 0)
      bslab[static_cast<std::int64_t>(gd.f_hdi) * fs + idx] *= s;
  }
}

ENZO_DSE_FORCEINLINE Real dse_spherical_ramp(Real r_over_r0) noexcept {
  return static_cast<Real>(enzo::subgrid::FeedbackSphereRampDouble(static_cast<double>(r_over_r0)));
}

// Decomposes signed minimum-image displacement (cell_coord - src_coord) in code coordinates
// into non-negative distance `abs_d_out` and sign `sign_out` in {-1, 0, +1}, wrapping across
// `dom_w` when `periodic` is true.
ENZO_DSE_FORCEINLINE void dse_signed_min_image(Coord cell_coord, Coord src_coord, Coord dom_w,
                                               bool periodic, Coord &abs_d_out,
                                               int &sign_out) noexcept {
  const Coord raw = cell_coord - src_coord;
  int s = (raw > static_cast<Coord>(0)) ? 1 : ((raw < static_cast<Coord>(0)) ? -1 : 0);
  Coord ad = (raw >= static_cast<Coord>(0)) ? raw : -raw;
  if (periodic && dom_w - ad < ad) {
    ad = dom_w - ad;
    s = -s;
  }
  abs_d_out = ad;
  sign_out = s;
}

// Stack-array-free (maxLOCAL = 0) sub-cell fractional volume overlap in [0, 1] between cell box
// [cx - 0.5*dx, cx + 0.5*dx]^ndim and sphere B(prx.pos, prx.radius). Fast-paths strictly exterior
// (0.0) and strictly interior (1.0) cells in O(1) flops.
ENZO_DSE_FORCEINLINE double dse_sphere_cell_overlap(Coord cx, Coord cy, Coord cz,
                                                    const Coord dx_arr[3],
                                                    const SphereSourceProxyPOD &prx, int ndim,
                                                    Coord dw0, Coord dw1, Coord dw2, bool per0,
                                                    bool per1, bool per2, double &ux_out,
                                                    double &uy_out, double &uz_out) noexcept {
  ux_out = 0.0;
  uy_out = 0.0;
  uz_out = 0.0;
  const double r = static_cast<double>(prx.radius);
  if (!(r > 0.0)) {
    return 0.0;
  }
  const double r2 = r * r;

  Coord ad0 = static_cast<Coord>(0), ad1 = static_cast<Coord>(0), ad2 = static_cast<Coord>(0);
  int s0 = 0, s1 = 0, s2 = 0;
  dse_signed_min_image(cx, prx.pos[0], dw0, per0, ad0, s0);
  if (ndim > 1) {
    dse_signed_min_image(cy, prx.pos[1], dw1, per1, ad1, s1);
  }
  if (ndim > 2) {
    dse_signed_min_image(cz, prx.pos[2], dw2, per2, ad2, s2);
  }

  // Store signed radial unit vector toward cell center (tol_r avoids 0/0 at source position).
  const double c0 = static_cast<double>(s0) * static_cast<double>(ad0);
  const double c1 = (ndim > 1) ? (static_cast<double>(s1) * static_cast<double>(ad1)) : 0.0;
  const double c2 = (ndim > 2) ? (static_cast<double>(s2) * static_cast<double>(ad2)) : 0.0;
  const double rc2 = c0 * c0 + c1 * c1 + c2 * c2;
  const double dx0 = static_cast<double>(dx_arr[0]);
  const double dx1 = (ndim > 1) ? static_cast<double>(dx_arr[1]) : 0.0;
  const double dx2 = (ndim > 2) ? static_cast<double>(dx_arr[2]) : 0.0;
  const double tol_r = 1.0e-12 * dx0;
  if (rc2 > tol_r * tol_r) {
    const double inv_rc = 1.0 / sqrt(rc2);
    ux_out = c0 * inv_rc;
    uy_out = c1 * inv_rc;
    uz_out = c2 * inv_rc;
  }

  // Exact box-sphere distance bounds give O(1) exterior (0.0) and interior (1.0) fast paths.
  const double h0 = 0.5 * dx0;
  const double h1 = 0.5 * dx1;
  const double h2 = 0.5 * dx2;
  const double dmin0 = enzo::max(0.0, static_cast<double>(ad0) - h0);
  const double dmin1 = (ndim > 1) ? enzo::max(0.0, static_cast<double>(ad1) - h1) : 0.0;
  const double dmin2 = (ndim > 2) ? enzo::max(0.0, static_cast<double>(ad2) - h2) : 0.0;
  if (dmin0 * dmin0 + dmin1 * dmin1 + dmin2 * dmin2 >= r2) {
    return 0.0;
  }

  const double dmax0 = static_cast<double>(ad0) + h0;
  const double dmax1 = (ndim > 1) ? (static_cast<double>(ad1) + h1) : 0.0;
  const double dmax2 = (ndim > 2) ? (static_cast<double>(ad2) + h2) : 0.0;
  if (dmax0 * dmax0 + dmax1 * dmax1 + dmax2 * dmax2 <= r2) {
    return 1.0;
  }

  // Clamp sub-cell quadrature resolution to [1, 32] (default 16) and evaluate x/y midpoints.
  const int ns =
      (prx.overlap_nsample > 1) ? ((prx.overlap_nsample <= 32) ? prx.overlap_nsample : 32) : 16;
  const int ny_s = (ndim > 1) ? ns : 1;
  const int nz_s = (ndim > 2) ? ns : 1;
  const double sub0 = dx0 / static_cast<double>(ns);
  const double sub1 = (ndim > 1) ? (dx1 / static_cast<double>(ny_s)) : 0.0;
  const double sub2 = (ndim > 2) ? (dx2 / static_cast<double>(nz_s)) : 0.0;
  const double x_lo = c0 - h0;
  const double y_lo = c1 - h1;
  const double z_lo = c2 - h2;

  int inside = 0;
  for (int is = 0; is < ns; ++is) {
    const double x = x_lo + (static_cast<double>(is) + 0.5) * sub0;
    const double x2 = x * x;
    if (x2 > r2) {
      continue;
    }
    for (int js = 0; js < ny_s; ++js) {
      const double y = (ndim > 1) ? (y_lo + (static_cast<double>(js) + 0.5) * sub1) : 0.0;
      const double xy2 = x2 + y * y;
      if (xy2 > r2) {
        continue;
      }
      if (ndim <= 2) {
        ++inside;
      } else {
        // Exact integer interval of z-midpoints satisfying
        // |z_lo + (ks + 0.5)*sub2| <= sqrt(r2 - xy2)
        // in O(1) flops (16x faster than an O(ns^3) inner z loop!).
        const double z_lim = sqrt(enzo::max(0.0, r2 - xy2));
        if (sub2 > 0.0) {
          const int k_min =
              enzo::max(0, static_cast<int>(ceil((-z_lim - z_lo) / sub2 - 0.5 - 1.0e-14)));
          const int k_max = enzo::min(
              nz_s - 1, static_cast<int>(floor((z_lim - z_lo) / sub2 - 0.5 + 1.0e-14)));
          if (k_max >= k_min) {
            inside += (k_max - k_min + 1);
          }
        }
      }
    }
  }
  const double tot_samples =
      static_cast<double>(ns) * static_cast<double>(ny_s) * static_cast<double>(nz_s);
  return static_cast<double>(inside) / tot_samples;
}

// Single-source Galilean-invariant conserved (rho, momentum, E_hydro, H/He/De, arbitrary yields)
// updater for 1 or more overlapping `kIndividualStarFeedback` proxies at cell `idx` (maxLOCAL = 0).
ENZO_DSE_FORCEINLINE void dse_apply_individual_star_proxies_at_cell(
    const SourceGridDescriptorPOD &gd, const std::int32_t *csr_indices,
    const SphereSourceProxyPOD *proxies, const double *proxy_yields, std::int64_t idx, Coord cx,
    Coord cy, Coord cz, int ndim, Coord dw0, Coord dw1, Coord dw2, bool per0, bool per1,
    bool per2) noexcept {
  double sum_drho = 0.0;
  double sum_dmx = 0.0;
  double sum_dmy = 0.0;
  double sum_dmz = 0.0;
  double sum_dE_hyd = 0.0;
  double sum_dh = 0.0;
  double sum_dhe = 0.0;
  int hit_count = 0;

  for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
    const SphereSourceProxyPOD &prx = proxies[csr_indices[p]];
    if (static_cast<DistributedSourceMode>(prx.mode) !=
        DistributedSourceMode::kIndividualStarFeedback) {
      continue;
    }
    if (!(prx.inv_effective_volume > 0.0)) {
      continue;
    }
    double ux_raw = 0.0, uy_raw = 0.0, uz_raw = 0.0;
    // Weight ejecta by sub-cell overlap / uncovered volume and shift unit vectors by mean_u
    // with inv_rms_u scaling to suppress net dipole momentum drift across AMR boundaries.
    const double f_ov = dse_sphere_cell_overlap(cx, cy, cz, gd.dx, prx, ndim, dw0, dw1, dw2, per0,
                                                per1, per2, ux_raw, uy_raw, uz_raw);
    if (!(f_ov > 0.0)) {
      continue;
    }
    ++hit_count;
    const double w = f_ov * prx.inv_effective_volume;
    const double drho = prx.ejecta_density * w;
    const double ux = (ux_raw - prx.mean_u[0]) * prx.inv_rms_u;
    const double uy = (ndim > 1) ? ((uy_raw - prx.mean_u[1]) * prx.inv_rms_u) : 0.0;
    const double uz = (ndim > 2) ? ((uz_raw - prx.mean_u[2]) * prx.inv_rms_u) : 0.0;
    const double vx_ej = static_cast<double>(prx.vel[0]) + prx.ejecta_vrad * ux;
    const double vy_ej =
        (ndim > 1) ? (static_cast<double>(prx.vel[1]) + prx.ejecta_vrad * uy) : 0.0;
    const double vz_ej =
        (ndim > 2) ? (static_cast<double>(prx.vel[2]) + prx.ejecta_vrad * uz) : 0.0;

    sum_drho += drho;
    sum_dmx += drho * vx_ej;
    sum_dmy += drho * vy_ej;
    sum_dmz += drho * vz_ej;
    sum_dE_hyd += prx.ejecta_thermal_energy * w +
                  0.5 * drho * (vx_ej * vx_ej + vy_ej * vy_ej + vz_ej * vz_ej);
    sum_dh += prx.ejecta_h_mass * w;
    sum_dhe += prx.ejecta_he_mass * w;
  }

  // Skip all baryon slab loads/stores when no individual-star proxy intersects this cell.
  if (hit_count == 0) {
    return;
  }

  Real *bslab = gd.baryon_slab;
  const std::int64_t fs = gd.field_stride;
  const bool is_mhd = (gd.use_mhd != 0 && gd.f_bx >= 0 && gd.f_by >= 0 && gd.f_bz >= 0);
  const bool is_zeus = (gd.is_zeus != 0);
  const bool use_dual = (gd.dual_energy != 0 && gd.f_ge >= 0);

  // Load cell state and extract specific internal energy via shared EOS helper (dual/MHD/Zeus).
  const Real old_rho_r = bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
  const Real vx_old_r = dse_load_field(bslab, fs, gd.f_vx, idx);
  const Real vy_old_r = (ndim > 1) ? dse_load_field(bslab, fs, gd.f_vy, idx) : static_cast<Real>(0);
  const Real vz_old_r = (ndim > 2) ? dse_load_field(bslab, fs, gd.f_vz, idx) : static_cast<Real>(0);
  const Real bx = is_mhd ? dse_load_field(bslab, fs, gd.f_bx, idx) : static_cast<Real>(0);
  const Real by = is_mhd ? dse_load_field(bslab, fs, gd.f_by, idx) : static_cast<Real>(0);
  const Real bz = is_mhd ? dse_load_field(bslab, fs, gd.f_bz, idx) : static_cast<Real>(0);
  const Real te_old = dse_load_field(bslab, fs, gd.f_te, idx);
  const Real ge_in = use_dual ? dse_load_field(bslab, fs, gd.f_ge, idx) : static_cast<Real>(0);
  const Real old_ge_r =
      enzo::eos::extract_internal_energy(te_old, ge_in, old_rho_r, vx_old_r, vy_old_r, vz_old_r, bx,
                                         by, bz, use_dual, is_mhd, is_zeus);

  const double old_rho = static_cast<double>(old_rho_r);
  const double vx_old = static_cast<double>(vx_old_r);
  const double vy_old = static_cast<double>(vy_old_r);
  const double vz_old = static_cast<double>(vz_old_r);
  const double old_ge = static_cast<double>(old_ge_r);

  // Accumulate conserved mass, momentum, and hydrodynamic energy in FP64 (fixed B^2).
  const double new_rho_d = enzo::max(static_cast<double>(gd.tiny_val), old_rho + sum_drho);
  const double mx_new = old_rho * vx_old + sum_dmx;
  const double my_new = old_rho * vy_old + sum_dmy;
  const double mz_new = old_rho * vz_old + sum_dmz;
  const double vx_new_d = mx_new / new_rho_d;
  const double vy_new_d = (ndim > 1) ? (my_new / new_rho_d) : 0.0;
  const double vz_new_d = (ndim > 2) ? (mz_new / new_rho_d) : 0.0;

  const double E_hyd_old =
      old_rho * (old_ge + 0.5 * (vx_old * vx_old + vy_old * vy_old + vz_old * vz_old));
  const double E_hyd_new = E_hyd_old + sum_dE_hyd;
  const double ke_new =
      0.5 * new_rho_d * (vx_new_d * vx_new_d + vy_new_d * vy_new_d + vz_new_d * vz_new_d);
  const Real new_ge = static_cast<Real>(
      enzo::max(static_cast<double>(gd.tiny_val), (E_hyd_new - ke_new) / new_rho_d));
  const Real new_rho = static_cast<Real>(new_rho_d);
  const Real vx_new = static_cast<Real>(vx_new_d);
  const Real vy_new = static_cast<Real>(vy_new_d);
  const Real vz_new = static_cast<Real>(vz_new_d);

  bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx] = new_rho;
  if (gd.f_vx >= 0) {
    bslab[static_cast<std::int64_t>(gd.f_vx) * fs + idx] = vx_new;
  }
  if (ndim > 1 && gd.f_vy >= 0) {
    bslab[static_cast<std::int64_t>(gd.f_vy) * fs + idx] = vy_new;
  }
  if (ndim > 2 && gd.f_vz >= 0) {
    bslab[static_cast<std::int64_t>(gd.f_vz) * fs + idx] = vz_new;
  }

  // Co-update TotalEnergy (and GasEnergy under DualEnergyFormalism) preserving 0.5 * B^2.
  Real *ge_ptr = use_dual ? (bslab + static_cast<std::int64_t>(gd.f_ge) * fs + idx) : nullptr;
  if (gd.f_te >= 0) {
    enzo::eos::update_mass_and_thermal_at_fixed_B(
        new_rho, vx_new, vy_new, vz_new, bx, by, bz, new_ge,
        bslab[static_cast<std::int64_t>(gd.f_te) * fs + idx], ge_ptr, use_dual, is_mhd, is_zeus);
  }

  // Update primordial MultiSpecies H & He densities preserving local ionization state
  // and charge neutrality.
  if (gd.multi_species > 0 && (sum_dh > 0.0 || sum_dhe > 0.0)) {
    double rho_h_old = 0.0;
    if (gd.f_hi >= 0)
      rho_h_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_hi) * fs + idx]);
    if (gd.f_hii >= 0)
      rho_h_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_hii) * fs + idx]);
    if (gd.multi_species > 1) {
      if (gd.f_hm >= 0)
        rho_h_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_hm) * fs + idx]);
      if (gd.f_h2i >= 0)
        rho_h_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_h2i) * fs + idx]);
      if (gd.f_h2ii >= 0)
        rho_h_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_h2ii) * fs + idx]);
    }
    if (sum_dh > 0.0) {
      if (rho_h_old > 0.0) {
        const Real s_h = static_cast<Real>((rho_h_old + sum_dh) / rho_h_old);
        if (gd.f_hi >= 0)
          bslab[static_cast<std::int64_t>(gd.f_hi) * fs + idx] *= s_h;
        if (gd.f_hii >= 0)
          bslab[static_cast<std::int64_t>(gd.f_hii) * fs + idx] *= s_h;
        if (gd.multi_species > 1) {
          if (gd.f_hm >= 0)
            bslab[static_cast<std::int64_t>(gd.f_hm) * fs + idx] *= s_h;
          if (gd.f_h2i >= 0)
            bslab[static_cast<std::int64_t>(gd.f_h2i) * fs + idx] *= s_h;
          if (gd.f_h2ii >= 0)
            bslab[static_cast<std::int64_t>(gd.f_h2ii) * fs + idx] *= s_h;
        }
      } else if (gd.f_hi >= 0) {
        bslab[static_cast<std::int64_t>(gd.f_hi) * fs + idx] += static_cast<Real>(sum_dh);
      }
    }

    // Rescale helium species proportionally, falling back to HeI if local He density is zero.
    double rho_he_old = 0.0;
    if (gd.f_hei >= 0)
      rho_he_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_hei) * fs + idx]);
    if (gd.f_heii >= 0)
      rho_he_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_heii) * fs + idx]);
    if (gd.f_heiii >= 0)
      rho_he_old += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_heiii) * fs + idx]);
    if (sum_dhe > 0.0) {
      if (rho_he_old > 0.0) {
        const Real s_he = static_cast<Real>((rho_he_old + sum_dhe) / rho_he_old);
        if (gd.f_hei >= 0)
          bslab[static_cast<std::int64_t>(gd.f_hei) * fs + idx] *= s_he;
        if (gd.f_heii >= 0)
          bslab[static_cast<std::int64_t>(gd.f_heii) * fs + idx] *= s_he;
        if (gd.f_heiii >= 0)
          bslab[static_cast<std::int64_t>(gd.f_heiii) * fs + idx] *= s_he;
      } else if (gd.f_hei >= 0) {
        bslab[static_cast<std::int64_t>(gd.f_hei) * fs + idx] += static_cast<Real>(sum_dhe);
      }
    }

    // Recompute electron mass-equivalent density from charge-weighted ions for neutrality.
    if (gd.f_de >= 0) {
      double de_new = 0.0;
      if (gd.f_hii >= 0)
        de_new += static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_hii) * fs + idx]);
      if (gd.f_heii >= 0)
        de_new +=
            0.25 * static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_heii) * fs + idx]);
      if (gd.f_heiii >= 0)
        de_new +=
            0.5 * static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_heiii) * fs + idx]);
      if (gd.multi_species > 1) {
        if (gd.f_h2ii >= 0)
          de_new +=
              0.5 * static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_h2ii) * fs + idx]);
        if (gd.f_hm >= 0)
          de_new -= static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_hm) * fs + idx]);
      }
      if (gd.multi_species > 2 && gd.f_dii >= 0) {
        de_new += 0.5 * static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_dii) * fs + idx]);
      }
      bslab[static_cast<std::int64_t>(gd.f_de) * fs + idx] =
          static_cast<Real>(enzo::max(static_cast<double>(gd.tiny_val), de_new));
    }
  }

  // Step B (Zero-maxLOCAL Multi-Element & Channel Yield Loop):
  // Outer loop over yield channels, 1 scalar accumulator `sum_dy` over overlapping proxies!
  // Per-proxy fallback: any proxy with `yield_offset < 0` deposits `ejecta_metal_density` into
  // `gd.f_metal` even when other proxies on this grid carry multi-element yield tables.
  bool any_fallback_metal = false;
  if (proxy_yields != nullptr && gd.num_yield_fields > 0) {
    for (int yc = 0; yc < gd.num_yield_fields; ++yc) {
      const std::int16_t f_idx = gd.yield_fields[yc];
      if (f_idx < 0) {
        continue;
      }
      // Scan proxies per yield channel to keep maxLOCAL = 0 without a per-cell yield array;
      // proxies with yield_offset < 0 defer to the f_metal fallback loop below.
      double sum_dy = 0.0;
      for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
        const SphereSourceProxyPOD &prx = proxies[csr_indices[p]];
        if (static_cast<DistributedSourceMode>(prx.mode) !=
                DistributedSourceMode::kIndividualStarFeedback ||
            !(prx.inv_effective_volume > 0.0)) {
          continue;
        }
        if (prx.yield_offset < 0) {
          if (prx.ejecta_metal_density != 0.0) {
            any_fallback_metal = true;
          }
          continue;
        }
        const double y_mass = proxy_yields[static_cast<std::int64_t>(prx.yield_offset) + yc];
        if (y_mass == 0.0) {
          continue;
        }
        double ux_d = 0.0, uy_d = 0.0, uz_d = 0.0;
        const double f_ov = dse_sphere_cell_overlap(cx, cy, cz, gd.dx, prx, ndim, dw0, dw1, dw2,
                                                    per0, per1, per2, ux_d, uy_d, uz_d);
        if (f_ov > 0.0) {
          sum_dy += y_mass * (f_ov * prx.inv_effective_volume);
        }
      }
      if (sum_dy != 0.0) {
        bslab[static_cast<std::int64_t>(f_idx) * fs + idx] += static_cast<Real>(sum_dy);
      }
    }
  } else {
    any_fallback_metal = true;
  }

  // Fallback deposit of ejecta_metal_density into f_metal for proxies lacking yield tables.
  if (any_fallback_metal && gd.metallicity_field != 0 && gd.f_metal >= 0) {
    const bool only_untracked_proxies = (proxy_yields != nullptr && gd.num_yield_fields > 0);
    double sum_dm = 0.0;
    for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
      const SphereSourceProxyPOD &prx = proxies[csr_indices[p]];
      if (static_cast<DistributedSourceMode>(prx.mode) !=
              DistributedSourceMode::kIndividualStarFeedback ||
          !(prx.inv_effective_volume > 0.0) || prx.ejecta_metal_density == 0.0) {
        continue;
      }
      if (only_untracked_proxies && prx.yield_offset >= 0) {
        continue;
      }
      double ux_d = 0.0, uy_d = 0.0, uz_d = 0.0;
      const double f_ov = dse_sphere_cell_overlap(cx, cy, cz, gd.dx, prx, ndim, dw0, dw1, dw2, per0,
                                                  per1, per2, ux_d, uy_d, uz_d);
      if (f_ov > 0.0) {
        sum_dm += prx.ejecta_metal_density * (f_ov * prx.inv_effective_volume);
      }
    }
    if (sum_dm != 0.0) {
      bslab[static_cast<std::int64_t>(gd.f_metal) * fs + idx] += static_cast<Real>(sum_dm);
    }
  }
}

// Applies one spherical source proxy `prx` to cell `idx` in SoA baryon slab `gd.baryon_slab`
// (stride `fs`), handling all non-individual-star DistributedSourceMode variants. Called by
// dse_eval_tile_cell for single-proxy cells, non-additive state-setting modes, and legacy
// sequential replay (StarOverlapMode == 1).
//
// Physics and equations (code units unless noted):
//   - kSupernova / kMbhThermal: injects mass and ramped thermal energy over r <= 1.2 * R using
//     dse_spherical_ramp(r/R) and LBVH dilution scales (`mass_volume_scale`,
//     `energy_volume_scale`), capping specific internal energy at `gd.max_ge`. Optional
//     compile-time MBH modes apply 1/r^2 capped at 1/(4*dx^2) or constant specific energy.
//     Primordial species scale by the non-metal density ratio so injected metals are not
//     double-counted.
//   - kStroemgren: Whalen-profile ionized cavity with linear ramp from 1.0 (0.8 R) to 0.01
//     (1.2 R) and radial outflow speed proportional to (r1^2 + 2*r1)*ramp, scaled to
//     `whalen_max_vel` km/s (1e5 * whalen_max_vel / velocity_units).
//   - kFormation: imposes ionized birth state (ion_f = 0.999 for H/He/D, molecular tiny floor)
//     using homogenized or cell-local metallicity z_cell and rescales passive colour fields.
//   - kColorField / kThermalSpecific / kThermalOverwrite: stamps ForbiddenRefinement = rho,
//     adds ramped specific internal energy, or overwrites internal energy for HII parity.
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Compute periodic minimum-image radius and apply mode-specific outer cutoff.
//   Step 2: Apply kSupernova / kMbhThermal mass, energy, metal, and species updates.
//   Step 3: Apply kStroemgren cavity density, radial outflow, and thermal energy overwrite.
//   Step 4: Apply kFormation birth chemistry, metallicity, and passive colour updates.
//   Step 5: Apply kColorField mark or thermal-only energy injection/overwrite.
//
// Residency and invariants:
//   Device-callable pure kernel (maxLOCAL = 0) operating on host or GPU SoA slabs; preserves
//   0.5 * B^2 across all mass and thermal updates via update_mass_and_thermal_at_fixed_B.
ENZO_DSE_FORCEINLINE void dse_apply_single_proxy_at_cell(const SourceGridDescriptorPOD &gd,
                                                         const SphereSourceProxyPOD &prx,
                                                         std::int64_t idx, Coord cx, Coord cy,
                                                         Coord cz, int ndim, Coord dw0, Coord dw1,
                                                         Coord dw2, bool per0, bool per1,
                                                         bool per2) noexcept {
  Real *bslab = gd.baryon_slab;
  const std::int64_t fs = gd.field_stride;
  if (prx.radius <= static_cast<Real>(0)) {
    return;
  }

  Coord adx = static_cast<Coord>(0);
  Coord ady = static_cast<Coord>(0);
  Coord adz = static_cast<Coord>(0);
  int sx = 0, sy = 0, sz = 0;
  dse_signed_min_image(cx, prx.pos[0], dw0, per0, adx, sx);
  if (ndim > 1) {
    dse_signed_min_image(cy, prx.pos[1], dw1, per1, ady, sy);
  }
  if (ndim > 2) {
    dse_signed_min_image(cz, prx.pos[2], dw2, per2, adz, sz);
  }
  // Step 1: Apply mode-specific cutoff (1.2 R inclusive for ramped/HII modes, 1.0 R else).
  const Coord r2_c = adx * adx + ady * ady + adz * adz;
  const auto mode = static_cast<DistributedSourceMode>(prx.mode);

  const bool use_outer_1p2 =
      (mode == DistributedSourceMode::kSupernova || mode == DistributedSourceMode::kMbhThermal ||
       mode == DistributedSourceMode::kStroemgren ||
       mode == DistributedSourceMode::kThermalSpecific ||
       mode == DistributedSourceMode::kThermalOverwrite);
  const double reach_mult = use_outer_1p2 ? 1.2 : 1.0;
  const double max_r2 = (reach_mult * static_cast<double>(prx.radius)) *
                        (reach_mult * static_cast<double>(prx.radius));
  if (use_outer_1p2) {
    if (static_cast<double>(r2_c) > max_r2) {
      return;
    }
  } else {
    if (static_cast<double>(r2_c) >= max_r2) {
      return;
    }
  }

  const bool is_mhd = (gd.use_mhd != 0 && gd.f_bx >= 0 && gd.f_by >= 0 && gd.f_bz >= 0);
  const bool is_zeus = (gd.is_zeus != 0);
  const bool use_dual = (gd.dual_energy != 0 && gd.f_ge >= 0);

  // Step 2: Supernova / MBH thermal injection with ramped dilution and fixed-B energy update.
  if (mode == DistributedSourceMode::kSupernova || mode == DistributedSourceMode::kMbhThermal) {
    const bool is_mbh = (mode == DistributedSourceMode::kMbhThermal);
    const Real r1 = static_cast<Real>(sqrt(static_cast<double>(r2_c))) / prx.radius;
    const Real ramp = dse_spherical_ramp(r1);
    const double mass_scale = (prx.mass_volume_scale > 0.0)
                                  ? prx.mass_volume_scale
                                  : enzo::subgrid::kFeedbackSphereDilution;
    const double energy_scale = (prx.energy_volume_scale > 0.0)
                                    ? prx.energy_volume_scale
                                    : enzo::subgrid::kFeedbackSphereDilution;

    const Real old_rho = bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
    const Real vx = dse_load_field(bslab, fs, gd.f_vx, idx);
    const Real vy = (ndim > 1) ? dse_load_field(bslab, fs, gd.f_vy, idx) : static_cast<Real>(0);
    const Real vz = (ndim > 2) ? dse_load_field(bslab, fs, gd.f_vz, idx) : static_cast<Real>(0);
    const Real bx = is_mhd ? dse_load_field(bslab, fs, gd.f_bx, idx) : static_cast<Real>(0);
    const Real by = is_mhd ? dse_load_field(bslab, fs, gd.f_by, idx) : static_cast<Real>(0);
    const Real bz = is_mhd ? dse_load_field(bslab, fs, gd.f_bz, idx) : static_cast<Real>(0);
    const Real te_old = dse_load_field(bslab, fs, gd.f_te, idx);
    const Real ge_in = use_dual ? dse_load_field(bslab, fs, gd.f_ge, idx) : static_cast<Real>(0);
    const Real old_ge = enzo::eos::extract_internal_energy(te_old, ge_in, old_rho, vx, vy, vz, bx,
                                                           by, bz, use_dual, is_mhd, is_zeus);

    const Real drho = static_cast<Real>(mass_scale * prx.ejecta_density);
    const Real new_rho = old_rho + drho;
    bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx] = new_rho;

    // Apply compile-time MBH weighting: 1/r^2 capped at 1/(4*dx^2) or constant specific energy.
    double d_rho_eint = is_mbh
                            ? (static_cast<double>(ramp) * energy_scale * prx.ejecta_thermal_energy)
                            : (static_cast<double>(ramp) * energy_scale * prx.ejecta_density *
                               prx.ejecta_thermal_energy);
    if (is_mbh) {
#ifdef USE_ONE_OVER_RSQUARED
      const double cw2_4 = 4.0 * static_cast<double>(gd.dx[0]) * static_cast<double>(gd.dx[0]);
      const double r2_d = static_cast<double>(r2_c);
      const double inv_r2_cap =
          (r2_d > 0.0 && cw2_4 > 0.0) ? enzo::min(1.0 / r2_d, 1.0 / cw2_4) : 0.0;
      d_rho_eint =
          static_cast<double>(ramp) * energy_scale * prx.ejecta_thermal_energy * inv_r2_cap;
#endif
#ifdef CONSTANT_SPECIFIC
      d_rho_eint = static_cast<double>(old_rho) * prx.ejecta_thermal_energy;
#endif
    }
    Real new_ge = static_cast<Real>(
        (static_cast<double>(old_rho) * static_cast<double>(old_ge) + d_rho_eint) /
        static_cast<double>(new_rho));
    if (new_ge > gd.max_ge) {
      new_ge = gd.max_ge;
    }

    Real *ge_ptr = use_dual ? (bslab + static_cast<std::int64_t>(gd.f_ge) * fs + idx) : nullptr;
    if (gd.f_te >= 0) {
      enzo::eos::update_mass_and_thermal_at_fixed_B(
          new_rho, vx, vy, vz, bx, by, bz, new_ge,
          bslab[static_cast<std::int64_t>(gd.f_te) * fs + idx], ge_ptr, use_dual, is_mhd, is_zeus);
    }

    // Scale primordial species by non-metal density ratio to avoid double-counting metals.
    const std::int16_t target_metal_f = static_cast<std::int16_t>(
        enzo::subgrid::ResolveStarMetalField(gd.f_metal, gd.f_sn_colour, prx.star_type));
    const Real added_metals = (gd.metallicity_field != 0 && target_metal_f >= 0)
                                  ? static_cast<Real>(mass_scale * prx.ejecta_metal_density)
                                  : static_cast<Real>(0);
    const double increase =
        enzo::max((static_cast<double>(new_rho) - static_cast<double>(added_metals)) /
                     static_cast<double>(old_rho),
                 0.0);
    dse_scale_multispecies_cell(bslab, fs, idx, gd, increase);
    if (gd.metallicity_field != 0 && target_metal_f >= 0) {
      bslab[static_cast<std::int64_t>(target_metal_f) * fs + idx] += added_metals;
    }
    if (is_mbh && gd.f_mbh_col >= 0 && gd.f_mbh_col != gd.f_dens) {
      bslab[static_cast<std::int64_t>(gd.f_mbh_col) * fs + idx] += drho;
    }
    // Step 3: Stroemgren/Whalen cavity overwrite with quadratic outflow and ramp floor 0.01.
  } else if (mode == DistributedSourceMode::kStroemgren) {
    const Real rad = static_cast<Real>(sqrt(static_cast<double>(r2_c)));
    const Real r1 = rad / prx.radius;
    Real ramp = static_cast<Real>(1.0) - (r1 - static_cast<Real>(0.8)) / static_cast<Real>(0.4);
    ramp = enzo::min(enzo::max(ramp, static_cast<Real>(0.01)), static_cast<Real>(1.0));
    const Real new_rho = static_cast<Real>(prx.ejecta_density) * ramp;
    bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx] = new_rho;

    const Real max_vel = static_cast<Real>(1.0e5) * gd.whalen_max_vel / gd.velocity_units;
    const Real coef = max_vel / static_cast<Real>(0.8 * 0.8 + 2.0 * 0.8);
    const Real speed = coef * (r1 * r1 + static_cast<Real>(2.0) * r1) * ramp;
    const Real tol = (sizeof(Real) == 4) ? static_cast<Real>(1.0e-6) : static_cast<Real>(1.0e-12);
    Real vx = prx.vel[0];
    Real vy = (ndim > 1) ? prx.vel[1] : static_cast<Real>(0);
    Real vz = (ndim > 2) ? prx.vel[2] : static_cast<Real>(0);
    if (rad > tol) {
      vx += static_cast<Real>(sx) * speed * static_cast<Real>(adx) / rad;
      if (ndim > 1)
        vy += static_cast<Real>(sy) * speed * static_cast<Real>(ady) / rad;
      if (ndim > 2)
        vz += static_cast<Real>(sz) * speed * static_cast<Real>(adz) / rad;
    }
    if (gd.f_vx >= 0)
      bslab[static_cast<std::int64_t>(gd.f_vx) * fs + idx] = vx;
    if (ndim > 1 && gd.f_vy >= 0)
      bslab[static_cast<std::int64_t>(gd.f_vy) * fs + idx] = vy;
    if (ndim > 2 && gd.f_vz >= 0)
      bslab[static_cast<std::int64_t>(gd.f_vz) * fs + idx] = vz;

    // Reconstruct TotalEnergy (and GasEnergy) for overwritten state at fixed magnetic field.
    const Real bx = is_mhd ? dse_load_field(bslab, fs, gd.f_bx, idx) : static_cast<Real>(0);
    const Real by = is_mhd ? dse_load_field(bslab, fs, gd.f_by, idx) : static_cast<Real>(0);
    const Real bz = is_mhd ? dse_load_field(bslab, fs, gd.f_bz, idx) : static_cast<Real>(0);
    const Real new_ge = static_cast<Real>(prx.ejecta_thermal_energy) * ramp;
    Real *ge_ptr = use_dual ? (bslab + static_cast<std::int64_t>(gd.f_ge) * fs + idx) : nullptr;
    if (gd.f_te >= 0) {
      enzo::eos::update_mass_and_thermal_at_fixed_B(
          new_rho, vx, vy, vz, bx, by, bz, new_ge,
          bslab[static_cast<std::int64_t>(gd.f_te) * fs + idx], ge_ptr, use_dual, is_mhd, is_zeus);
    }
    // Step 4: Star-formation birth state using cell-local or homogenized metallicity fraction.
  } else if (mode == DistributedSourceMode::kFormation) {
    const Real old_rho = bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
    const Real new_rho = static_cast<Real>(prx.ejecta_density);
    Real z_cell = static_cast<Real>(0);
    if (gd.metallicity_field != 0) {
      if (prx.use_homogenized_formation_metals != 0) {
        double z_dens_sum = 0.0;
        if (gd.legacy_colour_fields[0] >= 0 && gd.legacy_colour_fields[0] != gd.f_dens) {
          z_dens_sum += prx.formation_colour_dens[0];
        }
        if (gd.legacy_colour_fields[1] >= 0 && gd.legacy_colour_fields[1] != gd.f_dens &&
            gd.legacy_colour_fields[1] != gd.legacy_colour_fields[0]) {
          z_dens_sum += prx.formation_colour_dens[1];
        }
        if (new_rho > static_cast<Real>(0)) {
          z_cell = static_cast<Real>(z_dens_sum / static_cast<double>(new_rho));
        }
      } else if (old_rho > static_cast<Real>(0)) {
        double z_dens_sum = 0.0;
        if (gd.f_sn_colour >= 0 && gd.f_sn_colour != gd.f_dens) {
          z_dens_sum +=
              static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_sn_colour) * fs + idx]);
        }
        if (gd.f_metal >= 0 && gd.f_metal != gd.f_dens && gd.f_metal != gd.f_sn_colour) {
          z_dens_sum +=
              static_cast<double>(bslab[static_cast<std::int64_t>(gd.f_metal) * fs + idx]);
        }
        z_cell = static_cast<Real>(z_dens_sum / static_cast<double>(old_rho));
      }
      if (z_cell < static_cast<Real>(0)) {
        z_cell = static_cast<Real>(0);
      } else if (z_cell > static_cast<Real>(1)) {
        z_cell = static_cast<Real>(1);
      }
    }
    // Compute post-metal H/He mass fractions and preserve 0.5 * B^2 when replacing density.
    const Real fhz = gd.fh * (static_cast<Real>(1) - z_cell);
    const Real fhez = (static_cast<Real>(1) - gd.fh) * (static_cast<Real>(1) - z_cell);
    const Real rho_change = (old_rho > static_cast<Real>(0)) ? (new_rho / old_rho) : Real(0);

    const Real vx = dse_load_field(bslab, fs, gd.f_vx, idx);
    const Real vy = (ndim > 1) ? dse_load_field(bslab, fs, gd.f_vy, idx) : static_cast<Real>(0);
    const Real vz = (ndim > 2) ? dse_load_field(bslab, fs, gd.f_vz, idx) : static_cast<Real>(0);
    const Real bx = is_mhd ? dse_load_field(bslab, fs, gd.f_bx, idx) : static_cast<Real>(0);
    const Real by = is_mhd ? dse_load_field(bslab, fs, gd.f_by, idx) : static_cast<Real>(0);
    const Real bz = is_mhd ? dse_load_field(bslab, fs, gd.f_bz, idx) : static_cast<Real>(0);
    const Real te_old = dse_load_field(bslab, fs, gd.f_te, idx);
    const Real ge_in = use_dual ? dse_load_field(bslab, fs, gd.f_ge, idx) : static_cast<Real>(0);
    const Real old_ge = enzo::eos::extract_internal_energy(te_old, ge_in, old_rho, vx, vy, vz, bx,
                                                           by, bz, use_dual, is_mhd, is_zeus);
    bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx] = new_rho;
    if (is_mhd && !is_zeus && gd.f_te >= 0) {
      Real *ge_ptr = use_dual ? (bslab + static_cast<std::int64_t>(gd.f_ge) * fs + idx) : nullptr;
      enzo::eos::update_mass_and_thermal_at_fixed_B(
          new_rho, vx, vy, vz, bx, by, bz, old_ge,
          bslab[static_cast<std::int64_t>(gd.f_te) * fs + idx], ge_ptr, use_dual, is_mhd, is_zeus);
    }

    // Impose ionized birth chemistry (99.9% H/He/D ionized, molecular species at tiny floor).
    const Real ion_f = static_cast<Real>(0.999);
    if (gd.multi_species > 0) {
      const Real hi = new_rho * (static_cast<Real>(1) - ion_f) * fhz;
      const Real hii = new_rho * ion_f * fhz;
      const Real hei = new_rho * (static_cast<Real>(1) - ion_f) * fhez;
      const Real heii = new_rho * ion_f * fhez;
      const Real heiii = static_cast<Real>(1.0e-10) * new_rho;
      bslab[static_cast<std::int64_t>(gd.f_hi) * fs + idx] = hi;
      bslab[static_cast<std::int64_t>(gd.f_hii) * fs + idx] = hii;
      bslab[static_cast<std::int64_t>(gd.f_hei) * fs + idx] = hei;
      bslab[static_cast<std::int64_t>(gd.f_heii) * fs + idx] = heii;
      bslab[static_cast<std::int64_t>(gd.f_heiii) * fs + idx] = heiii;
      bslab[static_cast<std::int64_t>(gd.f_de) * fs + idx] =
          hii + static_cast<Real>(0.25) * heii + static_cast<Real>(0.5) * heiii;
    }
    if (gd.multi_species > 1) {
      bslab[static_cast<std::int64_t>(gd.f_hm) * fs + idx] = gd.tiny_val;
      bslab[static_cast<std::int64_t>(gd.f_h2i) * fs + idx] = gd.tiny_val;
      bslab[static_cast<std::int64_t>(gd.f_h2ii) * fs + idx] = gd.tiny_val;
    }
    if (gd.multi_species > 2) {
      bslab[static_cast<std::int64_t>(gd.f_di) * fs + idx] =
          new_rho * gd.fh * gd.d_to_h * (static_cast<Real>(1) - ion_f);
      bslab[static_cast<std::int64_t>(gd.f_dii) * fs + idx] = new_rho * gd.fh * gd.d_to_h * ion_f;
      bslab[static_cast<std::int64_t>(gd.f_hdi) * fs + idx] = gd.tiny_val * new_rho;
    }
    // Rescale passive colours by density ratio, then stamp homogenized legacy channels if set.
    for (int nc = 0; nc < gd.num_color_fields; ++nc) {
      const std::int16_t cf = gd.color_fields[nc];
      if (cf >= 0 && cf != gd.f_dens) {
        bslab[static_cast<std::int64_t>(cf) * fs + idx] *= rho_change;
      }
    }
    if (prx.use_homogenized_formation_metals != 0) {
#if defined(__clang__)
#pragma unroll
#endif
      for (int lc = 0; lc < kNumColourChannels; ++lc) {
        const std::int16_t lf = gd.legacy_colour_fields[lc];
        if (lf >= 0 && lf != gd.f_dens) {
          bslab[static_cast<std::int64_t>(lf) * fs + idx] =
              static_cast<Real>(prx.formation_colour_dens[lc]);
        }
      }
    }
    // Step 5: Refinement-forbid colour mark or thermal-only energy injection/overwrite.
  } else if (mode == DistributedSourceMode::kColorField && gd.f_color_forbid >= 0) {
    bslab[static_cast<std::int64_t>(gd.f_color_forbid) * fs + idx] =
        bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
  } else if (mode == DistributedSourceMode::kThermalSpecific ||
             mode == DistributedSourceMode::kThermalOverwrite) {
    const Real old_rho = bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
    const Real vx = dse_load_field(bslab, fs, gd.f_vx, idx);
    const Real vy = (ndim > 1) ? dse_load_field(bslab, fs, gd.f_vy, idx) : static_cast<Real>(0);
    const Real vz = (ndim > 2) ? dse_load_field(bslab, fs, gd.f_vz, idx) : static_cast<Real>(0);
    const Real bx = is_mhd ? dse_load_field(bslab, fs, gd.f_bx, idx) : static_cast<Real>(0);
    const Real by = is_mhd ? dse_load_field(bslab, fs, gd.f_by, idx) : static_cast<Real>(0);
    const Real bz = is_mhd ? dse_load_field(bslab, fs, gd.f_bz, idx) : static_cast<Real>(0);
    const Real te_old = dse_load_field(bslab, fs, gd.f_te, idx);
    const Real ge_in = use_dual ? dse_load_field(bslab, fs, gd.f_ge, idx) : static_cast<Real>(0);
    const Real old_ge = enzo::eos::extract_internal_energy(te_old, ge_in, old_rho, vx, vy, vz, bx,
                                                           by, bz, use_dual, is_mhd, is_zeus);
    Real new_ge = old_ge;
    if (mode == DistributedSourceMode::kThermalOverwrite) {
      // Matches legacy Grid_ApplySphericalFeedbackToGrid.C:143 HII thermal assignment parity.
      new_ge = static_cast<Real>(prx.ejecta_thermal_energy);
    } else {
      const Real r1 = static_cast<Real>(sqrt(static_cast<double>(r2_c))) / prx.radius;
      const Real ramp = dse_spherical_ramp(r1);
      const double energy_scale = (prx.energy_volume_scale > 0.0)
                                      ? prx.energy_volume_scale
                                      : enzo::subgrid::kFeedbackSphereDilution;
      new_ge = old_ge + static_cast<Real>(static_cast<double>(ramp) * energy_scale *
                                          prx.ejecta_thermal_energy);
    }
    if (new_ge > gd.max_ge) {
      new_ge = gd.max_ge;
    }
    Real *ge_ptr = use_dual ? (bslab + static_cast<std::int64_t>(gd.f_ge) * fs + idx) : nullptr;
    if (gd.f_te >= 0) {
      enzo::eos::update_mass_and_thermal_at_fixed_B(
          old_rho, vx, vy, vz, bx, by, bz, new_ge,
          bslab[static_cast<std::int64_t>(gd.f_te) * fs + idx], ge_ptr, use_dual, is_mhd, is_zeus);
    }
  }
}

// Evaluates all CSR proxies overlapping a single cell (grid, i, j, k).
// When overlap_mode == 0 (kConservedCommutative), accumulates conserved
// (delta_rho, delta_rho_eint, delta_metal, delta_sn_colour, delta_mbh_colour)
// across all overlapping kSupernova / kMbhThermal spheres before single-pass
// species scaling, maxGE capping, and fixed-B^2 TotalEnergy reconstruction.
ENZO_DSE_FORCEINLINE void dse_eval_tile_cell(const SourceSubBrickTilePOD *tiles, int num_tiles,
                                             const SourceGridDescriptorPOD *grids,
                                             const std::int32_t *csr_indices,
                                             const SphereSourceProxyPOD *proxies,
                                             const double *proxy_yields, std::int64_t tid, int ndim,
                                             Coord dw0, Coord dw1, Coord dw2, bool per0, bool per1,
                                             bool per2, int overlap_mode) noexcept {
  // Binary search tile owning `tid` (typical num_tiles is 1..64).
  int lo = 0;
  int hi = num_tiles - 1;
  while (lo < hi) {
    const int mid = lo + (hi - lo + 1) / 2;
    if (tiles[mid].cell_offset <= tid) {
      lo = mid;
    } else {
      hi = mid - 1;
    }
  }
  const SourceSubBrickTilePOD &tile = tiles[lo];
  const std::int64_t local_c = tid - tile.cell_offset;
  const std::int64_t nxy = static_cast<std::int64_t>(tile.nx) * static_cast<std::int64_t>(tile.ny);
  const int kk = tile.k0 + static_cast<int>(local_c / nxy);
  const std::int64_t rem = local_c - static_cast<std::int64_t>(kk - tile.k0) * nxy;
  const int jj = tile.j0 + static_cast<int>(rem / tile.nx);
  const int ii =
      tile.i0 + static_cast<int>(rem - static_cast<std::int64_t>(jj - tile.j0) * tile.nx);

  // Recover (i, j, k) grid indices and cell-center code coordinates from flattened tile tid.
  const SourceGridDescriptorPOD &gd = grids[tile.grid_desc_idx];
  const std::int64_t idx = (static_cast<std::int64_t>(kk) * gd.dims[1] + jj) * gd.dims[0] + ii;

  const Coord cx =
      gd.grid_left[0] + (static_cast<Coord>(ii - gd.gs[0]) + static_cast<Coord>(0.5)) * gd.dx[0];
  const Coord cy = (ndim > 1)
                       ? (gd.grid_left[1] +
                          (static_cast<Coord>(jj - gd.gs[1]) + static_cast<Coord>(0.5)) * gd.dx[1])
                       : static_cast<Coord>(0);
  const Coord cz = (ndim > 2)
                       ? (gd.grid_left[2] +
                          (static_cast<Coord>(kk - gd.gs[2]) + static_cast<Coord>(0.5)) * gd.dx[2])
                       : static_cast<Coord>(0);

  // Partition CSR proxy range into individual-star vs. standard/legacy spherical modes.
  bool has_indiv_star_fb = false;
  bool has_other_fb = false;
  for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
    if (static_cast<DistributedSourceMode>(proxies[csr_indices[p]].mode) ==
        DistributedSourceMode::kIndividualStarFeedback) {
      has_indiv_star_fb = true;
    } else {
      has_other_fb = true;
    }
  }

  if (!has_other_fb) {
    if (has_indiv_star_fb) {
      dse_apply_individual_star_proxies_at_cell(gd, csr_indices, proxies, proxy_yields, idx, cx, cy,
                                                cz, ndim, dw0, dw1, dw2, per0, per1, per2);
    }
    return;
  }

  // Legacy replay (mode 1) or single-proxy fast path evaluates proxies in ascending PINT order.
  if (overlap_mode != 0 || (gd.proxy_end - gd.proxy_begin) == 1) {
    for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
      if (static_cast<DistributedSourceMode>(proxies[csr_indices[p]].mode) !=
          DistributedSourceMode::kIndividualStarFeedback) {
        dse_apply_single_proxy_at_cell(gd, proxies[csr_indices[p]], idx, cx, cy, cz, ndim, dw0, dw1,
                                       dw2, per0, per1, per2);
      }
    }
    if (has_indiv_star_fb) {
      dse_apply_individual_star_proxies_at_cell(gd, csr_indices, proxies, proxy_yields, idx, cx, cy,
                                                cz, ndim, dw0, dw1, dw2, per0, per1, per2);
    }
    return;
  }

  // Conserved commutative mode (StarOverlapMode == 0) with >= 2 candidate proxies on this grid:
  // First apply any state-setting non-additive spheres (FORMATION, STROEMGREN, COLOR_FIELD) in
  // canonical PINT order, then accumulate all additive thermal/SN spheres into conserved sums.
  bool has_non_additive = false;
  for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
    const auto m = static_cast<DistributedSourceMode>(proxies[csr_indices[p]].mode);
    if (m != DistributedSourceMode::kSupernova && m != DistributedSourceMode::kMbhThermal &&
        m != DistributedSourceMode::kThermalSpecific &&
        m != DistributedSourceMode::kIndividualStarFeedback) {
      has_non_additive = true;
      break;
    }
  }
  if (has_non_additive) {
    for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
      const SphereSourceProxyPOD &prx = proxies[csr_indices[p]];
      const auto m = static_cast<DistributedSourceMode>(prx.mode);
      if (m != DistributedSourceMode::kSupernova && m != DistributedSourceMode::kMbhThermal &&
          m != DistributedSourceMode::kThermalSpecific &&
          m != DistributedSourceMode::kIndividualStarFeedback) {
        dse_apply_single_proxy_at_cell(gd, prx, idx, cx, cy, cz, ndim, dw0, dw1, dw2, per0, per1,
                                       per2);
      }
    }
  }

  // Accumulate conserved increments across overlapping additive proxies in FP64.
  double sum_drho = 0.0;
  double sum_drho_eint = 0.0;
  double sum_dmetal = 0.0;
  double sum_dsn_colour = 0.0;
  double sum_dmbh_col = 0.0;
  int hit_additive = 0;

  for (std::int32_t p = gd.proxy_begin; p < gd.proxy_end; ++p) {
    const SphereSourceProxyPOD &prx = proxies[csr_indices[p]];
    const auto mode = static_cast<DistributedSourceMode>(prx.mode);
    if (mode != DistributedSourceMode::kSupernova && mode != DistributedSourceMode::kMbhThermal &&
        mode != DistributedSourceMode::kThermalSpecific) {
      continue;
    }
    if (prx.radius <= static_cast<Real>(0)) {
      continue;
    }
    Coord adx = static_cast<Coord>(0);
    Coord ady = static_cast<Coord>(0);
    Coord adz = static_cast<Coord>(0);
    int sx = 0, sy = 0, sz = 0;
    dse_signed_min_image(cx, prx.pos[0], dw0, per0, adx, sx);
    if (ndim > 1)
      dse_signed_min_image(cy, prx.pos[1], dw1, per1, ady, sy);
    if (ndim > 2)
      dse_signed_min_image(cz, prx.pos[2], dw2, per2, adz, sz);
    // Check 1.2 * R outer cutoff and apply dse_spherical_ramp with volume-normalization scales.
    const double r2 = static_cast<double>(adx * adx + ady * ady + adz * adz);
    const double outer_r = 1.2 * static_cast<double>(prx.radius);
    if (r2 > outer_r * outer_r) {
      continue;
    }
    ++hit_additive;
    const Real r1 = static_cast<Real>(sqrt(r2)) / prx.radius;
    const double ramp = static_cast<double>(dse_spherical_ramp(r1));
    const double mass_scale = (prx.mass_volume_scale > 0.0)
                                  ? prx.mass_volume_scale
                                  : enzo::subgrid::kFeedbackSphereDilution;
    const double energy_scale = (prx.energy_volume_scale > 0.0)
                                    ? prx.energy_volume_scale
                                    : enzo::subgrid::kFeedbackSphereDilution;
    const bool is_mbh = (mode == DistributedSourceMode::kMbhThermal);
    const bool is_spec = (mode == DistributedSourceMode::kThermalSpecific);

    const double drho = is_spec ? 0.0 : (mass_scale * prx.ejecta_density);
    sum_drho += drho;
    // Compute mode-specific energy density increment (specific, MBH volumetric/1/r^2, or SN).
    double d_eint_cur = 0.0;
    if (is_spec) {
      const Real cell_rho_now =
          gd.baryon_slab[static_cast<std::int64_t>(gd.f_dens) * gd.field_stride + idx];
      d_eint_cur =
          ramp * energy_scale * static_cast<double>(cell_rho_now) * prx.ejecta_thermal_energy;
    } else if (is_mbh) {
      d_eint_cur = ramp * energy_scale * prx.ejecta_thermal_energy;
    } else {
      d_eint_cur = ramp * energy_scale * prx.ejecta_density * prx.ejecta_thermal_energy;
    }
    if (is_mbh) {
#ifdef USE_ONE_OVER_RSQUARED
      const double cw2_4 = 4.0 * static_cast<double>(gd.dx[0]) * static_cast<double>(gd.dx[0]);
      const double inv_r2_cap = (r2 > 0.0 && cw2_4 > 0.0) ? enzo::min(1.0 / r2, 1.0 / cw2_4) : 0.0;
      d_eint_cur = ramp * energy_scale * prx.ejecta_thermal_energy * inv_r2_cap;
#endif
#ifdef CONSTANT_SPECIFIC
      const Real cell_rho_now =
          gd.baryon_slab[static_cast<std::int64_t>(gd.f_dens) * gd.field_stride + idx];
      d_eint_cur = static_cast<double>(cell_rho_now) * prx.ejecta_thermal_energy;
#endif
    }
    // Route injected metals to f_sn_colour or f_metal and track MBH colour tracer separately.
    sum_drho_eint += d_eint_cur;
    if (gd.metallicity_field != 0) {
      const double dm_z = mass_scale * prx.ejecta_metal_density;
      const std::int16_t target_metal_f = static_cast<std::int16_t>(
          enzo::subgrid::ResolveStarMetalField(gd.f_metal, gd.f_sn_colour, prx.star_type));
      if (target_metal_f >= 0 && target_metal_f == gd.f_sn_colour) {
        sum_dsn_colour += dm_z;
      } else if (target_metal_f >= 0) {
        sum_dmetal += dm_z;
      }
    }
    if (is_mbh && gd.f_mbh_col >= 0 && gd.f_mbh_col != gd.f_dens) {
      sum_dmbh_col += drho;
    }
  }

  if (hit_additive == 0) {
    if (has_indiv_star_fb) {
      dse_apply_individual_star_proxies_at_cell(gd, csr_indices, proxies, proxy_yields, idx, cx, cy,
                                                cz, ndim, dw0, dw1, dw2, per0, per1, per2);
    }
    return;
  }

  // Single-pass cell update: apply summed mass/energy, cap max_ge, and preserve 0.5 * B^2.
  Real *bslab = gd.baryon_slab;
  const std::int64_t fs = gd.field_stride;
  const bool is_mhd = (gd.use_mhd != 0 && gd.f_bx >= 0 && gd.f_by >= 0 && gd.f_bz >= 0);
  const bool is_zeus = (gd.is_zeus != 0);
  const bool use_dual = (gd.dual_energy != 0 && gd.f_ge >= 0);

  const Real old_rho = bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
  const Real vx = dse_load_field(bslab, fs, gd.f_vx, idx);
  const Real vy = (ndim > 1) ? dse_load_field(bslab, fs, gd.f_vy, idx) : static_cast<Real>(0);
  const Real vz = (ndim > 2) ? dse_load_field(bslab, fs, gd.f_vz, idx) : static_cast<Real>(0);
  const Real bx = is_mhd ? dse_load_field(bslab, fs, gd.f_bx, idx) : static_cast<Real>(0);
  const Real by = is_mhd ? dse_load_field(bslab, fs, gd.f_by, idx) : static_cast<Real>(0);
  const Real bz = is_mhd ? dse_load_field(bslab, fs, gd.f_bz, idx) : static_cast<Real>(0);
  const Real te_old = dse_load_field(bslab, fs, gd.f_te, idx);
  const Real ge_in = use_dual ? dse_load_field(bslab, fs, gd.f_ge, idx) : static_cast<Real>(0);
  const Real old_ge = enzo::eos::extract_internal_energy(te_old, ge_in, old_rho, vx, vy, vz, bx, by,
                                                         bz, use_dual, is_mhd, is_zeus);

  const Real new_rho = static_cast<Real>(static_cast<double>(old_rho) + sum_drho);
  bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx] = new_rho;

  Real new_ge = static_cast<Real>(
      (static_cast<double>(old_rho) * static_cast<double>(old_ge) + sum_drho_eint) /
      static_cast<double>(new_rho));
  if (new_ge > gd.max_ge) {
    new_ge = gd.max_ge;
  }
  // Co-update TotalEnergy (and GasEnergy under DualEnergyFormalism) preserving 0.5 * B^2.
  Real *ge_ptr = use_dual ? (bslab + static_cast<std::int64_t>(gd.f_ge) * fs + idx) : nullptr;
  if (gd.f_te >= 0) {
    enzo::eos::update_mass_and_thermal_at_fixed_B(
        new_rho, vx, vy, vz, bx, by, bz, new_ge,
        bslab[static_cast<std::int64_t>(gd.f_te) * fs + idx], ge_ptr, use_dual, is_mhd, is_zeus);
  }

  // Scale primordial species excluding total injected metals; apply deferred individual stars.
  const double total_added_metals = sum_dmetal + sum_dsn_colour;
  const double increase = enzo::max(
      (static_cast<double>(new_rho) - total_added_metals) / static_cast<double>(old_rho), 0.0);
  dse_scale_multispecies_cell(bslab, fs, idx, gd, increase);
  if (gd.metallicity_field != 0) {
    if (sum_dmetal > 0.0 && gd.f_metal >= 0) {
      bslab[static_cast<std::int64_t>(gd.f_metal) * fs + idx] += static_cast<Real>(sum_dmetal);
    }
    if (sum_dsn_colour > 0.0 && gd.f_sn_colour >= 0) {
      bslab[static_cast<std::int64_t>(gd.f_sn_colour) * fs + idx] +=
          static_cast<Real>(sum_dsn_colour);
    }
  }
  if (sum_dmbh_col > 0.0 && gd.f_mbh_col >= 0 && gd.f_mbh_col != gd.f_dens) {
    bslab[static_cast<std::int64_t>(gd.f_mbh_col) * fs + idx] += static_cast<Real>(sum_dmbh_col);
  }
  if (has_indiv_star_fb) {
    dse_apply_individual_star_proxies_at_cell(gd, csr_indices, proxies, proxy_yields, idx, cx, cy,
                                              cz, ndim, dw0, dw1, dw2, per0, per1, per2);
  }
}

ENZO_DSE_FORCEINLINE void dse_atomic_add_f64(double *dst, double val) noexcept {
#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  auto *ap = reinterpret_cast<volatile global atomic_ulong *>(to_global(dst));
  std::uint64_t expected = atomic_load_explicit(ap, memory_order_relaxed);
  for (;;) {
    const double next_d = as_double(expected) + val;
    const std::uint64_t desired = as_ulong(next_d);
    if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                              memory_order_relaxed)) {
      break;
    }
  }
#elif defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
  asm volatile("red.relaxed.gpu.global.add.f64 [%0], %1;" : : "l"(dst), "d"(val) : "memory");
#elif defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 600)
  asm volatile("red.global.add.f64 [%0], %1;" : : "l"(dst), "d"(val) : "memory");
#else
  atomicAdd(dst, val);
#endif
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicAdd(dst, val);
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *dst += val;
#endif
}

ENZO_DSE_FORCEINLINE void dse_radial_shell_item(const GpuRadialTaskPOD *d_tasks,
                                                const RadialCoverBoxPOD *d_covers,
                                                RadialShellHistogram *d_hists, int ndim, Coord dw0,
                                                Coord dw1, Coord dw2, int p0, int p1, int p2,
                                                std::int32_t t_idx, std::int32_t loc_i32) noexcept {
  const GpuRadialTaskPOD &tk = d_tasks[t_idx];
  const int loc = static_cast<int>(loc_i32);
  if (loc >= tk.n_cells) {
    return;
  }
  const int lk = loc / tk.ext01;
  const int lrem = loc - lk * tk.ext01;
  const int lj = lrem / tk.ext[0];
  const int li = lrem - lj * tk.ext[0];
  const int i = tk.ilo[0] + li;
  const int j = tk.ilo[1] + lj;
  const int k = tk.ilo[2] + lk;

  for (int cb = 0; cb < tk.n_cover; ++cb) {
    const RadialCoverBoxPOD &box = d_covers[tk.cover_off + cb];
    if (i >= box.lo[0] && i <= box.hi[0] && j >= box.lo[1] && j <= box.hi[1] && k >= box.lo[2] &&
        k <= box.hi[2]) {
      return;
    }
  }

  Coord dx = tk.left_edge[0] +
             (static_cast<Coord>(i - tk.start_index[0]) + static_cast<Coord>(0.5)) * tk.dx[0] -
             tk.q_pos[0];
  if (dx < static_cast<Coord>(0)) {
    dx = -dx;
  }
  if (p0 != 0 && dw0 - dx < dx) {
    dx = dw0 - dx;
  }
  Coord dy = static_cast<Coord>(0);
  if (ndim > 1) {
    dy = tk.left_edge[1] +
         (static_cast<Coord>(j - tk.start_index[1]) + static_cast<Coord>(0.5)) * tk.dx[1] -
         tk.q_pos[1];
    if (dy < static_cast<Coord>(0)) {
      dy = -dy;
    }
    if (p1 != 0 && dw1 - dy < dy) {
      dy = dw1 - dy;
    }
  }
  Coord dz = static_cast<Coord>(0);
  if (ndim > 2) {
    dz = tk.left_edge[2] +
         (static_cast<Coord>(k - tk.start_index[2]) + static_cast<Coord>(0.5)) * tk.dx[2] -
         tk.q_pos[2];
    if (dz < static_cast<Coord>(0)) {
      dz = -dz;
    }
    if (p2 != 0 && dw2 - dz < dz) {
      dz = dw2 - dz;
    }
  }
  const double dr2 =
      static_cast<double>(dx * dx) + static_cast<double>(dy * dy) + static_cast<double>(dz * dz);
  const int nb = tk.num_bins;
  if (dr2 < tk.edge_sq[0] || dr2 >= tk.edge_sq[nb]) {
    return;
  }

  int b = 0;
  if (nb > 1) {
    int lo = 0;
    int hi = nb - 1;
    while (lo < hi) {
      const int mid = lo + (hi - lo + 1) / 2;
      if (tk.edge_sq[mid] <= dr2) {
        lo = mid;
      } else {
        hi = mid - 1;
      }
    }
    b = lo;
  }

  const std::int64_t idx = (static_cast<std::int64_t>(k) * tk.dims[1] + j) * tk.dims[0] + i;
  const Real *bslab = tk.d_slab;
  const std::int64_t fs = tk.stride;
  const double gmass =
      static_cast<double>(bslab[static_cast<std::int64_t>(tk.dens_f) * fs + idx]) * tk.mass_conv;
  RadialShellHistogram &h = d_hists[tk.q_slot];
  dse_atomic_add_f64(&h.vol_code[b], tk.cell_vol_code);
  dse_atomic_add_f64(&h.mass_msun[b], gmass);
  if (bslab[static_cast<std::int64_t>(tk.ge_f) * fs + idx] < tk.cold_thresh) {
    dse_atomic_add_f64(&h.cold_mass_msun[b], gmass);
  }
  for (int d = 0; d < ndim; ++d) {
    if (tk.vel_f[d] >= 0) {
      const double mv =
          static_cast<double>(bslab[static_cast<std::int64_t>(tk.vel_f[d]) * fs + idx]) * gmass;
      dse_atomic_add_f64(&h.mom_msun_codevel[d][b], mv);
    }
  }
  for (int c = 0; c < kNumColourChannels; ++c) {
    if (tk.col_f[c] >= 0) {
      const double cm =
          static_cast<double>(bslab[static_cast<std::int64_t>(tk.col_f[c]) * fs + idx]) *
          tk.mass_conv;
      dse_atomic_add_f64(&h.colour_mass_msun[c][b], cm);
    }
  }
  if (tk.need_inv_r2 != 0) {
    const double ir2 =
        (dr2 > 0.0) ? ((1.0 / dr2 < tk.inv_r2_cap) ? (1.0 / dr2) : tk.inv_r2_cap) : tk.inv_r2_cap;
    dse_atomic_add_f64(&h.inv_r2_sum[b], ir2);
  }
}

}  // namespace dse_detail

ENZO_END_DECLARE_TARGET

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_DISTRIBUTED_SPHERE_DEVICE_KERNELS_H_
