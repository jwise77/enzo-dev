/***********************************************************************
/
/  PARTICLE-AGNOSTIC DISTRIBUTED MULTI-GRID SPHERE ENGINE
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include "particles/DistributedSphereEngine.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <unordered_map>
#include <utility>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoOpenMP.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "EnzoDeviceStaging.h"
#include "EnzoScratchPool.h"
#include "EnzoHydroConfig.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"
#include "phys_constants.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::particles {

namespace {

inline std::size_t align256_bytes(std::size_t n) noexcept {
  return (n + 255ULL) & ~255ULL;
}

// Resolves overlap aggregation mode: explicit override >= 0 takes precedence over
// ENZO_STAR_LEGACY_OVERLAP, then global StarOverlapMode (0 = commutative, 1 = sequential).
inline int resolve_star_overlap_mode(int override_mode) noexcept {
  if (override_mode >= 0) {
    return override_mode;
  }
  if (const char *env = std::getenv("ENZO_STAR_LEGACY_OVERLAP")) {
    if (env[0] != '\0') {
      return (std::atoi(env) != 0) ? 1 : 0;
    }
  }
  return (StarOverlapMode != 0) ? 1 : 0;
}

// RAII guard guaranteeing temporary ZERO_UNDER_SUBGRID_FIELD slots are always freed.
class ScopedUnderSubgridFields {
 public:
  ScopedUnderSubgridFields() = default;
  ~ScopedUnderSubgridFields() noexcept { release(); }

  ScopedUnderSubgridFields(const ScopedUnderSubgridFields &) = delete;
  ScopedUnderSubgridFields &operator=(const ScopedUnderSubgridFields &) = delete;

  // Allocates and populates the temporary ZERO_UNDER_SUBGRID_FIELD mask slot on each local
  // non-leaf grid in `entries` (leaving leaf grids unallocated so f_under == nullptr).
  // Slot allocation runs serially on the host thread, then subgrid marking runs under OpenMP
  // with ownership tracked in `populated_grids_` for exception-safe release.
  void populate_for_local_grids(const std::vector<LevelHierarchyEntry *> &entries) {
    std::vector<LevelHierarchyEntry *> to_populate;
    to_populate.reserve(entries.size());
    for (LevelHierarchyEntry *lhe : entries) {
      if (lhe == nullptr || lhe->GridData == nullptr) {
        continue;
      }
      grid *g = lhe->GridData;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      // Skip leaf grids with zero children: f_under == nullptr already means no cell is
      // covered by a subgrid, avoiding allocating and scanning an all-zero mask field.
      if (lhe->GridHierarchyEntry == nullptr ||
          lhe->GridHierarchyEntry->NextGridNextLevel == nullptr) {
        continue;
      }
      if (populated_set_.find(g) != populated_set_.end()) {
        continue;
      }
      // Serialize slot allocation and slab residency transitions on the host thread,
      // recording ownership only after ZeroSolutionUnderSubgrid allocates the slot.
      g->ZeroSolutionUnderSubgrid(nullptr, ZERO_UNDER_SUBGRID_FIELD);
      populated_set_[g] = 1;
      populated_grids_.push_back(g);
      to_populate.push_back(lhe);
    }

    const int npop = static_cast<int>(to_populate.size());
    if (npop <= 0) {
      return;
    }
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (npop >= 4 && enzo_omp::max_threads() > 1) schedule(dynamic, 1)
#endif
    for (int i = 0; i < npop; ++i) {
      exc_guard.run([&]() -> int {
        LevelHierarchyEntry *lhe = to_populate[static_cast<std::size_t>(i)];
        grid *g = lhe->GridData;
        for (HierarchyEntry *sg = lhe->GridHierarchyEntry->NextGridNextLevel; sg != nullptr;
             sg = sg->NextGridThisLevel) {
          g->ZeroSolutionUnderSubgrid(sg->GridData, ZERO_UNDER_SUBGRID_FIELD);
        }
        return SUCCESS;
      });
    }
    exc_guard.check_or_rethrow();
  }

  // Frees every temporary under-subgrid slot acquired by populate_for_local_grids and clears
  // tracking maps; noexcept so destructor cleanup never throws.
  void release() noexcept {
    for (grid *g : populated_grids_) {
      if (g != nullptr) {
        g->FreeBaryonFieldSlot(g->ReturnNumberOfBaryonFields());
      }
    }
    populated_grids_.clear();
    populated_set_.clear();
  }

 private:
  std::vector<grid *> populated_grids_;
  std::unordered_map<const grid *, int> populated_set_;
};

// =====================================================================
// Device-Safe Pure Math & Multi-Source Cell Kernels
// =====================================================================

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_DSE_FORCEINLINE __attribute__((always_inline)) inline
#else
#define ENZO_DSE_FORCEINLINE inline
#endif

// Begin OpenMP target device-callable pure-math and multi-source cell kernels (maxLOCAL = 0).
ENZO_BEGIN_DECLARE_TARGET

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
    const double inv_rc = 1.0 / std::sqrt(rc2);
    ux_out = c0 * inv_rc;
    uy_out = c1 * inv_rc;
    uz_out = c2 * inv_rc;
  }

  // Exact box-sphere distance bounds give O(1) exterior (0.0) and interior (1.0) fast paths.
  const double h0 = 0.5 * dx0;
  const double h1 = 0.5 * dx1;
  const double h2 = 0.5 * dx2;
  const double dmin0 = std::max(0.0, static_cast<double>(ad0) - h0);
  const double dmin1 = (ndim > 1) ? std::max(0.0, static_cast<double>(ad1) - h1) : 0.0;
  const double dmin2 = (ndim > 2) ? std::max(0.0, static_cast<double>(ad2) - h2) : 0.0;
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
        const double z_lim = std::sqrt(std::max(0.0, r2 - xy2));
        if (sub2 > 0.0) {
          const int k_min =
              std::max(0, static_cast<int>(std::ceil((-z_lim - z_lo) / sub2 - 0.5 - 1.0e-14)));
          const int k_max = std::min(
              nz_s - 1, static_cast<int>(std::floor((z_lim - z_lo) / sub2 - 0.5 + 1.0e-14)));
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
  const double new_rho_d = std::max(static_cast<double>(gd.tiny_val), old_rho + sum_drho);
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
      std::max(static_cast<double>(gd.tiny_val), (E_hyd_new - ke_new) / new_rho_d));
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
          static_cast<Real>(std::max(static_cast<double>(gd.tiny_val), de_new));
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
    const Real r1 = static_cast<Real>(std::sqrt(static_cast<double>(r2_c))) / prx.radius;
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
          (r2_d > 0.0 && cw2_4 > 0.0) ? std::min(1.0 / r2_d, 1.0 / cw2_4) : 0.0;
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
        std::max((static_cast<double>(new_rho) - static_cast<double>(added_metals)) /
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
    const Real rad = static_cast<Real>(std::sqrt(static_cast<double>(r2_c)));
    const Real r1 = rad / prx.radius;
    Real ramp = static_cast<Real>(1.0) - (r1 - static_cast<Real>(0.8)) / static_cast<Real>(0.4);
    ramp = std::min(std::max(ramp, static_cast<Real>(0.01)), static_cast<Real>(1.0));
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
      const Real r1 = static_cast<Real>(std::sqrt(static_cast<double>(r2_c))) / prx.radius;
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
    const Real r1 = static_cast<Real>(std::sqrt(r2)) / prx.radius;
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
      const double inv_r2_cap = (r2 > 0.0 && cw2_4 > 0.0) ? std::min(1.0 / r2, 1.0 / cw2_4) : 0.0;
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
  const double increase = std::max(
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

// End OpenMP target device-callable multi-source cell kernels.
ENZO_END_DECLARE_TARGET

// Dispatches `total_cells` flattened sub-brick tile evaluations on the OpenMP offload target
// using pre-staged device pointers (`is_device_ptr`, thread_limit 256), or falls back to a
// static OpenMP host loop when ENZO_OMP_OFFLOAD is disabled. Periodic metadata (`dw*`, `p*`)
// is passed by value in code coordinates.
void LaunchSourceSubBricksDevice(const SourceSubBrickTilePOD *d_tiles, int num_tiles,
                                 const SourceGridDescriptorPOD *d_grids,
                                 const std::int32_t *d_csr_indices,
                                 const SphereSourceProxyPOD *d_proxies,
                                 const double *d_proxy_yields, std::int64_t total_cells, int ndim,
                                 Coord dw0, Coord dw1, Coord dw2, std::uint8_t p0, std::uint8_t p1,
                                 std::uint8_t p2, int overlap_mode) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_tiles, d_grids, d_csr_indices, d_proxies, d_proxy_yields)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int64_t tid = 0; tid < total_cells; ++tid) {
    dse_eval_tile_cell(d_tiles, num_tiles, d_grids, d_csr_indices, d_proxies, d_proxy_yields, tid,
                       ndim, dw0, dw1, dw2, p0 != 0U, p1 != 0U, p2 != 0U, overlap_mode);
  }
}

// Dispatches `total_cells` flattened sub-brick tile evaluations on host CPU (enabling static
// OpenMP parallelism when total_cells >= 512), unpacking code-unit domain width and periodic
// flags for dse_eval_tile_cell.
void LaunchSourceSubBricksHost(const SourceSubBrickTilePOD *tiles, int num_tiles,
                               const SourceGridDescriptorPOD *grids,
                               const std::int32_t *csr_indices, const SphereSourceProxyPOD *proxies,
                               const double *proxy_yields, std::int64_t total_cells, int ndim,
                               const Coord dom_w[3], const std::uint8_t per[3], int overlap_mode) {
  const Coord dw0 = dom_w[0], dw1 = dom_w[1], dw2 = dom_w[2];
  const bool per0 = (per[0] != 0U), per1 = (per[1] != 0U), per2 = (per[2] != 0U);
#ifdef _OPENMP
#pragma omp parallel for if (total_cells >= 512) schedule(static)
#endif
  for (std::int64_t tid = 0; tid < total_cells; ++tid) {
    dse_eval_tile_cell(tiles, num_tiles, grids, csr_indices, proxies, proxy_yields, tid, ndim, dw0,
                       dw1, dw2, per0, per1, per2, overlap_mode);
  }
}

// Computes tight index interval [lo_out, hi_out] inside [0, dim_d - 1] overlapped by
// [center - reach, center + reach] on axis d (covering full [0, dim_d - 1] when a sphere
// wraps across a periodic boundary on a single domain-spanning grid).
bool compute_axis_cell_span(Coord grid_left, Coord dx, int gs, int dim_d, Coord center, Coord reach,
                            Coord dom_left, Coord dom_right, Coord dom_w, bool periodic,
                            int &lo_out, int &hi_out) noexcept {
  const Coord cell0_left = grid_left - static_cast<Coord>(gs) * dx;
  const Coord grid_full_right = cell0_left + static_cast<Coord>(dim_d) * dx;

  int hits = 0;
  int best_lo = dim_d;
  int best_hi = -1;
  const int max_s = periodic ? 1 : 0;
  for (int s = -max_s; s <= max_s; ++s) {
    const Coord c = center + static_cast<Coord>(s) * dom_w;
    const Coord qlo = c - reach;
    const Coord qhi = c + reach;
    if (qhi < cell0_left || qlo > grid_full_right) {
      continue;
    }
    if (!periodic && (qhi < dom_left || qlo > dom_right)) {
      // still clamp to grid cells
    }
    int ilo = static_cast<int>(std::floor(static_cast<double>((qlo - cell0_left) / dx))) - 1;
    int ihi = static_cast<int>(std::ceil(static_cast<double>((qhi - cell0_left) / dx))) + 1;
    ilo = std::max(0, ilo);
    ihi = std::min(dim_d - 1, ihi);
    if (ilo <= ihi) {
      ++hits;
      best_lo = std::min(best_lo, ilo);
      best_hi = std::max(best_hi, ihi);
    }
  }
  if (hits == 0 || best_lo > best_hi) {
    return false;
  }
  if (hits > 1) {
    // Periodic wrap touched both ends of this grid; cover [0, dim_d - 1] cleanly.
    lo_out = 0;
    hi_out = dim_d - 1;
  } else {
    lo_out = best_lo;
    hi_out = best_hi;
  }
  return true;
}

// =====================================================================
// Wire PODs for Protocol 1A & 1B NBX Exchanges
// =====================================================================

struct RadialQueryWirePOD {
  PINT source_id;
  Coord pos[3];
  Real bin_edges[kMaxRadialBins + 1];
  std::int32_t home_rank;
  std::int32_t request_slot;
  std::int32_t min_level;
  std::int32_t max_level;
  std::int32_t num_bins;
  std::int32_t need_inv_r2;
};

struct RadialReplyWirePOD {
  std::int32_t request_slot;
  std::int32_t src_rank;
  std::int32_t num_bins;
  std::int32_t pad;
  RadialShellHistogram hist;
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

// Evaluates all radial shell queries mapped to local grid `g` and accumulates uncovered
// active-cell histograms into `accum_out` (indexed by query slot `qi`).
//
// Physics and units:
//   Converts code cell mass to solar masses via `mass_conv = dV_code * len_u^3 * dens_u /
//   SolarMass` at `g->ReturnTime()`. Cold-gas threshold is 1e3 K (MultiSpecies > 1) or 1e4 K
//   otherwise, converted to code specific internal energy using ionized mu = 0.6 when
//   DualEnergyFormalism supplies InternalEnergy (avoiding full-grid ComputeTemperatureField).
//   Optional 1/r^2 sums are softened at 1 / (4 * dx0^2).
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Check contiguous slab layout and discrete-GPU point-pull eligibility.
//   Step 2: Clamp query bounding boxes to active indices and trim GPU D2H z-slab bounds.
//   Step 3: Compute unit conversion factors and cold-gas threshold at grid time.
//   Step 4: Stage required fields via D2H z-slab point-pull (offset `pull_off`) or host read.
//   Step 5: Bin uncovered cells by squared periodic distance into `accum_out[qi]`.
//
// Residency and concurrency:
//   Uses thread-local ScratchScope for temporary point-pull or temperature buffers. Callers
//   isolate `accum_out` per OpenMP thread when executing multiple grids in parallel.
void eval_radial_queries_on_local_grid(grid *g, const HierarchyGridLeafPOD &leaf, int ndim,
                                       const Coord dom_w[3], const bool per[3],
                                       const std::vector<RadialQueryWirePOD> &queries,
                                       const std::vector<int> &q_indices,
                                       std::vector<RadialShellHistogram> &accum_out) {
  if (g == nullptr || q_indices.empty()) {
    return;
  }
  const int nbf = g->ReturnNumberOfBaryonFields();
  const int dens_num = g->FindBaryonFieldIndex(Density);
  const int vel1_num = g->FindBaryonFieldIndex(Velocity1);
  const int ge_num = g->FindBaryonFieldIndex(InternalEnergy);
  int col_idx[kNumColourChannels] = {-1, -1, -1, -1, -1, -1, -1};
  if (g->IdentifyColourFields(col_idx[0], col_idx[1], col_idx[2], col_idx[3], col_idx[4],
                              col_idx[5], col_idx[6]) == FAIL) {
    ENZO_FAIL("GatherMultiGridRadialShells: Error in IdentifyColourFields.\n");
  }
  if (dens_num < 0) {
    return;
  }

  int grid_size = 1;
  for (int d = 0; d < ndim; ++d) {
    grid_size *= leaf.dims[d];
  }

  // Step 1: Check contiguous slab layout and eligibility for discrete-GPU z-slab point-pull.
  bool all_cols_in_slab = true;
  for (int c = 0; c < kNumColourChannels; ++c) {
    if (col_idx[c] >= nbf) {
      all_cols_in_slab = false;
      break;
    }
  }

  const auto kBaryons = enzo::target::FieldGroupIndex::kBaryons;
  const int stride = g->GetBaryonFieldStride();
  const Real *d_slab = g->GetDeviceBaryonSlab();
  const bool use_point_pull =
      (DualEnergyFormalism != 0 && ge_num >= 0 && enzo::target::gpu_active() &&
       !enzo::target::unified_memory_compiled() && g->GetDeviceState().is_device_valid(kBaryons) &&
       !g->GetDeviceState().is_host_valid(kBaryons) && d_slab != nullptr && stride >= grid_size &&
       g->GetLevel() >= 0 && dens_num < nbf && ge_num < nbf &&
       (vel1_num < 0 || vel1_num + ndim - 1 < nbf) && all_cols_in_slab);

  const Real *f_under = g->AccessBaryonField(nbf);

  // Compute clamped query bounding boxes first so non-overlapping or fully covered grids
  // trigger zero D2H transfers, and point-pulls transfer only the needed contiguous z-slab.
  struct QueryBox {
    int qi;
    int nb;
    int ilo[3];
    int ihi[3];
    double edge_sq[kMaxRadialBins + 1];
  };
  std::vector<QueryBox> active_boxes;
  active_boxes.reserve(q_indices.size());
  int u_klo = leaf.end_index[2] + 1;
  int u_khi = leaf.start_index[2] - 1;
  for (int qi : q_indices) {
    const RadialQueryWirePOD &q = queries[static_cast<std::size_t>(qi)];
    if (q.num_bins <= 0) {
      continue;
    }
    // Step 2: Clamp each query reach to active grid indices and store squared bin edges.
    QueryBox qb{};
    qb.qi = qi;
    qb.nb = std::min<int>(q.num_bins, kMaxRadialBins);
    const Coord r_max = static_cast<Coord>(q.bin_edges[qb.nb]);
    for (int b = 0; b <= qb.nb; ++b) {
      const double e = static_cast<double>(q.bin_edges[b]);
      qb.edge_sq[b] = e * e;
    }
    qb.ilo[0] = leaf.start_index[0];
    qb.ilo[1] = (ndim > 1) ? leaf.start_index[1] : 0;
    qb.ilo[2] = (ndim > 2) ? leaf.start_index[2] : 0;
    qb.ihi[0] = leaf.end_index[0];
    qb.ihi[1] = (ndim > 1) ? leaf.end_index[1] : 0;
    qb.ihi[2] = (ndim > 2) ? leaf.end_index[2] : 0;
    bool ok = true;
    for (int d = 0; d < ndim; ++d) {
      int span_lo = 0;
      int span_hi = -1;
      if (!compute_axis_cell_span(leaf.left_edge[d], leaf.dx[d], leaf.start_index[d], leaf.dims[d],
                                  q.pos[d], r_max, DomainLeftEdge[d], DomainRightEdge[d], dom_w[d],
                                  per[d], span_lo, span_hi)) {
        ok = false;
        break;
      }
      qb.ilo[d] = std::max(leaf.start_index[d], span_lo);
      qb.ihi[d] = std::min(leaf.end_index[d], span_hi);
      if (qb.ilo[d] > qb.ihi[d]) {
        ok = false;
        break;
      }
    }
    if (!ok) {
      continue;
    }
    // Refine z-span against f_under only for GPU point-pull D2H slab trimming; on CPU,
    // scanning f_under twice wastes memory bandwidth without skipping work.
    if (use_point_pull && f_under != nullptr) {
      int first_k = qb.ihi[2] + 1;
      int last_k = qb.ilo[2] - 1;
      for (int k = qb.ilo[2]; k <= qb.ihi[2]; ++k) {
        bool any_uncovered = false;
        for (int j = qb.ilo[1]; j <= qb.ihi[1] && !any_uncovered; ++j) {
          int idx = (k * leaf.dims[1] + j) * leaf.dims[0] + qb.ilo[0];
          for (int i = qb.ilo[0]; i <= qb.ihi[0]; ++i, ++idx) {
            if (f_under[idx] == static_cast<Real>(0)) {
              any_uncovered = true;
              break;
            }
          }
        }
        if (any_uncovered) {
          if (k < first_k) {
            first_k = k;
          }
          if (k > last_k) {
            last_k = k;
          }
        }
      }
      if (first_k > last_k) {
        continue;
      }
      qb.ilo[2] = first_k;
      qb.ihi[2] = last_k;
    }
    // Track union z-slab [u_klo, u_khi] across surviving queries for a single D2H transfer.
    if (qb.ilo[2] < u_klo) {
      u_klo = qb.ilo[2];
    }
    if (qb.ihi[2] > u_khi) {
      u_khi = qb.ihi[2];
    }
    active_boxes.push_back(qb);
  }
  if (active_boxes.empty()) {
    return;
  }

  // Step 3: Compute code-to-Msun mass conversion at grid time and cold-gas cutoff.
  Real dens_u = static_cast<Real>(1.0);
  Real len_u = static_cast<Real>(1.0);
  Real temp_u = static_cast<Real>(1.0);
  Real time_u = static_cast<Real>(1.0);
  Real vel_u = static_cast<Real>(1.0);
  GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, g->ReturnTime());

  double cell_vol_code = 1.0;
  for (int d = 0; d < ndim; ++d) {
    cell_vol_code *= static_cast<double>(leaf.dx[d]);
  }
  for (int d = ndim; d < 3; ++d) {
    cell_vol_code *= static_cast<double>(leaf.dx[0]);
  }
  const double cell_vol_cgs = cell_vol_code * static_cast<double>(len_u) *
                              static_cast<double>(len_u) * static_cast<double>(len_u);
  const double mass_conv = cell_vol_cgs * static_cast<double>(dens_u) / enzo::phys::SolarMass;

  const Real cold_temp_k = (MultiSpecies > 1) ? static_cast<Real>(1.0e3) : static_cast<Real>(1.0e4);
  Real cold_thresh = cold_temp_k;
  const Real *thresh_field = nullptr;
  const Real *f_dens = nullptr;
  const Real *f_vel[3] = {nullptr, nullptr, nullptr};
  const Real *f_col[kNumColourChannels] = {};
  std::size_t pull_off = 0;
  enzo::ScratchScope temp_scratch;

  // Step 4: Stage required fields via D2H z-slab pull (offset by pull_off) or host access.
  if (use_point_pull) {
    const std::size_t plane_elems =
        static_cast<std::size_t>(leaf.dims[1]) * static_cast<std::size_t>(leaf.dims[0]);
    pull_off = static_cast<std::size_t>(u_klo) * plane_elems;
    const std::size_t pull_elems = static_cast<std::size_t>(u_khi - u_klo + 1) * plane_elems;
    const std::size_t fbytes = pull_elems * sizeof(Real);
    const int lvl = g->GetLevel();
    auto pull_field = [&](int fidx) -> const Real * {
      if (fidx < 0 || fidx >= nbf) {
        return nullptr;
      }
      Real *buf = temp_scratch.alloc<Real>(pull_elems);
      enzo::device_pool::memcpy_d2h(
          buf, d_slab + static_cast<std::size_t>(fidx) * stride + pull_off, fbytes, lvl, kBaryons);
      return buf;
    };
    constexpr Real kDefaultIonizedMu = static_cast<Real>(0.6);
    cold_thresh = cold_temp_k / (temp_u * (Gamma - static_cast<Real>(1.0)) * kDefaultIonizedMu);
    f_dens = pull_field(dens_num);
    thresh_field = pull_field(ge_num);
    for (int d = 0; d < ndim && vel1_num >= 0; ++d) {
      f_vel[d] = pull_field(vel1_num + d);
    }
    for (int c = 0; c < kNumColourChannels; ++c) {
      f_col[c] = pull_field(col_idx[c]);
    }
    // Host fallback reads full slabs; compute temperature explicitly only without dual energy.
  } else {
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    if (DualEnergyFormalism != 0 && ge_num >= 0) {
      // Convert cold-gas cutoff to code internal energy assuming ionized mu = 0.6.
      constexpr Real kDefaultIonizedMu = static_cast<Real>(0.6);
      cold_thresh = cold_temp_k / (temp_u * (Gamma - static_cast<Real>(1.0)) * kDefaultIonizedMu);
      thresh_field = g->AccessBaryonField(ge_num);
    } else {
      Real *tbuf = temp_scratch.alloc<Real>(static_cast<std::size_t>(grid_size));
      g->ComputeTemperatureField(tbuf);
      thresh_field = tbuf;
    }
    f_dens = g->AccessBaryonField(dens_num);
    for (int d = 0; d < ndim && vel1_num >= 0; ++d) {
      f_vel[d] = g->AccessBaryonField(vel1_num + d);
    }
    for (int c = 0; c < kNumColourChannels; ++c) {
      f_col[c] = (col_idx[c] >= 0) ? g->AccessBaryonField(col_idx[c]) : nullptr;
    }
  }

  // Step 5: Accumulate uncovered cells per query box using 1/(4*dx0^2) cap for 1/r^2 sums.
  const Coord cw0_sq4 = static_cast<Coord>(4.0) * leaf.dx[0] * leaf.dx[0];
  const double inv_r2_cap = 1.0 / std::max(static_cast<double>(cw0_sq4), 1.0e-60);
  const Coord x_origin = leaf.left_edge[0] + static_cast<Coord>(0.5) * leaf.dx[0];
  const Coord dx0 = leaf.dx[0];

  for (const QueryBox &qb : active_boxes) {
    const RadialQueryWirePOD &q = queries[static_cast<std::size_t>(qb.qi)];
    const int nb = qb.nb;
    const double *edge_sq = qb.edge_sq;
    const double rmin_sq = edge_sq[0];
    const double rmax_sq = edge_sq[nb];
    const bool do_inv_r2 = (q.need_inv_r2 != 0);
    const int *ilo = qb.ilo;
    const int *ihi = qb.ihi;

    RadialShellHistogram &hist = accum_out[static_cast<std::size_t>(qb.qi)];
    for (int k = ilo[2]; k <= ihi[2]; ++k) {
      Coord dz = static_cast<Coord>(0);
      if (ndim > 2) {
        const Coord cz =
            leaf.left_edge[2] +
            (static_cast<Coord>(k - leaf.start_index[2]) + static_cast<Coord>(0.5)) * leaf.dx[2];
        dz = std::fabs(cz - q.pos[2]);
        if (per[2] && dom_w[2] - dz < dz) {
          dz = dom_w[2] - dz;
        }
      }
      const double dz2 = static_cast<double>(dz * dz);
      if (dz2 >= rmax_sq) {
        continue;
      }

      // Prune whole y-rows and z-planes outside rmax_sq before entering the inner i-loop.
      for (int j = ilo[1]; j <= ihi[1]; ++j) {
        Coord dy = static_cast<Coord>(0);
        if (ndim > 1) {
          const Coord cy =
              leaf.left_edge[1] +
              (static_cast<Coord>(j - leaf.start_index[1]) + static_cast<Coord>(0.5)) * leaf.dx[1];
          dy = std::fabs(cy - q.pos[1]);
          if (per[1] && dom_w[1] - dy < dy) {
            dy = dom_w[1] - dy;
          }
        }
        const double dyz2 = dz2 + static_cast<double>(dy * dy);
        if (dyz2 >= rmax_sq) {
          continue;
        }

        int index = (k * leaf.dims[1] + j) * leaf.dims[0] + ilo[0];
        Coord cx = x_origin + static_cast<Coord>(ilo[0] - leaf.start_index[0]) * dx0;
        for (int i = ilo[0]; i <= ihi[0]; ++i, ++index, cx += dx0) {
          // Skip subgrid-covered cells and reject cells outside [rmin_sq, rmax_sq).
          if (f_under != nullptr && f_under[index] != static_cast<Real>(0)) {
            continue;
          }
          Coord dx = std::fabs(cx - q.pos[0]);
          if (per[0] && dom_w[0] - dx < dx) {
            dx = dom_w[0] - dx;
          }
          const double dr2 = dyz2 + static_cast<double>(dx * dx);
          if (dr2 < rmin_sq || dr2 >= rmax_sq) {
            continue;
          }

          // Locate radial bin b in [0, nb - 1] with edge_sq[b] <= dr2 < edge_sq[b + 1].
          int b = 0;
          if (nb > 1) {
            int lo = 0;
            int hi = nb - 1;
            while (lo < hi) {
              const int mid = lo + (hi - lo + 1) / 2;
              if (edge_sq[mid] <= dr2) {
                lo = mid;
              } else {
                hi = mid - 1;
              }
            }
            b = lo;
          }

          // Fold mass, cold mass, momentum, colour channels (0=Z3, 1=Z2), and capped 1/r^2.
          const std::size_t fidx = static_cast<std::size_t>(index) - pull_off;
          const double gmass = static_cast<double>(f_dens[fidx]) * mass_conv;
          hist.vol_code[b] += cell_vol_code;
          hist.mass_msun[b] += gmass;
          if (thresh_field != nullptr && thresh_field[fidx] < cold_thresh) {
            hist.cold_mass_msun[b] += gmass;
          }
          for (int d = 0; d < ndim; ++d) {
            if (f_vel[d] != nullptr) {
              hist.mom_msun_codevel[d][b] += static_cast<double>(f_vel[d][fidx]) * gmass;
            }
          }
          for (int c = 0; c < kNumColourChannels; ++c) {
            if (f_col[c] != nullptr) {
              const double cm = static_cast<double>(f_col[c][fidx]) * mass_conv;
              hist.colour_mass_msun[c][b] += cm;
              if (c == 0) {
                hist.colour_z3_msun[b] += cm;
              } else if (c == 1) {
                hist.metal_z2_msun[b] += cm;
              }
            }
          }
          if (do_inv_r2) {
            const double inv_r2 = (dr2 > 0.0) ? std::min(1.0 / dr2, inv_r2_cap) : inv_r2_cap;
            hist.inv_r2_sum[b] += inv_r2;
          }
        }
      }
    }
  }
}

}  // namespace

// =====================================================================
// Protocol 1A Implementation: GatherMultiGridRadialShells
// =====================================================================

int GatherMultiGridRadialShells(LevelHierarchyEntry *LevelArray[], int call_level,
                                const std::vector<RadialShellRequest> &local_requests,
                                std::vector<RadialShellHistogram> &local_results_out) {
  local_results_out.assign(local_requests.size(), RadialShellHistogram{});

  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, call_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const int max_pop = aabb.max_populated_level();

  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = IsDomainPeriodicAxis(d);
    }
  }

  std::vector<RadialQueryWirePOD> eval_queries;
  eval_queries.reserve(local_requests.size() + 16);
  std::map<int, std::vector<RadialQueryWirePOD>> peer_sends;
  std::vector<int> leaves_buf;
  std::vector<int> remote_ranks;

  // Build wire queries and deduplicate remote owner ranks across [min_level, max_level].
  for (std::size_t idx = 0; idx < local_requests.size(); ++idx) {
    const RadialShellRequest &req = local_requests[idx];
    const int nb = std::min<int>(std::max<int>(0, req.num_bins), kMaxRadialBins);
    if (nb <= 0 || max_pop < req.min_level) {
      continue;
    }
    RadialQueryWirePOD wire{};
    wire.source_id = req.source_id;
    for (int d = 0; d < 3; ++d) {
      wire.pos[d] = req.pos[d];
    }
    for (int b = 0; b <= nb; ++b) {
      wire.bin_edges[b] = req.bin_edges[b];
    }
    wire.home_rank = MyProcessorNumber;
    wire.request_slot = static_cast<std::int32_t>(idx);
    wire.min_level = std::max(0, req.min_level);
    wire.max_level = std::min(max_pop, req.max_level);
    wire.num_bins = nb;
    wire.need_inv_r2 = req.need_inv_r2 ? 1 : 0;

    const Coord r_max = static_cast<Coord>(wire.bin_edges[nb]);
    bool hits_local = false;
    remote_ranks.clear();
    for (int l = wire.min_level; l <= wire.max_level; ++l) {
      aabb.query_overlapping_grids(l, wire.pos, r_max, /*include_ghost_reach=*/false, leaves_buf);
      const auto &lvl_leaves = aabb.level_leaves(l);
      for (int li : leaves_buf) {
        const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
        if (owner == MyProcessorNumber) {
          hits_local = true;
        } else if (owner >= 0 && owner < NumberOfProcessors) {
          remote_ranks.push_back(owner);
        }
      }
    }
    if (hits_local) {
      eval_queries.push_back(wire);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      for (int dst : remote_ranks) {
        peer_sends[dst].push_back(wire);
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<RadialQueryWirePOD>(
        peer_sends, enzo::mpi::Tag::kSphereRadialQueryNbx, MPI_COMM_WORLD, eval_queries);
  }
#endif

  std::vector<RadialShellHistogram> eval_hists(eval_queries.size(), RadialShellHistogram{});

  if (!eval_queries.empty() && max_pop >= 0) {
    int min_q_lvl = MAX_DEPTH_OF_HIERARCHY;
    int max_q_lvl = -1;
    for (const auto &q : eval_queries) {
      min_q_lvl = std::min<int>(min_q_lvl, q.min_level);
      max_q_lvl = std::max<int>(max_q_lvl, q.max_level);
    }
    min_q_lvl = std::max(0, min_q_lvl);
    max_q_lvl = std::min(max_pop, max_q_lvl);

    // Group query indices per touched local leaf across levels [min_q_lvl, max_q_lvl].
    // Uses cached `HierarchyGridLeafPOD::lhe_ptr` directly (zero full-hierarchy walks!).
    struct TouchedLeafWork {
      int level;
      int leaf_idx;
      std::int64_t est_work;
      std::vector<int> q_indices;
    };
    std::vector<TouchedLeafWork> work_items;
    std::vector<LevelHierarchyEntry *> under_subgrid_entries;

    for (int l = min_q_lvl; l <= max_q_lvl; ++l) {
      const auto &lvl_leaves = aabb.level_leaves(l);
      if (lvl_leaves.empty()) {
        continue;
      }
      std::unordered_map<int, std::size_t> leaf_to_work;
      for (std::size_t qi = 0; qi < eval_queries.size(); ++qi) {
        const auto &q = eval_queries[qi];
        if (l < q.min_level || l > q.max_level || q.num_bins <= 0) {
          continue;
        }
        const Coord r_max = static_cast<Coord>(q.bin_edges[q.num_bins]);
        aabb.query_overlapping_grids(l, q.pos, r_max, /*include_ghost_reach=*/false, leaves_buf);
        for (int li : leaves_buf) {
          const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
          if (lf.owner_proc != MyProcessorNumber) {
            continue;
          }
          auto [it, ins] = leaf_to_work.emplace(li, work_items.size());
          if (ins) {
            TouchedLeafWork w{};
            w.level = l;
            w.leaf_idx = li;
            const std::int64_t act_cells =
                static_cast<std::int64_t>(lf.end_index[0] - lf.start_index[0] + 1) *
                static_cast<std::int64_t>(lf.end_index[1] - lf.start_index[1] + 1) *
                static_cast<std::int64_t>(lf.end_index[2] - lf.start_index[2] + 1);
            w.est_work = std::max<std::int64_t>(1, act_cells);
            work_items.push_back(std::move(w));
            if (lf.lhe_ptr != nullptr) {
              under_subgrid_entries.push_back(lf.lhe_ptr);
            }
          }
          work_items[it->second].q_indices.push_back(static_cast<int>(qi));
        }
      }
    }

    // GPU-resident batched radial shell evaluation when baryon slabs are device-valid and
    // DualEnergyFormalism provides InternalEnergy directly (zero Baryons D2H and zero host
    // ZERO_UNDER_SUBGRID_FIELD allocations). Ineligible grids fall back to the host path below.
    std::vector<TouchedLeafWork> cpu_work_items;
    std::vector<LevelHierarchyEntry *> cpu_under_entries;
    const bool try_gpu_radial =
        (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
         DualEnergyFormalism != 0 && !work_items.empty());
    if (try_gpu_radial) {
      std::vector<GpuRadialTaskPOD> h_tasks;
      std::vector<RadialCoverBoxPOD> h_covers;
      std::vector<std::int32_t> h_toffs;
      h_tasks.reserve(work_items.size() * 2u);
      h_toffs.reserve(work_items.size() * 2u + 1u);
      h_toffs.push_back(0);

      const auto kBaryons = enzo::target::FieldGroupIndex::kBaryons;
      const Real cold_temp_k =
          (MultiSpecies > 1) ? static_cast<Real>(1.0e3) : static_cast<Real>(1.0e4);
      constexpr Real kDefaultIonizedMu = static_cast<Real>(0.6);
      bool have_u = false;
      FLOAT cached_t = static_cast<FLOAT>(0);
      Real cached_du = static_cast<Real>(1.0);
      Real cached_lu = static_cast<Real>(1.0);
      Real cached_tu = static_cast<Real>(1.0);

      std::vector<RadialCoverBoxPOD> grid_covers;
      for (const TouchedLeafWork &w : work_items) {
        const auto &lf = aabb.level_leaves(w.level)[static_cast<std::size_t>(w.leaf_idx)];
        grid *g = lf.grid_ptr;
        if (g == nullptr) {
          continue;
        }
        const int nbf = g->ReturnNumberOfBaryonFields();
        const int dens_num = g->FindBaryonFieldIndex(Density);
        const int vel1_num = g->FindBaryonFieldIndex(Velocity1);
        const int ge_num = g->FindBaryonFieldIndex(InternalEnergy);
        int col_idx[kNumColourChannels] = {-1, -1, -1, -1, -1, -1, -1};
        if (g->IdentifyColourFields(col_idx[0], col_idx[1], col_idx[2], col_idx[3], col_idx[4],
                                    col_idx[5], col_idx[6]) == FAIL) {
          ENZO_FAIL("GatherMultiGridRadialShells: Error in IdentifyColourFields.\n");
        }
        if (dens_num < 0) {
          continue;
        }
        int grid_size = 1;
        for (int d = 0; d < ndim; ++d) {
          grid_size *= lf.dims[d];
        }
        bool all_cols_in_slab = true;
        for (int c = 0; c < kNumColourChannels; ++c) {
          if (col_idx[c] >= nbf) {
            all_cols_in_slab = false;
            break;
          }
        }
        const int stride = g->GetBaryonFieldStride();
        const Real *d_slab = g->GetDeviceBaryonSlab();
        const bool gpu_ok = (ge_num >= 0 && g->GetDeviceState().is_device_valid(kBaryons) &&
                             d_slab != nullptr && stride >= grid_size && g->GetLevel() >= 0 &&
                             dens_num < nbf && ge_num < nbf &&
                             (vel1_num < 0 || vel1_num + ndim - 1 < nbf) && all_cols_in_slab);
        if (!gpu_ok) {
          cpu_work_items.push_back(w);
          if (lf.lhe_ptr != nullptr) {
            cpu_under_entries.push_back(lf.lhe_ptr);
          }
          continue;
        }

        // Extract exact child cover boxes matching Grid::ZeroSolutionUnderSubgrid.
        grid_covers.clear();
        if (lf.lhe_ptr != nullptr && lf.lhe_ptr->GridHierarchyEntry != nullptr) {
          for (HierarchyEntry *sg = lf.lhe_ptr->GridHierarchyEntry->NextGridNextLevel;
               sg != nullptr; sg = sg->NextGridThisLevel) {
            grid *cg = sg->GridData;
            if (cg == nullptr) {
              continue;
            }
            bool ov = true;
            RadialCoverBoxPOD cb{};
            for (int d = 0; d < 3; ++d) {
              if (d < ndim) {
                if (cg->GetGridRightEdge(d) <= g->GetGridLeftEdge(d) ||
                    cg->GetGridLeftEdge(d) >= g->GetGridRightEdge(d)) {
                  ov = false;
                  break;
                }
                int slo = enzo::nint((cg->GetGridLeftEdge(d) - g->GetGridLeftEdge(d)) /
                                     g->GetCellWidthSafe(d)) +
                          lf.start_index[d];
                int shi = enzo::nint((cg->GetGridRightEdge(d) - g->GetGridLeftEdge(d)) /
                                     g->GetCellWidthSafe(d)) +
                          lf.start_index[d] - 1;
                slo = std::max(slo, lf.start_index[d]);
                shi = std::min(shi, lf.end_index[d]);
                if (slo > shi) {
                  ov = false;
                  break;
                }
                cb.lo[d] = slo;
                cb.hi[d] = shi;
              } else {
                cb.lo[d] = 0;
                cb.hi[d] = 0;
              }
            }
            if (ov) {
              grid_covers.push_back(cb);
            }
          }
        }

        const FLOAT gt = g->ReturnTime();
        if (!have_u || gt != cached_t) {
          Real time_u = static_cast<Real>(1.0);
          Real vel_u = static_cast<Real>(1.0);
          GetUnits(&cached_du, &cached_lu, &cached_tu, &time_u, &vel_u, gt);
          cached_t = gt;
          have_u = true;
        }
        double cell_vol_code = 1.0;
        for (int d = 0; d < ndim; ++d) {
          cell_vol_code *= static_cast<double>(lf.dx[d]);
        }
        for (int d = ndim; d < 3; ++d) {
          cell_vol_code *= static_cast<double>(lf.dx[0]);
        }
        const double cell_vol_cgs = cell_vol_code * static_cast<double>(cached_lu) *
                                    static_cast<double>(cached_lu) * static_cast<double>(cached_lu);
        const double mass_conv =
            cell_vol_cgs * static_cast<double>(cached_du) / enzo::phys::SolarMass;
        const Real cold_thresh =
            cold_temp_k / (cached_tu * (Gamma - static_cast<Real>(1.0)) * kDefaultIonizedMu);
        const Coord cw0_sq4 = static_cast<Coord>(4.0) * lf.dx[0] * lf.dx[0];
        const double inv_r2_cap = 1.0 / std::max(static_cast<double>(cw0_sq4), 1.0e-60);

        for (int qi : w.q_indices) {
          const RadialQueryWirePOD &q = eval_queries[static_cast<std::size_t>(qi)];
          if (q.num_bins <= 0) {
            continue;
          }
          const int nb = std::min<int>(q.num_bins, kMaxRadialBins);
          const Coord r_max = static_cast<Coord>(q.bin_edges[nb]);
          int ilo[3] = {lf.start_index[0], (ndim > 1) ? lf.start_index[1] : 0,
                        (ndim > 2) ? lf.start_index[2] : 0};
          int ihi[3] = {lf.end_index[0], (ndim > 1) ? lf.end_index[1] : 0,
                        (ndim > 2) ? lf.end_index[2] : 0};
          bool ok = true;
          for (int d = 0; d < ndim; ++d) {
            int span_lo = 0;
            int span_hi = -1;
            if (!compute_axis_cell_span(lf.left_edge[d], lf.dx[d], lf.start_index[d], lf.dims[d],
                                        q.pos[d], r_max, DomainLeftEdge[d], DomainRightEdge[d],
                                        dom_w[d], per[d], span_lo, span_hi)) {
              ok = false;
              break;
            }
            ilo[d] = std::max(lf.start_index[d], span_lo);
            ihi[d] = std::min(lf.end_index[d], span_hi);
            if (ilo[d] > ihi[d]) {
              ok = false;
              break;
            }
          }
          if (!ok) {
            continue;
          }

          // Prune fully-covered query boxes and append only overlapping child cover boxes.
          const int cover_off = static_cast<int>(h_covers.size());
          bool fully_covered = false;
          for (const RadialCoverBoxPOD &cb : grid_covers) {
            if (cb.lo[0] <= ilo[0] && cb.hi[0] >= ihi[0] && cb.lo[1] <= ilo[1] &&
                cb.hi[1] >= ihi[1] && cb.lo[2] <= ilo[2] && cb.hi[2] >= ihi[2]) {
              fully_covered = true;
              break;
            }
            if (cb.hi[0] >= ilo[0] && cb.lo[0] <= ihi[0] && cb.hi[1] >= ilo[1] &&
                cb.lo[1] <= ihi[1] && cb.hi[2] >= ilo[2] && cb.lo[2] <= ihi[2]) {
              h_covers.push_back(cb);
            }
          }
          if (fully_covered) {
            h_covers.resize(static_cast<std::size_t>(cover_off));
            continue;
          }

          GpuRadialTaskPOD tk{};
          tk.d_slab = d_slab;
          tk.stride = static_cast<std::int64_t>(stride);
          for (int d = 0; d < 3; ++d) {
            tk.dims[d] = (d < ndim) ? lf.dims[d] : 1;
            tk.start_index[d] = (d < ndim) ? lf.start_index[d] : 0;
            tk.ilo[d] = ilo[d];
            tk.ext[d] = ihi[d] - ilo[d] + 1;
            tk.left_edge[d] = lf.left_edge[d];
            tk.dx[d] = lf.dx[d];
            tk.q_pos[d] = q.pos[d];
          }
          tk.ext01 = tk.ext[0] * tk.ext[1];
          tk.n_cells = tk.ext01 * tk.ext[2];
          tk.q_slot = qi;
          tk.num_bins = nb;
          tk.need_inv_r2 = q.need_inv_r2;
          tk.cover_off = cover_off;
          tk.n_cover = static_cast<int>(h_covers.size()) - cover_off;
          tk.dens_f = static_cast<std::int16_t>(dens_num);
          tk.ge_f = static_cast<std::int16_t>(ge_num);
          for (int d = 0; d < 3; ++d) {
            tk.vel_f[d] =
                (d < ndim && vel1_num >= 0) ? static_cast<std::int16_t>(vel1_num + d) : -1;
          }
          for (int c = 0; c < kNumColourChannels; ++c) {
            tk.col_f[c] = static_cast<std::int16_t>(col_idx[c]);
          }
          for (int b = 0; b <= nb; ++b) {
            const double e = static_cast<double>(q.bin_edges[b]);
            tk.edge_sq[b] = e * e;
          }
          tk.cell_vol_code = cell_vol_code;
          tk.mass_conv = mass_conv;
          tk.inv_r2_cap = inv_r2_cap;
          tk.cold_thresh = cold_thresh;
          h_tasks.push_back(tk);
          enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(tk.n_cells), 128);
        }
      }

      if (!h_tasks.empty() && h_toffs.back() > 0) {
        const std::size_t nq = eval_queries.size();
        enzo::staging::StagingPack pack;
        const auto s_tasks = pack.reserve(h_tasks);
        const auto s_covers =
            pack.reserve<RadialCoverBoxPOD>(h_covers.empty() ? 1u : h_covers.size());
        const auto s_toffs = pack.reserve(h_toffs);
        const auto s_hists = pack.reserve<RadialShellHistogram>(nq);
        pack.allocate();
        pack.copy_in(s_tasks, h_tasks);
        if (!h_covers.empty()) {
          pack.copy_in(s_covers, h_covers);
        }
        pack.copy_in(s_toffs, h_toffs);
        pack.zero_in(s_hists);
        pack.upload(std::max(0, call_level), enzo::target::FieldGroupIndex::kCount);

        const GpuRadialTaskPOD *d_tasks = pack.device_ptr(s_tasks);
        const RadialCoverBoxPOD *d_covers = pack.device_ptr(s_covers);
        const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
        RadialShellHistogram *d_hists = pack.device_ptr(s_hists);
        const Coord dw0 = dom_w[0], dw1 = dom_w[1], dw2 = dom_w[2];
        const int p0 = per[0] ? 1 : 0, p1 = per[1] ? 1 : 0, p2 = per[2] ? 1 : 0;

        enzo::batch::for_each_tile_offsets_batch<128>(
            d_toffs, h_tasks.size(), h_toffs.back(),
            [=](std::int32_t t_idx, std::int32_t loc_i32) noexcept {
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
                if (i >= box.lo[0] && i <= box.hi[0] && j >= box.lo[1] && j <= box.hi[1] &&
                    k >= box.lo[2] && k <= box.hi[2]) {
                  return;
                }
              }

              Coord dx =
                  std::fabs(tk.left_edge[0] +
                            (static_cast<Coord>(i - tk.start_index[0]) + static_cast<Coord>(0.5)) *
                                tk.dx[0] -
                            tk.q_pos[0]);
              if (p0 != 0 && dw0 - dx < dx) {
                dx = dw0 - dx;
              }
              Coord dy = static_cast<Coord>(0);
              if (ndim > 1) {
                dy = std::fabs(
                    tk.left_edge[1] +
                    (static_cast<Coord>(j - tk.start_index[1]) + static_cast<Coord>(0.5)) *
                        tk.dx[1] -
                    tk.q_pos[1]);
                if (p1 != 0 && dw1 - dy < dy) {
                  dy = dw1 - dy;
                }
              }
              Coord dz = static_cast<Coord>(0);
              if (ndim > 2) {
                dz = std::fabs(
                    tk.left_edge[2] +
                    (static_cast<Coord>(k - tk.start_index[2]) + static_cast<Coord>(0.5)) *
                        tk.dx[2] -
                    tk.q_pos[2]);
                if (p2 != 0 && dw2 - dz < dz) {
                  dz = dw2 - dz;
                }
              }
              const double dr2 = static_cast<double>(dx * dx) + static_cast<double>(dy * dy) +
                                 static_cast<double>(dz * dz);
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

              const std::int64_t idx =
                  (static_cast<std::int64_t>(k) * tk.dims[1] + j) * tk.dims[0] + i;
              const Real *bslab = tk.d_slab;
              const std::int64_t fs = tk.stride;
              const double gmass =
                  static_cast<double>(bslab[static_cast<std::int64_t>(tk.dens_f) * fs + idx]) *
                  tk.mass_conv;
              RadialShellHistogram &h = d_hists[tk.q_slot];
#ifdef _OPENMP
#pragma omp atomic update
#endif
              h.vol_code[b] += tk.cell_vol_code;
#ifdef _OPENMP
#pragma omp atomic update
#endif
              h.mass_msun[b] += gmass;
              if (bslab[static_cast<std::int64_t>(tk.ge_f) * fs + idx] < tk.cold_thresh) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
                h.cold_mass_msun[b] += gmass;
              }
              for (int d = 0; d < ndim; ++d) {
                if (tk.vel_f[d] >= 0) {
                  const double mv =
                      static_cast<double>(bslab[static_cast<std::int64_t>(tk.vel_f[d]) * fs + idx]) *
                      gmass;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                  h.mom_msun_codevel[d][b] += mv;
                }
              }
              for (int c = 0; c < kNumColourChannels; ++c) {
                if (tk.col_f[c] >= 0) {
                  const double cm =
                      static_cast<double>(bslab[static_cast<std::int64_t>(tk.col_f[c]) * fs + idx]) *
                      tk.mass_conv;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                  h.colour_mass_msun[c][b] += cm;
                }
              }
              if (tk.need_inv_r2 != 0) {
                const double ir2 = (dr2 > 0.0) ? ((1.0 / dr2 < tk.inv_r2_cap) ? (1.0 / dr2)
                                                                              : tk.inv_r2_cap)
                                               : tk.inv_r2_cap;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                h.inv_r2_sum[b] += ir2;
              }
            });

        pack.download_slice(s_hists, std::max(0, call_level),
                            enzo::target::FieldGroupIndex::kCount);
        const RadialShellHistogram *gpu_hists = pack.host_ptr(s_hists);
        for (std::size_t qi = 0; qi < nq; ++qi) {
          const int nb = std::min<int>(eval_queries[qi].num_bins, kMaxRadialBins);
          RadialShellHistogram &dst = eval_hists[qi];
          const RadialShellHistogram &s = gpu_hists[qi];
          for (int b = 0; b < nb; ++b) {
            dst.vol_code[b] += s.vol_code[b];
            dst.mass_msun[b] += s.mass_msun[b];
            dst.cold_mass_msun[b] += s.cold_mass_msun[b];
            dst.colour_z3_msun[b] += s.colour_mass_msun[0][b];
            dst.metal_z2_msun[b] += s.colour_mass_msun[1][b];
            for (int c = 0; c < kNumColourChannels; ++c) {
              dst.colour_mass_msun[c][b] += s.colour_mass_msun[c][b];
            }
            for (int d = 0; d < ndim; ++d) {
              dst.mom_msun_codevel[d][b] += s.mom_msun_codevel[d][b];
            }
            dst.inv_r2_sum[b] += s.inv_r2_sum[b];
          }
        }
      }
    } else {
      cpu_work_items = std::move(work_items);
      cpu_under_entries = std::move(under_subgrid_entries);
    }

    if (!cpu_work_items.empty()) {
      // Populate temporary ZERO_UNDER_SUBGRID_FIELD masks once before the OpenMP grid loop.
      ScopedUnderSubgridFields under_guard;
      under_guard.populate_for_local_grids(cpu_under_entries);

      const int nwork = static_cast<int>(cpu_work_items.size());
      const int nthr = enzo_omp::max_threads();
      if (nwork <= 1 || nthr <= 1 || enzo::target::gpu_active()) {
        for (const TouchedLeafWork &w : cpu_work_items) {
          const auto &lf = aabb.level_leaves(w.level)[static_cast<std::size_t>(w.leaf_idx)];
          eval_radial_queries_on_local_grid(lf.grid_ptr, lf, ndim, dom_w, per, eval_queries,
                                            w.q_indices, eval_hists);
        }
      } else {
        // LPT sort by descending (active_cells * num_queries) to eliminate straggler tails.
        std::vector<int> order(static_cast<std::size_t>(nwork));
        for (int wi = 0; wi < nwork; ++wi) {
          order[static_cast<std::size_t>(wi)] = wi;
        }
        std::sort(order.begin(), order.end(), [&](int a, int b) {
          const auto &wa = cpu_work_items[static_cast<std::size_t>(a)];
          const auto &wb = cpu_work_items[static_cast<std::size_t>(b)];
          return wa.est_work * static_cast<std::int64_t>(wa.q_indices.size()) >
                 wb.est_work * static_cast<std::int64_t>(wb.q_indices.size());
        });

        const int use_thr = std::min(nthr, nwork);
        const std::size_t nq = eval_queries.size();
        // Allocate per-thread histograms and touched flags before entering the OpenMP region.
        std::vector<std::vector<RadialShellHistogram>> thr_hists(
            static_cast<std::size_t>(use_thr),
            std::vector<RadialShellHistogram>(nq, RadialShellHistogram{}));
        std::vector<std::vector<std::uint8_t>> thr_touched(static_cast<std::size_t>(use_thr),
                                                           std::vector<std::uint8_t>(nq, 0U));

        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel num_threads(use_thr)
#endif
        {
#ifdef _OPENMP
          const int tid = omp_get_thread_num();
#else
          const int tid = 0;
#endif
          // Accumulate into thread-private histograms and touched flags for lock-free updates.
          auto &my_hists = thr_hists[static_cast<std::size_t>(tid)];
          auto &my_touched = thr_touched[static_cast<std::size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
          for (int oi = 0; oi < nwork; ++oi) {
            exc_guard.run([&]() -> int {
              const TouchedLeafWork &w =
                  cpu_work_items[static_cast<std::size_t>(order[static_cast<std::size_t>(oi)])];
              const auto &lf = aabb.level_leaves(w.level)[static_cast<std::size_t>(w.leaf_idx)];
              for (int qi : w.q_indices) {
                my_touched[static_cast<std::size_t>(qi)] = 1U;
              }
              eval_radial_queries_on_local_grid(lf.grid_ptr, lf, ndim, dom_w, per, eval_queries,
                                                w.q_indices, my_hists);
              return SUCCESS;
            });
          }
        }
        exc_guard.check_or_rethrow();

        // Reduce thread-local histograms in ascending thread-id order for deterministic sums.
        for (int t = 0; t < use_thr; ++t) {
          const auto &src_h = thr_hists[static_cast<std::size_t>(t)];
          const auto &src_t = thr_touched[static_cast<std::size_t>(t)];
          for (std::size_t qi = 0; qi < nq; ++qi) {
            if (src_t[qi] == 0U) {
              continue;
            }
            const int nb = std::min<int>(eval_queries[qi].num_bins, kMaxRadialBins);
            RadialShellHistogram &dst = eval_hists[qi];
            const RadialShellHistogram &s = src_h[qi];
            for (int b = 0; b < nb; ++b) {
              dst.vol_code[b] += s.vol_code[b];
              dst.mass_msun[b] += s.mass_msun[b];
              dst.cold_mass_msun[b] += s.cold_mass_msun[b];
              dst.metal_z2_msun[b] += s.metal_z2_msun[b];
              dst.colour_z3_msun[b] += s.colour_z3_msun[b];
              for (int c = 0; c < kNumColourChannels; ++c) {
                dst.colour_mass_msun[c][b] += s.colour_mass_msun[c][b];
              }
              for (int d = 0; d < ndim; ++d) {
                dst.mom_msun_codevel[d][b] += s.mom_msun_codevel[d][b];
              }
              dst.inv_r2_sum[b] += s.inv_r2_sum[b];
            }
          }
        }
      }
    }
  }

  // Fold local results and send replies for remote queries.
  std::map<int, std::vector<RadialReplyWirePOD>> peer_replies;
  std::vector<RadialReplyWirePOD> arrived_replies;
  for (std::size_t qi = 0; qi < eval_queries.size(); ++qi) {
    const auto &q = eval_queries[qi];
    RadialReplyWirePOD rep{};
    rep.request_slot = q.request_slot;
    rep.src_rank = MyProcessorNumber;
    rep.num_bins = q.num_bins;
    rep.hist = eval_hists[qi];
    if (q.home_rank == MyProcessorNumber) {
      arrived_replies.push_back(rep);
    } else {
      peer_replies[q.home_rank].push_back(rep);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<RadialReplyWirePOD>(
        peer_replies, enzo::mpi::Tag::kSphereRadialReplyNbx, MPI_COMM_WORLD, arrived_replies);
  }
#endif

  // Sort arrived replies by (request_slot, src_rank) for deterministic summation across runs.
  if (arrived_replies.size() > 1) {
    std::sort(arrived_replies.begin(), arrived_replies.end(),
              [](const RadialReplyWirePOD &a, const RadialReplyWirePOD &b) {
                if (a.request_slot != b.request_slot) {
                  return a.request_slot < b.request_slot;
                }
                return a.src_rank < b.src_rank;
              });
  }

  for (const RadialReplyWirePOD &rep : arrived_replies) {
    if (rep.request_slot < 0 ||
        rep.request_slot >= static_cast<std::int32_t>(local_results_out.size())) {
      continue;
    }
    RadialShellHistogram &dst = local_results_out[static_cast<std::size_t>(rep.request_slot)];
    const int nb = std::min<int>(rep.num_bins, kMaxRadialBins);
    for (int b = 0; b < nb; ++b) {
      dst.vol_code[b] += rep.hist.vol_code[b];
      dst.mass_msun[b] += rep.hist.mass_msun[b];
      dst.cold_mass_msun[b] += rep.hist.cold_mass_msun[b];
      dst.metal_z2_msun[b] += rep.hist.metal_z2_msun[b];
      dst.colour_z3_msun[b] += rep.hist.colour_z3_msun[b];
      for (int c = 0; c < kNumColourChannels; ++c) {
        dst.colour_mass_msun[c][b] += rep.hist.colour_mass_msun[c][b];
      }
      for (int d = 0; d < 3; ++d) {
        dst.mom_msun_codevel[d][b] += rep.hist.mom_msun_codevel[d][b];
      }
      dst.inv_r2_sum[b] += rep.hist.inv_r2_sum[b];
    }
  }

  return SUCCESS;
}

// =====================================================================
// Protocol 1B Implementation: ExecuteMultiGridSinks
// =====================================================================

namespace {

struct SinkClaimWirePOD {
  PINT sink_id;
  Coord pos[3];
  Real radius;
  Real drain_fraction;
  Real uniform_drho;
  Real kernel_radius;
  double kernel_norm;
  double requested_mass_code;
  Real max_cell_fraction;
  Real rho_floor;
  std::int32_t home_rank;
  std::int32_t request_slot;
  std::int32_t min_level;
  std::int32_t max_level;
  std::uint8_t include_ghost_zones;
  std::uint8_t skip_under_subgrid_for_accounting;
  std::uint8_t profile;
  std::uint8_t kinematics;
};

struct SinkReplyWirePOD {
  std::int32_t request_slot;
  std::int32_t src_rank;
  std::int32_t global_grid_id;
  std::int32_t any_clamped;
  double drained_mass_msun;
  double drained_mom_msun_codevel[3];
  double drained_metal_msun;
  std::int64_t cells_modified;
};

}  // namespace

// Protocol 1B distributed multi-grid spherical mass-drain engine. Collects overlapping sink
// claims via sparse NBX, drains gas on owning local grids, and returns drained mass,
// momentum, and metal totals (Msun and Msun * code_vel) to each claim's `home_rank`.
//
// Physics and overlap semantics:
//   Supports uniform density delta, Gaussian mass- or volume-weighted kernels, and
//   fractional-of-cell-mass drains, each bounded by `max_cell_fraction` and `rho_floor`.
//   In conserved commutative mode (StarOverlapMode == 0), overlapping claims scale jointly by
//   `w_c = min(1, avail / sum_req)` so results are independent of sink order; legacy mode (1)
//   replays claims sequentially in ascending `sink_id`. Updates TotalEnergy (and GasEnergy)
//   at fixed B^2, rescales primordial species and passive colours by rho_new / rho_old, and
//   supports legacy MBH bubble/(27*dx^3) dilution plus zero-momentum velocity boost (v / inc).
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Package local sink claims with floor/level clamps and route to overlapping ranks.
//   Step 2: Exchange remote claims via NBX and sort by ascending `sink_id`.
//   Step 3: Invert claims into per-grid local work items and populate under-subgrid masks.
//   Step 4: Evaluate unit conversions, field indices, and per-cell claim intersections.
//   Step 5: Apply legacy sequential or commutative fractional drain at fixed B^2.
//   Step 6: Exchange non-empty replies via NBX and sum in sorted deterministic order.
//
// MPI / OpenMP / residency invariants:
//   Host-only baryon access (RequireOnHost read-write); OpenMP parallelizes across distinct
//   local grids under ParallelExceptionGuard. `ScopedUnderSubgridFields` masks covered cells
//   only for accounting (`skip_under_subgrid_for_accounting`). Replies sort by
//   (request_slot, src_rank, global_grid_id) so reductions remain invariant across rank counts.
int ExecuteMultiGridSinks(LevelHierarchyEntry *LevelArray[], int call_level,
                          const std::vector<SphereSinkRequest> &local_requests,
                          std::vector<SphereSinkResult> &local_results_out,
                          int overlap_mode_override) {
  local_results_out.assign(local_requests.size(), SphereSinkResult{});

  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, call_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const int max_pop = aabb.max_populated_level();
  const int overlap_mode = resolve_star_overlap_mode(overlap_mode_override);

  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = IsDomainPeriodicAxis(d);
    }
  }

  const Real default_rho_floor =
      std::max(static_cast<Real>(DensityFloor), static_cast<Real>(tiny_number));

  std::vector<SinkClaimWirePOD> all_claims;
  all_claims.reserve(local_requests.size() + 8);
  std::map<int, std::vector<SinkClaimWirePOD>> peer_sends;
  std::vector<int> leaves_buf;
  std::vector<int> remote_ranks;

  // Step 1: Package local sink claims with floor/level clamps and route to overlapping ranks.
  for (std::size_t idx = 0; idx < local_requests.size(); ++idx) {
    const SphereSinkRequest &req = local_requests[idx];
    if (req.radius <= static_cast<Real>(0) || max_pop < req.min_level) {
      continue;
    }
    SinkClaimWirePOD wire{};
    wire.sink_id = req.sink_id;
    for (int d = 0; d < 3; ++d) {
      wire.pos[d] = req.pos[d];
    }
    wire.radius = req.radius;
    wire.drain_fraction = req.drain_fraction;
    wire.uniform_drho = req.uniform_drho;
    wire.kernel_radius = req.kernel_radius;
    wire.kernel_norm = req.kernel_norm;
    wire.requested_mass_code = req.requested_mass_code;
    wire.max_cell_fraction = req.max_cell_fraction;
    wire.rho_floor = (req.rho_floor_override > static_cast<Real>(0)) ? req.rho_floor_override
                                                                     : default_rho_floor;
    wire.home_rank = MyProcessorNumber;
    wire.request_slot = static_cast<std::int32_t>(idx);
    wire.min_level = std::max(0, req.min_level);
    wire.max_level = std::min(max_pop, req.max_level);
    wire.include_ghost_zones = req.include_ghost_zones ? 1U : 0U;
    wire.skip_under_subgrid_for_accounting = req.skip_under_subgrid_for_accounting ? 1U : 0U;
    wire.profile = static_cast<std::uint8_t>(req.profile);
    wire.kinematics = static_cast<std::uint8_t>(req.kinematics);

    // Deduplicate remote owner ranks across [min_level, max_level] before single NBX collect.
    bool hits_local = false;
    remote_ranks.clear();
    for (int l = wire.min_level; l <= wire.max_level; ++l) {
      aabb.query_overlapping_grids(l, wire.pos, static_cast<Coord>(wire.radius),
                                   wire.include_ghost_zones != 0U, leaves_buf);
      const auto &lvl_leaves = aabb.level_leaves(l);
      for (int li : leaves_buf) {
        const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
        if (owner == MyProcessorNumber) {
          hits_local = true;
        } else if (owner >= 0 && owner < NumberOfProcessors) {
          remote_ranks.push_back(owner);
        }
      }
    }
    if (hits_local) {
      all_claims.push_back(wire);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      for (int dst : remote_ranks) {
        peer_sends[dst].push_back(wire);
      }
    }
  }

// Step 2: Gather remote claims via NBX; sort by ascending sink_id for rank-invariant replay.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<SinkClaimWirePOD>(
        peer_sends, enzo::mpi::Tag::kSphereSinkClaimNbx, MPI_COMM_WORLD, all_claims);
  }
#endif

  // Sort claims by ascending PINT sink_id so per-cell processing is 100% rank-invariant.
  if (all_claims.size() > 1) {
    std::sort(
        all_claims.begin(), all_claims.end(),
        [](const SinkClaimWirePOD &a, const SinkClaimWirePOD &b) { return a.sink_id < b.sink_id; });
  }

  std::map<int, std::vector<SinkReplyWirePOD>> peer_replies;
  std::vector<SinkReplyWirePOD> arrived_replies;

  if (!all_claims.empty() && max_pop >= 0) {
    int min_c_lvl = MAX_DEPTH_OF_HIERARCHY;
    int max_c_lvl = -1;
    for (const auto &c : all_claims) {
      min_c_lvl = std::min<int>(min_c_lvl, c.min_level);
      max_c_lvl = std::max<int>(max_c_lvl, c.max_level);
    }
    min_c_lvl = std::max(0, min_c_lvl);
    max_c_lvl = std::min(max_pop, max_c_lvl);

    struct GridSinkWork {
      int level;
      int leaf_idx;
      std::vector<int> claim_indices;
    };
    std::vector<GridSinkWork> work_items;
    std::vector<LevelHierarchyEntry *> under_entries;

    // Step 3: Invert claims into per-grid work items and record non-leaf subgrid mask needs.
    for (int l = min_c_lvl; l <= max_c_lvl; ++l) {
      const auto &lvl_leaves = aabb.level_leaves(l);
      if (lvl_leaves.empty()) {
        continue;
      }
      std::unordered_map<int, std::size_t> leaf_map;
      for (std::size_t ci = 0; ci < all_claims.size(); ++ci) {
        const auto &c = all_claims[ci];
        if (l < c.min_level || l > c.max_level) {
          continue;
        }
        aabb.query_overlapping_grids(l, c.pos, static_cast<Coord>(c.radius),
                                     c.include_ghost_zones != 0U, leaves_buf);
        for (int li : leaves_buf) {
          const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
          if (lf.owner_proc != MyProcessorNumber) {
            continue;
          }
          auto [it, ins] = leaf_map.emplace(li, work_items.size());
          if (ins) {
            GridSinkWork w{};
            w.level = l;
            w.leaf_idx = li;
            work_items.push_back(std::move(w));
            if (lf.lhe_ptr != nullptr) {
              under_entries.push_back(lf.lhe_ptr);
            }
          }
          work_items[it->second].claim_indices.push_back(static_cast<int>(ci));
        }
      }
    }

    // Populate temporary ZERO_UNDER_SUBGRID_FIELD masks once before the OpenMP grid loop.
    ScopedUnderSubgridFields under_guard;
    under_guard.populate_for_local_grids(under_entries);

    const int nwork = static_cast<int>(work_items.size());
    std::vector<std::vector<std::pair<int, SinkReplyWirePOD>>> per_work_replies(
        static_cast<std::size_t>(nwork));
    enzo_omp::ParallelExceptionGuard sink_exc;
#ifdef _OPENMP
#pragma omp parallel for if (nwork >= 2 && enzo_omp::max_threads() > 1 && \
                                 !enzo::target::gpu_active()) schedule(dynamic, 1)
#endif
    for (int wi = 0; wi < nwork; ++wi) {
      sink_exc.run([&]() -> int {
        const GridSinkWork &w = work_items[static_cast<std::size_t>(wi)];
        const auto &lf = aabb.level_leaves(w.level)[static_cast<std::size_t>(w.leaf_idx)];
        grid *g = lf.grid_ptr;
        if (g == nullptr || w.claim_indices.empty()) {
          return SUCCESS;
        }
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

        // Step 4: Compute code-to-Msun conversion and identify EOS/MHD/species/colour slots.
        Real dens_u = static_cast<Real>(1.0);
        Real len_u = static_cast<Real>(1.0);
        Real temp_u = static_cast<Real>(1.0);
        Real time_u = static_cast<Real>(1.0);
        Real vel_u = static_cast<Real>(1.0);
        GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, g->ReturnTime());

        double cell_vol_cgs = 1.0;
        double cell_vol_code = 1.0;
        for (int d = 0; d < ndim; ++d) {
          cell_vol_code *= static_cast<double>(lf.dx[d]);
          cell_vol_cgs *= static_cast<double>(len_u) * static_cast<double>(lf.dx[d]);
        }
        for (int d = ndim; d < 3; ++d) {
          cell_vol_code *= static_cast<double>(lf.dx[0]);
          cell_vol_cgs *= static_cast<double>(len_u) * static_cast<double>(lf.dx[0]);
        }
        const double mass_conv = cell_vol_cgs * static_cast<double>(dens_u) / enzo::phys::SolarMass;

        int dens_num = 0, ge_num = 0, vel1_num = 0, vel2_num = 0, vel3_num = 0, te_num = 0;
        int b1_num = -1, b2_num = -1, b3_num = -1;
        if (g->IdentifyPhysicalQuantities(dens_num, ge_num, vel1_num, vel2_num, vel3_num, te_num,
                                          b1_num, b2_num, b3_num) == FAIL) {
          ENZO_FAIL("ExecuteMultiGridSinks: Error in IdentifyPhysicalQuantities.\n");
        }
        const bool is_zeus = enzo::eos::is_zeus_hydro();
        const bool is_mhd = enzo::eos::is_mhd_active() && b1_num >= 0 && b2_num >= 0 && b3_num >= 0;
        const bool use_dual = (ge_num >= 0 && DualEnergyFormalism != 0);

        // Cache primordial species and passive non-species colour slots for proportional drain.
        enzo::subgrid::SpeciesIndices sp;
        if (MultiSpecies) {
          if (g->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm,
                                       sp.h2i, sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
            ENZO_FAIL("ExecuteMultiGridSinks: Error in IdentifySpeciesFields.\n");
          }
        }
        int sncol_num = -1, metal_num = -1, metal_ia = -1, metal_ii = -1, mbh_col = -1, gal1 = -1,
            gal2 = -1;
        if (g->IdentifyColourFields(sncol_num, metal_num, metal_ia, metal_ii, mbh_col, gal1,
                                    gal2) == FAIL) {
          ENZO_FAIL("ExecuteMultiGridSinks: Error in IdentifyColourFields.\n");
        }
        const bool has_metal2 = (metal_num >= 0 && metal_num != dens_num);
        const bool has_sncol = (sncol_num >= 0 && sncol_num != dens_num && sncol_num != metal_num);
        const bool has_any_metal = (has_metal2 || has_sncol);
        int g_ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        const int g_nbf = g->ReturnNumberOfBaryonFields();
        g->ReturnFieldType(g_ftypes);
        int color_fields[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        int num_color_fields = 0;
        for (int f = 0; f < g_nbf; ++f) {
          const field_type ft = g_ftypes[f];
          if (enzo::chem::is_passive_mass_scalar(ft) &&
              !enzo::chem::is_primordial_species_density(ft)) {
            color_fields[num_color_fields++] = f;
          }
        }

        // Precompute legacy MBH bubble/(27*dx^3) dilution and union index box across claims.
        const Real box27_vol = static_cast<Real>(27.0) * static_cast<Real>(lf.dx[0]) *
                               static_cast<Real>(lf.dx[0]) * static_cast<Real>(lf.dx[0]);
        const int nclaims = static_cast<int>(w.claim_indices.size());
        std::vector<double> eff_frac(static_cast<std::size_t>(nclaims), 0.0);

        int box_lo[3] = {lf.dims[0], (ndim > 1) ? lf.dims[1] : 0, (ndim > 2) ? lf.dims[2] : 0};
        int box_hi[3] = {-1, (ndim > 1) ? -1 : 0, (ndim > 2) ? -1 : 0};
        for (int lc = 0; lc < nclaims; ++lc) {
          const SinkClaimWirePOD &c =
              all_claims[static_cast<std::size_t>(w.claim_indices[static_cast<std::size_t>(lc)])];
          double f = static_cast<double>(c.drain_fraction);
          if (static_cast<SinkDrainKinematics>(c.kinematics) ==
              SinkDrainKinematics::kLegacyMbhZeroMomentumBoost) {
            const double bub_vol = (4.0 * enzo::phys::pi / 3.0) * static_cast<double>(c.radius) *
                                   static_cast<double>(c.radius) * static_cast<double>(c.radius);
            if (static_cast<double>(box27_vol) > bub_vol && static_cast<double>(box27_vol) > 0.0) {
              f *= bub_vol / static_cast<double>(box27_vol);
            }
          }
          eff_frac[static_cast<std::size_t>(lc)] = f;

          for (int d = 0; d < ndim; ++d) {
            int slo = 0, shi = -1;
            if (compute_axis_cell_span(lf.left_edge[d], lf.dx[d], lf.start_index[d], lf.dims[d],
                                       c.pos[d], static_cast<Coord>(c.radius), DomainLeftEdge[d],
                                       DomainRightEdge[d], dom_w[d], per[d], slo, shi)) {
              // Clamp per-claim span to active indices unless ghost-zone draining is requested.
              if (c.include_ghost_zones == 0U) {
                slo = std::max(slo, lf.start_index[d]);
                shi = std::min(shi, lf.end_index[d]);
              }
              if (slo <= shi) {
                box_lo[d] = std::min(box_lo[d], slo);
                box_hi[d] = std::max(box_hi[d], shi);
              }
            }
          }
        }

        bool valid_span = true;
        for (int d = 0; d < ndim; ++d) {
          if (box_lo[d] > box_hi[d]) {
            valid_span = false;
            break;
          }
        }
        if (!valid_span) {
          return SUCCESS;
        }

        std::vector<SinkReplyWirePOD> local_claim_acc(static_cast<std::size_t>(nclaims));
        for (int lc = 0; lc < nclaims; ++lc) {
          const auto &c =
              all_claims[static_cast<std::size_t>(w.claim_indices[static_cast<std::size_t>(lc)])];
          SinkReplyWirePOD &r = local_claim_acc[static_cast<std::size_t>(lc)];
          r = SinkReplyWirePOD{};
          r.request_slot = c.request_slot;
          r.src_rank = MyProcessorNumber;
          r.global_grid_id = lf.global_grid_id;
        }

        // Initialize per-claim reply accumulators and scratch lists outside the cell loop.
        Real *const *bf = g->AccessBaryonFieldArray();
        const Real *f_under = bf[g->ReturnNumberOfBaryonFields()];
        auto cell_total_metal_dens = [&](int idx) noexcept -> double {
          double m_dens = 0.0;
          if (has_metal2) {
            m_dens += static_cast<double>(bf[metal_num][idx]);
          }
          if (has_sncol) {
            m_dens += static_cast<double>(bf[sncol_num][idx]);
          }
          return m_dens;
        };
        std::vector<double> cell_req_drho(static_cast<std::size_t>(nclaims), 0.0);
        std::vector<int> active_lc;
        std::vector<double> active_r2;
        active_lc.reserve(static_cast<std::size_t>(nclaims));
        active_r2.reserve(static_cast<std::size_t>(nclaims));

        for (int k = box_lo[2]; k <= box_hi[2]; ++k) {
          const bool active_k = (ndim <= 2) || (k >= lf.start_index[2] && k <= lf.end_index[2]);
          const Coord cz =
              (ndim > 2) ? (lf.left_edge[2] +
                            (static_cast<Coord>(k - lf.start_index[2]) + static_cast<Coord>(0.5)) *
                                lf.dx[2])
                         : static_cast<Coord>(0);
          for (int j = box_lo[1]; j <= box_hi[1]; ++j) {
            const bool active_j =
                active_k && ((ndim <= 1) || (j >= lf.start_index[1] && j <= lf.end_index[1]));
            const Coord cy = (ndim > 1)
                                 ? (lf.left_edge[1] + (static_cast<Coord>(j - lf.start_index[1]) +
                                                       static_cast<Coord>(0.5)) *
                                                          lf.dx[1])
                                 : static_cast<Coord>(0);
            int index = (k * lf.dims[1] + j) * lf.dims[0] + box_lo[0];
            // Collect claims intersecting this cell via periodic minimum-image distance <= R.
            for (int i = box_lo[0]; i <= box_hi[0]; ++i, ++index) {
              const bool is_active_cell =
                  active_j && (i >= lf.start_index[0] && i <= lf.end_index[0]);
              const bool is_under_subgrid =
                  (f_under != nullptr && f_under[index] != static_cast<Real>(0));
              const Coord cx =
                  lf.left_edge[0] +
                  (static_cast<Coord>(i - lf.start_index[0]) + static_cast<Coord>(0.5)) * lf.dx[0];

              active_lc.clear();
              active_r2.clear();
              for (int lc = 0; lc < nclaims; ++lc) {
                const auto &c = all_claims[static_cast<std::size_t>(
                    w.claim_indices[static_cast<std::size_t>(lc)])];
                if (c.include_ghost_zones == 0U && !is_active_cell) {
                  continue;
                }
                Coord dx = std::fabs(cx - c.pos[0]);
                if (per[0] && dom_w[0] - dx < dx)
                  dx = dom_w[0] - dx;
                Coord dy = (ndim > 1) ? std::fabs(cy - c.pos[1]) : static_cast<Coord>(0);
                if (ndim > 1 && per[1] && dom_w[1] - dy < dy)
                  dy = dom_w[1] - dy;
                Coord dz = (ndim > 2) ? std::fabs(cz - c.pos[2]) : static_cast<Coord>(0);
                if (ndim > 2 && per[2] && dom_w[2] - dz < dz)
                  dz = dom_w[2] - dz;
                const double r2 = static_cast<double>(dx * dx + dy * dy + dz * dz);
                if (r2 <= static_cast<double>(c.radius) * static_cast<double>(c.radius)) {
                  active_lc.push_back(lc);
                  active_r2.push_back(r2);
                }
              }
              if (active_lc.empty()) {
                continue;
              }

              // Compute requested density decrement under claim profile and max_cell_fraction.
              auto compute_claim_req_drho = [&](const SinkClaimWirePOD &c, int lc, double r2_d,
                                                Real rho_cur) -> double {
                const auto prof = static_cast<SinkDrainProfile>(c.profile);
                const double cap =
                    static_cast<double>(rho_cur) * static_cast<double>(c.max_cell_fraction);
                if (prof == SinkDrainProfile::kUniformDensityDelta) {
                  return std::max(0.0, std::min(static_cast<double>(c.uniform_drho), cap));
                }
                if (prof == SinkDrainProfile::kGaussianKernelMass ||
                    prof == SinkDrainProfile::kGaussianKernelVolume) {
                  const double rk = static_cast<double>(c.kernel_radius);
                  if (rk <= 0.0 || c.kernel_norm <= 0.0 || c.requested_mass_code <= 0.0 ||
                      cell_vol_code <= 0.0) {
                    return 0.0;
                  }
                  // Drop negligible mass-weighted Gaussian tails (< 1e-6) for legacy parity.
                  const double g_exp = std::exp(-r2_d / (rk * rk));
                  const double w_k =
                      (prof == SinkDrainProfile::kGaussianKernelMass)
                          ? (static_cast<double>(rho_cur) * cell_vol_code * g_exp * c.kernel_norm)
                          : (g_exp * c.kernel_norm);
                  if (prof == SinkDrainProfile::kGaussianKernelMass && w_k < 1.0e-6) {
                    return 0.0;
                  }
                  return std::max(0.0,
                                  std::min((c.requested_mass_code * w_k) / cell_vol_code, cap));
                }
                const double f = std::max(0.0, std::min(eff_frac[static_cast<std::size_t>(lc)],
                                                        static_cast<double>(c.max_cell_fraction)));
                return static_cast<double>(rho_cur) * f;
              };

              if (overlap_mode == 1) {
                // Sequential ascending-PINT replay (legacy parity mode).
                for (std::size_t ai = 0; ai < active_lc.size(); ++ai) {
                  const int lc = active_lc[ai];
                  const auto &c = all_claims[static_cast<std::size_t>(
                      w.claim_indices[static_cast<std::size_t>(lc)])];
                  const Real rho_old = bf[dens_num][index];
                  if (!(rho_old > c.rho_floor)) {
                    local_claim_acc[static_cast<std::size_t>(lc)].any_clamped = 1;
                    continue;
                  }
                  const double avail = static_cast<double>(rho_old - c.rho_floor);
                  const double req_drho = compute_claim_req_drho(c, lc, active_r2[ai], rho_old);
                  const bool clamped = (req_drho > avail);
                  const double act_drho = std::max(0.0, std::min(req_drho, avail));
                  const Real rho_new = static_cast<Real>(std::max(
                      static_cast<double>(c.rho_floor), static_cast<double>(rho_old) - act_drho));
                  const double inc = static_cast<double>(rho_new) / static_cast<double>(rho_old);
                  const Real vx_old = bf[vel1_num][index];
                  const Real vy_old = (ndim > 1) ? bf[vel2_num][index] : static_cast<Real>(0);
                  const Real vz_old = (ndim > 2) ? bf[vel3_num][index] : static_cast<Real>(0);
                  const Real bx = is_mhd ? bf[b1_num][index] : static_cast<Real>(0);
                  const Real by = is_mhd ? bf[b2_num][index] : static_cast<Real>(0);
                  const Real bz = is_mhd ? bf[b3_num][index] : static_cast<Real>(0);
                  const Real ge_f = use_dual ? bf[ge_num][index] : static_cast<Real>(0);
                  const Real ge_old = enzo::eos::extract_internal_energy(
                      bf[te_num][index], ge_f, rho_old, vx_old, vy_old, vz_old, bx, by, bz,
                      use_dual, is_mhd, is_zeus);

                  // Keep velocity unless legacy MBH boost scales v by rho_old / rho_new.
                  Real vx_new = vx_old;
                  Real vy_new = vy_old;
                  Real vz_new = vz_old;
                  if (static_cast<SinkDrainKinematics>(c.kinematics) ==
                      SinkDrainKinematics::kLegacyMbhZeroMomentumBoost) {
                    const Real inc_r = static_cast<Real>(inc);
                    vx_new = vx_old / inc_r;
                    if (ndim > 1)
                      vy_new = vy_old / inc_r;
                    if (ndim > 2)
                      vz_new = vz_old / inc_r;
                  }
                  const double old_metal_dens = cell_total_metal_dens(index);

                  // Commit single-claim density, velocity, and fixed-B thermal energy update.
                  bf[dens_num][index] = rho_new;
                  bf[vel1_num][index] = vx_new;
                  if (ndim > 1)
                    bf[vel2_num][index] = vy_new;
                  if (ndim > 2)
                    bf[vel3_num][index] = vz_new;
                  Real *ge_ptr = use_dual ? &bf[ge_num][index] : nullptr;
                  enzo::eos::update_mass_and_thermal_at_fixed_B(rho_new, vx_new, vy_new, vz_new, bx,
                                                                by, bz, ge_old, bf[te_num][index],
                                                                ge_ptr, use_dual, is_mhd, is_zeus);
                  // Rescale primordial species and passive colours with drained density ratio.
                  enzo::subgrid::ScaleMultiSpeciesAtCell(bf, index, MultiSpecies, sp, inc);
                  for (int nc = 0; nc < num_color_fields; ++nc) {
                    if (color_fields[nc] >= 0) {
                      bf[color_fields[nc]][index] =
                          static_cast<Real>(static_cast<double>(bf[color_fields[nc]][index]) * inc);
                    }
                  }

                  auto &rep = local_claim_acc[static_cast<std::size_t>(lc)];
                  if (clamped) {
                    rep.any_clamped = 1;
                  }
                  const bool count_cell =
                      is_active_cell &&
                      (c.skip_under_subgrid_for_accounting == 0U || !is_under_subgrid);
                  if (count_cell) {
                    const double dm_msun = act_drho * mass_conv;
                    rep.drained_mass_msun += dm_msun;
                    rep.drained_mom_msun_codevel[0] += dm_msun * static_cast<double>(vx_old);
                    rep.drained_mom_msun_codevel[1] += dm_msun * static_cast<double>(vy_old);
                    rep.drained_mom_msun_codevel[2] += dm_msun * static_cast<double>(vz_old);
                    if (has_any_metal && rho_old > static_cast<Real>(0)) {
                      rep.drained_metal_msun +=
                          dm_msun * (old_metal_dens / static_cast<double>(rho_old));
                    }
                    rep.cells_modified += 1;
                  }
                }
                continue;
              }

              // Conserved commutative fractional-claim mode (StarOverlapMode == 0):
              // w_c = min(1, rho_avail(c) / sum_a req_drho_{a,c})
              const Real rho_old = bf[dens_num][index];
              Real cell_floor = default_rho_floor;
              double sum_req = 0.0;
              bool any_legacy_boost = false;
              for (std::size_t ai = 0; ai < active_lc.size(); ++ai) {
                const int lc = active_lc[ai];
                const auto &c = all_claims[static_cast<std::size_t>(
                    w.claim_indices[static_cast<std::size_t>(lc)])];
                cell_floor = std::max(cell_floor, c.rho_floor);
                if (static_cast<SinkDrainKinematics>(c.kinematics) ==
                    SinkDrainKinematics::kLegacyMbhZeroMomentumBoost) {
                  any_legacy_boost = true;
                }
                const double req_d = compute_claim_req_drho(c, lc, active_r2[ai], rho_old);
                cell_req_drho[static_cast<std::size_t>(lc)] = req_d;
                sum_req += req_d;
              }

              const double avail =
                  (rho_old > cell_floor) ? static_cast<double>(rho_old - cell_floor) : 0.0;
              if (!(sum_req > 0.0)) {
                continue;
              }
              const bool clamped = (sum_req > avail + 1.0e-15 * static_cast<double>(rho_old));
              const double w_c = (sum_req > avail) ? (avail / sum_req) : 1.0;
              const double total_act_drho = w_c * sum_req;
              // Apply aggregate fractional decrement and extract EOS energy before writing rho.
              const Real rho_new = static_cast<Real>(std::max(
                  static_cast<double>(cell_floor), static_cast<double>(rho_old) - total_act_drho));
              const double inc = static_cast<double>(rho_new) / static_cast<double>(rho_old);

              const Real vx_old = bf[vel1_num][index];
              const Real vy_old = (ndim > 1) ? bf[vel2_num][index] : static_cast<Real>(0);
              const Real vz_old = (ndim > 2) ? bf[vel3_num][index] : static_cast<Real>(0);
              const Real bx = is_mhd ? bf[b1_num][index] : static_cast<Real>(0);
              const Real by = is_mhd ? bf[b2_num][index] : static_cast<Real>(0);
              const Real bz = is_mhd ? bf[b3_num][index] : static_cast<Real>(0);
              const Real ge_f = use_dual ? bf[ge_num][index] : static_cast<Real>(0);
              const Real ge_old = enzo::eos::extract_internal_energy(
                  bf[te_num][index], ge_f, rho_old, vx_old, vy_old, vz_old, bx, by, bz, use_dual,
                  is_mhd, is_zeus);
              const double old_metal_dens = cell_total_metal_dens(index);
              const double z_frac = (has_any_metal && rho_old > static_cast<Real>(0))
                                        ? (old_metal_dens / static_cast<double>(rho_old))
                                        : 0.0;

              Real vx_new = vx_old;
              Real vy_new = vy_old;
              Real vz_new = vz_old;
              if (any_legacy_boost && inc > 0.0) {
                const Real inc_r = static_cast<Real>(inc);
                vx_new = vx_old / inc_r;
                if (ndim > 1)
                  vy_new = vy_old / inc_r;
                if (ndim > 2)
                  vz_new = vz_old / inc_r;
              }

              // Step 5: Commit density, velocity, fixed-B energy, species, and passive colours.
              bf[dens_num][index] = rho_new;
              bf[vel1_num][index] = vx_new;
              if (ndim > 1)
                bf[vel2_num][index] = vy_new;
              if (ndim > 2)
                bf[vel3_num][index] = vz_new;
              Real *ge_ptr = use_dual ? &bf[ge_num][index] : nullptr;
              enzo::eos::update_mass_and_thermal_at_fixed_B(rho_new, vx_new, vy_new, vz_new, bx, by,
                                                            bz, ge_old, bf[te_num][index], ge_ptr,
                                                            use_dual, is_mhd, is_zeus);
              enzo::subgrid::ScaleMultiSpeciesAtCell(bf, index, MultiSpecies, sp, inc);
              for (int nc = 0; nc < num_color_fields; ++nc) {
                if (color_fields[nc] >= 0) {
                  bf[color_fields[nc]][index] =
                      static_cast<Real>(static_cast<double>(bf[color_fields[nc]][index]) * inc);
                }
              }

              for (int lc : active_lc) {
                const auto &c = all_claims[static_cast<std::size_t>(
                    w.claim_indices[static_cast<std::size_t>(lc)])];
                auto &rep = local_claim_acc[static_cast<std::size_t>(lc)];
                const double req_d = cell_req_drho[static_cast<std::size_t>(lc)];
                const double act_d = w_c * req_d;
                if (clamped || (static_cast<SinkDrainProfile>(c.profile) ==
                                    SinkDrainProfile::kFractionalOfCellMass &&
                                eff_frac[static_cast<std::size_t>(lc)] >
                                    static_cast<double>(c.max_cell_fraction))) {
                  rep.any_clamped = 1;
                }
                const bool count_cell =
                    is_active_cell &&
                    (c.skip_under_subgrid_for_accounting == 0U || !is_under_subgrid);
                // Attribute drained mass, pre-boost momentum, and metals by share w_c * req_d.
                if (count_cell) {
                  const double dm_msun = act_d * mass_conv;
                  rep.drained_mass_msun += dm_msun;
                  rep.drained_mom_msun_codevel[0] += dm_msun * static_cast<double>(vx_old);
                  rep.drained_mom_msun_codevel[1] += dm_msun * static_cast<double>(vy_old);
                  rep.drained_mom_msun_codevel[2] += dm_msun * static_cast<double>(vz_old);
                  rep.drained_metal_msun += dm_msun * z_frac;
                  rep.cells_modified += 1;
                }
              }
            }
          }
        }

        auto &my_reps = per_work_replies[static_cast<std::size_t>(wi)];
        for (int lc = 0; lc < nclaims; ++lc) {
          const auto &c =
              all_claims[static_cast<std::size_t>(w.claim_indices[static_cast<std::size_t>(lc)])];
          const SinkReplyWirePOD &rep = local_claim_acc[static_cast<std::size_t>(lc)];
          if (rep.cells_modified == 0 && rep.any_clamped == 0) {
            continue;
          }
          my_reps.emplace_back(c.home_rank, rep);
        }
        return SUCCESS;
      });
    }
    sink_exc.check_or_rethrow();

    // Step 6: Partition non-empty per-grid replies into local vs. peer NBX buckets.
    for (const auto &v : per_work_replies) {
      for (const auto &pr : v) {
        if (pr.first == MyProcessorNumber) {
          arrived_replies.push_back(pr.second);
        } else {
          peer_replies[pr.first].push_back(pr.second);
        }
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<SinkReplyWirePOD>(
        peer_replies, enzo::mpi::Tag::kSphereSinkReplyNbx, MPI_COMM_WORLD, arrived_replies);
  }
#endif

  // Sort replies by (request_slot, src_rank, global_grid_id) for deterministic summation.
  if (arrived_replies.size() > 1) {
    std::sort(arrived_replies.begin(), arrived_replies.end(),
              [](const SinkReplyWirePOD &a, const SinkReplyWirePOD &b) {
                if (a.request_slot != b.request_slot) {
                  return a.request_slot < b.request_slot;
                }
                if (a.src_rank != b.src_rank) {
                  return a.src_rank < b.src_rank;
                }
                return a.global_grid_id < b.global_grid_id;
              });
  }

  for (const SinkReplyWirePOD &rep : arrived_replies) {
    if (rep.request_slot < 0 ||
        rep.request_slot >= static_cast<std::int32_t>(local_results_out.size())) {
      continue;
    }
    SphereSinkResult &dst = local_results_out[static_cast<std::size_t>(rep.request_slot)];
    dst.drained_mass_msun += rep.drained_mass_msun;
    for (int d = 0; d < 3; ++d) {
      dst.drained_mom_msun_codevel[d] += rep.drained_mom_msun_codevel[d];
    }
    dst.drained_metal_msun += rep.drained_metal_msun;
    dst.cells_modified += rep.cells_modified;
    if (rep.any_clamped != 0) {
      dst.any_cell_clamped = true;
    }
  }

  return SUCCESS;
}

// =====================================================================
// Protocol 2 Implementation: ExecuteMultiGridSources
// =====================================================================

// Computes uncovered AMR leaf, ramp-weighted, and capped 1/r^2-weighted discrete sphere
// volumes (code units) across [min_level, max_level] using HierarchyAABBIndex without reading
// baryon fields. Returns zeroed stats when radius <= 0 or radius < dx_finest.
enzo::subgrid::DiscreteSphereVolumeStats ComputeUncoveredSphereVolumeLBVH(
    LevelHierarchyEntry *LevelArray[], const Coord pos[3], Real radius, int min_level,
    int max_level, Real reach_multiplier) {
  enzo::subgrid::DiscreteSphereVolumeStats stats;
  if (radius <= static_cast<Real>(0) || reach_multiplier <= static_cast<Real>(0)) {
    return stats;
  }
  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, min_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const int max_pop = aabb.max_populated_level();
  const int l0 = std::max(0, min_level);
  const int l1 = std::min(max_pop, max_level);
  if (l0 > l1) {
    return stats;
  }
  const Real dx_finest = static_cast<Real>(aabb.level_cell_width(l1));
  if (dx_finest > static_cast<Real>(0) && radius < dx_finest) {
    return stats;
  }

  // Cache periodic domain extents and outer cutoff radius = reach_multiplier * radius.
  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = IsDomainPeriodicAxis(d);
    }
  }

  const double r_d = static_cast<double>(radius);
  const Coord reach = static_cast<Coord>(reach_multiplier) * static_cast<Coord>(radius);
  const double max_r2 = static_cast<double>(reach) * static_cast<double>(reach);

  struct ChildIdxBox {
    int lo[3];
    int hi[3];
  };
  std::vector<int> leaves_buf;
  std::vector<int> child_leaves_buf;
  std::vector<ChildIdxBox> child_boxes;

  for (int l = l0; l <= l1; ++l) {
    const auto &lvl_leaves = aabb.level_leaves(l);
    if (lvl_leaves.empty()) {
      continue;
    }
    aabb.query_overlapping_grids(l, pos, reach, /*include_ghost_reach=*/false, leaves_buf);
    if (leaves_buf.empty()) {
      continue;
    }

    child_leaves_buf.clear();
    const bool has_children = (l < l1 && aabb.num_grids_on_level(l + 1) > 0);
    if (has_children) {
      aabb.query_overlapping_grids(l + 1, pos, reach, /*include_ghost_reach=*/false,
                                   child_leaves_buf);
    }
    const auto &next_leaves = aabb.level_leaves(l + 1);

    for (int li : leaves_buf) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];

      int ilo[3] = {lf.start_index[0], (ndim > 1) ? lf.start_index[1] : 0,
                    (ndim > 2) ? lf.start_index[2] : 0};
      int ihi[3] = {lf.end_index[0], (ndim > 1) ? lf.end_index[1] : 0,
                    (ndim > 2) ? lf.end_index[2] : 0};
      bool ok = true;
      for (int d = 0; d < ndim; ++d) {
        int span_lo = 0;
        int span_hi = -1;
        // Intersect query box against leaf active region before projecting child subgrids.
        if (!compute_axis_cell_span(lf.left_edge[d], lf.dx[d], lf.start_index[d], lf.dims[d],
                                    pos[d], reach, DomainLeftEdge[d], DomainRightEdge[d], dom_w[d],
                                    per[d], span_lo, span_hi)) {
          ok = false;
          break;
        }
        ilo[d] = std::max(lf.start_index[d], span_lo);
        ihi[d] = std::min(lf.end_index[d], span_hi);
        if (ilo[d] > ihi[d]) {
          ok = false;
          break;
        }
      }
      if (!ok) {
        continue;
      }

      child_boxes.clear();
      // Convert overlapping level-(l+1) child edges into exact integer parent cell bounds.
      if (has_children && !child_leaves_buf.empty()) {
        for (int cli : child_leaves_buf) {
          const auto &clf = next_leaves[static_cast<std::size_t>(cli)];
          ChildIdxBox cb{};
          bool covers = true;
          for (int d = 0; d < 3; ++d) {
            if (d < ndim) {
              if (clf.right_edge[d] <= lf.left_edge[d] || clf.left_edge[d] >= lf.right_edge[d]) {
                covers = false;
                break;
              }
              const int ss =
                  enzo::nint((clf.left_edge[d] - lf.left_edge[d]) / lf.dx[d]) + lf.start_index[d];
              const int se = enzo::nint((clf.right_edge[d] - lf.left_edge[d]) / lf.dx[d]) +
                             lf.start_index[d] - 1;
              cb.lo[d] = std::max(ss, ilo[d]);
              cb.hi[d] = std::min(se, ihi[d]);
              if (cb.lo[d] > cb.hi[d]) {
                covers = false;
                break;
              }
            } else {
              cb.lo[d] = 0;
              cb.hi[d] = 0;
            }
          }
          if (covers) {
            child_boxes.push_back(cb);
          }
        }
      }

      // Compute cell volume in code units and 1/(4*dx^2) softening cap for 1/r^2 weighting.
      double vcell = 1.0;
      for (int d = 0; d < ndim; ++d) {
        vcell *= static_cast<double>(lf.dx[d]);
      }
      for (int d = ndim; d < 3; ++d) {
        vcell *= static_cast<double>(lf.dx[0]);
      }
      const double cw2_4 = 4.0 * static_cast<double>(lf.dx[0]) * static_cast<double>(lf.dx[0]);
      const double inv_r2_cap = (cw2_4 > 0.0) ? (1.0 / cw2_4) : 0.0;

      for (int k = ilo[2]; k <= ihi[2]; ++k) {
        Coord adz = static_cast<Coord>(0);
        if (ndim > 2) {
          const Coord cz =
              lf.left_edge[2] +
              (static_cast<Coord>(k - lf.start_index[2]) + static_cast<Coord>(0.5)) * lf.dx[2];
          int sz = 0;
          dse_signed_min_image(cz, pos[2], dom_w[2], per[2], adz, sz);
        }
        const double dz2 = static_cast<double>(adz * adz);
        if (dz2 > max_r2) {
          continue;
        }
        // Skip y-rows outside reach^2 before scanning inner i cells and child boxes.
        for (int j = ilo[1]; j <= ihi[1]; ++j) {
          Coord ady = static_cast<Coord>(0);
          if (ndim > 1) {
            const Coord cy =
                lf.left_edge[1] +
                (static_cast<Coord>(j - lf.start_index[1]) + static_cast<Coord>(0.5)) * lf.dx[1];
            int sy = 0;
            dse_signed_min_image(cy, pos[1], dom_w[1], per[1], ady, sy);
          }
          const double dyz2 = dz2 + static_cast<double>(ady * ady);
          if (dyz2 > max_r2) {
            continue;
          }
          // Skip child-covered cells and accumulate leaf, ramped, and capped 1/r^2 volumes.
          for (int i = ilo[0]; i <= ihi[0]; ++i) {
            bool covered = false;
            for (const ChildIdxBox &cb : child_boxes) {
              if (i >= cb.lo[0] && i <= cb.hi[0] && j >= cb.lo[1] && j <= cb.hi[1] &&
                  k >= cb.lo[2] && k <= cb.hi[2]) {
                covered = true;
                break;
              }
            }
            if (covered) {
              continue;
            }
            const Coord cx =
                lf.left_edge[0] +
                (static_cast<Coord>(i - lf.start_index[0]) + static_cast<Coord>(0.5)) * lf.dx[0];
            Coord adx = static_cast<Coord>(0);
            int sx = 0;
            dse_signed_min_image(cx, pos[0], dom_w[0], per[0], adx, sx);
            const double r2 = static_cast<double>(adx * adx + ady * ady + adz * adz);
            if (r2 <= max_r2) {
              const double ramp = enzo::subgrid::FeedbackSphereRampDouble(std::sqrt(r2) / r_d);
              const double inv_r2 =
                  (r2 > 0.0 && cw2_4 > 0.0) ? std::min(1.0 / r2, inv_r2_cap) : inv_r2_cap;
              stats.leaf_volume_code += vcell;
              stats.ramp_volume_code += ramp * vcell;
              stats.ramp_inv_r2_volume_code += ramp * inv_r2 * vcell;
              ++stats.leaf_cells;
            }
          }
        }
      }
    }
  }

  return stats;
}

// Computes exact uncovered effective volume (`inv_effective_volume`), zero-net-momentum radial
// unit-vector moments (`mean_u`, `inv_rms_u`), and kinetic/thermal energy split for one
// kIndividualStarFeedback proxy prior to ExecuteMultiGridSources.
//
// Physics and equations (code units):
//   Integrates `cell_vol * f_ov` over uncovered AMR leaf cells via dse_sphere_cell_overlap.
//   Centers radial unit vectors on `mean_u` and scales by `1 / sqrt(var_u)` so discrete grid
//   asymmetry imparts zero net momentum. When `f_kin > 0` and `var_u > 1e-12`, splits
//   `ejecta_vrad = sqrt(2 * f_kin * E_tot / M_ej)` and `ejecta_thermal_energy = (1 - f_kin) *
//   E_tot`; otherwise falls back to purely thermal injection.
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Resolve periodic domain extents and initialize moment accumulators.
//   Step 2: Walk overlapping AMR leaves in canonical sorted order across [l_lo, l_hi].
//   Step 3: Accumulate uncovered sub-cell overlap weights and raw unit-vector moments.
//   Step 4: Normalize dipole-free radial moments and compute kinetic/thermal energy split.
//
// Residency and invariants:
//   Host-only hierarchy geometry pass (no baryon field access); returns false when no
//   uncovered overlap volume exists.
bool NormalizeIndividualStarSourceProxy(LevelHierarchyEntry *LevelArray[],
                                        SphereSourceProxyPOD &prx, double total_energy_code,
                                        double kinetic_fraction) {
  prx.inv_effective_volume = 0.0;
  prx.mean_u[0] = prx.mean_u[1] = prx.mean_u[2] = 0.0;
  prx.inv_rms_u = 0.0;
  prx.ejecta_vrad = 0.0;
  prx.ejecta_thermal_energy = std::max(0.0, total_energy_code);

  auto &aabb = HierarchyAABBIndex::instance();
  const int l_lo = std::max(0, static_cast<int>(prx.min_level));
  aabb.ensure_built(LevelArray, l_lo, MAX_DEPTH_OF_HIERARCHY - 1);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const int max_pop = aabb.max_populated_level();
  if (prx.radius <= static_cast<Real>(0) || max_pop < l_lo) {
    return false;
  }
  const int l_hi = std::min(max_pop, static_cast<int>(prx.max_level));

  // Step 1: Resolve periodic domain extents and initialize volume-weighted accumulators.
  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = IsDomainPeriodicAxis(d);
    }
  }

  struct ChildIdxBox {
    int lo[3];
    int hi[3];
  };
  double sum_vol_w = 0.0;
  double sum_u[3] = {0.0, 0.0, 0.0};
  double sum_u2 = 0.0;
  std::vector<int> leaves_buf;
  std::vector<int> child_leaves_buf;
  std::vector<ChildIdxBox> child_boxes;

  // Step 2: Walk overlapping AMR leaves in canonical sorted order across [l_lo, l_hi].
  for (int l = l_lo; l <= l_hi; ++l) {
    aabb.query_overlapping_grids(l, prx.pos, static_cast<Coord>(prx.radius),
                                 /*include_ghost_reach=*/false, leaves_buf);
    if (leaves_buf.empty()) {
      continue;
    }
    const auto &lvl_leaves = aabb.level_leaves(l);
    std::sort(leaves_buf.begin(), leaves_buf.end());

    child_leaves_buf.clear();
    const bool has_children = (l < l_hi && aabb.num_grids_on_level(l + 1) > 0);
    if (has_children) {
      aabb.query_overlapping_grids(l + 1, prx.pos, static_cast<Coord>(prx.radius),
                                   /*include_ghost_reach=*/false, child_leaves_buf);
    }
    const auto &next_leaves = aabb.level_leaves(l + 1);

    for (int li : leaves_buf) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
      int plo[3] = {lf.start_index[0], (ndim > 1) ? lf.start_index[1] : 0,
                    (ndim > 2) ? lf.start_index[2] : 0};
      int phi[3] = {lf.end_index[0], (ndim > 1) ? lf.end_index[1] : 0,
                    (ndim > 2) ? lf.end_index[2] : 0};
      bool ok = true;
      for (int d = 0; d < ndim; ++d) {
        int s_lo = 0, s_hi = -1;
        // Intersect query box against leaf active region before projecting child subgrids.
        if (!compute_axis_cell_span(lf.left_edge[d], lf.dx[d], lf.start_index[d], lf.dims[d],
                                    prx.pos[d], static_cast<Coord>(prx.radius), DomainLeftEdge[d],
                                    DomainRightEdge[d], dom_w[d], per[d], s_lo, s_hi)) {
          ok = false;
          break;
        }
        plo[d] = std::max(lf.start_index[d], s_lo);
        phi[d] = std::min(lf.end_index[d], s_hi);
        if (plo[d] > phi[d]) {
          ok = false;
          break;
        }
      }
      if (!ok) {
        continue;
      }

      // Precompute exact integer child-subgrid cell index boxes on `lf` (matching
      // ComputeUncoveredSphereVolumeLBVH in fix/sn-metaldep-bugfix without float boundary drift).
      child_boxes.clear();
      if (has_children && !child_leaves_buf.empty()) {
        for (int cli : child_leaves_buf) {
          const auto &clf = next_leaves[static_cast<std::size_t>(cli)];
          ChildIdxBox cb{};
          bool covers = true;
          for (int d = 0; d < 3; ++d) {
            if (d < ndim) {
              if (clf.right_edge[d] <= lf.left_edge[d] || clf.left_edge[d] >= lf.right_edge[d]) {
                covers = false;
                break;
              }
              const int ss =
                  enzo::nint((clf.left_edge[d] - lf.left_edge[d]) / lf.dx[d]) + lf.start_index[d];
              const int se = enzo::nint((clf.right_edge[d] - lf.left_edge[d]) / lf.dx[d]) +
                             lf.start_index[d] - 1;
              cb.lo[d] = std::max(ss, plo[d]);
              cb.hi[d] = std::min(se, phi[d]);
              if (cb.lo[d] > cb.hi[d]) {
                covers = false;
                break;
              }
            } else {
              cb.lo[d] = 0;
              cb.hi[d] = 0;
            }
          }
          if (covers) {
            child_boxes.push_back(cb);
          }
        }
      }

      // Step 3: Accumulate uncovered sub-cell overlap weights and raw unit-vector moments.
      double cell_vol = 1.0;
      for (int d = 0; d < ndim; ++d) {
        cell_vol *= static_cast<double>(lf.dx[d]);
      }

      for (int k = plo[2]; k <= phi[2]; ++k) {
        const Coord cz =
            (ndim > 2)
                ? (lf.left_edge[2] +
                   (static_cast<Coord>(k - lf.start_index[2]) + static_cast<Coord>(0.5)) * lf.dx[2])
                : static_cast<Coord>(0);
        for (int j = plo[1]; j <= phi[1]; ++j) {
          const Coord cy =
              (ndim > 1) ? (lf.left_edge[1] +
                            (static_cast<Coord>(j - lf.start_index[1]) + static_cast<Coord>(0.5)) *
                                lf.dx[1])
                         : static_cast<Coord>(0);
          for (int i = plo[0]; i <= phi[0]; ++i) {
            bool covered = false;
            for (const ChildIdxBox &cb : child_boxes) {
              if (i >= cb.lo[0] && i <= cb.hi[0] && j >= cb.lo[1] && j <= cb.hi[1] &&
                  k >= cb.lo[2] && k <= cb.hi[2]) {
                covered = true;
                break;
              }
            }
            if (covered) {
              continue;
            }
            const Coord cx =
                lf.left_edge[0] +
                (static_cast<Coord>(i - lf.start_index[0]) + static_cast<Coord>(0.5)) * lf.dx[0];
            double ux = 0.0, uy = 0.0, uz = 0.0;
            // Weight each uncovered cell by fractional overlap volume cell_vol * f_ov.
            const double f_ov =
                dse_sphere_cell_overlap(cx, cy, cz, lf.dx, prx, ndim, dom_w[0], dom_w[1], dom_w[2],
                                        per[0], per[1], per[2], ux, uy, uz);
            if (f_ov > 0.0) {
              const double vw = cell_vol * f_ov;
              sum_vol_w += vw;
              sum_u[0] += vw * ux;
              sum_u[1] += vw * uy;
              sum_u[2] += vw * uz;
              sum_u2 += vw * (ux * ux + uy * uy + uz * uz);
            }
          }
        }
      }
    }
  }

  // Step 4: Normalize zero-net-momentum radial moments and split kinetic/thermal energy.
  if (!(sum_vol_w > 0.0)) {
    return false;
  }

  prx.inv_effective_volume = 1.0 / sum_vol_w;
  for (int d = 0; d < 3; ++d) {
    prx.mean_u[d] = sum_u[d] * prx.inv_effective_volume;
  }
  const double mean_u_sq =
      prx.mean_u[0] * prx.mean_u[0] + prx.mean_u[1] * prx.mean_u[1] + prx.mean_u[2] * prx.mean_u[2];
  const double var_u = std::max(0.0, sum_u2 * prx.inv_effective_volume - mean_u_sq);

  double f_kin = std::clamp(kinetic_fraction, 0.0, 1.0);
  if (f_kin > 0.0 && prx.ejecta_density > 0.0 && total_energy_code > 0.0 && var_u > 1.0e-12) {
    prx.inv_rms_u = 1.0 / std::sqrt(var_u);
    prx.ejecta_vrad = std::sqrt((2.0 * f_kin * total_energy_code) / prx.ejecta_density);
    prx.ejecta_thermal_energy = (1.0 - f_kin) * total_energy_code;
  } else {
    prx.mean_u[0] = prx.mean_u[1] = prx.mean_u[2] = 0.0;
    prx.inv_rms_u = 0.0;
    prx.ejecta_vrad = 0.0;
    prx.ejecta_thermal_energy = std::max(0.0, total_energy_code);
  }
  return true;
}

// Protocol 2 distributed multi-grid spherical feedback injection engine. Normalizes dilution
// scales, exchanges overlapping source proxies (plus optional trailing per-channel yields) via
// one sparse NBX byte exchange, packs touched local grids into CSR sub-brick tiles per AMR
// level, and dispatches one batched GPU or host kernel launch per level.
//
// Physics and coupling:
//   Handles all DistributedSourceMode variants (kSupernova, kMbhThermal, kStroemgren,
//   kFormation, kColorField, kThermalSpecific, kThermalOverwrite, kIndividualStarFeedback).
//   For kSupernova / kMbhThermal, fills unset `mass_volume_scale` and `energy_volume_scale`
//   from ComputeUncoveredSphereVolumeLBVH (`V_0 / V_leaf`, `V_0 / V_ramp`, or 1/r^2 variant
//   under USE_ONE_OVER_RSQUARED). Uses 1.2 * R reach for ramped/HII modes and 1.0 * R else;
//   kIndividualStarFeedback bypasses the `radius < dx_finest` skip via sub-cell overlap.
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Validate local sources, compute missing LBVH dilution scales, and route by reach.
//   Step 2: Exchange proxy PODs and optional yield payloads via single NBX byte collect.
//   Step 3: Build tight per-grid sub-brick tiles and POD field descriptors per AMR level.
//   Step 4: Append flat tile ranges and charge load-balance cells * proxies per grid.
//   Step 5: Stage 256B-aligned arrays to device (or pass host pointers) and launch kernel.
//
// MPI / GPU / determinism invariants:
//   Stably sorts proxies by ascending (source_id, mode) and rebinds `rank_proxy_yields` by
//   pre-sort slot index to prevent source_id collisions. GPU offload runs for 3D only using
//   one ScopedStagingBuffer per level; otherwise executes on host slabs.
int ExecuteMultiGridSources(LevelHierarchyEntry *LevelArray[], int call_level,
                            const std::vector<SphereSourceProxyPOD> &local_sources,
                            int overlap_mode_override,
                            const std::vector<field_type> *yield_channel_fields,
                            const std::vector<double> *local_proxy_yields) {
  int loc_any = local_sources.empty() ? 0 : 1;
  int glb_any = loc_any;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_any, &glb_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_any == 0) {
    return SUCCESS;
  }
  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, call_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  const int max_pop = aabb.max_populated_level();
  const int overlap_mode = resolve_star_overlap_mode(overlap_mode_override);
  const int num_yield_ch = (yield_channel_fields != nullptr)
                               ? std::min<int>(static_cast<int>(yield_channel_fields->size()),
                                               MAX_NUMBER_OF_BARYON_FIELDS)
                               : 0;
  const std::size_t yield_bytes = static_cast<std::size_t>(num_yield_ch) * sizeof(double);

  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  std::uint8_t per[3] = {0U, 0U, 0U};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = IsDomainPeriodicAxis(d) ? 1U : 0U;
    }
  }

  std::vector<SphereSourceProxyPOD> rank_proxies;
  rank_proxies.reserve(local_sources.size() + 16);
  // Unsorted per-proxy yield storage aligned by pre-sort index in `rank_proxies` (eliminates
  // per-channel wire bloat, extra NBX epoch, and source_id collision hazards).
  std::vector<double> unsorted_yield_slab;
  int unsorted_yield_slots = 0;
  std::map<int, std::vector<std::uint8_t>> peer_byte_sends;
  std::vector<int> leaves_buf;
  std::vector<int> remote_ranks;

  auto append_local_proxy = [&](SphereSourceProxyPOD prx, const double *yield_ptr) {
    if (num_yield_ch > 0 && yield_ptr != nullptr) {
      prx.yield_offset = unsorted_yield_slots;
      ++unsorted_yield_slots;
      unsorted_yield_slab.insert(unsorted_yield_slab.end(), yield_ptr, yield_ptr + num_yield_ch);
    } else {
      prx.yield_offset = -1;
    }
    rank_proxies.push_back(prx);
  };

  // Step 1: Validate local sources, fill missing LBVH dilution scales, and route by reach.
  for (const SphereSourceProxyPOD &src_in : local_sources) {
    if (src_in.radius <= static_cast<Real>(0) || max_pop < src_in.min_level) {
      continue;
    }
    const int l0 = std::max(0, static_cast<int>(src_in.min_level));
    const int l1 = std::min(max_pop, static_cast<int>(src_in.max_level));
    if (l0 > l1) {
      continue;
    }
    SphereSourceProxyPOD src = src_in;
    const auto mode = static_cast<DistributedSourceMode>(src.mode);
    const Real dx_finest = static_cast<Real>(aabb.level_cell_width(l1));
    if (mode != DistributedSourceMode::kIndividualStarFeedback &&
        dx_finest > static_cast<Real>(0) && src.radius < dx_finest) {
      continue;
    }
    if (mode == DistributedSourceMode::kSupernova || mode == DistributedSourceMode::kMbhThermal) {
      if (src.mass_volume_scale <= 0.0 || src.energy_volume_scale <= 0.0) {
        const auto vstats = ComputeUncoveredSphereVolumeLBVH(
            LevelArray, src.pos, src.radius, src.min_level, src.max_level, static_cast<Real>(1.2));
        if (vstats.leaf_cells <= 0 || vstats.leaf_volume_code <= 0.0) {
          continue;
        }
        const double v0_code = (4.0 * pi / 3.0) * std::pow(static_cast<double>(src.radius), 3.0);
        if (src.mass_volume_scale <= 0.0) {
          src.mass_volume_scale = v0_code / vstats.leaf_volume_code;
        }
        // Match compile-time MBH 1/r^2 normalization when USE_ONE_OVER_RSQUARED is enabled.
        if (src.energy_volume_scale <= 0.0) {
#ifdef USE_ONE_OVER_RSQUARED
          if (mode == DistributedSourceMode::kMbhThermal) {
            src.energy_volume_scale = (vstats.ramp_inv_r2_volume_code > 0.0)
                                          ? (v0_code / vstats.ramp_inv_r2_volume_code)
                                          : 0.0;
          } else
#endif
          {
            src.energy_volume_scale =
                (vstats.ramp_volume_code > 0.0) ? (v0_code / vstats.ramp_volume_code) : 0.0;
          }
        }
      }
    } else if (mode == DistributedSourceMode::kThermalSpecific) {
      if (src.energy_volume_scale <= 0.0) {
        src.energy_volume_scale = enzo::subgrid::kFeedbackSphereDilution;
      }
    }
    const Coord reach =
        (mode == DistributedSourceMode::kSupernova || mode == DistributedSourceMode::kMbhThermal ||
         mode == DistributedSourceMode::kStroemgren ||
         mode == DistributedSourceMode::kThermalSpecific ||
         mode == DistributedSourceMode::kThermalOverwrite)
            ? (static_cast<Coord>(1.2) * static_cast<Coord>(src.radius))
            : static_cast<Coord>(src.radius);
    bool hits_local = false;
    remote_ranks.clear();
    for (int l = l0; l <= l1; ++l) {
      aabb.query_overlapping_grids(l, src.pos, reach, /*include_ghost_reach=*/true, leaves_buf);
      const auto &lvl_leaves = aabb.level_leaves(l);
      for (int li : leaves_buf) {
        const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
        if (owner == MyProcessorNumber) {
          hits_local = true;
        } else if (owner >= 0 && owner < NumberOfProcessors) {
          remote_ranks.push_back(owner);
        }
      }
    }
    const bool has_valid_yields =
        (num_yield_ch > 0 && local_proxy_yields != nullptr && src.yield_offset >= 0 &&
         static_cast<std::size_t>(src.yield_offset + num_yield_ch) <= local_proxy_yields->size());
    const double *src_yptr =
        has_valid_yields ? (local_proxy_yields->data() + src.yield_offset) : nullptr;

    // Pack proxy POD followed by num_yield_ch doubles (wire yield_offset sentinel 1 or -1).
    if (hits_local) {
      append_local_proxy(src, src_yptr);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      SphereSourceProxyPOD wire_prx = src;
      wire_prx.yield_offset = has_valid_yields ? 1 : -1;
      const std::size_t pkt_bytes =
          sizeof(SphereSourceProxyPOD) + (has_valid_yields ? yield_bytes : 0U);
      for (int dst : remote_ranks) {
        auto &buf = peer_byte_sends[dst];
        const std::size_t off = buf.size();
        buf.resize(off + pkt_bytes);
        std::memcpy(buf.data() + off, &wire_prx, sizeof(SphereSourceProxyPOD));
        if (has_valid_yields) {
          std::memcpy(buf.data() + off + sizeof(SphereSourceProxyPOD), src_yptr, yield_bytes);
        }
      }
    }
  }

// Step 2: Single NBX byte exchange delivers proxy PODs and optional yield payloads together.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<std::uint8_t> recv_bytes;
    enzo::mpi::SparseExchangeNBXCollect<std::uint8_t>(
        peer_byte_sends, enzo::mpi::Tag::kSphereSourceNbx, MPI_COMM_WORLD, recv_bytes);
    std::size_t cursor = 0;
    std::vector<double> tmp_y(static_cast<std::size_t>(std::max(1, num_yield_ch)), 0.0);
    while (cursor + sizeof(SphereSourceProxyPOD) <= recv_bytes.size()) {
      SphereSourceProxyPOD rprx{};
      std::memcpy(&rprx, recv_bytes.data() + cursor, sizeof(SphereSourceProxyPOD));
      cursor += sizeof(SphereSourceProxyPOD);
      if (rprx.yield_offset >= 0 && yield_bytes > 0) {
        if (cursor + yield_bytes > recv_bytes.size()) {
          break;
        }
        std::memcpy(tmp_y.data(), recv_bytes.data() + cursor, yield_bytes);
        cursor += yield_bytes;
        append_local_proxy(rprx, tmp_y.data());
      } else {
        append_local_proxy(rprx, nullptr);
      }
    }
  }
#endif

  if (rank_proxies.empty() || max_pop < 0) {
    return SUCCESS;
  }

  // Canonical ascending-PINT sort across all local + NBX-received proxies.
  std::stable_sort(rank_proxies.begin(), rank_proxies.end(),
                   [](const SphereSourceProxyPOD &a, const SphereSourceProxyPOD &b) {
                     if (a.source_id != b.source_id) {
                       return a.source_id < b.source_id;
                     }
                     return a.mode < b.mode;
                   });

  // Rebind flat rank-local proxy_yields slab by per-proxy slot index (collision-free even when
  // multiple proxies share the same source_id).
  std::vector<double> rank_proxy_yields;
  if (num_yield_ch > 0 && unsorted_yield_slots > 0) {
    rank_proxy_yields.resize(
        static_cast<std::size_t>(unsorted_yield_slots) * static_cast<std::size_t>(num_yield_ch),
        0.0);
    int next_y_slot = 0;
    for (auto &prx : rank_proxies) {
      if (static_cast<DistributedSourceMode>(prx.mode) ==
              DistributedSourceMode::kIndividualStarFeedback &&
          prx.yield_offset >= 0 && prx.yield_offset < unsorted_yield_slots) {
        const double *src_y =
            unsorted_yield_slab.data() +
            static_cast<std::size_t>(prx.yield_offset) * static_cast<std::size_t>(num_yield_ch);
        double *dst_y = rank_proxy_yields.data() + static_cast<std::size_t>(next_y_slot) *
                                                       static_cast<std::size_t>(num_yield_ch);
        std::copy(src_y, src_y + num_yield_ch, dst_y);
        prx.yield_offset = next_y_slot * num_yield_ch;
        ++next_y_slot;
      } else {
        prx.yield_offset = -1;
      }
    }
    rank_proxy_yields.resize(static_cast<std::size_t>(next_y_slot) *
                             static_cast<std::size_t>(num_yield_ch));
  } else {
    for (auto &prx : rank_proxies) {
      prx.yield_offset = -1;
    }
  }

  int min_lvl = MAX_DEPTH_OF_HIERARCHY;
  int max_lvl = -1;
  for (const auto &p : rank_proxies) {
    min_lvl = std::min<int>(min_lvl, p.min_level);
    max_lvl = std::max<int>(max_lvl, p.max_level);
  }
  min_lvl = std::max(0, min_lvl);
  max_lvl = std::min(max_pop, max_lvl);

  const bool use_gpu = enzo::target::gpu_active() && (ndim == 3);

  // Execute 1 batched sub-brick kernel per AMR level across all touched local grids!
  for (int l = min_lvl; l <= max_lvl; ++l) {
    const auto &lvl_leaves = aabb.level_leaves(l);
    if (lvl_leaves.empty()) {
      continue;
    }

    // Map touched local leaf_idx -> list of proxy indices (already in ascending PINT order!).
    std::unordered_map<int, std::vector<std::int32_t>> leaf_to_proxies;
    for (std::size_t pi = 0; pi < rank_proxies.size(); ++pi) {
      const SphereSourceProxyPOD &prx = rank_proxies[pi];
      if (l < prx.min_level || l > prx.max_level) {
        continue;
      }
      const auto mode = static_cast<DistributedSourceMode>(prx.mode);
      const Coord reach = (mode == DistributedSourceMode::kSupernova ||
                           mode == DistributedSourceMode::kMbhThermal ||
                           mode == DistributedSourceMode::kStroemgren ||
                           mode == DistributedSourceMode::kThermalSpecific ||
                           mode == DistributedSourceMode::kThermalOverwrite)
                              ? (static_cast<Coord>(1.2) * static_cast<Coord>(prx.radius))
                              : static_cast<Coord>(prx.radius);
      aabb.query_overlapping_grids(l, prx.pos, reach, /*include_ghost_reach=*/true, leaves_buf);
      for (int li : leaves_buf) {
        const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
        if (lf.owner_proc != MyProcessorNumber || lf.grid_ptr == nullptr) {
          continue;
        }
        leaf_to_proxies[li].push_back(static_cast<std::int32_t>(pi));
      }
    }
    if (leaf_to_proxies.empty()) {
      continue;
    }

    std::vector<int> sorted_leaves;
    sorted_leaves.reserve(leaf_to_proxies.size());
    for (const auto &kv : leaf_to_proxies) {
      sorted_leaves.push_back(kv.first);
    }
    std::sort(sorted_leaves.begin(), sorted_leaves.end());

    std::vector<SourceGridDescriptorPOD> grid_descs;
    std::vector<std::int32_t> csr_indices;
    std::vector<SourceSubBrickTilePOD> tiles;
    grid_descs.reserve(sorted_leaves.size());
    tiles.reserve(sorted_leaves.size());
    std::int64_t total_brick_cells = 0;

    for (int li : sorted_leaves) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
      grid *g = lf.grid_ptr;
      const auto &plist = leaf_to_proxies[li];
      if (g == nullptr || plist.empty()) {
        continue;
      }

      // Compute tight intersected sub-brick across all proxies touching this grid.
      int b_lo[3] = {lf.dims[0], (ndim > 1) ? lf.dims[1] : 0, (ndim > 2) ? lf.dims[2] : 0};
      int b_hi[3] = {-1, (ndim > 1) ? -1 : 0, (ndim > 2) ? -1 : 0};
      std::vector<std::int32_t> valid_plist;
      valid_plist.reserve(plist.size());

      // Step 3: Intersect proxy reach boxes into one tight sub-brick tile per touched grid.
      for (std::int32_t pi : plist) {
        const SphereSourceProxyPOD &prx = rank_proxies[static_cast<std::size_t>(pi)];
        const auto mode = static_cast<DistributedSourceMode>(prx.mode);
        const Coord reach = (mode == DistributedSourceMode::kSupernova ||
                             mode == DistributedSourceMode::kMbhThermal ||
                             mode == DistributedSourceMode::kStroemgren ||
                             mode == DistributedSourceMode::kThermalSpecific ||
                             mode == DistributedSourceMode::kThermalOverwrite)
                                ? (static_cast<Coord>(1.2) * static_cast<Coord>(prx.radius))
                                : static_cast<Coord>(prx.radius);
        int plo[3] = {0, 0, 0};
        int phi[3] = {0, 0, 0};
        bool ok = true;
        for (int d = 0; d < ndim; ++d) {
          if (!compute_axis_cell_span(lf.left_edge[d], lf.dx[d], lf.start_index[d], lf.dims[d],
                                      prx.pos[d], reach, DomainLeftEdge[d], DomainRightEdge[d],
                                      dom_w[d], per[d] != 0U, plo[d], phi[d])) {
            ok = false;
            break;
          }
        }
        if (!ok) {
          continue;
        }
        valid_plist.push_back(pi);
        for (int d = 0; d < ndim; ++d) {
          b_lo[d] = std::min(b_lo[d], plo[d]);
          b_hi[d] = std::max(b_hi[d], phi[d]);
        }
      }
      if (valid_plist.empty()) {
        continue;
      }

      // Query grid units, EOS/species/colour indices, and forbid-refinement field slot.
      Real dens_u = static_cast<Real>(1.0);
      Real len_u = static_cast<Real>(1.0);
      Real temp_u = static_cast<Real>(1.0);
      Real time_u = static_cast<Real>(1.0);
      Real vel_u = static_cast<Real>(1.0);
      GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, g->ReturnTime());

      int dens_num = 0, ge_num = 0, vel1_num = 0, vel2_num = 0, vel3_num = 0, te_num = 0;
      int b1_num = -1, b2_num = -1, b3_num = -1;
      if (g->IdentifyPhysicalQuantities(dens_num, ge_num, vel1_num, vel2_num, vel3_num, te_num,
                                        b1_num, b2_num, b3_num) == FAIL) {
        ENZO_FAIL("ExecuteMultiGridSources: Error in IdentifyPhysicalQuantities.\n");
      }
      enzo::subgrid::SpeciesIndices sp;
      if (MultiSpecies) {
        if (g->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm, sp.h2i,
                                     sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
          ENZO_FAIL("ExecuteMultiGridSources: Error in IdentifySpeciesFields.\n");
        }
      } else {
        sp.de = sp.hi = sp.hii = sp.hei = sp.heii = sp.heiii = -1;
        sp.hm = sp.h2i = sp.h2ii = sp.di = sp.dii = sp.hdi = -1;
      }
      int sncol_num = -1, metal2_num = -1, metal_ia = -1, metal_ii = -1, mbh_col = -1, gal1 = -1,
          gal2 = -1;
      if (g->IdentifyColourFields(sncol_num, metal2_num, metal_ia, metal_ii, mbh_col, gal1, gal2) ==
          FAIL) {
        ENZO_FAIL("ExecuteMultiGridSources: Error in IdentifyColourFields.\n");
      }
      const int base_metal =
          enzo::subgrid::ResolveStarMetalField(metal2_num, sncol_num, NormalStar);
      // Fail loudly if any kColorField proxy targets a grid missing ForbiddenRefinement.
      const int color_forbid = g->FindBaryonFieldIndex(ForbiddenRefinement);
      for (std::int32_t pi : valid_plist) {
        if (static_cast<DistributedSourceMode>(rank_proxies[static_cast<std::size_t>(pi)].mode) ==
                DistributedSourceMode::kColorField &&
            color_forbid < 0) {
          ENZO_FAIL("Couldn't Find Color Field!");
        }
      }

      // Ensure contiguous baryon slab residency on the target space before capturing raw ptr.
      if (use_gpu) {
        g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      } else {
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        const int nbf_act = g->ReturnNumberOfBaryonFields();
        g->EnsureBaryonSlabCapacity(nbf_act, g->GetGridSize(), nbf_act);
      }

      SourceGridDescriptorPOD gd{};
      gd.baryon_slab = use_gpu ? g->GetDeviceBaryonSlab() : g->AccessBaryonField(0);
      gd.field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
      for (int d = 0; d < 3; ++d) {
        gd.grid_left[d] = lf.left_edge[d];
        gd.dx[d] = lf.dx[d];
        gd.dims[d] = lf.dims[d];
        gd.gs[d] = lf.start_index[d];
      }
      gd.proxy_begin = static_cast<std::int32_t>(csr_indices.size());
      csr_indices.insert(csr_indices.end(), valid_plist.begin(), valid_plist.end());
      gd.proxy_end = static_cast<std::int32_t>(csr_indices.size());

      // Cap feedback heating at T_max = 1e8 K (mu = 0.6) and copy flags into POD descriptor.
      constexpr Real kDefaultIonizedMu = static_cast<Real>(0.6);
      gd.max_ge = static_cast<Real>(1.0e8) /
                  (temp_u * (Gamma - static_cast<Real>(1.0)) * kDefaultIonizedMu);
      gd.fh = CoolData.HydrogenFractionByMass;
      gd.d_to_h = CoolData.DeuteriumToHydrogenRatio;
      gd.velocity_units = vel_u;
      gd.whalen_max_vel = static_cast<Real>(35.0);
      gd.tiny_val = static_cast<Real>(tiny_number);
      gd.dual_energy = DualEnergyFormalism;
      gd.is_zeus = enzo::eos::is_zeus_hydro() ? 1 : 0;
      gd.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
      gd.multi_species = MultiSpecies;
      gd.metallicity_field = (base_metal >= 0) ? 1 : 0;

      gd.f_dens = static_cast<std::int16_t>(dens_num);
      gd.f_te = static_cast<std::int16_t>(te_num);
      gd.f_ge = static_cast<std::int16_t>(ge_num);
      gd.f_vx = static_cast<std::int16_t>(vel1_num);
      gd.f_vy = static_cast<std::int16_t>((ndim > 1) ? vel2_num : -1);
      gd.f_vz = static_cast<std::int16_t>((ndim > 2) ? vel3_num : -1);
      gd.f_bx = static_cast<std::int16_t>(b1_num);
      gd.f_by = static_cast<std::int16_t>(b2_num);
      gd.f_bz = static_cast<std::int16_t>(b3_num);
      // Populate species, metal, legacy colour, passive mass-scalar, and yield field slots.
      gd.f_de = static_cast<std::int16_t>(sp.de);
      gd.f_hi = static_cast<std::int16_t>(sp.hi);
      gd.f_hii = static_cast<std::int16_t>(sp.hii);
      gd.f_hei = static_cast<std::int16_t>(sp.hei);
      gd.f_heii = static_cast<std::int16_t>(sp.heii);
      gd.f_heiii = static_cast<std::int16_t>(sp.heiii);
      gd.f_hm = static_cast<std::int16_t>(sp.hm);
      gd.f_h2i = static_cast<std::int16_t>(sp.h2i);
      gd.f_h2ii = static_cast<std::int16_t>(sp.h2ii);
      gd.f_di = static_cast<std::int16_t>(sp.di);
      gd.f_dii = static_cast<std::int16_t>(sp.dii);
      gd.f_hdi = static_cast<std::int16_t>(sp.hdi);
      gd.f_metal = static_cast<std::int16_t>(base_metal);
      gd.f_sn_colour = static_cast<std::int16_t>(sncol_num);
      gd.f_mbh_col = static_cast<std::int16_t>(mbh_col);
      gd.f_color_forbid = static_cast<std::int16_t>(color_forbid);
      const int legacy_cf[kNumColourChannels] = {sncol_num, metal2_num, metal_ia, metal_ii,
                                                 mbh_col,   gal1,       gal2};
      for (int lc = 0; lc < kNumColourChannels; ++lc) {
        gd.legacy_colour_fields[lc] = static_cast<std::int16_t>(legacy_cf[lc]);
      }
      int g_ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      const int g_nbf = g->ReturnNumberOfBaryonFields();
      g->ReturnFieldType(g_ftypes);
      int num_cf = 0;
      for (int f = 0; f < g_nbf; ++f) {
        const field_type ft = g_ftypes[f];
        if (enzo::chem::is_passive_mass_scalar(ft) &&
            !enzo::chem::is_primordial_species_density(ft)) {
          gd.color_fields[num_cf++] = static_cast<std::int16_t>(f);
        }
      }
      gd.num_color_fields = num_cf;
      gd.num_yield_fields = num_yield_ch;
      for (int yc = 0; yc < num_yield_ch; ++yc) {
        gd.yield_fields[yc] = static_cast<std::int16_t>(
            g->FindBaryonFieldIndex((*yield_channel_fields)[static_cast<std::size_t>(yc)]));
      }

      // Step 4: Append tile metadata and charge load-balance weight (brick_cells * proxies).
      const int gd_idx = static_cast<int>(grid_descs.size());
      grid_descs.push_back(gd);

      SourceSubBrickTilePOD tile{};
      tile.cell_offset = total_brick_cells;
      tile.grid_desc_idx = gd_idx;
      tile.i0 = b_lo[0];
      tile.j0 = (ndim > 1) ? b_lo[1] : 0;
      tile.k0 = (ndim > 2) ? b_lo[2] : 0;
      tile.nx = b_hi[0] - b_lo[0] + 1;
      tile.ny = (ndim > 1) ? (b_hi[1] - b_lo[1] + 1) : 1;
      tile.nz = (ndim > 2) ? (b_hi[2] - b_lo[2] + 1) : 1;
      const std::int64_t brick_cells = static_cast<std::int64_t>(tile.nx) *
                                       static_cast<std::int64_t>(tile.ny) *
                                       static_cast<std::int64_t>(tile.nz);
      total_brick_cells += brick_cells;
      g->AddLoadBalanceSubsphereCells(brick_cells *
                                      static_cast<std::int64_t>(gd.proxy_end - gd.proxy_begin));
      tiles.push_back(tile);
    }

    if (tiles.empty() || total_brick_cells <= 0) {
      continue;
    }

    // Step 5: Pack 5 arrays at 256B alignment into one staging upload and launch level kernel.
    if (use_gpu) {
      const std::size_t off_tiles = 0;
      const std::size_t bytes_tiles = tiles.size() * sizeof(SourceSubBrickTilePOD);
      const std::size_t off_grids = align256_bytes(off_tiles + bytes_tiles);
      const std::size_t bytes_grids = grid_descs.size() * sizeof(SourceGridDescriptorPOD);
      const std::size_t off_csr = align256_bytes(off_grids + bytes_grids);
      const std::size_t bytes_csr = csr_indices.size() * sizeof(std::int32_t);
      const std::size_t off_prx = align256_bytes(off_csr + bytes_csr);
      const std::size_t bytes_prx = rank_proxies.size() * sizeof(SphereSourceProxyPOD);
      const std::size_t off_yld = align256_bytes(off_prx + bytes_prx);
      const std::size_t bytes_yld =
          std::max<std::size_t>(rank_proxy_yields.size(), 1) * sizeof(double);
      const std::size_t total_stage = align256_bytes(off_yld + bytes_yld);

      enzo::device_pool::ScopedStagingBuffer stage(total_stage);
      char *h_base = reinterpret_cast<char *>(stage.host());
      std::memcpy(h_base + off_tiles, tiles.data(), bytes_tiles);
      std::memcpy(h_base + off_grids, grid_descs.data(), bytes_grids);
      std::memcpy(h_base + off_csr, csr_indices.data(), bytes_csr);
      std::memcpy(h_base + off_prx, rank_proxies.data(), bytes_prx);
      if (!rank_proxy_yields.empty()) {
        std::memcpy(h_base + off_yld, rank_proxy_yields.data(),
                    rank_proxy_yields.size() * sizeof(double));
      } else {
        *reinterpret_cast<double *>(h_base + off_yld) = 0.0;
      }
      stage.upload(total_stage);

      // Bind typed device pointers into the uploaded staging slab and launch 3D kernel.
      char *d_base = reinterpret_cast<char *>(stage.device());
      const auto *d_tiles = reinterpret_cast<const SourceSubBrickTilePOD *>(d_base + off_tiles);
      const auto *d_grids = reinterpret_cast<const SourceGridDescriptorPOD *>(d_base + off_grids);
      const auto *d_csr = reinterpret_cast<const std::int32_t *>(d_base + off_csr);
      const auto *d_prx = reinterpret_cast<const SphereSourceProxyPOD *>(d_base + off_prx);
      const auto *d_yld = reinterpret_cast<const double *>(d_base + off_yld);

      LaunchSourceSubBricksDevice(d_tiles, static_cast<int>(tiles.size()), d_grids, d_csr, d_prx,
                                  d_yld, total_brick_cells, ndim, dom_w[0], dom_w[1], dom_w[2],
                                  per[0], per[1], per[2], overlap_mode);
    } else {
      const double *h_yld = rank_proxy_yields.empty() ? nullptr : rank_proxy_yields.data();
      LaunchSourceSubBricksHost(tiles.data(), static_cast<int>(tiles.size()), grid_descs.data(),
                                csr_indices.data(), rank_proxies.data(), h_yld, total_brick_cells,
                                ndim, dom_w, per, overlap_mode);
    }
  }

  return SUCCESS;
}

// =====================================================================
// Protocol 3 Implementation: MergeClusteredCandidates
// =====================================================================

namespace {

struct SpatialCellKey {
  std::int32_t ix = 0;
  std::int32_t iy = 0;
  std::int32_t iz = 0;

  bool operator==(const SpatialCellKey &o) const noexcept {
    return ix == o.ix && iy == o.iy && iz == o.iz;
  }
};

struct SpatialCellKeyHash {
  std::size_t operator()(const SpatialCellKey &k) const noexcept {
    std::uint64_t h = static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.ix)) * 73856093ULL;
    h ^= static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.iy)) * 19349663ULL;
    h ^= static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.iz)) * 83492791ULL;
    return static_cast<std::size_t>(h);
  }
};

struct CrossRankEdgeWirePOD {
  PINT id_a;
  PINT id_b;
  MergeCandidatePOD cand_a;
  MergeCandidatePOD cand_b;
};

// Returns squared separation between candidates `a` and `b` in code coordinates, applying
// minimum-image wrapping across `dom_w` when `allow_periodic` and axis `d` is periodic.
double candidate_sep2(const MergeCandidatePOD &a, const MergeCandidatePOD &b, int ndim,
                      const Coord dom_w[3], const bool per[3], bool allow_periodic) noexcept {
  double r2 = 0.0;
  for (int d = 0; d < ndim; ++d) {
    Coord dr = std::fabs(a.pos[d] - b.pos[d]);
    if (allow_periodic && per[d] && dom_w[d] - dr < dr) {
      dr = dom_w[d] - dr;
    }
    const double dd = static_cast<double>(dr);
    r2 += dd * dd;
  }
  return r2;
}

// Returns squared relative velocity magnitude |v_a - v_b|^2 across `ndim` axes (code units).
double candidate_rel_vel2(const MergeCandidatePOD &a, const MergeCandidatePOD &b,
                          int ndim) noexcept {
  double v2 = 0.0;
  for (int d = 0; d < ndim; ++d) {
    const double dv = static_cast<double>(a.vel[d] - b.vel[d]);
    v2 += dv * dv;
  }
  return v2;
}

// Shifts coordinate `x` by +/- dom_w into the periodic image closest to `anchor` for
// minimum-image center-of-mass averaging.
Coord unwrap_near_anchor(Coord x, Coord anchor, Coord dom_w, bool periodic) noexcept {
  if (!periodic) {
    return x;
  }
  const Coord diff = x - anchor;
  if (diff > static_cast<Coord>(0.5) * dom_w) {
    return x - dom_w;
  }
  if (diff < static_cast<Coord>(-0.5) * dom_w) {
    return x + dom_w;
  }
  return x;
}

// Wraps coordinate `x` back into [dom_l, dom_r) by one shift of `dom_w` when `periodic`.
Coord wrap_into_domain(Coord x, Coord dom_l, Coord dom_r, Coord dom_w, bool periodic) noexcept {
  if (!periodic) {
    return x;
  }
  if (x < dom_l) {
    return x + dom_w;
  }
  if (x >= dom_r) {
    return x - dom_w;
  }
  return x;
}

}  // namespace

// Protocol 3 distributed star/sink/MBH clustering and merging engine. Performs a 1-hop NBX
// spatial halo exchange, evaluates pairwise merge rules on a uniform spatial hash grid with
// union-find, closes rare multi-hop cross-rank chains, and emits loser IDs alongside
// owner-computed merged survivor updates.
//
// Merge rule modes and conservation invariants:
//   - kPop3BinarySuppression: deletes unborn candidates within max(r_i, r_j) of a born
//     protostar (or lower-ID unborn peer).
//   - kSinkSmallToBigAndFof: attaches small sinks (m <= m_thresh) to nearest big sink on
//     home_rank, syncs attachments globally, then runs FOF among remaining small sinks.
//     Winner is max-mass (tie-broken by minimum PINT id); `metallicity` sums sink metal mass.
//   - kUnbornSameType / kGeneralFof / kMbhBoundPair: symmetric FOF by radius and same type,
//     adding gravitational binding test v_rel^2 < grav_vcirc_prefactor * (m_i + m_j) / dist.
//   Survivor COM position (unwrapped near winner then wrapped), velocity, specific angular
//   momentum, metallicity, and summed accretion counters accumulate in ascending PINT order.
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Build hierarchy index and establish global_max_r via MPI_Allreduce(MAX).
//   Step 2: Exchange 1-hop halo, sort/dedup by PINT id, and populate spatial hash grid.
//   Step 3: Apply suppression or pairwise union-find rules (recording cross-rank edges).
//   Step 4: Gather cross-rank edges globally for transitive multi-hop component closure.
//   Step 5: Select winners, emit local losers, and compute conserved COM survivor updates.
//
// MPI / determinism invariants:
//   Never early-returns on rank-local n_pool <= 1 once global_n > 1 so downstream collectives
//   match across all ranks; union-find roots always pick minimum 64-bit PINT id.
int MergeClusteredCandidates(LevelHierarchyEntry *LevelArray[],
                             const std::vector<MergeCandidatePOD> &local_candidates,
                             const MergeRuleParams &params,
                             std::vector<MergedSurvivorUpdate> &local_survivor_updates_out,
                             std::vector<MergedLoserOutcome> &local_losers_out) {
  local_survivor_updates_out.clear();
  local_losers_out.clear();

  int local_n = static_cast<int>(local_candidates.size());
  int global_n = local_n;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_n, &global_n, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (global_n <= 1) {
    return SUCCESS;
  }

  // Step 1: Build hierarchy index and establish global_max_r via collective MAX reduction.
  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, params.min_level),
                    std::min(MAX_DEPTH_OF_HIERARCHY - 1, params.max_level));
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);

  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = params.periodic_wrap && IsDomainPeriodicAxis(d);
    }
  }

  Real local_max_r = params.base_merge_radius;
  for (const auto &c : local_candidates) {
    local_max_r = std::max(local_max_r, c.search_radius);
  }
  Real global_max_r = local_max_r;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_max_r, &global_max_r, 1, enzo::mpi_type<Real>(), MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (!(global_max_r > static_cast<Real>(0))) {
    return SUCCESS;
  }

  // 1-Hop SparseExchangeNBX boundary halo exchange for candidates within global_max_r of remote
  // ranks' grids.
  std::vector<MergeCandidatePOD> pool = local_candidates;
  for (auto &c : pool) {
    c.home_rank = MyProcessorNumber;
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::map<int, std::vector<MergeCandidatePOD>> halo_sends;
    std::vector<int> remote_ranks;
    const int max_pop = std::max(0, aabb.max_populated_level());
    const int ql0 = std::max(0, params.min_level);
    const int ql1 = std::min(max_pop, params.max_level);
    for (const auto &c : pool) {
      aabb.query_remote_ranks_in_ball(ql0, ql1, c.pos, static_cast<Coord>(global_max_r),
                                      /*include_ghost_reach=*/false, remote_ranks);
      for (int dst : remote_ranks) {
        halo_sends[dst].push_back(c);
      }
    }
    enzo::mpi::SparseExchangeNBXCollect<MergeCandidatePOD>(
        halo_sends, enzo::mpi::Tag::kStarMergeHaloNbx, MPI_COMM_WORLD, pool);
  }
#endif

  // Deduplicate & sort pool by ascending PINT id so every evaluation is 100% deterministic.
  std::sort(pool.begin(), pool.end(),
            [](const MergeCandidatePOD &a, const MergeCandidatePOD &b) { return a.id < b.id; });
  pool.erase(std::unique(pool.begin(), pool.end(),
                         [](const MergeCandidatePOD &a, const MergeCandidatePOD &b) {
                           return a.id == b.id;
                         }),
             pool.end());

  const int n_pool = static_cast<int>(pool.size());

  // Build spatial hash grid with cell width h = global_max_r (do NOT early-return on rank-local
  // n_pool <= 1 because downstream cross-rank edge reductions are MPI_COMM_WORLD collectives).
  const double h_cell = static_cast<double>(global_max_r);
  int nbins_axis[3] = {0, 0, 0};
  for (int d = 0; d < ndim; ++d) {
    if (per[d]) {
      const double raw_nb = std::floor(static_cast<double>(dom_w[d]) / h_cell);
      nbins_axis[d] = (raw_nb >= 3.0) ? static_cast<int>(raw_nb) : 1;
    }
  }

  // Step 2: Hash candidates into h = global_max_r cells (1 bin if periodic box < 3 * h).
  auto cell_key_for = [&](const Coord pos[3]) noexcept -> SpatialCellKey {
    SpatialCellKey key{};
    std::int32_t coords[3] = {0, 0, 0};
    for (int d = 0; d < ndim; ++d) {
      if (per[d] && nbins_axis[d] > 0) {
        if (nbins_axis[d] == 1) {
          coords[d] = 0;
        } else {
          const double bw = static_cast<double>(dom_w[d]) / static_cast<double>(nbins_axis[d]);
          int b =
              static_cast<int>(std::floor(static_cast<double>(pos[d] - DomainLeftEdge[d]) / bw));
          b %= nbins_axis[d];
          if (b < 0)
            b += nbins_axis[d];
          coords[d] = b;
        }
      } else {
        coords[d] = static_cast<std::int32_t>(
            std::floor(static_cast<double>(pos[d] - DomainLeftEdge[d]) / h_cell));
      }
    }
    key.ix = coords[0];
    key.iy = coords[1];
    key.iz = coords[2];
    return key;
  };

  std::unordered_map<SpatialCellKey, std::vector<int>, SpatialCellKeyHash> grid_hash;
  grid_hash.reserve(static_cast<std::size_t>(n_pool * 2));
  for (int i = 0; i < n_pool; ++i) {
    grid_hash[cell_key_for(pool[static_cast<std::size_t>(i)].pos)].push_back(i);
  }

  // Visit 3^ndim neighbor stencil (radius 0 on 1-bin periodic axes), skipping self index.
  auto for_each_neighbor_idx = [&](int i, auto &&visitor) {
    const SpatialCellKey ck = cell_key_for(pool[static_cast<std::size_t>(i)].pos);
    const int dmax_y = (ndim > 1) ? 1 : 0;
    const int dmax_z = (ndim > 2) ? 1 : 0;
    const int rx = (per[0] && nbins_axis[0] == 1) ? 0 : 1;
    const int ry = (ndim > 1 && per[1] && nbins_axis[1] == 1) ? 0 : dmax_y;
    const int rz = (ndim > 2 && per[2] && nbins_axis[2] == 1) ? 0 : dmax_z;

    for (int dz = -rz; dz <= rz; ++dz) {
      int nz = ck.iz + dz;
      if (ndim > 2 && per[2] && nbins_axis[2] > 1) {
        nz %= nbins_axis[2];
        if (nz < 0)
          nz += nbins_axis[2];
      }
      for (int dy = -ry; dy <= ry; ++dy) {
        int ny = ck.iy + dy;
        if (ndim > 1 && per[1] && nbins_axis[1] > 1) {
          ny %= nbins_axis[1];
          if (ny < 0)
            ny += nbins_axis[1];
        }
        // Wrap neighbor bin indices modulo nbins_axis on multi-bin periodic axes.
        for (int dx = -rx; dx <= rx; ++dx) {
          int nx = ck.ix + dx;
          if (per[0] && nbins_axis[0] > 1) {
            nx %= nbins_axis[0];
            if (nx < 0)
              nx += nbins_axis[0];
          }
          const auto it = grid_hash.find(SpatialCellKey{nx, ny, nz});
          if (it != grid_hash.end()) {
            for (int j : it->second) {
              if (j != i) {
                visitor(j);
              }
            }
          }
        }
      }
    }
  };

  // Mode B: Pop III binary protostar suppression (deletes unborn candidate near protostar).
  if (params.kind == MergeRuleKind::kPop3BinarySuppression) {
    std::vector<PINT> suppressed_into(static_cast<std::size_t>(n_pool), -1);
    for (int i = 0; i < n_pool; ++i) {
      const auto &ci = pool[static_cast<std::size_t>(i)];
      if (ci.is_unborn == 0U || ci.home_rank != MyProcessorNumber) {
        continue;
      }
      PINT best_suppressor = -1;
      for_each_neighbor_idx(i, [&](int j) {
        const auto &cj = pool[static_cast<std::size_t>(j)];
        const double rm = static_cast<double>(std::max(ci.search_radius, cj.search_radius));
        const double d2 = candidate_sep2(ci, cj, ndim, dom_w, per, params.periodic_wrap);
        if (d2 < rm * rm) {
          // Born ramping protostar suppresses unborn candidate; if both unborn (asymmetric AMR
          // cell widths), lower PINT survives and suppresses higher PINT.
          if (cj.is_unborn == 0U || cj.id < ci.id) {
            if (best_suppressor < 0 || cj.id < best_suppressor) {
              best_suppressor = cj.id;
            }
          }
        }
      });
      if (best_suppressor >= 0) {
        suppressed_into[static_cast<std::size_t>(i)] = best_suppressor;
      }
    }
    for (int i = 0; i < n_pool; ++i) {
      if (suppressed_into[static_cast<std::size_t>(i)] >= 0) {
        local_losers_out.push_back(MergedLoserOutcome{
            pool[static_cast<std::size_t>(i)].id, suppressed_into[static_cast<std::size_t>(i)]});
      }
    }
    return SUCCESS;
  }

  // Step 3: Modes A, C, D use connected-component Union-Find (plus multi-hop cross-rank
  // chain closure below if any cross-rank edge triggers).
  std::vector<int> uf_parent(static_cast<std::size_t>(n_pool));
  for (int i = 0; i < n_pool; ++i) {
    uf_parent[static_cast<std::size_t>(i)] = i;
  }
  auto uf_find = [&](int x) noexcept -> int {
    int r = x;
    while (uf_parent[static_cast<std::size_t>(r)] != r) {
      r = uf_parent[static_cast<std::size_t>(r)];
    }
    while (x != r) {
      const int nxt = uf_parent[static_cast<std::size_t>(x)];
      uf_parent[static_cast<std::size_t>(x)] = r;
      x = nxt;
    }
    return r;
  };
  auto uf_union = [&](int a, int b) noexcept -> bool {
    const int ra = uf_find(a);
    const int rb = uf_find(b);
    if (ra == rb) {
      return false;
    }
    // Root is always the candidate with the smaller 64-bit PINT id (even after cross-rank closure
    // appends remote nodes to `pool`).
    if (pool[static_cast<std::size_t>(ra)].id < pool[static_cast<std::size_t>(rb)].id) {
      uf_parent[static_cast<std::size_t>(rb)] = ra;
    } else {
      uf_parent[static_cast<std::size_t>(ra)] = rb;
    }
    return true;
  };

  std::vector<CrossRankEdgeWirePOD> cross_rank_edges;

  if (params.kind == MergeRuleKind::kSinkSmallToBigAndFof) {
    const Real m_thresh = params.sink_merge_mass_threshold;
    const double r2_max = static_cast<double>(params.base_merge_radius) *
                          static_cast<double>(params.base_merge_radius);
    std::vector<std::uint8_t> attached_to_big(static_cast<std::size_t>(n_pool), 0U);

    struct SinkAttachWirePOD {
      PINT small_id;
      PINT big_id;
      MergeCandidatePOD small_cand;
      MergeCandidatePOD big_cand;
    };
    std::vector<SinkAttachWirePOD> local_attachments;

    // Step 1: Attach each small sink (mass <= m_thresh) to its nearest big sink (> m_thresh)
    // evaluated strictly on ci.home_rank == MyProcessorNumber, which holds ci's complete R-ball
    // neighborhood across all MPI ranks (guaranteeing 1P == 2P == 4P nearest-big-sink parity).
    for (int i = 0; i < n_pool; ++i) {
      const auto &ci = pool[static_cast<std::size_t>(i)];
      if (ci.home_rank != MyProcessorNumber || ci.mass > m_thresh) {
        continue;
      }
      double best_d2 = r2_max;
      int best_j = -1;
      for_each_neighbor_idx(i, [&](int j) {
        const auto &cj = pool[static_cast<std::size_t>(j)];
        if (cj.type != ci.type || cj.mass <= m_thresh) {
          return;
        }
        const double d2 = candidate_sep2(ci, cj, ndim, dom_w, per, params.periodic_wrap);
        if (d2 < best_d2 || (d2 == best_d2 && best_j >= 0 && cj.id < pool[best_j].id)) {
          best_d2 = d2;
          best_j = j;
        }
      });
      if (best_j >= 0) {
        attached_to_big[static_cast<std::size_t>(i)] = 1U;
        uf_union(i, best_j);
        local_attachments.push_back(SinkAttachWirePOD{ci.id,
                                                      pool[static_cast<std::size_t>(best_j)].id, ci,
                                                      pool[static_cast<std::size_t>(best_j)]});
      }
    }

    // Synchronize attached_to_big[] and cross-rank small->big edges across all ranks so halo
    // copies of attached small sinks are excluded from Step 2 FOF on every rank.
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      int loc_att = static_cast<int>(local_attachments.size());
      int glb_att = loc_att;
      MPI_Allreduce(&loc_att, &glb_att, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      if (glb_att > 0) {
        std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
        MPI_Allgather(&loc_att, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
        std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
        for (int r = 1; r < NumberOfProcessors; ++r) {
          displs[static_cast<std::size_t>(r)] =
              displs[static_cast<std::size_t>(r - 1)] + counts[static_cast<std::size_t>(r - 1)];
        }
        std::vector<SinkAttachWirePOD> all_attachments(static_cast<std::size_t>(glb_att));
        const MPI_Datatype mpi_att = enzo::mpi::contiguous_type<SinkAttachWirePOD>();
        MPI_Allgatherv(loc_att > 0 ? local_attachments.data() : nullptr, loc_att, mpi_att,
                       all_attachments.data(), counts.data(), displs.data(), mpi_att,
                       MPI_COMM_WORLD);
        auto find_pool_idx = [&](PINT target_id) noexcept -> int {
          auto it = std::lower_bound(
              pool.begin(), pool.end(), target_id,
              [](const MergeCandidatePOD &c, PINT val) noexcept { return c.id < val; });
          if (it != pool.end() && it->id == target_id) {
            return static_cast<int>(it - pool.begin());
          }
          return -1;
        };
        // Mark attached small sinks globally and record cross-rank edges for chain closure.
        for (const auto &att : all_attachments) {
          const int sidx = find_pool_idx(att.small_id);
          if (sidx >= 0) {
            attached_to_big[static_cast<std::size_t>(sidx)] = 1U;
            const int bidx = find_pool_idx(att.big_id);
            if (bidx >= 0) {
              uf_union(sidx, bidx);
            }
          }
          if (att.small_cand.home_rank == MyProcessorNumber &&
              att.small_cand.home_rank != att.big_cand.home_rank) {
            cross_rank_edges.push_back(
                CrossRankEdgeWirePOD{att.small_id, att.big_id, att.small_cand, att.big_cand});
          }
        }
      }
    }
#endif

    // Step 2: FOF over remaining unattached small sinks (mass <= m_thresh) within base_merge_radius.
    for (int i = 0; i < n_pool; ++i) {
      const auto &ci = pool[static_cast<std::size_t>(i)];
      if (ci.mass > m_thresh || attached_to_big[static_cast<std::size_t>(i)] != 0U) {
        continue;
      }
      for_each_neighbor_idx(i, [&](int j) {
        if (j <= i) {
          return;
        }
        const auto &cj = pool[static_cast<std::size_t>(j)];
        if (cj.type != ci.type || cj.mass > m_thresh ||
            attached_to_big[static_cast<std::size_t>(j)] != 0U) {
          return;
        }
        const double d2 = candidate_sep2(ci, cj, ndim, dom_w, per, params.periodic_wrap);
        if (d2 <= r2_max) {
          uf_union(i, j);
          if (ci.home_rank != cj.home_rank) {
            cross_rank_edges.push_back(CrossRankEdgeWirePOD{ci.id, cj.id, ci, cj});
          }
        }
      });
    }
  } else {
    // UnbornSameType or MbhBoundPair
    for (int i = 0; i < n_pool; ++i) {
      const auto &ci = pool[static_cast<std::size_t>(i)];
      for_each_neighbor_idx(i, [&](int j) {
        if (j <= i) {
          return;
        }
        const auto &cj = pool[static_cast<std::size_t>(j)];
        if (ci.type != cj.type) {
          return;
        }
        if (params.kind == MergeRuleKind::kUnbornSameType) {
          if (ci.type >= 0) {
            return;
          }
          const double rm = static_cast<double>(std::max(ci.search_radius, cj.search_radius));
          const double d2 = candidate_sep2(ci, cj, ndim, dom_w, per, params.periodic_wrap);
          if (d2 <= rm * rm) {
            uf_union(i, j);
            if (ci.home_rank != cj.home_rank) {
              cross_rank_edges.push_back(CrossRankEdgeWirePOD{ci.id, cj.id, ci, cj});
            }
          }
          // General FOF and gravitationally bound MBH pair criterion (v_rel^2 < v_circ^2).
        } else if (params.kind == MergeRuleKind::kGeneralFof) {
          const double r2_max = static_cast<double>(params.base_merge_radius) *
                                static_cast<double>(params.base_merge_radius);
          const double d2 = candidate_sep2(ci, cj, ndim, dom_w, per, params.periodic_wrap);
          if (d2 <= r2_max) {
            uf_union(i, j);
            if (ci.home_rank != cj.home_rank) {
              cross_rank_edges.push_back(CrossRankEdgeWirePOD{ci.id, cj.id, ci, cj});
            }
          }
        } else if (params.kind == MergeRuleKind::kMbhBoundPair) {
          const double r2_max = static_cast<double>(params.base_merge_radius) *
                                static_cast<double>(params.base_merge_radius);
          const double d2 = candidate_sep2(ci, cj, ndim, dom_w, per, params.periodic_wrap);
          if (d2 < r2_max && d2 > 0.0) {
            const double dist = std::sqrt(d2);
            const double vcirc2 = params.grav_vcirc_prefactor *
                                  (static_cast<double>(ci.mass) + static_cast<double>(cj.mass)) /
                                  dist;
            const double rv2 = candidate_rel_vel2(ci, cj, ndim);
            if (rv2 < vcirc2) {
              uf_union(i, j);
              if (ci.home_rank != cj.home_rank) {
                cross_rank_edges.push_back(CrossRankEdgeWirePOD{ci.id, cj.id, ci, cj});
              }
            }
          }
        }
      });
    }
  }

#ifdef USE_MPI
  // If any cross-rank edge fired anywhere (rare <1% seam merges), ensure transitive multi-hop
  // component closure across participating ranks.
  if (NumberOfProcessors > 1) {
    int loc_xedge = static_cast<int>(cross_rank_edges.size());
    int glb_xedge = loc_xedge;
    MPI_Allreduce(&loc_xedge, &glb_xedge, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (glb_xedge > 0) {
      // Also attach any local component members connected to cross-rank endpoints.
      std::unordered_map<int, int> xroot_flags;
      std::unordered_map<PINT, int> id_to_pool;
      id_to_pool.reserve(pool.size() * 2);
      for (int i = 0; i < n_pool; ++i) {
        id_to_pool[pool[static_cast<std::size_t>(i)].id] = i;
      }
      for (const auto &e : cross_rank_edges) {
        const auto ita = id_to_pool.find(e.id_a);
        if (ita != id_to_pool.end()) {
          xroot_flags[uf_find(ita->second)] = 1;
        }
        const auto itb = id_to_pool.find(e.id_b);
        if (itb != id_to_pool.end()) {
          xroot_flags[uf_find(itb->second)] = 1;
        }
      }
      for (int i = 0; i < n_pool; ++i) {
        const int r = uf_find(i);
        if (r != i && xroot_flags.find(r) != xroot_flags.end()) {
          cross_rank_edges.push_back(CrossRankEdgeWirePOD{
              pool[static_cast<std::size_t>(r)].id, pool[static_cast<std::size_t>(i)].id,
              pool[static_cast<std::size_t>(r)], pool[static_cast<std::size_t>(i)]});
        }
      }
      // Step 4: Gather cross-rank edges globally and expand pool/UF for transitive closure.
      loc_xedge = static_cast<int>(cross_rank_edges.size());
      std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
      MPI_Allgather(&loc_xedge, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
      int tot_edges = 0;
      std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
      for (int r = 0; r < NumberOfProcessors; ++r) {
        displs[static_cast<std::size_t>(r)] = tot_edges;
        tot_edges += counts[static_cast<std::size_t>(r)];
      }
      std::vector<CrossRankEdgeWirePOD> all_xedges(static_cast<std::size_t>(tot_edges));
      const MPI_Datatype dt = enzo::mpi::contiguous_type<CrossRankEdgeWirePOD>();
      MPI_Allgatherv(loc_xedge > 0 ? cross_rank_edges.data() : nullptr, loc_xedge, dt,
                     all_xedges.data(), counts.data(), displs.data(), dt, MPI_COMM_WORLD);
      for (const auto &e : all_xedges) {
        if (id_to_pool.find(e.id_a) == id_to_pool.end()) {
          const int idx = static_cast<int>(pool.size());
          pool.push_back(e.cand_a);
          uf_parent.push_back(idx);
          id_to_pool[e.id_a] = idx;
        }
        if (id_to_pool.find(e.id_b) == id_to_pool.end()) {
          const int idx = static_cast<int>(pool.size());
          pool.push_back(e.cand_b);
          uf_parent.push_back(idx);
          id_to_pool[e.id_b] = idx;
        }
        uf_union(id_to_pool[e.id_a], id_to_pool[e.id_b]);
      }
    }
  }
#endif

  // Group multi-member components.
  const int final_n = static_cast<int>(pool.size());
  std::unordered_map<int, std::vector<int>> comps;
  for (int i = 0; i < final_n; ++i) {
    comps[uf_find(i)].push_back(i);
  }

  for (auto &kv : comps) {
    auto &members = kv.second;
    if (members.size() <= 1) {
      continue;
    }
    std::sort(members.begin(), members.end(), [&](int a, int b) {
      return pool[static_cast<std::size_t>(a)].id < pool[static_cast<std::size_t>(b)].id;
    });

    // Winner selection:
    // - kSinkSmallToBigAndFof: maximum mass (tie-broken by minimum PINT id), matching MergeToNewList
    // - All other rules: minimum PINT id
    int winner_pool_idx = members[0];
    if (params.kind == MergeRuleKind::kSinkSmallToBigAndFof) {
      for (int mi : members) {
        if (pool[static_cast<std::size_t>(mi)].mass >
            pool[static_cast<std::size_t>(winner_pool_idx)].mass) {
          winner_pool_idx = mi;
        }
      }
    }
    const MergeCandidatePOD &winner_cand = pool[static_cast<std::size_t>(winner_pool_idx)];
    const PINT winner_id = winner_cand.id;

    // Emit local losers.
    for (int mi : members) {
      if (mi == winner_pool_idx) {
        continue;
      }
      const auto &loser = pool[static_cast<std::size_t>(mi)];
      if (loser.home_rank == MyProcessorNumber) {
        local_losers_out.push_back(MergedLoserOutcome{loser.id, winner_id});
      }
    }

    // If winner is owned by this rank, compute conserved COM state in canonical PINT order.
    if (winner_cand.home_rank == MyProcessorNumber) {
      double m_tot = 0.0;
      double com_pos[3] = {0.0, 0.0, 0.0};
      double com_vel[3] = {0.0, 0.0, 0.0};
      double com_z = 0.0;
      double sum_sink_dm = 0.0;
      double com_angmom[3] = {0.0, 0.0, 0.0};
      double sum_delta_m = 0.0;
      double sum_last_mdot = 0.0;
      double sum_not_ej = 0.0;
      double n_cnt = 0.0;
      double avg_pos[3] = {0.0, 0.0, 0.0};
      double avg_vel[3] = {0.0, 0.0, 0.0};

      // Step 5: Accumulate mass-weighted COM state in ascending PINT id with unwrapping.
      for (int mi : members) {
        const auto &m = pool[static_cast<std::size_t>(mi)];
        const double w = static_cast<double>(m.mass);
        m_tot += w;
        n_cnt += 1.0;
        for (int d = 0; d < 3; ++d) {
          const Coord up = (d < ndim)
                               ? unwrap_near_anchor(m.pos[d], winner_cand.pos[d], dom_w[d], per[d])
                               : m.pos[d];
          com_pos[d] += w * static_cast<double>(up);
          avg_pos[d] += static_cast<double>(up);
          com_vel[d] += w * static_cast<double>(m.vel[d]);
          avg_vel[d] += static_cast<double>(m.vel[d]);
          com_angmom[d] += w * static_cast<double>(m.accreted_angmom[d]);
        }
        com_z += w * static_cast<double>(m.metallicity);
        sum_sink_dm += static_cast<double>(m.metallicity);
        sum_delta_m += static_cast<double>(m.delta_mass);
        sum_last_mdot += static_cast<double>(m.last_accretion_rate);
        sum_not_ej += static_cast<double>(m.not_ejected_mass);
      }

      // Wrap COM position into domain and assign summed sink metal mass vs. COM metallicity.
      MergedSurvivorUpdate upd{};
      upd.winner_id = winner_id;
      upd.mass = static_cast<Real>(m_tot);
      for (int d = 0; d < 3; ++d) {
        const Coord raw_p = (m_tot > 0.0) ? static_cast<Coord>(com_pos[d] / m_tot)
                                          : static_cast<Coord>(avg_pos[d] / n_cnt);
        upd.pos[d] = (d < ndim) ? wrap_into_domain(raw_p, DomainLeftEdge[d], DomainRightEdge[d],
                                                   dom_w[d], per[d])
                                : raw_p;
        upd.vel[d] = (m_tot > 0.0) ? static_cast<Real>(com_vel[d] / m_tot)
                                   : static_cast<Real>(avg_vel[d] / n_cnt);
        upd.accreted_angmom[d] =
            (m_tot > 0.0) ? static_cast<Real>(com_angmom[d] / m_tot) : static_cast<Real>(0);
      }
      if (params.kind == MergeRuleKind::kSinkSmallToBigAndFof) {
        upd.metallicity = static_cast<Real>(sum_sink_dm);
      } else {
        upd.metallicity =
            (m_tot > 0.0) ? static_cast<Real>(com_z / m_tot) : winner_cand.metallicity;
      }
      upd.delta_mass = static_cast<Real>(sum_delta_m);
      upd.last_accretion_rate = static_cast<Real>(sum_last_mdot);
      upd.not_ejected_mass = static_cast<Real>(sum_not_ej);
      local_survivor_updates_out.push_back(upd);
    }
  }

  return SUCCESS;
}

namespace {

struct AccretionQueryWirePOD {
  PINT sink_id;
  Coord pos[3];
  Real vel[3];
  Real radius;
  Real kernel_radius;
  std::int32_t level;
  std::int32_t home_rank;
  std::int32_t request_slot;
  std::int32_t pad32;
};

struct AccretionReplyWirePOD {
  std::int32_t request_slot;
  std::int32_t src_rank;
  std::int32_t global_grid_id;
  std::int32_t pad32;
  AccretionSphereStats stats;
};

}  // namespace

// Single-level distributed accretion-sphere diagnostic engine for active sink particles.
// Exchanges sphere queries via sparse NBX, accumulates diagnostics on owning grids using
// read-only host baryon fields, and returns summed stats to each query's `home_rank`.
//
// Physics and discretizations (code units):
//   - Gaussian weights `exp(-r^2 / rk^2)` over r < R for density and temperature means.
//   - Gauss-law inflow rate `-sum(div(rho * (v - v_sink)) * dV)` using staggered face
//     velocities for Zeus_Hydro and centered finite differences otherwise (requires 1 ghost
//     zone around active cells).
//   - Surface inflow proxy sums `rho * r^2 * v_rad` for `v_rad < 0` in 0.9 * R < r < R.
//   - 3D vorticity vector sums centered-difference curl(v) in 0.98 * R < r < R.
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Package single-level sphere queries and deduplicate remote owner ranks.
//   Step 2: Ensure host baryon residency and compute scratch temperature field per grid.
//   Step 3: Clamp each query's periodic sphere box to active indices [start, end].
//   Step 4: Accumulate Gaussian stats, divergence inflow, surface inflow, and vorticity.
//   Step 5: Gather non-empty replies via NBX and sum in sorted deterministic order.
//
// MPI / residency invariants:
//   Host-only read-only baryon access; temporary temperature arrays use ScratchScope. Replies
//   sort by (request_slot, src_rank, global_grid_id) for rank-invariant summation.
int GatherMultiGridAccretionSpheres(LevelHierarchyEntry *LevelArray[], int level,
                                    const std::vector<AccretionSphereQuery> &local_queries,
                                    std::vector<AccretionSphereStats> &local_stats_out) {
  local_stats_out.assign(local_queries.size(), AccretionSphereStats{});
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return SUCCESS;
  }

  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, level, level);
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);

  Coord dom_w[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per[3] = {false, false, false};
  for (int d = 0; d < 3; ++d) {
    if (d < ndim) {
      dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
      per[d] = IsDomainPeriodicAxis(d);
    }
  }

  std::vector<AccretionQueryWirePOD> eval_queries;
  eval_queries.reserve(local_queries.size() + 8);
  std::map<int, std::vector<AccretionQueryWirePOD>> peer_sends;
  std::vector<int> leaves_buf;
  std::vector<int> remote_ranks;
  const auto &lvl_leaves = aabb.level_leaves(level);

  // Step 1: Package single-level sphere queries and deduplicate remote owner ranks.
  for (std::size_t idx = 0; idx < local_queries.size(); ++idx) {
    const auto &q = local_queries[idx];
    if (q.radius <= static_cast<Real>(0) || lvl_leaves.empty()) {
      continue;
    }
    AccretionQueryWirePOD wire{};
    wire.sink_id = q.sink_id;
    for (int d = 0; d < 3; ++d) {
      wire.pos[d] = q.pos[d];
      wire.vel[d] = q.vel[d];
    }
    wire.radius = q.radius;
    wire.kernel_radius = q.kernel_radius;
    wire.level = level;
    wire.home_rank = MyProcessorNumber;
    wire.request_slot = static_cast<std::int32_t>(idx);

    aabb.query_overlapping_grids(level, wire.pos, static_cast<Coord>(wire.radius),
                                 /*include_ghost_reach=*/false, leaves_buf);
    bool hits_local = false;
    remote_ranks.clear();
    for (int li : leaves_buf) {
      const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
      if (owner == MyProcessorNumber) {
        hits_local = true;
      } else if (owner >= 0 && owner < NumberOfProcessors) {
        remote_ranks.push_back(owner);
      }
    }
    if (hits_local) {
      eval_queries.push_back(wire);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      for (int dst : remote_ranks) {
        peer_sends[dst].push_back(wire);
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<AccretionQueryWirePOD>(
        peer_sends, enzo::mpi::Tag::kActiveParticleAccrQueryNbx, MPI_COMM_WORLD, eval_queries);
  }
#endif

  std::map<int, std::vector<AccretionReplyWirePOD>> peer_replies;
  std::vector<AccretionReplyWirePOD> arrived_replies;

  if (!eval_queries.empty() && !lvl_leaves.empty()) {
    std::unordered_map<int, std::vector<int>> leaf_to_q;
    for (std::size_t qi = 0; qi < eval_queries.size(); ++qi) {
      const auto &q = eval_queries[qi];
      aabb.query_overlapping_grids(level, q.pos, static_cast<Coord>(q.radius),
                                   /*include_ghost_reach=*/false, leaves_buf);
      for (int li : leaves_buf) {
        if (lvl_leaves[static_cast<std::size_t>(li)].owner_proc == MyProcessorNumber) {
          leaf_to_q[li].push_back(static_cast<int>(qi));
        }
      }
    }

    for (const auto &kv : leaf_to_q) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(kv.first)];
      grid *g = lf.grid_ptr;
      if (g == nullptr || kv.second.empty()) {
        continue;
      }
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

      // Step 2: Ensure host baryon residency and compute scratch temperature once per grid.
      int dens_num = 0, ge_num = 0, vel1_num = 0, vel2_num = 0, vel3_num = 0, te_num = 0;
      if (g->IdentifyPhysicalQuantities(dens_num, ge_num, vel1_num, vel2_num, vel3_num, te_num) ==
          FAIL) {
        ENZO_FAIL("GatherMultiGridAccretionSpheres: Error in IdentifyPhysicalQuantities.\n");
      }
      const int gsize = g->GetGridSize();
      enzo::ScratchScope temp_scratch;
      Real *temp_field = temp_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(gsize));
      g->ComputeTemperatureField(temp_field);

      double cell_vol_code = 1.0;
      for (int d = 0; d < ndim; ++d) {
        cell_vol_code *= static_cast<double>(lf.dx[d]);
      }
      for (int d = ndim; d < 3; ++d) {
        cell_vol_code *= static_cast<double>(lf.dx[0]);
      }
      Real *const *bf = g->AccessBaryonFieldArray();
      const Real *rho = bf[dens_num];
      const int vel_fields[3] = {vel1_num, vel2_num, vel3_num};
      const int offset[3] = {1, lf.dims[0], lf.dims[0] * lf.dims[1]};
      const bool is_zeus = (HydroMethod == Zeus_Hydro);
      const double inv_dx[3] = {
          (lf.dx[0] > Coord(0)) ? (1.0 / static_cast<double>(lf.dx[0])) : 0.0,
          (ndim > 1 && lf.dx[1] > Coord(0)) ? (1.0 / static_cast<double>(lf.dx[1])) : 0.0,
          (ndim > 2 && lf.dx[2] > Coord(0)) ? (1.0 / static_cast<double>(lf.dx[2])) : 0.0};

      // Step 3: Clamp each query's periodic sphere box to active cells [start, end].
      for (int qi : kv.second) {
        const auto &q = eval_queries[static_cast<std::size_t>(qi)];
        int slo[3] = {0, 0, 0};
        int shi[3] = {0, 0, 0};
        bool ok = true;
        for (int d = 0; d < ndim; ++d) {
          if (!compute_axis_cell_span(lf.left_edge[d], lf.dx[d], lf.start_index[d], lf.dims[d],
                                      q.pos[d], static_cast<Coord>(q.radius), DomainLeftEdge[d],
                                      DomainRightEdge[d], dom_w[d], per[d], slo[d], shi[d])) {
            ok = false;
            break;
          }
          slo[d] = std::max(slo[d], lf.start_index[d]);
          shi[d] = std::min(shi[d], lf.end_index[d]);
          if (slo[d] > shi[d]) {
            ok = false;
            break;
          }
        }
        if (!ok) {
          continue;
        }

        AccretionSphereStats st{};
        const double r_max = static_cast<double>(q.radius);
        const double r_max2 = r_max * r_max;
        const double r_surf_in = 0.9 * r_max;
        const double r_surf_in2 = r_surf_in * r_surf_in;
        const double r_vort_in = 0.98 * r_max;
        const double r_vort_in2 = r_vort_in * r_vort_in;
        const double rk = static_cast<double>(q.kernel_radius);
        const double rk2 = rk * rk;

        // Precompute squared radii for surface (0.9*R) and vorticity (0.98*R) shells.
        for (int k = slo[2]; k <= shi[2]; ++k) {
          const Coord cz =
              (ndim > 2) ? (lf.left_edge[2] +
                            (static_cast<Coord>(k - lf.start_index[2]) + static_cast<Coord>(0.5)) *
                                lf.dx[2])
                         : static_cast<Coord>(0);
          Coord adz = static_cast<Coord>(0);
          int sz = 0;
          if (ndim > 2) {
            dse_signed_min_image(cz, q.pos[2], dom_w[2], per[2], adz, sz);
          }
          for (int j = slo[1]; j <= shi[1]; ++j) {
            const Coord cy = (ndim > 1)
                                 ? (lf.left_edge[1] + (static_cast<Coord>(j - lf.start_index[1]) +
                                                       static_cast<Coord>(0.5)) *
                                                          lf.dx[1])
                                 : static_cast<Coord>(0);
            Coord ady = static_cast<Coord>(0);
            int sy = 0;
            if (ndim > 1) {
              dse_signed_min_image(cy, q.pos[1], dom_w[1], per[1], ady, sy);
            }
            int idx = (k * lf.dims[1] + j) * lf.dims[0] + slo[0];
            for (int i = slo[0]; i <= shi[0]; ++i, ++idx) {
              const Coord cx =
                  lf.left_edge[0] +
                  (static_cast<Coord>(i - lf.start_index[0]) + static_cast<Coord>(0.5)) * lf.dx[0];
              Coord adx = static_cast<Coord>(0);
              int sx = 0;
              dse_signed_min_image(cx, q.pos[0], dom_w[0], per[0], adx, sx);
              // Step 4: Accumulate mass and unweighted/Gaussian-weighted density/temp (r < R).
              const double r2 = static_cast<double>(adx * adx + ady * ady + adz * adz);
              if (r2 >= r_max2) {
                continue;
              }
              const double rho_c = static_cast<double>(rho[idx]);
              const double temp_c = static_cast<double>(temp_field[idx]);
              st.active_cells += 1;
              st.unweighted_temp_sum += temp_c;
              st.total_gas_mass_code += rho_c * cell_vol_code;
              if (rk2 > 0.0) {
                const double w = std::exp(-r2 / rk2);
                st.weight_sum += w;
                st.weighted_density_sum += w * rho_c;
                st.weighted_temp_sum += w * temp_c;
              }

              double div_rhov = 0.0;
              for (int d = 0; d < ndim; ++d) {
                const Real *vf = bf[vel_fields[d]];
                if (is_zeus) {
                  const double rm = 0.5 * (static_cast<double>(rho[idx - offset[d]]) + rho_c);
                  const double rp = 0.5 * (rho_c + static_cast<double>(rho[idx + offset[d]]));
                  const double dvm = static_cast<double>(vf[idx]) - static_cast<double>(q.vel[d]);
                  const double dvp =
                      static_cast<double>(vf[idx + offset[d]]) - static_cast<double>(q.vel[d]);
                  div_rhov += (rp * dvp - rm * dvm) * inv_dx[d];
                } else {
                  const double dvm =
                      static_cast<double>(vf[idx - offset[d]]) - static_cast<double>(q.vel[d]);
                  const double dvp =
                      static_cast<double>(vf[idx + offset[d]]) - static_cast<double>(q.vel[d]);
                  div_rhov += (static_cast<double>(rho[idx + offset[d]]) * dvp -
                               static_cast<double>(rho[idx - offset[d]]) * dvm) *
                              (0.5 * inv_dx[d]);
                }
              }
              st.gauss_inward_mdot_code -= div_rhov * cell_vol_code;

              // Accumulate inward radial flux proxy rho*r^2*v_rad in shell 0.9 * R < r < R.
              if (r2 > r_surf_in2 && r2 > 0.0) {
                st.surface_cells += 1;
                const double rmag = std::sqrt(r2);
                // Vector from cell to sink: rel = pos_sink - pos_cell = -(sx*adx, sy*ady, sz*adz)
                const double rx = -static_cast<double>(sx) * static_cast<double>(adx) / rmag;
                const double ry = -static_cast<double>(sy) * static_cast<double>(ady) / rmag;
                const double rz = -static_cast<double>(sz) * static_cast<double>(adz) / rmag;
                const double vx =
                    static_cast<double>(q.vel[0]) - static_cast<double>(bf[vel1_num][idx]);
                const double vy =
                    (ndim > 1)
                        ? (static_cast<double>(q.vel[1]) - static_cast<double>(bf[vel2_num][idx]))
                        : 0.0;
                const double vz =
                    (ndim > 2)
                        ? (static_cast<double>(q.vel[2]) - static_cast<double>(bf[vel3_num][idx]))
                        : 0.0;
                const double vrad = vx * rx + vy * ry + vz * rz;
                if (vrad < 0.0) {
                  st.surface_inflow_sum += rho_c * r2 * vrad;
                }
              }

              // Accumulate centered-difference 3D vorticity curl in thin shell 0.98*R < r < R.
              if (ndim == 3 && r2 > r_vort_in2) {
                st.vorticity_shell_cells += 1;
                const double curl_x = 0.5 *
                                          (static_cast<double>(bf[vel3_num][idx + offset[1]]) -
                                           static_cast<double>(bf[vel3_num][idx - offset[1]])) *
                                          inv_dx[1] -
                                      0.5 *
                                          (static_cast<double>(bf[vel2_num][idx + offset[2]]) -
                                           static_cast<double>(bf[vel2_num][idx - offset[2]])) *
                                          inv_dx[2];
                const double curl_y = 0.5 *
                                          (static_cast<double>(bf[vel1_num][idx + offset[2]]) -
                                           static_cast<double>(bf[vel1_num][idx - offset[2]])) *
                                          inv_dx[2] -
                                      0.5 *
                                          (static_cast<double>(bf[vel3_num][idx + offset[0]]) -
                                           static_cast<double>(bf[vel3_num][idx - offset[0]])) *
                                          inv_dx[0];
                const double curl_z = 0.5 *
                                          (static_cast<double>(bf[vel2_num][idx + offset[0]]) -
                                           static_cast<double>(bf[vel2_num][idx - offset[0]])) *
                                          inv_dx[0] -
                                      0.5 *
                                          (static_cast<double>(bf[vel1_num][idx + offset[1]]) -
                                           static_cast<double>(bf[vel1_num][idx - offset[1]])) *
                                          inv_dx[1];
                st.vorticity_shell_sum[0] += curl_x;
                st.vorticity_shell_sum[1] += curl_y;
                st.vorticity_shell_sum[2] += curl_z;
              }
            }
          }
        }

        // Step 5: Emit non-empty grid stats, exchange via NBX, and sort deterministically.
        if (st.active_cells > 0) {
          AccretionReplyWirePOD rep{};
          rep.request_slot = q.request_slot;
          rep.src_rank = MyProcessorNumber;
          rep.global_grid_id = lf.global_grid_id;
          rep.stats = st;
          if (q.home_rank == MyProcessorNumber) {
            arrived_replies.push_back(rep);
          } else {
            peer_replies[q.home_rank].push_back(rep);
          }
        }
      }
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<AccretionReplyWirePOD>(
        peer_replies, enzo::mpi::Tag::kActiveParticleAccrReplyNbx, MPI_COMM_WORLD, arrived_replies);
  }
#endif

  // Sort replies by (request_slot, src_rank, global_grid_id) for deterministic summation.
  if (arrived_replies.size() > 1) {
    std::sort(arrived_replies.begin(), arrived_replies.end(),
              [](const AccretionReplyWirePOD &a, const AccretionReplyWirePOD &b) {
                if (a.request_slot != b.request_slot) {
                  return a.request_slot < b.request_slot;
                }
                if (a.src_rank != b.src_rank) {
                  return a.src_rank < b.src_rank;
                }
                return a.global_grid_id < b.global_grid_id;
              });
  }

  // Fold sorted replies into local_stats_out indexed by caller request_slot.
  for (const auto &rep : arrived_replies) {
    if (rep.request_slot < 0 ||
        rep.request_slot >= static_cast<std::int32_t>(local_stats_out.size())) {
      continue;
    }
    auto &dst = local_stats_out[static_cast<std::size_t>(rep.request_slot)];
    dst.weight_sum += rep.stats.weight_sum;
    dst.weighted_density_sum += rep.stats.weighted_density_sum;
    dst.weighted_temp_sum += rep.stats.weighted_temp_sum;
    dst.unweighted_temp_sum += rep.stats.unweighted_temp_sum;
    dst.total_gas_mass_code += rep.stats.total_gas_mass_code;
    dst.gauss_inward_mdot_code += rep.stats.gauss_inward_mdot_code;
    dst.surface_inflow_sum += rep.stats.surface_inflow_sum;
    for (int d = 0; d < 3; ++d) {
      dst.vorticity_shell_sum[d] += rep.stats.vorticity_shell_sum[d];
    }
    dst.active_cells += rep.stats.active_cells;
    dst.surface_cells += rep.stats.surface_cells;
    dst.vorticity_shell_cells += rep.stats.vorticity_shell_cells;
  }

  return SUCCESS;
}

}  // namespace enzo::particles
