#define MYPROC MyProcessorNumber == ProcessorNumber
#define DEBUG 0

#define JEANS_LENGTH 1
/***********************************************************************
/
/  ADD H2 DISSOCIATION EMISSION FROM SHINING PARTICLES
/
/  written by: John Wise
/  date:       March, 2006
/  modified1: John Regan - added support for IR radiation and active particles
/  date:      May 2018
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "rt/EnzoLWPhysics.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "cooling/PhotoelectricHeating.h"
#include "phys_constants.h"
#include "EnzoSubgridKernels.h"
#include "RadiativeTransferRayTables.h"
#include "rt/DistributedSourceLET.h"
#include "rt/LwDeviceKernels.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/MorayWavefrontGraph.h"
#endif
#include "star/IndividualStarParams.h"

#define THRESHOLD_DENSITY_DB36 1e14
#define THRESHOLD_DENSITY_DB37 5e14
#define sigma_unit 2.08854e-4  //convert Msolar pc^-2 -> cm^-2

namespace {

// Accumulates separable 1/r^2 Lyman-Werner dissociation flux across one active x-row
// from `n_prx` radiative proxies using precomputed 1D squared offsets (`dx2`, `dy2`, `dz2`),
// clamping squared radius at `dil_r2` to prevent self-cell singularities.
template <typename CalcT>
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
void accumulate_lw_row_simd(int nx_act, int n_prx, int jj, int kk, std::size_t nx_s,
                            std::size_t ny_s, std::size_t nz_s, enzo::RestrictPtr<const CalcT> dx2,
                            enzo::RestrictPtr<const CalcT> dy2, enzo::RestrictPtr<const CalcT> dz2,
                            enzo::RestrictPtr<const CalcT> kdr2, CalcT dil_r2,
                            enzo::RestrictPtr<Real> row_acc) noexcept {
  for (int p = 0; p < n_prx; ++p) {
    const CalcT r2_yz =
        dy2[static_cast<std::size_t>(p) * ny_s + jj] + dz2[static_cast<std::size_t>(p) * nz_s + kk];
    const CalcT k_val = kdr2[p];
    const CalcT *__restrict px_row = dx2 + static_cast<std::size_t>(p) * nx_s;
    for (int ii = 0; ii < nx_act; ++ii) {
      const CalcT r2 = r2_yz + px_row[ii];
      const CalcT r2c = (r2 < dil_r2) ? dil_r2 : r2;
      row_acc[ii] += static_cast<Real>(k_val / r2c);
    }
  }
}

// Host-only separable 1/r^2 LW accumulator over a full active grid using
// precomputed 1D squared distances per proxy. Parameterized by CalcT (float or
// double) so a single implementation serves both safe-range FP32 and full FP64
// paths while pooling all temporary arrays via enzo::ScratchScope.
template <typename CalcT>
void accumulate_grid_lw_separable(const std::vector<enzo::rt::LETSourceProxyPOD> &proxies,
                                  const FLOAT *cx, const FLOAT *cy, const FLOAT *cz, int nx_act,
                                  int ny_act, int nz_act, int gs0, int gs1, int gs2, int gdim0,
                                  int gdim1, bool per0, bool per1, bool per2, FLOAT dw0, FLOAT dw1,
                                  FLOAT dw2, double dil_r2_d, bool can_overwrite_first,
                                  int lw_inner_nt, int active_cells, Real *kdiss_field) {
  const int n_prx = static_cast<int>(proxies.size());
  const std::size_t nx_s = static_cast<std::size_t>(nx_act);
  const std::size_t ny_s = static_cast<std::size_t>(ny_act);
  const std::size_t nz_s = static_cast<std::size_t>(nz_act);
  const std::size_t np_s = static_cast<std::size_t>(n_prx);

  enzo::ScratchScope scratch;
  CalcT *dx2 = scratch.alloc<CalcT>(np_s * nx_s);
  CalcT *dy2 = scratch.alloc<CalcT>(np_s * ny_s);
  CalcT *dz2 = scratch.alloc<CalcT>(np_s * nz_s);
  CalcT *kdr2 = scratch.alloc<CalcT>(np_s);

  // Precompute separable 1D minimum-image squared distances per source proxy.
  const CalcT dil_r2 = static_cast<CalcT>(dil_r2_d);
  for (int p = 0; p < n_prx; ++p) {
    const auto &st = proxies[static_cast<std::size_t>(p)];
    kdr2[p] = static_cast<CalcT>(st.kdr2_lw);
    CalcT *px_row = dx2 + static_cast<std::size_t>(p) * nx_s;
    CalcT *py_row = dy2 + static_cast<std::size_t>(p) * ny_s;
    CalcT *pz_row = dz2 + static_cast<std::size_t>(p) * nz_s;
    for (int ii = 0; ii < nx_act; ++ii) {
      FLOAT dr = fabs(cx[ii] - st.px);
      if (per0)
        dr = enzo::min(dr, dw0 - dr);
      const CalcT d_val = static_cast<CalcT>(dr);
      px_row[ii] = d_val * d_val;
    }
    for (int jj = 0; jj < ny_act; ++jj) {
      FLOAT dr = fabs(cy[jj] - st.py);
      if (per1)
        dr = enzo::min(dr, dw1 - dr);
      const CalcT d_val = static_cast<CalcT>(dr);
      py_row[jj] = d_val * d_val;
    }
    for (int kk = 0; kk < nz_act; ++kk) {
      FLOAT dr = fabs(cz[kk] - st.pz);
      if (per2)
        dr = enzo::min(dr, dw2 - dr);
      const CalcT d_val = static_cast<CalcT>(dr);
      pz_row[kk] = d_val * d_val;
    }
  }

  // Sweep active 3D rows in parallel, accumulating separable 1/r^2 LW fluxes with SIMD.
  [[maybe_unused]] const bool par_rows =
      (lw_inner_nt > 1 && nz_act * ny_act >= 64 && active_cells >= 8192);
#ifdef _OPENMP
#pragma omp parallel if (par_rows)
#endif
  {
    enzo::ScratchScope thr_scratch;
    Real *row_acc = thr_scratch.alloc<Real>(nx_s);
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
    for (int kk = 0; kk < nz_act; ++kk) {
      for (int jj = 0; jj < ny_act; ++jj) {
        const std::size_t base = enzo::geo::grid_offset_3d(gs0, gs1 + jj, gs2 + kk, gdim0, gdim1);
        Real *dst = kdiss_field + base;
        if (can_overwrite_first) {
          for (int ii = 0; ii < nx_act; ++ii)
            row_acc[ii] = Real(0.0);
        } else {
          for (int ii = 0; ii < nx_act; ++ii)
            row_acc[ii] = dst[ii];
        }
        accumulate_lw_row_simd<CalcT>(nx_act, n_prx, jj, kk, nx_s, ny_s, nz_s, dx2, dy2, dz2, kdr2,
                                      dil_r2, row_acc);
        for (int ii = 0; ii < nx_act; ++ii)
          dst[ii] = row_acc[ii];
      }
    }
  }
}

// GPU-offloadable inverse-square LW attenuation and periodic distance helpers.
ENZO_BEGIN_DECLARE_TARGET

inline Real lw_inv_r2_contrib(double kdr2_d, double r2, double dil_r2_d) noexcept {
  const double r2c = (r2 < dil_r2_d) ? dil_r2_d : r2;
  return static_cast<Real>(kdr2_d / r2c);
}

// Computes squared minimum-image separation between cell center (cx, cy, cz) and source
// (px, py, pz) in code length^2, wrapping along axes where p{0,1,2} is true using domain
// widths dw{0,1,2}. Accumulates in double to preserve dynamic range near 1 AU dilution radii.
inline double periodic_dist_sq_3d(FLOAT cx, FLOAT cy, FLOAT cz, FLOAT px, FLOAT py, FLOAT pz,
                                  FLOAT dw0, FLOAT dw1, FLOAT dw2, bool p0, bool p1,
                                  bool p2) noexcept {
  FLOAT dx = enzo::abs(cx - px);
  if (p0)
    dx = enzo::min(dx, dw0 - dx);
  FLOAT dy = enzo::abs(cy - py);
  if (p1)
    dy = enzo::min(dy, dw1 - dy);
  FLOAT dz = enzo::abs(cz - pz);
  if (p2)
    dz = enzo::min(dz, dw2 - dz);
  const double dx_d = static_cast<double>(dx);
  const double dy_d = static_cast<double>(dy);
  const double dz_d = static_cast<double>(dz);
  return dx_d * dx_d + dy_d * dy_d + dz_d * dz_d;
}

// End GPU-offloadable optically thin LW inverse-square helpers.
ENZO_END_DECLARE_TARGET

// Accumulates (or overwrites when Overwrite=true) one source's softened 1/r^2 LW dissociation
// rate onto kdiss_field [TimeUnits^-1] from separable squared axis distances ddr2_{x,y,z}
// [code length^2], prefactor kdr2_d = L * sigma / (4*pi) [code length^2 / TimeUnits], and
// squared dilution radius dil_r2_d [code length^2]. Host-only; OpenMP k-parallel with SIMD i.
template <bool Overwrite>
inline void apply_lw_star_field_cpu(Real *kdiss_field, const FLOAT *ddr2_x, const FLOAT *ddr2_y,
                                    const FLOAT *ddr2_z, int nx_act, int ny_act, int nz_act,
                                    int gs0, int gs1, int gs2, int gdim0, int gdim1, double kdr2_d,
                                    double dil_r2_d, [[maybe_unused]] bool par_k) noexcept {
#ifdef _OPENMP
#pragma omp parallel for if (par_k) schedule(static)
#endif
  for (int kk = 0; kk < nz_act; kk++) {
    const double z2 = static_cast<double>(ddr2_z[kk]);
    for (int jj = 0; jj < ny_act; jj++) {
      const double r2_yz = static_cast<double>(ddr2_y[jj]) + z2;
      const std::size_t base = enzo::geo::grid_offset_3d(gs0, jj + gs1, kk + gs2, gdim0, gdim1);
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int ii = 0; ii < nx_act; ii++) {
        const double r2 = r2_yz + static_cast<double>(ddr2_x[ii]);
        const Real contrib = lw_inv_r2_contrib(kdr2_d, r2, dil_r2_d);
        if constexpr (Overwrite) {
          kdiss_field[base + static_cast<std::size_t>(ii)] = contrib;
        } else {
          kdiss_field[base + static_cast<std::size_t>(ii)] += contrib;
        }
      }
    }
  }
}

}  // namespace
// Purpose:
//   Populates per-cell optically thin H2 Lyman-Werner (kdissH2I, 11.2-13.6 eV) and, when
//   enabled, H- photodetachment (kphHM) and H2+ dissociation (kdissH2II) rates [TimeUnits^-1]
//   on a 3D grid from GlobalRadiationSources (ProblemType == 50) or DistributedSourceLET.
//   Delegates multi-band FUV or non-RT optically thin updates to
//   EvaluateOpticallyThinRadiationBatch.
//
// Physics & Discretization:
//   Each source contributes kdr2 / max(r^2, r_dil^2) with kdr2 = L * sigma / (4*pi) in code
//   units, sigma pre-scaled by TimeUnits / LengthUnits^2, and r_dil = 1 AU in code length.
//   When RadiativeTransferH2ShieldType > 0, each source/bin LW increment is attenuated by the
//   Draine & Bertoldi (1996) shielding function using N_H2 = n_H2 * l_char and Doppler width
//   b_5 = sqrt(2 k_B T / (2 m_p)) / 1e5 km/s, with threshold 5e14 cm^-2 and exponent 1.1.
//
// Algorithm Steps:
//   Step 1: Build RT/species context at PhotonTime, dispatch multi-band FUV/IR batches, and
//           ensure DistributedSourceLET is constructed (serial lazy init only).
//   Step 2: Convert sigmaH2I_LW, 1 AU dilution radius, and LConv into code RT units and
//           prepare lazy scratch arrays for separable squared axis offsets.
//   Step 3: For ProblemType == 50, accumulate GlobalRadiationSources IR/LW bins directly.
//   Step 4: For multi-band IR/H2II or shielded active particles, sum per-proxy LET rates.
//   Step 5: For unshielded pure LW, clear stale fields, evaluate 8x8x8 L1-resident bricks
//           against box-pruned LET proxies (theta_LW > 0), or run exact ordered summation
//           via apply_lw_star_field_cpu (theta_LW == 0).
//
// Residency & Invariants:
//   Host-only path requiring kBaryons kReadWrite on the owning rank of a 3D grid. Under MPI,
//   DistributedSourceLET::ensure_built must be called collectively before entry. The bricked
//   loop uses thread-local proxy vectors and writes kdiss_field once per 8x8x8 tile.
int grid::AddH2DissociationFromSources(void) {
  FLOAT DomainWidth[MAX_DIMENSION];
  FLOAT *ddr2[MAX_DIMENSION] = {NULL};
  int dim, i, j, k, index;
  int ActiveDims[MAX_DIMENSION];

  double l_char = 0.0, N_H2 = 0.0;
  double H2ISigma = sigmaH2I_LW;

  if (MyProcessorNumber != ProcessorNumber || GridRank != 3)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  this->DebugCheck((char *)"Grid_AddH2Dissociation");

  // Step 1: Build RT/species physics context at PhotonTime and check active bands.
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = true;
  opts.require_species = true;
  opts.include_rt = true;
  opts.include_units = true;
  opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
  opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
  opts.custom_time = PhotonTime;
  const auto ctx = this->BuildPhysicsContext(opts);

  // Route FUV or non-RT optically thin bands to the unified multi-band batch evaluator.
  auto &let = enzo::rt::DistributedSourceLET::instance();
  const bool want_ot_fuv = enzo::rt::IsOpticallyThinFUVActive();
  const bool want_ot_ir = enzo::rt::IsOpticallyThinIRActive();
  const bool want_ot_lw = enzo::rt::IsOpticallyThinLWActive() && (MultiSpecies > 1);
  if (ProblemType != 50 &&
      (want_ot_fuv || let.has_fuv() ||
       (!RadiativeTransfer && (want_ot_lw || (want_ot_ir && MultiSpecies > 1))))) {
    grid *self_ptr = this;
    const FLOAT eval_t = RadiativeTransfer ? PhotonTime : (Time + Real(0.5) * dtFixed);
    return grid::EvaluateOpticallyThinRadiationBatch(&self_ptr, 1, eval_t, 0);
  }
  // MPI requires collective LET construction; serialize lazy init only on a single rank.
  if (ProblemType != 50 && let.generation() == 0) {
    if (NumberOfProcessors > 1) {
      ENZO_FAIL(
          "DistributedSourceLET::ensure_built must be called collectively before "
          "AddH2DissociationFromSources under MPI.\n");
    }
    static std::mutex s_let_lazy_mtx;
    std::lock_guard<std::mutex> lk(s_let_lazy_mtx);
    if (let.generation() == 0) {
      grid *self_ptr = this;
      let.ensure_built(&self_ptr, 1, PhotonTime, Real(-1.0), /*collective_exchange=*/false);
    }
  }

  if (ProblemType != 50 && let.global_source_count() == 0 && kdissH2IActiveNonZero == FALSE &&
      EnabledActiveParticlesCount == 0)
    return SUCCESS;

  // Step 2: Unpack field slots and convert LW cross-section and dilution to code units.
  const int DensNum = ctx.hydro.Dens;
  const int H2INum = ctx.species.H2I;
  const int kdissH2INum = ctx.rt.kdissH2I;
  const int kphHMNum = ctx.rt.kphHM;
  const int kdissH2IINum = ctx.rt.kdissH2II;
  const Real DensityUnits = ctx.units.DensityUnits;
  const Real LengthUnits = ctx.units.LengthUnits;
  const Real TimeUnits = ctx.units.TimeUnits;

  // Absorb the unit conversions into the cross-section
  H2ISigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);

  for (dim = 0; dim < GridRank; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    ActiveDims[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    ddr2[dim] = NULL;
  }
  enzo::ScratchScope scratch;
  auto ensure_ddr2 = [&]() {
    if (ddr2[0] == NULL) {
      for (int d = 0; d < GridRank; ++d) {
        ddr2[d] = scratch.alloc<FLOAT>(static_cast<std::size_t>(ActiveDims[d]));
      }
    }
  };

  // Dilution factor (prevent breaking in the rate solver near the
  // star).  The value of 1 AU was chosen to be within the radius
  // where the gas is fully molecular.  If the solver still breaks,
  // then this parameter can be safely increased to ~100 AU or turning
  // on H2 self-shielding with RadiationShield = 2.
  Real dilutionRadius =
      enzo::rt::lw_dilution_radius_code(static_cast<double>(LengthUnits));  // 1 AU
  Real dilRadius2 = dilutionRadius * dilutionRadius;

  // Convert from #/s to RT units
  const double len_u = static_cast<double>(LengthUnits);
  double LConv = static_cast<double>(TimeUnits) / (len_u * len_u * len_u);

  /* Loop over radiation sources or star particles in the grid */

  // Step 3: Accumulate GlobalRadiationSources IR (<11.2 eV) and LW (11.2-13.6 eV) bins.
  auto add_global_radiation_sources = [&]() {
    RadiationSourceEntry *RS;
    const Real phot_t_real = static_cast<Real>(PhotonTime);
    for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
      if (phot_t_real < RS->CreationTime ||
          PhotonTime > static_cast<FLOAT>(RS->CreationTime) + static_cast<FLOAT>(RS->LifeTime))
        continue;
      for (int ebin = 0; ebin < RS->EnergyBins; ebin++) {
        Real IRSED = 0.0, LWSED = 0.0;
        double LWLuminosity = 0.0, IRLuminosity = 0.0, H2IILuminosity = 0.0;
        double HMSigma = 0.0, H2IISigma = 0.0;
        if (RS->Energy[ebin] < 11.2) {
          IRSED = RS->SED[ebin];
        } else if (RS->Energy[ebin] < 13.6) {
          LWSED = RS->SED[ebin];
        }
        if (IRSED == Real(0.0) && LWSED == Real(0.0))
          continue;
        HMSigma = static_cast<double>(enzo_rt::ComputeIRCrossSectionCGS(RS->Energy[ebin]));
        H2IISigma = static_cast<double>(enzo_rt::ComputeH2IICrossSectionCGS(RS->Energy[ebin]));
        // Absorb the unit conversions into the cross-section
        H2IISigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);
        HMSigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);
        IRLuminosity = IRSED * RS->Luminosity / LConv;
        LWLuminosity = LWSED * RS->Luminosity / LConv;
        H2IILuminosity = IRLuminosity + LWLuminosity;
#if DEBUG
        enzo::print("MyProcessorNumber {}: E = {:f} eV\t IRSED = {:f}\t IRLuminosity = {:g}\n",
                    MyProcessorNumber, RS->Energy[ebin], IRSED, IRLuminosity);
        enzo::print("MyProcessorNumber {}: E = {:f} eV\t LWSED = {:f}\t LWLuminosity = {:g}\n",
                    MyProcessorNumber, RS->Energy[ebin], LWSED, LWLuminosity);
#endif
        /* Pre-calculate distances from cells to source */

        for (dim = 0; dim < GridRank; dim++) {
          const bool is_periodic = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(dim);
          for (i = 0, index = GridStartIndex[dim]; i < ActiveDims[dim]; i++, index++) {
            // Calculate dr_i first, then square it
            ddr2[dim][i] =
                fabs(CellLeftEdge[dim][index] + 0.5 * CellWidth[dim][0] - RS->Position[dim]);
            if (is_periodic)
              ddr2[dim][i] = enzo::min(ddr2[dim][i], DomainWidth[dim] - ddr2[dim][i]);
            ddr2[dim][i] = ddr2[dim][i] * ddr2[dim][i];
          }
        }

        /* Loop over cells */

        double radius2, radius2_yz;
        double shield = 1.0, b = 0.0, b5 = 0.0, XN = 0.0;
        double H2mass = mh * 2.0, alpha = 1.1;
        double kph_hm = 0.0, kdiss_H2II = 0.0;
        int TemperatureField = 0;
        /* Pre-compute some quantities to speed things up */
        if (RadiativeTransferH2ShieldType > 0) {
          TemperatureField = this->GetTemperatureFieldNumberForH2Shield();
        }
        const Real kdiss_r2 = (Real)(LWLuminosity * H2ISigma / (4.0 * pi));
        kph_hm = (Real)(IRLuminosity * HMSigma / (4.0 * pi));
        kdiss_H2II = (Real)(H2IILuminosity * H2IISigma / (4.0 * pi));
        for (k = 0; k < ActiveDims[2]; k++) {
          for (j = 0; j < ActiveDims[1]; j++) {
            radius2_yz = ddr2[1][j] + ddr2[2][k];
            index = GRIDINDEX(0, j, k);
            for (i = 0; i < ActiveDims[0]; i++, index++) {
              radius2 = radius2_yz + ddr2[0][i];
              const double eff_r2 = (radius2 < dilRadius2) ? dilRadius2 : radius2;
              Real kdiss_add = static_cast<Real>(kdiss_r2 / eff_r2);
              if (kdissH2IINum >= 0) {
                BaryonField[kdissH2IINum][index] += static_cast<Real>(kdiss_H2II / eff_r2);
              }
              if (kphHMNum >= 0) {
                BaryonField[kphHMNum][index] += static_cast<Real>(kph_hm / eff_r2);
              }
              /* Include Shielding on this source/bin's incremental LW contribution only */
              if (RadiativeTransferH2ShieldType > 0 && kdiss_add > Real(0.0) && H2INum >= 0) {
#if JEANS_LENGTH
                l_char = enzo::subgrid::ComputeJeansLengthCGS(BaryonField[TemperatureField][index],
                                                              BaryonField[DensNum][index],
                                                              DensityUnits) *
                         RadiativeTransferOpticallyThinH2CharLength;  // cm
#else
                l_char = CellWidth[0][0] * LengthUnits / 2.0;  // cm
#endif
                N_H2 = BaryonField[H2INum][index] * l_char * DensityUnits / mh;
                shield = 1.0;
                if (N_H2 >= THRESHOLD_DENSITY_DB37) {
                  b = sqrt(2.0 * kboltz * BaryonField[TemperatureField][index] / H2mass);
                  b5 = b / 1e5;
                  XN = N_H2 / THRESHOLD_DENSITY_DB37;
                  shield = 0.965 / pow(1 + XN / b5, alpha) +
                           (0.035 / sqrt(1 + XN)) * exp(-8.5e-4 * sqrt(1 + XN));
                }
                kdiss_add *= static_cast<Real>(shield);
              }  // ENDIF: H2 shielding
              BaryonField[kdissH2INum][index] += kdiss_add;
            }  // END: i-direction
          }  // END: j-direction
        }  // END: k-direction
      }
    }  // ENDFOR sources
  };

  // Zero IR/H2II accumulators when no ray-traced radiation field feeds them this step.
  auto prepare_ir_accum_fields = [&]() {
    if (!RadiativeTransfer || this->RadiationPresent() == FALSE) {
      const int gsz = this->GetGridSize();
      if (kphHMNum >= 0 && BaryonField[kphHMNum] != NULL) {
        std::fill_n(BaryonField[kphHMNum], gsz, Real(0.0));
      }
      if (kdissH2IINum >= 0 && BaryonField[kdissH2IINum] != NULL) {
        std::fill_n(BaryonField[kdissH2IINum], gsz, Real(0.0));
      }
    }
    if (RadiativeTransfer && (kphHMNum >= 0 || kdissH2IINum >= 0)) {
      this->MarkRTFieldsDirty();
    }
  };

  if (ProblemType == 50) {
    prepare_ir_accum_fields();
    ensure_ddr2();
    add_global_radiation_sources();
  } else {
    // Step 4: Multi-band IR/H2II or shielded active-particle path over grid LET proxies.
    const bool has_multi_band_or_shield =
        (want_ot_ir && MultiSpecies > 1) || let.has_ir_or_h2ii() ||
        (EnabledActiveParticlesCount > 0 && RadiativeTransferH2ShieldType > 0);

    if (has_multi_band_or_shield) {
      prepare_ir_accum_fields();
      ensure_ddr2();
      std::vector<enzo::rt::LETSourceProxyPOD> lw_proxies;
      let.collect_for_grid(this, lw_proxies);
      int TemperatureField = 0;
      if (RadiativeTransferH2ShieldType > 0) {
        TemperatureField = this->GetTemperatureFieldNumberForH2Shield();
      }
      const double H2mass = mh * 2.0;
      const double alpha = 1.1;
      // Precompute separable minimum-image squared axis distances for each source proxy.
      for (const auto &prx : lw_proxies) {
        const FLOAT ppos[3] = {prx.px, prx.py, prx.pz};
        for (dim = 0; dim < GridRank; dim++) {
          const bool is_periodic = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(dim);
          for (i = 0, index = GridStartIndex[dim]; i < ActiveDims[dim]; i++, index++) {
            ddr2[dim][i] = fabs(CellLeftEdge[dim][index] + 0.5 * CellWidth[dim][0] - ppos[dim]);
            if (is_periodic)
              ddr2[dim][i] = enzo::min(ddr2[dim][i], DomainWidth[dim] - ddr2[dim][i]);
            ddr2[dim][i] = ddr2[dim][i] * ddr2[dim][i];
          }
        }
        // Accumulate softened 1/r^2 LW, H2II, and H- rates per cell.
        for (k = 0; k < ActiveDims[2]; k++) {
          for (j = 0; j < ActiveDims[1]; j++) {
            const double radius2_yz = ddr2[1][j] + ddr2[2][k];
            index = GRIDINDEX(0, j, k);
            for (i = 0; i < ActiveDims[0]; i++, index++) {
              const double radius2 = radius2_yz + ddr2[0][i];
              const double eff_r2 = (radius2 < dilRadius2) ? dilRadius2 : radius2;
              Real kdiss_add = static_cast<Real>(prx.kdr2_lw / eff_r2);
              if (kdissH2IINum >= 0 && prx.kdr2_h2ii > 0.0) {
                BaryonField[kdissH2IINum][index] += static_cast<Real>(prx.kdr2_h2ii / eff_r2);
              }
              if (kphHMNum >= 0 && prx.kdr2_hm > 0.0) {
                BaryonField[kphHMNum][index] += static_cast<Real>(prx.kdr2_hm / eff_r2);
              }
              // Attenuate incremental LW using Draine & Bertoldi (1996); b5 is in km/s.
              if (RadiativeTransferH2ShieldType > 0 && kdiss_add > Real(0.0) && H2INum >= 0) {
#if JEANS_LENGTH
                l_char = enzo::subgrid::ComputeJeansLengthCGS(BaryonField[TemperatureField][index],
                                                              BaryonField[DensNum][index],
                                                              DensityUnits) *
                         RadiativeTransferOpticallyThinH2CharLength;
#else
                l_char = CellWidth[0][0] * LengthUnits / 2.0;
#endif
                N_H2 = BaryonField[H2INum][index] * l_char * DensityUnits / mh;
                double shield = 1.0;
                if (N_H2 >= THRESHOLD_DENSITY_DB37) {
                  const double b =
                      sqrt(2.0 * kboltz * BaryonField[TemperatureField][index] / H2mass);
                  const double b5 = b / 1e5;
                  const double XN = N_H2 / THRESHOLD_DENSITY_DB37;
                  shield = 0.965 / pow(1 + XN / b5, alpha) +
                           (0.035 / sqrt(1 + XN)) * exp(-8.5e-4 * sqrt(1 + XN));
                }
                kdiss_add *= static_cast<Real>(shield);
              }
              BaryonField[kdissH2INum][index] += kdiss_add;
            }
          }
        }
      }
      if (!lw_proxies.empty()) {
        kdissH2IActiveNonZero = TRUE;
      }
    } else {
      // Step 5: Unshielded pure-LW fast path with inner-thread OpenMP gating.
      const int lw_inner_nt = enzo_omp::inner_threads();
      const int active_cells = ActiveDims[0] * ActiveDims[1] * ActiveDims[2];
      [[maybe_unused]] const bool par_k =
          (lw_inner_nt > 1 && active_cells >= 16384 && ActiveDims[2] >= lw_inner_nt);
      Real *kdiss_field = BaryonField[kdissH2INum];
      const double dil_r2_d = static_cast<double>(dilRadius2);
      const int nx_act = ActiveDims[0];
      const int ny_act = ActiveDims[1];
      const int nz_act = ActiveDims[2];
      const int gdim0 = GridDimension[0];
      const int gdim1 = GridDimension[1];
      const int gs0 = GridStartIndex[0];
      const int gs1 = GridStartIndex[1];
      const int gs2 = GridStartIndex[2];

      // Overwrite safely only when no ray-traced LW or active-particle contribution exists.
      const bool can_overwrite_first =
          (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
           EnabledActiveParticlesCount == 0 && kdissH2IDirty == FALSE);
      // Zero stale kdissH2I values once when the global source list becomes empty.
      if (let.global_source_count() == 0) {
        if (can_overwrite_first && kdissH2IActiveNonZero == TRUE) {
#ifdef _OPENMP
#pragma omp parallel for if (par_k) schedule(static)
#endif
          for (int kk = 0; kk < nz_act; kk++) {
            for (int jj = 0; jj < ny_act; jj++) {
              const std::size_t base =
                  enzo::geo::grid_offset_3d(gs0, jj + gs1, kk + gs2, gdim0, gdim1);
              for (int ii = 0; ii < nx_act; ii++)
                kdiss_field[base + static_cast<std::size_t>(ii)] = Real(0.0);
            }
          }
          kdissH2IActiveNonZero = FALSE;
        }
      } else if (let.active_opening_angle() > Real(0.0)) {
        // Sub-grid 8x8x8 spatial brick evaluation:
        // 1. Prunes the unified Barnes-Hut LET per 8x8x8 brick so large L0-L4 grids
        //    overlapping star-forming regions only open near-field clusters for the
        //    exact bricks containing them (~100-300 proxies/brick instead of ~60k).
        // 2. Accumulates each <=512-cell brick in a 2 KiB L1-resident stack buffer with
        //    stack-resident ddr2[8] and SIMD vectorization, writing kdiss_field once.
        constexpr int kTile = 8;
        const int nbx = (nx_act + kTile - 1) / kTile;
        const int nby = (ny_act + kTile - 1) / kTile;
        const int nbz = (nz_act + kTile - 1) / kTile;
        const int total_bricks = nbx * nby * nbz;
        const bool per0 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(0);
        const bool per1 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(1);
        const bool per2 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(2);
        const FLOAT cw0 = CellWidth[0][0];
        const FLOAT cw1 = CellWidth[1][0];
        const FLOAT cw2 = CellWidth[2][0];
        const FLOAT dw0 = DomainWidth[0];
        const FLOAT dw1 = DomainWidth[1];
        const FLOAT dw2 = DomainWidth[2];
        const FLOAT *cle0 = CellLeftEdge[0];
        const FLOAT *cle1 = CellLeftEdge[1];
        const FLOAT *cle2 = CellLeftEdge[2];
        [[maybe_unused]] const bool par_bricks = (lw_inner_nt > 1 && total_bricks >= 4);

        const Coord grid_lo[3] = {cle0[gs0], cle1[gs1], cle2[gs2]};
        const Coord grid_hi[3] = {cle0[gs0 + nx_act - 1] + cw0, cle1[gs1 + ny_act - 1] + cw1,
                                  cle2[gs2 + nz_act - 1] + cw2};
        thread_local std::vector<enzo::rt::LETSourceProxyPOD> grid_proxies;
        grid_proxies.clear();
        let.collect_for_box(grid_lo, grid_hi, grid_proxies);
        const bool use_grid_proxies = (total_bricks == 1 || grid_proxies.size() <= 192u);

        if (use_grid_proxies) {
          if (!grid_proxies.empty()) {
            // Direct grid-level 512-bit AVX-512 SIMD fast path: precompute 1D squared
            // distances once per proxy across the full grid instead of repeating per brick.
            enzo::ScratchScope coord_scratch;
            FLOAT *cx = coord_scratch.alloc<FLOAT>(static_cast<std::size_t>(nx_act));
            FLOAT *cy = coord_scratch.alloc<FLOAT>(static_cast<std::size_t>(ny_act));
            FLOAT *cz = coord_scratch.alloc<FLOAT>(static_cast<std::size_t>(nz_act));
            for (int ii = 0; ii < nx_act; ++ii)
              cx[ii] = cle0[gs0 + ii] + FLOAT(0.5) * cw0;
            for (int jj = 0; jj < ny_act; ++jj)
              cy[jj] = cle1[gs1 + jj] + FLOAT(0.5) * cw1;
            for (int kk = 0; kk < nz_act; ++kk)
              cz[kk] = cle2[gs2 + kk] + FLOAT(0.5) * cw2;

            // Enable FP32 only when Real is float and all widths/softening/fluxes stay
            // strictly inside safe non-overflowing, non-subnormal float range.
            const double max_dw =
                enzo::max(static_cast<double>(dw0),
                          enzo::max(static_cast<double>(dw1), static_cast<double>(dw2)));
            bool use_fp32 =
                (sizeof(Real) == 4 && max_dw < 1.0e15 && dil_r2_d > 1.0e-28 && dil_r2_d < 1.0e28);
            if (use_fp32) {
              for (const auto &st : grid_proxies) {
                const double kv = st.kdr2_lw;
                if (kv != 0.0 && !(kv > 1.0e-28 && kv < 1.0e28)) {
                  use_fp32 = false;
                  break;
                }
              }
            }
            if (use_fp32) {
              accumulate_grid_lw_separable<float>(grid_proxies, cx, cy, cz, nx_act, ny_act, nz_act,
                                                  gs0, gs1, gs2, gdim0, gdim1, per0, per1, per2,
                                                  dw0, dw1, dw2, dil_r2_d, can_overwrite_first,
                                                  lw_inner_nt, active_cells, kdiss_field);
            } else {
              accumulate_grid_lw_separable<double>(grid_proxies, cx, cy, cz, nx_act, ny_act, nz_act,
                                                   gs0, gs1, gs2, gdim0, gdim1, per0, per1, per2,
                                                   dw0, dw1, dw2, dil_r2_d, can_overwrite_first,
                                                   lw_inner_nt, active_cells, kdiss_field);
            }
            kdissH2IActiveNonZero = TRUE;
          } else if (can_overwrite_first && kdissH2IActiveNonZero == TRUE) {
            for (int kk = 0; kk < nz_act; ++kk) {
              for (int jj = 0; jj < ny_act; ++jj) {
                const std::size_t base =
                    enzo::geo::grid_offset_3d(gs0, jj + gs1, kk + gs2, gdim0, gdim1);
                std::fill_n(kdiss_field + base, static_cast<std::size_t>(nx_act), Real(0.0));
              }
            }
          }
        } else {
          // Map flat brick index bi to active-region box bounds and prune the LET.
          auto eval_brick = [&](int bi, std::vector<enzo::rt::LETSourceProxyPOD> &tile_proxies) {
            const int bz = bi / (nbx * nby);
            const int rem = bi - bz * (nbx * nby);
            const int by = rem / nbx;
            const int bx = rem - by * nbx;

            const int i0 = bx * kTile;
            const int j0 = by * kTile;
            const int k0 = bz * kTile;
            const int bnx = std::min(kTile, nx_act - i0);
            const int bny = std::min(kTile, ny_act - j0);
            const int bnz = std::min(kTile, nz_act - k0);

            const Coord bleft[3] = {cle0[gs0 + i0], cle1[gs1 + j0], cle2[gs2 + k0]};
            const Coord bright[3] = {cle0[gs0 + i0 + bnx - 1] + cw0, cle1[gs1 + j0 + bny - 1] + cw1,
                                     cle2[gs2 + k0 + bnz - 1] + cw2};

            tile_proxies.clear();
            let.collect_for_box(bleft, bright, tile_proxies);

            // Initialize L1-resident <=512-cell stack accumulator (zeroed or existing values).
            Real tile_acc[kTile * kTile * kTile];
            const int bcells = bnx * bny * bnz;
            if (can_overwrite_first) {
              for (int idx_c = 0; idx_c < bcells; ++idx_c) {
                tile_acc[idx_c] = Real(0.0);
              }
            } else {
              for (int kk = 0; kk < bnz; ++kk) {
                for (int jj = 0; jj < bny; ++jj) {
                  const std::size_t base = enzo::geo::grid_offset_3d(gs0 + i0, gs1 + j0 + jj,
                                                                     gs2 + k0 + kk, gdim0, gdim1);
                  Real *dst = tile_acc + (kk * bny + jj) * bnx;
                  for (int ii = 0; ii < bnx; ++ii) {
                    dst[ii] = kdiss_field[base + static_cast<std::size_t>(ii)];
                  }
                }
              }
            }

            // Cache brick cell-center coordinates on stack before looping over LET proxies.
            FLOAT cx[kTile], cy[kTile], cz[kTile];
            for (int ii = 0; ii < bnx; ++ii) {
              cx[ii] = cle0[gs0 + i0 + ii] + FLOAT(0.5) * cw0;
            }
            for (int jj = 0; jj < bny; ++jj) {
              cy[jj] = cle1[gs1 + j0 + jj] + FLOAT(0.5) * cw1;
            }
            for (int kk = 0; kk < bnz; ++kk) {
              cz[kk] = cle2[gs2 + k0 + kk] + FLOAT(0.5) * cw2;
            }

            // Precompute separable double-precision squared periodic distances per proxy.
            double ddr2_x[kTile], ddr2_y[kTile], ddr2_z[kTile];
            for (const auto &st : tile_proxies) {
              for (int ii = 0; ii < bnx; ++ii) {
                FLOAT dr = fabs(cx[ii] - st.px);
                if (per0)
                  dr = enzo::min(dr, dw0 - dr);
                const double d_d = static_cast<double>(dr);
                ddr2_x[ii] = d_d * d_d;
              }
              for (int jj = 0; jj < bny; ++jj) {
                FLOAT dr = fabs(cy[jj] - st.py);
                if (per1)
                  dr = enzo::min(dr, dw1 - dr);
                const double d_d = static_cast<double>(dr);
                ddr2_y[jj] = d_d * d_d;
              }
              for (int kk = 0; kk < bnz; ++kk) {
                FLOAT dr = fabs(cz[kk] - st.pz);
                if (per2)
                  dr = enzo::min(dr, dw2 - dr);
                const double d_d = static_cast<double>(dr);
                ddr2_z[kk] = d_d * d_d;
              }
              // Accumulate softened 1/r^2 LW flux across the brick with inner SIMD.
              const double kdr2_d = st.kdr2_lw;
              for (int kk = 0; kk < bnz; ++kk) {
                const double z2 = ddr2_z[kk];
                for (int jj = 0; jj < bny; ++jj) {
                  const double r2_yz = ddr2_y[jj] + z2;
                  Real *acc_row = tile_acc + (kk * bny + jj) * bnx;
#ifdef _OPENMP
#pragma omp simd
#endif
                  for (int ii = 0; ii < bnx; ++ii) {
                    acc_row[ii] += lw_inv_r2_contrib(kdr2_d, r2_yz + ddr2_x[ii], dil_r2_d);
                  }
                }
              }
            }

            // Store completed brick once to avoid repeated read-modify-write traffic.
            for (int kk = 0; kk < bnz; ++kk) {
              for (int jj = 0; jj < bny; ++jj) {
                const std::size_t base =
                    enzo::geo::grid_offset_3d(gs0 + i0, gs1 + j0 + jj, gs2 + k0 + kk, gdim0, gdim1);
                const Real *src = tile_acc + (kk * bny + jj) * bnx;
                for (int ii = 0; ii < bnx; ++ii) {
                  kdiss_field[base + static_cast<std::size_t>(ii)] = src[ii];
                }
              }
            }
          };

          // Parallelize across bricks with lock-free thread-local proxy scratch buffers.
          if (par_bricks) {
#ifdef _OPENMP
#pragma omp parallel
#endif
            {
              std::vector<enzo::rt::LETSourceProxyPOD> thr_proxies;
              thr_proxies.reserve(256);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
              for (int bi = 0; bi < total_bricks; ++bi) {
                eval_brick(bi, thr_proxies);
              }
            }
          } else {
            std::vector<enzo::rt::LETSourceProxyPOD> tile_proxies;
            tile_proxies.reserve(256);
            for (int bi = 0; bi < total_bricks; ++bi) {
              eval_brick(bi, tile_proxies);
            }
          }
          kdissH2IActiveNonZero = TRUE;
        }
      } else {
        // Exact theta_LW == 0.0 mode: preserve exact point-source summation order across all ranks.
        ensure_ddr2();
        std::vector<enzo::rt::LETSourceProxyPOD> lw_proxies;
        let.collect_for_grid(this, lw_proxies);
        for (std::size_t si = 0; si < lw_proxies.size(); si++) {
          const auto &st = lw_proxies[si];
          const FLOAT ppos[3] = {st.px, st.py, st.pz};
          for (dim = 0; dim < GridRank; dim++) {
            const bool is_periodic = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(dim);
            for (i = 0, index = GridStartIndex[dim]; i < ActiveDims[dim]; i++, index++) {
              FLOAT dr = fabs(CellLeftEdge[dim][index] + 0.5 * CellWidth[dim][0] - ppos[dim]);
              if (is_periodic)
                dr = enzo::min(dr, DomainWidth[dim] - dr);
              ddr2[dim][i] = dr * dr;
            }
          }

          const double kdr2_d = st.kdr2_lw;
          const FLOAT *ddr2_x = ddr2[0];
          const FLOAT *ddr2_y = ddr2[1];
          const FLOAT *ddr2_z = ddr2[2];
          const bool overwrite_pass = (can_overwrite_first && si == 0);

          if (overwrite_pass) {
            apply_lw_star_field_cpu<true>(kdiss_field, ddr2_x, ddr2_y, ddr2_z, nx_act, ny_act,
                                          nz_act, gs0, gs1, gs2, gdim0, gdim1, kdr2_d, dil_r2_d,
                                          par_k);
          } else {
            apply_lw_star_field_cpu<false>(kdiss_field, ddr2_x, ddr2_y, ddr2_z, nx_act, ny_act,
                                           nz_act, gs0, gs1, gs2, gdim0, gdim1, kdr2_d, dil_r2_d,
                                           par_k);
          }
        }
        kdissH2IActiveNonZero = TRUE;
      }
    }
  }

  return SUCCESS;
}

namespace {

using enzo::rt::lw_dev::LETGpuOctreeNode;
using enzo::rt::lw_dev::LWGpuGridBox;
using enzo::rt::lw_dev::LWGpuRelProxy;
using enzo::rt::lw_dev::LWGridDesc;
using enzo::rt::lw_dev::LWStarDesc;
using enzo::rt::lw_dev::min_periodic_dist_sq_pt_box_dev;

inline std::int32_t lw_grid_tiles_x4(int nx, int ny, int nz) noexcept {
  const std::int64_t nx4 = static_cast<std::int64_t>((nx + 3) >> 2);
  const std::int64_t np = nx4 * static_cast<std::int64_t>(ny) * static_cast<std::int64_t>(nz);
  return static_cast<std::int32_t>((np + 255) / 256);
}

struct LWHostJob {
  grid *g;
  Real *kdiss_field;
  FLOAT c0;
  FLOAT c1;
  FLOAT c2;
  FLOAT cw0;
  FLOAT cw1;
  FLOAT cw2;
  int gs0;
  int gs1;
  int gs2;
  int nx;
  int ny;
  int nz;
  int gd0;
  int gd1;
  bool overwrite;
  int star_offset;
  int star_count;
};

// Recursively flattens SourceClusteringTree nodes intersecting the grid AABB [gleft, gright]
// into LWStarDesc proxies with kdr2 = LWLuminosity * factor_lw [code length^2 / TimeUnits].
// Wraps distances along periodic axes using domain widths dw and opens nodes when
// ClusteringRadius^2 > (angle * min_dist)^2. Host-only tree traversal.
inline void collect_lw_tree_for_grid(const SuperSourceEntry *leaf, const FLOAT gleft[3],
                                     const FLOAT gright[3], const FLOAT dw[3], const bool per[3],
                                     Real angle, std::vector<LWStarDesc> &out, double factor_lw) {
  if (leaf == nullptr) {
    return;
  }
  // Compute periodic minimum-image squared distance from node position to the grid AABB.
  double min_r2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    FLOAT dist = FLOAT(0.0);
    if (leaf->Position[d] < gleft[d]) {
      dist = gleft[d] - leaf->Position[d];
    } else if (leaf->Position[d] > gright[d]) {
      dist = leaf->Position[d] - gright[d];
    }
    if (per[d] && dist > FLOAT(0.0)) {
      const FLOAT alt_wrap = (leaf->Position[d] < gleft[d])
                                 ? std::max(FLOAT(0.0), (leaf->Position[d] + dw[d]) - gright[d])
                                 : std::max(FLOAT(0.0), gleft[d] - (leaf->Position[d] - dw[d]));
      if (alt_wrap < dist) {
        dist = alt_wrap;
      }
    }
    min_r2 += static_cast<double>(dist) * static_cast<double>(dist);
  }
  // Open node when ClusteringRadius exceeds angle * min_dist; otherwise emit monopole proxy.
  const double cr = static_cast<double>(leaf->ClusteringRadius);
  const double ang = static_cast<double>(angle);
  const bool open = (leaf->ChildSource[0] != nullptr || leaf->ChildSource[1] != nullptr) &&
                    (min_r2 <= 0.0 || cr * cr > ang * ang * min_r2);
  if (open) {
    collect_lw_tree_for_grid(leaf->ChildSource[0], gleft, gright, dw, per, angle, out, factor_lw);
    collect_lw_tree_for_grid(leaf->ChildSource[1], gleft, gright, dw, per, angle, out, factor_lw);
  } else if (leaf->LWLuminosity > Real(0.0)) {
    LWStarDesc st{};
    st.px = leaf->Position[0];
    st.py = leaf->Position[1];
    st.pz = leaf->Position[2];
    st.kdr2 = static_cast<double>(leaf->LWLuminosity) * factor_lw;
    out.push_back(st);
  }
}

}  // namespace

namespace {

// GPU-offloadable multi-band optically thin descriptors and single-cell evaluator.
ENZO_BEGIN_DECLARE_TARGET

struct OTMultiBandGridDesc {
  const Real *dens;
  const Real *te;
  const Real *ge;
  const Real *vx;
  const Real *vy;
  const Real *vz;
  const Real *bx;
  const Real *by;
  const Real *bz;
  const Real *de;
  const Real *hi;
  const Real *hii;
  const Real *hei;
  const Real *heii;
  const Real *heiii;
  const Real *hm;
  const Real *h2i;
  const Real *h2ii;
  const Real *metal;
  const Real *sn_colour;
  Real *kdiss_h2i;
  Real *kph_hm;
  Real *kdiss_h2ii;
  Real *fuv_rate;
  Real *pe_heating;
  FLOAT c0;
  FLOAT c1;
  FLOAT c2;
  FLOAT cw0;
  FLOAT cw1;
  FLOAT cw2;
  double dil_r2_fuv;
  double dx_shield_cm;
  int gs0;
  int gs1;
  int gs2;
  int nx;
  int ny;
  int nz;
  int gd0;
  int gd1;
  int overwrite_lw;
  int overwrite_ir;
  int proxy_offset;
  int proxy_count;
};

struct OTMultiBandStepParams {
  enzo::pe::PEUnitContext pe_ctx;
  FLOAT dw0;
  FLOAT dw1;
  FLOAT dw2;
  double dil_r2_lw;
  double g_bg_cgs;
  int do_lw;
  int do_fuv;
  int p0;
  int p1;
  int p2;
};

// Evaluates optically thin LW, H-, H2II, and 5.6-11.2 eV FUV/PE heating rates for a single
// cell (cx, cy, cz) [code length] by summing CSR LETSourceProxyPOD entries in registers
// (maxLOCAL = 0 style, zero heap allocation). LW/IR/H2II soften at sp.dil_r2_lw (1 AU);
// FUV softens at gd.dil_r2_fuv (0.25 * dx), adds sp.g_bg_cgs [erg s^-1 cm^-2], converts
// to code FUVRate, and updates PeHeatingRate with local dust self-shielding dx_shield_cm.
inline void eval_ot_multiband_cell(const OTMultiBandGridDesc &gd, const OTMultiBandStepParams &sp,
                                   const enzo::rt::LETSourceProxyPOD *proxies, std::size_t cell,
                                   FLOAT cx, FLOAT cy, FLOAT cz) noexcept {
  double acc_lw =
      (gd.kdiss_h2i != nullptr && !gd.overwrite_lw) ? static_cast<double>(gd.kdiss_h2i[cell]) : 0.0;
  double acc_hm = 0.0;
  double acc_h2ii = 0.0;
  double acc_fuv_cgs = sp.g_bg_cgs;

  // Sum softened 1/r^2 contributions across all CSR proxies assigned to this grid.
  const int p_end = gd.proxy_offset + gd.proxy_count;
  const bool p0 = (sp.p0 != 0);
  const bool p1 = (sp.p1 != 0);
  const bool p2 = (sp.p2 != 0);
  for (int si = gd.proxy_offset; si < p_end; ++si) {
    const enzo::rt::LETSourceProxyPOD prx = proxies[si];
    const double r2 =
        periodic_dist_sq_3d(cx, cy, cz, prx.px, prx.py, prx.pz, sp.dw0, sp.dw1, sp.dw2, p0, p1, p2);
    const double r2_lw = (r2 < sp.dil_r2_lw) ? sp.dil_r2_lw : r2;
    if (sp.do_lw != 0 && prx.kdr2_lw > 0.0) {
      acc_lw += prx.kdr2_lw / r2_lw;
    }
    if (prx.kdr2_hm > 0.0) {
      acc_hm += prx.kdr2_hm / r2_lw;
    }
    if (prx.kdr2_h2ii > 0.0) {
      acc_h2ii += prx.kdr2_h2ii / r2_lw;
    }
    if (sp.do_fuv != 0 && prx.fuv_flux_r2 > 0.0) {
      const double r2_fuv = (r2 < gd.dil_r2_fuv) ? gd.dil_r2_fuv : r2;
      acc_fuv_cgs += prx.fuv_flux_r2 / r2_fuv;
    }
  }

  // Write or additively accumulate LW, H-, and H2II code photo-rates [TimeUnits^-1].
  if (sp.do_lw != 0 && gd.kdiss_h2i != nullptr) {
    gd.kdiss_h2i[cell] = static_cast<Real>(acc_lw);
  }
  if (gd.kph_hm != nullptr) {
    if (gd.overwrite_ir != 0) {
      gd.kph_hm[cell] = static_cast<Real>(acc_hm);
    } else if (acc_hm > 0.0) {
      gd.kph_hm[cell] += static_cast<Real>(acc_hm);
    }
  }
  if (gd.kdiss_h2ii != nullptr) {
    if (gd.overwrite_ir != 0) {
      gd.kdiss_h2ii[cell] = static_cast<Real>(acc_h2ii);
    } else if (acc_h2ii > 0.0) {
      gd.kdiss_h2ii[cell] += static_cast<Real>(acc_h2ii);
    }
  }
  // Convert CGS FUV flux to code FUVRate and evaluate shielded PE heating rate.
  if (sp.do_fuv != 0) {
    if (gd.fuv_rate != nullptr) {
      gd.fuv_rate[cell] = static_cast<Real>(acc_fuv_cgs * sp.pe_ctx.inv_flux_conv);
    }
    if (gd.pe_heating != nullptr) {
      const Real rho = (gd.dens != nullptr) ? gd.dens[cell] : Real(0.0);
      Real met = Real(0.0);
      if (gd.metal != nullptr) {
        met += gd.metal[cell];
      }
      if (gd.sn_colour != nullptr) {
        met += gd.sn_colour[cell];
      }
      gd.pe_heating[cell] =
          enzo::pe::EvaluateCellPEHeatingCode(sp.pe_ctx, acc_fuv_cgs, gd.dx_shield_cm, rho,
                                              (gd.te != nullptr) ? gd.te[cell] : Real(0.0),
                                              (gd.ge != nullptr) ? gd.ge[cell] : Real(0.0),
                                              (gd.vx != nullptr) ? gd.vx[cell] : Real(0.0),
                                              (gd.vy != nullptr) ? gd.vy[cell] : Real(0.0),
                                              (gd.vz != nullptr) ? gd.vz[cell] : Real(0.0),
                                              (gd.bx != nullptr) ? gd.bx[cell] : Real(0.0),
                                              (gd.by != nullptr) ? gd.by[cell] : Real(0.0),
                                              (gd.bz != nullptr) ? gd.bz[cell] : Real(0.0),
                                              (gd.hi != nullptr) ? gd.hi[cell] : Real(0.0),
                                              (gd.hii != nullptr) ? gd.hii[cell] : Real(0.0),
                                              (gd.hei != nullptr) ? gd.hei[cell] : Real(0.0),
                                              (gd.heii != nullptr) ? gd.heii[cell] : Real(0.0),
                                              (gd.heiii != nullptr) ? gd.heiii[cell] : Real(0.0),
                                              (gd.hm != nullptr) ? gd.hm[cell] : Real(0.0),
                                              (gd.h2i != nullptr) ? gd.h2i[cell] : Real(0.0),
                                              (gd.h2ii != nullptr) ? gd.h2ii[cell] : Real(0.0),
                                              (gd.de != nullptr) ? gd.de[cell] : Real(0.0), met);
    }
  }
}

// End GPU-offloadable multi-band optically thin descriptors and cell evaluator.
ENZO_END_DECLARE_TARGET

// Tier-1 persistent VRAM cache for GPU LET octree grid geometry (d_grids, d_boxes, d_toffs,
// d_ow): completely independent of star luminosities or octree centroids, giving ~100% hit rate
// across RT substeps within the same hierarchy epoch and cutting H2D from ~5.5 MiB to ~8 KiB/step.
struct LWGpuGridGeomCache {
  bool valid = false;
  int dev = -1;
  int num_input_grids = 0;
  std::size_t n_gpu_grids = 0;
  std::size_t cap_grids = 0;
  std::int32_t total_tiles = 0;
  std::int32_t total_tiles_x4 = 0;
  int ref_nbf = 0;
  int ref_kdiss_num = -1;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  LWGridDesc *d_grids = nullptr;
  std::size_t grids_cap_bytes = 0;
  LWGpuGridBox *d_boxes = nullptr;
  std::size_t boxes_cap_bytes = 0;
  std::int32_t *d_toffs = nullptr;
  std::size_t toffs_cap_bytes = 0;
  std::int32_t *d_toffs_x4 = nullptr;
  std::size_t toffs_x4_cap_bytes = 0;
  std::uint8_t *d_ow = nullptr;
  std::size_t ow_cap_bytes = 0;
  // Persistent grow-only LW workspace slabs & pinned async tail staging buffer.
  int ws_dev = -1;
  LWGpuRelProxy *d_rel_ws = nullptr;
  std::size_t rel_ws_cap_bytes = 0;
  std::int32_t *d_pcnt_ws = nullptr;
  std::size_t pcnt_ws_cap_bytes = 0;
  void *h_tail_pinned = nullptr;
  std::size_t h_tail_cap_bytes = 0;
  std::uint64_t tail_busy_epoch = 0;
  std::vector<grid *> input_grids;
  std::vector<std::uint64_t> input_ids;
  std::vector<const Real *> input_d_kdiss;
  std::vector<std::uint8_t> input_ow;
  std::vector<int> input_dims;
  std::vector<FLOAT> input_le;
  std::vector<FLOAT> input_cw;
  std::vector<std::int32_t> host_toffs;
  std::vector<std::int32_t> host_toffs_x4;
};

static LWGpuGridGeomCache g_lw_grid_geom_cache;
static bool g_lw_geom_evictor_registered = false;

void evict_lw_geom_vram_cache() noexcept {
  LWGpuGridGeomCache &gc = g_lw_grid_geom_cache;
#if defined(ENZO_GPU_GRAPHS)
  if (gc.tail_busy_epoch != 0u && gc.tail_busy_epoch == enzo::graph::current_sync_epoch()) {
    enzo::graph::sync_active_backend_if_dirty();
  }
  gc.tail_busy_epoch = 0u;
#endif
  if (gc.d_grids != nullptr) {
    enzo::device_pool::free_device_slab(gc.d_grids, gc.grids_cap_bytes);
    enzo::device_pool::free_device_slab(gc.d_boxes, gc.boxes_cap_bytes);
    enzo::device_pool::free_device_slab(gc.d_toffs, gc.toffs_cap_bytes);
    if (gc.d_toffs_x4 != nullptr) {
      enzo::device_pool::free_device_slab(gc.d_toffs_x4, gc.toffs_x4_cap_bytes);
    }
    enzo::device_pool::free_device_slab(gc.d_ow, gc.ow_cap_bytes);
    gc.d_grids = nullptr;
    gc.d_boxes = nullptr;
    gc.d_toffs = nullptr;
    gc.d_toffs_x4 = nullptr;
    gc.d_ow = nullptr;
    gc.grids_cap_bytes = 0;
    gc.boxes_cap_bytes = 0;
    gc.toffs_cap_bytes = 0;
    gc.toffs_x4_cap_bytes = 0;
    gc.ow_cap_bytes = 0;
    gc.cap_grids = 0;
  }
  if (gc.d_rel_ws != nullptr) {
    enzo::device_pool::free_device_slab(gc.d_rel_ws, gc.rel_ws_cap_bytes);
    gc.d_rel_ws = nullptr;
    gc.rel_ws_cap_bytes = 0;
  }
  if (gc.d_pcnt_ws != nullptr) {
    enzo::device_pool::free_device_slab(gc.d_pcnt_ws, gc.pcnt_ws_cap_bytes);
    gc.d_pcnt_ws = nullptr;
    gc.pcnt_ws_cap_bytes = 0;
  }
  if (gc.h_tail_pinned != nullptr) {
    enzo::device_pool::free_host_slab(gc.h_tail_pinned, gc.h_tail_cap_bytes);
    gc.h_tail_pinned = nullptr;
    gc.h_tail_cap_bytes = 0;
  }
  gc.ws_dev = -1;
  gc.valid = false;
  gc.num_input_grids = 0;
  gc.n_gpu_grids = 0;
  gc.total_tiles_x4 = 0;
}

void ensure_lw_geom_evictor_registered() {
  if (!g_lw_geom_evictor_registered) {
    g_lw_geom_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor(&evict_lw_geom_vram_cache);
  }
}

// Dispatches Pass 1 (per-grid Barnes-Hut GPU octree walk with full depth-18 DFS stack)
// and Pass 2 (4-cell X-pencil Montgomery-inverted FP32 direct CUDA blob or OpenMP fallback).
void dispatch_lw_octree_gpu(const LWGridDesc *d_grids, const LWGpuGridBox *d_boxes,
                            const std::int32_t *d_toffs, const std::int32_t *d_toffs_x4,
                            const std::uint8_t *d_ow, const LWStarDesc *d_unique,
                            const LETGpuOctreeNode *d_nodes,
                            const std::vector<LWStarDesc> &h_unique, std::size_t n_gpu_grids,
                            std::int32_t total_tiles, std::int32_t total_tiles_x4,
                            std::size_t max_per_grid, double theta_sq, double active_dil_r2,
                            FLOAT dw0, FLOAT dw1, FLOAT dw2, bool p0, bool p1, bool p2,
                            enzo::staging::StagingPack *deferred_pack = nullptr) {
  double max_kdr2 = 0.0;
  for (const auto &st : h_unique) {
    if (st.kdr2 > max_kdr2) {
      max_kdr2 = st.kdr2;
    }
  }
  const std::size_t rel_bytes = n_gpu_grids * max_per_grid * sizeof(LWGpuRelProxy);
  const bool dil_ok =
      (active_dil_r2 == 0.0 || (active_dil_r2 >= 1.0e-30 && active_dil_r2 <= 1.0e30));
  const bool use_fp32_rel =
      (sizeof(Real) == 4 && dil_ok && max_kdr2 <= 1.0e30 && dw0 <= FLOAT(1.0e15) &&
       dw1 <= FLOAT(1.0e15) && dw2 <= FLOAT(1.0e15) && rel_bytes <= 1024ull * 1024ull * 1024ull);

  const std::size_t pcnt_bytes = n_gpu_grids * sizeof(std::int32_t);
  ensure_lw_geom_evictor_registered();
  LWGpuGridGeomCache &gc_ws = g_lw_grid_geom_cache;
  const int cur_ws_dev = enzo::target::target_device();
  if (gc_ws.ws_dev != cur_ws_dev) {
    if (gc_ws.d_rel_ws != nullptr) {
      enzo::device_pool::free_device_slab(gc_ws.d_rel_ws, gc_ws.rel_ws_cap_bytes);
      gc_ws.d_rel_ws = nullptr;
      gc_ws.rel_ws_cap_bytes = 0;
    }
    if (gc_ws.d_pcnt_ws != nullptr) {
      enzo::device_pool::free_device_slab(gc_ws.d_pcnt_ws, gc_ws.pcnt_ws_cap_bytes);
      gc_ws.d_pcnt_ws = nullptr;
      gc_ws.pcnt_ws_cap_bytes = 0;
    }
    gc_ws.ws_dev = cur_ws_dev;
  }
  if (gc_ws.d_pcnt_ws == nullptr || gc_ws.pcnt_ws_cap_bytes < pcnt_bytes) {
    if (gc_ws.d_pcnt_ws != nullptr) {
      enzo::device_pool::free_device_slab(gc_ws.d_pcnt_ws, gc_ws.pcnt_ws_cap_bytes);
    }
    const std::size_t alloc_b = enzo::staging::align128(pcnt_bytes + pcnt_bytes / 4u);
    gc_ws.d_pcnt_ws = static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(alloc_b));
    gc_ws.pcnt_ws_cap_bytes = alloc_b;
  }
  std::int32_t *d_proxy_cnts = gc_ws.d_pcnt_ws;
  const std::int32_t ng_i32 = static_cast<std::int32_t>(n_gpu_grids);
  const std::int32_t mpg_i32 = static_cast<std::int32_t>(max_per_grid);
  const std::uint8_t p0_u8 = p0 ? 1u : 0u;
  const std::uint8_t p1_u8 = p1 ? 1u : 0u;
  const std::uint8_t p2_u8 = p2 ? 1u : 0u;

  if (use_fp32_rel) {
    // Pure-FP32 relative-proxy fast path: Pass 1 computes exact FP64 (st.p - gd.c0) once
    // per (grid, proxy) into 16B float4 LWGpuRelProxy, eliminating ALL FP64 arithmetic and
    // indirect gathers from Pass 2.
    if (gc_ws.d_rel_ws == nullptr || gc_ws.rel_ws_cap_bytes < rel_bytes) {
      if (gc_ws.d_rel_ws != nullptr) {
        enzo::device_pool::free_device_slab(gc_ws.d_rel_ws, gc_ws.rel_ws_cap_bytes);
      }
      const std::size_t alloc_b = enzo::staging::align128(rel_bytes + rel_bytes / 4u);
      gc_ws.d_rel_ws =
          static_cast<LWGpuRelProxy *>(enzo::device_pool::alloc_device_slab(alloc_b));
      gc_ws.rel_ws_cap_bytes = alloc_b;
    }
    LWGpuRelProxy *d_rel = gc_ws.d_rel_ws;
    const float dil_r2_f = static_cast<float>(active_dil_r2);

    bool ran_direct = false;
#if defined(ENZO_GPU_GRAPHS)
    if (d_toffs_x4 != nullptr && total_tiles_x4 > 0 && enzo::graph::graphs_enabled()) {
      void *d_stage = (deferred_pack != nullptr) ? deferred_pack->device_base() : nullptr;
      const void *h_stage = (deferred_pack != nullptr) ? deferred_pack->host_base() : nullptr;
      const std::size_t h2d_bytes = (deferred_pack != nullptr) ? deferred_pack->total_bytes() : 0u;
      ran_direct = enzo::graph::global_moray_wavefront_graph().try_lw_octree_rel_x4(
          d_stage, h_stage, h2d_bytes, d_grids, d_boxes, d_toffs_x4, d_ow, d_nodes, d_unique, d_rel,
          d_proxy_cnts, ng_i32, total_tiles_x4, mpg_i32, dw0, dw1, dw2, p0_u8, p1_u8, p2_u8,
          theta_sq, dil_r2_f);
    }
#endif
    if (ran_direct) {
      return;
    }
    if (deferred_pack != nullptr) {
      deferred_pack->upload(0, enzo::target::FieldGroupIndex::kCount);
    }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_grids, d_boxes, d_nodes, d_unique, d_rel, d_proxy_cnts)    \
    firstprivate(ng_i32, mpg_i32, dw0, dw1, dw2, p0_u8, p1_u8, p2_u8, theta_sq)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t gi = 0; gi < ng_i32; ++gi) {
      enzo::rt::lw_dev::lw_octree_walk_rel_item(gi, d_grids, d_boxes, d_nodes, d_unique, d_rel,
                                                d_proxy_cnts, mpg_i32, dw0, dw1, dw2, p0_u8, p1_u8,
                                                p2_u8, theta_sq);
    }

    const float dw0_f = static_cast<float>(dw0);
    const float dw1_f = static_cast<float>(dw1);
    const float dw2_f = static_cast<float>(dw2);
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, n_gpu_grids, total_tiles, [=](std::int32_t grid_idx, std::int32_t aidx_i32) {
          const LWGridDesc gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          const int nact = gd.nx * gd.ny * gd.nz;
          if (aidx < nact) {
            int ii = 0, jj = 0, kk = 0;
            enzo::geo::unflatten_3d_plane(aidx, gd.nx, gd.nx * gd.ny, ii, jj, kk);
            const std::size_t cell =
                enzo::geo::grid_offset_3d(ii + gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
            const bool do_ow = (d_ow != nullptr) ? (d_ow[grid_idx] != 0u) : (gd.overwrite != 0);
            const std::int32_t raw_cnt = d_proxy_cnts[grid_idx];
            if (raw_cnt == 0) {
              if (do_ow) {
                gd.d_kdiss[cell] = Real(0.0);
              }
            } else {
              const float x_rel = (static_cast<float>(ii) - 0.5f * static_cast<float>(gd.nx - 1)) *
                                  static_cast<float>(gd.cw0);
              const float y_rel = (static_cast<float>(jj) - 0.5f * static_cast<float>(gd.ny - 1)) *
                                  static_cast<float>(gd.cw1);
              const float z_rel = (static_cast<float>(kk) - 0.5f * static_cast<float>(gd.nz - 1)) *
                                  static_cast<float>(gd.cw2);
              float acc = do_ow ? 0.0f : static_cast<float>(gd.d_kdiss[cell]);
              const LWGpuRelProxy *rps =
                  d_rel + static_cast<std::size_t>(grid_idx) * static_cast<std::size_t>(mpg_i32);
              const float dil_l = dil_r2_f;
              if (raw_cnt > 0) {
                // Wrap-free fast path (>99.9% of AMR grids): zero periodic wrap ops or dw loads.
                const std::int32_t cnt = raw_cnt;
                if (dil_l >= 1.0e-30f) {
#if defined(__NVPTX__)
                  // Manual 4-way ILP unroll overlaps 4 LDG.128 + 4 MUFU.RCP SFU ops + 4 NR FMAs.
                  float acc0 = acc, acc1 = 0.0f, acc2 = 0.0f, acc3 = 0.0f;
                  std::int32_t k = 0;
                  for (; k + 3 < cnt; k += 4) {
                    const LWGpuRelProxy p0_v = rps[k];
                    const LWGpuRelProxy p1_v = rps[k + 1];
                    const LWGpuRelProxy p2_v = rps[k + 2];
                    const LWGpuRelProxy p3_v = rps[k + 3];
                    const float dx0 = x_rel - p0_v.rx, dy0 = y_rel - p0_v.ry, dz0 = z_rel - p0_v.rz;
                    const float dx1 = x_rel - p1_v.rx, dy1 = y_rel - p1_v.ry, dz1 = z_rel - p1_v.rz;
                    const float dx2 = x_rel - p2_v.rx, dy2 = y_rel - p2_v.ry, dz2 = z_rel - p2_v.rz;
                    const float dx3 = x_rel - p3_v.rx, dy3 = y_rel - p3_v.ry, dz3 = z_rel - p3_v.rz;
                    const float r20 = fmaf(dx0, dx0, fmaf(dy0, dy0, dz0 * dz0));
                    const float r21 = fmaf(dx1, dx1, fmaf(dy1, dy1, dz1 * dz1));
                    const float r22 = fmaf(dx2, dx2, fmaf(dy2, dy2, dz2 * dz2));
                    const float r23 = fmaf(dx3, dx3, fmaf(dy3, dy3, dz3 * dz3));
                    const float c0 = (r20 < dil_l) ? dil_l : r20;
                    const float c1 = (r21 < dil_l) ? dil_l : r21;
                    const float c2 = (r22 < dil_l) ? dil_l : r22;
                    const float c3 = (r23 < dil_l) ? dil_l : r23;
                    float i0, i1, i2, i3;
                    asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(i0) : "f"(c0));
                    asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(i1) : "f"(c1));
                    asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(i2) : "f"(c2));
                    asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(i3) : "f"(c3));
                    i0 = fmaf(i0, fmaf(-c0, i0, 1.0f), i0);
                    i1 = fmaf(i1, fmaf(-c1, i1, 1.0f), i1);
                    i2 = fmaf(i2, fmaf(-c2, i2, 1.0f), i2);
                    i3 = fmaf(i3, fmaf(-c3, i3, 1.0f), i3);
                    acc0 = fmaf(p0_v.kdr2, i0, acc0);
                    acc1 = fmaf(p1_v.kdr2, i1, acc1);
                    acc2 = fmaf(p2_v.kdr2, i2, acc2);
                    acc3 = fmaf(p3_v.kdr2, i3, acc3);
                  }
                  acc = (acc0 + acc1) + (acc2 + acc3);
                  for (; k < cnt; ++k) {
                    const LWGpuRelProxy pr = rps[k];
                    const float dx = x_rel - pr.rx;
                    const float dy = y_rel - pr.ry;
                    const float dz = z_rel - pr.rz;
                    const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz));
                    const float r2c = (r2 < dil_l) ? dil_l : r2;
                    float inv_r2;
                    asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(inv_r2) : "f"(r2c));
                    inv_r2 = fmaf(inv_r2, fmaf(-r2c, inv_r2, 1.0f), inv_r2);
                    acc = fmaf(pr.kdr2, inv_r2, acc);
                  }
#else
                  for (std::int32_t k = 0; k < cnt; ++k) {
                    const LWGpuRelProxy pr = rps[k];
                    const float dx = x_rel - pr.rx;
                    const float dy = y_rel - pr.ry;
                    const float dz = z_rel - pr.rz;
                    const float r2 = dx * dx + dy * dy + dz * dz;
                    const float r2c = (r2 < dil_l) ? dil_l : r2;
                    acc += pr.kdr2 / r2c;
                  }
#endif
                } else if (dil_l > 0.0f) {
#if defined(__clang__)
#pragma clang loop unroll_count(4)
#endif
                  for (std::int32_t k = 0; k < cnt; ++k) {
                    const LWGpuRelProxy pr = rps[k];
                    const float dx = x_rel - pr.rx;
                    const float dy = y_rel - pr.ry;
                    const float dz = z_rel - pr.rz;
                    const float r2 = dx * dx + dy * dy + dz * dz;
                    const float r2c = (r2 < dil_l) ? dil_l : r2;
                    acc += pr.kdr2 / r2c;
                  }
                } else {
                  for (std::int32_t k = 0; k < cnt; ++k) {
                    const LWGpuRelProxy pr = rps[k];
                    const float dx = x_rel - pr.rx;
                    const float dy = y_rel - pr.ry;
                    const float dz = z_rel - pr.rz;
                    const float r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 > 0.0f) {
                      acc += pr.kdr2 / r2;
                    }
                  }
                }
              } else {
                const std::int32_t cnt = -raw_cnt;
                const float dw0_l = dw0_f;
                const float dw1_l = dw1_f;
                const float dw2_l = dw2_f;
                for (std::int32_t k = 0; k < cnt; ++k) {
                  const LWGpuRelProxy pr = rps[k];
                  float fx = fabsf(x_rel - pr.rx);
                  float fy = fabsf(y_rel - pr.ry);
                  float fz = fabsf(z_rel - pr.rz);
                  if (p0) {
                    const float aw = dw0_l - fx;
                    fx = (aw < fx) ? aw : fx;
                  }
                  if (p1) {
                    const float aw = dw1_l - fy;
                    fy = (aw < fy) ? aw : fy;
                  }
                  if (p2) {
                    const float aw = dw2_l - fz;
                    fz = (aw < fz) ? aw : fz;
                  }
                  const float r2 = fx * fx + fy * fy + fz * fz;
                  const float r2c = (r2 < dil_l) ? dil_l : r2;
                  if (r2c >= 1.0e-30f) {
#if defined(__NVPTX__)
                    float inv_r2;
                    asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(inv_r2) : "f"(r2c));
                    inv_r2 = fmaf(inv_r2, fmaf(-r2c, inv_r2, 1.0f), inv_r2);
                    acc = fmaf(pr.kdr2, inv_r2, acc);
#else
                    acc += pr.kdr2 / r2c;
#endif
                  } else if (r2c > 0.0f) {
                    acc += pr.kdr2 / r2c;
                  }
                }
              }
              gd.d_kdiss[cell] = static_cast<Real>(acc);
            }
          }
        });
  } else {
    if (deferred_pack != nullptr) {
      deferred_pack->upload(0, enzo::target::FieldGroupIndex::kCount);
    }
    const std::size_t pid_bytes = n_gpu_grids * max_per_grid * sizeof(std::uint16_t);
    std::uint16_t *d_proxy_ids =
        static_cast<std::uint16_t *>(enzo::device_pool::alloc_device_slab(pid_bytes));
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_boxes, d_nodes, d_unique, d_proxy_ids, d_proxy_cnts)       \
    firstprivate(ng_i32, mpg_i32, dw0, dw1, dw2, p0, p1, p2, theta_sq)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t gi = 0; gi < ng_i32; ++gi) {
      const LWGpuGridBox bx = d_boxes[gi];
      std::uint16_t *out_ids =
          d_proxy_ids + static_cast<std::size_t>(gi) * static_cast<std::size_t>(mpg_i32);
      std::int32_t cnt = 0;
      std::int32_t stk[enzo::rt::kOctreeDfsStackCap];
      int sp = 0;
      stk[sp++] = 0;
      while (sp > 0) {
        const std::int32_t nidx = stk[--sp];
        const LETGpuOctreeNode nd = d_nodes[nidx];
        bool open_it = false;
        if (nd.leaf_count > 1 && nd.eff_size_sq > 0.0) {
          const double min_d2 =
              min_periodic_dist_sq_pt_box_dev(nd.px, nd.py, nd.pz, bx.lo0, bx.lo1, bx.lo2, bx.hi0,
                                              bx.hi1, bx.hi2, dw0, dw1, dw2, p0, p1, p2);
          open_it = (min_d2 <= 0.0) || (nd.eff_size_sq > theta_sq * min_d2);
        }
        if (!open_it) {
          if (d_unique[nd.proxy_idx].kdr2 > 0.0 && cnt < mpg_i32) {
            out_ids[cnt++] = static_cast<std::uint16_t>(nd.proxy_idx);
          }
          continue;
        }
        if (nd.is_leaf != 0) {
          const std::int32_t i_end = nd.leaf_begin + nd.leaf_count;
          for (std::int32_t li = nd.leaf_begin; li < i_end; ++li) {
            if (d_unique[li].kdr2 > 0.0 && cnt < mpg_i32) {
              out_ids[cnt++] = static_cast<std::uint16_t>(li);
            }
          }
          continue;
        }
        for (int c = 7; c >= 0; --c) {
          if (nd.children[c] >= 0 && sp < enzo::rt::kOctreeDfsStackCap) {
            stk[sp++] = nd.children[c];
          }
        }
      }
      d_proxy_cnts[gi] = cnt;
    }

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, n_gpu_grids, total_tiles, [=](std::int32_t grid_idx, std::int32_t aidx_i32) {
          const LWGridDesc gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          const int nact = gd.nx * gd.ny * gd.nz;
          if (aidx < nact) {
            int ii = 0, jj = 0, kk = 0;
            enzo::geo::unflatten_3d_plane(aidx, gd.nx, gd.nx * gd.ny, ii, jj, kk);
            const std::size_t cell =
                enzo::geo::grid_offset_3d(ii + gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
            const bool do_ow = (d_ow != nullptr) ? (d_ow[grid_idx] != 0u) : (gd.overwrite != 0);
            const std::int32_t cnt = d_proxy_cnts[grid_idx];
            if (cnt == 0) {
              if (do_ow) {
                gd.d_kdiss[cell] = Real(0.0);
              }
            } else {
              const FLOAT cx = gd.c0 + static_cast<FLOAT>(ii) * gd.cw0;
              const FLOAT cy = gd.c1 + static_cast<FLOAT>(jj) * gd.cw1;
              const FLOAT cz = gd.c2 + static_cast<FLOAT>(kk) * gd.cw2;
              Real acc = do_ow ? Real(0.0) : gd.d_kdiss[cell];
              const std::uint16_t *pids = d_proxy_ids + static_cast<std::size_t>(grid_idx) *
                                                            static_cast<std::size_t>(mpg_i32);
              for (std::int32_t k = 0; k < cnt; ++k) {
                const LWStarDesc st = d_unique[pids[k]];
                const double r2 =
                    periodic_dist_sq_3d(cx, cy, cz, st.px, st.py, st.pz, dw0, dw1, dw2, p0, p1, p2);
                acc += lw_inv_r2_contrib(st.kdr2, r2, active_dil_r2);
              }
              gd.d_kdiss[cell] = acc;
            }
          }
        });
    enzo::device_pool::free_device_slab(d_proxy_ids, pid_bytes);
  }
}

}  // namespace

// Purpose:
//   Batched CPU/GPU evaluation of optically thin LW (kdissH2I), IR/H- (kphHM), H2+
//   (kdissH2II), and 5.6-11.2 eV FUV / photoelectric heating (FUVRate, PeHeatingRate) across
//   an array of 3D grids at EvalTime [code time].
//
// Physics & Discretization:
//   Sums per-grid DistributedSourceLET CSR proxies via eval_ot_multiband_cell with 1 AU
//   softening for LW/IR/H2II and 0.25 * dx softening for FUV. Adds the Haardt & Madau (2012)
//   5.6-11.2 eV background G_bg(z) [erg s^-1 cm^-2] evaluated at physical redshift
//   z = 1 / (a * a_units) - 1 (or RadiationFieldRedshift when non-comoving) and applies local
//   dust self-shielding over dx_shield_cm = dx * LengthUnits (Emerick et al. 2019).
//
// Algorithm Steps:
//   Step 1: Ensure DistributedSourceLET is built (serial lazy init only) and assemble CGS
//           unit conversions, redshift, PEUnitContext, and periodicity flags.
//   Step 2: Filter local 3D grids, collect flattened CSR proxies, resolve field slots, and
//           partition device-valid baryon slabs vs. host-resident grids.
//   Step 3: Stage descriptors, 256-cell tile offsets, and CSR proxies through StagingPack and
//           launch a single batched GPU kernel via for_each_tile_offsets_batch<256>.
//   Step 4: Evaluate host-resident grids with OpenMP across grids (or k-planes for 1 grid).
//
// Residency & Invariants:
//   Under MPI, DistributedSourceLET::ensure_built must be called collectively prior to entry.
//   Device-valid kBaryons slabs remain on device via RequireOnDevice (zero D2H bounce);
//   CSR proxy indices are checked against INT_MAX.
int grid::EvaluateOpticallyThinRadiationBatch(grid **Grids, int NumberOfGrids, FLOAT EvalTime,
                                              [[maybe_unused]] int NumberOfSources) {
  if (NumberOfGrids <= 0 || Grids == NULL) {
    return SUCCESS;
  }

  // Step 1: Ensure LET is ready (collective pre-build required under MPI) and get units.
  auto &let = enzo::rt::DistributedSourceLET::instance();
  if (ProblemType != 50 && let.generation() == 0) {
    if (NumberOfProcessors > 1) {
      ENZO_FAIL(
          "DistributedSourceLET::ensure_built must be called collectively before "
          "EvaluateOpticallyThinRadiationBatch under MPI.\n");
    }
    let.ensure_built(Grids, NumberOfGrids, EvalTime, Real(-1.0), /*collective_exchange=*/false);
  }

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, EvalTime);

  // Convert expansion factor to physical redshift using a_units = 1 / (1 + InitialRedshift).
  double redshift =
      (RadiationFieldRedshift >= Real(0.0)) ? static_cast<double>(RadiationFieldRedshift) : 0.0;
  if (ComovingCoordinates) {
    FLOAT a = 1.0, dadt = 0.0;
    CosmologyComputeExpansionFactor(EvalTime, &a, &dadt);
    const double a_units = 1.0 / (1.0 + static_cast<double>(InitialRedshift));
    if (static_cast<double>(a) * a_units > 0.0) {
      redshift = 1.0 / (static_cast<double>(a) * a_units) - 1.0;
    }
  }

  // Build shared step parameters including PEUnitContext and HM2012 FUV background G_bg(z).
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_ot_fuv = enzo::rt::IsOpticallyThinFUVActive();
  const bool want_ot_ir = enzo::rt::IsOpticallyThinIRActive();
  const bool want_ot_lw = enzo::rt::IsOpticallyThinLWActive() && (MultiSpecies > 1);

  const double len_u = static_cast<double>(LengthUnits);
  const double dil_r_lw = AU_cm / len_u;
  const bool periodic_ot = (!RadiativeTransfer) || (RadiativeTransferPeriodicBoundary != 0);

  OTMultiBandStepParams sp{};
  sp.pe_ctx = enzo::pe::MakePEUnitContext(
      static_cast<double>(DensityUnits), len_u, static_cast<double>(TemperatureUnits),
      static_cast<double>(TimeUnits), static_cast<double>(VelocityUnits),
      static_cast<double>(indiv_p.fuv_temperature_cutoff),
      static_cast<double>(indiv_p.pe_dust_efficiency),
      static_cast<double>(CoolData.HydrogenFractionByMass), Gamma, Mu,
      static_cast<std::int32_t>(MultiSpecies), static_cast<std::int32_t>(indiv_p.pe_dust_model),
      DualEnergyFormalism != 0, enzo::eos::is_mhd_active(), enzo::eos::is_zeus_hydro());
  sp.dw0 = DomainRightEdge[0] - DomainLeftEdge[0];
  sp.dw1 = DomainRightEdge[1] - DomainLeftEdge[1];
  sp.dw2 = DomainRightEdge[2] - DomainLeftEdge[2];
  sp.dil_r2_lw = dil_r_lw * dil_r_lw;
  sp.g_bg_cgs = want_ot_fuv ? enzo::pe::EvaluateHM2012FUVBackgroundCgs(
                                  redshift, indiv_p.use_fuv_background != 0)
                            : 0.0;
  sp.do_lw = want_ot_lw ? 1 : 0;
  sp.do_fuv = want_ot_fuv ? 1 : 0;
  sp.p0 = (periodic_ot && IsDomainPeriodicAxis(0)) ? 1 : 0;
  sp.p1 = (periodic_ot && IsDomainPeriodicAxis(1)) ? 1 : 0;
  sp.p2 = (periodic_ot && IsDomainPeriodicAxis(2)) ? 1 : 0;

  // Step 2: Partition local 3D grids into device and host lists with flattened CSR proxies.
  const bool any_sources = (let.global_source_count() > 0);
  std::vector<enzo::rt::LETSourceProxyPOD> csr_proxies;
  if (any_sources) {
    csr_proxies.reserve(static_cast<std::size_t>(NumberOfGrids) * 16u);
  }
  std::vector<enzo::rt::LETSourceProxyPOD> g_let;

  std::vector<OTMultiBandGridDesc> dev_grids;
  std::vector<std::int32_t> dev_toffs;
  std::vector<OTMultiBandGridDesc> host_grids;
  dev_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  dev_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  dev_toffs.push_back(0);
  host_grids.reserve(static_cast<std::size_t>(NumberOfGrids));

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields == 0) {
      continue;
    }
    if (g->GridRank != 3) {
      if (want_ot_lw || want_ot_fuv || (want_ot_ir && MultiSpecies > 1) || let.has_ir_or_h2ii()) {
        ENZO_VFAIL(
            "EvaluateOpticallyThinRadiationBatch requires 3D grids (GridRank == 3), got "
            "GridRank = {}.\n",
            g->GridRank);
      }
      continue;
    }

    // Check which optically thin output fields are present and update dirty/cache metadata.
    const int f_kdiss_h2i =
        (MultiSpecies > 1) ? FindField(kdissH2I, g->FieldType, g->NumberOfBaryonFields) : -1;
    const int f_kph_hm =
        (MultiSpecies > 1) ? FindField(kphHM, g->FieldType, g->NumberOfBaryonFields) : -1;
    const int f_kdiss_h2ii =
        (MultiSpecies > 1) ? FindField(kdissH2II, g->FieldType, g->NumberOfBaryonFields) : -1;
    const int f_fuv = want_ot_fuv ? FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields) : -1;
    const int f_pe =
        want_ot_fuv ? FindField(PeHeatingRate, g->FieldType, g->NumberOfBaryonFields) : -1;

    const bool has_lw_target = (want_ot_lw && f_kdiss_h2i >= 0);
    const bool has_fuv_target = (want_ot_fuv && (f_fuv >= 0 || f_pe >= 0));
    const bool has_ir_target =
        ((want_ot_ir || (want_ot_fuv && MultiSpecies > 1) || let.has_ir_or_h2ii()) &&
         (f_kph_hm >= 0 || f_kdiss_h2ii >= 0));
    if (!has_lw_target && !has_fuv_target && !has_ir_target) {
      continue;
    }

    if (RadiativeTransfer && (f_kph_hm >= 0 || f_kdiss_h2ii >= 0)) {
      g->MarkRTFieldsDirty();
    }

    const bool can_overwrite_lw =
        (!RadiativeTransfer ||
         (RadiativeTransferOpticallyThinH2 == TRUE && g->kdissH2IDirty == FALSE));
    if (has_lw_target) {
      g->kdissH2IActiveNonZero = any_sources ? TRUE : FALSE;
      g->kdissH2ICacheGen = 0;
    }

    // Collect per-grid LET proxies into the contiguous CSR buffer (bounded by INT_MAX).
    const int gs0 = g->GridStartIndex[0];
    const int gs1 = g->GridStartIndex[1];
    const int gs2 = g->GridStartIndex[2];
    const int nx = g->GridEndIndex[0] - gs0 + 1;
    const int ny = g->GridEndIndex[1] - gs1 + 1;
    const int nz = g->GridEndIndex[2] - gs2 + 1;
    const int nact = nx * ny * nz;
    if (nact <= 0) {
      continue;
    }

    int p_off = 0;
    int p_cnt = 0;
    if (any_sources) {
      const std::size_t off_sz = csr_proxies.size();
      g_let.clear();
      let.collect_for_grid(g, g_let);
      csr_proxies.insert(csr_proxies.end(), g_let.begin(), g_let.end());
      if (csr_proxies.size() > static_cast<std::size_t>(INT_MAX)) {
        ENZO_FAIL("EvaluateOpticallyThinRadiationBatch: CSR proxy buffer exceeded INT_MAX.");
      }
      p_off = static_cast<int>(off_sz);
      p_cnt = static_cast<int>(csr_proxies.size() - off_sz);
    }

    // Resolve hydro, MHD, species, and metallicity fields needed for PE heating evaluation.
    int f_dens = FindField(Density, g->FieldType, g->NumberOfBaryonFields);
    int f_te = FindField(TotalEnergy, g->FieldType, g->NumberOfBaryonFields);
    int f_ge =
        DualEnergyFormalism ? FindField(InternalEnergy, g->FieldType, g->NumberOfBaryonFields) : -1;
    if (sp.pe_ctx.is_zeus && f_te < 0) {
      f_te = FindField(InternalEnergy, g->FieldType, g->NumberOfBaryonFields);
    }
    int f_vx = FindField(Velocity1, g->FieldType, g->NumberOfBaryonFields);
    int f_vy = FindField(Velocity2, g->FieldType, g->NumberOfBaryonFields);
    int f_vz = FindField(Velocity3, g->FieldType, g->NumberOfBaryonFields);
    int f_bx = sp.pe_ctx.is_mhd ? FindField(Bfield1, g->FieldType, g->NumberOfBaryonFields) : -1;
    int f_by = sp.pe_ctx.is_mhd ? FindField(Bfield2, g->FieldType, g->NumberOfBaryonFields) : -1;
    int f_bz = sp.pe_ctx.is_mhd ? FindField(Bfield3, g->FieldType, g->NumberOfBaryonFields) : -1;
    int f_de = -1, f_hi = -1, f_hii = -1, f_hei = -1, f_heii = -1, f_heiii = -1;
    int f_hm = -1, f_h2i = -1, f_h2ii = -1, f_di = -1, f_dii = -1, f_hdi = -1;
    if (MultiSpecies >= 1) {
      g->IdentifySpeciesFields(f_de, f_hi, f_hii, f_hei, f_heii, f_heiii, f_hm, f_h2i, f_h2ii, f_di,
                               f_dii, f_hdi);
      if (MultiSpecies <= 1) {
        f_hm = f_h2i = f_h2ii = -1;
      }
    }
    const int f_metal = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
    const int f_snc = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);

    // Populate grid geometry, quarter-cell FUV softening, and cell shielding length [cm].
    const FLOAT cw0 = g->CellWidth[0][0];
    const FLOAT cw1 = g->CellWidth[1][0];
    const FLOAT cw2 = g->CellWidth[2][0];
    const double dil_fuv = 0.25 * static_cast<double>(cw0);

    OTMultiBandGridDesc gd{};
    gd.c0 = g->CellLeftEdge[0][gs0] + FLOAT(0.5) * cw0;
    gd.c1 = g->CellLeftEdge[1][gs1] + FLOAT(0.5) * cw1;
    gd.c2 = g->CellLeftEdge[2][gs2] + FLOAT(0.5) * cw2;
    gd.cw0 = cw0;
    gd.cw1 = cw1;
    gd.cw2 = cw2;
    gd.dil_r2_fuv = dil_fuv * dil_fuv;
    gd.dx_shield_cm = static_cast<double>(cw0) * len_u;
    gd.gs0 = gs0;
    gd.gs1 = gs1;
    gd.gs2 = gs2;
    gd.nx = nx;
    gd.ny = ny;
    gd.nz = nz;
    gd.gd0 = g->GridDimension[0];
    gd.gd1 = g->GridDimension[1];
    gd.overwrite_lw = can_overwrite_lw ? 1 : 0;
    gd.overwrite_ir = (!RadiativeTransfer || g->RadiationPresent() == FALSE) ? 1 : 0;
    gd.proxy_offset = p_off;
    gd.proxy_count = p_cnt;

    // Bind device slab pointers when kBaryons is already valid on GPU to avoid D2H copies.
    const bool run_on_dev =
        enzo::target::gpu_active() &&
        g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons);
    if (run_on_dev) {
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Real *d_slab = g->GetDeviceBaryonSlab();
      const std::size_t fs = g->GetBaryonFieldStride();
      if (d_slab == nullptr) {
        continue;
      }
      auto dptr = [&](int fi) -> Real * {
        return (fi >= 0) ? (d_slab + static_cast<std::size_t>(fi) * fs) : nullptr;
      };
      gd.dens = dptr(f_dens);
      gd.te = dptr(f_te);
      gd.ge = dptr(f_ge);
      gd.vx = dptr(f_vx);
      gd.vy = dptr(f_vy);
      gd.vz = dptr(f_vz);
      gd.bx = dptr(f_bx);
      gd.by = dptr(f_by);
      gd.bz = dptr(f_bz);
      gd.de = dptr(f_de);
      gd.hi = dptr(f_hi);
      gd.hii = dptr(f_hii);
      gd.hei = dptr(f_hei);
      gd.heii = dptr(f_heii);
      gd.heiii = dptr(f_heiii);
      gd.hm = dptr(f_hm);
      gd.h2i = dptr(f_h2i);
      gd.h2ii = dptr(f_h2ii);
      gd.metal = dptr(f_metal);
      gd.sn_colour = dptr(f_snc);
      // Bind optically thin output slots (kdiss_h2i gated on active LW target).
      gd.kdiss_h2i = has_lw_target ? dptr(f_kdiss_h2i) : nullptr;
      gd.kph_hm = dptr(f_kph_hm);
      gd.kdiss_h2ii = dptr(f_kdiss_h2ii);
      gd.fuv_rate = dptr(f_fuv);
      gd.pe_heating = dptr(f_pe);

      dev_grids.push_back(gd);
      enzo::batch::append_tile_offset(dev_toffs, static_cast<std::int64_t>(nact), 256);
    } else {
      // Host-resident fallback binds BaryonField pointers directly.
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      auto hptr = [&](int fi) -> Real * { return (fi >= 0) ? g->BaryonField[fi] : nullptr; };
      gd.dens = hptr(f_dens);
      gd.te = hptr(f_te);
      gd.ge = hptr(f_ge);
      gd.vx = hptr(f_vx);
      gd.vy = hptr(f_vy);
      gd.vz = hptr(f_vz);
      gd.bx = hptr(f_bx);
      gd.by = hptr(f_by);
      gd.bz = hptr(f_bz);
      gd.de = hptr(f_de);
      gd.hi = hptr(f_hi);
      gd.hii = hptr(f_hii);
      gd.hei = hptr(f_hei);
      gd.heii = hptr(f_heii);
      gd.heiii = hptr(f_heiii);
      gd.hm = hptr(f_hm);
      gd.h2i = hptr(f_h2i);
      gd.h2ii = hptr(f_h2ii);
      gd.metal = hptr(f_metal);
      gd.sn_colour = hptr(f_snc);
      gd.kdiss_h2i = has_lw_target ? hptr(f_kdiss_h2i) : nullptr;
      gd.kph_hm = hptr(f_kph_hm);
      gd.kdiss_h2ii = hptr(f_kdiss_h2ii);
      gd.fuv_rate = hptr(f_fuv);
      gd.pe_heating = hptr(f_pe);

      host_grids.push_back(gd);
    }
  }

  // Step 3: Stage descriptors and CSR proxies via StagingPack for one 256-cell tiled launch.
  const std::size_t n_prx = csr_proxies.size();
  if (!dev_grids.empty() && dev_toffs.back() > 0) {
    enzo::staging::StagingPack pack;
    const auto s_grids = pack.reserve<OTMultiBandGridDesc>(dev_grids);
    const auto s_toffs = pack.reserve<std::int32_t>(dev_toffs);
    const auto s_proxies =
        pack.reserve<enzo::rt::LETSourceProxyPOD>(n_prx > 0 ? n_prx : std::size_t(1));
    pack.allocate();
    pack.copy_in(s_grids, dev_grids);
    pack.copy_in(s_toffs, dev_toffs);
    if (n_prx > 0) {
      pack.copy_in(s_proxies, csr_proxies);
    } else {
      pack.zero_in(s_proxies);
    }
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    const OTMultiBandGridDesc *d_grids = pack.device_ptr(s_grids);
    const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
    const enzo::rt::LETSourceProxyPOD *d_proxies = pack.device_ptr(s_proxies);
    const OTMultiBandStepParams step_prm = sp;

    // Unflatten tile-local active index to (ii, jj, kk) and evaluate multi-band cell rates.
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, dev_grids.size(), dev_toffs.back(),
        [=](std::int32_t grid_idx, std::int32_t aidx_i32) {
          const OTMultiBandGridDesc gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          const int nact = gd.nx * gd.ny * gd.nz;
          if (aidx < nact) {
            int ii = 0, jj = 0, kk = 0;
            enzo::geo::unflatten_3d_plane(aidx, gd.nx, gd.nx * gd.ny, ii, jj, kk);
            const std::size_t cell =
                enzo::geo::grid_offset_3d(ii + gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
            const FLOAT cx = gd.c0 + static_cast<FLOAT>(ii) * gd.cw0;
            const FLOAT cy = gd.c1 + static_cast<FLOAT>(jj) * gd.cw1;
            const FLOAT cz = gd.c2 + static_cast<FLOAT>(kk) * gd.cw2;
            eval_ot_multiband_cell(gd, step_prm, d_proxies, cell, cx, cy, cz);
          }
        });
  }

  // Step 4: Evaluate host-resident grids in parallel across grids (or k-planes for 1 grid).
  const int n_host = static_cast<int>(host_grids.size());
  if (n_host > 0) {
    const enzo::rt::LETSourceProxyPOD *h_proxies =
        csr_proxies.empty() ? nullptr : csr_proxies.data();
    const int inner_nt = enzo_omp::inner_threads();
    if (n_host > 1) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
      for (int hi = 0; hi < n_host; ++hi) {
        const OTMultiBandGridDesc &gd = host_grids[static_cast<std::size_t>(hi)];
        for (int kk = 0; kk < gd.nz; ++kk) {
          const FLOAT cz = gd.c2 + static_cast<FLOAT>(kk) * gd.cw2;
          for (int jj = 0; jj < gd.ny; ++jj) {
            const FLOAT cy = gd.c1 + static_cast<FLOAT>(jj) * gd.cw1;
            const std::size_t row =
                enzo::geo::grid_offset_3d(gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
            for (int ii = 0; ii < gd.nx; ++ii) {
              const FLOAT cx = gd.c0 + static_cast<FLOAT>(ii) * gd.cw0;
              eval_ot_multiband_cell(gd, sp, h_proxies, row + static_cast<std::size_t>(ii), cx, cy,
                                     cz);
            }
          }
        }
      }
    } else {
      // Single host grid: parallelize k-planes once active cell count reaches 4096.
      const OTMultiBandGridDesc &gd = host_grids[0];
      [[maybe_unused]] const bool par_k = (inner_nt > 1 && gd.nx * gd.ny * gd.nz >= 4096);
#ifdef _OPENMP
#pragma omp parallel for if (par_k) schedule(static)
#endif
      for (int kk = 0; kk < gd.nz; ++kk) {
        const FLOAT cz = gd.c2 + static_cast<FLOAT>(kk) * gd.cw2;
        for (int jj = 0; jj < gd.ny; ++jj) {
          const FLOAT cy = gd.c1 + static_cast<FLOAT>(jj) * gd.cw1;
          const std::size_t row =
              enzo::geo::grid_offset_3d(gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
          for (int ii = 0; ii < gd.nx; ++ii) {
            const FLOAT cx = gd.c0 + static_cast<FLOAT>(ii) * gd.cw0;
            eval_ot_multiband_cell(gd, sp, h_proxies, row + static_cast<std::size_t>(ii), cx, cy,
                                   cz);
          }
        }
      }
    }
  }

  return SUCCESS;
}

// Purpose:
//   Batched GPU/CPU pure-LW (kdissH2I) evaluation across an array of grids, dispatching
//   multi-band FUV/IR work to EvaluateOpticallyThinRadiationBatch and ProblemType == 50,
//   non-GPU, active-particle, or H2II-field cases to per-grid AddH2Dissociation.
//
// Physics & Discretization:
//   Evaluates softened 1/r^2 LW flux [TimeUnits^-1] from either SourceClusteringTree CSR
//   proxies (10 pc dilution, opening angle 0.2 * RadiativeTransferPhotonMergeRadius) or
//   DistributedSourceLET CSR proxies (1 AU dilution). Reuses cached kdissH2I when
//   kdissH2ICacheGen matches the current LET generation and overwrite is safe.
//
// Algorithm Steps:
//   Step 1: Choose SourceClusteringTree vs. DistributedSourceLET CSR mode, ensure LET is
//           built (serial lazy init only), and dispatch fallbacks when required.
//   Step 2: Convert sigmaH2I_LW, active dilution radius, and tree prefactor into code units.
//   Step 3: Filter local grids, skip valid cached generations, append per-grid CSR stars,
//           and partition device-valid slabs vs. host-resident jobs.
//   Step 4: Stage CSR buffers via StagingPack for a 256-cell tiled GPU launch and run any
//           remaining host jobs under OpenMP.
//
// Residency & Invariants:
//   Collective DistributedSourceLET::ensure_built is required under MPI. Device-valid
//   kBaryons slabs remain on device via RequireOnDevice; host fallbacks mark only kdissH2I
//   for host write via PrepareHostBaryonFieldWrite.
int grid::AddH2DissociationBatch(grid **Grids, int NumberOfGrids, int NumberOfSources) {
  if (NumberOfGrids <= 0 || Grids == NULL)
    return SUCCESS;

  // Step 1: Select SourceClusteringTree vs. LET CSR mode and handle multi-band fallbacks.
  auto &let = enzo::rt::DistributedSourceLET::instance();
  const bool want_ot_fuv = enzo::rt::IsOpticallyThinFUVActive();
  const bool want_ot_ir = enzo::rt::IsOpticallyThinIRActive() && (MultiSpecies > 1);
  const bool use_gpu_tree_csr =
      (RadiativeTransferOpticallyThinSourceClustering == TRUE && NumberOfSources >= 10 &&
       SourceClusteringTree != NULL && !want_ot_fuv && !want_ot_ir);
  if (ProblemType != 50 && !use_gpu_tree_csr && let.generation() == 0) {
    if (NumberOfProcessors > 1) {
      ENZO_FAIL(
          "DistributedSourceLET::ensure_built must be called collectively before "
          "AddH2DissociationBatch under MPI.\n");
    }
    let.ensure_built(Grids, NumberOfGrids, PhotonTime, Real(-1.0), /*collective_exchange=*/false);
  }

  if (ProblemType != 50 && !use_gpu_tree_csr &&
      (want_ot_fuv || let.has_fuv() ||
       ((want_ot_ir || let.has_ir_or_h2ii()) && EnabledActiveParticlesCount == 0))) {
    return grid::EvaluateOpticallyThinRadiationBatch(Grids, NumberOfGrids, PhotonTime,
                                                     NumberOfSources);
  }

  /* RadiativeTransferH2ShieldType applies only to LW-band rays (not the
     optically thin 1/r^2 LW field). Keep the batched GPU path active for both
     DistributedSourceLET CSR evaluations and SourceClusteringTree CSR evaluations
     so baryon slabs never bounce to host. */
  if (!enzo::target::gpu_active() || ProblemType == 50 || EnabledActiveParticlesCount > 0 ||
      (!use_gpu_tree_csr && let.has_ir_or_h2ii()) || enzo::rt::NeedsH2IIRadiationField()) {
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      if (Grids[gi] != NULL)
        Grids[gi]->AddH2Dissociation(NumberOfSources);
    }
    return SUCCESS;
  }

  /* Verify all local grids are 3D before taking the batched GPU path. */
  int any_non_3d = 0;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 256) schedule(static) reduction(| : any_non_3d)
#endif
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g != NULL && g->ProcessorNumber == MyProcessorNumber && g->NumberOfBaryonFields > 0 &&
        g->GridRank != 3) {
      any_non_3d = 1;
    }
  }
  if (any_non_3d != 0) {
    for (int gj = 0; gj < NumberOfGrids; ++gj) {
      if (Grids[gj] != NULL)
        Grids[gj]->AddH2Dissociation(NumberOfSources);
    }
    return SUCCESS;
  }

  // Step 2: Convert sigmaH2I_LW, active softening radius, and tree prefactor to code units.
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  const double H2ISigma = sigmaH2I_LW * static_cast<double>(TimeUnits) /
                          (static_cast<double>(LengthUnits) * static_cast<double>(LengthUnits));
  const Real dilutionRadius = enzo::rt::lw_dilution_radius_code(static_cast<double>(LengthUnits));
  const double dil_r2_d = static_cast<double>(dilutionRadius * dilutionRadius);
  const FLOAT dw0 = DomainRightEdge[0] - DomainLeftEdge[0];
  const FLOAT dw1 = DomainRightEdge[1] - DomainLeftEdge[1];
  const FLOAT dw2 = DomainRightEdge[2] - DomainLeftEdge[2];

  const bool p0 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(0);
  const bool p1 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(1);
  const bool p2 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(2);

  // Tree mode softens at 10 pc and scales opening angle by PhotonMergeRadius.
  const bool any_luminous_sources =
      use_gpu_tree_csr ? (NumberOfSources > 0) : (let.global_source_count() > 0);
  const Real tree_dil_r = Real(10.0) * pc_cm / static_cast<double>(LengthUnits);
  const double active_dil_r2 =
      use_gpu_tree_csr ? static_cast<double>(tree_dil_r * tree_dil_r) : dil_r2_d;
  const double tree_lconv = static_cast<double>(TimeUnits) /
                            (static_cast<double>(LengthUnits) * static_cast<double>(LengthUnits) *
                             static_cast<double>(LengthUnits));
  const double tree_lw_factor = (tree_lconv > 0.0) ? (H2ISigma / (4.0 * pi * tree_lconv)) : 0.0;
  const Real tree_angle = Real(0.2) * RadiativeTransferPhotonMergeRadius;
  const FLOAT dw_arr[3] = {dw0, dw1, dw2};
  const bool per_arr[3] = {p0, p1, p2};

  // Step 3: Check whether the compact LET GPU-octree / shared-source fast path applies
  // (pure LW band, <= 4096 unique items, avoids per-grid host collect_for_grid & massive CSR H2D).
  const auto &let_items = let.combined_items();
  const auto &let_nodes = let.combined_nodes();
  const auto &let_perm = let.combined_perm();
  const std::size_t n_let_items = let_items.size();
  const std::size_t n_let_nodes = let_nodes.size();
  const bool let_has_octree =
      (let.active_opening_angle() > Real(0.0) && n_let_nodes > 0 && !let_perm.empty());
  const bool can_use_gpu_let_shared =
      (!use_gpu_tree_csr && any_luminous_sources && !let.has_fuv() && !let.has_ir_or_h2ii() &&
       n_let_items > 0 && n_let_items <= 4096u && (n_let_items + n_let_nodes) <= 65535u &&
       (!let_has_octree ||
        static_cast<std::size_t>(NumberOfGrids) * n_let_items * sizeof(std::uint16_t) <=
            64ull * 1024ull * 1024ull));

  // Filter eligible local grids, honor kdissH2ICacheGen, and build descriptors (parallelized on
  // the GPU LET shared/octree path so 37k-grid classification scales across all host cores).
  std::vector<LWStarDesc> csr_stars;
  if (any_luminous_sources && !can_use_gpu_let_shared) {
    csr_stars.reserve(static_cast<std::size_t>(NumberOfGrids) * 16u);
  }
  std::vector<enzo::rt::LETSourceProxyPOD> g_let;
  const std::uint64_t current_gen =
      !any_luminous_sources ? 0u : (use_gpu_tree_csr ? 0u : let.generation());

  // Tier-1 persistent VRAM grid-geometry cache with prefix incremental tail-patching:
  // skips 37k-grid host prep and ~6.7 MiB/step H2D on exact hits AND on fine-level rebuilds
  // where >= 50% of coarse grids match the cached prefix (patching only the changed tail).
  bool lw_geom_cache_hit = false;
  if (can_use_gpu_let_shared && let_has_octree && NumberOfGrids > 0) {
    const int dev = enzo::target::target_device();
    LWGpuGridGeomCache &gc = g_lw_grid_geom_cache;
    if (gc.valid && gc.dev == dev && gc.ref_nbf > 0 && gc.ref_kdiss_num >= 0 &&
        static_cast<std::size_t>(NumberOfGrids) <= gc.cap_grids &&
        gc.n_gpu_grids == static_cast<std::size_t>(gc.num_input_grids)) {
      const int common_n = std::min(NumberOfGrids, gc.num_input_grids);
      int first_diff = common_n;
      const int rnbf = gc.ref_nbf;
      const int rkd = gc.ref_kdiss_num;
      const int *rft = gc.ref_ft;
      grid *const *cg = gc.input_grids.data();
      const std::uint64_t *cids = gc.input_ids.data();
      const Real *const *cdk = gc.input_d_kdiss.data();
#ifdef _OPENMP
#pragma omp parallel for if (common_n >= 64) schedule(static) reduction(min : first_diff)
#endif
      for (int gi = 0; gi < common_n; ++gi) {
        if (gi >= first_diff) {
          continue;
        }
        grid *g = Grids[gi];
        // A live Enzo grid never mutates GridDimension/GridLeftEdge/CellWidth/FieldType in-place
        // while its pointer, GridInstanceID, and NumberOfBaryonFields are unchanged.
        if (g != cg[gi] || g == NULL || g->GetGridInstanceID() != cids[gi] ||
            g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields != rnbf) {
          first_diff = gi;
          continue;
        }
        const bool can_ow = (RadiativeTransferOpticallyThinH2 == TRUE && g->kdissH2IDirty == FALSE);
        if ((can_ow && current_gen > 0u && g->kdissH2IActiveNonZero == TRUE &&
             g->kdissH2ICacheGen == current_gen) ||
            !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
          first_diff = gi;
          continue;
        }
        const Real *d_slab = g->GetDeviceBaryonSlab();
        const std::size_t fs = g->GetBaryonFieldStride();
        if (d_slab == nullptr || d_slab + static_cast<std::size_t>(rkd) * fs != cdk[gi]) {
          first_diff = gi;
          continue;
        }
      }

      if (first_diff > 0 && first_diff >= (NumberOfGrids / 2)) {
        const int tail_n = NumberOfGrids - first_diff;
        bool tail_ok = true;
        thread_local std::vector<LWGridDesc> tail_grids;
        thread_local std::vector<LWGpuGridBox> tail_boxes;
        thread_local std::vector<std::int32_t> tail_toffs;
        thread_local std::vector<std::int32_t> tail_toffs_x4;
        thread_local std::vector<std::uint8_t> tail_ow;
        tail_grids.clear();
        tail_boxes.clear();
        tail_toffs.clear();
        tail_toffs_x4.clear();
        tail_ow.clear();
        if (tail_n > 0) {
          tail_grids.reserve(static_cast<std::size_t>(tail_n));
          tail_boxes.reserve(static_cast<std::size_t>(tail_n));
          tail_toffs.reserve(static_cast<std::size_t>(tail_n));
          tail_toffs_x4.reserve(static_cast<std::size_t>(tail_n));
          tail_ow.reserve(static_cast<std::size_t>(tail_n));
          std::int32_t running_tiles = gc.host_toffs[static_cast<std::size_t>(first_diff)];
          std::int32_t running_tiles_x4 = gc.host_toffs_x4[static_cast<std::size_t>(first_diff)];
          for (int gi = first_diff; gi < NumberOfGrids; ++gi) {
            grid *g = Grids[gi];
            if (g == NULL || g->ProcessorNumber != MyProcessorNumber ||
                g->NumberOfBaryonFields != rnbf ||
                std::memcmp(g->FieldType, rft, static_cast<std::size_t>(rnbf) * sizeof(int)) != 0 ||
                !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
              tail_ok = false;
              break;
            }
            const bool can_ow =
                (RadiativeTransferOpticallyThinH2 == TRUE && g->kdissH2IDirty == FALSE);
            if (can_ow && current_gen > 0u && g->kdissH2IActiveNonZero == TRUE &&
                g->kdissH2ICacheGen == current_gen) {
              tail_ok = false;
              break;
            }
            Real *d_slab = g->GetDeviceBaryonSlab();
            const std::size_t fs = g->GetBaryonFieldStride();
            if (d_slab == nullptr) {
              tail_ok = false;
              break;
            }
            const int gs0 = g->GridStartIndex[0];
            const int gs1 = g->GridStartIndex[1];
            const int gs2 = g->GridStartIndex[2];
            const int nx = g->GridEndIndex[0] - gs0 + 1;
            const int ny = g->GridEndIndex[1] - gs1 + 1;
            const int nz = g->GridEndIndex[2] - gs2 + 1;
            const int nact = nx * ny * nz;
            if (nact <= 0) {
              tail_ok = false;
              break;
            }
            const FLOAT cw0 = g->CellWidth[0][0];
            const FLOAT cw1 = g->CellWidth[1][0];
            const FLOAT cw2 = g->CellWidth[2][0];
            LWGridDesc gd{};
            gd.d_kdiss = d_slab + static_cast<std::size_t>(rkd) * fs;
            gd.gs0 = gs0;
            gd.gs1 = gs1;
            gd.gs2 = gs2;
            gd.nx = nx;
            gd.ny = ny;
            gd.nz = nz;
            gd.gd0 = g->GridDimension[0];
            gd.gd1 = g->GridDimension[1];
            gd.cw0 = cw0;
            gd.cw1 = cw1;
            gd.cw2 = cw2;
            gd.c0 = g->CellLeftEdge[0][gs0] + FLOAT(0.5) * cw0;
            gd.c1 = g->CellLeftEdge[1][gs1] + FLOAT(0.5) * cw1;
            gd.c2 = g->CellLeftEdge[2][gs2] + FLOAT(0.5) * cw2;
            gd.overwrite = can_ow ? 1 : 0;
            tail_grids.push_back(gd);
            tail_boxes.push_back(LWGpuGridBox{g->GridLeftEdge[0], g->GridLeftEdge[1],
                                              g->GridLeftEdge[2], g->GridRightEdge[0],
                                              g->GridRightEdge[1], g->GridRightEdge[2]});
            running_tiles +=
                static_cast<std::int32_t>((static_cast<std::int64_t>(nact) + 255) / 256);
            tail_toffs.push_back(running_tiles);
            running_tiles_x4 += lw_grid_tiles_x4(nx, ny, nz);
            tail_toffs_x4.push_back(running_tiles_x4);
            tail_ow.push_back(can_ow ? 1u : 0u);
          }
        }

        if (tail_ok) {
          lw_geom_cache_hit = true;
          gc.input_grids.resize(static_cast<std::size_t>(NumberOfGrids));
          gc.input_ids.resize(static_cast<std::size_t>(NumberOfGrids));
          gc.input_d_kdiss.resize(static_cast<std::size_t>(NumberOfGrids));
          gc.input_ow.resize(static_cast<std::size_t>(NumberOfGrids));
          gc.input_dims.resize(static_cast<std::size_t>(NumberOfGrids) * 3u);
          gc.input_le.resize(static_cast<std::size_t>(NumberOfGrids) * 3u);
          gc.input_cw.resize(static_cast<std::size_t>(NumberOfGrids) * 3u);
          gc.host_toffs.resize(static_cast<std::size_t>(NumberOfGrids) + 1u);
          gc.host_toffs_x4.resize(static_cast<std::size_t>(NumberOfGrids) + 1u);
          std::uint8_t *cow = gc.input_ow.data();
          int prefix_ow_changed = 0;
#ifdef _OPENMP
#pragma omp parallel for if (first_diff >= 64) schedule(static) reduction(| : prefix_ow_changed)
#endif
          for (int gi = 0; gi < first_diff; ++gi) {
            grid *g = Grids[gi];
            const bool can_ow =
                (RadiativeTransferOpticallyThinH2 == TRUE && g->kdissH2IDirty == FALSE);
            const std::uint8_t ow_u8 = can_ow ? 1u : 0u;
            if (cow[gi] != ow_u8) {
              cow[gi] = ow_u8;
              prefix_ow_changed = 1;
            }
            g->kdissH2IActiveNonZero = TRUE;
            g->kdissH2ICacheGen = (can_ow && current_gen > 0u) ? current_gen : 0u;
            if (!g->IsBaryonsStrictlyDeviceResident()) {
              g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
            }
          }
          for (int ti = 0; ti < tail_n; ++ti) {
            const int gi = first_diff + ti;
            const std::size_t gu = static_cast<std::size_t>(gi);
            grid *g = Grids[gi];
            const bool can_ow = (tail_ow[static_cast<std::size_t>(ti)] != 0u);
            g->kdissH2IActiveNonZero = TRUE;
            g->kdissH2ICacheGen = (can_ow && current_gen > 0u) ? current_gen : 0u;
            g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
            gc.input_grids[gu] = g;
            gc.input_ids[gu] = g->GetGridInstanceID();
            gc.input_d_kdiss[gu] = tail_grids[static_cast<std::size_t>(ti)].d_kdiss;
            gc.input_ow[gu] = tail_ow[static_cast<std::size_t>(ti)];
            gc.input_dims[gu * 3u + 0u] = g->GridDimension[0];
            gc.input_dims[gu * 3u + 1u] = g->GridDimension[1];
            gc.input_dims[gu * 3u + 2u] = g->GridDimension[2];
            gc.input_le[gu * 3u + 0u] = g->GridLeftEdge[0];
            gc.input_le[gu * 3u + 1u] = g->GridLeftEdge[1];
            gc.input_le[gu * 3u + 2u] = g->GridLeftEdge[2];
            gc.input_cw[gu * 3u + 0u] = g->GetCellWidthSafe(0);
            gc.input_cw[gu * 3u + 1u] = g->GetCellWidthSafe(1);
            gc.input_cw[gu * 3u + 2u] = g->GetCellWidthSafe(2);
            gc.host_toffs[gu + 1u] = tail_toffs[static_cast<std::size_t>(ti)];
            gc.host_toffs_x4[gu + 1u] = tail_toffs_x4[static_cast<std::size_t>(ti)];
          }
          gc.num_input_grids = NumberOfGrids;
          gc.n_gpu_grids = static_cast<std::size_t>(NumberOfGrids);
          gc.total_tiles = gc.host_toffs[static_cast<std::size_t>(NumberOfGrids)];
          gc.total_tiles_x4 = gc.host_toffs_x4[static_cast<std::size_t>(NumberOfGrids)];

          bool tail_uploaded_async = false;
#if defined(ENZO_GPU_GRAPHS)
          if ((tail_n > 0 || prefix_ow_changed != 0) &&
              !enzo::target::unified_memory_compiled() && enzo::graph::async_pipeline_enabled()) {
            auto *be = enzo::graph::active_backend();
            if (be != nullptr && be->is_available()) {
              const std::size_t tn = static_cast<std::size_t>(tail_n);
              const std::size_t b_grids = tn * sizeof(LWGridDesc);
              const std::size_t b_boxes = tn * sizeof(LWGpuGridBox);
              const std::size_t b_toffs = tn * sizeof(std::int32_t);
              const std::size_t b_ow = (prefix_ow_changed != 0)
                                           ? static_cast<std::size_t>(NumberOfGrids)
                                           : tn;
              const std::size_t o_grids = 0u;
              const std::size_t o_boxes = enzo::staging::align128(o_grids + b_grids);
              const std::size_t o_toffs = enzo::staging::align128(o_boxes + b_boxes);
              const std::size_t o_toffs_x4 = enzo::staging::align128(o_toffs + b_toffs);
              const std::size_t o_ow = enzo::staging::align128(o_toffs_x4 + b_toffs);
              const std::size_t need_b = enzo::staging::align128(o_ow + b_ow);
              if (gc.tail_busy_epoch != 0u &&
                  gc.tail_busy_epoch == enzo::graph::current_sync_epoch()) {
                enzo::graph::sync_active_backend_if_dirty();
                gc.tail_busy_epoch = 0u;
              }
              if (gc.h_tail_pinned == nullptr || gc.h_tail_cap_bytes < need_b) {
                if (gc.h_tail_pinned != nullptr) {
                  enzo::device_pool::free_host_slab(gc.h_tail_pinned, gc.h_tail_cap_bytes);
                  gc.h_tail_pinned = nullptr;
                  gc.h_tail_cap_bytes = 0;
                }
                const std::size_t alloc_b =
                    std::max<std::size_t>(need_b, std::max<std::size_t>(gc.h_tail_cap_bytes * 2u,
                                                                        64u * 1024u));
                gc.h_tail_pinned = enzo::device_pool::alloc_host_slab(alloc_b);
                if (gc.h_tail_pinned != nullptr) {
                  gc.h_tail_cap_bytes = alloc_b;
                  enzo::device_pool::pin_host_slab(gc.h_tail_pinned);
                }
              }
              if (gc.h_tail_pinned != nullptr) {
                char *hb = static_cast<char *>(gc.h_tail_pinned);
                const std::size_t fd = static_cast<std::size_t>(first_diff);
                bool ok = true;
                if (tail_n > 0) {
                  std::memcpy(hb + o_grids, tail_grids.data(), b_grids);
                  std::memcpy(hb + o_boxes, tail_boxes.data(), b_boxes);
                  std::memcpy(hb + o_toffs, tail_toffs.data(), b_toffs);
                  std::memcpy(hb + o_toffs_x4, tail_toffs_x4.data(), b_toffs);
                  ok = ok && be->memcpy_h2d_async(gc.d_grids + fd, hb + o_grids, b_grids);
                  ok = ok && be->memcpy_h2d_async(gc.d_boxes + fd, hb + o_boxes, b_boxes);
                  ok = ok && be->memcpy_h2d_async(gc.d_toffs + fd + 1u, hb + o_toffs, b_toffs);
                  ok = ok && be->memcpy_h2d_async(gc.d_toffs_x4 + fd + 1u, hb + o_toffs_x4, b_toffs);
                }
                if (ok && b_ow > 0u) {
                  const void *ow_src =
                      (prefix_ow_changed != 0) ? gc.input_ow.data() : tail_ow.data();
                  void *ow_dst = (prefix_ow_changed != 0) ? gc.d_ow : (gc.d_ow + fd);
                  std::memcpy(hb + o_ow, ow_src, b_ow);
                  ok = ok && be->memcpy_h2d_async(ow_dst, hb + o_ow, b_ow);
                }
                if (ok) {
                  gc.tail_busy_epoch = enzo::graph::current_sync_epoch();
                  tail_uploaded_async = true;
                } else {
                  be->sync();
                }
              }
            }
          }
#endif
          if (!tail_uploaded_async) {
            auto upload_slice = [](void *dst, const void *src, std::size_t nbytes) {
              if (nbytes == 0) {
                return;
              }
              if (enzo::target::unified_memory_compiled()) {
                std::memcpy(dst, src, nbytes);
              } else {
                enzo::device_pool::memcpy_h2d(dst, src, nbytes, 0,
                                              enzo::target::FieldGroupIndex::kCount);
              }
            };
            if (tail_n > 0) {
              const std::size_t fd = static_cast<std::size_t>(first_diff);
              const std::size_t tn = static_cast<std::size_t>(tail_n);
              enzo::device_pool::ScopedBatchH2D lw_tail_h2d;
              upload_slice(gc.d_grids + fd, tail_grids.data(), tn * sizeof(LWGridDesc));
              upload_slice(gc.d_boxes + fd, tail_boxes.data(), tn * sizeof(LWGpuGridBox));
              upload_slice(gc.d_toffs + fd + 1u, tail_toffs.data(), tn * sizeof(std::int32_t));
              upload_slice(gc.d_toffs_x4 + fd + 1u, tail_toffs_x4.data(),
                           tn * sizeof(std::int32_t));
              if (prefix_ow_changed != 0) {
                upload_slice(gc.d_ow, gc.input_ow.data(), static_cast<std::size_t>(NumberOfGrids));
              } else {
                upload_slice(gc.d_ow + fd, tail_ow.data(), tn);
              }
            } else if (prefix_ow_changed != 0) {
              upload_slice(gc.d_ow, gc.input_ow.data(), static_cast<std::size_t>(NumberOfGrids));
            }
          }
        }
      }
    }
  }

  thread_local std::vector<LWGridDesc> h_grids;
  thread_local std::vector<LWGpuGridBox> h_boxes;
  thread_local std::vector<std::int32_t> h_toffs;
  thread_local std::vector<LWHostJob> host_jobs;
  if (!lw_geom_cache_hit) {
    h_grids.clear();
    h_boxes.clear();
    h_toffs.clear();
    host_jobs.clear();
    h_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
    if (can_use_gpu_let_shared && let_has_octree) {
      h_boxes.reserve(static_cast<std::size_t>(NumberOfGrids));
    }
    h_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
    h_toffs.push_back(0);
    host_jobs.reserve(static_cast<std::size_t>(NumberOfGrids));
  }

  if (lw_geom_cache_hit) {
    // Grid descriptors, boxes, tile offsets, and overwrite mask are already resident in VRAM.
  } else if (can_use_gpu_let_shared) {
    struct GridPrepSlot {
      std::uint8_t kind = 0;  // 0=skip, 1=gpu, 2=host
      LWGridDesc gd{};
      LWGpuGridBox box{};
      int nact = 0;
      int kdiss_num = -1;
      bool can_overwrite = false;
    };
    static std::vector<GridPrepSlot> prep;
    prep.resize(static_cast<std::size_t>(NumberOfGrids));
    // Memoize kdissH2I index on the first valid local grid to avoid 37k linear FieldType scans.
    int ref_nbf = 0;
    int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int ref_kdiss_num = -1;
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      grid *g0 = Grids[gi];
      if (g0 != NULL && g0->ProcessorNumber == MyProcessorNumber && g0->NumberOfBaryonFields > 0 &&
          g0->NumberOfBaryonFields <= MAX_NUMBER_OF_BARYON_FIELDS) {
        int k0 = -1, gm = -1, k1 = -1, k2 = -1, kd = -1, khm = -1, kd2 = -1;
        g0->IdentifyRadiativeTransferFields(k0, gm, k1, k2, kd, khm, kd2);
        ref_nbf = g0->NumberOfBaryonFields;
        std::memcpy(ref_ft, g0->FieldType, static_cast<std::size_t>(ref_nbf) * sizeof(int));
        ref_kdiss_num = kd;
        break;
      }
    }
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 64) schedule(static)
#endif
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      GridPrepSlot &sl = prep[static_cast<std::size_t>(gi)];
      sl.kind = 0;
      sl.gd.star_offset = 0;
      sl.gd.star_count = 0;
      grid *g = Grids[gi];
      if (g == NULL || g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields == 0)
        continue;

      int kdissH2INum = -1;
      if (ref_nbf > 0 && g->NumberOfBaryonFields == ref_nbf &&
          std::memcmp(g->FieldType, ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int)) == 0) {
        kdissH2INum = ref_kdiss_num;
      } else {
        int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1, kphHMNum = -1,
            kdissH2IINum = -1;
        g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                           kphHMNum, kdissH2IINum);
      }
      if (kdissH2INum < 0)
        continue;

      const bool can_overwrite =
          (RadiativeTransferOpticallyThinH2 == TRUE && g->kdissH2IDirty == FALSE);
      if (can_overwrite && current_gen > 0u && g->kdissH2IActiveNonZero == TRUE &&
          g->kdissH2ICacheGen == current_gen) {
        continue;
      }
      g->kdissH2IActiveNonZero = TRUE;
      g->kdissH2ICacheGen = (can_overwrite && current_gen > 0u) ? current_gen : 0u;

      const int gs0 = g->GridStartIndex[0];
      const int gs1 = g->GridStartIndex[1];
      const int gs2 = g->GridStartIndex[2];
      const int nx = g->GridEndIndex[0] - gs0 + 1;
      const int ny = g->GridEndIndex[1] - gs1 + 1;
      const int nz = g->GridEndIndex[2] - gs2 + 1;
      const int nact = nx * ny * nz;
      if (nact <= 0)
        continue;

      const FLOAT cw0 = g->CellWidth[0][0];
      const FLOAT cw1 = g->CellWidth[1][0];
      const FLOAT cw2 = g->CellWidth[2][0];
      const FLOAT c0 = g->CellLeftEdge[0][gs0] + FLOAT(0.5) * cw0;
      const FLOAT c1 = g->CellLeftEdge[1][gs1] + FLOAT(0.5) * cw1;
      const FLOAT c2 = g->CellLeftEdge[2][gs2] + FLOAT(0.5) * cw2;
      const int gd0 = g->GridDimension[0];
      const int gd1 = g->GridDimension[1];

      sl.nact = nact;
      sl.kdiss_num = kdissH2INum;
      sl.can_overwrite = can_overwrite;
      sl.gd.gs0 = gs0;
      sl.gd.gs1 = gs1;
      sl.gd.gs2 = gs2;
      sl.gd.nx = nx;
      sl.gd.ny = ny;
      sl.gd.nz = nz;
      sl.gd.gd0 = gd0;
      sl.gd.gd1 = gd1;
      sl.gd.cw0 = cw0;
      sl.gd.cw1 = cw1;
      sl.gd.cw2 = cw2;
      sl.gd.c0 = c0;
      sl.gd.c1 = c1;
      sl.gd.c2 = c2;
      sl.gd.overwrite = can_overwrite ? 1 : 0;

      if (g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        Real *d_slab = g->GetDeviceBaryonSlab();
        const std::size_t fstride = g->GetBaryonFieldStride();
        if (d_slab == nullptr)
          continue;
        sl.gd.d_kdiss = d_slab + static_cast<std::size_t>(kdissH2INum) * fstride;
        sl.box = LWGpuGridBox{g->GridLeftEdge[0],  g->GridLeftEdge[1],  g->GridLeftEdge[2],
                              g->GridRightEdge[0], g->GridRightEdge[1], g->GridRightEdge[2]};
        sl.kind = 1;
      } else {
        g->PrepareHostBaryonFieldWrite(kdissH2INum);
        sl.kind = 2;
      }
    }

    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      const GridPrepSlot &sl = prep[static_cast<std::size_t>(gi)];
      if (sl.kind == 1) {
        h_grids.push_back(sl.gd);
        if (let_has_octree) {
          h_boxes.push_back(sl.box);
        }
        enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(sl.nact), 256);
      } else if (sl.kind == 2) {
        grid *g = Grids[gi];
        Real *h_kdiss = g->BaryonField[sl.kdiss_num];
        if (h_kdiss == nullptr)
          continue;
        const std::size_t off_sz = csr_stars.size();
        g_let.clear();
        let.collect_for_grid(g, g_let);
        for (const auto &prx : g_let) {
          csr_stars.push_back(LWStarDesc{prx.px, prx.py, prx.pz, prx.kdr2_lw});
        }
        const int g_star_off = static_cast<int>(off_sz);
        const int g_star_cnt = static_cast<int>(csr_stars.size() - off_sz);
        host_jobs.push_back(LWHostJob{g, h_kdiss, sl.gd.c0, sl.gd.c1, sl.gd.c2, sl.gd.cw0,
                                      sl.gd.cw1, sl.gd.cw2, sl.gd.gs0, sl.gd.gs1, sl.gd.gs2,
                                      sl.gd.nx, sl.gd.ny, sl.gd.nz, sl.gd.gd0, sl.gd.gd1,
                                      sl.can_overwrite, g_star_off, g_star_cnt});
      }
    }
  } else {
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      grid *g = Grids[gi];
      if (g == NULL || g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields == 0)
        continue;

      int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1, kdissH2INum = -1,
          kphHMNum = -1, kdissH2IINum = -1;
      g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                         kphHMNum, kdissH2IINum);
      if (kdissH2INum < 0)
        continue;

      // Skip unchanged overwrite grids whose cached kdissH2ICacheGen matches LET generation.
      const bool can_overwrite =
          (RadiativeTransferOpticallyThinH2 == TRUE && g->kdissH2IDirty == FALSE);
      if (!any_luminous_sources) {
        if (!(can_overwrite && g->kdissH2IActiveNonZero == TRUE))
          continue;
        g->kdissH2IActiveNonZero = FALSE;
        g->kdissH2ICacheGen = 0;
      } else {
        if (can_overwrite && current_gen > 0u && g->kdissH2IActiveNonZero == TRUE &&
            g->kdissH2ICacheGen == current_gen) {
          continue;
        }
        g->kdissH2IActiveNonZero = TRUE;
        g->kdissH2ICacheGen = (can_overwrite && current_gen > 0u) ? current_gen : 0u;
      }

      const int gs0 = g->GridStartIndex[0];
      const int gs1 = g->GridStartIndex[1];
      const int gs2 = g->GridStartIndex[2];
      const int nx = g->GridEndIndex[0] - gs0 + 1;
      const int ny = g->GridEndIndex[1] - gs1 + 1;
      const int nz = g->GridEndIndex[2] - gs2 + 1;
      const int nact = nx * ny * nz;
      if (nact <= 0)
        continue;

      // Compute cell-center origin and append this grid's pruned tree or LET LW proxies.
      const FLOAT cw0 = g->CellWidth[0][0];
      const FLOAT cw1 = g->CellWidth[1][0];
      const FLOAT cw2 = g->CellWidth[2][0];
      const FLOAT c0 = g->CellLeftEdge[0][gs0] + FLOAT(0.5) * cw0;
      const FLOAT c1 = g->CellLeftEdge[1][gs1] + FLOAT(0.5) * cw1;
      const FLOAT c2 = g->CellLeftEdge[2][gs2] + FLOAT(0.5) * cw2;
      const int gd0 = g->GridDimension[0];
      const int gd1 = g->GridDimension[1];

      int g_star_off = 0;
      int g_star_cnt = 0;
      if (any_luminous_sources) {
        const std::size_t off_sz = csr_stars.size();
        if (use_gpu_tree_csr) {
          const FLOAT gleft[3] = {g->GridLeftEdge[0], g->GridLeftEdge[1], g->GridLeftEdge[2]};
          const FLOAT gright[3] = {g->GridRightEdge[0], g->GridRightEdge[1], g->GridRightEdge[2]};
          collect_lw_tree_for_grid(SourceClusteringTree, gleft, gright, dw_arr, per_arr, tree_angle,
                                   csr_stars, tree_lw_factor);
        } else {
          g_let.clear();
          let.collect_for_grid(g, g_let);
          for (const auto &prx : g_let) {
            csr_stars.push_back(LWStarDesc{prx.px, prx.py, prx.pz, prx.kdr2_lw});
          }
        }
        const std::size_t cnt_sz = csr_stars.size() - off_sz;
        if (csr_stars.size() > static_cast<std::size_t>(INT_MAX)) {
          ENZO_FAIL("AddH2DissociationBatch: CSR LW star buffer exceeded INT_MAX entries.");
        }
        g_star_off = static_cast<int>(off_sz);
        g_star_cnt = static_cast<int>(cnt_sz);
      }

      // Queue device-valid baryon slabs for the GPU batch; mark host-only writes to kdissH2I.
      if (g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        Real *d_slab = g->GetDeviceBaryonSlab();
        const std::size_t fstride = g->GetBaryonFieldStride();
        if (d_slab == nullptr)
          continue;

        LWGridDesc gd{};
        gd.d_kdiss = d_slab + static_cast<std::size_t>(kdissH2INum) * fstride;
        gd.gs0 = gs0;
        gd.gs1 = gs1;
        gd.gs2 = gs2;
        gd.nx = nx;
        gd.ny = ny;
        gd.nz = nz;
        gd.gd0 = gd0;
        gd.gd1 = gd1;
        gd.cw0 = cw0;
        gd.cw1 = cw1;
        gd.cw2 = cw2;
        gd.c0 = c0;
        gd.c1 = c1;
        gd.c2 = c2;
        gd.overwrite = can_overwrite ? 1 : 0;
        gd.star_offset = g_star_off;
        gd.star_count = g_star_cnt;

        h_grids.push_back(gd);
        enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(nact), 256);
      } else {
        g->PrepareHostBaryonFieldWrite(kdissH2INum);
        Real *h_kdiss = g->BaryonField[kdissH2INum];
        if (h_kdiss == nullptr)
          continue;
        host_jobs.push_back(LWHostJob{g, h_kdiss, c0, c1, c2, cw0, cw1, cw2, gs0, gs1, gs2, nx, ny,
                                      nz, gd0, gd1, can_overwrite, g_star_off, g_star_cnt});
      }
    }
  }

  // Step 4: Stage descriptors and stars (either compact GPU LET octree/shared table or CSR).
  if ((lw_geom_cache_hit || (!h_grids.empty() && h_toffs.back() > 0)) && can_use_gpu_let_shared) {
    // Build compact unique proxy table: [0..n_let_items-1] leaves in perm order,
    // [n_let_items..n_let_items+n_let_nodes-1] octree internal/leaf monopole proxies.
    std::vector<LWStarDesc> h_unique;
    h_unique.reserve(n_let_items + (let_has_octree ? n_let_nodes : 0u));
    auto extract_lw_star = [](const enzo::rt::LETBandMomentsPOD &m) noexcept -> LWStarDesc {
      const double lw = m.band_r2[enzo::rt::kLETBandLW];
      const Coord *c = (lw > 0.0) ? m.band_com[enzo::rt::kLETBandLW] : m.com;
      return LWStarDesc{c[0], c[1], c[2], lw};
    };
    if (let_has_octree) {
      for (std::size_t i = 0; i < n_let_items; ++i) {
        const auto &rn = let_items[static_cast<std::size_t>(let_perm[i])];
        h_unique.push_back(extract_lw_star(rn.moments));
      }
    } else {
      for (std::size_t i = 0; i < n_let_items; ++i) {
        h_unique.push_back(extract_lw_star(let_items[i].moments));
      }
    }

    if (!let_has_octree) {
      const int n_shared = static_cast<int>(h_unique.size());
      enzo::staging::StagingPack pack;
      const auto s_grids = pack.reserve<LWGridDesc>(h_grids);
      const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
      const auto s_stars = pack.reserve<LWStarDesc>(h_unique);
      pack.allocate();
      pack.copy_in(s_grids, h_grids);
      pack.copy_in(s_toffs, h_toffs);
      pack.copy_in(s_stars, h_unique);
      pack.upload(0, enzo::target::FieldGroupIndex::kCount);

      const LWGridDesc *d_grids = pack.device_ptr(s_grids);
      const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
      const LWStarDesc *d_stars = pack.device_ptr(s_stars);

      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, h_grids.size(), h_toffs.back(),
          [=](std::int32_t grid_idx, std::int32_t aidx_i32) {
            const LWGridDesc gd = d_grids[grid_idx];
            const int aidx = static_cast<int>(aidx_i32);
            const int nact = gd.nx * gd.ny * gd.nz;
            if (aidx < nact) {
              int ii = 0, jj = 0, kk = 0;
              enzo::geo::unflatten_3d_plane(aidx, gd.nx, gd.nx * gd.ny, ii, jj, kk);
              const std::size_t cell =
                  enzo::geo::grid_offset_3d(ii + gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
              const FLOAT cx = gd.c0 + static_cast<FLOAT>(ii) * gd.cw0;
              const FLOAT cy = gd.c1 + static_cast<FLOAT>(jj) * gd.cw1;
              const FLOAT cz = gd.c2 + static_cast<FLOAT>(kk) * gd.cw2;
              Real acc = gd.overwrite ? Real(0.0) : gd.d_kdiss[cell];
              for (int si = 0; si < n_shared; ++si) {
                const LWStarDesc st = d_stars[si];
                if (st.kdr2 > 0.0) {
                  const double r2 = periodic_dist_sq_3d(cx, cy, cz, st.px, st.py, st.pz, dw0, dw1,
                                                        dw2, p0, p1, p2);
                  acc += lw_inv_r2_contrib(st.kdr2, r2, active_dil_r2);
                }
              }
              gd.d_kdiss[cell] = acc;
            }
          });
    } else {
      // Barnes-Hut GPU octree mode: upload compact octree (~5 KiB), walk once per grid in VRAM
      // (Pass 1) to emit uint16_t proxy IDs, then evaluate 1/r^2 from L1-cached d_unique (Pass 2).
      std::vector<LETGpuOctreeNode> h_nodes(n_let_nodes);
      for (std::size_t ni = 0; ni < n_let_nodes; ++ni) {
        const auto &nd = let_nodes[ni];
        const LWStarDesc st = extract_lw_star(nd.moments);
        const std::int32_t pidx = static_cast<std::int32_t>(h_unique.size());
        h_unique.push_back(st);
        LETGpuOctreeNode gn{};
        gn.px = st.px;
        gn.py = st.py;
        gn.pz = st.pz;
        const double es = static_cast<double>(nd.moments.eff_size);
        gn.eff_size_sq = (es > 0.0) ? (es * es) : 0.0;
        for (int c = 0; c < 8; ++c) {
          gn.children[c] = nd.children[c];
        }
        gn.leaf_begin = nd.leaf_begin;
        gn.leaf_count = nd.leaf_count;
        gn.is_leaf = nd.is_leaf ? 1 : 0;
        gn.proxy_idx = pidx;
        h_nodes[ni] = gn;
      }

      const std::size_t n_gpu_grids =
          lw_geom_cache_hit ? g_lw_grid_geom_cache.n_gpu_grids : h_grids.size();
      const std::int32_t total_tiles =
          lw_geom_cache_hit ? g_lw_grid_geom_cache.total_tiles : h_toffs.back();
      std::int32_t total_tiles_x4 = lw_geom_cache_hit ? g_lw_grid_geom_cache.total_tiles_x4 : 0;
      thread_local std::vector<std::int32_t> h_toffs_x4;
      if (!lw_geom_cache_hit) {
        h_toffs_x4.resize(n_gpu_grids + 1u);
        h_toffs_x4[0] = 0;
        std::int32_t run_x4 = 0;
        for (std::size_t gi = 0; gi < n_gpu_grids; ++gi) {
          run_x4 += lw_grid_tiles_x4(h_grids[gi].nx, h_grids[gi].ny, h_grids[gi].nz);
          h_toffs_x4[gi + 1u] = run_x4;
        }
        total_tiles_x4 = run_x4;
      }
      const std::size_t max_per_grid = n_let_items;
      const double theta_sq = static_cast<double>(let.active_opening_angle()) *
                              static_cast<double>(let.active_opening_angle());

      enzo::staging::StagingPack pack;
      const LWGridDesc *d_grids = nullptr;
      const LWGpuGridBox *d_boxes = nullptr;
      const std::int32_t *d_toffs = nullptr;
      const std::int32_t *d_toffs_x4 = nullptr;
      const std::uint8_t *d_ow = nullptr;
      const LWStarDesc *d_unique = nullptr;
      const LETGpuOctreeNode *d_nodes = nullptr;

      if (lw_geom_cache_hit) {
        // Defer ~8 KiB octree + unique star table H2D into direct stream async upload!
        const auto s_unique = pack.reserve<LWStarDesc>(h_unique);
        const auto s_nodes = pack.reserve<LETGpuOctreeNode>(h_nodes);
        pack.allocate();
        pack.copy_in(s_unique, h_unique);
        pack.copy_in(s_nodes, h_nodes);
        d_grids = g_lw_grid_geom_cache.d_grids;
        d_boxes = g_lw_grid_geom_cache.d_boxes;
        d_toffs = g_lw_grid_geom_cache.d_toffs;
        d_toffs_x4 = g_lw_grid_geom_cache.d_toffs_x4;
        d_ow = g_lw_grid_geom_cache.d_ow;
        d_unique = pack.device_ptr(s_unique);
        d_nodes = pack.device_ptr(s_nodes);
      } else {
        // Check if we can populate the Tier-1 persistent VRAM grid-geometry cache directly.
        bool can_pop_geom =
            (host_jobs.empty() && n_gpu_grids == static_cast<std::size_t>(NumberOfGrids) &&
             NumberOfGrids > 0 && Grids[0] != NULL && Grids[0]->NumberOfBaryonFields > 0 &&
             Grids[0]->NumberOfBaryonFields <= MAX_NUMBER_OF_BARYON_FIELDS);
        int c_ref_nbf = 0;
        int c_ref_kdiss = -1;
        int c_ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        if (can_pop_geom) {
          int k0 = -1, gm = -1, k1 = -1, k2 = -1, khm = -1, kd2 = -1;
          Grids[0]->IdentifyRadiativeTransferFields(k0, gm, k1, k2, c_ref_kdiss, khm, kd2);
          c_ref_nbf = Grids[0]->NumberOfBaryonFields;
          std::memcpy(c_ref_ft, Grids[0]->FieldType,
                      static_cast<std::size_t>(c_ref_nbf) * sizeof(int));
          if (c_ref_kdiss < 0) {
            can_pop_geom = false;
          } else {
            for (int gi = 1; gi < NumberOfGrids; ++gi) {
              grid *g = Grids[gi];
              if (g == NULL || g->NumberOfBaryonFields != c_ref_nbf ||
                  std::memcmp(g->FieldType, c_ref_ft,
                              static_cast<std::size_t>(c_ref_nbf) * sizeof(int)) != 0) {
                can_pop_geom = false;
                break;
              }
            }
          }
        }
        const std::size_t req_n = static_cast<std::size_t>(NumberOfGrids);
        const std::size_t est_cap = std::max(req_n + 2048u, (req_n * 5u) / 4u);
        const std::size_t est_bytes =
            est_cap * (sizeof(LWGridDesc) + sizeof(LWGpuGridBox) + sizeof(std::uint8_t)) +
            2u * (est_cap + 1u) * sizeof(std::int32_t);
        const std::size_t lw_budget =
            enzo::device_pool::vram_cache_budget_bytes(0.03, std::size_t(128) * 1024u * 1024u);
        if (can_pop_geom && lw_budget > 0u && est_bytes <= lw_budget) {
          ensure_lw_geom_evictor_registered();
          LWGpuGridGeomCache &gc = g_lw_grid_geom_cache;
          const int cur_dev = enzo::target::target_device();
          if (gc.dev != cur_dev || req_n > gc.cap_grids || gc.d_grids == nullptr ||
              gc.d_toffs_x4 == nullptr) {
            if (gc.d_grids != nullptr) {
              enzo::device_pool::free_device_slab(gc.d_grids, gc.grids_cap_bytes);
              enzo::device_pool::free_device_slab(gc.d_boxes, gc.boxes_cap_bytes);
              enzo::device_pool::free_device_slab(gc.d_toffs, gc.toffs_cap_bytes);
              if (gc.d_toffs_x4 != nullptr) {
                enzo::device_pool::free_device_slab(gc.d_toffs_x4, gc.toffs_x4_cap_bytes);
              }
              enzo::device_pool::free_device_slab(gc.d_ow, gc.ow_cap_bytes);
            }
            const std::size_t new_cap = est_cap;
            gc.cap_grids = new_cap;
            gc.grids_cap_bytes = new_cap * sizeof(LWGridDesc);
            gc.boxes_cap_bytes = new_cap * sizeof(LWGpuGridBox);
            gc.toffs_cap_bytes = (new_cap + 1u) * sizeof(std::int32_t);
            gc.toffs_x4_cap_bytes = (new_cap + 1u) * sizeof(std::int32_t);
            gc.ow_cap_bytes = new_cap * sizeof(std::uint8_t);
            gc.d_grids =
                static_cast<LWGridDesc *>(enzo::device_pool::alloc_device_slab(gc.grids_cap_bytes));
            gc.d_boxes = static_cast<LWGpuGridBox *>(
                enzo::device_pool::alloc_device_slab(gc.boxes_cap_bytes));
            gc.d_toffs = static_cast<std::int32_t *>(
                enzo::device_pool::alloc_device_slab(gc.toffs_cap_bytes));
            gc.d_toffs_x4 = static_cast<std::int32_t *>(
                enzo::device_pool::alloc_device_slab(gc.toffs_x4_cap_bytes));
            gc.d_ow =
                static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(gc.ow_cap_bytes));
          }
          gc.input_ow.resize(req_n);
          for (int gi = 0; gi < NumberOfGrids; ++gi) {
            gc.input_ow[static_cast<std::size_t>(gi)] =
                static_cast<std::uint8_t>(h_grids[static_cast<std::size_t>(gi)].overwrite);
          }
          auto upload_buf = [](void *dst, const void *src, std::size_t nbytes) {
            if (enzo::target::unified_memory_compiled()) {
              std::memcpy(dst, src, nbytes);
            } else {
              enzo::device_pool::memcpy_h2d(dst, src, nbytes, 0,
                                            enzo::target::FieldGroupIndex::kCount);
            }
          };
          {
            enzo::device_pool::ScopedBatchH2D lw_pop_h2d;
            upload_buf(gc.d_grids, h_grids.data(), req_n * sizeof(LWGridDesc));
            upload_buf(gc.d_boxes, h_boxes.data(), req_n * sizeof(LWGpuGridBox));
            upload_buf(gc.d_toffs, h_toffs.data(), (req_n + 1u) * sizeof(std::int32_t));
            upload_buf(gc.d_toffs_x4, h_toffs_x4.data(), (req_n + 1u) * sizeof(std::int32_t));
            upload_buf(gc.d_ow, gc.input_ow.data(), req_n);
          }
          gc.valid = true;
          gc.dev = cur_dev;
          gc.num_input_grids = NumberOfGrids;
          gc.n_gpu_grids = n_gpu_grids;
          gc.total_tiles = total_tiles;
          gc.total_tiles_x4 = total_tiles_x4;
          gc.ref_nbf = c_ref_nbf;
          gc.ref_kdiss_num = c_ref_kdiss;
          std::memcpy(gc.ref_ft, c_ref_ft, static_cast<std::size_t>(c_ref_nbf) * sizeof(int));
          gc.input_grids.assign(Grids, Grids + NumberOfGrids);
          gc.input_ids.resize(req_n);
          gc.input_d_kdiss.resize(req_n);
          gc.input_dims.resize(req_n * 3u);
          gc.input_le.resize(req_n * 3u);
          gc.input_cw.resize(req_n * 3u);
          gc.host_toffs = h_toffs;
          gc.host_toffs_x4 = h_toffs_x4;
          for (int gi = 0; gi < NumberOfGrids; ++gi) {
            const std::size_t gu = static_cast<std::size_t>(gi);
            gc.input_ids[gu] = Grids[gi]->GetGridInstanceID();
            gc.input_d_kdiss[gu] = h_grids[gu].d_kdiss;
            gc.input_dims[gu * 3u + 0u] = Grids[gi]->GridDimension[0];
            gc.input_dims[gu * 3u + 1u] = Grids[gi]->GridDimension[1];
            gc.input_dims[gu * 3u + 2u] = Grids[gi]->GridDimension[2];
            gc.input_le[gu * 3u + 0u] = Grids[gi]->GridLeftEdge[0];
            gc.input_le[gu * 3u + 1u] = Grids[gi]->GridLeftEdge[1];
            gc.input_le[gu * 3u + 2u] = Grids[gi]->GridLeftEdge[2];
            gc.input_cw[gu * 3u + 0u] = Grids[gi]->GetCellWidthSafe(0);
            gc.input_cw[gu * 3u + 1u] = Grids[gi]->GetCellWidthSafe(1);
            gc.input_cw[gu * 3u + 2u] = Grids[gi]->GetCellWidthSafe(2);
          }
          const auto s_unique = pack.reserve<LWStarDesc>(h_unique);
          const auto s_nodes = pack.reserve<LETGpuOctreeNode>(h_nodes);
          pack.allocate();
          pack.copy_in(s_unique, h_unique);
          pack.copy_in(s_nodes, h_nodes);
          d_grids = gc.d_grids;
          d_boxes = gc.d_boxes;
          d_toffs = gc.d_toffs;
          d_toffs_x4 = gc.d_toffs_x4;
          d_ow = gc.d_ow;
          d_unique = pack.device_ptr(s_unique);
          d_nodes = pack.device_ptr(s_nodes);
        } else {
          const auto s_grids = pack.reserve<LWGridDesc>(h_grids);
          const auto s_boxes = pack.reserve<LWGpuGridBox>(h_boxes);
          const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
          const auto s_toffs_x4 = pack.reserve<std::int32_t>(h_toffs_x4);
          const auto s_unique = pack.reserve<LWStarDesc>(h_unique);
          const auto s_nodes = pack.reserve<LETGpuOctreeNode>(h_nodes);
          pack.allocate();
          pack.copy_in(s_grids, h_grids);
          pack.copy_in(s_boxes, h_boxes);
          pack.copy_in(s_toffs, h_toffs);
          pack.copy_in(s_toffs_x4, h_toffs_x4);
          pack.copy_in(s_unique, h_unique);
          pack.copy_in(s_nodes, h_nodes);
          d_grids = pack.device_ptr(s_grids);
          d_boxes = pack.device_ptr(s_boxes);
          d_toffs = pack.device_ptr(s_toffs);
          d_toffs_x4 = pack.device_ptr(s_toffs_x4);
          d_unique = pack.device_ptr(s_unique);
          d_nodes = pack.device_ptr(s_nodes);
        }
      }

      dispatch_lw_octree_gpu(d_grids, d_boxes, d_toffs, d_toffs_x4, d_ow, d_unique, d_nodes,
                             h_unique, n_gpu_grids, total_tiles, total_tiles_x4, max_per_grid,
                             theta_sq, active_dil_r2, dw0, dw1, dw2, p0, p1, p2, &pack);
    }
  } else if (!h_grids.empty() && h_toffs.back() > 0) {
    const std::vector<LWStarDesc> &active_stars = csr_stars;
    const int nstars = static_cast<int>(active_stars.size());
    enzo::staging::StagingPack pack;
    const auto s_grids = pack.reserve<LWGridDesc>(h_grids);
    const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
    const auto s_stars =
        pack.reserve<LWStarDesc>(nstars > 0 ? active_stars.size() : std::size_t(1));
    pack.allocate();
    pack.copy_in(s_grids, h_grids);
    pack.copy_in(s_toffs, h_toffs);
    if (nstars > 0) {
      pack.copy_in(s_stars, active_stars);
    } else {
      pack.zero_in(s_stars);
    }
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    const LWGridDesc *d_grids = pack.device_ptr(s_grids);
    const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
    const LWStarDesc *d_stars = pack.device_ptr(s_stars);

    // Unflatten tile-local index and accumulate softened 1/r^2 LW flux per active cell.
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, h_grids.size(), h_toffs.back(), [=](std::int32_t grid_idx, std::int32_t aidx_i32) {
          const LWGridDesc gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          const int nact = gd.nx * gd.ny * gd.nz;
          if (aidx < nact) {
            int ii = 0, jj = 0, kk = 0;
            enzo::geo::unflatten_3d_plane(aidx, gd.nx, gd.nx * gd.ny, ii, jj, kk);
            const std::size_t cell =
                enzo::geo::grid_offset_3d(ii + gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
            if (gd.star_count == 0) {
              if (gd.overwrite) {
                gd.d_kdiss[cell] = Real(0.0);
              }
            } else {
              const FLOAT cx = gd.c0 + static_cast<FLOAT>(ii) * gd.cw0;
              const FLOAT cy = gd.c1 + static_cast<FLOAT>(jj) * gd.cw1;
              const FLOAT cz = gd.c2 + static_cast<FLOAT>(kk) * gd.cw2;
              Real acc = gd.overwrite ? Real(0.0) : gd.d_kdiss[cell];
              const int s_end = gd.star_offset + gd.star_count;
              for (int si = gd.star_offset; si < s_end; ++si) {
                const LWStarDesc st = d_stars[si];
                const double r2 =
                    periodic_dist_sq_3d(cx, cy, cz, st.px, st.py, st.pz, dw0, dw1, dw2, p0, p1, p2);
                acc += lw_inv_r2_contrib(st.kdr2, r2, active_dil_r2);
              }
              gd.d_kdiss[cell] = acc;
            }
          }
        });
  }

  // Evaluate host-resident LW jobs in parallel across grids when multiple jobs exist.
  const int n_host = static_cast<int>(host_jobs.size());
  if (n_host > 0) {
    const LWHostJob *const host_job_ptr = host_jobs.data();
    const LWStarDesc *star_ptr = csr_stars.data();
#ifdef _OPENMP
#pragma omp parallel for if (n_host > 1) schedule(dynamic, 1)
#endif
    for (int hi = 0; hi < n_host; ++hi) {
      const LWHostJob &hj = host_job_ptr[hi];
      const int s_end = hj.star_offset + hj.star_count;
      for (int kk = 0; kk < hj.nz; ++kk) {
        const FLOAT cz = hj.c2 + static_cast<FLOAT>(kk) * hj.cw2;
        for (int jj = 0; jj < hj.ny; ++jj) {
          const FLOAT cy = hj.c1 + static_cast<FLOAT>(jj) * hj.cw1;
          const std::size_t row =
              enzo::geo::grid_offset_3d(hj.gs0, jj + hj.gs1, kk + hj.gs2, hj.gd0, hj.gd1);
          for (int ii = 0; ii < hj.nx; ++ii) {
            const std::size_t cell = row + static_cast<std::size_t>(ii);
            // Skip star loop for zero-source grids; otherwise sum softened 1/r^2 LW flux.
            if (hj.star_count == 0) {
              if (hj.overwrite) {
                hj.kdiss_field[cell] = Real(0.0);
              }
            } else {
              const FLOAT cx = hj.c0 + static_cast<FLOAT>(ii) * hj.cw0;
              Real acc = hj.overwrite ? Real(0.0) : hj.kdiss_field[cell];
              for (int si = hj.star_offset; si < s_end; ++si) {
                const LWStarDesc &st = star_ptr[si];
                const double r2 =
                    periodic_dist_sq_3d(cx, cy, cz, st.px, st.py, st.pz, dw0, dw1, dw2, p0, p1, p2);
                acc += lw_inv_r2_contrib(st.kdr2, r2, active_dil_r2);
              }
              hj.kdiss_field[cell] = acc;
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}
#undef DEBUG
