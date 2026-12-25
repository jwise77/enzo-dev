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
#include "EnzoTarget.h"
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
#include "rt/DistributedSourceLET.h"
#include "star/IndividualStarParams.h"

#define THRESHOLD_DENSITY_DB36 1e14
#define THRESHOLD_DENSITY_DB37 5e14
#define sigma_unit 2.08854e-4  //convert Msolar pc^-2 -> cm^-2
static double CalculateH2IICrossSection(Real Energy);
static double CalculateIRCrossSection(Real Energy);
static double JeansLength(Real T, Real dens, Real density_units);

namespace {

ENZO_BEGIN_DECLARE_TARGET

inline Real lw_inv_r2_contrib(double kdr2_d, double r2, double dil_r2_d) noexcept {
  const double r2c = (r2 < dil_r2_d) ? dil_r2_d : r2;
  return static_cast<Real>(kdr2_d / r2c);
}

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

ENZO_END_DECLARE_TARGET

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
int grid::AddH2DissociationFromSources(void) {
  FLOAT DomainWidth[MAX_DIMENSION];
  FLOAT *ddr2[MAX_DIMENSION] = {NULL};
  int dim, i, j, k, index;
  int ActiveDims[MAX_DIMENSION];

  double l_char = 0.0, N_H2 = 0.0;
  double H2ISigma = 3.71e-18;

  if (MyProcessorNumber != ProcessorNumber || GridRank != 3)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  this->DebugCheck((char *)"Grid_AddH2Dissociation");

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

  auto &let = enzo::rt::DistributedSourceLET::instance();
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_ot_fuv =
      (indiv_p.fuv_heating != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_fuv != 0);
  const bool want_ot_ir =
      (indiv_p.ir_radiation != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_ir != 0);
  const bool want_ot_lw = (RadiativeTransfer && RadiativeTransferOpticallyThinH2) ||
                          (!RadiativeTransfer && indiv_p.lw_radiation != 0 && MultiSpecies > 1);
  if (ProblemType != 50 &&
      (want_ot_fuv || let.has_fuv() || (!RadiativeTransfer && (want_ot_lw || want_ot_ir)))) {
    grid *self_ptr = this;
    const FLOAT eval_t = RadiativeTransfer ? PhotonTime : (Time + Real(0.5) * dtFixed);
    return grid::EvaluateOpticallyThinRadiationBatch(&self_ptr, 1, eval_t, 0);
  }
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
  auto ensure_ddr2 = [&]() {
    if (ddr2[0] == NULL) {
      for (int d = 0; d < GridRank; ++d) {
        ddr2[d] = new FLOAT[ActiveDims[d]];
      }
    }
  };

  // Dilution factor (prevent breaking in the rate solver near the
  // star).  The value of 1 AU was chosen to be within the radius
  // where the gas is fully molecular.  If the solver still breaks,
  // then this parameter can be safely increased to ~100 AU or turning
  // on H2 self-shielding with RadiationShield = 2.
  Real dilutionRadius = AU_cm / static_cast<double>(LengthUnits);  // 1 AU
  Real dilRadius2 = dilutionRadius * dilutionRadius;

  // Convert from #/s to RT units
  const double len_u = static_cast<double>(LengthUnits);
  double LConv = static_cast<double>(TimeUnits) / (len_u * len_u * len_u);

  /* Loop over radiation sources or star particles in the grid */

  auto add_global_radiation_sources = [&]() {
    RadiationSourceEntry *RS;
    for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
      if (PhotonTime < RS->CreationTime || PhotonTime > RS->CreationTime + RS->LifeTime)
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
        HMSigma = CalculateIRCrossSection(RS->Energy[ebin]);
        H2IISigma = CalculateH2IICrossSection(RS->Energy[ebin]);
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
                l_char = JeansLength(BaryonField[TemperatureField][index],
                                     BaryonField[DensNum][index], DensityUnits) *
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
    const bool has_multi_band_or_shield =
        let.has_ir_or_h2ii() ||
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
              if (RadiativeTransferH2ShieldType > 0 && kdiss_add > Real(0.0) && H2INum >= 0) {
#if JEANS_LENGTH
                l_char = JeansLength(BaryonField[TemperatureField][index],
                                     BaryonField[DensNum][index], DensityUnits) *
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

      const bool can_overwrite_first =
          (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
           EnabledActiveParticlesCount == 0 && kdissH2IDirty == FALSE);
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

          Real tile_acc[kTile * kTile * kTile];
          const int bcells = bnx * bny * bnz;
          if (can_overwrite_first) {
            for (int idx_c = 0; idx_c < bcells; ++idx_c) {
              tile_acc[idx_c] = Real(0.0);
            }
          } else {
            for (int kk = 0; kk < bnz; ++kk) {
              for (int jj = 0; jj < bny; ++jj) {
                const std::size_t base =
                    enzo::geo::grid_offset_3d(gs0 + i0, gs1 + j0 + jj, gs2 + k0 + kk, gdim0, gdim1);
                Real *dst = tile_acc + (kk * bny + jj) * bnx;
                for (int ii = 0; ii < bnx; ++ii) {
                  dst[ii] = kdiss_field[base + static_cast<std::size_t>(ii)];
                }
              }
            }
          }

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

  for (dim = 0; dim < GridRank; dim++)
    delete[] ddr2[dim];

  return SUCCESS;
}

static double CalculateH2IICrossSection(Real Energy) {
  Real X = 0.0;
  Real a = 3.35485518, b = 0.93891875, c = -0.01176537;
  /* Fit created from Stancil et al. 1994 */
  X = log(Energy / 8.0);
  return a * pow(10.0, -b * X * X) * exp(-c * X) * 1e-18;
}
static double CalculateIRCrossSection(Real Energy) {
  Real A = 3.486e-16;
  /* Fit taken from Tegmark et al. (1997) */
  Real X = Energy / 0.74;
  return (X > 1.0) ? (A * pow((X - 1.0), 1.5) / pow(X, 3.11)) : 0.0;
}

/*
 * Calculate the Jeans Length of a gas cell and return in cgs 
*/

static double JeansLength(Real T, Real dens, Real density_units) {
  const double jeans_length2 =
      15.0 * static_cast<double>(kboltz) * static_cast<double>(T) /
      (4.0 * pi * static_cast<double>(GravConst) * static_cast<double>(mh) *
       static_cast<double>(dens) * static_cast<double>(density_units));
  return std::sqrt(jeans_length2);
}

namespace {

struct LWStarDesc {
  FLOAT px;
  FLOAT py;
  FLOAT pz;
  double kdr2;
};

struct LWGridDesc {
  Real *d_kdiss;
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
  int overwrite;
  int star_offset;
  int star_count;
};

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

inline void collect_lw_tree_for_grid(const SuperSourceEntry *leaf, const FLOAT gleft[3],
                                     const FLOAT gright[3], const FLOAT dw[3], const bool per[3],
                                     Real angle, std::vector<LWStarDesc> &out, double factor_lw) {
  if (leaf == nullptr) {
    return;
  }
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

inline void eval_ot_multiband_cell(const OTMultiBandGridDesc &gd, const OTMultiBandStepParams &sp,
                                   const enzo::rt::LETSourceProxyPOD *proxies, std::size_t cell,
                                   FLOAT cx, FLOAT cy, FLOAT cz) noexcept {
  double acc_lw =
      (gd.kdiss_h2i != nullptr && !gd.overwrite_lw) ? static_cast<double>(gd.kdiss_h2i[cell]) : 0.0;
  double acc_hm = 0.0;
  double acc_h2ii = 0.0;
  double acc_fuv_cgs = sp.g_bg_cgs;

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

ENZO_END_DECLARE_TARGET

}  // namespace

int grid::EvaluateOpticallyThinRadiationBatch(grid **Grids, int NumberOfGrids, FLOAT EvalTime,
                                              [[maybe_unused]] int NumberOfSources) {
  if (NumberOfGrids <= 0 || Grids == NULL) {
    return SUCCESS;
  }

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

  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_ot_fuv =
      (indiv_p.fuv_heating != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_fuv != 0);
  const bool want_ot_ir =
      (indiv_p.ir_radiation != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_ir != 0);
  const bool want_ot_lw = (RadiativeTransfer && RadiativeTransferOpticallyThinH2) ||
                          (!RadiativeTransfer && indiv_p.lw_radiation != 0 && MultiSpecies > 1);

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
      gd.kdiss_h2i = has_lw_target ? dptr(f_kdiss_h2i) : nullptr;
      gd.kph_hm = dptr(f_kph_hm);
      gd.kdiss_h2ii = dptr(f_kdiss_h2ii);
      gd.fuv_rate = dptr(f_fuv);
      gd.pe_heating = dptr(f_pe);

      dev_grids.push_back(gd);
      enzo::batch::append_tile_offset(dev_toffs, static_cast<std::int64_t>(nact), 256);
    } else {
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

int grid::AddH2DissociationBatch(grid **Grids, int NumberOfGrids, int NumberOfSources) {
  if (NumberOfGrids <= 0 || Grids == NULL)
    return SUCCESS;

  auto &let = enzo::rt::DistributedSourceLET::instance();
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_ot_fuv =
      (indiv_p.fuv_heating != 0) && (!RadiativeTransfer || indiv_p.rt_optically_thin_fuv != 0);
  const bool use_gpu_tree_csr =
      (RadiativeTransferOpticallyThinSourceClustering == TRUE && NumberOfSources >= 10 &&
       SourceClusteringTree != NULL && !want_ot_fuv);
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
       (let.has_ir_or_h2ii() && EnabledActiveParticlesCount == 0))) {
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
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g != NULL && g->ProcessorNumber == MyProcessorNumber && g->NumberOfBaryonFields > 0 &&
        g->GridRank != 3) {
      for (int gj = 0; gj < NumberOfGrids; ++gj) {
        if (Grids[gj] != NULL)
          Grids[gj]->AddH2Dissociation(NumberOfSources);
      }
      return SUCCESS;
    }
  }

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  const double H2ISigma = 3.71e-18 * static_cast<double>(TimeUnits) /
                          (static_cast<double>(LengthUnits) * static_cast<double>(LengthUnits));
  const Real dilutionRadius = AU_cm / static_cast<double>(LengthUnits);
  const double dil_r2_d = static_cast<double>(dilutionRadius * dilutionRadius);
  const FLOAT dw0 = DomainRightEdge[0] - DomainLeftEdge[0];
  const FLOAT dw1 = DomainRightEdge[1] - DomainLeftEdge[1];
  const FLOAT dw2 = DomainRightEdge[2] - DomainLeftEdge[2];

  const bool p0 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(0);
  const bool p1 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(1);
  const bool p2 = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(2);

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

  std::vector<LWStarDesc> csr_stars;
  if (any_luminous_sources) {
    csr_stars.reserve(static_cast<std::size_t>(NumberOfGrids) * 16u);
  }
  std::vector<enzo::rt::LETSourceProxyPOD> g_let;
  const std::uint64_t current_gen =
      !any_luminous_sources ? 0u : (use_gpu_tree_csr ? 0u : let.generation());

  std::vector<LWGridDesc> h_grids;
  std::vector<std::int32_t> h_toffs;
  std::vector<LWHostJob> host_jobs;
  h_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  h_toffs.push_back(0);
  host_jobs.reserve(static_cast<std::size_t>(NumberOfGrids));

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

  const std::vector<LWStarDesc> &active_stars = csr_stars;
  const int nstars = static_cast<int>(active_stars.size());

  if (!h_grids.empty() && h_toffs.back() > 0) {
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

  const int n_host = static_cast<int>(host_jobs.size());
  if (n_host > 0) {
    const LWStarDesc *star_ptr = active_stars.data();
#ifdef _OPENMP
#pragma omp parallel for if (n_host > 1) schedule(dynamic, 1)
#endif
    for (int hi = 0; hi < n_host; ++hi) {
      const LWHostJob &hj = host_jobs[hi];
      const int s_end = hj.star_offset + hj.star_count;
      for (int kk = 0; kk < hj.nz; ++kk) {
        const FLOAT cz = hj.c2 + static_cast<FLOAT>(kk) * hj.cw2;
        for (int jj = 0; jj < hj.ny; ++jj) {
          const FLOAT cy = hj.c1 + static_cast<FLOAT>(jj) * hj.cw1;
          const std::size_t row =
              enzo::geo::grid_offset_3d(hj.gs0, jj + hj.gs1, kk + hj.gs2, hj.gd0, hj.gd1);
          for (int ii = 0; ii < hj.nx; ++ii) {
            const std::size_t cell = row + static_cast<std::size_t>(ii);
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
