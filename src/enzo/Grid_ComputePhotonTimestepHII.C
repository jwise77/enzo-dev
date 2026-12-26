#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (COMPUTE TIME STEP FOR RADIATIVE TRANSFER)
/
/  written by: John Wise
/  date:       September, 2009
/  modified1:
/
/  PURPOSE: Calculates the photon timestep by restricting the change in
/           ionizing hydrogen to 50% in cells with radiation and optical
/           depths greater than 0.5, so we capture the I-front evolution
/           correctly.
/
/  RETURNS:
/    dt   - photon timestep
/
************************************************************************/

#include "preincludes.h"
#include <cmath>
#include <cstdint>
#include "macros_and_parameters.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "cooling/RateCoolKernels.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "rt/PhotonTimestepKernels.h"
#include "EnzoGridContext.h"
#include "CosmologyParameters.h"
#include "RadiativeTransferParameters.h"
#include "phys_constants.h"
#include "EnzoScratchPool.h"

#define MAX_CHANGE 0.1

// Purpose:
//   Computes the photon timestep [code time] that limits the fractional change in HII density
//   to MAX_CHANGE (0.1) inside ionization-front cells (0 < kphHI <= Ifront_kph), ensuring
//   accurate I-front tracking without throttling optically thin ionized regions.
//
// Physics & Discretization:
//   Evaluates comoving d(n_HII)/dt via ComputeComovingHIIdot using a3inv = a^-3 and
//   log-temperature-interpolated collisional ionization (k1) and recombination (k2) rates
//   normalized at a = 1. Non-I-front active cells take the Godunov CFL limit using
//   cs_factor = 9.082e3 / VelocityUnits / Mu and expansion factor aye. Final I-front
//   cell timesteps are averaged over a 3^3 active-cell stencil weighted by w^2, where w is
//   {1.0, 0.5, 0.33, 0.25} by Manhattan distance across ionized (kphHI > 0) neighbors.
//
// Algorithm Steps:
//   Step 1: Build RT/species context (units at Time, expansion at half-step) and choose GPU
//           vs. host path (Grackle uses host tables).
//   Step 2: Pre-scan active cells for 0 < kphHI <= Ifront_kph; return huge_number early if
//           none exist so temperature evaluation is skipped.
//   Step 3: Compute temperature and populate alldt with the I-front limit or CFL fallback
//           (ghost zones hold -huge_number).
//   Step 4: Apply the 3^3 inverse-Manhattan w^2 weighted average over ionized neighbors and
//           return the minimum across I-front cells.
//
// Residency & Invariants:
//   Returns huge_number on non-owning or unilluminated grids. The GPU path keeps kBaryons
//   read-only on device with RateCoolDeviceTables and pooled device_pool slabs, issuing only
//   4-byte reduction results D2H. Host fallback uses ScratchScope.
Real grid::ComputePhotonTimestepHII(Real DensityUnits, Real LengthUnits, Real VelocityUnits,
                                    Real aye, Real Ifront_kph) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return huge_number;

  if (!HasRadiation && !RTFieldsDirty)
    return huge_number;

  int i, j, k, index, indexn;
  Real dt = huge_number, this_dt;

  // Step 1: Build RT/species context (units at Time, expansion factor at half-step).
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = true;
  opts.require_species = true;
  opts.include_rt = true;
  opts.include_units = true;
  opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtGridTime;
  opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtHalfStep;
  const auto ctx = this->BuildPhysicsContext(opts);
  const int size = ctx.size;
  const int Vel1Num = ctx.hydro.Vel1;
  const int Vel2Num = ctx.hydro.Vel2;
  const int Vel3Num = ctx.hydro.Vel3;
  const int DeNum = ctx.species.De;
  const int HINum = ctx.species.HI;
  const int HIINum = ctx.species.HII;
  const int kphHINum = ctx.rt.kphHI;
  const FLOAT a = ctx.units.a;

  // Use device path for 3D native rate tables; fall back to host when Grackle is active.
  bool use_gpu_hii = enzo::target::gpu_active() && (GridRank == 3) && (RateData.k1 != nullptr) &&
                     (RateData.k2 != nullptr);
#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == TRUE)
    use_gpu_hii = false;
#endif

  if (use_gpu_hii) {
    // Bind device baryon slab and active-grid bounds without host migration.
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *const d_bslab = this->GetDeviceBaryonSlab();
    const std::size_t fstride_sz = this->GetBaryonFieldStride();
    const std::int64_t fstride = static_cast<std::int64_t>(fstride_sz);
    const Real *const d_kph = d_bslab + static_cast<std::int64_t>(kphHINum) * fstride;

    const std::int32_t dim0 = static_cast<std::int32_t>(GridDimension[0]);
    const std::int32_t dim1 = static_cast<std::int32_t>(GridDimension[1]);
    const std::int32_t gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
    const std::int32_t gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
    const std::int32_t gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
    const std::int32_t ge0 = static_cast<std::int32_t>(GridEndIndex[0]);
    const std::int32_t ge1 = static_cast<std::int32_t>(GridEndIndex[1]);
    const std::int32_t ge2 = static_cast<std::int32_t>(GridEndIndex[2]);
    const std::int32_t nx = ge0 - gs0 + 1;
    const std::int32_t ny = ge1 - gs1 + 1;
    const std::int32_t nz = ge2 - gs2 + 1;
    const std::int32_t nact = nx * ny * nz;
    const std::int32_t sz_i32 = static_cast<std::int32_t>(size);

    constexpr enzo::exec::ExecPolicy kPolicy{true, 4096, 0};

    // Step 2: Fast 4-byte D2H pre-scan skips temperature & alldt when no I-front cell exists.
    const std::int32_t nxy = nx * ny;
    const std::int32_t has_ifront = enzo::exec::parallel_reduce_sum(
        static_cast<int>(nact), std::int32_t(0), kPolicy,
        [d_kph, nxy, nx, gs0, gs1, gs2, dim0, dim1, Ifront_kph](int c_in) noexcept {
          const std::int32_t c = static_cast<std::int32_t>(c_in);
          std::int32_t ii, jj, kk;
          enzo::geo::unflatten_3d_plane(c, nx, nxy, ii, jj, kk);
          const std::size_t idx =
              enzo::geo::grid_offset_3d(ii + gs0, jj + gs1, kk + gs2, dim0, dim1);
          const Real kv = d_kph[idx];
          return (kv > Real(0.0) && kv <= Ifront_kph) ? std::int32_t(1) : std::int32_t(0);
        });
    if (has_ifront == 0)
      return huge_number;

    // Step 3: Compute device temperature from RateCoolDeviceTables (zero baryon D2H).
    Real LengthU = LengthUnits, TimeU = Real(1), TempU = Real(1), VelU = VelocityUnits,
         DensU = DensityUnits;
    GetUnits(&DensU, &LengthU, &TempU, &TimeU, &VelU, Time);
    const std::size_t buf_bytes = static_cast<std::size_t>(size) * sizeof(Real);
    auto *d_temp = static_cast<Real *>(enzo::device_pool::alloc_device_slab(buf_bytes));
    auto *d_alldt = static_cast<Real *>(enzo::device_pool::alloc_device_slab(buf_bytes));

    // Map hydro, species, and optional MHD fields for the device temperature kernel.
    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = ctx.hydro.Dens;
    fidx.te = ctx.hydro.TE;
    fidx.ge = ctx.hydro.GE;
    fidx.vel1 = Vel1Num;
    fidx.vel2 = Vel2Num;
    fidx.vel3 = Vel3Num;
    fidx.de = DeNum;
    fidx.hi = HINum;
    fidx.hii = HIINum;
    fidx.hei = ctx.species.HeI;
    fidx.heii = ctx.species.HeII;
    fidx.heiii = ctx.species.HeIII;
    fidx.hm = ctx.species.HM;
    fidx.h2i = ctx.species.H2I;
    fidx.h2ii = ctx.species.H2II;
    fidx.di = ctx.species.DI;
    fidx.dii = ctx.species.DII;
    fidx.hdi = ctx.species.HDI;
    if (enzo::hydro::is_mhd(HydroMethod)) {
      fidx.b1 = ctx.mhd.B1;
      fidx.b2 = ctx.mhd.B2;
      fidx.b3 = ctx.mhd.B3;
    }
    // Build RateCoolParams with a_units = 1 / (1 + InitialRedshift) for comoving runs.
    const int dims_arr[3] = {GridDimension[0], GridDimension[1], GridDimension[2]};
    const int s_arr[3] = {GridStartIndex[0], GridStartIndex[1], GridStartIndex[2]};
    const int e_arr[3] = {GridEndIndex[0], GridEndIndex[1], GridEndIndex[2]};
    const Real a_units_val =
        ComovingCoordinates ? (Real(1.0) / (Real(1.0) + InitialRedshift)) : Real(1.0);
    const enzo::cooling::RateCoolParams rc_prm = enzo::cooling::build_rate_cool_params(
        dims_arr, s_arr, e_arr, GridRank, dtFixed, static_cast<Real>(CellWidth[0][0]),
        static_cast<Real>(a), a_units_val, DensU, LengthU, TempU, TimeU, MultiSpecies, 0, 0, 0,
        DualEnergyFormalism, HydroMethod, enzo::hydro::is_mhd(HydroMethod) ? 1 : 0, 0, 0, 0,
        Real(1), Real(1), Real(1), 0);
    enzo::cooling::run_compute_temperature_device(d_bslab, fstride_sz, d_temp, fidx, rc_prm);

    // Precompute a^-3, inverse spacings, sound-speed factor, and log-T rate table bounds.
    const enzo::cooling::RateCoolTableView tv = enzo::cooling::get_table_view(true);
    const Real *const d_k1 = tv.k1;
    const Real *const d_k2 = tv.k2;
    const Real a3inv_d =
        Real(1.0) / (static_cast<Real>(a) * static_cast<Real>(a) * static_cast<Real>(a));
    const Real dxinv_d = Real(1.0) / static_cast<Real>(CellWidth[0][0]);
    const Real dyinv_d = Real(1.0) / static_cast<Real>(CellWidth[1][0]);
    const Real dzinv_d = Real(1.0) / static_cast<Real>(CellWidth[2][0]);
    const Real cs_factor_d = Real(9.082e3) / VelocityUnits / Mu;
    const Real logtem0_d = std::log(RateData.TemperatureStart);
    const Real logtem9_d = std::log(RateData.TemperatureEnd);
    const std::int32_t nbins_d = static_cast<std::int32_t>(RateData.NumberOfTemperatureBins);
    const Real dlogtem_d = (logtem9_d - logtem0_d) / Real(nbins_d - 1);
    const Real gamma_d = Gamma;
    const Real csn_d = CourantSafetyNumber;
    const Real huge_d = huge_number;
    const Real *const d_hi = d_bslab + static_cast<std::int64_t>(HINum) * fstride;
    const Real *const d_hii = d_bslab + static_cast<std::int64_t>(HIINum) * fstride;
    const Real *const d_de = d_bslab + static_cast<std::int64_t>(DeNum) * fstride;
    const Real *const d_vx = d_bslab + static_cast<std::int64_t>(Vel1Num) * fstride;
    const Real *const d_vy = d_bslab + static_cast<std::int64_t>(Vel2Num) * fstride;
    const Real *const d_vz = d_bslab + static_cast<std::int64_t>(Vel3Num) * fstride;

    // 3. Populate d_alldt across all cells (ghost zones = -huge_number, active cells exact formula)
    const std::int32_t d01 = dim0 * dim1;
    enzo::exec::parallel_for_1d(
        static_cast<int>(sz_i32), kPolicy,
        [d_alldt, d_temp, d_kph, d_hi, d_hii, d_de, d_vx, d_vy, d_vz, d_k1, d_k2, d01, dim0, gs0,
         gs1, gs2, ge0, ge1, ge2, huge_d, Ifront_kph, logtem0_d, logtem9_d, dlogtem_d, nbins_d,
         a3inv_d, cs_factor_d, gamma_d, csn_d, aye, dxinv_d, dyinv_d,
         dzinv_d](int idx_in) noexcept {
          const std::int32_t idx = static_cast<std::int32_t>(idx_in);
          std::int32_t ii, jj, kk;
          enzo::geo::unflatten_3d_plane(idx, dim0, d01, ii, jj, kk);
          if (ii < gs0 || ii > ge0 || jj < gs1 || jj > ge1 || kk < gs2 || kk > ge2) {
            d_alldt[idx] = -huge_d;
            return;
          }
          const Real kv = d_kph[idx];
          const Real tv_c = d_temp[idx];
          if (kv <= Ifront_kph && kv > Real(0.0)) {
            const int nbins_e = static_cast<int>(nbins_d);
            const Real kr1 = enzo::cooling::interp_log_temp_rate(d_k1, tv_c, logtem0_d, logtem9_d,
                                                                 dlogtem_d, nbins_e);
            const Real kr2 = enzo::cooling::interp_log_temp_rate(d_k2, tv_c, logtem0_d, logtem9_d,
                                                                 dlogtem_d, nbins_e);
            const Real hi_v = d_hi[idx];
            const Real hii_v = d_hii[idx];
            const Real de_v = d_de[idx];
            const Real hiidot =
                enzo::rt::ComputeComovingHIIdot(a3inv_d, kr1, kr2, hi_v, hii_v, de_v, kv);
            d_alldt[idx] = Real(MAX_CHANGE) * hii_v / hiidot;
          } else {
            const Real cs = cs_factor_d * std::sqrt(gamma_d * tv_c);
            d_alldt[idx] =
                csn_d * aye /
                ((cs + std::fabs(d_vx[idx])) * dxinv_d + (cs + std::fabs(d_vy[idx])) * dyinv_d +
                 (cs + std::fabs(d_vz[idx])) * dzinv_d);
          }
        });

    // Step 4: 3^3 inverse-Manhattan w^2 weighted average and min-reduction over I-front.
    const std::int32_t i1_lim = enzo::min(ge0, dim0 - 1);
    const Real dt_min = enzo::exec::parallel_reduce_min(
        static_cast<int>(nact), huge_d, kPolicy,
        [d_alldt, d_kph, nxy, nx, gs0, gs1, gs2, ge1, ge2, dim0, dim1, i1_lim, Ifront_kph,
         huge_d](int c_in) noexcept {
          const std::int32_t c = static_cast<std::int32_t>(c_in);
          std::int32_t ii, jj, kk;
          enzo::geo::unflatten_3d_plane(c, nx, nxy, ii, jj, kk);
          ii += gs0;
          jj += gs1;
          kk += gs2;
          const std::int32_t idx = (kk * dim1 + jj) * dim0 + ii;
          const Real kv = d_kph[idx];
          if (kv <= Ifront_kph && kv > Real(0.0)) {
            // Clamp 3^3 smoothing stencil strictly to active indices (exclude ghost zones).
            const std::int32_t k0 = (kk - 1 > gs2) ? (kk - 1) : gs2;
            const std::int32_t k1 = (kk + 1 < ge2) ? (kk + 1) : ge2;
            const std::int32_t j0 = (jj - 1 > gs1) ? (jj - 1) : gs1;
            const std::int32_t j1 = (jj + 1 < ge1) ? (jj + 1) : ge1;
            const std::int32_t i0 = (ii - 1 > gs0) ? (ii - 1) : gs0;
            const std::int32_t i1 = (ii + 1 < i1_lim) ? (ii + 1) : i1_lim;
            Real wt = Real(0.0);
            Real tdt = Real(0.0);
            for (std::int32_t kz = k0; kz <= k1; kz++) {
              const std::int32_t dz_a = (kz == kk) ? 0 : 1;
              for (std::int32_t jy = j0; jy <= j1; jy++) {
                const std::int32_t dy_a = (jy == jj) ? 0 : 1;
                for (std::int32_t ix = i0; ix <= i1; ix++) {
                  const std::int32_t idxn = (kz * dim1 + jy) * dim0 + ix;
                  const Real adt = d_alldt[idxn];
                  // Accumulate w^2 weights across positive ionized neighbors only.
                  if (adt > Real(0.0) && d_kph[idxn] > Real(0.0)) {
                    const std::int32_t manh = dz_a + dy_a + ((ix == ii) ? 0 : 1);
                    const Real kv_w =
                        (manh == 0)
                            ? Real(1.00)
                            : ((manh == 1) ? Real(0.50) : ((manh == 2) ? Real(0.33) : Real(0.25)));
                    const Real kw2 = kv_w * kv_w;
                    tdt += kw2 * adt;
                    wt += kw2;
                  }
                }
              }
            }
            return (wt > Real(0.0)) ? (tdt / wt) : huge_d;
          }
          return huge_d;
        });

    // Release pooled device temporaries before returning the reduced grid minimum.
    enzo::device_pool::free_device_slab(d_alldt, buf_bytes);
    enzo::device_pool::free_device_slab(d_temp, buf_bytes);
    return dt_min;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  /* Fast pre-scan: skip temperature/alldt allocation and evaluation if no active
     cell in this grid lies in the I-front kph range (0 < kphHI <= Ifront_kph). */
  bool has_ifront_cell = false;
  const Real *kph_ptr = BaryonField[kphHINum];
  for (k = GridStartIndex[2]; k <= GridEndIndex[2] && !has_ifront_cell; k++) {
    for (j = GridStartIndex[1]; j <= GridEndIndex[1] && !has_ifront_cell; j++) {
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (kph_ptr[index] > 0 && kph_ptr[index] <= Ifront_kph) {
          has_ifront_cell = true;
          break;
        }
      }
    }
  }
  if (!has_ifront_cell)
    return huge_number;

  /* Compute temperature field */

  enzo::ScratchScope scratch;
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
  this->ComputeTemperatureField(temperature);

  int nbins;
  Real dxinv, dyinv, dzinv;
  Real HIIdot, a3inv, kr1, kr2, cs;
  Real logtem0, logtem9, dlogtem, cs_factor;
  Real *alldt = scratch.alloc<Real>(static_cast<std::size_t>(size));
  for (i = 0; i < size; i++)
    alldt[i] = -huge_number;

  a3inv = 1.0 / (a * a * a);
  dxinv = 1.0 / CellWidth[0][0];
  dyinv = 1.0 / CellWidth[1][0];
  dzinv = 1.0 / CellWidth[2][0];
  cs_factor = 9.082e3 / VelocityUnits / Mu;

  const Real *k1_tab = RateData.k1;
  const Real *k2_tab = RateData.k2;
#ifdef USE_GRACKLE
  const double *k1_g = NULL;
  const double *k2_g = NULL;
  if (grackle_data->use_grackle == TRUE) {
    logtem0 = log(grackle_data->TemperatureStart);
    logtem9 = log(grackle_data->TemperatureEnd);
    nbins = grackle_data->NumberOfTemperatureBins;
    dlogtem = (logtem9 - logtem0) / Real(nbins - 1);
    k1_g = grackle_rates.k1;
    k2_g = grackle_rates.k2;
  } else
#endif
  {
    logtem0 = log(RateData.TemperatureStart);
    logtem9 = log(RateData.TemperatureEnd);
    nbins = RateData.NumberOfTemperatureBins;
    dlogtem = (logtem9 - logtem0) / Real(nbins - 1);
  }

  // Absorb all unit conversions into this factor, so we only have to
  // multiple by density.
  //  sigma_dx = float(sigmaHI * double(LengthUnits) * double(DensityUnits)/mh *
  //		   double(CellWidth[0][0]));

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        /* Remember to convert densities from comoving to proper.  We
	   also only consider cells with cumulative optical depths >
	   0.1, i.e. near the I-front.  This is quantified by a
	   maximum kph in the grid and is calculated in
	   WalkPhotonPackage. */

        //tau = sigma_dx * BaryonField[HINum][index];
        if (BaryonField[kphHINum][index] <= Ifront_kph && BaryonField[kphHINum][index] > 0) {
#ifdef USE_GRACKLE
          if (k1_g != NULL) {
            kr1 = enzo::cooling::interp_log_temp_rate(k1_g, temperature[index], logtem0, logtem9,
                                                      dlogtem, nbins);
            kr2 = enzo::cooling::interp_log_temp_rate(k2_g, temperature[index], logtem0, logtem9,
                                                      dlogtem, nbins);
          } else
#endif
          {
            kr1 = enzo::cooling::interp_log_temp_rate(k1_tab, temperature[index], logtem0, logtem9,
                                                      dlogtem, nbins);
            kr2 = enzo::cooling::interp_log_temp_rate(k2_tab, temperature[index], logtem0, logtem9,
                                                      dlogtem, nbins);
          }

          HIIdot = enzo::rt::ComputeComovingHIIdot(
              a3inv, kr1, kr2, BaryonField[HINum][index], BaryonField[HIINum][index],
              BaryonField[DeNum][index], BaryonField[kphHINum][index]);

          alldt[index] = MAX_CHANGE * BaryonField[HIINum][index] / HIIdot;

        }  // ENDIF radiation > max(kph) in I-front (tau>~0.1)

        /* If not in the I-front, use the normal Godunov formula */
        else {
          cs = cs_factor * sqrt(Gamma * temperature[index]);
          alldt[index] = CourantSafetyNumber * aye /
                         ((cs + fabs(BaryonField[Vel1Num][index])) * dxinv +
                          (cs + fabs(BaryonField[Vel2Num][index])) * dyinv +
                          (cs + fabs(BaryonField[Vel3Num][index])) * dzinv);
        }

      }  // ENDFOR i
    }  // ENDFOR j

  /* Use a weighted averaged of the timestep in a 3^3 cube */

  int i0, j0, k0, i1, j1, k1, ii, jj, kk;
  int imin, nn;
  Real weight, kernel2;

  const Real kernel[] = {0.25, 0.33, 0.25, 0.33, 0.50, 0.33, 0.25, 0.33, 0.25,
                         0.33, 0.50, 0.33, 0.50, 1.00, 0.50, 0.33, 0.50, 0.33,
                         0.25, 0.33, 0.25, 0.33, 0.50, 0.33, 0.25, 0.33, 0.25};

  imin = INT_UNDEFINED;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    k0 = enzo::max(k - 1, GridStartIndex[2]);
    k1 = enzo::min(k + 1, GridEndIndex[2]);
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      j0 = enzo::max(j - 1, GridStartIndex[1]);
      j1 = enzo::min(j + 1, GridEndIndex[1]);
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (BaryonField[kphHINum][index] <= Ifront_kph && BaryonField[kphHINum][index] > 0) {
          i0 = enzo::max(i - 1, GridStartIndex[0]);
          i1 = enzo::min(i + 1, GridEndIndex[0]);
          weight = 0.0;
          this_dt = 0.0;
          for (kk = k0; kk <= k1; kk++)
            for (jj = j0; jj <= j1; jj++) {
              nn = i0 - (i - 1) + 3 * (jj - (j - 1) + 3 * (kk - (k - 1)));
              for (ii = i0; ii <= i1; ii++, nn++) {
                indexn = GRIDINDEX_NOGHOST(ii, jj, kk);
                if (alldt[indexn] > 0 && BaryonField[kphHINum][indexn] > 0) {
                  kernel2 = kernel[nn] * kernel[nn];
                  this_dt += kernel2 * alldt[indexn];
                  weight += kernel2;
                  //this_dt += kernel[nn] * alldt[indexn];
                  //weight += kernel[nn];
                }
              }
            }

          this_dt = (weight > 0) ? this_dt / weight : huge_number;
          if (DEBUG)
            if (this_dt < dt)
              imin = GRIDINDEX_NOGHOST(i, j, k);
          dt = enzo::min(dt, this_dt);

        }  // ENDIF kph (I-front)
      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k

  if (DEBUG)
    if (imin != INT_UNDEFINED)
      enzo::print("kph={:g}/{:g}, dt={:g}, avg(dt)={:g}, T={:g}, HI={:g}, HII={:g}\n",
                  BaryonField[kphHINum][imin], Ifront_kph, alldt[imin], dt, temperature[imin],
                  BaryonField[HINum][imin] / BaryonField[0][imin],
                  BaryonField[HIINum][imin] / BaryonField[0][imin]);

  return dt;
}
#undef MAX_CHANGE
