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
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "cooling/RateCoolKernels.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "RadiativeTransferParameters.h"
#include "phys_constants.h"

#define MAX_CHANGE 0.1

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Real grid::ComputePhotonTimestepHII(Real DensityUnits, Real LengthUnits, Real VelocityUnits,
                                    Real aye, Real Ifront_kph) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return huge_number;

  if (!HasRadiation && !RTFieldsDirty)
    return huge_number;

  Eint i, j, k, dim, index, indexn, size;
  Real dt, this_dt, *temperature;

  dt = huge_number;

  for (dim = 0, size = 1; dim < GridRank; dim++)
    size *= GridDimension[dim];

  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);

  /* Find Multi-species fields and expansion factor. */

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  FLOAT a = 1.0, dadt;

  IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
                        DINum, DIINum, HDINum);

  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt);

  /* Find photo-ionization fields */

  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  Eint gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  bool use_gpu_hii = enzo::target::gpu_active() && (GridRank == 3) && (RateData.k1 != nullptr) &&
                     (RateData.k2 != nullptr);
#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == TRUE)
    use_gpu_hii = false;
#endif

  if (use_gpu_hii) {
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

    // 1. Fast device pre-scan (4-byte D2H): skip temperature & alldt if no cell in I-front range
    std::int32_t has_ifront = 0;
    constexpr std::int32_t kMaxWorkers = 8192;
    const std::int32_t workers = (nact < kMaxWorkers) ? nact : kMaxWorkers;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256) \
    is_device_ptr(d_kph) reduction(+ : has_ifront)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : has_ifront)
#endif
    for (std::int32_t w = 0; w < workers; w++) {
      std::int32_t loc = 0;
      const std::int32_t nxy = nx * ny;
      for (std::int32_t c = w; c < nact; c += workers) {
        const std::int32_t kk = c / nxy;
        const std::int32_t r2 = c - kk * nxy;
        const std::int32_t jj = r2 / nx;
        const std::int32_t ii = r2 - jj * nx;
        const std::int32_t idx = ((kk + gs2) * dim1 + (jj + gs1)) * dim0 + (ii + gs0);
        const Real kv = d_kph[idx];
        if (kv > Real(0.0) && kv <= Ifront_kph) {
          loc = 1;
          break;
        }
      }
      has_ifront += loc;
    }
    if (has_ifront == 0)
      return huge_number;

    // 2. Compute device temperature using RateCoolDeviceTables (0 B baryon D2H)
    Real LengthU = LengthUnits, TimeU = Real(1), TempU = Real(1), VelU = VelocityUnits,
         DensU = DensityUnits;
    GetUnits(&DensU, &LengthU, &TempU, &TimeU, &VelU, Time);
    const std::size_t buf_bytes = static_cast<std::size_t>(size) * sizeof(Real);
    auto *d_temp = static_cast<Real *>(enzo::device_pool::alloc_device_slab(buf_bytes));
    auto *d_alldt = static_cast<Real *>(enzo::device_pool::alloc_device_slab(buf_bytes));

    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = DensNum;
    fidx.te = TENum;
    fidx.ge = GENum;
    fidx.vel1 = Vel1Num;
    fidx.vel2 = Vel2Num;
    fidx.vel3 = Vel3Num;
    fidx.de = DeNum;
    fidx.hi = HINum;
    fidx.hii = HIINum;
    fidx.hei = HeINum;
    fidx.heii = HeIINum;
    fidx.heiii = HeIIINum;
    fidx.hm = HMNum;
    fidx.h2i = H2INum;
    fidx.h2ii = H2IINum;
    fidx.di = DINum;
    fidx.dii = DIINum;
    fidx.hdi = HDINum;
    if (UseMHD) {
      Eint B1Num = 0, B2Num = 0, B3Num = 0;
      if (IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                     B3Num) == SUCCESS) {
        fidx.b1 = B1Num;
        fidx.b2 = B2Num;
        fidx.b3 = B3Num;
      }
    }
    const Eint dims_arr[3] = {GridDimension[0], GridDimension[1], GridDimension[2]};
    const Eint s_arr[3] = {GridStartIndex[0], GridStartIndex[1], GridStartIndex[2]};
    const Eint e_arr[3] = {GridEndIndex[0], GridEndIndex[1], GridEndIndex[2]};
    const Real a_units_val =
        ComovingCoordinates ? (Real(1.0) / (Real(1.0) + InitialRedshift)) : Real(1.0);
    const enzo::cooling::RateCoolParams rc_prm = enzo::cooling::build_rate_cool_params(
        dims_arr, s_arr, e_arr, GridRank, dtFixed, static_cast<Real>(CellWidth[0][0]),
        static_cast<Real>(a), a_units_val, DensU, LengthU, TempU, TimeU, MultiSpecies, 0, 0, 0,
        DualEnergyFormalism, HydroMethod, UseMHD ? 1 : 0, 0, 0, 0, Real(1), Real(1), Real(1), 0);
    enzo::cooling::run_compute_temperature_device(d_bslab, fstride_sz, d_temp, fidx, rc_prm);

    const enzo::cooling::RateCoolTableView tv = enzo::cooling::get_table_view(true);
    const Real *const d_k1 = tv.k1;
    const Real *const d_k2 = tv.k2;
    const Real a3inv_d =
        Real(1.0) / (static_cast<Real>(a) * static_cast<Real>(a) * static_cast<Real>(a));
    const Real a6inv_d = a3inv_d * a3inv_d;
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
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_alldt, d_temp, d_kph, d_hi, d_hii, d_de, d_vx, d_vy, d_vz, d_k1, d_k2)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t idx = 0; idx < sz_i32; idx++) {
      const std::int32_t d01 = dim0 * dim1;
      const std::int32_t kk = idx / d01;
      const std::int32_t rem = idx - kk * d01;
      const std::int32_t jj = rem / dim0;
      const std::int32_t ii = rem - jj * dim0;
      if (ii < gs0 || ii > ge0 || jj < gs1 || jj > ge1 || kk < gs2 || kk > ge2) {
        d_alldt[idx] = -huge_d;
        continue;
      }
      const Real kv = d_kph[idx];
      const Real tv_c = d_temp[idx];
      if (kv <= Ifront_kph && kv > Real(0.0)) {
        const Real logtem = enzo::min(enzo::max(std::log(tv_c), logtem0_d), logtem9_d);
        const std::int32_t raw_t = static_cast<std::int32_t>((logtem - logtem0_d) / dlogtem_d) + 1;
        const std::int32_t tidx_c = enzo::min(nbins_d - 1, enzo::max(std::int32_t(1), raw_t));
        const Real t1 = logtem0_d + (tidx_c - 1) * dlogtem_d;
        const Real tdef = dlogtem_d;
        const Real kr1 = d_k1[tidx_c] + (logtem - t1) * (d_k1[tidx_c + 1] - d_k1[tidx_c]) / tdef;
        const Real kr2 = d_k2[tidx_c] + (logtem - t1) * (d_k2[tidx_c + 1] - d_k2[tidx_c]) / tdef;
        const Real hi_v = d_hi[idx];
        const Real hii_v = d_hii[idx];
        const Real de_v = d_de[idx];
        const Real hiidot =
            a6inv_d * (kr1 * hi_v * de_v - kr2 * hii_v * de_v) + a3inv_d * hi_v * kv;
        d_alldt[idx] = Real(MAX_CHANGE) * hii_v / hiidot;
      } else {
        const Real cs = cs_factor_d * std::sqrt(gamma_d * tv_c);
        d_alldt[idx] =
            csn_d * aye /
            ((cs + std::fabs(d_vx[idx])) * dxinv_d + (cs + std::fabs(d_vy[idx])) * dyinv_d +
             (cs + std::fabs(d_vz[idx])) * dzinv_d);
      }
    }

    // 4. 3^3 weighted average + min-reduction over I-front cells (32-team capped)
    Real dt_min = huge_d;
    const std::int32_t i1_lim = enzo::min(ge1, dim0 - 1);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256) \
    is_device_ptr(d_alldt, d_kph) reduction(min : dt_min)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(min : dt_min)
#endif
    for (std::int32_t w = 0; w < workers; w++) {
      Real loc_min = huge_d;
      const std::int32_t nxy = nx * ny;
      for (std::int32_t c = w; c < nact; c += workers) {
        const std::int32_t kk = c / nxy + gs2;
        const std::int32_t r2 = c - (kk - gs2) * nxy;
        const std::int32_t jj = r2 / nx + gs1;
        const std::int32_t ii = (r2 - (jj - gs1) * nx) + gs0;
        const std::int32_t idx = (kk * dim1 + jj) * dim0 + ii;
        const Real kv = d_kph[idx];
        if (kv <= Ifront_kph && kv > Real(0.0)) {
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
          const Real cell_dt = (wt > Real(0.0)) ? (tdt / wt) : huge_d;
          if (cell_dt < loc_min)
            loc_min = cell_dt;
        }
      }
      if (loc_min < dt_min)
        dt_min = loc_min;
    }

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

  temperature = new Real[size];
  this->ComputeTemperatureField(temperature);

  Eint tidx, nbins;
  Real dxinv, dyinv, dzinv;
  Real HIIdot, a3inv, a6inv, kr1, kr2, cs;
  Real logtem, logtem0, logtem9, dlogtem, t1, t2, tdef, cs_factor;
  Real *alldt = new Real[size];
  for (i = 0; i < size; i++)
    alldt[i] = -huge_number;

  a3inv = 1.0 / (a * a * a);
  a6inv = a3inv * a3inv;
  dxinv = 1.0 / CellWidth[0][0];
  dyinv = 1.0 / CellWidth[1][0];
  dzinv = 1.0 / CellWidth[2][0];
  cs_factor = 9.082e3 / VelocityUnits / Mu;

#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == TRUE) {
    logtem0 = log(grackle_data->TemperatureStart);
    logtem9 = log(grackle_data->TemperatureEnd);
    nbins = grackle_data->NumberOfTemperatureBins;
    dlogtem = (logtem9 - logtem0) / Real(nbins - 1);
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
          logtem = enzo::min(enzo::max(log(temperature[index]), logtem0), logtem9);
          tidx = enzo::min(nbins - 1, enzo::max(1, Eint((logtem - logtem0) / dlogtem) + 1));
          t1 = logtem0 + (tidx - 1) * dlogtem;
          t2 = logtem0 + (tidx)*dlogtem;
          tdef = t2 - t1;

#ifdef USE_GRACKLE
          if (grackle_data->use_grackle == TRUE) {
            kr1 = grackle_rates.k1[tidx] +
                  (logtem - t1) * (grackle_rates.k1[tidx + 1] - grackle_rates.k1[tidx]) / tdef;
            kr2 = grackle_rates.k2[tidx] +
                  (logtem - t1) * (grackle_rates.k2[tidx + 1] - grackle_rates.k2[tidx]) / tdef;
          } else
#endif
          {
            kr1 = RateData.k1[tidx] +
                  (logtem - t1) * (RateData.k1[tidx + 1] - RateData.k1[tidx]) / tdef;
            kr2 = RateData.k2[tidx] +
                  (logtem - t1) * (RateData.k2[tidx + 1] - RateData.k2[tidx]) / tdef;
          }

          HIIdot = a6inv * (kr1 * BaryonField[HINum][index] * BaryonField[DeNum][index] -
                            kr2 * BaryonField[HIINum][index] * BaryonField[DeNum][index]) +
                   a3inv * BaryonField[HINum][index] * BaryonField[kphHINum][index];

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

  Eint i0, j0, k0, i1, j1, k1, ii, jj, kk;
  Eint imin, nn;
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
          i1 = enzo::min(i + 1, GridEndIndex[1]);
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

  delete[] temperature;
  delete[] alldt;

  return dt;
}
