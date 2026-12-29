#define DEBUG 0
#define MYPROC MyProcessorNumber == ProcessorNumber

/***********************************************************************
/
/  GRID CLASS (FINALIZE THE PHOTO-RATES BY DIVIDING BY NUMBER OF PARTICLES)
/
/  written by: John Wise
/  date:       June, 2009
/  modified1:
/
/  PURPOSE: 
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstdint>
#include <type_traits>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "cooling/PhotoelectricHeating.h"
#include "phys_constants.h"
#include "EnzoOpenMP.h"
#include "star/IndividualStarParams.h"
#include "LevelHierarchy.h"

#ifdef TRANSFER
namespace enzo::rt {
extern bool g_last_moray_step_ionizing_only;
}  // namespace enzo::rt

namespace {

// OpenMP target region containing pure-value RT and FUV/PE finalization kernels.
ENZO_BEGIN_DECLARE_TARGET
// Divides num by denom in double precision to avoid FP32 intermediate overflow or
// underflow, returning zero for zero numerators or non-positive denominators and
// clamping magnitudes to 1e35 (FP32) or 1e300 (FP64). Device-callable noexcept.
inline Real safe_rt_div(Real num, double denom) noexcept {
  if (num == Real(0) || denom <= 0.0)
    return Real(0);
  if constexpr (sizeof(Real) == 4) {
    if (denom >= 1.0e-30 && denom <= 1.0e30) {
      float q = static_cast<float>(num) / static_cast<float>(denom);
      if (q > 1.0e35f)
        q = 1.0e35f;
      else if (q < -1.0e35f)
        q = -1.0e35f;
      return static_cast<Real>(q);
    }
  }
  constexpr double kMaxVal = (sizeof(Real) == 4) ? 1.0e35 : 1.0e300;
  double q = static_cast<double>(num) / denom;
  if (q > kMaxVal)
    q = kMaxVal;
  else if (q < -kMaxVal)
    q = -kMaxVal;
  return static_cast<Real>(q);
}

inline Real safe_rt_scale(Real num, float inv_f, double denom_d, bool use_f) noexcept {
  if (num == Real(0) || denom_d <= 0.0)
    return Real(0);
  if constexpr (sizeof(Real) == 4) {
    if (use_f) {
      float q = static_cast<float>(num) * inv_f;
      if (q > 1.0e35f)
        q = 1.0e35f;
      else if (q < -1.0e35f)
        q = -1.0e35f;
      return static_cast<Real>(q);
    }
  }
  return safe_rt_div(num, denom_d);
}

// Finalizes accumulated Moray photo-ionization, photo-heating, and optional
// He / H2 / H- / H2+ dissociation rates at cell index by dividing each sum by
// d_factor * species_density (with a 0.25 factor for HeI/HeII, reflecting
// m_He / m_H = 4 in Enzo mass-density fields). Skips species loads and writes
// when accumulated rates are zero (identical to safe_rt_div(0, denom) == 0).
inline void finalize_rt_cell(std::size_t index, double d_factor, bool do_he, bool do_ms2,
                             bool do_kdiss, const Real *hi, Real *kphHI, Real *gamma,
                             const Real *hei, Real *kphHeI, const Real *heii, Real *kphHeII,
                             const Real *h2i, Real *kdissH2I, const Real *hm, Real *kphHM,
                             const Real *h2ii, Real *kdissH2II) noexcept {
  const Real kph_v = kphHI[index];
  const Real gam_v = gamma[index];
  if (kph_v != Real(0) || gam_v != Real(0)) {
    const double denom_hi = d_factor * static_cast<double>(hi[index]);
    const bool use_f = (sizeof(Real) == 4 && denom_hi >= 1.0e-30 && denom_hi <= 1.0e30);
    const float inv_hi = use_f ? (1.0f / static_cast<float>(denom_hi)) : 0.0f;
    if (kph_v != Real(0)) {
      kphHI[index] = safe_rt_scale(kph_v, inv_hi, denom_hi, use_f);
    }
    if (gam_v != Real(0)) {
      gamma[index] = safe_rt_scale(gam_v, inv_hi, denom_hi, use_f);
    }
  }

  if (do_he) {
    const Real kph1_v = kphHeI[index];
    if (kph1_v != Real(0)) {
      if constexpr (sizeof(Real) == 4) {
        const float denom_f = 0.25f * static_cast<float>(d_factor) * static_cast<float>(hei[index]);
        if (denom_f >= 1.0e-30f && denom_f <= 1.0e30f) {
          float q = static_cast<float>(kph1_v) / denom_f;
          if (q > 1.0e35f)
            q = 1.0e35f;
          else if (q < -1.0e35f)
            q = -1.0e35f;
          kphHeI[index] = static_cast<Real>(q);
        } else {
          kphHeI[index] = safe_rt_div(kph1_v, 0.25 * d_factor * static_cast<double>(hei[index]));
        }
      } else {
        kphHeI[index] = safe_rt_div(kph1_v, 0.25 * d_factor * static_cast<double>(hei[index]));
      }
    }
    const Real kph2_v = kphHeII[index];
    if (kph2_v != Real(0)) {
      if constexpr (sizeof(Real) == 4) {
        const float denom_f =
            0.25f * static_cast<float>(d_factor) * static_cast<float>(heii[index]);
        if (denom_f >= 1.0e-30f && denom_f <= 1.0e30f) {
          float q = static_cast<float>(kph2_v) / denom_f;
          if (q > 1.0e35f)
            q = 1.0e35f;
          else if (q < -1.0e35f)
            q = -1.0e35f;
          kphHeII[index] = static_cast<Real>(q);
        } else {
          kphHeII[index] = safe_rt_div(kph2_v, 0.25 * d_factor * static_cast<double>(heii[index]));
        }
      } else {
        kphHeII[index] = safe_rt_div(kph2_v, 0.25 * d_factor * static_cast<double>(heii[index]));
      }
    }
  }
  if (do_ms2) {
    if (do_kdiss) {
      const Real kd_v = kdissH2I[index];
      if (kd_v != Real(0)) {
        kdissH2I[index] = safe_rt_div(kd_v, d_factor * static_cast<double>(h2i[index]));
      }
    }
    if (kphHM != nullptr && hm != nullptr) {
      const Real hm_v = kphHM[index];
      if (hm_v != Real(0)) {
        kphHM[index] = safe_rt_div(hm_v, d_factor * static_cast<double>(hm[index]));
      }
    }
    if (kdissH2II != nullptr && h2ii != nullptr) {
      const Real kd2_v = kdissH2II[index];
      if (kd2_v != Real(0)) {
        kdissH2II[index] = safe_rt_div(kd2_v, d_factor * static_cast<double>(h2ii[index]));
      }
    }
  }
}

struct RTFinalizeFUVParams {
  enzo::pe::PEUnitContext pe_ctx{};
  double g_bg_code = 0.0;
  std::uint8_t active = 0;
};

// Combines ray-traced FUV flux (code units) with the isotropic HM2012 FUV
// background fp.g_bg_code at cell index and writes the resulting photoelectric
// heating rate pe_heating[index] in code volumetric heating units
// (DensityUnits * VelocityUnits^2 / TimeUnits). Passes dx_shield_cm = -1.0 to
// omit local cell dust self-shielding because Moray FUV rays already apply
// optical-depth attenuation during transport; device-callable and noexcept.
inline void finalize_fuv_pe_cell(std::size_t index, const RTFinalizeFUVParams &fp, bool rad_present,
                                 const Real *dens, const Real *te, const Real *ge, const Real *vx,
                                 const Real *vy, const Real *vz, const Real *bx, const Real *by,
                                 const Real *bz, const Real *hi, const Real *hii, const Real *hei,
                                 const Real *heii, const Real *heiii, const Real *hm,
                                 const Real *h2i, const Real *h2ii, const Real *de,
                                 const Real *metal, const Real *sn_colour, Real *fuv_rate,
                                 Real *pe_heating, const Real *d_c_s = nullptr,
                                 const Real *d_c_l = nullptr, const Real *d_mg_s = nullptr,
                                 const Real *d_mg_l = nullptr, const Real *d_fe_s = nullptr,
                                 const Real *d_fe_l = nullptr) noexcept {
  if (fuv_rate == nullptr) {
    if (pe_heating != nullptr) {
      pe_heating[index] = Real(0.0);
    }
    return;
  }
  const Real ray_fuv = rad_present ? fuv_rate[index] : Real(0.0);
  const Real bg_fuv = (fp.g_bg_code > 0.0) ? static_cast<Real>(fp.g_bg_code) : Real(0.0);
  fuv_rate[index] = ray_fuv + bg_fuv;
  if (pe_heating == nullptr) {
    return;
  }
  const double g_cgs = static_cast<double>(fuv_rate[index]) * fp.pe_ctx.flux_conv;
  const Real rho = (dens != nullptr) ? dens[index] : Real(0.0);
  Real met = Real(0.0);
  if (metal != nullptr) {
    met += metal[index];
  }
  if (sn_colour != nullptr) {
    met += sn_colour[index];
  }
  if (fp.pe_ctx.use_live_dust != 0 && d_c_s != nullptr && d_c_l != nullptr && d_mg_s != nullptr &&
      d_mg_l != nullptr && d_fe_s != nullptr && d_fe_l != nullptr) {
    pe_heating[index] = enzo::pe::EvaluateCellPEHeatingCodeLiveDust(
        fp.pe_ctx, g_cgs, /*dx_shield_cm=*/-1.0, rho, (te != nullptr) ? te[index] : Real(0.0),
        (ge != nullptr) ? ge[index] : Real(0.0), (vx != nullptr) ? vx[index] : Real(0.0),
        (vy != nullptr) ? vy[index] : Real(0.0), (vz != nullptr) ? vz[index] : Real(0.0),
        (bx != nullptr) ? bx[index] : Real(0.0), (by != nullptr) ? by[index] : Real(0.0),
        (bz != nullptr) ? bz[index] : Real(0.0), (hi != nullptr) ? hi[index] : Real(0.0),
        (hii != nullptr) ? hii[index] : Real(0.0), (hei != nullptr) ? hei[index] : Real(0.0),
        (heii != nullptr) ? heii[index] : Real(0.0), (heiii != nullptr) ? heiii[index] : Real(0.0),
        (hm != nullptr) ? hm[index] : Real(0.0), (h2i != nullptr) ? h2i[index] : Real(0.0),
        (h2ii != nullptr) ? h2ii[index] : Real(0.0), (de != nullptr) ? de[index] : Real(0.0), met,
        d_c_s[index], d_c_l[index], d_mg_s[index], d_mg_l[index], d_fe_s[index], d_fe_l[index]);
    return;
  }
  pe_heating[index] = enzo::pe::EvaluateCellPEHeatingCode(
      fp.pe_ctx, g_cgs, /*dx_shield_cm=*/-1.0, rho, (te != nullptr) ? te[index] : Real(0.0),
      (ge != nullptr) ? ge[index] : Real(0.0), (vx != nullptr) ? vx[index] : Real(0.0),
      (vy != nullptr) ? vy[index] : Real(0.0), (vz != nullptr) ? vz[index] : Real(0.0),
      (bx != nullptr) ? bx[index] : Real(0.0), (by != nullptr) ? by[index] : Real(0.0),
      (bz != nullptr) ? bz[index] : Real(0.0), (hi != nullptr) ? hi[index] : Real(0.0),
      (hii != nullptr) ? hii[index] : Real(0.0), (hei != nullptr) ? hei[index] : Real(0.0),
      (heii != nullptr) ? heii[index] : Real(0.0), (heiii != nullptr) ? heiii[index] : Real(0.0),
      (hm != nullptr) ? hm[index] : Real(0.0), (h2i != nullptr) ? h2i[index] : Real(0.0),
      (h2ii != nullptr) ? h2ii[index] : Real(0.0), (de != nullptr) ? de[index] : Real(0.0), met);
}
// End OpenMP target region; host-only setup and driver routines follow.
ENZO_END_DECLARE_TARGET

// Builds the POD FUV/PE unit-conversion context and isotropic HM2012 background
// flux (code flux units) evaluated at PhotonTime redshift for ray-traced Moray
// FUV mode. Returns active == 0 when FUV heating is disabled or optically thin.
// Host-only helper reading global physics, EOS, and cosmology parameters.
RTFinalizeFUVParams build_fuv_finalize_params(Real DensityUnits, Real LengthUnits,
                                              Real TemperatureUnits, Real TimeUnits,
                                              Real VelocityUnits) {
  RTFinalizeFUVParams fp{};
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  if (indiv_p.fuv_heating == 0 || indiv_p.rt_optically_thin_fuv != 0) {
    return fp;
  }
  fp.active = 1;
  fp.pe_ctx = enzo::pe::MakePEUnitContext(
      static_cast<double>(DensityUnits), static_cast<double>(LengthUnits),
      static_cast<double>(TemperatureUnits), static_cast<double>(TimeUnits),
      static_cast<double>(VelocityUnits), static_cast<double>(indiv_p.fuv_temperature_cutoff),
      static_cast<double>(indiv_p.pe_dust_efficiency),
      static_cast<double>(CoolData.HydrogenFractionByMass), Gamma, Mu,
      static_cast<std::int32_t>(MultiSpecies), static_cast<std::int32_t>(indiv_p.pe_dust_model),
      DualEnergyFormalism != 0, enzo::eos::is_mhd_active(), enzo::eos::is_zeus_hydro());
  if (enzo::dust::IsCoupledDustEnabled() &&
      enzo::dust::GlobalCoupledDustParams().couple_pe_heat != 0) {
    fp.pe_ctx.use_live_dust = 1U;
    fp.pe_ctx.dust_derived =
        enzo::dust::MakeCoupledDustDerived(enzo::dust::GlobalCoupledDustParams());
  }

  double redshift = 0.0;
  if (ComovingCoordinates) {
    FLOAT a = FLOAT(1.0), dadt = FLOAT(0.0);
    if (CosmologyComputeExpansionFactor(PhotonTime, &a, &dadt) == SUCCESS && a > FLOAT(0.0)) {
      redshift = (1.0 + static_cast<double>(InitialRedshift)) / static_cast<double>(a) - 1.0;
    }
  } else if (RadiationFieldRedshift >= Real(0.0)) {
    redshift = static_cast<double>(RadiationFieldRedshift);
  }
  const double g_bg_cgs =
      enzo::pe::EvaluateHM2012FUVBackgroundCgs(redshift, indiv_p.use_fuv_background != 0);
  fp.g_bg_code = g_bg_cgs * fp.pe_ctx.inv_flux_conv;
  return fp;
}

struct RTFinalizeSlimDesc {
  Real *d_slab = nullptr;
  std::int64_t field_stride = 0;
  Real factor = Real(1);
  std::int32_t dim0 = 0, dim1 = 0;
  std::int32_t gs0 = 0, gs1 = 0, gs2 = 0;
  std::int32_t nx = 0, nxy = 0, nact = 0;
  enzo::device::FastDiv32 fd_nx{};
  enzo::device::FastDiv32 fd_nxy{};
  std::int32_t max_kph_idx = -1;
  std::int16_t f_hi = -1, f_hei = -1, f_heii = -1, f_h2i = -1, f_hm = -1, f_h2ii = -1;
  std::int16_t f_kphHI = -1, f_gamma = -1, f_kphHeI = -1, f_kphHeII = -1;
  std::int16_t f_kdissH2I = -1, f_kphHM = -1, f_kdissH2II = -1;
  std::uint8_t do_he = 0;
  std::uint8_t do_ms2 = 0;
  std::uint8_t do_kdiss = 0;
};

struct RTFinalizeGridDesc {
  Real *d_slab = nullptr;
  std::int64_t field_stride = 0;
  std::int32_t dim0 = 0, dim1 = 0;
  std::int32_t gs0 = 0, gs1 = 0, gs2 = 0;
  std::int32_t nx = 0, ny = 0, nz = 0;
  Real factor = Real(1);
  std::int16_t f_hi = -1, f_hei = -1, f_heii = -1, f_h2i = -1, f_hm = -1, f_h2ii = -1;
  std::int16_t f_hii = -1, f_heiii = -1, f_de = -1;
  std::int16_t f_dens = -1, f_te = -1, f_ge = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::int16_t f_bx = -1, f_by = -1, f_bz = -1;
  std::int16_t f_metal = -1, f_sn_colour = -1;
  std::int16_t f_fuv = -1, f_pe = -1;
  std::int16_t f_dust[6] = {-1, -1, -1, -1, -1, -1};
  std::int16_t f_kphHI = -1, f_gamma = -1, f_kphHeI = -1, f_kphHeII = -1;
  std::int16_t f_kdissH2I = -1, f_kphHM = -1, f_kdissH2II = -1;
  std::int32_t max_kph_idx = -1;
  std::uint8_t do_rt_div = 1;
  std::uint8_t do_he = 0;
  std::uint8_t do_ms2 = 0;
  std::uint8_t do_kdiss = 0;
  std::uint8_t do_fuv = 0;
};

}  // namespace
#endif

// Purpose:
//   Batch finalizer converting accumulated Moray photon-segment sums on active
//   grids into cell-averaged photo-ionization, photo-heating, dissociation, and
//   optional ray-traced FUV photoelectric heating rates. Dispatches to the
//   single-grid host path under OpenMP when GPU offload is inactive, or launches
//   a single tiled GPU kernel across all eligible local grids.
//
// Physics & Discretization:
//   Ray tracing deposits extensive rates weighted by species particle count
//   n_s * V_cell. Finalization divides H, H2, and H- rates by
//   d_factor * rho_s_code and HeI/HeII rates by 0.25 * d_factor * rho_He_code,
//   where d_factor = (DensityUnits / m_H) * CellVolume. In ray-traced FUV mode,
//   the unshielded Haardt & Madau (2012) 5.6-11.2 eV background G_bg(z) is added
//   to FUVRate and converted to PeHeatingRate via Wolfire et al. (2003) grain
//   heating without double-applying local cell dust self-shielding.
//
// Algorithm Steps:
//   Step 1: Dispatch to FinalizeRadiationFields under OpenMP when GPU is off.
//   Step 2: Compute PhotonTime CGS unit conversions and HM2012 FUV parameters.
//   Step 3: Build per-grid POD descriptors and baryon field indices on device.
//   Step 4: Build 256-cell tile offsets and upload descriptor/output staging.
//   Step 5: Execute the tiled batched finalization kernel over active cells.
//   Step 6: Download cached HI values and rescale host MaximumkphIfront rates.
//
// Residency & Invariants:
//   Skips nullptr and non-local grids (MyProcessorNumber != ProcessorNumber).
//   Marks device baryon slabs kReadWrite and calls MarkRTFieldsDirty when FUV
//   or PE fields are updated. CPU fallback wraps exceptions via
//   ParallelExceptionGuard and rethrows after the OpenMP loop completes.
int grid::FinalizeRadiationFieldsBatch(grid *const *grids, int ngrids) {
  if (ngrids <= 0)
    return SUCCESS;

#ifdef TRANSFER
  // Step 1: On CPU builds, parallelize single-grid finalization with dynamic
  // scheduling because RadiationPresent varies across grids in a level.
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool want_fuv_bg_only = (indiv_p.fuv_heating != 0 && indiv_p.rt_optically_thin_fuv == 0 &&
                                 indiv_p.use_fuv_background != 0);
  if (!enzo::target::gpu_active()) {
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < ngrids; gi++) {
      if (grids[gi] != nullptr && (grids[gi]->RadiationPresent() == TRUE || want_fuv_bg_only)) {
        exc_guard.run([&]() { return grids[gi]->FinalizeRadiationFields(); });
      }
    }
    return exc_guard.check_or_rethrow();
  }

  // Step 2: Evaluate CGS conversion factors at PhotonTime so species number
  // counts and HM2012 background redshift match the completed ray-trace step.
  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  const Real DensityConversion = DensityUnits / mh;
  const RTFinalizeFUVParams fuv_prm = build_fuv_finalize_params(
      DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits);

  // Step 3: Collect eligible grids in parallel across host OpenMP threads, ensure baryon
  // slabs reside on device, and resolve species and RT field indices.
  struct FinPrepSlot {
    std::uint8_t active = 0;
    std::uint8_t err = 0;
    RTFinalizeGridDesc d{};
  };
  static std::vector<FinPrepSlot> prep;
  prep.resize(static_cast<std::size_t>(ngrids));

  // Pre-resolve common species/RT field indices once from the first local grid to avoid 37k
  // redundant linear FieldType scans on every RT substep.
  struct RefFinLayout {
    bool valid = false;
    int nbf = 0;
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1;
    int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1;
    int kdissH2INum = -1, kphHMNum = -1, kdissH2IINum = -1;
  };
  RefFinLayout ref_fl{};
  for (int gi = 0; gi < ngrids; gi++) {
    grid *g0 = grids[gi];
    if (g0 == nullptr || MyProcessorNumber != g0->ProcessorNumber ||
        g0->NumberOfBaryonFields <= 0 || g0->NumberOfBaryonFields > MAX_NUMBER_OF_BARYON_FIELDS) {
      continue;
    }
    int DINum = -1, DIINum = -1, HDINum = -1;
    if (MultiSpecies >= 1) {
      if (g0->IdentifySpeciesFields(ref_fl.DeNum, ref_fl.HINum, ref_fl.HIINum, ref_fl.HeINum,
                                    ref_fl.HeIINum, ref_fl.HeIIINum, ref_fl.HMNum, ref_fl.H2INum,
                                    ref_fl.H2IINum, DINum, DIINum, HDINum) == FAIL) {
        break;
      }
      if (MultiSpecies <= 1) {
        ref_fl.HMNum = ref_fl.H2INum = ref_fl.H2IINum = -1;
      }
    }
    g0->IdentifyRadiativeTransferFields(ref_fl.kphHINum, ref_fl.gammaNum, ref_fl.kphHeINum,
                                        ref_fl.kphHeIINum, ref_fl.kdissH2INum, ref_fl.kphHMNum,
                                        ref_fl.kdissH2IINum);
    ref_fl.nbf = g0->NumberOfBaryonFields;
    std::memcpy(ref_fl.ft, g0->FieldType, static_cast<std::size_t>(ref_fl.nbf) * sizeof(int));
    ref_fl.valid = true;
    break;
  }

#ifdef _OPENMP
#pragma omp parallel for if (ngrids >= 64) schedule(static)
#endif
  for (int gi = 0; gi < ngrids; gi++) {
    FinPrepSlot &sl = prep[static_cast<std::size_t>(gi)];
    sl.active = 0;
    sl.err = 0;
    grid *g = grids[gi];
    if (g == nullptr || MyProcessorNumber != g->ProcessorNumber)
      continue;
    const bool rad_present = (g->RadiationPresent() == TRUE);
    if (!rad_present && !want_fuv_bg_only)
      continue;

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

    const bool use_ref = (ref_fl.valid && g->NumberOfBaryonFields == ref_fl.nbf &&
                          std::memcmp(g->FieldType, ref_fl.ft,
                                      static_cast<std::size_t>(ref_fl.nbf) * sizeof(int)) == 0);
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1, HMNum = -1,
        H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    if (MultiSpecies >= 1 || rad_present) {
      if (use_ref) {
        DeNum = ref_fl.DeNum;
        HINum = ref_fl.HINum;
        HIINum = ref_fl.HIINum;
        HeINum = ref_fl.HeINum;
        HeIINum = ref_fl.HeIINum;
        HeIIINum = ref_fl.HeIIINum;
        HMNum = ref_fl.HMNum;
        H2INum = ref_fl.H2INum;
        H2IINum = ref_fl.H2IINum;
      } else {
        if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                     H2IINum, DINum, DIINum, HDINum) == FAIL) {
          sl.err = 1;
          continue;
        }
        if (MultiSpecies <= 1) {
          HMNum = H2INum = H2IINum = -1;
        }
      }
    }
    int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1, kdissH2INum = -1,
        kphHMNum = -1, kdissH2IINum = -1;
    if (rad_present) {
      if (use_ref) {
        kphHINum = ref_fl.kphHINum;
        gammaNum = ref_fl.gammaNum;
        kphHeINum = ref_fl.kphHeINum;
        kphHeIINum = ref_fl.kphHeIINum;
        kdissH2INum = ref_fl.kdissH2INum;
        kphHMNum = ref_fl.kphHMNum;
        kdissH2IINum = ref_fl.kdissH2IINum;
      } else {
        g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                           kphHMNum, kdissH2IINum);
      }
    }

    Real CellVolume = Real(1.0);
    for (int dim = 0; dim < g->GridRank; dim++)
      CellVolume *= g->CellWidth[dim][0];

    RTFinalizeGridDesc &d = sl.d;
    d = RTFinalizeGridDesc{};
    d.d_slab = g->GetDeviceBaryonSlab();
    d.field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
    d.dim0 = static_cast<std::int32_t>(g->GridDimension[0]);
    d.dim1 = static_cast<std::int32_t>(g->GridDimension[1]);
    d.gs0 = static_cast<std::int32_t>(g->GridStartIndex[0]);
    d.gs1 = static_cast<std::int32_t>(g->GridStartIndex[1]);
    d.gs2 = static_cast<std::int32_t>(g->GridStartIndex[2]);
    d.nx = static_cast<std::int32_t>(g->GridEndIndex[0] - g->GridStartIndex[0] + 1);
    d.ny = static_cast<std::int32_t>(g->GridEndIndex[1] - g->GridStartIndex[1] + 1);
    d.nz = static_cast<std::int32_t>(g->GridEndIndex[2] - g->GridStartIndex[2] + 1);
    d.factor = DensityConversion * CellVolume;
    d.f_hi = static_cast<std::int16_t>(HINum);
    d.f_hii = static_cast<std::int16_t>(HIINum);
    d.f_hei = static_cast<std::int16_t>(HeINum);
    d.f_heii = static_cast<std::int16_t>(HeIINum);
    d.f_heiii = static_cast<std::int16_t>(HeIIINum);
    d.f_de = static_cast<std::int16_t>(DeNum);
    d.f_h2i = static_cast<std::int16_t>(H2INum);
    d.f_hm = static_cast<std::int16_t>(HMNum);
    d.f_h2ii = static_cast<std::int16_t>(H2IINum);
    d.f_kphHI = static_cast<std::int16_t>(kphHINum);
    d.f_gamma = static_cast<std::int16_t>(gammaNum);
    d.f_kphHeI = static_cast<std::int16_t>(kphHeINum);
    d.f_kphHeII = static_cast<std::int16_t>(kphHeIINum);
    d.f_kdissH2I = static_cast<std::int16_t>(kdissH2INum);
    d.f_kphHM = static_cast<std::int16_t>(kphHMNum);
    d.f_kdissH2II =
        (RadiativeTransferH2IIDiss != FALSE) ? static_cast<std::int16_t>(kdissH2IINum) : -1;
    d.max_kph_idx = (rad_present && g->IndexOfMaximumkph >= 0)
                        ? static_cast<std::int32_t>(g->IndexOfMaximumkph)
                        : -1;
    d.do_rt_div = rad_present ? 1 : 0;
    d.do_he = (rad_present && RadiativeTransferHydrogenOnly == FALSE) ? 1 : 0;
    d.do_ms2 = (rad_present && MultiSpecies > 1 && !RadiativeTransferFLD) ? 1 : 0;
    d.do_kdiss =
        (d.do_ms2 && !RadiativeTransferUseH2Shielding && !RadiativeTransferOpticallyThinH2) ? 1 : 0;

    if (fuv_prm.active) {
      const int f_fuv = FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields);
      const int f_pe = FindField(PeHeatingRate, g->FieldType, g->NumberOfBaryonFields);
      if (f_fuv >= 0 || f_pe >= 0) {
        g->MarkRTFieldsDirty();
        d.do_fuv = 1;
        d.f_fuv = static_cast<std::int16_t>(f_fuv);
        d.f_pe = static_cast<std::int16_t>(f_pe);
        d.f_dens =
            static_cast<std::int16_t>(FindField(Density, g->FieldType, g->NumberOfBaryonFields));
        int f_te = FindField(TotalEnergy, g->FieldType, g->NumberOfBaryonFields);
        if (fuv_prm.pe_ctx.is_zeus && f_te < 0) {
          f_te = FindField(InternalEnergy, g->FieldType, g->NumberOfBaryonFields);
        }
        d.f_te = static_cast<std::int16_t>(f_te);
        d.f_ge = fuv_prm.pe_ctx.dual_energy
                     ? static_cast<std::int16_t>(
                           FindField(InternalEnergy, g->FieldType, g->NumberOfBaryonFields))
                     : -1;
        d.f_vx =
            static_cast<std::int16_t>(FindField(Velocity1, g->FieldType, g->NumberOfBaryonFields));
        d.f_vy =
            static_cast<std::int16_t>(FindField(Velocity2, g->FieldType, g->NumberOfBaryonFields));
        d.f_vz =
            static_cast<std::int16_t>(FindField(Velocity3, g->FieldType, g->NumberOfBaryonFields));
        if (fuv_prm.pe_ctx.is_mhd) {
          d.f_bx =
              static_cast<std::int16_t>(FindField(Bfield1, g->FieldType, g->NumberOfBaryonFields));
          d.f_by =
              static_cast<std::int16_t>(FindField(Bfield2, g->FieldType, g->NumberOfBaryonFields));
          d.f_bz =
              static_cast<std::int16_t>(FindField(Bfield3, g->FieldType, g->NumberOfBaryonFields));
        }
        d.f_metal = static_cast<std::int16_t>(
            FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields));
        d.f_sn_colour =
            static_cast<std::int16_t>(FindField(SNColour, g->FieldType, g->NumberOfBaryonFields));
        if (fuv_prm.pe_ctx.use_live_dust != 0) {
          for (int di = 0; di < 6; ++di) {
            d.f_dust[di] =
                static_cast<std::int16_t>(FindField(static_cast<field_type>(CoupledDustBase + di),
                                                    g->FieldType, g->NumberOfBaryonFields));
          }
        }
      }
    }
    sl.active = 1;
  }

  static std::vector<RTFinalizeGridDesc> descs;
  static std::vector<grid *> active_grids;
  descs.clear();
  active_grids.clear();
  descs.reserve(static_cast<std::size_t>(ngrids));
  active_grids.reserve(static_cast<std::size_t>(ngrids));
  std::int64_t total_cells = 0;
  for (int gi = 0; gi < ngrids; gi++) {
    const FinPrepSlot &sl = prep[static_cast<std::size_t>(gi)];
    if (sl.err != 0) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
    if (sl.active != 0) {
      descs.push_back(sl.d);
      active_grids.push_back(grids[gi]);
      total_cells +=
          static_cast<std::int64_t>(sl.d.nx) * static_cast<std::int64_t>(sl.d.ny) * sl.d.nz;
    }
  }

  // Step 4: Partition grids into 256-cell tiles and upload descriptors, tile
  // offsets, and zeroed HI scratch slots for I-front maximum rescaling.
  const std::size_t ng = descs.size();
  if (ng == 0 || total_cells <= 0)
    return SUCCESS;

  constexpr std::int32_t kTile = 256;
  const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
      ng, [&](std::size_t i) { return descs[i].nx * descs[i].ny * descs[i].nz; }, kTile);

  bool any_max = false;
  for (std::size_t i = 0; i < ng; i++) {
    if (descs[i].max_kph_idx >= 0) {
      any_max = true;
      break;
    }
  }

  // Step 5: Map each tile element back to its active 3D index and apply RT rate
  // division followed by optional FUV/PE updates on device-resident SoA slabs.
  // Specialize on `!fuv_prm.active` with a compact FastDiv32 descriptor and
  // ionizing-only MS2 skip to cut descriptor traffic, integer divisions, and wasted kphHM loads.
  enzo::staging::StagingPack pack;
  enzo::staging::Slice<Real> s_hi_max{};
  if (fuv_prm.active) {
    auto s_descs = pack.reserve(descs);
    auto s_toffs = pack.reserve(h_toffs);
    if (any_max) {
      s_hi_max = pack.reserve<Real>(ng);
    }
    pack.allocate();
    pack.copy_in(s_descs, descs);
    pack.copy_in(s_toffs, h_toffs);
    if (any_max) {
      pack.zero_in(s_hi_max);
    }
    pack.upload();

    const auto *d_descs = pack.device_ptr(s_descs);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    auto *d_hi_max = any_max ? pack.device_ptr(s_hi_max) : nullptr;

    enzo::batch::for_each_tile_offsets_batch<kTile>(
        d_toffs, ng, h_toffs.back(),
        [d_descs, d_hi_max, fuv_prm](std::int32_t lo, std::int32_t rem) noexcept {
          const RTFinalizeGridDesc &d = d_descs[lo];
          const std::int32_t nxy = d.nx * d.ny;
          const std::int32_t nact = nxy * d.nz;
          if (rem >= nact)
            return;
          std::int32_t ii = 0, jj = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(rem, d.nx, nxy, ii, jj, kk);
          const std::size_t index =
              enzo::geo::grid_offset_3d(ii + d.gs0, jj + d.gs1, kk + d.gs2, d.dim0, d.dim1);

          Real *const slab = d.d_slab;
          const std::int64_t fs = d.field_stride;
          if (d.do_rt_div != 0) {
            const bool do_he = (d.do_he != 0);
            const bool do_ms2 = (d.do_ms2 != 0);
            const bool do_kdiss = (d.do_kdiss != 0);
            const bool do_kph_hm = (do_ms2 && d.f_kphHM >= 0 && d.f_hm >= 0);
            const bool do_kdiss_h2ii = (do_ms2 && d.f_kdissH2II >= 0 && d.f_h2ii >= 0);
            const Real *hi_ptr = slab + static_cast<std::int64_t>(d.f_hi) * fs;
            finalize_rt_cell(
                index, static_cast<double>(d.factor), do_he, do_ms2, do_kdiss, hi_ptr,
                slab + static_cast<std::int64_t>(d.f_kphHI) * fs,
                slab + static_cast<std::int64_t>(d.f_gamma) * fs,
                do_he ? (slab + static_cast<std::int64_t>(d.f_hei) * fs) : nullptr,
                do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeI) * fs) : nullptr,
                do_he ? (slab + static_cast<std::int64_t>(d.f_heii) * fs) : nullptr,
                do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeII) * fs) : nullptr,
                do_kdiss ? (slab + static_cast<std::int64_t>(d.f_h2i) * fs) : nullptr,
                do_kdiss ? (slab + static_cast<std::int64_t>(d.f_kdissH2I) * fs) : nullptr,
                do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_hm) * fs) : nullptr,
                do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_kphHM) * fs) : nullptr,
                do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_h2ii) * fs) : nullptr,
                do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_kdissH2II) * fs) : nullptr);
            if (d_hi_max != nullptr && static_cast<std::int32_t>(index) == d.max_kph_idx) {
              d_hi_max[lo] = hi_ptr[index];
            }
          }
          if (d.do_fuv != 0) {
            auto sptr = [&](std::int16_t f) -> Real * {
              return (f >= 0) ? (slab + static_cast<std::int64_t>(f) * fs) : nullptr;
            };
            finalize_fuv_pe_cell(index, fuv_prm, d.do_rt_div != 0, sptr(d.f_dens), sptr(d.f_te),
                                 sptr(d.f_ge), sptr(d.f_vx), sptr(d.f_vy), sptr(d.f_vz),
                                 sptr(d.f_bx), sptr(d.f_by), sptr(d.f_bz), sptr(d.f_hi),
                                 sptr(d.f_hii), sptr(d.f_hei), sptr(d.f_heii), sptr(d.f_heiii),
                                 sptr(d.f_hm), sptr(d.f_h2i), sptr(d.f_h2ii), sptr(d.f_de),
                                 sptr(d.f_metal), sptr(d.f_sn_colour), sptr(d.f_fuv), sptr(d.f_pe),
                                 sptr(d.f_dust[0]), sptr(d.f_dust[1]), sptr(d.f_dust[2]),
                                 sptr(d.f_dust[3]), sptr(d.f_dust[4]), sptr(d.f_dust[5]));
          }
        });
  } else {
    const bool skip_non_ion_ms2 = enzo::rt::g_last_moray_step_ionizing_only;
    enzo::rt::g_last_moray_step_ionizing_only = false;
    thread_local std::vector<RTFinalizeSlimDesc> slim_descs;
    slim_descs.resize(ng);
    const RTFinalizeGridDesc *const src_arr = descs.data();
    RTFinalizeSlimDesc *const dst_arr = slim_descs.data();
#ifdef _OPENMP
#pragma omp parallel for if (ng >= 256) schedule(static)
#endif
    for (std::size_t i = 0; i < ng; ++i) {
      const RTFinalizeGridDesc &src = src_arr[i];
      RTFinalizeSlimDesc &dst = dst_arr[i];
      dst.d_slab = src.d_slab;
      dst.field_stride = src.field_stride;
      dst.factor = src.factor;
      dst.dim0 = src.dim0;
      dst.dim1 = src.dim1;
      dst.gs0 = src.gs0;
      dst.gs1 = src.gs1;
      dst.gs2 = src.gs2;
      dst.nx = src.nx;
      dst.nxy = src.nx * src.ny;
      dst.nact = dst.nxy * src.nz;
      dst.fd_nx = enzo::device::make_fast_div32(dst.nx);
      dst.fd_nxy = enzo::device::make_fast_div32(dst.nxy);
      dst.max_kph_idx = src.max_kph_idx;
      dst.f_hi = src.f_hi;
      dst.f_hei = src.f_hei;
      dst.f_heii = src.f_heii;
      dst.f_h2i = src.f_h2i;
      dst.f_hm = src.f_hm;
      dst.f_h2ii = src.f_h2ii;
      dst.f_kphHI = src.f_kphHI;
      dst.f_gamma = src.f_gamma;
      dst.f_kphHeI = src.f_kphHeI;
      dst.f_kphHeII = src.f_kphHeII;
      dst.f_kdissH2I = src.f_kdissH2I;
      dst.f_kphHM = src.f_kphHM;
      dst.f_kdissH2II = src.f_kdissH2II;
      dst.do_he = src.do_he;
      dst.do_kdiss = src.do_kdiss;
      dst.do_ms2 = (src.do_ms2 != 0 && (!skip_non_ion_ms2 || src.do_kdiss != 0)) ? 1 : 0;
    }

    auto s_descs = pack.reserve(slim_descs);
    auto s_toffs = pack.reserve(h_toffs);
    if (any_max) {
      s_hi_max = pack.reserve<Real>(ng);
    }
    pack.allocate();
    pack.copy_in(s_descs, slim_descs);
    pack.copy_in(s_toffs, h_toffs);
    if (any_max) {
      pack.zero_in(s_hi_max);
    }
    pack.upload();

    const auto *d_descs = pack.device_ptr(s_descs);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    auto *d_hi_max = any_max ? pack.device_ptr(s_hi_max) : nullptr;

    enzo::batch::for_each_tile_offsets_batch<kTile, kTile, 1024>(
        d_toffs, ng, h_toffs.back(),
        [d_descs, d_hi_max](std::int32_t lo, std::int32_t rem) noexcept {
          const RTFinalizeSlimDesc &d = d_descs[lo];
          if (rem >= d.nact)
            return;
          int ii = 0, jj = 0, kk = 0;
          enzo::device::unflatten_3d_fast(rem, d.nx, d.nxy, d.fd_nx, d.fd_nxy, ii, jj, kk);
          const std::size_t index =
              enzo::geo::grid_offset_3d(ii + d.gs0, jj + d.gs1, kk + d.gs2, d.dim0, d.dim1);

          Real *const slab = d.d_slab;
          const std::int64_t fs = d.field_stride;
          const bool do_he = (d.do_he != 0);
          const bool do_ms2 = (d.do_ms2 != 0);
          const bool do_kdiss = (d.do_kdiss != 0);
          const bool do_kph_hm = (do_ms2 && d.f_kphHM >= 0 && d.f_hm >= 0);
          const bool do_kdiss_h2ii = (do_ms2 && d.f_kdissH2II >= 0 && d.f_h2ii >= 0);
          const Real *hi_ptr = slab + static_cast<std::int64_t>(d.f_hi) * fs;
          finalize_rt_cell(
              index, static_cast<double>(d.factor), do_he, do_ms2, do_kdiss, hi_ptr,
              slab + static_cast<std::int64_t>(d.f_kphHI) * fs,
              slab + static_cast<std::int64_t>(d.f_gamma) * fs,
              do_he ? (slab + static_cast<std::int64_t>(d.f_hei) * fs) : nullptr,
              do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeI) * fs) : nullptr,
              do_he ? (slab + static_cast<std::int64_t>(d.f_heii) * fs) : nullptr,
              do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeII) * fs) : nullptr,
              do_kdiss ? (slab + static_cast<std::int64_t>(d.f_h2i) * fs) : nullptr,
              do_kdiss ? (slab + static_cast<std::int64_t>(d.f_kdissH2I) * fs) : nullptr,
              do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_hm) * fs) : nullptr,
              do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_kphHM) * fs) : nullptr,
              do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_h2ii) * fs) : nullptr,
              do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_kdissH2II) * fs) : nullptr);
          if (d_hi_max != nullptr && static_cast<std::int32_t>(index) == d.max_kph_idx) {
            d_hi_max[lo] = hi_ptr[index];
          }
        });
  }

  // Step 6: Download cached HI densities only when at least one grid tracks an
  // I-front maximum cell, then finalize MaximumkphIfront on host.
  if (any_max) {
    pack.download_slice(s_hi_max);
    const auto *h_hi_max = pack.host_ptr(s_hi_max);
    for (std::size_t i = 0; i < ng; i++) {
      if (descs[i].max_kph_idx >= 0) {
        active_grids[i]->MaximumkphIfront =
            safe_rt_div(active_grids[i]->MaximumkphIfront,
                        static_cast<double>(descs[i].factor) * static_cast<double>(h_hi_max[i]));
      }
    }
  }
#endif
  return SUCCESS;
}

// Purpose:
//   Single-grid finalizer converting accumulated Moray photon-segment sums into
//   cell-averaged photo-ionization, photo-heating, dissociation, and optional
//   ray-traced FUV photoelectric heating rates. Delegates to
//   FinalizeRadiationFieldsBatch when GPU offload is enabled.
//
// Physics & Discretization:
//   Shares finalize_rt_cell and finalize_fuv_pe_cell with the batched GPU path
//   so H/He/H2/H-/H2+ normalizations (d_factor = (DensityUnits/m_H)*CellVolume,
//   with 0.25 for HeI/HeII) and unshielded HM2012 FUV background additions match
//   identically across CPU and device executions.
//
// Algorithm Steps:
//   Step 1: Delegate to FinalizeRadiationFieldsBatch when GPU offload is active.
//   Step 2: Compute CellVolume, PhotonTime CGS units, and FUV parameters.
//   Step 3: Resolve species indices and divide accumulated RT rate fields.
//   Step 4: Combine ray-traced FUV with HM2012 background and update PE heating.
//
// Residency & Invariants:
//   No-op on non-owning ranks (MyProcessorNumber != ProcessorNumber). Rescales
//   MaximumkphIfront using the same d_factor * HI denominator as cell rates and
//   calls MarkRTFieldsDirty whenever FUVRate or PeHeatingRate is modified.
int grid::FinalizeRadiationFields(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

#ifdef TRANSFER
  // Step 1: Route GPU-active calls through the batched path to keep residency
  // tracking and kernel execution unified across single- and multi-grid calls.
  if (enzo::target::gpu_active()) {
    grid *self = this;
    return grid::FinalizeRadiationFieldsBatch(&self, 1);
  }

  // Step 2: Compute code CellVolume and PhotonTime unit conversions.
  int i, j, k, dim;
  Real CellVolume = 1;

  for (dim = 0; dim < GridRank; dim++)
    CellVolume *= CellWidth[dim][0];

  /* Get units. */

  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  const RTFinalizeFUVParams fuv_prm = build_fuv_finalize_params(
      DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits);
  const bool rad_present = (this->RadiationPresent() == TRUE);

  // Step 3: Resolve baryon species indices; clear molecular slots when
  // MultiSpecies <= 1 so finalize_fuv_pe_cell skips absent chemistry fields.
  int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1, HMNum = -1,
      H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
  if (MultiSpecies >= 1 || rad_present) {
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
    if (MultiSpecies <= 1) {
      HMNum = H2INum = H2IINum = -1;
    }
  }

  if (rad_present) {
    int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
    IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                    kphHMNum, kdissH2IINum);

    // Pre-hoist species pointers and feature flags outside the 3D sweep so
    // finalize_rt_cell normalizes every accumulated RT rate cleanly in place.
    Real DensityConversion = DensityUnits / mh;
    Real factor = DensityConversion * CellVolume;

    const double d_factor = static_cast<double>(factor);
    const bool do_he = (RadiativeTransferHydrogenOnly == FALSE);
    const bool do_ms2 = (MultiSpecies > 1 && !RadiativeTransferFLD);
    const bool do_kdiss = (do_ms2 && !RadiativeTransferUseH2Shielding);
    const bool do_kph_hm = (do_ms2 && kphHMNum >= 0 && HMNum >= 0);
    const bool do_kdiss_h2ii = (do_ms2 && kdissH2IINum >= 0 && H2IINum >= 0);
    const Real *hi_p = BaryonField[HINum];
    Real *kphHI_p = BaryonField[kphHINum];
    Real *gamma_p = BaryonField[gammaNum];
    const Real *hei_p = do_he ? BaryonField[HeINum] : nullptr;
    Real *kphHeI_p = do_he ? BaryonField[kphHeINum] : nullptr;
    const Real *heii_p = do_he ? BaryonField[HeIINum] : nullptr;
    Real *kphHeII_p = do_he ? BaryonField[kphHeIINum] : nullptr;
    const Real *h2i_p = do_kdiss ? BaryonField[H2INum] : nullptr;
    Real *kdissH2I_p = do_kdiss ? BaryonField[kdissH2INum] : nullptr;
    const Real *hm_p = do_kph_hm ? BaryonField[HMNum] : nullptr;
    Real *kphHM_p = do_kph_hm ? BaryonField[kphHMNum] : nullptr;
    const Real *h2ii_p = do_kdiss_h2ii ? BaryonField[H2IINum] : nullptr;
    Real *kdissH2II_p = do_kdiss_h2ii ? BaryonField[kdissH2IINum] : nullptr;

    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        std::size_t index =
            enzo::geo::grid_offset_3d(GridStartIndex[0], j, k, GridDimension[0], GridDimension[1]);
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
          finalize_rt_cell(index, d_factor, do_he, do_ms2, do_kdiss, hi_p, kphHI_p, gamma_p, hei_p,
                           kphHeI_p, heii_p, kphHeII_p, h2i_p, kdissH2I_p, hm_p, kphHM_p, h2ii_p,
                           kdissH2II_p);
        }  // ENDFOR i
      }  // ENDFOR j
    }  // ENDFOR k

    // Rescale tracked I-front peak ionization rate to match cell units.
    if (this->IndexOfMaximumkph >= 0)
      this->MaximumkphIfront =
          safe_rt_div(this->MaximumkphIfront,
                      d_factor * static_cast<double>(BaryonField[HINum][IndexOfMaximumkph]));
  }

  // Step 4: Add isotropic HM2012 FUV background to FUVRate and evaluate
  // PeHeatingRate when ray-traced FUV heating fields exist on this grid.
  if (fuv_prm.active) {
    const int f_fuv = FindField(FUVRate, FieldType, NumberOfBaryonFields);
    const int f_pe = FindField(PeHeatingRate, FieldType, NumberOfBaryonFields);
    if (f_fuv >= 0 || f_pe >= 0) {
      this->MarkRTFieldsDirty();
      auto hptr = [&](int f) -> Real * { return (f >= 0) ? BaryonField[f] : nullptr; };
      const int f_dens = FindField(Density, FieldType, NumberOfBaryonFields);
      int f_te = FindField(TotalEnergy, FieldType, NumberOfBaryonFields);
      if (fuv_prm.pe_ctx.is_zeus && f_te < 0) {
        f_te = FindField(InternalEnergy, FieldType, NumberOfBaryonFields);
      }
      const int f_ge = fuv_prm.pe_ctx.dual_energy
                           ? FindField(InternalEnergy, FieldType, NumberOfBaryonFields)
                           : -1;
      const int f_vx = FindField(Velocity1, FieldType, NumberOfBaryonFields);
      const int f_vy = FindField(Velocity2, FieldType, NumberOfBaryonFields);
      const int f_vz = FindField(Velocity3, FieldType, NumberOfBaryonFields);
      const int f_bx =
          fuv_prm.pe_ctx.is_mhd ? FindField(Bfield1, FieldType, NumberOfBaryonFields) : -1;
      const int f_by =
          fuv_prm.pe_ctx.is_mhd ? FindField(Bfield2, FieldType, NumberOfBaryonFields) : -1;
      const int f_bz =
          fuv_prm.pe_ctx.is_mhd ? FindField(Bfield3, FieldType, NumberOfBaryonFields) : -1;
      const int f_metal = FindField(Metallicity, FieldType, NumberOfBaryonFields);
      const int f_snc = FindField(SNColour, FieldType, NumberOfBaryonFields);
      int f_dust[6] = {-1, -1, -1, -1, -1, -1};
      if (fuv_prm.pe_ctx.use_live_dust != 0) {
        for (int di = 0; di < 6; ++di) {
          f_dust[di] = FindField(static_cast<field_type>(CoupledDustBase + di), FieldType,
                                 NumberOfBaryonFields);
        }
      }

      // Sweep active cells to combine ray-traced FUV flux with HM2012 background.
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          std::size_t index = enzo::geo::grid_offset_3d(GridStartIndex[0], j, k, GridDimension[0],
                                                        GridDimension[1]);
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
            finalize_fuv_pe_cell(index, fuv_prm, rad_present, hptr(f_dens), hptr(f_te), hptr(f_ge),
                                 hptr(f_vx), hptr(f_vy), hptr(f_vz), hptr(f_bx), hptr(f_by),
                                 hptr(f_bz), hptr(HINum), hptr(HIINum), hptr(HeINum), hptr(HeIINum),
                                 hptr(HeIIINum), hptr(HMNum), hptr(H2INum), hptr(H2IINum),
                                 hptr(DeNum), hptr(f_metal), hptr(f_snc), hptr(f_fuv), hptr(f_pe),
                                 hptr(f_dust[0]), hptr(f_dust[1]), hptr(f_dust[2]), hptr(f_dust[3]),
                                 hptr(f_dust[4]), hptr(f_dust[5]));
          }
        }
      }
    }
  }

#endif /* TRANSFER */

  return SUCCESS;
}

#ifdef TRANSFER
// Counts cells across the full allocated grid (including ghost zones) where
// kphHI exceeds 1.0 in code rate units (1 / TimeUnits). Returns 0 on non-owning
// ranks, when neither HasRadiation nor RTFieldsDirty is set, or if RT fields
// cannot be identified. Runs a capped grid-stride reduction on GPU or OpenMP.
int grid::CountRadiationCells(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  if (!HasRadiation && !RTFieldsDirty)
    return 0;

  int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
      kdissH2IINum = 0;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // GPU/OpenMP grid-stride reduction caps active workers at 8192 (32 teams x
  // 256 threads) to keep reduction overhead bounded on large grids.
  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *const d_kph =
        this->GetDeviceBaryonSlab() + static_cast<std::int64_t>(kphHINum) *
                                          static_cast<std::int64_t>(this->GetBaryonFieldStride());
    const std::int32_t sz = static_cast<std::int32_t>(size);
    constexpr std::int32_t kMaxWorkers = 8192;
    const std::int32_t workers = (sz < kMaxWorkers) ? sz : kMaxWorkers;
    std::int32_t ncells = 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256) \
    is_device_ptr(d_kph) reduction(+ : ncells)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : ncells)
#endif
    for (std::int32_t w = 0; w < workers; w++) {
      std::int32_t loc = 0;
      for (std::int32_t idx = w; idx < sz; idx += workers) {
        if (d_kph[idx] > Real(1.0))
          loc++;
      }
      ncells += loc;
    }
    return static_cast<int>(ncells);
  }

  int ncells = 0;
  for (int i = 0; i < size; i++)
    if (BaryonField[kphHINum][i] > 1)
      ncells++;

  return ncells;
}

// Top-down level-by-level GPU scan to identify the deepest level containing any cell
// with kphHI > 1. Checking from finest to coarsest exits immediately on the first active
// level (e.g. ~5 grids on L12 instead of scanning all 37k grids across L0-L12).
int FindMaxRadiationLevelDevice(LevelHierarchyEntry *LevelArray[]) {
  if (!enzo::target::gpu_active() || LevelArray == nullptr) {
    return -1;
  }
  struct RadCountDesc {
    const Real *d_kph = nullptr;
    int size = 0;
  };
  thread_local std::vector<RadCountDesc> h_rdescs;
  thread_local std::vector<std::int32_t> h_rtoffs;
  int kphHINum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, gammaNum = 0;
  int kphHMNum = 0, kdissH2IINum = 0;

  for (int l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; --l) {
    if (LevelArray[l] == nullptr) {
      continue;
    }
    h_rdescs.clear();
    h_rtoffs.clear();
    h_rtoffs.push_back(0);
    for (LevelHierarchyEntry *Temp = LevelArray[l]; Temp != nullptr;
         Temp = Temp->NextGridThisLevel) {
      grid *g = Temp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          !(g->RadiationPresent() || g->ReturnRTFieldsDirty())) {
        continue;
      }
      if (g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                             kphHMNum, kdissH2IINum) == FAIL ||
          kphHINum < 0) {
        continue;
      }
      const int sz = g->GetGridSize();
      if (sz <= 0) {
        continue;
      }
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *d_slab = g->GetDeviceBaryonSlab();
      if (d_slab == nullptr) {
        continue;
      }
      const Real *d_kph = d_slab + static_cast<std::int64_t>(kphHINum) *
                                       static_cast<std::int64_t>(g->GetBaryonFieldStride());
      h_rdescs.push_back(RadCountDesc{d_kph, sz});
      enzo::batch::append_tile_offset(h_rtoffs, sz, 256);
    }
    if (h_rdescs.empty() || h_rtoffs.back() <= 0) {
      continue;
    }

    enzo::staging::StagingPack pack;
    const auto s_descs = pack.reserve(h_rdescs);
    const auto s_toffs = pack.reserve(h_rtoffs);
    const auto s_hit = pack.reserve<std::int32_t>(1);
    pack.allocate();
    pack.copy_in(s_descs, h_rdescs);
    pack.copy_in(s_toffs, h_rtoffs);
    pack.zero_in(s_hit);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    const auto *d_descs = pack.device_ptr(s_descs);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    auto *d_hit = pack.device_ptr(s_hit);
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, h_rdescs.size(), h_rtoffs.back(),
        [d_descs, d_hit](std::int32_t gidx, std::int32_t cidx) noexcept {
          const RadCountDesc gd = d_descs[gidx];
          if (cidx >= 0 && cidx < gd.size && gd.d_kph[cidx] > Real(1.0) && d_hit[0] == 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_hit[0] = 1;
          }
        });

    const std::int32_t hit = pack.download_scalar(s_hit, 0, enzo::target::FieldGroupIndex::kCount);
    if (hit != 0) {
      return l;
    }
  }
  return -1;
}
#endif /* TRANSFER */
