/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU TWO-SIZE GAS-COUPLED ISM DUST SOLVER
/
/  PURPOSE:
/    Pure-value, target-offloadable single-source C++ implementation of
/    the COLIBRE / Hirashita two-size ISM dust evolution model (ported
/    from Pasta's coupled_dust.hpp and extended for Enzo 4.0):
/      - 6 advected dust mass-density fields across 3 compositions
/        (Carbonaceous, Forsterite Mg2SiO4, Fayalite Fe2SiO4) and
/        2 grain sizes (small a_S = 0.01 um, large a_L = 0.10 um).
/      - Cold-cloud accretion with subgrid clumping C(n_H), Tsai &
/        Mathews (1995) hot-gas thermal sputtering, warm/diffuse
/        shattering (L -> S), and cold-dense coagulation (S -> L).
/      - Exact elemental conservation of C, O, Mg, Si, Fe (explicit
/        Si_Density by default, with automatic implicit-Si fallback
/        if Si_Density is absent on legacy restarts).
/      - Live-dust grain surface H2 formation (Cazaux & Tielens 2002 /
/        Draine 2011) and Bakes & Tielens (1994) photoelectric heating.
/      - Shared stoichiometric depletion / stellar condensation helper.
/
************************************************************************/

#ifndef ENZO_COOLING_COUPLED_DUST_H_
#define ENZO_COOLING_COUPLED_DUST_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#include <cstdio>
#endif

#include "EnzoPhysConstants.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "typedefs.h"
#endif

class grid;

namespace enzo {
namespace init {
class FieldSchema;
}  // namespace init

namespace chem {
struct ChemicalRegistryConfig;
}  // namespace chem

namespace dust {

ENZO_BEGIN_DECLARE_TARGET

// 6 Coupled Dust Species in Two-Size Approximation (COLIBRE / Trayford+25):
//   0: Carbonaceous Small (a_S = 0.01 um)
//   1: Carbonaceous Large (a_L = 0.10 um)
//   2: Forsterite Mg-Silicate (Mg2SiO4) Small (a_S = 0.01 um)
//   3: Forsterite Mg-Silicate (Mg2SiO4) Large (a_L = 0.10 um)
//   4: Fayalite Fe-Silicate (Fe2SiO4) Small (a_S = 0.01 um)
//   5: Fayalite Fe-Silicate (Fe2SiO4) Large (a_L = 0.10 um)
inline constexpr int kNumCoupledDustSpecies = 6;
#if !defined(ENZO_GPU_GRAPH_DEVICE)
static_assert(kNumCoupledDustSpecies == enzo::chem::kNumCoupledDustSpecies,
              "kNumCoupledDustSpecies must match enzo::chem::kNumCoupledDustSpecies.");
#endif
inline constexpr int kNumChemicalTypes = 3;
inline constexpr int kNumSizeBins = 2;

// ============================================================================
// Hard-Coded Physical Constants of the Two-Size Gas-Coupled ISM Dust Model
// ============================================================================
// All constants are declared inside ENZO_BEGIN_DECLARE_TARGET so host and GPU
// device kernels reference them with zero -Wopenmp-target warnings.

// --- Grain material bulk densities (g cm^-3; Weingartner & Draine 2001) ---
inline constexpr Real kRhoGrainCarbon = static_cast<Real>(2.24);
inline constexpr Real kRhoGrainMgSil = static_cast<Real>(3.27);
inline constexpr Real kRhoGrainFeSil = static_cast<Real>(4.39);

// --- Stoichiometric element mass fractions in Mg2SiO4 and Fe2SiO4 ---
inline constexpr Real kMgInMgSil = static_cast<Real>(0.345);
inline constexpr Real kOInMgSil = static_cast<Real>(0.455);
inline constexpr Real kSiInMgSil = static_cast<Real>(0.200);
inline constexpr Real kFeInFeSil = static_cast<Real>(0.548);
inline constexpr Real kOInFeSil = static_cast<Real>(0.314);
inline constexpr Real kSiInFeSil = static_cast<Real>(0.138);

// --- Solar reference mass fractions (Asplund et al. 2009, Z_solar = 0.0134) ---
#if defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4)
inline constexpr float kDustZSolarRef = 0.0134f;
#else
inline constexpr double kDustZSolarRef = 0.0134;
#endif
inline constexpr Real kXCSolarRef = static_cast<Real>(0.176 * kDustZSolarRef);
inline constexpr Real kXMgSilSolarRef = static_cast<Real>(0.053 * kDustZSolarRef / 0.345);
inline constexpr Real kXFeSilSolarRef = static_cast<Real>(0.096 * kDustZSolarRef / 0.548);

// --- Gas-phase metal accretion / grain growth (Hirashita & Voshchinnikov 2013; COLIBRE) ---
inline constexpr Real kTauGrowthCarbonS = static_cast<Real>(180.0 * enzo::phys::Myr_s);
inline constexpr Real kTauGrowthSilS = static_cast<Real>(99.3 * enzo::phys::Myr_s);
inline constexpr Real kTGrowthMax = static_cast<Real>(100.0);
inline constexpr Real kNGrowthMin = static_cast<Real>(10.0);

// --- Thermal sputtering in hot gas (Tsai & Mathews 1995) ---
inline constexpr Real kTauSputS = static_cast<Real>(0.85 * enzo::phys::Myr_s);
inline constexpr Real kTSput0 = static_cast<Real>(2.0e6);
inline constexpr Real kTSputMin = static_cast<Real>(1.0e5);

// --- Grain-grain shattering & coagulation (Aoyama et al. 2017; Granato+21) ---
inline constexpr Real kTauShatS = static_cast<Real>(54.1 * enzo::phys::Myr_s);
inline constexpr Real kTauCoagS = static_cast<Real>(27.1 * enzo::phys::Myr_s);
inline constexpr Real kVCoagKms = static_cast<Real>(0.20);

// --- Subgrid molecular-cloud clumping factor C(n_H) (COLIBRE Section 3.8) ---
inline constexpr Real kCMax = static_cast<Real>(100.0);
inline constexpr Real kNClumpMin = static_cast<Real>(0.10);
inline constexpr Real kNClumpMax = static_cast<Real>(100.0);

// --- FUV absorption efficiency Q_abs,FUV for live two-size dust attenuation ---
#if defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4)
inline constexpr float kQAbsFUV = 1.0f;
#else
inline constexpr double kQAbsFUV = 1.0;
#endif

// --- Safe exponential bound preventing FP32/FP64 overflow ---
inline constexpr Real kMaxDustExpArg = static_cast<Real>(69.0);

static_assert(kRhoGrainCarbon > static_cast<Real>(0.0) && kRhoGrainMgSil > static_cast<Real>(0.0) &&
                  kRhoGrainFeSil > static_cast<Real>(0.0),
              "CoupledDust grain material densities must be positive.");
static_assert(kTauGrowthCarbonS > static_cast<Real>(0.0) &&
                  kTauGrowthSilS > static_cast<Real>(0.0) && kTauSputS > static_cast<Real>(0.0) &&
                  kTauShatS > static_cast<Real>(0.0) && kTauCoagS > static_cast<Real>(0.0) &&
                  kVCoagKms > static_cast<Real>(0.0),
              "CoupledDust kinetic timescales and velocities must be positive.");
static_assert(kNClumpMin > static_cast<Real>(0.0) && kNClumpMax > kNClumpMin &&
                  kCMax >= static_cast<Real>(1.0),
              "CoupledDust subgrid clumping bounds must satisfy 0 < kNClumpMin < kNClumpMax "
              "and kCMax >= 1.");

ENZO_HD inline Real SafeExpDust(Real x) noexcept {
  if (x > kMaxDustExpArg) {
    return enzo::exp(kMaxDustExpArg);
  }
  if (x < -kMaxDustExpArg) {
    return static_cast<Real>(0.0);
  }
  return enzo::exp(x);
}

// Runtime user-configurable parameters (pure POD for direct device copy).
struct CoupledDustParams {
  int enabled = 0;

  // Representative two-size grain radii in cm (0.01 um = 1e-6 cm, 0.10 um = 1e-5 cm)
  Real a_small = static_cast<Real>(1.0e-6);
  Real a_large = static_cast<Real>(1.0e-5);

  // Gas-grain accretion sticking probability S in (0, 1]
  Real sticking_prob = static_cast<Real>(0.30);

  // Microphysical process switches
  int enable_accretion = 1;
  int enable_sputtering = 1;
  int enable_shattering = 1;
  int enable_coagulation = 1;
  int enable_clumping = 1;

  // Thermo-chemical coupling switches
  int couple_depletion = 1;
  int couple_h2 = 1;
  int couple_pe_heat = 1;

  // Fallback Habing FUV flux G_0 when FUVRate field is absent (< 0 uses HM2012 background)
  Real habing_g0 = static_cast<Real>(1.0);

  // Optional initial stoichiometric lockup of seeded metals (0 = start dust-free)
  Real initial_depletion = static_cast<Real>(0.0);
  Real initial_small_fraction = static_cast<Real>(0.50);

  // Stellar dust condensation (AGB winds, CCSN, Pop III SN/PISN)
  int stellar_condensation = 1;
  Real agb_cond_carbon = static_cast<Real>(0.20);
  Real agb_cond_silicate = static_cast<Real>(0.20);
  Real sn_cond_carbon = static_cast<Real>(0.10);
  Real sn_cond_silicate = static_cast<Real>(0.10);
  Real stellar_small_fraction = static_cast<Real>(0.0);
};

// Precomputed grid-uniform clumping slope and grain surface-area reciprocals
// evaluated once on the host per step to avoid per-cell log/divisions on device.
struct CoupledDustDerived {
  Real inv_n_clump_min = static_cast<Real>(1.0) / kNClumpMin;
  Real clump_slope = static_cast<Real>(0.0);
  int clump_valid = 0;
  int couple_depletion = 1;
  int couple_h2 = 1;
  int couple_pe_heat = 1;

  // 3 / (4 * rho_grain * a_bin) in cm^2 / g
  Real area_c_s = static_cast<Real>(0.0);
  Real area_c_l = static_cast<Real>(0.0);
  Real area_mg_s = static_cast<Real>(0.0);
  Real area_mg_l = static_cast<Real>(0.0);
  Real area_fe_s = static_cast<Real>(0.0);
  Real area_fe_l = static_cast<Real>(0.0);
};

ENZO_HD inline CoupledDustDerived MakeCoupledDustDerived(const CoupledDustParams &params) noexcept {
  CoupledDustDerived d{};
  d.couple_depletion = params.couple_depletion;
  d.couple_h2 = params.couple_h2;
  d.couple_pe_heat = params.couple_pe_heat;
  if (params.enable_clumping != 0) {
    const Real log_span = enzo::log(kNClumpMax / kNClumpMin);
    if (log_span > static_cast<Real>(0.0)) {
      d.inv_n_clump_min = static_cast<Real>(1.0) / kNClumpMin;
      d.clump_slope = enzo::log(kCMax) / log_span;
      d.clump_valid = 1;
    }
  }

  constexpr Real kThreeQuarters = static_cast<Real>(0.75);
  constexpr Real kAreaFactorC = kThreeQuarters / kRhoGrainCarbon;
  constexpr Real kAreaFactorMg = kThreeQuarters / kRhoGrainMgSil;
  constexpr Real kAreaFactorFe = kThreeQuarters / kRhoGrainFeSil;
  const Real inv_a_s = (params.a_small > static_cast<Real>(0.0))
                           ? (static_cast<Real>(1.0) / params.a_small)
                           : static_cast<Real>(0.0);
  const Real inv_a_l = (params.a_large > static_cast<Real>(0.0))
                           ? (static_cast<Real>(1.0) / params.a_large)
                           : static_cast<Real>(0.0);
  d.area_c_s = kAreaFactorC * inv_a_s;
  d.area_c_l = kAreaFactorC * inv_a_l;
  d.area_mg_s = kAreaFactorMg * inv_a_s;
  d.area_mg_l = kAreaFactorMg * inv_a_l;
  d.area_fe_s = kAreaFactorFe * inv_a_s;
  d.area_fe_l = kAreaFactorFe * inv_a_l;
  return d;
}

struct DustDiagnostics {
  Real n_d_sigma_d = static_cast<Real>(0.0);     // Total cross section per unit volume [cm^-1]
  Real d_to_g = static_cast<Real>(0.0);          // Total dust-to-gas mass ratio
  Real small_to_large = static_cast<Real>(0.0);  // Small-to-large grain mass ratio (S/L)
  Real z_gas = static_cast<Real>(0.0);           // Depleted gas-phase metallicity fraction
};

// Effective subgrid molecular-cloud clumping factor C(n_H).
ENZO_HD inline Real ClumpingFactor(Real n_H, const CoupledDustDerived &derived) noexcept {
  if (derived.clump_valid == 0 || !(n_H > kNClumpMin)) {
    return static_cast<Real>(1.0);
  }
  if (n_H >= kNClumpMax) {
    return kCMax;
  }
  return enzo::pow(n_H * derived.inv_n_clump_min, derived.clump_slope);
}

// Compute total grain cross-section per unit volume n_d * sigma_d [cm^-1], D/G, S/L, and
// depleted gas metallicity from the 6 dust densities in code units and dens_units_cgs [g cm^-3].
ENZO_HD inline DustDiagnostics ComputeDustDiagnostics(Real d_C_S, Real d_C_L, Real d_MgSil_S,
                                                      Real d_MgSil_L, Real d_FeSil_S,
                                                      Real d_FeSil_L, Real z_tot, Real rho_gas_code,
                                                      Real dens_units_cgs,
                                                      const CoupledDustDerived &derived) noexcept {
  DustDiagnostics diag{};
  if (!(rho_gas_code > static_cast<Real>(0.0))) {
    return diag;
  }

  const Real cs = enzo::max(static_cast<Real>(0.0), d_C_S);
  const Real cl = enzo::max(static_cast<Real>(0.0), d_C_L);
  const Real ms = enzo::max(static_cast<Real>(0.0), d_MgSil_S);
  const Real ml = enzo::max(static_cast<Real>(0.0), d_MgSil_L);
  const Real fs = enzo::max(static_cast<Real>(0.0), d_FeSil_S);
  const Real fl = enzo::max(static_cast<Real>(0.0), d_FeSil_L);

  const Real dust_tot = cs + cl + ms + ml + fs + fl;
  diag.d_to_g = dust_tot / rho_gas_code;

  const Real d_small = cs + ms + fs;
  const Real d_large = cl + ml + fl;
  diag.small_to_large =
      (d_large > static_cast<Real>(0.0)) ? (d_small / d_large) : static_cast<Real>(0.0);

  diag.z_gas = enzo::max(static_cast<Real>(0.0), z_tot - diag.d_to_g);

  // Cross-section n_d * sigma_d = sum_i [3 * rho_dust,i / (4 * a_i * rho_grain,i)] [cm^-1]
  const Real area_code = cs * derived.area_c_s + cl * derived.area_c_l + ms * derived.area_mg_s +
                         ml * derived.area_mg_l + fs * derived.area_fe_s + fl * derived.area_fe_l;
  diag.n_d_sigma_d = area_code * dens_units_cgs;
  return diag;
}

// Dust-catalyzed H2 surface formation rate R_H2 [cm^-3 s^-1] (Cazaux & Tielens 2002; Draine 2011).
// Pass n_HI_cgs = 1.0 to obtain R_H2 / n_HI [s^-1]; per-HI destruction rate is 2 * (R_H2 / n_HI).
ENZO_HD inline Real DustH2FormationRateCgs(Real T, Real n_HI_cgs, Real n_d_sigma_d) noexcept {
  if (!(n_d_sigma_d > static_cast<Real>(0.0)) || !(n_HI_cgs > static_cast<Real>(0.0)) ||
      !(T > static_cast<Real>(0.0))) {
    return static_cast<Real>(0.0);
  }
  // Precomputed sqrt(8 * k_B / (pi * m_H)) [cm s^-1 K^-1/2] (FP32-safe).
  constexpr Real kThermalSpeedHCoef = static_cast<Real>(1.4493334869464772e4);
  const Real v_th = kThermalSpeedHCoef * enzo::sqrt(T);
  const Real t100 = T * static_cast<Real>(0.01);
  const Real s_h = static_cast<Real>(1.0) /
                   (static_cast<Real>(1.0) + static_cast<Real>(0.4) * enzo::sqrt(t100) +
                    static_cast<Real>(0.2) * t100 + static_cast<Real>(0.08) * t100 * t100);
  Real eta_h2 = static_cast<Real>(1.0);
  if (T > static_cast<Real>(300.0)) {
    const Real arg = (T - static_cast<Real>(500.0)) * static_cast<Real>(0.01);
    eta_h2 = static_cast<Real>(1.0) / (static_cast<Real>(1.0) + SafeExpDust(arg));
  }
  return static_cast<Real>(0.5) * n_HI_cgs * v_th * n_d_sigma_d * s_h * eta_h2;
}

// Photoelectric heating from dust grains Gamma_PE [erg cm^-3 s^-1] (Bakes & Tielens 1994).
ENZO_HD inline Real DustPhotoelectricHeatingCgs(Real T, Real n_H_cgs, Real n_e_cgs,
                                                Real n_d_sigma_d, Real g0_habing) noexcept {
  if (!(n_d_sigma_d > static_cast<Real>(0.0)) || !(n_H_cgs > static_cast<Real>(0.0)) ||
      !(g0_habing > static_cast<Real>(0.0))) {
    return static_cast<Real>(0.0);
  }
  const Real clamped_T = enzo::max(T, static_cast<Real>(1.0));
  const Real psi =
      g0_habing * enzo::sqrt(clamped_T) / enzo::max(n_e_cgs, static_cast<Real>(1.0e-10));
  const Real psi_term1 =
      static_cast<Real>(1.0) + static_cast<Real>(4.0e-3) * enzo::pow(psi, static_cast<Real>(0.73));
  const Real psi_term2 = static_cast<Real>(1.0) + static_cast<Real>(2.0e-4) * psi;
  const Real t_rec = enzo::min(clamped_T, static_cast<Real>(2.0e4));
  const Real eps_pe = enzo::min(
      static_cast<Real>(1.0),
      (static_cast<Real>(0.049) / psi_term1) +
          (static_cast<Real>(0.037) *
           enzo::pow(t_rec * static_cast<Real>(1.0e-4), static_cast<Real>(0.7)) / psi_term2));
  // 1.3e-24 * n_H * (n_d_sigma_d / (1.0e-21 * n_H)) == 1.3e-3 * n_d_sigma_d
  return static_cast<Real>(1.3e-3) * eps_pe * g0_habing * n_d_sigma_d;
}

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Single-source stoichiometric condensation/depletion helper shared by initial dust lockup
// and AGB/SN stellar dust condensation. Computes exact carbon, Mg2SiO4, and Fe2SiO4 dust
// masses from available (C, O, Mg, Si, Fe) budgets with proportional shared-O / shared-Si
// partitioning and FMA-safe reservoir subtraction.
struct StoichiometricCondensationResult {
  double d_C = 0.0;
  double d_MgSil = 0.0;
  double d_FeSil = 0.0;
  double consumed_C = 0.0;
  double consumed_O = 0.0;
  double consumed_Mg = 0.0;
  double consumed_Si = 0.0;
  double consumed_Fe = 0.0;
};

inline StoichiometricCondensationResult ComputeStoichiometricCondensation(
    double avail_C, double avail_O, double avail_Mg, double avail_Si, double avail_Fe,
    double frac_C, double frac_Sil) noexcept {
  StoichiometricCondensationResult res{};
  const double c0 = (avail_C > 0.0) ? avail_C : 0.0;
  const double o0 = (avail_O > 0.0) ? avail_O : 0.0;
  const double mg0 = (avail_Mg > 0.0) ? avail_Mg : 0.0;
  const double si0 = (avail_Si > 0.0) ? avail_Si : 0.0;
  const double fe0 = (avail_Fe > 0.0) ? avail_Fe : 0.0;
  const double fc = (frac_C > 1.0) ? 1.0 : ((frac_C > 0.0) ? frac_C : 0.0);
  const double fs = (frac_Sil > 1.0) ? 1.0 : ((frac_Sil > 0.0) ? frac_Sil : 0.0);

  constexpr double kMg = static_cast<double>(kMgInMgSil);
  constexpr double kOMg = static_cast<double>(kOInMgSil);
  constexpr double kSiMg = static_cast<double>(kSiInMgSil);
  constexpr double kFe = static_cast<double>(kFeInFeSil);
  constexpr double kOFe = static_cast<double>(kOInFeSil);
  constexpr double kSiFe = static_cast<double>(kSiInFeSil);
  constexpr double kOneMinusEps = 1.0 - 4.0 * 2.2204460492503131e-16;

  res.d_C = fc * c0;
  res.consumed_C = res.d_C;

  if (fs > 0.0 && o0 > 0.0 && si0 > 0.0) {
    const double max_mg_o = enzo::min(mg0 / kMg, o0 / kOMg);
    const double des_mg = fs * enzo::min(max_mg_o, si0 / kSiMg);

    const double max_fe_o = enzo::min(fe0 / kFe, o0 / kOFe);
    const double des_fe = fs * enzo::min(max_fe_o, si0 / kSiFe);

    const double o_dem = kOMg * des_mg + kOFe * des_fe;
    const double si_dem = kSiMg * des_mg + kSiFe * des_fe;
    const double o_scale = (o_dem > o0 && o_dem > 0.0) ? (o0 / o_dem) : 1.0;
    const double si_scale = (si_dem > si0 && si_dem > 0.0) ? (si0 / si_dem) : 1.0;
    const double scale = enzo::min(o_scale, si_scale);

    double d_mg = des_mg * scale;
    double d_fe = des_fe * scale;
    if (d_mg * kMg > mg0) {
      d_mg *= kOneMinusEps;
    }
    if (d_fe * kFe > fe0) {
      d_fe *= kOneMinusEps;
    }
    if (d_mg * kOMg + d_fe * kOFe > o0 || d_mg * kSiMg + d_fe * kSiFe > si0) {
      d_mg *= kOneMinusEps;
      d_fe *= kOneMinusEps;
    }
    if (d_mg < 0.0) {
      d_mg = 0.0;
    }
    if (d_fe < 0.0) {
      d_fe = 0.0;
    }
    res.d_MgSil = d_mg;
    res.d_FeSil = d_fe;
    res.consumed_Mg = enzo::min(mg0, d_mg * kMg);
    res.consumed_Fe = enzo::min(fe0, d_fe * kFe);
    res.consumed_O = enzo::min(o0, d_mg * kOMg + d_fe * kOFe);
    res.consumed_Si = enzo::min(si0, d_mg * kSiMg + d_fe * kSiFe);
  }
  return res;
}
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

// Purpose:
//   Advances a single cell's six coupled two-size ISM dust mass densities (small and large
//   carbonaceous grains, forsterite Mg2SiO4, and fayalite Fe2SiO4; code density units) and
//   gas-phase elemental reservoirs (rho_C, rho_O, rho_Mg, optional rho_Si, rho_Fe; code density
//   units) over physical time step dt_phys [s] at proper hydrogen density n_H [cm^-3] and gas
//   temperature T [K]. Invoked twice per chemistry step (half-step Dust -> RateCool -> Dust).
//
// Governing Physics & Literature References:
//   Implements the two-size grain-size-distribution approximation of Hirashita (2015) and
//   Asano et al. (2013) with subgrid lognormal density clumping (Zhukovska et al. 2016):
//   (1) Cold-gas metal accretion (T <= 300 K, n_H_eff >= 10 cm^-3) with timescale
//       tau_acc ~ a / (n_H_eff * sqrt(T) * S * X_i) and shared O/Si bottleneck partitioning.
//   (2) Hot-gas thermal sputtering (T >= 1e5 K; Tsai & Mathews 1995):
//       tau_sp ~ (a / n_H) * (1 + (2e6 K / T)^2.5), applied via analytic exponential decay.
//   (3) Grain-grain shattering (L -> S in warm/diffuse gas) and coagulation (S -> L in cold
//       dense gas), mutually exclusive by (T, n_H_eff) regime with exact exponential transfers.
//
// Algorithm Steps:
//   Step 1: Accretion growth of C, Mg2SiO4, and Fe2SiO4 with proportional shared-O/Si scaling
//           and FMA-safe deduction from gas-phase element reservoirs.
//   Step 2: Thermal sputtering returning decayed small/large grain mass stoichiometrically to
//           gas-phase C, O, Mg, (Si), and Fe.
//   Step 3: Shattering transferring mass from large to small grains in warm/diffuse gas.
//   Step 4: Coagulation transferring mass from small to large grains in cold dense gas.
//
// Residency & Conservation Invariants:
//   Device/host callable inside ENZO_BEGIN_DECLARE_TARGET; register-only (zero heap/local
//   buffers). Conserves total (gas + dust) mass of C, O, Mg, Fe, and (when explicit_si is true,
//   else bounded by rho_Si_implicit) Si to machine precision while keeping all densities >= 0.
ENZO_HD inline void StepCell(Real rho_code, Real n_H, Real T, Real dt_phys,
                             const CoupledDustParams &params, const CoupledDustDerived &derived,
                             Real &d_C_S, Real &d_C_L, Real &d_MgSil_S, Real &d_MgSil_L,
                             Real &d_FeSil_S, Real &d_FeSil_L, Real &rho_C, Real &rho_O,
                             Real &rho_Mg, Real &rho_Si, Real &rho_Fe, bool explicit_si,
                             Real rho_Si_implicit = Real(0.0)) noexcept {
  if (!(rho_code > static_cast<Real>(0.0)) || !(dt_phys > static_cast<Real>(0.0))) {
    return;
  }

  constexpr Real kOneMinusEps =
      static_cast<Real>(1.0) - static_cast<Real>(4.0) * enzo::real_epsilon;

  const Real safe_n_H = enzo::max(static_cast<Real>(1.0e-20), n_H);
  const Real safe_T = enzo::max(static_cast<Real>(1.0), T);
  const Real clump = ClumpingFactor(safe_n_H, derived);
  const Real n_H_eff = safe_n_H * clump;

  // Step 1: Accretion growth (cold dense gas).
  if (params.enable_accretion != 0 && safe_T <= kTGrowthMax && n_H_eff >= kNGrowthMin) {
    const Real t_fact = enzo::sqrt(static_cast<Real>(10.0) / safe_T);
    const Real n_fact = static_cast<Real>(10.0) / n_H_eff;
    const Real s_prob =
        static_cast<Real>(0.30) / enzo::max(static_cast<Real>(1.0e-30), params.sticking_prob);

    // 1a. Carbonaceous dust accretion (bottleneck: gas Carbon)
    const Real X_C_gas = enzo::max(static_cast<Real>(0.0), rho_C / rho_code);
    if (X_C_gas > static_cast<Real>(1.0e-15)) {
      const Real tau_C_base =
          kTauGrowthCarbonS * n_fact * t_fact * s_prob * (kXCSolarRef / X_C_gas);
      const Real tau_C_S = enzo::max(static_cast<Real>(1.0e3),
                                     tau_C_base * (params.a_small * static_cast<Real>(1.0e5)));
      const Real tau_C_L = enzo::max(static_cast<Real>(1.0e3),
                                     tau_C_base * (params.a_large * static_cast<Real>(1.0e5)));

      const Real rate_C_S = d_C_S / tau_C_S;
      const Real rate_C_L = d_C_L / tau_C_L;
      const Real desired_C_acc = (rate_C_S + rate_C_L) * dt_phys;
      const Real actual_C_acc = enzo::min(rho_C, desired_C_acc);
      if (desired_C_acc > static_cast<Real>(0.0) && actual_C_acc > static_cast<Real>(0.0)) {
        const Real f_S = rate_C_S / (rate_C_S + rate_C_L);
        const Real acc_S = actual_C_acc * f_S;
        const Real acc_L = actual_C_acc - acc_S;
        d_C_S += acc_S;
        d_C_L += acc_L;
        rho_C = (actual_C_acc >= rho_C) ? static_cast<Real>(0.0) : (rho_C - actual_C_acc);
      }
    }

    // 1b & 1c. Coupled Mg-Silicate (Mg2SiO4) and Fe-Silicate (Fe2SiO4) accretion:
    // evaluate both channels from start-of-step gas O and Si reservoirs and partition
    // proportionally when combined demand exceeds supply.
    const Real X_O_gas = enzo::max(static_cast<Real>(0.0), rho_O / rho_code);
    const Real X_Mg_gas = enzo::max(static_cast<Real>(0.0), rho_Mg / rho_code);
    const Real X_Fe_gas = enzo::max(static_cast<Real>(0.0), rho_Fe / rho_code);
    const Real safe_Si_avail =
        enzo::max(static_cast<Real>(0.0), explicit_si ? rho_Si : rho_Si_implicit);

    Real des_Mg_acc = static_cast<Real>(0.0);
    Real f_Mg_S = static_cast<Real>(0.0);
    const Real X_Mg_o = enzo::min(X_Mg_gas / kMgInMgSil, X_O_gas / kOInMgSil);
    const Real X_Sil_Mg = (safe_Si_avail < X_Mg_o * rho_code * kSiInMgSil)
                              ? (safe_Si_avail / (rho_code * kSiInMgSil))
                              : X_Mg_o;
    if (X_Sil_Mg > static_cast<Real>(1.0e-15)) {
      const Real tau_Mg_base =
          kTauGrowthSilS * n_fact * t_fact * s_prob * (kXMgSilSolarRef / X_Sil_Mg);
      const Real tau_Mg_S = enzo::max(static_cast<Real>(1.0e3),
                                      tau_Mg_base * (params.a_small * static_cast<Real>(1.0e5)));
      const Real tau_Mg_L = enzo::max(static_cast<Real>(1.0e3),
                                      tau_Mg_base * (params.a_large * static_cast<Real>(1.0e5)));

      const Real rate_Mg_S = d_MgSil_S / tau_Mg_S;
      const Real rate_Mg_L = d_MgSil_L / tau_Mg_L;
      const Real raw_Mg_acc = (rate_Mg_S + rate_Mg_L) * dt_phys;
      const Real max_Mg_o =
          enzo::max(static_cast<Real>(0.0), enzo::min(rho_Mg / kMgInMgSil, rho_O / kOInMgSil));
      const Real max_Mg_alone =
          (safe_Si_avail < max_Mg_o * kSiInMgSil) ? (safe_Si_avail / kSiInMgSil) : max_Mg_o;
      des_Mg_acc = enzo::min(max_Mg_alone, raw_Mg_acc);
      if (rate_Mg_S + rate_Mg_L > static_cast<Real>(0.0)) {
        f_Mg_S = rate_Mg_S / (rate_Mg_S + rate_Mg_L);
      }
    }

    Real des_Fe_acc = static_cast<Real>(0.0);
    Real f_Fe_S = static_cast<Real>(0.0);
    const Real X_Fe_o = enzo::min(X_Fe_gas / kFeInFeSil, X_O_gas / kOInFeSil);
    const Real X_Sil_Fe = (safe_Si_avail < X_Fe_o * rho_code * kSiInFeSil)
                              ? (safe_Si_avail / (rho_code * kSiInFeSil))
                              : X_Fe_o;
    if (X_Sil_Fe > static_cast<Real>(1.0e-15)) {
      const Real tau_Fe_base =
          kTauGrowthSilS * n_fact * t_fact * s_prob * (kXFeSilSolarRef / X_Sil_Fe);
      const Real tau_Fe_S = enzo::max(static_cast<Real>(1.0e3),
                                      tau_Fe_base * (params.a_small * static_cast<Real>(1.0e5)));
      const Real tau_Fe_L = enzo::max(static_cast<Real>(1.0e3),
                                      tau_Fe_base * (params.a_large * static_cast<Real>(1.0e5)));

      const Real rate_Fe_S = d_FeSil_S / tau_Fe_S;
      const Real rate_Fe_L = d_FeSil_L / tau_Fe_L;
      const Real raw_Fe_acc = (rate_Fe_S + rate_Fe_L) * dt_phys;
      const Real max_Fe_o =
          enzo::max(static_cast<Real>(0.0), enzo::min(rho_Fe / kFeInFeSil, rho_O / kOInFeSil));
      const Real max_Fe_alone =
          (safe_Si_avail < max_Fe_o * kSiInFeSil) ? (safe_Si_avail / kSiInFeSil) : max_Fe_o;
      des_Fe_acc = enzo::min(max_Fe_alone, raw_Fe_acc);
      if (rate_Fe_S + rate_Fe_L > static_cast<Real>(0.0)) {
        f_Fe_S = rate_Fe_S / (rate_Fe_S + rate_Fe_L);
      }
    }

    const Real tot_O_demand = des_Mg_acc * kOInMgSil + des_Fe_acc * kOInFeSil;
    const Real shared_O_scale = (tot_O_demand > rho_O && tot_O_demand > static_cast<Real>(0.0))
                                    ? (rho_O / tot_O_demand)
                                    : static_cast<Real>(1.0);
    const Real tot_Si_demand = des_Mg_acc * kSiInMgSil + des_Fe_acc * kSiInFeSil;
    const Real shared_Si_scale =
        (tot_Si_demand > safe_Si_avail && tot_Si_demand > static_cast<Real>(0.0))
            ? (safe_Si_avail / tot_Si_demand)
            : static_cast<Real>(1.0);
    const Real shared_scale = enzo::min(shared_O_scale, shared_Si_scale);

    Real actual_Mg_acc = des_Mg_acc * shared_scale;
    Real actual_Fe_acc = des_Fe_acc * shared_scale;
    if (actual_Mg_acc * kMgInMgSil > rho_Mg) {
      actual_Mg_acc *= kOneMinusEps;
    }
    if (actual_Fe_acc * kFeInFeSil > rho_Fe) {
      actual_Fe_acc *= kOneMinusEps;
    }
    if (actual_Mg_acc * kOInMgSil + actual_Fe_acc * kOInFeSil > rho_O ||
        actual_Mg_acc * kSiInMgSil + actual_Fe_acc * kSiInFeSil > safe_Si_avail) {
      actual_Mg_acc *= kOneMinusEps;
      actual_Fe_acc *= kOneMinusEps;
    }

    if (actual_Mg_acc < static_cast<Real>(0.0)) {
      actual_Mg_acc = static_cast<Real>(0.0);
    }
    if (actual_Fe_acc < static_cast<Real>(0.0)) {
      actual_Fe_acc = static_cast<Real>(0.0);
    }

    // FMA-safe reservoir subtraction for gas-phase Mg, Fe, O, and (when tracked) Si.
    const Real dMg_gas = actual_Mg_acc * kMgInMgSil;
    const Real dFe_gas = actual_Fe_acc * kFeInFeSil;
    const Real dO_gas = actual_Mg_acc * kOInMgSil + actual_Fe_acc * kOInFeSil;
    rho_Mg = (dMg_gas >= rho_Mg) ? static_cast<Real>(0.0) : (rho_Mg - dMg_gas);
    rho_Fe = (dFe_gas >= rho_Fe) ? static_cast<Real>(0.0) : (rho_Fe - dFe_gas);
    rho_O = (dO_gas >= rho_O) ? static_cast<Real>(0.0) : (rho_O - dO_gas);
    if (explicit_si) {
      const Real dSi_gas = actual_Mg_acc * kSiInMgSil + actual_Fe_acc * kSiInFeSil;
      rho_Si = (dSi_gas >= rho_Si) ? static_cast<Real>(0.0) : (rho_Si - dSi_gas);
    }

    const Real acc_Mg_S = actual_Mg_acc * f_Mg_S;
    d_MgSil_S += acc_Mg_S;
    d_MgSil_L += actual_Mg_acc - acc_Mg_S;
    const Real acc_Fe_S = actual_Fe_acc * f_Fe_S;
    d_FeSil_S += acc_Fe_S;
    d_FeSil_L += actual_Fe_acc - acc_Fe_S;
  }

  // Step 2: Thermal sputtering (hot gas; Tsai & Mathews 1995).
  const Real d_pre_sput = d_C_S + d_C_L + d_MgSil_S + d_MgSil_L + d_FeSil_S + d_FeSil_L;
  if (params.enable_sputtering != 0 && safe_T >= kTSputMin && d_pre_sput > static_cast<Real>(0.0)) {
    const Real t_ratio = kTSput0 / safe_T;
    const Real bracket = static_cast<Real>(1.0) + t_ratio * t_ratio * enzo::sqrt(t_ratio);
    const Real safe_n_H_sput = enzo::max(static_cast<Real>(1.0e-12), n_H);
    const Real tau_sp_base = kTauSputS * (static_cast<Real>(1.0) / safe_n_H_sput) * bracket;

    const Real tau_sp_S = enzo::max(static_cast<Real>(1.0e-5),
                                    tau_sp_base * (params.a_small * static_cast<Real>(1.0e5)));
    const Real tau_sp_L = enzo::max(static_cast<Real>(1.0e-5),
                                    tau_sp_base * (params.a_large * static_cast<Real>(1.0e5)));

    const Real f_sp_S = static_cast<Real>(1.0) - SafeExpDust(-dt_phys / tau_sp_S);
    const Real f_sp_L = static_cast<Real>(1.0) - SafeExpDust(-dt_phys / tau_sp_L);

    const Real sp_C_S = f_sp_S * d_C_S;
    const Real sp_C_L = f_sp_L * d_C_L;
    d_C_S -= sp_C_S;
    d_C_L -= sp_C_L;
    rho_C += (sp_C_S + sp_C_L);

    const Real sp_Mg_S = f_sp_S * d_MgSil_S;
    const Real sp_Mg_L = f_sp_L * d_MgSil_L;
    const Real delta_Mg = sp_Mg_S + sp_Mg_L;
    d_MgSil_S -= sp_Mg_S;
    d_MgSil_L -= sp_Mg_L;
    rho_Mg += delta_Mg * kMgInMgSil;
    rho_O += delta_Mg * kOInMgSil;

    const Real sp_Fe_S = f_sp_S * d_FeSil_S;
    const Real sp_Fe_L = f_sp_L * d_FeSil_L;
    const Real delta_Fe = sp_Fe_S + sp_Fe_L;
    d_FeSil_S -= sp_Fe_S;
    d_FeSil_L -= sp_Fe_L;
    rho_Fe += delta_Fe * kFeInFeSil;
    rho_O += delta_Fe * kOInFeSil;

    if (explicit_si) {
      rho_Si += delta_Mg * kSiInMgSil + delta_Fe * kSiInFeSil;
    }
  }

  // Recompute dust-to-gas ratio after accretion and sputtering before grain-grain processes.
  const Real d_tot_code = d_C_S + d_C_L + d_MgSil_S + d_MgSil_L + d_FeSil_S + d_FeSil_L;
  const Real dto_g = d_tot_code / rho_code;
  constexpr Real kMinDtoG = static_cast<Real>(1.0e-15);

  // Step 3: Shattering (L -> S in warm or diffuse gas, mutually exclusive with coagulation).
  const Real t_shat_min = enzo::max(static_cast<Real>(1000.0), kTGrowthMax);
  if (params.enable_shattering != 0 && dto_g > kMinDtoG &&
      (safe_T > t_shat_min || n_H_eff < kNGrowthMin)) {
    const Real safe_n_H_shat = enzo::max(static_cast<Real>(1.0e-8), n_H);
    const Real tau_shat = kTauShatS * (static_cast<Real>(0.01) / dto_g) *
                          (params.a_large * static_cast<Real>(1.0e5)) *
                          (static_cast<Real>(1.0) / safe_n_H_shat);
    const Real safe_tau_shat = enzo::max(static_cast<Real>(1.0e-5), tau_shat);
    const Real f_shat = static_cast<Real>(1.0) - SafeExpDust(-dt_phys / safe_tau_shat);

    const Real trans_C = d_C_L * f_shat;
    d_C_L -= trans_C;
    d_C_S += trans_C;

    const Real trans_Mg = d_MgSil_L * f_shat;
    d_MgSil_L -= trans_Mg;
    d_MgSil_S += trans_Mg;

    const Real trans_Fe = d_FeSil_L * f_shat;
    d_FeSil_L -= trans_Fe;
    d_FeSil_S += trans_Fe;
  }

  // Step 4: Coagulation (S -> L in cold dense clouds).
  if (params.enable_coagulation != 0 && dto_g > kMinDtoG &&
      (safe_T <= kTGrowthMax && n_H_eff >= kNGrowthMin)) {
    const Real safe_v_coag = enzo::max(static_cast<Real>(1.0e-30), kVCoagKms);
    const Real tau_coag = kTauCoagS * (static_cast<Real>(0.01) / dto_g) *
                          (params.a_small * static_cast<Real>(1.0e6)) *
                          (static_cast<Real>(0.20) / safe_v_coag) *
                          (static_cast<Real>(10.0) / n_H_eff);
    const Real safe_tau_coag = enzo::max(static_cast<Real>(1.0e-5), tau_coag);
    const Real f_coag = static_cast<Real>(1.0) - SafeExpDust(-dt_phys / safe_tau_coag);

    const Real trans_C = d_C_S * f_coag;
    d_C_S -= trans_C;
    d_C_L += trans_C;

    const Real trans_Mg = d_MgSil_S * f_coag;
    d_MgSil_S -= trans_Mg;
    d_MgSil_L += trans_Mg;

    const Real trans_Fe = d_FeSil_S * f_coag;
    d_FeSil_S -= trans_Fe;
    d_FeSil_L += trans_Fe;
  }
}

ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Host-side global configuration, parameter I/O, validation, schema, and grid initialization.
CoupledDustParams &GlobalCoupledDustParams() noexcept;
bool IsCoupledDustEnabled() noexcept;
void ResetCoupledDustDefaults() noexcept;
int ReadCoupledDustParam(const char *line, CoupledDustParams &p = GlobalCoupledDustParams());
void FinalizeCoupledDustConfig(enzo::chem::ChemicalRegistryConfig &chem_cfg,
                               CoupledDustParams &p = GlobalCoupledDustParams());
void WriteCoupledDustParams(std::FILE *fptr,
                            const CoupledDustParams &p = GlobalCoupledDustParams());

void AppendCoupledDustToSchema(enzo::init::FieldSchema &schema,
                               const CoupledDustParams &p = GlobalCoupledDustParams());
void InitializeGridCoupledDustFields(grid &g,
                                     const CoupledDustParams &p = GlobalCoupledDustParams());
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace dust
}  // namespace enzo

#endif  // ENZO_COOLING_COUPLED_DUST_H_
