/***********************************************************************
/
/  INDIVIDUAL STAR WIND, AGB, CCSN, 4-CHANNEL SNIa, & POP III FEEDBACK
/
************************************************************************/

#include "star/IndividualStarFeedback.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "EnzoChemicalRegistry.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Star.h"
#include "StarParticleData.h"
#include "StarTypeDescriptors.h"
#include "particles/RankStarChemicalTable.h"
#include "cooling/CoupledDust.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"

namespace enzo::star {

namespace {

struct RawComponentYields {
  double m_eject_msun = 0.0;
  double e_total_erg = 0.0;
  double e_kinetic_natural_erg = 0.0;
  double m_metal_msun = 0.0;
  double m_h_msun = 0.0;
  double m_he_msun = 0.0;
  std::array<double, enzo::chem::kMaxAtomicNumber + 1> elem_msun{};
  std::array<double, enzo::chem::kNumCoupledDustSpecies> dust_msun{};
  bool is_wind = false;
  bool is_agb_wind = false;
  bool is_pop3 = false;
  bool is_pisn = false;
  bool is_ccsn = false;
  bool is_snia = false;
  bool is_nsm = false;
  double m_remnant_msun = 0.0;
  PopIIIRemnantKind remnant_kind = PopIIIRemnantKind::kNone;
};

// Scales total ejecta, metal, H/He, and element yield arrays [Msun] by dimensionless scale.
inline void ScaleComponentYields(RawComponentYields &comp, double scale) noexcept {
  comp.m_eject_msun *= scale;
  comp.m_metal_msun *= scale;
  comp.m_h_msun *= scale;
  comp.m_he_msun *= scale;
  for (double &v : comp.elem_msun) {
    v *= scale;
  }
  for (double &v : comp.dust_msun) {
    v *= scale;
  }
}

// Seeds untabulated solar-scaled element yields when MultiMetals == 2 without yield tables,
// then condenses carbonaceous and olivine-silicate dust out of AGB wind or core-collapse /
// Pop III / PISN ejecta while deducting exact stoichiometric C/O/Mg/Si/Fe masses from
// gas-phase elem_msun (leaving total m_metal_msun invariant). AGB winds enforce CO-locking
// C/O gating; massive winds, SNIa, and NSM produce zero direct dust condensation.
void ApplyStellarDustCondensation(RawComponentYields &comp,
                                  const enzo::chem::ChemicalRegistryConfig &chem_cfg) noexcept {
  comp.dust_msun.fill(0.0);
  const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);
  const bool need_elem_reservoirs =
      (MultiMetals == 2 || enzo::dust::IsCoupledDustEnabled()) && !chem_cfg.atomic_numbers.empty();
  if (!follow_yields && need_elem_reservoirs && !comp.is_snia && !comp.is_nsm &&
      comp.m_eject_msun > 0.0 && comp.m_metal_msun > 0.0) {
    bool all_zero = true;
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber &&
          comp.elem_msun[static_cast<std::size_t>(z)] != 0.0) {
        all_zero = false;
        break;
      }
    }
    if (all_zero) {
      const double z_ej = comp.m_metal_msun / comp.m_eject_msun;
      for (int z : chem_cfg.atomic_numbers) {
        if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
          comp.elem_msun[static_cast<std::size_t>(z)] =
              comp.m_eject_msun *
              enzo::chem::ScaledSolarMassFraction(z_ej, z, chem_cfg.solar_table);
        }
      }
    }
  }
  if (!enzo::dust::IsCoupledDustEnabled()) {
    return;
  }
  const auto &dust_p = enzo::dust::GlobalCoupledDustParams();
  if (dust_p.stellar_condensation == 0 || !(comp.m_eject_msun > 0.0) ||
      !(comp.m_metal_msun > 0.0)) {
    return;
  }

  const bool is_agb = (comp.is_wind && comp.is_agb_wind);
  const bool is_sn_cond = (!comp.is_wind && (comp.is_ccsn || comp.is_pisn));
  if (!is_agb && !is_sn_cond) {
    return;
  }

  double frac_c = is_agb ? static_cast<double>(dust_p.agb_cond_carbon)
                         : static_cast<double>(dust_p.sn_cond_carbon);
  double frac_sil = is_agb ? static_cast<double>(dust_p.agb_cond_silicate)
                           : static_cast<double>(dust_p.sn_cond_silicate);
  if (!(frac_c > 0.0) && !(frac_sil > 0.0)) {
    return;
  }

  double avail_c = std::max(0.0, comp.elem_msun[6]);
  double avail_o = std::max(0.0, comp.elem_msun[8]);
  const double avail_mg = std::max(0.0, comp.elem_msun[12]);
  const double avail_si = std::max(0.0, comp.elem_msun[14]);
  const double avail_fe = std::max(0.0, comp.elem_msun[26]);

  // AGB winds lock the lesser of C and O in CO molecules before dust condensation.
  if (is_agb) {
    const double a_c = enzo::chem::AtomicWeightAmu(6);
    const double a_o = enzo::chem::AtomicWeightAmu(8);
    const double n_c = avail_c / a_c;
    const double n_o = avail_o / a_o;
    if (n_c > n_o) {
      avail_c = std::max(0.0, avail_c - (a_c / a_o) * avail_o);
      frac_sil = 0.0;
    } else {
      avail_o = std::max(0.0, avail_o - (a_o / a_c) * avail_c);
      frac_c = 0.0;
    }
  }

  const auto cond = enzo::dust::ComputeStoichiometricCondensation(
      avail_c, avail_o, avail_mg, avail_si, avail_fe, frac_c, frac_sil);
  const double f_small = std::clamp(static_cast<double>(dust_p.stellar_small_fraction), 0.0, 1.0);
  const double f_large = 1.0 - f_small;

  comp.dust_msun[0] = cond.d_C * f_small;
  comp.dust_msun[1] = cond.d_C * f_large;
  comp.dust_msun[2] = cond.d_MgSil * f_small;
  comp.dust_msun[3] = cond.d_MgSil * f_large;
  comp.dust_msun[4] = cond.d_FeSil * f_small;
  comp.dust_msun[5] = cond.d_FeSil * f_large;

  comp.elem_msun[6] = std::max(0.0, comp.elem_msun[6] - cond.consumed_C);
  comp.elem_msun[8] = std::max(0.0, comp.elem_msun[8] - cond.consumed_O);
  comp.elem_msun[12] = std::max(0.0, comp.elem_msun[12] - cond.consumed_Mg);
  comp.elem_msun[14] = std::max(0.0, comp.elem_msun[14] - cond.consumed_Si);
  comp.elem_msun[26] = std::max(0.0, comp.elem_msun[26] - cond.consumed_Fe);
}

inline double ComputeDefaultSupernovaEnergyErg(const IndividualStarParams &params,
                                               double m_eject_msun) noexcept {
  return (params.supernova_energy < static_cast<Real>(0))
             ? (m_eject_msun * SolarMass * static_cast<double>(StarEnergyToThermalFeedback) *
                clight * clight)
             : (static_cast<double>(params.supernova_energy) * 1.0e51);
}

// Single-source yield-table interpolation across total ejecta (-1, when interpolate_total is
// true), total metals (0), primordial H/He (1, 2), and all tracked Z >= 3 chemical elements.
void InterpolateComponentTableYields(YieldTableKind kind, double mproj, double z_star,
                                     double agb_thr, bool extrap, double scale,
                                     bool interpolate_total,
                                     const enzo::chem::ChemicalRegistryConfig &chem_cfg,
                                     RawComponentYields &out) {
  const auto &yields = StellarYieldTableSet::instance();
  auto eval_col = [&](int atomic_number) -> double {
    return scale * std::max(0.0, yields.interpolate_yield_msun(kind, mproj, z_star, atomic_number,
                                                               agb_thr, extrap));
  };
  if (interpolate_total) {
    out.m_eject_msun = eval_col(-1);
  }
  out.m_metal_msun = eval_col(0);
  out.elem_msun[1] = eval_col(1);
  out.elem_msun[2] = eval_col(2);
  for (int z : chem_cfg.atomic_numbers) {
    if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
      out.elem_msun[static_cast<std::size_t>(z)] = eval_col(z);
    }
  }
}

// Replaces solar-scaled baseline surface abundances in comp (Z >= 3, non-PopIII) with birth
// abundances from RankStarChemicalTable, optionally applying Limongi alpha enhancement for
// low-Z massive stars (Z <= 3.236e-3, M > snii_mass_cutoff). Adjusts m_metal_msun and
// m_eject_msun [Msun] by cumulative dm_total while clamping each element yield at >= 0.
void ApplySurfaceAbundanceReturn(const Star &star, bool is_agb_wind,
                                 const IndividualStarParams &params,
                                 const enzo::chem::ChemicalRegistryConfig &chem_cfg,
                                 RawComponentYields &comp) {
  if (params.surface_abundances == 0 || comp.is_pop3 || !(comp.m_eject_msun > 0.0)) {
    return;
  }

  // Lodders (2003) matches FRUITY AGB models; Asplund (2009) matches LC18 massive-star models.
  const int solar_table = is_agb_wind ? 1 : 0;
  const double mproj = static_cast<double>(star.ReturnBirthMass());
  const double z_star = std::max(0.0, static_cast<double>(star.ReturnMetallicity()));
  const double z_solar = enzo::chem::SolarMetalMassFraction(solar_table);
  const double z_ratio = (z_solar > 0.0) ? (z_star / z_solar) : 0.0;
  const double f_h_solar = enzo::chem::SolarHydrogenMassFraction(solar_table);
  const double eps_h_solar = enzo::chem::SolarLogAbundance(1, solar_table);
  const double a_h = enzo::chem::AtomicWeightAmu(1);

  const auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  const PINT star_id = star.GetIDValue();
  if (chem_tbl.find_slot(star_id) < 0) {
    return;
  }

  const double m_ej_orig = comp.m_eject_msun;
  double dm_total = 0.0;
  for (int z : chem_cfg.atomic_numbers) {
    if (z <= 2 || z > enzo::chem::kMaxAtomicNumber) {
      continue;
    }
    if (!enzo::chem::HasSolarAbundance(z, solar_table)) {
      continue;
    }

    // Evaluate baseline solar-scaled (or Limongi alpha-enhanced) element mass fraction.
    double a_model = 0.0;
    if (params.limongi_abundances != 0 && !is_agb_wind && z_star <= 3.236e-3 &&
        mproj > static_cast<double>(params.snii_mass_cutoff)) {
      const double enh_dex = enzo::chem::LimongiAlphaEnhancementDex(z);
      if (enh_dex > 0.0) {
        const double eps_z_solar = enzo::chem::SolarLogAbundance(z, solar_table);
        a_model = z_ratio * std::pow(10.0, enh_dex + (eps_z_solar - eps_h_solar)) * f_h_solar *
                  (enzo::chem::AtomicWeightAmu(z) / a_h);
      } else {
        a_model = enzo::chem::ScaledSolarMassFraction(z_star, z, solar_table);
      }
    } else {
      a_model = enzo::chem::ScaledSolarMassFraction(z_star, z, solar_table);
    }

    const double star_frac =
        std::max(0.0, static_cast<double>(chem_tbl.get_element_fraction(star_id, z, false)));
    double mass_change = (star_frac - a_model) * m_ej_orig;

    // Clamp only negative adjustments so individual element yield never drops below zero.
    if (comp.elem_msun[static_cast<std::size_t>(z)] + mass_change < 0.0) {
      mass_change = -comp.elem_msun[static_cast<std::size_t>(z)];
    }

    comp.elem_msun[static_cast<std::size_t>(z)] += mass_change;
    dm_total += mass_change;
  }

  comp.m_metal_msun = std::max(0.0, comp.m_metal_msun + dm_total);
  comp.m_eject_msun = std::max(0.0, comp.m_eject_msun + dm_total);
}

// Sets comp.m_h_msun and comp.m_he_msun [Msun] consistently with ejecta mass and yield mode:
// zero for pure-metal SNIa/NSM ejecta, explicit table H/He when follow_yields provides them,
// or CoolData.HydrogenFractionByMass partition of non-metal ejecta (m_eject - m_metal).
void FinalizePrimordialHHePartition(bool follow_yields, RawComponentYields &comp) noexcept {
  if (!(comp.m_eject_msun > 0.0)) {
    comp.m_h_msun = 0.0;
    comp.m_he_msun = 0.0;
    return;
  }
  if (comp.is_snia || comp.is_nsm) {
    // Chandrasekhar CO WD and NSM ejecta are pure heavy-element / metal ejecta (0 H, 0 He).
    comp.m_h_msun = 0.0;
    comp.m_he_msun = 0.0;
    return;
  }
  if (follow_yields && (comp.elem_msun[1] > 0.0 || comp.elem_msun[2] > 0.0)) {
    comp.m_h_msun = std::max(0.0, comp.elem_msun[1]);
    comp.m_he_msun = std::max(0.0, comp.elem_msun[2]);
    return;
  }
  const double non_metal_msun = std::max(0.0, comp.m_eject_msun - comp.m_metal_msun);
  const double fh = std::clamp(static_cast<double>(CoolData.HydrogenFractionByMass), 0.0, 1.0);
  comp.m_h_msun = fh * non_metal_msun;
  comp.m_he_msun = (1.0 - fh) * non_metal_msun;
}

// Evaluates stellar wind or AGB mass loss, element yields [Msun], and thermal+kinetic energy
// [erg] for star over dt_code (time_units [s/code]). Supports yield tables (MultiMetals==2),
// Cummings (2019) WD envelope dump, and Leitherer (1992) radiation-driven wind mass loss.
// Host-only; reads initialized ParsecZamsTable and (when follow_yields) StellarYieldTableSet.
RawComponentYields ComputeWindComponent(const Star &star, FLOAT time_now, Real dt_code,
                                        Real time_units, bool force_residual_dump,
                                        const IndividualStarParams &params,
                                        const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  // Initialize component metadata and convert lifetime, age, and timestep to physical seconds.
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_wind = true;

  const double mproj = static_cast<double>(star.GetBirthMassValue());
  const double z_star = std::max(0.0, static_cast<double>(star.GetMetallicityValue()));
  const double lifetime_s =
      static_cast<double>(star.GetLifetimeValue()) * static_cast<double>(time_units);
  const double age_s =
      static_cast<double>(time_now - star.GetBirthTimeValue()) * static_cast<double>(time_units);
  const double dt_s = static_cast<double>(dt_code) * static_cast<double>(time_units);
  out.is_agb_wind = (mproj < static_cast<double>(params.agb_threshold));

  if ((!force_residual_dump && !(dt_s > 0.0)) || !(star.GetMassValue() > static_cast<Real>(0))) {
    return out;
  }

  // Branch 1: Tabulated wind/AGB yields (0.9999 factor leaves headroom for float round-off).
  const auto &parsec = ParsecZamsTable::instance();
  const ParsecStellarPoint pt = parsec.interpolate(mproj, z_star, true);
  const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);

  if (follow_yields) {
    const auto &yields = StellarYieldTableSet::instance();
    const bool extrap = (params.extrapolate_yields != 0);
    const double agb_thr = static_cast<double>(params.agb_threshold);
    const double m_wind_tot =
        0.9999 * std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB,
                                                             mproj, z_star, -1, agb_thr, extrap));
    double wind_lifetime_s = out.is_agb_wind ? (lifetime_s - pt.agb_start_s) : lifetime_s;
    if (!(wind_lifetime_s > static_cast<double>(tiny_number)) || wind_lifetime_s < dt_s) {
      wind_lifetime_s = dt_s;
    }

    double dm_wind = (m_wind_tot / wind_lifetime_s) * dt_s;
    const double already_ej = std::max(0.0, static_cast<double>(star.ReturnWindMassEjected()));
    if (force_residual_dump || (already_ej + dm_wind > m_wind_tot) ||
        (age_s + 2.5 * dt_s >= lifetime_s)) {
      dm_wind = std::max(0.0, m_wind_tot - already_ej);
    }
    dm_wind = std::min(dm_wind, static_cast<double>(star.GetMassValue()));
    if (!(dm_wind > 0.0)) {
      return out;
    }

    // Interpolate species yields, apply surface abundance shift, and cap at current star mass.
    const double scale = (m_wind_tot > 0.0) ? (dm_wind / m_wind_tot) : 0.0;
    out.m_eject_msun = dm_wind;
    InterpolateComponentTableYields(YieldTableKind::kStellarWindOrAGB, mproj, z_star, agb_thr,
                                    extrap, 0.9999 * scale, /*interpolate_total=*/false, chem_cfg,
                                    out);
    ApplySurfaceAbundanceReturn(star, out.is_agb_wind, params, chem_cfg, out);
    if (out.m_eject_msun > static_cast<double>(star.GetMassValue())) {
      ScaleComponentYields(out, static_cast<double>(star.GetMassValue()) / out.m_eject_msun);
    }
    // Branch 2: Untabulated WD dump (Cummings 2019) or Leitherer (1992) wind mass loss.
  } else if (force_residual_dump && mproj >= static_cast<double>(params.wd_min_mass) &&
             mproj <= static_cast<double>(params.wd_max_mass)) {
    const double m_wd = ComputeCummings2019WDMassMsun(mproj);
    out.m_eject_msun = std::max(0.0, static_cast<double>(star.GetMassValue()) - m_wd);
    out.m_metal_msun = z_star * out.m_eject_msun;
    out.is_agb_wind = true;
  } else if (params.stellar_winds != 0) {
    const double already_ej = std::max(0.0, static_cast<double>(star.ReturnWindMassEjected()));
    double eff_dt_s = dt_s;
    if (age_s > lifetime_s) {
      eff_dt_s = (already_ej > 0.0) ? std::clamp(lifetime_s - (age_s - dt_s), 0.0, dt_s)
                                    : std::min(dt_s, std::max(0.0, lifetime_s));
    }
    const double mdot =
        ComputeLeitherer1992WindMassLossMsunPerSec(mproj, pt.luminosity_lsun, pt.teff_k, z_star);
    out.m_eject_msun =
        std::min(mdot * eff_dt_s, 0.99 * std::max(0.0, static_cast<double>(star.GetMassValue())));
    out.m_metal_msun = z_star * out.m_eject_msun;
  }

  if (!(out.m_eject_msun > 0.0)) {
    return out;
  }

  // Compute wind terminal velocity [km/s], surface thermal energy, and kinetic energy [erg].
  double v_wind_kms = 0.0;
  if (out.is_agb_wind) {
    v_wind_kms = static_cast<double>(params.agb_wind_velocity_kms);
  } else if (params.stellar_wind_velocity_kms < static_cast<Real>(0)) {
    v_wind_kms = ComputeLeitherer1992WindVelocityKms(mproj, pt.luminosity_lsun, pt.teff_k, z_star);
  } else {
    v_wind_kms = static_cast<double>(params.stellar_wind_velocity_kms);
  }
  if (params.max_stellar_wind_velocity_kms > static_cast<Real>(0) &&
      v_wind_kms > static_cast<double>(params.max_stellar_wind_velocity_kms)) {
    v_wind_kms = static_cast<double>(params.max_stellar_wind_velocity_kms);
  }
  const double v_wind_cms = std::max(0.0, v_wind_kms) * km_cm;
  const double e_surf_erg = 1.5 * kboltz * pt.teff_k * (out.m_eject_msun * SolarMass / mh);
  out.e_kinetic_natural_erg = 0.5 * (out.m_eject_msun * SolarMass) * v_wind_cms * v_wind_cms;
  out.e_total_erg = e_surf_erg + out.e_kinetic_natural_erg;

  FinalizePrimordialHHePartition(follow_yields, out);
  return out;
}

// Evaluates a single core-collapse supernova event (yields [Msun] and explosion energy [erg])
// using tabulated yields with surface-abundance adjustment when follow_yields is active, or
// StarMassEjectionFraction / StarMetalYield fallback. Fails via ENZO_VFAIL if SN mass was
// ejected for star. Host-only.
RawComponentYields ComputeCCSNComponent(const Star &star, double remaining_star_mass_msun,
                                        const IndividualStarParams &params,
                                        const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_ccsn = true;

  if (star.ReturnSNMassEjected() > static_cast<Real>(0)) {
    ENZO_VFAIL("ComputeCCSNComponent: star PINT={} attempted to eject CCSN mass twice.",
               star.GetIDValue());
  }

  const double mproj = static_cast<double>(star.ReturnBirthMass());
  const double z_star = std::max(0.0, static_cast<double>(star.ReturnMetallicity()));
  const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);

  if (follow_yields) {
    InterpolateComponentTableYields(YieldTableKind::kCoreCollapseSN, mproj, z_star,
                                    static_cast<double>(params.agb_threshold),
                                    params.extrapolate_yields != 0, /*scale=*/1.0,
                                    /*interpolate_total=*/true, chem_cfg, out);
    ApplySurfaceAbundanceReturn(star, /*is_agb_wind=*/false, params, chem_cfg, out);
  } else {
    out.m_eject_msun =
        std::max(0.0, static_cast<double>(StarMassEjectionFraction) * remaining_star_mass_msun);
    out.m_metal_msun =
        std::min(out.m_eject_msun, static_cast<double>(StarMetalYield) * out.m_eject_msun +
                                       z_star * out.m_eject_msun);
  }

  out.e_total_erg = ComputeDefaultSupernovaEnergyErg(params, out.m_eject_msun);
  out.e_kinetic_natural_erg = out.e_total_erg;
  FinalizePrimordialHHePartition(follow_yields, out);
  return out;
}

// Populates pure-metal W7 Type Ia supernova yields [Msun] from enzo::chem::SNIaW7YieldMsun
// (0 H, 0 He) and explosion energy [erg] using params.supernova_energy or fallback efficiency.
RawComponentYields ComputeSNIaComponent(const IndividualStarParams &params,
                                        const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_snia = true;

  out.m_eject_msun = enzo::chem::SNIaW7YieldMsun(-1);
  out.m_metal_msun = enzo::chem::SNIaW7YieldMsun(0);
  if ((MultiMetals == 2 || enzo::dust::IsCoupledDustEnabled()) &&
      !chem_cfg.atomic_numbers.empty()) {
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        out.elem_msun[static_cast<std::size_t>(z)] = enzo::chem::SNIaW7YieldMsun(z);
      }
    }
  }
  out.e_total_erg = ComputeDefaultSupernovaEnergyErg(params, out.m_eject_msun);
  out.e_kinetic_natural_erg = out.e_total_erg;
  FinalizePrimordialHHePartition(true, out);
  return out;
}

// Evaluates a Pop III Type II supernova or pair-instability supernova (PISN) component.
//
// Purpose & Pipeline Role:
//   Called by EvaluateAndAdvanceIndividualStarFeedback for INDIVIDUAL_STAR_POPIIISN and classic
//   Pop III SUPERNOVA events. Returns ejecta mass, yields [Msun], remnant mass/kind, and energy
//   [erg] for one exploding progenitor component of mass active_mass_msun.
//
// Governing Physics & Discretization:
//   - Classic mode uses IsTypeIIMass / IsPISNMass and ComputeClassicPopIIISNAnalytic;
//     individual mode uses params.type2_{lower,upper}_mass and params.pisn_{lower,upper}_mass.
//   - Heger & Woosley (2002) PISN tables cover only the helium core (140-260 Msun); outer
//     envelope (m_cap - m_eject) uses primordial CoolData H/He ratio and leaves zero remnant.
//   - Type II ejecta are capped at mproj, leaving a NS or BH remnant via IsPopIIINSProgenitor.
//
// Algorithm Steps:
//   Step 1: Classify progenitor as Type II, PISN, or direct-collapse BH (early return).
//   Step 2: Tabulated yield path (PISN envelope return, Type II cap, and explosion energy).
//   Step 3: Analytic fallback via ComputeClassicPopIIISNAnalytic with optional overrides.
//   Step 4: Set natural kinetic energy equal to total energy and finalize H/He partition.
//
// Conservation & Binary Invariants:
//   Host-only. For binary stars (star.HasBinaryState()), m_cap uses active_mass_msun (mproj) so
//   a surviving companion or primary compact remnant mass is never swept into PISN ejecta.
RawComponentYields ComputePopIIISNComponent(const Star &star, double active_mass_msun,
                                            bool is_classic_pop3,
                                            const IndividualStarParams &params,
                                            const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  // Step 1: Classify progenitor mass range; non-exploding masses collapse directly to BH.
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_pop3 = true;

  const auto &nsm_p = GlobalPopIIINSMParams();
  const double mproj = std::max(0.0, active_mass_msun);
  const bool is_type2 = is_classic_pop3 ? IsTypeIIMass(mproj)
                                        : (mproj >= static_cast<double>(params.type2_lower_mass) &&
                                           mproj <= static_cast<double>(params.type2_upper_mass));
  const bool is_pisn = is_classic_pop3 ? IsPISNMass(mproj)
                                       : (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                                          mproj <= static_cast<double>(params.pisn_upper_mass));
  if (!is_type2 && !is_pisn) {
    out.m_remnant_msun = mproj;
    out.remnant_kind = (mproj > 0.0) ? PopIIIRemnantKind::kBH : PopIIIRemnantKind::kNone;
    return out;
  }
  out.is_pisn = is_pisn;
  out.is_ccsn = is_type2;

  // Step 2: Tabulated Pop III yield lookup with PISN envelope return or Type II remnant cap.
  const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);
  if (follow_yields) {
    InterpolateComponentTableYields(YieldTableKind::kPopIIISN, mproj, /*z_star=*/0.0,
                                    static_cast<double>(params.agb_threshold), /*extrap=*/true,
                                    /*scale=*/1.0, /*interpolate_total=*/true, chem_cfg, out);
    if (is_pisn) {
      // Heger & Woosley (2002) PISN tables (140 <= M <= 260 Msun) tabulate only the bare
      // helium core (M_He ~= (13/24)*(M_ZAMS - 20), H = 0). Cap outer-envelope return to
      // this component's active ZAMS mass (never star.GetMassValue(), which in a binary
      // includes the companion or a surviving primary compact remnant!).
      const double m_cap =
          star.HasBinaryState() ? mproj : std::max(0.0, static_cast<double>(star.GetMassValue()));
      if (m_cap > out.m_eject_msun) {
        const double m_env = m_cap - out.m_eject_msun;
        const double fh_raw = (CoolData.HydrogenFractionByMass > static_cast<Real>(0))
                                  ? static_cast<double>(CoolData.HydrogenFractionByMass)
                                  : 0.76;
        const double fh = std::clamp(fh_raw, 0.0, 1.0);
        out.elem_msun[1] += fh * m_env;
        out.elem_msun[2] += (1.0 - fh) * m_env;
        out.m_eject_msun = m_cap;
      }
      out.m_remnant_msun = 0.0;
      out.remnant_kind = PopIIIRemnantKind::kNone;
    } else {
      if (out.m_eject_msun > mproj && out.m_eject_msun > 0.0) {
        const double scale = mproj / out.m_eject_msun;
        out.m_eject_msun = mproj;
        out.m_metal_msun *= scale;
        for (double &v : out.elem_msun) {
          v *= scale;
        }
      }
      out.m_remnant_msun = std::max(0.0, mproj - out.m_eject_msun);
      out.remnant_kind = (out.m_remnant_msun > 0.0)
                             ? (IsPopIIINSProgenitor(mproj, nsm_p) ? PopIIIRemnantKind::kNS
                                                                   : PopIIIRemnantKind::kBH)
                             : PopIIIRemnantKind::kNone;
    }

    // Assign explosion energy: classic analytic, configured Type II, or PISN analytic/override.
    if (is_classic_pop3) {
      double e_analytic = 0.0, m_met_unused = 0.0, m_ej_unused = 0.0, m_rem_unused = 0.0;
      PopIIIRemnantKind rk_unused = PopIIIRemnantKind::kNone;
      bool pisn_unused = false;
      ComputeClassicPopIIISNAnalytic(mproj, PopIIIUseHypernova == TRUE,
                                     /*subtract_remnant_mass=*/true, e_analytic, m_met_unused,
                                     m_ej_unused, m_rem_unused, rk_unused, pisn_unused, nsm_p);
      out.e_total_erg = e_analytic;
    } else if (is_type2) {
      out.e_total_erg = static_cast<double>(params.supernova_energy) * 1.0e51;
    } else {
      if (params.pop3_pisn_energy < static_cast<Real>(0)) {
        out.e_total_erg = std::max(0.0, ComputePISNEnergyErgs(mproj));
      } else {
        out.e_total_erg = static_cast<double>(params.pop3_pisn_energy) * 1.0e51;
      }
    }
    // Step 3: Analytic fallback (classic Pop III formula with optional parameter overrides).
  } else {
    double m_eval = mproj;
    if (!is_classic_pop3) {
      if (is_type2) {
        m_eval = std::clamp(mproj, 11.0, 40.0);
      } else if (is_pisn) {
        m_eval = std::clamp(mproj, 140.0, 260.0);
      }
    }
    bool pisn_flag = false;
    ComputeClassicPopIIISNAnalytic(m_eval, PopIIIUseHypernova == TRUE,
                                   /*subtract_remnant_mass=*/true, out.e_total_erg,
                                   out.m_metal_msun, out.m_eject_msun, out.m_remnant_msun,
                                   out.remnant_kind, pisn_flag, nsm_p);
    out.is_pisn = is_classic_pop3 ? pisn_flag : is_pisn;
    if (!is_classic_pop3) {
      if (is_type2) {
        out.m_remnant_msun = std::min(out.m_remnant_msun, mproj);
        out.m_eject_msun = std::max(0.0, mproj - out.m_remnant_msun);
        out.m_metal_msun = std::min(out.m_metal_msun, out.m_eject_msun);
        out.remnant_kind = (out.m_remnant_msun > 0.0)
                               ? (IsPopIIINSProgenitor(mproj, nsm_p) ? PopIIIRemnantKind::kNS
                                                                     : PopIIIRemnantKind::kBH)
                               : PopIIIRemnantKind::kNone;
        out.e_total_erg = static_cast<double>(params.supernova_energy) * 1.0e51;
      } else {
        out.m_eject_msun = mproj;
        out.m_metal_msun = std::min(out.m_metal_msun, out.m_eject_msun);
        out.m_remnant_msun = 0.0;
        out.remnant_kind = PopIIIRemnantKind::kNone;
        if (params.pop3_pisn_energy >= static_cast<Real>(0)) {
          out.e_total_erg = static_cast<double>(params.pop3_pisn_energy) * 1.0e51;
        }
      }
    }
  }
  // Step 4: Set kinetic energy budget equal to total and finalize primordial H/He partition.
  out.e_kinetic_natural_erg = out.e_total_erg;
  FinalizePrimordialHHePartition(follow_yields, out);
  return out;
}

// Evaluates neutron-star merger ejecta (pure Z >= 38 r-process metals, 0 H, 0 He) capped at
// 0.5 * star mass, with energy nsm_params.explosion_energy_erg [erg]. Uses
// NSMRProcessYieldFraction(Z) to populate individual heavy elements across tracked channels.
RawComponentYields ComputeNSMComponent(const Star &star, const PopIIINSMParams &nsm_params,
                                       const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_nsm = true;
  out.is_pop3 = star.IsPopIIIProgenitor();

  const double m_star = std::max(0.0, static_cast<double>(star.GetMassValue()));
  const double m_ej =
      std::min(std::max(0.0, static_cast<double>(nsm_params.ejecta_mass_msun)), 0.5 * m_star);
  out.m_eject_msun = m_ej;
  out.m_metal_msun = m_ej;
  out.m_h_msun = 0.0;
  out.m_he_msun = 0.0;
  out.e_total_erg = std::max(0.0, static_cast<double>(nsm_params.explosion_energy_erg));
  out.e_kinetic_natural_erg = out.e_total_erg;

  if (m_ej > 0.0) {
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 38 && z <= enzo::chem::kMaxAtomicNumber) {
        out.elem_msun[static_cast<std::size_t>(z)] = m_ej * NSMRProcessYieldFraction(z);
      }
    }
  }
  return out;
}

// Returns true when feedback component comp contributes total metal mass to origin tracer field
// ft, distinguishing AGB, Pop III, PISN, intermediate/massive winds (split by
// direct_collapse_threshold [Msun]), CCSN, and 4-channel SNIa (chem_cfg.snia_model == 2).
inline bool ComponentMatchesMetalOriginChannel(
    field_type ft, const RawComponentYields &comp, double mproj, int snia_ch,
    const IndividualStarParams &params,
    const enzo::chem::ChemicalRegistryConfig &chem_cfg) noexcept {
  switch (ft) {
    case Metallicity:
      return true;
    case SNColour:
      return !comp.is_nsm && comp.is_pop3 && PopIIISupernovaUseColour != 0;
    case MetalAGBDensity:
      return comp.is_wind && comp.is_agb_wind;
    case MetalPopIIIDensity:
      return comp.is_pop3;
    case MetalPISNeDensity:
      return comp.is_pop3 && comp.is_pisn;
    case MetalWindIntermediateDensity:
      return comp.is_wind && !comp.is_agb_wind &&
             mproj <= static_cast<double>(params.direct_collapse_threshold);
    case MetalWindMassiveDensity:
      return comp.is_wind && mproj > static_cast<double>(params.direct_collapse_threshold);
    case MetalSNIIDensity:
      return !comp.is_wind && !comp.is_pop3 && comp.is_ccsn;
    case MetalSNIaDensity:
      return comp.is_snia && (chem_cfg.snia_model != 2 || snia_ch <= 0);
    case MetalSNIaSChDensity:
      return comp.is_snia && chem_cfg.snia_model == 2 && snia_ch == 1;
    case MetalSNIaSDSDensity:
      return comp.is_snia && chem_cfg.snia_model == 2 && snia_ch == 2;
    case MetalSNIaHeRSDensity:
      return comp.is_snia && chem_cfg.snia_model == 2 && snia_ch == 3;
    default:
      return false;
  }
}

// Resolves the ejecta mass [Msun] deposited by comp into tracer field ft: primary or Pop III
// element densities (Z >= 3), r-process tracer (full NSM metal mass or scaled CCSN window
// window yield), or origin-channel total metal mass via ComponentMatchesMetalOriginChannel.
inline double ResolveChannelYieldMassMsun(
    field_type ft, const RawComponentYields &comp, double mproj, int snia_ch, double rproc_scale,
    const IndividualStarParams &params,
    const enzo::chem::ChemicalRegistryConfig &chem_cfg) noexcept {
  if (enzo::chem::is_coupled_dust_density(ft)) {
    return comp.dust_msun[static_cast<std::size_t>(ft - CoupledDustBase)];
  }
  if (enzo::chem::is_primary_element_density(ft)) {
    const int z = enzo::chem::element_atomic_number(ft);
    return (z >= 3 && z <= enzo::chem::kMaxAtomicNumber)
               ? comp.elem_msun[static_cast<std::size_t>(z)]
               : 0.0;
  }
  if (enzo::chem::is_pop3_element_density(ft)) {
    if (!comp.is_pop3) {
      return 0.0;
    }
    const int z = enzo::chem::element_atomic_number(ft);
    return (z >= 3 && z <= enzo::chem::kMaxAtomicNumber)
               ? comp.elem_msun[static_cast<std::size_t>(z)]
               : 0.0;
  }
  if (ft == MetalRProcessDensity) {
    if (comp.is_nsm) {
      return comp.m_metal_msun;
    }
    if (!comp.is_wind && !comp.is_pop3 && comp.is_ccsn &&
        mproj >= static_cast<double>(params.rprocess_min_mass) &&
        mproj <= static_cast<double>(params.rprocess_max_mass)) {
      return rproc_scale * static_cast<double>(params.rprocess_mass);
    }
    return 0.0;
  }
  return ComponentMatchesMetalOriginChannel(ft, comp, mproj, snia_ch, params, chem_cfg)
             ? comp.m_metal_msun
             : 0.0;
}

// Accumulates one evaluated feedback component's mass, energy, natural kinetic energy, H/He,
// and per-channel tracer yields [Msun, erg] into out_event and e_kin_natural_sum.
void AccumulateEventComponent(const Star &star, const RawComponentYields &comp_in,
                              bool is_wind_mass, double rproc_scale,
                              const IndividualStarParams &params,
                              const enzo::chem::ChemicalRegistryConfig &chem_cfg,
                              const std::vector<field_type> &yield_channels,
                              IndividualStarFeedbackEvent &out_event, double &e_kin_natural_sum) {
  RawComponentYields comp = comp_in;
  ApplyStellarDustCondensation(comp, chem_cfg);

  out_event.ejecta_mass_msun += comp.m_eject_msun;
  if (is_wind_mass) {
    out_event.wind_mass_msun += comp.m_eject_msun;
  } else {
    out_event.sn_mass_msun += comp.m_eject_msun;
  }
  out_event.total_energy_erg += comp.e_total_erg;
  out_event.ejecta_metal_msun += comp.m_metal_msun;
  out_event.ejecta_h_msun += comp.m_h_msun;
  out_event.ejecta_he_msun += comp.m_he_msun;
  e_kin_natural_sum += comp.e_kinetic_natural_erg;

  const double mproj = static_cast<double>(star.ReturnBirthMass());
  const int snia_ch = static_cast<int>(star.GetSNIaChannelValue());
  for (std::size_t ci = 0; ci < yield_channels.size(); ++ci) {
    out_event.channel_yields_msun[ci] += ResolveChannelYieldMassMsun(
        yield_channels[ci], comp, mproj, snia_ch, rproc_scale, params, chem_cfg);
  }
}

// Uniformly rescales comp mass/metal/element yields [Msun] when m_eject_msun exceeds
// max_mass_msun, outputting out_rprocess_scale so CCSN r-process yields remain proportional.
void ClampComponentYieldsToMassBudget(RawComponentYields &comp, double max_mass_msun,
                                      double &out_rprocess_scale) noexcept {
  out_rprocess_scale = 1.0;
  if (!(comp.m_eject_msun > max_mass_msun)) {
    return;
  }
  const double scale =
      (max_mass_msun > 0.0 && comp.m_eject_msun > 0.0) ? (max_mass_msun / comp.m_eject_msun) : 0.0;
  ScaleComponentYields(comp, scale);
  out_rprocess_scale = scale;
}

}  // namespace

// Builds deduplicated ordered list of baryon tracer fields receiving individual-star yields,
// always starting with Metallicity (plus SNColour when PopIIISupernovaUseColour != 0).
std::vector<field_type> BuildIndividualStarYieldChannels() {
  const auto &cfg = enzo::chem::GlobalConfig();
  std::vector<field_type> channels;
  channels.reserve(32);
  channels.push_back(Metallicity);
  if (PopIIISupernovaUseColour != 0) {
    channels.push_back(SNColour);
  }
  enzo::chem::ForEachChemicalTracerField(
      cfg, MultiMetals, /*for_particles=*/false, [&](field_type ft) {
        if (std::find(channels.begin(), channels.end(), ft) == channels.end()) {
          channels.push_back(ft);
        }
      });
  if (enzo::dust::IsCoupledDustEnabled()) {
    for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
      const auto ft = static_cast<field_type>(CoupledDustBase + di);
      if (std::find(channels.begin(), channels.end(), ft) == channels.end()) {
        channels.push_back(ft);
      }
    }
  }
  return channels;
}

// Computes the individual-star feedback radius in code length units from feedback_radius_pc or
// feedback_stencil_size * star_level_dx, floored at 0.5 * star_level_dx.
Real ComputeIndividualStarFeedbackRadiusCode(Real star_level_dx, Real length_units) noexcept {
  const auto &params = GlobalIndividualStarParams();
  Real r_code = static_cast<Real>(0);
  if (params.feedback_radius_pc > static_cast<Real>(0)) {
    r_code = static_cast<Real>(static_cast<double>(params.feedback_radius_pc) * pc_cm /
                               static_cast<double>(length_units));
  } else {
    r_code = params.feedback_stencil_size * star_level_dx;
  }
  return std::max(r_code, static_cast<Real>(0.5) * star_level_dx);
}

// Returns feedback radius in code length units: classic PopIIISupernovaRadius (floored at
// 3.5 * star_level_dx) for single Pop III stars and classic-origin NS binaries, otherwise
// delegates to ComputeIndividualStarFeedbackRadiusCode.
Real ComputeMultiElementFeedbackRadiusCode(const Star &star, Real star_level_dx,
                                           Real length_units) noexcept {
  const int abs_t = enzo::abs(static_cast<int>(star.GetTypeValue()));
  const bool use_classic_pop3_radius =
      (abs_t == PARTICLE_TYPE_SINGLE_STAR) ||
      (abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY && star.GetOriginIndividualStarValue() == 0U);
  if (use_classic_pop3_radius) {
    const Real r_pc = static_cast<Real>(static_cast<double>(PopIIISupernovaRadius) * pc_cm /
                                        static_cast<double>(length_units));
    return std::max(r_pc, static_cast<Real>(3.5) * star_level_dx);
  }
  return ComputeIndividualStarFeedbackRadiusCode(star_level_dx, length_units);
}

// Evaluates all active feedback components for one star and advances its mass/state once.
//
// Purpose & Pipeline Role:
//   Central host-side driver for multi-element individual-star winds/AGB, CCSN, W7 SNIa,
//   Pop III SN/PISN, NSM, and classic Pop III SUPERNOVA events. Returns true when nonzero mass
//   or energy is emitted in out_event for grid deposition by the caller.
//
// Governing Physics & Kinematics:
//   - Combines wind/AGB, SNII, SNIa (1.38 Msun W7), Pop III, and NSM yield components in Msun
//     and erg; classic Pop III and classic-origin NS binaries inject purely thermal energy.
//   - Individual-star feedback kinematics mode supports thermal (0), Simpson et al. (2015)
//     smooth radius-dependent split clamp(R_fb / (R_fb + 4.5 pc), 0.10, 0.50) (1), or fixed
//     kinetic fraction (2).
//
// Algorithm Steps:
//   Step 1: Verify feedback eligibility and collectively loaded PARSEC / yield tables.
//   Step 2: Resolve feedback radius, output channel vector, and final-dump flags (WD / DC).
//   Step 3: Evaluate wind/AGB component (forcing residual dump before SN or post-lifetime).
//   Step 4: Evaluate terminal event (SNII, SNIa, Pop III/binary SN, NSM) and binary remnants.
//   Step 5: Partition kinetic energy fraction, commit mass/counters once, and validate totals.
//
// Preconditions & Conservation Invariants:
//   Host-only; PARSEC and StellarYieldTableSet must already be loaded collectively. Updates
//   mass and cumulative ejection counters exactly once per call and validates cumulative totals
//   via CheckIndividualStarMassEjectionValidity.
bool EvaluateAndAdvanceIndividualStarFeedback(Star &star, FLOAT time_now, Real dt_code,
                                              Real star_level_dx,
                                              [[maybe_unused]] Real density_units,
                                              Real length_units, Real time_units,
                                              [[maybe_unused]] Real velocity_units,
                                              const std::vector<field_type> &yield_channels,
                                              IndividualStarFeedbackEvent &out_event) {
  // Step 1: Check feedback eligibility and confirm required stellar tables are loaded.
  out_event = IndividualStarFeedbackEvent{};
  const int fb = star.ReturnFeedbackFlag();
  const int abs_t = enzo::abs(static_cast<int>(star.GetTypeValue()));
  const bool is_classic_pop3_sn = (fb == SUPERNOVA && abs_t == PARTICLE_TYPE_SINGLE_STAR);
  if (!IsMultiElementStarFeedbackFlag(fb) && !is_classic_pop3_sn) {
    return false;
  }

  const auto &params = GlobalIndividualStarParams();
  const auto &chem_cfg = enzo::chem::GlobalConfig();

  if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR && !ParsecZamsTable::instance().is_loaded()) {
    ENZO_FAIL(
        "EvaluateAndAdvanceIndividualStarFeedback: PARSEC table not loaded; "
        "EnsureIndividualStarTablesInitialized() must run collectively in "
        "StarParticleInitialize.\n");
  }
  if (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2 &&
      !StellarYieldTableSet::instance().is_loaded()) {
    ENZO_FAIL(
        "EvaluateAndAdvanceIndividualStarFeedback: IndividualStarYields.h5 not loaded; "
        "StellarYieldTableSet::ensure_loaded() must run collectively in StarParticleInitialize.\n");
  }

  // Step 2: Set feedback radius, channel buffer, and post-lifetime final wind-dump flags.
  out_event.radius_code = ComputeMultiElementFeedbackRadiusCode(star, star_level_dx, length_units);
  out_event.channel_yields_msun.assign(yield_channels.size(), 0.0);

  const double mproj = static_cast<double>(star.GetBirthMassValue());
  const double age_code = static_cast<double>(time_now - star.GetBirthTimeValue());
  const double life_code = static_cast<double>(star.GetLifetimeValue());
  const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);
  const bool is_wd_final_dump = (fb == INDIVIDUAL_STAR_STELLAR_WIND && age_code > life_code &&
                                 mproj >= static_cast<double>(params.wd_min_mass) &&
                                 mproj <= static_cast<double>(params.wd_max_mass));
  const bool is_dc_final_dump =
      (fb == INDIVIDUAL_STAR_STELLAR_WIND && age_code > life_code && params.stellar_winds != 0 &&
       mproj >= static_cast<double>(params.direct_collapse_threshold));
  const bool is_final_wind_dump = (is_wd_final_dump || is_dc_final_dump);

  // Step 3: Evaluate continuous wind/AGB loss (residual dump before SN or post-lifetime).
  double cur_mass = std::max(0.0, static_cast<double>(star.ReturnMass()));
  double e_kin_natural_sum = 0.0;
  bool any_sn = false;

  if (fb == INDIVIDUAL_STAR_STELLAR_WIND || fb == INDIVIDUAL_STAR_WIND_AND_SN) {
    const RawComponentYields w = ComputeWindComponent(
        star, time_now, dt_code, time_units,
        /*force_residual_dump=*/(fb == INDIVIDUAL_STAR_WIND_AND_SN || is_final_wind_dump), params,
        chem_cfg);
    if (w.m_eject_msun > 0.0 || w.e_total_erg > 0.0) {
      AccumulateEventComponent(star, w, /*is_wind_mass=*/true, /*rproc_scale=*/1.0, params,
                               chem_cfg, yield_channels, out_event, e_kin_natural_sum);
      cur_mass = std::max(0.0, cur_mass - w.m_eject_msun);
    }
    if (is_final_wind_dump) {
      if (follow_yields && cur_mass <= 0.0) {
        cur_mass = 1.0e-6;
      }
      out_event.completed_sn = true;
    }
  }

  // Step 4: Evaluate terminal explosion event (SNII, SNIa, Pop III/binary SN, or NSM).
  if (fb == INDIVIDUAL_STAR_SNII || fb == INDIVIDUAL_STAR_WIND_AND_SN) {
    RawComponentYields sn = ComputeCCSNComponent(star, cur_mass, params, chem_cfg);
    double rproc_scale = 1.0;
    ClampComponentYieldsToMassBudget(sn, cur_mass, rproc_scale);
    AccumulateEventComponent(star, sn, /*is_wind_mass=*/false, rproc_scale, params, chem_cfg,
                             yield_channels, out_event, e_kin_natural_sum);
    cur_mass = std::max(0.0, cur_mass - sn.m_eject_msun);
    out_event.completed_sn = true;
    any_sn = true;
  } else if (fb == INDIVIDUAL_STAR_SNIA) {
    // W7 Type Ia supernova injects 1.38 Msun (including mass donated by the implicit subgrid
    // binary companion; see README.individual_stars and star_particles.rst).
    const RawComponentYields ia = ComputeSNIaComponent(params, chem_cfg);
    AccumulateEventComponent(star, ia, /*is_wind_mass=*/false, /*rproc_scale=*/1.0, params,
                             chem_cfg, yield_channels, out_event, e_kin_natural_sum);
    cur_mass = 0.0;
    out_event.completed_sn = true;
    out_event.zero_remnant_mass = true;
    any_sn = true;
  } else if (fb == INDIVIDUAL_STAR_POPIIISN || is_classic_pop3_sn) {
    const auto bstage = static_cast<PopIIIBinaryStage>(star.GetBinaryStageValue());
    double active_mass = is_classic_pop3_sn ? static_cast<double>(star.GetMassValue())
                                            : static_cast<double>(star.ReturnBirthMass());
    if (bstage == PopIIIBinaryStage::kSecondaryAlive &&
        star.GetSecondaryBirthMassValue() > static_cast<Real>(0)) {
      active_mass = static_cast<double>(star.GetSecondaryBirthMassValue());
    } else if (bstage == PopIIIBinaryStage::kBothAlive &&
               star.GetBirthMassValue() > static_cast<Real>(0)) {
      active_mass = static_cast<double>(star.GetBirthMassValue());
    }
    RawComponentYields p3 =
        ComputePopIIISNComponent(star, active_mass, is_classic_pop3_sn, params, chem_cfg);
    if (!is_classic_pop3_sn && !star.HasBinaryState()) {
      double unused_rproc_scale = 1.0;
      ClampComponentYieldsToMassBudget(p3, cur_mass, unused_rproc_scale);
    }
    AccumulateEventComponent(star, p3, /*is_wind_mass=*/false, /*rproc_scale=*/1.0, params,
                             chem_cfg, yield_channels, out_event, e_kin_natural_sum);
    // Preserve exact pre-explosion progenitor mass in FinalMass for single classic PopIII
    // stars (which carry no sidecar) so Star::HitEndpoint can distinguish post-subtraction
    // PISN (Mass == 0) and CCSN remnants (0 < Mass < FinalMass) from legacy kSupernova stars.
    if (is_classic_pop3_sn && !star.HasBinaryState()) {
      star.AssignFinalMass(static_cast<Real>(cur_mass));
    }
    // Always subtract only this component's ejecta mass so a surviving companion or
    // primary BH mass is never wiped when a binary component undergoes PISN!
    cur_mass =
        (!star.HasBinaryState() && p3.is_pisn) ? 0.0 : std::max(0.0, cur_mass - p3.m_eject_msun);
    if (bstage == PopIIIBinaryStage::kBothAlive) {
      star.SetRemnantMass1(static_cast<Real>(p3.m_remnant_msun));
      star.SetPrimaryRemnantKind(static_cast<std::uint8_t>(p3.remnant_kind));
    } else if (bstage == PopIIIBinaryStage::kSecondaryAlive) {
      star.SetRemnantMass2(static_cast<Real>(p3.m_remnant_msun));
      star.SetSecondaryRemnantKind(static_cast<std::uint8_t>(p3.remnant_kind));
    }
    out_event.completed_sn = true;
    out_event.zero_remnant_mass =
        (!star.HasBinaryState() && p3.is_pisn) ||
        (bstage == PopIIIBinaryStage::kSecondaryAlive && p3.is_pisn &&
         star.GetPrimaryRemnantKindValue() == static_cast<std::uint8_t>(PopIIIRemnantKind::kNone));
    any_sn = true;
  } else if (fb == INDIVIDUAL_STAR_NSM) {
    const RawComponentYields nsm = ComputeNSMComponent(star, GlobalPopIIINSMParams(), chem_cfg);
    AccumulateEventComponent(star, nsm, /*is_wind_mass=*/false, /*rproc_scale=*/1.0, params,
                             chem_cfg, yield_channels, out_event, e_kin_natural_sum);
    cur_mass = std::max(0.0, cur_mass - nsm.m_eject_msun);
    out_event.completed_sn = true;
    out_event.zero_remnant_mass = false;
    any_sn = true;
  }

  // Step 5: Partition kinetic energy (then commit Star mass/counters once and validate):
  // classic PopIII and classic-origin NSBinary inject purely thermal energy
  // (kinetic_fraction = 0), whereas IndividualStar* and individual-origin NSBinary apply
  // IndividualStarFeedbackMode (0=thermal+star-frame, 1=Simpson+15, 2=fixed fraction).
  const bool force_classic_thermal =
      is_classic_pop3_sn ||
      (abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY && star.GetOriginIndividualStarValue() == 0U);
  const auto kin_mode = static_cast<IndividualStarFeedbackKinematics>(params.feedback_mode);
  if (!force_classic_thermal && out_event.ejecta_mass_msun > 0.0 &&
      out_event.total_energy_erg > 0.0) {
    if (kin_mode == IndividualStarFeedbackKinematics::kFixedKineticFraction) {
      out_event.kinetic_fraction =
          std::clamp(static_cast<double>(params.feedback_kinetic_fraction), 0.0, 1.0);
    } else if (kin_mode == IndividualStarFeedbackKinematics::kSimpson2015TerminalMomentum) {
      if (!any_sn) {
        out_event.kinetic_fraction =
            std::clamp(e_kin_natural_sum / out_event.total_energy_erg, 0.0, 1.0);
      } else {
        const double r_fb_pc =
            (static_cast<double>(out_event.radius_code) * static_cast<double>(length_units)) /
            pc_cm;
        // Smooth transition from thermal-dominated when R_fb << 4.5 pc (resolved Sedov phase)
        // to momentum-driven snowplow kinetic share when R_fb >= 4.5 pc (Simpson et al. 2015).
        out_event.kinetic_fraction = std::clamp(r_fb_pc / (r_fb_pc + 4.5), 0.10, 0.50);
      }
    }
  }

  // Update Star mass & cumulative ejection counters cleanly (only once per feedback step!).
  star.SetMass(static_cast<Real>(cur_mass));
  if (out_event.wind_mass_msun > 0.0) {
    star.AddWindMassEjected(static_cast<Real>(out_event.wind_mass_msun));
  }
  if (out_event.sn_mass_msun > 0.0) {
    star.AddSNMassEjected(static_cast<Real>(out_event.sn_mass_msun));
  }
  if (out_event.completed_sn) {
    star.SetFeedbackFlag(is_classic_pop3_sn ? DEATH : INDIVIDUAL_STAR_SN_COMPLETE);
    if (params.print_sn_stats != 0) {
      enzo::print(
          "IndividualStar SN: id={}, type={}, M_ej={:.4g} Msun, M_Z={:.4g} Msun, E={:.4g} erg\n",
          star.GetIDValue(), static_cast<int>(star.GetTypeValue()), out_event.sn_mass_msun,
          out_event.ejecta_metal_msun, out_event.total_energy_erg);
    }
  }

  CheckIndividualStarMassEjectionValidity(star);
  return (out_event.ejecta_mass_msun > 0.0 || out_event.total_energy_erg > 0.0);
}

// Post-step consistency guard comparing cumulative ejected wind and SN masses [Msun] for star
// against tabulated yield-table ceilings (tolerance 1.25 with surface_abundances, else 1.10,
// plus 1e-4 Msun floor). Fails via ENZO_VFAIL if cumulative ejection exceeds the budget.
// Skips unresolved pools; runs only when follow_stellar_yields != 0 and MultiMetals == 2.
void CheckIndividualStarMassEjectionValidity(const Star &star) {
  const int abs_t = enzo::abs(static_cast<int>(star.GetTypeValue()));
  if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED) {
    return;
  }
  const auto &chem_cfg = enzo::chem::GlobalConfig();
  if (chem_cfg.follow_stellar_yields == 0 || MultiMetals != 2 ||
      !StellarYieldTableSet::instance().is_loaded()) {
    return;
  }

  const auto &params = GlobalIndividualStarParams();
  const auto &yields = StellarYieldTableSet::instance();
  const double mproj = static_cast<double>(star.GetBirthMassValue());
  const double z_star = std::max(0.0, static_cast<double>(star.GetMetallicityValue()));
  const double agb_thr = static_cast<double>(params.agb_threshold);
  const bool extrap = (params.extrapolate_yields != 0);
  // Allow modest tolerance when surface-abundance adjustments are enabled.
  const double tol = (params.surface_abundances != 0) ? 1.25 : 1.10;

  double expected_wind = 0.0;
  double expected_sn = 0.0;
  if (star.IsPopIIIProgenitor()) {
    auto expected_pop3_comp_sn = [&](double mc) -> double {
      const bool is_t2 = (mc >= static_cast<double>(params.type2_lower_mass) &&
                          mc <= static_cast<double>(params.type2_upper_mass)) ||
                         IsTypeIIMass(mc);
      const bool is_pi = (mc >= static_cast<double>(params.pisn_lower_mass) &&
                          mc <= static_cast<double>(params.pisn_upper_mass)) ||
                         IsPISNMass(mc);
      if (is_pi) {
        return std::max(mc, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mc, 0.0, -1,
                                                          agb_thr, true));
      }
      if (is_t2) {
        return std::min(mc, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mc, 0.0, -1,
                                                          agb_thr, true));
      }
      return 0.0;
    };
    // Sum expected SN mass across primary, optional secondary, and NSM binary ejecta.
    expected_sn = expected_pop3_comp_sn(mproj);
    if (star.GetSecondaryBirthMassValue() > static_cast<Real>(0)) {
      expected_sn += expected_pop3_comp_sn(static_cast<double>(star.GetSecondaryBirthMassValue()));
    }
    const auto bstage = static_cast<PopIIIBinaryStage>(star.GetBinaryStageValue());
    if (abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY || bstage == PopIIIBinaryStage::kNSBinary ||
        bstage == PopIIIBinaryStage::kMergedOrDead) {
      expected_sn += std::max(0.0, static_cast<double>(GlobalPopIIINSMParams().ejecta_mass_msun));
    }
  } else if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_WD) {
    expected_wind = yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB, mproj, z_star,
                                                  -1, agb_thr, extrap);
    expected_sn = enzo::chem::SNIaW7YieldMsun(-1);
  } else {
    expected_wind = yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB, mproj, z_star,
                                                  -1, agb_thr, extrap);
    if (mproj >= static_cast<double>(params.snii_mass_cutoff) &&
        mproj < static_cast<double>(params.direct_collapse_threshold)) {
      expected_sn = yields.interpolate_yield_msun(YieldTableKind::kCoreCollapseSN, mproj, z_star,
                                                  -1, agb_thr, extrap);
    }
  }

  // Abort if either cumulative ejected wind or SN mass exceeds tolerance * table ceiling.
  const double wind_ej = static_cast<double>(star.GetWindMassEjectedValue());
  const double sn_ej = static_cast<double>(star.GetSNMassEjectedValue());
  if (wind_ej > tol * expected_wind + 1.0e-4) {
    ENZO_VFAIL(
        "CheckIndividualStarMassEjectionValidity: PINT={} wind_ejected={:.6e} Msun exceeds "
        "table limit {:.6e} Msun (M_birth={:.3f}, Z={:.4e}).",
        star.GetIDValue(), wind_ej, expected_wind, mproj, z_star);
  }
  if (sn_ej > tol * expected_sn + 1.0e-4) {
    ENZO_VFAIL(
        "CheckIndividualStarMassEjectionValidity: PINT={} sn_ejected={:.6e} Msun exceeds "
        "table limit {:.6e} Msun (M_birth={:.3f}, Z={:.4e}).",
        star.GetIDValue(), sn_ej, expected_sn, mproj, z_star);
  }
}

}  // namespace enzo::star
