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
#include "particles/RankStarChemicalTable.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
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
  bool is_wind = false;
  bool is_agb_wind = false;
  bool is_pop3 = false;
  bool is_pisn = false;
  bool is_ccsn = false;
  bool is_snia = false;
};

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

    // Fix donor PR #233 sign bug (`if (mass_change > metal_mass)` wiped positive enrichments!):
    // clamp only negative adjustments so individual element yield never drops below zero.
    if (comp.elem_msun[static_cast<std::size_t>(z)] + mass_change < 0.0) {
      mass_change = -comp.elem_msun[static_cast<std::size_t>(z)];
    }

    comp.elem_msun[static_cast<std::size_t>(z)] += mass_change;
    dm_total += mass_change;
  }

  comp.m_metal_msun = std::max(0.0, comp.m_metal_msun + dm_total);
  comp.m_eject_msun = std::max(0.0, comp.m_eject_msun + dm_total);
}

void FinalizePrimordialHHePartition(bool follow_yields, RawComponentYields &comp) noexcept {
  if (!(comp.m_eject_msun > 0.0)) {
    comp.m_h_msun = 0.0;
    comp.m_he_msun = 0.0;
    return;
  }
  if (comp.is_snia) {
    // Chandrasekhar CO white dwarf explosion ejects pure metals (0 H, 0 He).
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

RawComponentYields ComputeWindComponent(const Star &star, FLOAT time_now, Real dt_code,
                                        Real time_units, bool force_residual_dump,
                                        const IndividualStarParams &params,
                                        const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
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

    const double scale = (m_wind_tot > 0.0) ? (dm_wind / m_wind_tot) : 0.0;
    out.m_eject_msun = dm_wind;
    out.m_metal_msun =
        0.9999 * scale *
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB, mproj,
                                                    z_star, 0, agb_thr, extrap));
    out.elem_msun[1] =
        0.9999 * scale *
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB, mproj,
                                                    z_star, 1, agb_thr, extrap));
    out.elem_msun[2] =
        0.9999 * scale *
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB, mproj,
                                                    z_star, 2, agb_thr, extrap));
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        out.elem_msun[static_cast<std::size_t>(z)] =
            0.9999 * scale *
            std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kStellarWindOrAGB, mproj,
                                                        z_star, z, agb_thr, extrap));
      }
    }
    ApplySurfaceAbundanceReturn(star, out.is_agb_wind, params, chem_cfg, out);
    if (out.m_eject_msun > static_cast<double>(star.GetMassValue())) {
      const double clamp_s = static_cast<double>(star.GetMassValue()) / out.m_eject_msun;
      out.m_eject_msun *= clamp_s;
      out.m_metal_msun *= clamp_s;
      for (double &v : out.elem_msun) {
        v *= clamp_s;
      }
    }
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
    const auto &yields = StellarYieldTableSet::instance();
    const bool extrap = (params.extrapolate_yields != 0);
    const double agb_thr = static_cast<double>(params.agb_threshold);
    out.m_eject_msun =
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kCoreCollapseSN, mproj, z_star,
                                                    -1, agb_thr, extrap));
    out.m_metal_msun =
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kCoreCollapseSN, mproj, z_star,
                                                    0, agb_thr, extrap));
    out.elem_msun[1] =
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kCoreCollapseSN, mproj, z_star,
                                                    1, agb_thr, extrap));
    out.elem_msun[2] =
        std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kCoreCollapseSN, mproj, z_star,
                                                    2, agb_thr, extrap));
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        out.elem_msun[static_cast<std::size_t>(z)] =
            std::max(0.0, yields.interpolate_yield_msun(YieldTableKind::kCoreCollapseSN, mproj,
                                                        z_star, z, agb_thr, extrap));
      }
    }
    ApplySurfaceAbundanceReturn(star, /*is_agb_wind=*/false, params, chem_cfg, out);
  } else {
    out.m_eject_msun =
        std::max(0.0, static_cast<double>(StarMassEjectionFraction) * remaining_star_mass_msun);
    out.m_metal_msun =
        std::min(out.m_eject_msun, static_cast<double>(StarMetalYield) * out.m_eject_msun +
                                       z_star * out.m_eject_msun);
  }

  out.e_total_erg = (params.supernova_energy < static_cast<Real>(0))
                        ? (out.m_eject_msun * SolarMass *
                           static_cast<double>(StarEnergyToThermalFeedback) * clight * clight)
                        : (static_cast<double>(params.supernova_energy) * 1.0e51);
  out.e_kinetic_natural_erg = out.e_total_erg;
  FinalizePrimordialHHePartition(follow_yields, out);
  return out;
}

RawComponentYields ComputeSNIaComponent(const IndividualStarParams &params,
                                        const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_snia = true;

  out.m_eject_msun = enzo::chem::SNIaW7YieldMsun(-1);
  out.m_metal_msun = enzo::chem::SNIaW7YieldMsun(0);
  if (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2) {
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        out.elem_msun[static_cast<std::size_t>(z)] = enzo::chem::SNIaW7YieldMsun(z);
      }
    }
  }
  out.e_total_erg = (params.supernova_energy < static_cast<Real>(0))
                        ? (out.m_eject_msun * SolarMass *
                           static_cast<double>(StarEnergyToThermalFeedback) * clight * clight)
                        : (static_cast<double>(params.supernova_energy) * 1.0e51);
  out.e_kinetic_natural_erg = out.e_total_erg;
  FinalizePrimordialHHePartition(true, out);
  return out;
}

RawComponentYields ComputePopIIISNComponent(const Star &star, const IndividualStarParams &params,
                                            const enzo::chem::ChemicalRegistryConfig &chem_cfg) {
  RawComponentYields out{};
  out.elem_msun.fill(0.0);
  out.is_pop3 = true;

  const double mproj = static_cast<double>(star.ReturnBirthMass());
  const bool is_type2 = (mproj >= static_cast<double>(params.type2_lower_mass) &&
                         mproj <= static_cast<double>(params.type2_upper_mass));
  const bool is_pisn = (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                        mproj <= static_cast<double>(params.pisn_upper_mass));
  if (!is_type2 && !is_pisn) {
    return out;
  }
  out.is_pisn = is_pisn;
  out.is_ccsn = is_type2;

  const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);
  if (follow_yields) {
    const auto &yields = StellarYieldTableSet::instance();
    const double agb_thr = static_cast<double>(params.agb_threshold);
    out.m_eject_msun = std::max(
        0.0, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj, 0.0, -1, agb_thr,
                                           /*allow_mass_extrapolation=*/true));
    out.m_metal_msun = std::max(
        0.0, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj, 0.0, 0, agb_thr,
                                           /*allow_mass_extrapolation=*/true));
    out.elem_msun[1] = std::max(
        0.0, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj, 0.0, 1, agb_thr,
                                           /*allow_mass_extrapolation=*/true));
    out.elem_msun[2] = std::max(
        0.0, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj, 0.0, 2, agb_thr,
                                           /*allow_mass_extrapolation=*/true));
    for (int z : chem_cfg.atomic_numbers) {
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        out.elem_msun[static_cast<std::size_t>(z)] = std::max(
            0.0, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj, 0.0, z, agb_thr,
                                               /*allow_mass_extrapolation=*/true));
      }
    }
    if (is_pisn) {
      // Heger & Woosley (2002) PISN tables (140 <= M <= 260 Msun) tabulate only the bare
      // helium core (M_He ~= (13/24)*(M_ZAMS - 20), H = 0). Because a PISN leaves zero
      // compact remnant, return the unprocessed primordial H+He outer envelope alongside
      // the He core so total gas + star mass is strictly conserved.
      const double m_star = std::max(0.0, static_cast<double>(star.GetMassValue()));
      if (m_star > out.m_eject_msun) {
        const double m_env = m_star - out.m_eject_msun;
        const double fh_raw = (CoolData.HydrogenFractionByMass > static_cast<Real>(0))
                                  ? static_cast<double>(CoolData.HydrogenFractionByMass)
                                  : 0.76;
        const double fh = std::clamp(fh_raw, 0.0, 1.0);
        out.elem_msun[1] += fh * m_env;
        out.elem_msun[2] += (1.0 - fh) * m_env;
        out.m_eject_msun = m_star;
      }
    }
  } else {
    out.m_eject_msun = is_pisn ? std::max(0.0, static_cast<double>(star.GetMassValue()))
                               : std::max(0.0, static_cast<double>(StarMassEjectionFraction) *
                                                   static_cast<double>(star.GetMassValue()));
    if (is_pisn) {
      out.m_metal_msun = std::max(0.0, (13.0 / 24.0) * (mproj - 20.0));
    } else {
      out.m_metal_msun = static_cast<double>(StarMetalYield) * out.m_eject_msun;
    }
  }

  if (is_type2) {
    out.e_total_erg = static_cast<double>(params.supernova_energy) * 1.0e51;
  } else {
    if (params.pop3_pisn_energy < static_cast<Real>(0)) {
      const double he_core = (13.0 / 24.0) * (mproj - 20.0);
      out.e_total_erg = std::max(0.0, 5.0 + 1.304 * (he_core - 64.0)) * 1.0e51;
    } else {
      out.e_total_erg = static_cast<double>(params.pop3_pisn_energy) * 1.0e51;
    }
  }
  out.e_kinetic_natural_erg = out.e_total_erg;
  FinalizePrimordialHHePartition(follow_yields, out);
  return out;
}

void AccumulateComponentIntoChannels(const Star &star, const RawComponentYields &comp,
                                     const IndividualStarParams &params,
                                     const enzo::chem::ChemicalRegistryConfig &chem_cfg,
                                     const std::vector<field_type> &yield_channels,
                                     std::vector<double> &channel_yields_msun) {
  const double mproj = static_cast<double>(star.ReturnBirthMass());
  const int snia_ch = static_cast<int>(star.GetSNIaChannelValue());

  for (std::size_t ci = 0; ci < yield_channels.size(); ++ci) {
    const field_type ft = yield_channels[ci];
    if (ft == Metallicity) {
      channel_yields_msun[ci] += comp.m_metal_msun;
    } else if (enzo::chem::is_primary_element_density(ft)) {
      const int z = enzo::chem::element_atomic_number(ft);
      if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
        channel_yields_msun[ci] += comp.elem_msun[static_cast<std::size_t>(z)];
      }
    } else if (enzo::chem::is_pop3_element_density(ft)) {
      if (comp.is_pop3) {
        const int z = enzo::chem::element_atomic_number(ft);
        if (z >= 3 && z <= enzo::chem::kMaxAtomicNumber) {
          channel_yields_msun[ci] += comp.elem_msun[static_cast<std::size_t>(z)];
        }
      }
    } else if (ft == MetalAGBDensity) {
      if (comp.is_wind && comp.is_agb_wind) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalPopIIIDensity) {
      if (comp.is_pop3) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalPISNeDensity) {
      if (comp.is_pop3 && comp.is_pisn) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalWindIntermediateDensity) {
      if (comp.is_wind && !comp.is_agb_wind &&
          mproj <= static_cast<double>(params.direct_collapse_threshold)) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalWindMassiveDensity) {
      if (comp.is_wind && mproj > static_cast<double>(params.direct_collapse_threshold)) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalSNIIDensity) {
      if (!comp.is_wind && !comp.is_pop3 && comp.is_ccsn) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalSNIaDensity) {
      if (comp.is_snia) {
        if (chem_cfg.snia_model != 2 || snia_ch <= 0) {
          channel_yields_msun[ci] += comp.m_metal_msun;
        }
      }
    } else if (ft == MetalSNIaSChDensity) {
      if (comp.is_snia && chem_cfg.snia_model == 2 && snia_ch == 1) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalSNIaSDSDensity) {
      if (comp.is_snia && chem_cfg.snia_model == 2 && snia_ch == 2) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalSNIaHeRSDensity) {
      if (comp.is_snia && chem_cfg.snia_model == 2 && snia_ch == 3) {
        channel_yields_msun[ci] += comp.m_metal_msun;
      }
    } else if (ft == MetalRProcessDensity) {
      if (!comp.is_wind && !comp.is_pop3 && comp.is_ccsn &&
          mproj >= static_cast<double>(params.rprocess_min_mass) &&
          mproj <= static_cast<double>(params.rprocess_max_mass)) {
        channel_yields_msun[ci] += static_cast<double>(params.rprocess_mass);
      }
    }
  }
}

void ClampComponentYieldsToMassBudget(RawComponentYields &comp, double max_mass_msun,
                                      double &out_rprocess_scale) noexcept {
  out_rprocess_scale = 1.0;
  if (!(comp.m_eject_msun > max_mass_msun)) {
    return;
  }
  const double scale =
      (max_mass_msun > 0.0 && comp.m_eject_msun > 0.0) ? (max_mass_msun / comp.m_eject_msun) : 0.0;
  comp.m_eject_msun *= scale;
  comp.m_metal_msun *= scale;
  comp.m_h_msun *= scale;
  comp.m_he_msun *= scale;
  for (double &v : comp.elem_msun) {
    v *= scale;
  }
  out_rprocess_scale = scale;
}

}  // namespace

std::vector<field_type> BuildIndividualStarYieldChannels() {
  const auto &cfg = enzo::chem::GlobalConfig();
  std::vector<field_type> channels;
  channels.reserve(32);
  channels.push_back(Metallicity);
  enzo::chem::ForEachChemicalTracerField(cfg, MultiMetals, /*for_particles=*/false,
                                         [&](field_type ft) { channels.push_back(ft); });
  return channels;
}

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

bool EvaluateAndAdvanceIndividualStarFeedback(Star &star, FLOAT time_now, Real dt_code,
                                              Real star_level_dx,
                                              [[maybe_unused]] Real density_units,
                                              Real length_units, Real time_units,
                                              [[maybe_unused]] Real velocity_units,
                                              const std::vector<field_type> &yield_channels,
                                              IndividualStarFeedbackEvent &out_event) {
  out_event = IndividualStarFeedbackEvent{};
  const int fb = star.ReturnFeedbackFlag();
  if (fb < INDIVIDUAL_STAR_STELLAR_WIND || fb > INDIVIDUAL_STAR_POPIIISN) {
    return false;
  }

  const auto &params = GlobalIndividualStarParams();
  const auto &chem_cfg = enzo::chem::GlobalConfig();

  if (!ParsecZamsTable::instance().is_loaded()) {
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

  out_event.radius_code = ComputeIndividualStarFeedbackRadiusCode(star_level_dx, length_units);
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

  double cur_mass = std::max(0.0, static_cast<double>(star.ReturnMass()));
  double e_kin_natural_sum = 0.0;
  bool any_sn = false;

  if (fb == INDIVIDUAL_STAR_STELLAR_WIND || fb == INDIVIDUAL_STAR_WIND_AND_SN) {
    const RawComponentYields w = ComputeWindComponent(
        star, time_now, dt_code, time_units,
        /*force_residual_dump=*/(fb == INDIVIDUAL_STAR_WIND_AND_SN || is_final_wind_dump), params,
        chem_cfg);
    if (w.m_eject_msun > 0.0 || w.e_total_erg > 0.0) {
      out_event.ejecta_mass_msun += w.m_eject_msun;
      out_event.wind_mass_msun += w.m_eject_msun;
      out_event.total_energy_erg += w.e_total_erg;
      out_event.ejecta_metal_msun += w.m_metal_msun;
      out_event.ejecta_h_msun += w.m_h_msun;
      out_event.ejecta_he_msun += w.m_he_msun;
      e_kin_natural_sum += w.e_kinetic_natural_erg;
      AccumulateComponentIntoChannels(star, w, params, chem_cfg, yield_channels,
                                      out_event.channel_yields_msun);
      cur_mass = std::max(0.0, cur_mass - w.m_eject_msun);
    }
    if (is_final_wind_dump) {
      if (follow_yields && cur_mass <= 0.0) {
        cur_mass = 1.0e-6;
      }
      out_event.completed_sn = true;
    }
  }

  if (fb == INDIVIDUAL_STAR_SNII || fb == INDIVIDUAL_STAR_WIND_AND_SN) {
    RawComponentYields sn = ComputeCCSNComponent(star, cur_mass, params, chem_cfg);
    double rproc_scale = 1.0;
    ClampComponentYieldsToMassBudget(sn, cur_mass, rproc_scale);
    out_event.ejecta_mass_msun += sn.m_eject_msun;
    out_event.sn_mass_msun += sn.m_eject_msun;
    out_event.total_energy_erg += sn.e_total_erg;
    out_event.ejecta_metal_msun += sn.m_metal_msun;
    out_event.ejecta_h_msun += sn.m_h_msun;
    out_event.ejecta_he_msun += sn.m_he_msun;
    e_kin_natural_sum += sn.e_kinetic_natural_erg;
    const std::vector<double> ch_before = out_event.channel_yields_msun;
    AccumulateComponentIntoChannels(star, sn, params, chem_cfg, yield_channels,
                                    out_event.channel_yields_msun);
    if (rproc_scale < 1.0) {
      for (std::size_t ci = 0; ci < yield_channels.size(); ++ci) {
        if (yield_channels[ci] == MetalRProcessDensity) {
          out_event.channel_yields_msun[ci] =
              ch_before[ci] + rproc_scale * (out_event.channel_yields_msun[ci] - ch_before[ci]);
        }
      }
    }
    cur_mass = std::max(0.0, cur_mass - sn.m_eject_msun);
    out_event.completed_sn = true;
    any_sn = true;
  } else if (fb == INDIVIDUAL_STAR_SNIA) {
    // W7 Type Ia supernova injects 1.38 Msun (including mass donated by the implicit subgrid
    // binary companion; see README.individual_stars and star_particles.rst).
    const RawComponentYields ia = ComputeSNIaComponent(params, chem_cfg);
    out_event.ejecta_mass_msun += ia.m_eject_msun;
    out_event.sn_mass_msun += ia.m_eject_msun;
    out_event.total_energy_erg += ia.e_total_erg;
    out_event.ejecta_metal_msun += ia.m_metal_msun;
    out_event.ejecta_h_msun += ia.m_h_msun;
    out_event.ejecta_he_msun += ia.m_he_msun;
    e_kin_natural_sum += ia.e_kinetic_natural_erg;
    AccumulateComponentIntoChannels(star, ia, params, chem_cfg, yield_channels,
                                    out_event.channel_yields_msun);
    cur_mass = 0.0;
    out_event.completed_sn = true;
    out_event.zero_remnant_mass = true;
    any_sn = true;
  } else if (fb == INDIVIDUAL_STAR_POPIIISN) {
    RawComponentYields p3 = ComputePopIIISNComponent(star, params, chem_cfg);
    double unused_rproc_scale = 1.0;
    ClampComponentYieldsToMassBudget(p3, cur_mass, unused_rproc_scale);
    out_event.ejecta_mass_msun += p3.m_eject_msun;
    out_event.sn_mass_msun += p3.m_eject_msun;
    out_event.total_energy_erg += p3.e_total_erg;
    out_event.ejecta_metal_msun += p3.m_metal_msun;
    out_event.ejecta_h_msun += p3.m_h_msun;
    out_event.ejecta_he_msun += p3.m_he_msun;
    e_kin_natural_sum += p3.e_kinetic_natural_erg;
    AccumulateComponentIntoChannels(star, p3, params, chem_cfg, yield_channels,
                                    out_event.channel_yields_msun);
    cur_mass = p3.is_pisn ? 0.0 : std::max(0.0, cur_mass - p3.m_eject_msun);
    out_event.completed_sn = true;
    out_event.zero_remnant_mass = p3.is_pisn;
    any_sn = true;
  }

  // Feedback kinematics split (0 = pure thermal + star-frame momentum [default],
  // 1 = resolution-adaptive Simpson et al. 2015 blast momentum / kinetic winds,
  // 2 = fixed user kinetic fraction).
  const auto kin_mode = static_cast<IndividualStarFeedbackKinematics>(params.feedback_mode);
  if (out_event.ejecta_mass_msun > 0.0 && out_event.total_energy_erg > 0.0) {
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
    star.SetFeedbackFlag(INDIVIDUAL_STAR_SN_COMPLETE);
  }

  CheckIndividualStarMassEjectionValidity(star);
  return (out_event.ejecta_mass_msun > 0.0 || out_event.total_energy_erg > 0.0);
}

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
    const bool is_t2 = (mproj >= static_cast<double>(params.type2_lower_mass) &&
                        mproj <= static_cast<double>(params.type2_upper_mass));
    const bool is_pi = (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                        mproj <= static_cast<double>(params.pisn_upper_mass));
    if (is_pi) {
      expected_sn = std::max(mproj, yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj,
                                                                  0.0, -1, agb_thr, true));
    } else if (is_t2) {
      expected_sn =
          yields.interpolate_yield_msun(YieldTableKind::kPopIIISN, mproj, 0.0, -1, agb_thr, true);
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
