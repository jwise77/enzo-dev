/***********************************************************************
/
/  COUPLED TWO-SIZE ISM DUST CONFIGURATION, VALIDATION, & INITIALIZATION
/
************************************************************************/

#include "cooling/CoupledDust.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "EnzoChemicalRegistry.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "EnzoProblemInitHelpers.h"
#include "ErrorExceptions.h"
#include "GrackleSupport.h"
#include "cooling/RateCoolTypes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

int FindField(int f, int farray[], int n);

namespace enzo {
namespace dust {

CoupledDustParams &GlobalCoupledDustParams() noexcept {
  static CoupledDustParams params;
  return params;
}

bool IsCoupledDustEnabled() noexcept {
  return GlobalCoupledDustParams().enabled != 0;
}

void ResetCoupledDustDefaults() noexcept {
  GlobalCoupledDustParams() = CoupledDustParams{};
}

// Parses all CoupledDust* runtime parameters from line into p; returns match count.
int ReadCoupledDustParam(const char *line, CoupledDustParams &p) {
  int ret = 0;
  ret += enzo::read_param(line, "CoupledDust", p.enabled);
  ret += enzo::read_param(line, "CoupledDustSmallRadius", p.a_small);
  ret += enzo::read_param(line, "CoupledDustLargeRadius", p.a_large);
  ret += enzo::read_param(line, "CoupledDustStickingProbability", p.sticking_prob);
  ret += enzo::read_param(line, "CoupledDustAccretion", p.enable_accretion);
  ret += enzo::read_param(line, "CoupledDustSputtering", p.enable_sputtering);
  ret += enzo::read_param(line, "CoupledDustShattering", p.enable_shattering);
  ret += enzo::read_param(line, "CoupledDustCoagulation", p.enable_coagulation);
  ret += enzo::read_param(line, "CoupledDustClumping", p.enable_clumping);
  ret += enzo::read_param(line, "CoupledDustCoupleDepletion", p.couple_depletion);
  ret += enzo::read_param(line, "CoupledDustCoupleH2", p.couple_h2);
  ret += enzo::read_param(line, "CoupledDustCouplePEHeat", p.couple_pe_heat);
  ret += enzo::read_param(line, "CoupledDustHabingG0", p.habing_g0);
  ret += enzo::read_param(line, "CoupledDustInitialDepletion", p.initial_depletion);
  ret += enzo::read_param(line, "CoupledDustInitialSmallFraction", p.initial_small_fraction);
  ret += enzo::read_param(line, "CoupledDustStellarCondensation", p.stellar_condensation);
  ret += enzo::read_param(line, "CoupledDustAGBCondensationCarbon", p.agb_cond_carbon);
  ret += enzo::read_param(line, "CoupledDustAGBCondensationSilicate", p.agb_cond_silicate);
  ret += enzo::read_param(line, "CoupledDustSNCondensationCarbon", p.sn_cond_carbon);
  ret += enzo::read_param(line, "CoupledDustSNCondensationSilicate", p.sn_cond_silicate);
  ret += enzo::read_param(line, "CoupledDustStellarSmallFraction", p.stellar_small_fraction);
  return ret;
}

// Validates CoupledDust parameters, checks native single-source solver prerequisites, and
// auto-registers C (6), O (8), Mg (12), Si (14), Fe (26) in chem_cfg before
// FinalizeChemicalRegistryConfig promotes MultiMetals.
void FinalizeCoupledDustConfig(enzo::chem::ChemicalRegistryConfig &chem_cfg, CoupledDustParams &p) {
  auto check_flag = [](const char *name, int v) {
    if (v != 0 && v != 1) {
      ENZO_VFAIL("{} = {} is invalid (expected 0 or 1).\n", name, v);
    }
  };
  check_flag("CoupledDust", p.enabled);
  if (p.enabled == 0) {
    return;
  }

  check_flag("CoupledDustAccretion", p.enable_accretion);
  check_flag("CoupledDustSputtering", p.enable_sputtering);
  check_flag("CoupledDustShattering", p.enable_shattering);
  check_flag("CoupledDustCoagulation", p.enable_coagulation);
  check_flag("CoupledDustClumping", p.enable_clumping);
  check_flag("CoupledDustCoupleDepletion", p.couple_depletion);
  check_flag("CoupledDustCoupleH2", p.couple_h2);
  check_flag("CoupledDustCouplePEHeat", p.couple_pe_heat);
  check_flag("CoupledDustStellarCondensation", p.stellar_condensation);

  if (!std::isfinite(static_cast<double>(p.a_small)) ||
      !std::isfinite(static_cast<double>(p.a_large)) || !(p.a_small > static_cast<Real>(0.0)) ||
      !(p.a_large > p.a_small)) {
    ENZO_VFAIL(
        "CoupledDust grain radii invalid: require finite 0 < CoupledDustSmallRadius ({:g}) < "
        "CoupledDustLargeRadius ({:g}).\n",
        p.a_small, p.a_large);
  }
  if (!std::isfinite(static_cast<double>(p.habing_g0))) {
    ENZO_VFAIL("CoupledDustHabingG0 = {:g} must be finite.\n", p.habing_g0);
  }
  if (!(p.sticking_prob > static_cast<Real>(0.0)) || !(p.sticking_prob <= static_cast<Real>(1.0))) {
    ENZO_VFAIL("CoupledDustStickingProbability = {:g} must lie in (0, 1].\n", p.sticking_prob);
  }
  auto check_unit_frac = [](const char *name, Real v) {
    if (!(v >= static_cast<Real>(0.0)) || !(v <= static_cast<Real>(1.0))) {
      ENZO_VFAIL("{} = {:g} must lie in [0, 1].\n", name, v);
    }
  };
  check_unit_frac("CoupledDustInitialDepletion", p.initial_depletion);
  check_unit_frac("CoupledDustInitialSmallFraction", p.initial_small_fraction);
  check_unit_frac("CoupledDustAGBCondensationCarbon", p.agb_cond_carbon);
  check_unit_frac("CoupledDustAGBCondensationSilicate", p.agb_cond_silicate);
  check_unit_frac("CoupledDustSNCondensationCarbon", p.sn_cond_carbon);
  check_unit_frac("CoupledDustSNCondensationSilicate", p.sn_cond_silicate);
  check_unit_frac("CoupledDustStellarSmallFraction", p.stellar_small_fraction);

  // Enforce native single-source C++/GPU chemistry solver prerequisites.
  if (MultiSpecies == 0 || RadiativeCooling == 0) {
    ENZO_FAIL(
        "CoupledDust = 1 requires MultiSpecies > 0 and RadiativeCooling = 1 (Enzo native "
        "single-source chemistry/cooling backend).\n");
  }
  if (MetalCooling == CEN_METAL_COOLING) {
    ENZO_FAIL(
        "CoupledDust = 1 is incompatible with MetalCooling == CEN_METAL_COOLING (requires "
        "native single-source C++/GPU chemistry/cooling backend).\n");
  }
  if (enzo::cooling::ForceLegacyFortranCooling()) {
    ENZO_FAIL(
        "CoupledDust = 1 is incompatible with ENZO_COOL_LEGACY_FORTRAN=1 (requires native "
        "single-source C++/GPU chemistry/cooling backend).\n");
  }
#ifdef USE_GRACKLE
  if (grackle_data != nullptr && grackle_data->use_grackle == TRUE) {
    ENZO_FAIL(
        "CoupledDust = 1 requires Enzo's native chemistry backend (use_grackle = 0); Grackle "
        "mode is not supported with CoupledDust.\n");
  }
#endif

  // Auto-register required dust-forming elements C (6), O (8), Mg (12), Si (14), Fe (26).
  static constexpr std::array<int, 5> kRequiredDustElements = {6, 8, 12, 14, 26};
  for (int z : kRequiredDustElements) {
    if (std::find(chem_cfg.atomic_numbers.begin(), chem_cfg.atomic_numbers.end(), z) ==
        chem_cfg.atomic_numbers.end()) {
      chem_cfg.atomic_numbers.push_back(z);
    }
  }
  if (p.initial_depletion > static_cast<Real>(0.0) && chem_cfg.scaled_solar_init == 0) {
    chem_cfg.scaled_solar_init = 1;
  }

  if (MyProcessorNumber == ROOT_PROCESSOR && debug) {
    enzo::print(stdout,
                "CoupledDust initialized: a_S={:g} um, a_L={:g} um, S={:g}, "
                "accretion={}, sputtering={}, shattering={}, coagulation={}, clumping={}, "
                "depletion={}, H2={}, PE={}, stellar_cond={}\n",
                p.a_small * static_cast<Real>(1.0e4), p.a_large * static_cast<Real>(1.0e4),
                p.sticking_prob, p.enable_accretion, p.enable_sputtering, p.enable_shattering,
                p.enable_coagulation, p.enable_clumping, p.couple_depletion, p.couple_h2,
                p.couple_pe_heat, p.stellar_condensation);
  }
}

void WriteCoupledDustParams(std::FILE *fptr, const CoupledDustParams &p) {
  if (fptr == nullptr) {
    return;
  }
  enzo::ParamSection sec(fptr, "Coupled Two-Size ISM Dust Solver");
  sec.write("CoupledDust", p.enabled);
  if (p.enabled == 0) {
    return;
  }
  sec.write("CoupledDustSmallRadius", p.a_small);
  sec.write("CoupledDustLargeRadius", p.a_large);
  sec.write("CoupledDustStickingProbability", p.sticking_prob);
  sec.write("CoupledDustAccretion", p.enable_accretion);
  sec.write("CoupledDustSputtering", p.enable_sputtering);
  sec.write("CoupledDustShattering", p.enable_shattering);
  sec.write("CoupledDustCoagulation", p.enable_coagulation);
  sec.write("CoupledDustClumping", p.enable_clumping);
  sec.write("CoupledDustCoupleDepletion", p.couple_depletion);
  sec.write("CoupledDustCoupleH2", p.couple_h2);
  sec.write("CoupledDustCouplePEHeat", p.couple_pe_heat);
  sec.write("CoupledDustHabingG0", p.habing_g0);
  sec.write("CoupledDustInitialDepletion", p.initial_depletion);
  sec.write("CoupledDustInitialSmallFraction", p.initial_small_fraction);
  sec.write("CoupledDustStellarCondensation", p.stellar_condensation);
  sec.write("CoupledDustAGBCondensationCarbon", p.agb_cond_carbon);
  sec.write("CoupledDustAGBCondensationSilicate", p.agb_cond_silicate);
  sec.write("CoupledDustSNCondensationCarbon", p.sn_cond_carbon);
  sec.write("CoupledDustSNCondensationSilicate", p.sn_cond_silicate);
  sec.write("CoupledDustStellarSmallFraction", p.stellar_small_fraction);
}

void AppendCoupledDustToSchema(enzo::init::FieldSchema &schema, const CoupledDustParams &p) {
  if (p.enabled == 0) {
    return;
  }
  for (int i = 0; i < kNumCoupledDustSpecies; ++i) {
    const field_type ft = static_cast<field_type>(CoupledDustBase + i);
    schema.add_unique(ft, enzo::chem::BaryonFieldLabel(ft));
  }
}

// Initializes the 6 coupled dust fields on host-resident grid g in code mass-density units.
// Syncs kBaryons to host via RequireOnHost(kReadWrite). When initial_depletion > 0, locks
// fraction initial_depletion of seeded C, O, Mg, Si, Fe stoichiometrically into small/large
// carbon, Mg2SiO4, and Fe2SiO4 dust and deducts exact locked elemental masses from gas-phase
// element densities while keeping Metallicity invariant. Idempotent on repeated calls by
// folding any pre-existing solid-phase C/O/Mg/Si/Fe above the tiny_number floor back into the
// total elemental budget before computing condensation.
void InitializeGridCoupledDustFields(grid &g, const CoupledDustParams &p) {
  if (p.enabled == 0) {
    return;
  }
  const int nbf = g.ReturnNumberOfBaryonFields();
  if (nbf <= 0) {
    return;
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  int ft_arr[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  g.ReturnFieldType(ft_arr);

  const int dens_num = FindField(Density, ft_arr, nbf);
  if (dens_num < 0 || g.AccessBaryonField(dens_num) == nullptr) {
    return;
  }
  const Real *dens = g.AccessBaryonField(dens_num);
  const int size = g.GetGridSize();

  Real *dust_ptrs[kNumCoupledDustSpecies] = {};
  bool all_dust_present = true;
  for (int i = 0; i < kNumCoupledDustSpecies; ++i) {
    const int slot = FindField(static_cast<field_type>(CoupledDustBase + i), ft_arr, nbf);
    if (slot < 0 || g.AccessBaryonField(slot) == nullptr) {
      all_dust_present = false;
    } else {
      dust_ptrs[i] = g.AccessBaryonField(slot);
    }
  }
  if (!all_dust_present) {
    for (int i = 0; i < kNumCoupledDustSpecies; ++i) {
      if (dust_ptrs[i] != nullptr) {
        for (int idx = 0; idx < size; ++idx) {
          dust_ptrs[i][idx] = dens[idx] * static_cast<Real>(tiny_number);
        }
      }
    }
    return;
  }

  const int idx_c = FindField(enzo::chem::primary_element_field(6), ft_arr, nbf);
  const int idx_o = FindField(enzo::chem::primary_element_field(8), ft_arr, nbf);
  const int idx_mg = FindField(enzo::chem::primary_element_field(12), ft_arr, nbf);
  const int idx_si = FindField(enzo::chem::primary_element_field(14), ft_arr, nbf);
  const int idx_fe = FindField(enzo::chem::primary_element_field(26), ft_arr, nbf);
  const int idx_met = FindField(Metallicity, ft_arr, nbf);

  const bool has_core_elems = (idx_c >= 0 && g.AccessBaryonField(idx_c) != nullptr) &&
                              (idx_o >= 0 && g.AccessBaryonField(idx_o) != nullptr) &&
                              (idx_mg >= 0 && g.AccessBaryonField(idx_mg) != nullptr) &&
                              (idx_fe >= 0 && g.AccessBaryonField(idx_fe) != nullptr);

  if (!(p.initial_depletion > static_cast<Real>(0.0)) || !has_core_elems) {
    for (int i = 0; i < kNumCoupledDustSpecies; ++i) {
      for (int idx = 0; idx < size; ++idx) {
        dust_ptrs[i][idx] = dens[idx] * static_cast<Real>(tiny_number);
      }
    }
    return;
  }

  Real *c_ptr = g.AccessBaryonField(idx_c);
  Real *o_ptr = g.AccessBaryonField(idx_o);
  Real *mg_ptr = g.AccessBaryonField(idx_mg);
  Real *fe_ptr = g.AccessBaryonField(idx_fe);
  Real *si_ptr = (idx_si >= 0) ? g.AccessBaryonField(idx_si) : nullptr;
  const Real *met_ptr = (idx_met >= 0) ? g.AccessBaryonField(idx_met) : nullptr;

  std::vector<const Real *> tracked_gas_metals;
  if (si_ptr == nullptr && met_ptr != nullptr) {
    for (int f = 0; f < nbf; ++f) {
      if (enzo::chem::is_primary_element_density(ft_arr[f]) &&
          enzo::chem::element_atomic_number(ft_arr[f]) >= 3 && g.AccessBaryonField(f) != nullptr) {
        tracked_gas_metals.push_back(g.AccessBaryonField(f));
      }
    }
  }

  const double fd = std::clamp(static_cast<double>(p.initial_depletion), 0.0, 1.0);
  const double f_small = std::clamp(static_cast<double>(p.initial_small_fraction), 0.0, 1.0);
  const double f_large = 1.0 - f_small;

  for (int idx = 0; idx < size; ++idx) {
    const Real rho = dens[idx];
    const Real floor_val = rho * static_cast<Real>(tiny_number);
    const Real floor_thresh = static_cast<Real>(2.0) * floor_val;

    // Reconstruct pre-depletion elemental totals by folding back any pre-existing dust mass
    // above the tiny_number initialization floor, making repeated calls idempotent.
    auto existing_dust = [&](int k) -> double {
      const Real v = dust_ptrs[k][idx];
      return (v > floor_thresh) ? static_cast<double>(v) : 0.0;
    };
    const double prev_d_c = existing_dust(0) + existing_dust(1);
    const double prev_d_mg = existing_dust(2) + existing_dust(3);
    const double prev_d_fe = existing_dust(4) + existing_dust(5);
    const double prev_d_tot = prev_d_c + prev_d_mg + prev_d_fe;
    const double locked_o =
        prev_d_mg * static_cast<double>(kOInMgSil) + prev_d_fe * static_cast<double>(kOInFeSil);
    const double locked_mg = prev_d_mg * static_cast<double>(kMgInMgSil);
    const double locked_si =
        prev_d_mg * static_cast<double>(kSiInMgSil) + prev_d_fe * static_cast<double>(kSiInFeSil);
    const double locked_fe = prev_d_fe * static_cast<double>(kFeInFeSil);

    auto gas_plus_locked = [&](Real gas_val, double locked_val) -> double {
      const double g_val = (locked_val > 0.0 && gas_val <= floor_thresh)
                               ? 0.0
                               : std::max(0.0, static_cast<double>(gas_val));
      return g_val + locked_val;
    };

    const double rho_c0 = gas_plus_locked(c_ptr[idx], prev_d_c);
    const double rho_o0 = gas_plus_locked(o_ptr[idx], locked_o);
    const double rho_mg0 = gas_plus_locked(mg_ptr[idx], locked_mg);
    const double rho_fe0 = gas_plus_locked(fe_ptr[idx], locked_fe);
    double rho_si0 = 0.0;
    if (si_ptr != nullptr) {
      rho_si0 = gas_plus_locked(si_ptr[idx], locked_si);
    } else if (met_ptr != nullptr) {
      double sum_g = 0.0;
      for (const Real *mp : tracked_gas_metals) {
        sum_g += std::max(0.0, static_cast<double>(mp[idx]));
      }
      rho_si0 = std::max(0.0, static_cast<double>(met_ptr[idx]) - sum_g - prev_d_tot) + locked_si;
    }

    const StoichiometricCondensationResult cond =
        ComputeStoichiometricCondensation(rho_c0, rho_o0, rho_mg0, rho_si0, rho_fe0, fd, fd);

    c_ptr[idx] = enzo::max(floor_val, static_cast<Real>(std::max(0.0, rho_c0 - cond.consumed_C)));
    o_ptr[idx] = enzo::max(floor_val, static_cast<Real>(std::max(0.0, rho_o0 - cond.consumed_O)));
    mg_ptr[idx] =
        enzo::max(floor_val, static_cast<Real>(std::max(0.0, rho_mg0 - cond.consumed_Mg)));
    fe_ptr[idx] =
        enzo::max(floor_val, static_cast<Real>(std::max(0.0, rho_fe0 - cond.consumed_Fe)));
    if (si_ptr != nullptr) {
      si_ptr[idx] =
          enzo::max(floor_val, static_cast<Real>(std::max(0.0, rho_si0 - cond.consumed_Si)));
    }

    dust_ptrs[0][idx] = enzo::max(floor_val, static_cast<Real>(cond.d_C * f_small));
    dust_ptrs[1][idx] = enzo::max(floor_val, static_cast<Real>(cond.d_C * f_large));
    dust_ptrs[2][idx] = enzo::max(floor_val, static_cast<Real>(cond.d_MgSil * f_small));
    dust_ptrs[3][idx] = enzo::max(floor_val, static_cast<Real>(cond.d_MgSil * f_large));
    dust_ptrs[4][idx] = enzo::max(floor_val, static_cast<Real>(cond.d_FeSil * f_small));
    dust_ptrs[5][idx] = enzo::max(floor_val, static_cast<Real>(cond.d_FeSil * f_large));
  }
}

}  // namespace dust
}  // namespace enzo
