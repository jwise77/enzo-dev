/***********************************************************************
/
/  INITIALIZE CHEMICAL EVOLUTION & INDIVIDUAL-STAR FEEDBACK TEST
/
/  written by: Andrew Emerick (January 2016)
/  adapted to Enzo 4.0: RankParticleStore, RankStarChemicalTable,
/                       extensible Z=1..92 chemical element registry,
/                       and distributed multi-element feedback.
/
/  PURPOSE:
/    ProblemType = 260 (`ChemicalEvolutionTest`). Initializes a 3D gas
/    grid (uniform or spherical isothermal gas in an external NFW halo)
/    with arbitrary user-selected chemical element & source-channel
/    fields and deposits 0, 1, or N individual / Pop III star particles
/    with birth chemical abundance tags registered in
/    `RankStarChemicalTable`.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "macros_and_parameters.h"
#include "ErrorExceptions.h"
#include "EnzoChemicalRegistry.h"
#include "EnzoEOS.h"
#include "EnzoFormat.h"
#include "EnzoHydroConfig.h"
#include "EnzoParamIO.h"
#include "EnzoProblemInitHelpers.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);

namespace {

struct ChemicalEvolutionStarSpec {
  FLOAT pos[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  Real vel_kms[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real mass_msun = Real(25.0);
  Real secondary_mass_msun = Real(0.0);
  Real metallicity = Real(0.002);
  int particle_type = PARTICLE_TYPE_INDIVIDUAL_STAR;
  Real lifetime_myr = Real(-1.0);
};

struct ChemicalEvolutionTestConfig {
  int num_stars = 1;
  int gas_distribution = 0;  // 0: uniform, 1: spherical isothermal in NFW halo
  int refine_at_start = 1;
  int use_metals = 1;
  int scaled_solar_abundances = 1;

  Real gas_density_cgs = static_cast<Real>(mh);
  Real gas_temperature_k = Real(1.0e4);
  Real gas_metallicity = tiny_number;
  Real bg_gas_density_cgs = Real(-1.0);
  Real bg_gas_temperature_k = Real(-1.0);

  Real concentration = Real(10.0);
  Real halo_mass_msun = Real(1.0e11);
  Real gas_radius_code = Real(0.25);

  Real h_fraction = Real(0.75);
  Real hii_fraction = Real(1.00);
  Real heii_fraction = Real(0.00);
  Real heiii_fraction = Real(1.00);
  Real hm_fraction = Real(0.00);
  Real h2i_fraction = Real(0.00);
  Real h2ii_fraction = Real(0.00);
  Real d_to_h_ratio = Real(0.00);

  FLOAT star_pos[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  Real star_vel_kms[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real star_mass_msun = Real(25.0);
  Real star_secondary_mass_msun = Real(0.0);
  Real star_metallicity = Real(0.002);
  int star_type = PARTICLE_TYPE_INDIVIDUAL_STAR;
  Real star_lifetime_myr = Real(-1.0);
  std::string star_file = "ChemicalEvolutionTest.inits";

  std::vector<double> species_fractions;
  bool has_species_fractions = false;
};

int FindFieldSlotOnGrid(grid &g, field_type target) noexcept {
  int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  const int nbf = g.ReturnNumberOfBaryonFields();
  g.ReturnFieldType(ft);
  return FindField(target, ft, nbf);
}

/*
 * Maps chemical tracer field_type enum values to 1-based atomic number out_z
 * (Z = 1..92) and flags Pop III stellar yield fields (out_pop3_set = true).
 */
bool DecodeElementFieldType(field_type ft, int &out_z, bool &out_pop3_set) noexcept {
  const int iv = static_cast<int>(ft);
  const int b1 = static_cast<int>(ElementDensityBase);
  const int e1 = static_cast<int>(ElementDensityMax);
  if (iv >= b1 && iv <= e1) {
    out_z = (iv - b1) + 1;
    out_pop3_set = false;
    return true;
  }
  const int b2 = static_cast<int>(PopIIIElementDensityBase);
  const int e2 = static_cast<int>(PopIIIElementDensityMax);
  if (iv >= b2 && iv <= e2) {
    out_z = (iv - b2) + 1;
    out_pop3_set = true;
    return true;
  }
  return false;
}

/*
 * Computes NFW virial radius out_r200_cgs (cm) and characteristic scale density
 * out_rho_s_cgs (g/cm^3) from halo_mass_msun (M_sun) and concentration at h = 0.70.
 */
void ComputeNFWHaloScaleCgs(Real halo_mass_msun, Real concentration, double &out_r200_cgs,
                            double &out_rho_s_cgs) noexcept {
  // Reference critical density rho_crit = 3 * H0^2 / (8 * pi * G) at h = 0.70.
  const double h0_cgs = 0.70 * hubble_100_s;
  const double rho_crit_cgs = (3.0 * h0_cgs * h0_cgs) / (8.0 * pi * GravConst);
  const double conc = static_cast<double>(concentration);
  const double m200_cgs = static_cast<double>(halo_mass_msun) * static_cast<double>(SolarMass);
  out_r200_cgs = std::cbrt(3.0 * m200_cgs / (4.0 * static_cast<double>(pi) * 200.0 * rho_crit_cgs));
  const double f_nfw = std::log(1.0 + conc) - conc / (1.0 + conc);
  out_rho_s_cgs =
      (f_nfw > 0.0) ? ((200.0 / 3.0) * rho_crit_cgs * conc * conc * conc / f_nfw) : rho_crit_cgs;
}

/*
 * Purpose: Populates baryon fields (hydro/MHD, primordial species, metallicity,
 * individual element tracers, and radiative-transfer rates) on a single grid g.
 *
 * Physics & Equations: Supports uniform gas (gas_distribution == 0) or a spherical
 * isothermal gas profile in hydrostatic equilibrium within an NFW halo potential
 * (gas_distribution == 1): rho(r) = rho_core * exp(-c_phi * (1 - ln(1 + x) / x)),
 * where x = r / r_s and c_phi = 4*pi*G*rho_s*r_s^2 * (0.6*m_H / (k_B*T)). Specific
 * internal energy uses mean molecular weight mu = 0.6 in code units.
 *
 * Algorithm Steps:
 *   Step 1: Apply field schema, allocate baryon arrays on owning rank, and resolve indices.
 *   Step 2: Initialize hydro state for uniform or NFW-confined isothermal sphere profile.
 *   Step 3: Zero MHD B/Phi fields and initialize MultiSpecies primordial chemistry.
 *   Step 4: Set Metallicity, chemical element tracers, and zero RT rate fields.
 *
 * Residency & Invariants: Executes only on the MPI rank owning g (returns SUCCESS
 * immediately on remote ranks). Enforces tiny_number * rho species positivity floors.
 */
int PopulateChemicalEvolutionBaryons(grid *g, const enzo::init::FieldSchema &schema,
                                     const ChemicalEvolutionTestConfig &cfg, Real gas_dens_code,
                                     Real gas_temp_code, Real bg_dens_code, Real bg_temp_code,
                                     Real dens_u, Real len_u, Real temp_u, Real time_u, Real vel_u,
                                     double mass_u, bool allocate_fields) {
  // Step 1: Apply field schema and allocate baryon storage on the owning MPI rank.
  if (g == nullptr) {
    return FAIL;
  }
  if (allocate_fields) {
    g->ApplyFieldSchema(schema);
  }
  if (g->ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }
  if (allocate_fields) {
    g->AllocateGrids();
  }

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*g, hf) == FAIL) {
    ENZO_FAIL("ChemicalEvolutionTest: Error in IdentifyGridHydroMHDFields.\n");
  }

  int rank = 3;
  int dims[MAX_DIMENSION] = {1, 1, 1};
  FLOAT gle[MAX_DIMENSION] = {};
  FLOAT gre[MAX_DIMENSION] = {};
  g->ReturnGridInfo(&rank, dims, gle, gre);
  const int size = dims[0] * dims[1] * dims[2];

  // Step 2: Populate hydro density and internal energy for the chosen gas profile.
  const Real gm1_mu = enzo::max((Gamma - Real(1.0)) * Real(0.6), Real(1.0e-6));
  const Real e_core = gas_temp_code / gm1_mu;
  const Real e_bg = bg_temp_code / gm1_mu;

  if (cfg.gas_distribution == 0) {
    for (int idx = 0; idx < size; ++idx) {
      enzo::init::WriteCellHydroMHDState(*g, hf, idx, gas_dens_code, e_core, Real(0.0), Real(0.0),
                                         Real(0.0));
    }
  } else if (cfg.gas_distribution == 1) {
    // Convert NFW halo scale radius and potential depth c_phi into code units.
    const double conc = static_cast<double>(cfg.concentration);
    double r200_cgs = 0.0;
    double rho_s_cgs = 0.0;
    ComputeNFWHaloScaleCgs(cfg.halo_mass_msun, cfg.concentration, r200_cgs, rho_s_cgs);
    const double r200_code = r200_cgs / static_cast<double>(len_u);
    const double rs_code = (conc > 0.0) ? (r200_code / conc) : r200_code;

    const double g_code = static_cast<double>(GravConst) * static_cast<double>(time_u) *
                          static_cast<double>(time_u) * static_cast<double>(dens_u);
    const double mp_code = static_cast<double>(mh) / mass_u;
    const double kb_code = static_cast<double>(kboltz) /
                           (mass_u * static_cast<double>(vel_u) * static_cast<double>(vel_u)) *
                           static_cast<double>(temp_u);
    const double rho_s_code = rho_s_cgs / static_cast<double>(dens_u);
    const double c_phi = (4.0 * static_cast<double>(pi) * g_code * rho_s_code * rs_code * rs_code) *
                         (0.6 * mp_code / (kb_code * static_cast<double>(gas_temp_code)));

    // Clamp minimum radius to 0.1 * dx to avoid the r = 0 NFW potential singularity.
    const double cx = 0.5 * static_cast<double>(DomainLeftEdge[0] + DomainRightEdge[0]);
    const double cy = 0.5 * static_cast<double>(DomainLeftEdge[1] + DomainRightEdge[1]);
    const double cz = 0.5 * static_cast<double>(DomainLeftEdge[2] + DomainRightEdge[2]);
    const double dx_min = 0.1 * static_cast<double>(g->GetCellWidth(0, 0));

    int idx = 0;
    for (int k = 0; k < dims[2]; ++k) {
      const double zc =
          static_cast<double>(g->GetCellLeftEdge(2, k) + FLOAT(0.5) * g->GetCellWidth(2, k));
      for (int j = 0; j < dims[1]; ++j) {
        const double yc =
            static_cast<double>(g->GetCellLeftEdge(1, j) + FLOAT(0.5) * g->GetCellWidth(1, j));
        for (int i = 0; i < dims[0]; ++i, ++idx) {
          const double xc =
              static_cast<double>(g->GetCellLeftEdge(0, i) + FLOAT(0.5) * g->GetCellWidth(0, i));
          const double r = std::max(
              dx_min,
              std::sqrt((xc - cx) * (xc - cx) + (yc - cy) * (yc - cy) + (zc - cz) * (zc - cz)));
          if (r < static_cast<double>(cfg.gas_radius_code) && rs_code > 0.0) {
            const double x = r / rs_code;
            const Real rho_cell =
                static_cast<Real>(static_cast<double>(gas_dens_code) *
                                  std::exp(-c_phi * (1.0 - std::log(1.0 + x) / x)));
            enzo::init::WriteCellHydroMHDState(*g, hf, idx, rho_cell, e_core, Real(0.0), Real(0.0),
                                               Real(0.0));
          } else {
            enzo::init::WriteCellHydroMHDState(*g, hf, idx, bg_dens_code, e_bg, Real(0.0),
                                               Real(0.0), Real(0.0));
          }
        }
      }
    }
  } else {
    ENZO_VFAIL("ChemicalEvolutionTest: unsupported GasDistribution = {}\n", cfg.gas_distribution)
  }

  // Step 3: Zero MHD magnetic/divergence-cleaning fields and populate chemistry.
  if (hf.has_mhd) {
    if (hf.B1Num >= 0) {
      std::fill_n(g->AccessBaryonField(hf.B1Num), size, Real(0.0));
    }
    if (hf.B2Num >= 0) {
      std::fill_n(g->AccessBaryonField(hf.B2Num), size, Real(0.0));
    }
    if (hf.B3Num >= 0) {
      std::fill_n(g->AccessBaryonField(hf.B3Num), size, Real(0.0));
    }
    if (hf.PhiNum >= 0) {
      std::fill_n(g->AccessBaryonField(hf.PhiNum), size, Real(0.0));
    }
  }

  const Real *dens = g->AccessBaryonField(hf.DensNum);

  // Initialize MultiSpecies H/He ionization fractions with tiny_number * rho floors.
  if (MultiSpecies > 0) {
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                 H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("ChemicalEvolutionTest: Error in IdentifySpeciesFields.\n");
    }
    Real *de_p = g->AccessBaryonField(DeNum);
    Real *hi_p = g->AccessBaryonField(HINum);
    Real *hii_p = g->AccessBaryonField(HIINum);
    Real *hei_p = g->AccessBaryonField(HeINum);
    Real *heii_p = g->AccessBaryonField(HeIINum);
    Real *heiii_p = g->AccessBaryonField(HeIIINum);
    Real *hm_p = (MultiSpecies > 1 && HMNum >= 0) ? g->AccessBaryonField(HMNum) : nullptr;
    Real *h2i_p = (MultiSpecies > 1 && H2INum >= 0) ? g->AccessBaryonField(H2INum) : nullptr;
    Real *h2ii_p = (MultiSpecies > 1 && H2IINum >= 0) ? g->AccessBaryonField(H2IINum) : nullptr;
    Real *di_p = (MultiSpecies > 2 && DINum >= 0) ? g->AccessBaryonField(DINum) : nullptr;
    Real *dii_p = (MultiSpecies > 2 && DIINum >= 0) ? g->AccessBaryonField(DIINum) : nullptr;
    Real *hdi_p = (MultiSpecies > 2 && HDINum >= 0) ? g->AccessBaryonField(HDINum) : nullptr;

    for (int idx = 0; idx < size; ++idx) {
      const Real rho = dens[idx];
      const Real rho_h = rho * cfg.h_fraction;
      const Real rho_he = rho * (Real(1.0) - cfg.h_fraction);
      hii_p[idx] = enzo::max(rho_h * cfg.hii_fraction, tiny_number * rho);
      heii_p[idx] = enzo::max(rho_he * cfg.heii_fraction, tiny_number * rho);
      heiii_p[idx] = enzo::max(rho_he * cfg.heiii_fraction, tiny_number * rho);
      hei_p[idx] = enzo::max(rho_he - heii_p[idx] - heiii_p[idx], tiny_number * rho);

      // Account for H2/H- depletion, electron charge neutrality, and D/H ratios.
      Real h_rem = rho_h - hii_p[idx];
      if (MultiSpecies > 1 && hm_p != nullptr && h2i_p != nullptr && h2ii_p != nullptr) {
        hm_p[idx] = enzo::max(cfg.hm_fraction * hii_p[idx], tiny_number * rho);
        h2i_p[idx] = enzo::max(cfg.h2i_fraction * rho_h, tiny_number * rho);
        h2ii_p[idx] = enzo::max(Real(2.0) * cfg.h2ii_fraction * hii_p[idx], tiny_number * rho);
        h_rem -= (hm_p[idx] + h2i_p[idx] + h2ii_p[idx]);
      }
      hi_p[idx] = enzo::max(h_rem, tiny_number * rho);

      Real de_val = hii_p[idx] + Real(0.25) * heii_p[idx] + Real(0.50) * heiii_p[idx];
      if (MultiSpecies > 1 && hm_p != nullptr && h2ii_p != nullptr) {
        de_val += Real(0.5) * h2ii_p[idx] - hm_p[idx];
      }
      de_p[idx] = enzo::max(de_val, tiny_number * rho);

      if (MultiSpecies > 2 && di_p != nullptr && dii_p != nullptr && hdi_p != nullptr) {
        di_p[idx] = enzo::max(cfg.d_to_h_ratio * hi_p[idx], tiny_number * rho);
        dii_p[idx] = enzo::max(cfg.d_to_h_ratio * hii_p[idx], tiny_number * rho);
        const Real h2_src = (h2i_p != nullptr) ? h2i_p[idx] : Real(0.0);
        hdi_p[idx] = enzo::max(Real(0.75) * cfg.d_to_h_ratio * h2_src, tiny_number * rho);
      }
    }
  }

  // Step 4: Set Metallicity, element tracers, and zero radiative-transfer rate fields.
  const int f_metal = FindFieldSlotOnGrid(*g, Metallicity);
  if (f_metal >= 0) {
    Real *met_p = g->AccessBaryonField(f_metal);
    for (int idx = 0; idx < size; ++idx) {
      met_p[idx] = cfg.gas_metallicity * dens[idx];
    }
  }

  auto chem_cfg = enzo::chem::GlobalConfig();
  if (cfg.scaled_solar_abundances != 0) {
    chem_cfg.scaled_solar_init = 1;
  }
  enzo::chem::InitializeGridChemicalTracerFields(
      *g, cfg.has_species_fractions ? &cfg.species_fractions : nullptr, chem_cfg);

  for (field_type rt_ft : {FUVRate, PeHeatingRate, kdissH2I}) {
    const int slot = FindFieldSlotOnGrid(*g, rt_ft);
    if (slot >= 0) {
      std::fill_n(g->AccessBaryonField(slot), size, Real(0.0));
    }
  }

  return SUCCESS;
}

/*
 * Recursively searches the AMR hierarchy rooted at entry for the finest grid
 * whose half-open bounding box [gle, gre) contains pos (code coordinates).
 */
grid *FindFinestContainingGrid(HierarchyEntry *entry, const FLOAT pos[3]) {
  for (HierarchyEntry *cur = entry; cur != nullptr; cur = cur->NextGridThisLevel) {
    grid *g = cur->GridData;
    if (g == nullptr) {
      continue;
    }
    int rank = 3;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT gle[MAX_DIMENSION] = {};
    FLOAT gre[MAX_DIMENSION] = {};
    g->ReturnGridInfo(&rank, dims, gle, gre);
    if (pos[0] >= gle[0] && pos[0] < gre[0] && pos[1] >= gle[1] && pos[1] < gre[1] &&
        pos[2] >= gle[2] && pos[2] < gre[2]) {
      if (cur->NextGridNextLevel != nullptr) {
        grid *child_match = FindFinestContainingGrid(cur->NextGridNextLevel, pos);
        if (child_match != nullptr) {
          return child_match;
        }
      }
      return g;
    }
  }
  return nullptr;
}

/*
 * Pre-order hierarchy traversal collecting all non-null grid* pointers into out.
 */
void CollectAllHierarchyGrids(HierarchyEntry *entry, std::vector<grid *> &out) {
  for (HierarchyEntry *cur = entry; cur != nullptr; cur = cur->NextGridThisLevel) {
    if (cur->GridData != nullptr) {
      out.push_back(cur->GridData);
    }
    if (cur->NextGridNextLevel != nullptr) {
      CollectAllHierarchyGrids(cur->NextGridNextLevel, out);
    }
  }
}

/*
 * Purpose: Assigns initial star particles to their finest enclosing AMR grids and
 * registers birth chemical abundance tags in RankStarChemicalTable.
 *
 * Physics & Units: Converts total star mass (M_sun, swapping Pop III binaries so
 * primary >= secondary) to Enzo mass density M / (mass_u * dx^3), converts km/s
 * velocities and Myr lifetimes to code units, and evaluates PARSEC ZAMS, Pop III,
 * or NSM delay-time lifetimes when no explicit lifetime is specified.
 *
 * Algorithm Steps:
 *   Step 1: Initialize RankStarChemicalTable schema and map each star to its finest grid.
 *   Step 2: Allocate per-grid particle storage and resolve cell volume and species slots.
 *   Step 3: Convert masses, lifetimes, and velocities to code units and call SetParticleAt.
 *   Step 4: Sample cell/solar chemical fractions and upsert RankStarChemicalTable entries.
 *
 * Residency & Invariants: Only ranks owning a star's finest host grid allocate and
 * write particle data and local RankStarChemicalTable rows; sets NumberOfStarParticles.
 */
int DepositChemicalEvolutionStars(HierarchyEntry &TopGrid, const ChemicalEvolutionTestConfig &cfg,
                                  const std::vector<ChemicalEvolutionStarSpec> &stars,
                                  FLOAT sim_time, Real time_u, Real vel_u, double mass_u) {
  // Step 1: Ensure chemical tag schema and map stars to finest enclosing grids.
  if (stars.empty()) {
    NumberOfStarParticles = 0;
    return SUCCESS;
  }

  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.ensure_schema();
  const int ntags = chem_tbl.num_tags();
  const auto &tag_fields = chem_tbl.schema_fields();
  const int solar_table = enzo::chem::GlobalConfig().solar_table;

  // Assign each star index to the flat grid list slot of its finest host grid.
  std::vector<grid *> all_grids;
  CollectAllHierarchyGrids(&TopGrid, all_grids);
  std::vector<std::vector<std::size_t>> stars_per_grid(all_grids.size());

  for (std::size_t si = 0; si < stars.size(); ++si) {
    grid *owner = FindFinestContainingGrid(&TopGrid, stars[si].pos);
    if (owner == nullptr) {
      ENZO_VFAIL("ChemicalEvolutionTest: star {} at ({:g}, {:g}, {:g}) lies outside domain.\n", si,
                 stars[si].pos[0], stars[si].pos[1], stars[si].pos[2])
    }
    // Step 2: Allocate particle buffers on ranks owning non-empty host grids.
    for (std::size_t gi = 0; gi < all_grids.size(); ++gi) {
      if (all_grids[gi] == owner) {
        stars_per_grid[gi].push_back(si);
        break;
      }
    }
  }

  // Step 2: Allocate particle buffers on ranks owning non-empty host grids.
  for (std::size_t gi = 0; gi < all_grids.size(); ++gi) {
    grid *g = all_grids[gi];
    const auto &assigned = stars_per_grid[gi];
    if (assigned.empty() || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }

    const int n_loc = static_cast<int>(assigned.size());
    g->AllocateNewParticles(n_loc);
    g->SetNumberOfParticles(n_loc);

    int rank = 3;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT gle[MAX_DIMENSION] = {};
    FLOAT gre[MAX_DIMENSION] = {};
    g->ReturnGridInfo(&rank, dims, gle, gre);
    const FLOAT dx = g->GetCellWidth(0, 0);
    const double cell_vol =
        static_cast<double>(dx) * static_cast<double>(dx) * static_cast<double>(dx);
    const FLOAT x0 = g->GetCellLeftEdge(0, 0);
    const FLOAT y0 = g->GetCellLeftEdge(1, 0);
    const FLOAT z0 = g->GetCellLeftEdge(2, 0);

    const int f_dens = FindFieldSlotOnGrid(*g, Density);
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    // Initialize MultiSpecies H/He ionization fractions with tiny_number * rho floors.
    if (MultiSpecies > 0) {
      g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                               H2IINum, DINum, DIINum, HDINum);
    }

    // Step 3: Convert star masses, lifetimes, and velocities into host-grid units.
    for (int pi = 0; pi < n_loc; ++pi) {
      const std::size_t si = assigned[static_cast<std::size_t>(pi)];
      const ChemicalEvolutionStarSpec &sp = stars[si];
      const PINT pid = static_cast<PINT>(si);
      const int abs_pt = enzo::abs(sp.particle_type);

      const bool is_pop3_binary =
          (sp.secondary_mass_msun > Real(0.0)) &&
          (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII || abs_pt == PARTICLE_TYPE_SINGLE_STAR);
      Real primary_mass_msun = sp.mass_msun;
      Real secondary_mass_msun = is_pop3_binary ? sp.secondary_mass_msun : Real(0.0);
      if (is_pop3_binary && secondary_mass_msun > primary_mass_msun) {
        std::swap(primary_mass_msun, secondary_mass_msun);
      }
      const double total_mass_msun =
          static_cast<double>(primary_mass_msun) + static_cast<double>(secondary_mass_msun);
      const Real pmass = static_cast<Real>((total_mass_msun * static_cast<double>(SolarMass)) /
                                           (mass_u * cell_vol));

      // Compute stellar lifetime in code units from explicit input, PARSEC, Pop III, or NSM.
      Real life_code = Real(0.0);
      if (sp.lifetime_myr > Real(0.0)) {
        life_code = static_cast<Real>(static_cast<double>(sp.lifetime_myr) *
                                      static_cast<double>(Myr_s) / static_cast<double>(time_u));
      } else if (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR) {
        const auto pt_info = enzo::star::ParsecZamsTable::instance().interpolate(
            static_cast<double>(primary_mass_msun), static_cast<double>(sp.metallicity), true);
        life_code = static_cast<Real>(pt_info.lifetime_s / static_cast<double>(time_u));
      } else if (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
                 abs_pt == PARTICLE_TYPE_SINGLE_STAR) {
        life_code = static_cast<Real>(
            enzo::star::ComputePopIIILifetimeSeconds(static_cast<double>(primary_mass_msun)) /
            static_cast<double>(time_u));
      } else if (abs_pt == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
        const double delay_myr =
            enzo::star::SampleNSMDelayTimeMyr(pid, enzo::star::GlobalPopIIINSMParams());
        life_code =
            static_cast<Real>(delay_myr * static_cast<double>(Myr_s) / static_cast<double>(time_u));
      }

      const Real vel_code[3] = {
          static_cast<Real>(static_cast<double>(sp.vel_kms[0]) * static_cast<double>(km_cm) /
                            static_cast<double>(vel_u)),
          static_cast<Real>(static_cast<double>(sp.vel_kms[1]) * static_cast<double>(km_cm) /
                            static_cast<double>(vel_u)),
          static_cast<Real>(static_cast<double>(sp.vel_kms[2]) * static_cast<double>(km_cm) /
                            static_cast<double>(vel_u)),
      };
      const Real attr[4] = {static_cast<Real>(sim_time), life_code, sp.metallicity,
                            primary_mass_msun};
      g->SetParticleAt(pi, pmass, pid, abs_pt, sp.pos, vel_code, attr,
                       std::min(4, NumberOfParticleAttributes));

      // Step 4: Sample host-cell chemical fractions and register RankStarChemicalTable row.
      if ((ntags > 0 && f_dens >= 0) || is_pop3_binary ||
          abs_pt == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
        std::vector<Real> fracs;
        if (ntags > 0 && f_dens >= 0) {
          const int ip =
              std::clamp(static_cast<int>((sp.pos[0] - x0) / dx), 0, std::max(0, dims[0] - 1));
          const int jp =
              std::clamp(static_cast<int>((sp.pos[1] - y0) / dx), 0, std::max(0, dims[1] - 1));
          const int kp =
              std::clamp(static_cast<int>((sp.pos[2] - z0) / dx), 0, std::max(0, dims[2] - 1));
          const int cell = ip + (jp + kp * dims[1]) * dims[0];
          const Real rho_cell = enzo::max(g->AccessBaryonField(f_dens)[cell], tiny_number);

          fracs.assign(static_cast<std::size_t>(ntags), tiny_number);
          // Evaluate H, He, and metal mass fractions from cell fields or scaled solar tables.
          for (int t = 0; t < ntags; ++t) {
            const field_type ft = tag_fields[static_cast<std::size_t>(t)];
            int z_elem = 0;
            bool is_pop3_set = false;
            if (DecodeElementFieldType(ft, z_elem, is_pop3_set)) {
              if (is_pop3_set) {
                const int f2 = FindFieldSlotOnGrid(*g, ft);
                fracs[static_cast<std::size_t>(t)] =
                    (f2 >= 0) ? (g->AccessBaryonField(f2)[cell] / rho_cell) : tiny_number;
              } else if (z_elem == 1) {
                if (MultiSpecies > 0 && HINum >= 0 && HIINum >= 0) {
                  Real h_tot =
                      g->AccessBaryonField(HINum)[cell] + g->AccessBaryonField(HIINum)[cell];
                  if (MultiSpecies > 1 && HMNum >= 0 && H2INum >= 0 && H2IINum >= 0) {
                    h_tot += g->AccessBaryonField(HMNum)[cell] +
                             g->AccessBaryonField(H2INum)[cell] +
                             g->AccessBaryonField(H2IINum)[cell];
                  }
                  fracs[static_cast<std::size_t>(t)] = h_tot / rho_cell;
                } else {
                  fracs[static_cast<std::size_t>(t)] = cfg.h_fraction;
                }
              } else if (z_elem == 2) {
                // Evaluate He and Z > 2 metal fractions from cell fields or solar scaling.
                if (MultiSpecies > 0 && HeINum >= 0 && HeIINum >= 0 && HeIIINum >= 0) {
                  const Real he_tot = g->AccessBaryonField(HeINum)[cell] +
                                      g->AccessBaryonField(HeIINum)[cell] +
                                      g->AccessBaryonField(HeIIINum)[cell];
                  fracs[static_cast<std::size_t>(t)] = he_tot / rho_cell;
                } else {
                  fracs[static_cast<std::size_t>(t)] = Real(1.0) - cfg.h_fraction;
                }
              } else if (cfg.scaled_solar_abundances != 0) {
                fracs[static_cast<std::size_t>(t)] =
                    static_cast<Real>(enzo::chem::ScaledSolarMassFraction(
                        static_cast<double>(sp.metallicity), z_elem, solar_table));
              } else {
                const int fe = FindFieldSlotOnGrid(*g, ft);
                fracs[static_cast<std::size_t>(t)] =
                    (fe >= 0) ? (g->AccessBaryonField(fe)[cell] / rho_cell) : tiny_number;
              }
            } else {
              const int fc = FindFieldSlotOnGrid(*g, ft);
              fracs[static_cast<std::size_t>(t)] =
                  (fc >= 0) ? (g->AccessBaryonField(fc)[cell] / rho_cell) : tiny_number;
            }
          }
        }

        // Populate chemical entry header with Pop III/NS binary metadata and upsert.
        enzo::particles::StarChemicalEntryHeaderPOD hdr{};
        hdr.id = pid;
        hdr.birth_time = sim_time;
        hdr.birth_mass_msun = primary_mass_msun;
        hdr.metallicity = sp.metallicity;
        hdr.particle_type = static_cast<std::int32_t>(abs_pt);
        hdr.snia_channel = -1;
        hdr.pop3_flag =
            (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
             abs_pt == PARTICLE_TYPE_SINGLE_STAR || abs_pt == PARTICLE_TYPE_NEUTRON_STAR_BINARY)
                ? 1U
                : 0U;
        if (is_pop3_binary) {
          hdr.secondary_birth_mass_msun = secondary_mass_msun;
          hdr.binary_stage = static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive);
          hdr.origin_individual_star = (abs_pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII) ? 1U : 0U;
        } else if (abs_pt == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
          hdr.binary_stage = static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary);
          hdr.origin_individual_star = STARFEED_METHOD(INDIVIDUAL_STAR) ? 1U : 0U;
        }
        chem_tbl.upsert_entry(hdr, fracs.empty() ? nullptr : fracs.data(),
                              static_cast<int>(fracs.size()));
      }
    }
  }

  NumberOfStarParticles = static_cast<int>(stars.size());
  return SUCCESS;
}

}  // namespace

/*
 * Purpose: ProblemType = 260 (`ChemicalEvolutionTest`) driver that parses runtime
 * parameters, loads stellar/radiation/yield tables, initializes TopGrid and
 * refined AMR subgrids, deposits star particles with birth chemical tags, and
 * registers the global baryon field schema.
 *
 * Physics & Units: Accepts gas density (g/cm^3), temperature (K), NFW halo mass
 * (M_sun), star masses (M_sun), velocities (km/s), and lifetimes (Myr); configures
 * NFW ExternalGravity == 1 globals (HaloCentralDensity, HaloVirialRadius in CGS).
 *
 * Algorithm Steps:
 *   Step 1: Validate TopGridRank == 3 and parse ChemicalEvolutionTest* parameters.
 *   Step 2: Validate physical positivity and propagate defaults to TestProblemData.
 *   Step 3: Compute CGS-to-code units and configure NFW ExternalGravity parameters.
 *   Step 4: Load PARSEC ZAMS, OSTAR2002 radiation, and stellar yield HDF5 tables.
 *   Step 5: Build single-star spec or read and MPI_Bcast multi-star catalog.
 *   Step 6: Populate TopGrid, deposit stars, refine AMR hierarchy, and re-deposit.
 *   Step 7: Register global field schema and write runtime parameters on root rank.
 *
 * Residency & Invariants: Only ROOT_PROCESSOR reads ChemicalEvolutionTest.inits
 * and writes Outfptr; stars are broadcast via MPI_Bcast and re-deposited after AMR
 * refinement so ParticleMass = M / (mass_u * dx^3) matches finest-level cell widths.
 */
int ChemicalEvolutionTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData) {
  // Step 1: Validate 3D rank and parse gas, halo, and chemistry test parameters.
  if (MetaData.TopGridRank != 3) {
    ENZO_VFAIL("ChemicalEvolutionTest requires TopGridRank == 3 (got {}).\n", MetaData.TopGridRank)
  }

  ChemicalEvolutionTestConfig cfg;
  char line[MAX_LINE_LENGTH];
  char star_file_buf[MAX_LINE_LENGTH] = "";

  while (fgets(line, MAX_LINE_LENGTH, fptr) != nullptr) {
    int ret = 0;
    ret += enzo::read_param(line, "ChemicalEvolutionTestNumberOfStars", cfg.num_stars);
    ret += enzo::read_param(line, "ChemicalEvolutionTestGasDensity", cfg.gas_density_cgs);
    ret +=
        enzo::read_param(line, "ChemicalEvolutionTestBackgroundGasDensity", cfg.bg_gas_density_cgs);
    ret += enzo::read_param(line, "ChemicalEvolutionTestConcentration", cfg.concentration);
    ret += enzo::read_param(line, "ChemicalEvolutionTestHaloMass", cfg.halo_mass_msun);
    ret += enzo::read_param(line, "ChemicalEvolutionTestGasRadius", cfg.gas_radius_code);
    ret += enzo::read_param(line, "ChemicalEvolutionTestGasDistribution", cfg.gas_distribution);
    ret += enzo::read_param(line, "ChemicalEvolutionTestGasTemperature", cfg.gas_temperature_k);
    ret += enzo::read_param(line, "ChemicalEvolutionTestBackgroundGasTemperature",
                            cfg.bg_gas_temperature_k);
    ret += enzo::read_param(line, "ChemicalEvolutionTestGasMetallicity", cfg.gas_metallicity);
    ret += enzo::read_param(line, "ChemicalEvolutionTestRefineAtStart", cfg.refine_at_start);
    ret += enzo::read_param(line, "ChemicalEvolutionTestUseMetals", cfg.use_metals);
    ret += enzo::read_param(line, "ChemicalEvolutionTestHFraction", cfg.h_fraction);
    ret += enzo::read_param(line, "ChemicalEvolutionTestHIIFraction", cfg.hii_fraction);
    ret += enzo::read_param(line, "ChemicalEvolutionTestHeIIFraction", cfg.heii_fraction);
    ret += enzo::read_param(line, "ChemicalEvolutionTestHeIIIFraction", cfg.heiii_fraction);
    ret += enzo::read_param(line, "ChemicalEvolutionTestHMFraction", cfg.hm_fraction);
    ret += enzo::read_param(line, "ChemicalEvolutionTestH2IFraction", cfg.h2i_fraction);
    ret += enzo::read_param(line, "ChemicalEvolutionTestH2IIFraction", cfg.h2ii_fraction);
    ret +=
        enzo::read_param(line, "ChemicalEvolutionTestDeuteriumToHydrogenRatio", cfg.d_to_h_ratio);
    ret += enzo::read_param(line, "ChemicalEvolutionTestScaledSolarAbundances",
                            cfg.scaled_solar_abundances);
    // Parse star particle coordinates, mass, metallicity, type, and species fractions.
    ret += enzo::read_param_array(line, "ChemicalEvolutionTestStarPosition", cfg.star_pos, 3);
    ret += enzo::read_param_array(line, "ChemicalEvolutionTestStarVelocity", cfg.star_vel_kms, 3);
    ret += enzo::read_param(line, "ChemicalEvolutionTestStarMass", cfg.star_mass_msun);
    ret += enzo::read_param(line, "ChemicalEvolutionTestStarSecondaryMass",
                            cfg.star_secondary_mass_msun);
    ret += enzo::read_param(line, "ChemicalEvolutionTestStarMetallicity", cfg.star_metallicity);
    ret += enzo::read_param(line, "ChemicalEvolutionTestStarType", cfg.star_type);
    ret += enzo::read_param(line, "ChemicalEvolutionTestStarLifetime", cfg.star_lifetime_myr);
    if (enzo::read_param(line, "ChemicalEvolutionTestStarFile", star_file_buf)) {
      cfg.star_file = star_file_buf;
      ret += 1;
    }
    if (enzo::chem::ParseFractionListParam(line, "ChemicalEvolutionTestSpeciesFractions",
                                           cfg.species_fractions)) {
      cfg.has_species_fractions = true;
      ret += 1;
    }

    if (ret == 0 && std::strstr(line, "=") != nullptr &&
        std::strstr(line, "ChemicalEvolutionTest") != nullptr && line[0] != '#') {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "ChemicalEvolutionTest warning: unrecognized parameter line: {}", line);
      }
    }
  }

  // Step 2: Validate strictly positive gas/star inputs and populate TestProblemData.
  if (cfg.bg_gas_density_cgs <= Real(0.0)) {
    cfg.bg_gas_density_cgs = cfg.gas_density_cgs;
  }
  if (cfg.bg_gas_temperature_k <= Real(0.0)) {
    cfg.bg_gas_temperature_k = cfg.gas_temperature_k;
  }
  if (!(cfg.gas_density_cgs > Real(0.0)) || !(cfg.gas_temperature_k > Real(0.0))) {
    ENZO_FAIL("ChemicalEvolutionTest: GasDensity and GasTemperature must be strictly positive.\n");
  }
  if (cfg.num_stars < 0) {
    ENZO_FAIL("ChemicalEvolutionTest: NumberOfStars must be >= 0.\n");
  }
  if (cfg.num_stars == 1 && !(cfg.star_mass_msun > Real(0.0))) {
    ENZO_FAIL("ChemicalEvolutionTest: StarMass must be strictly positive.\n");
  }

  TestProblemData.MultiSpecies = MultiSpecies;
  TestProblemData.UseMetallicityField = cfg.use_metals;
  TestProblemData.HydrogenFractionByMass = cfg.h_fraction;
  TestProblemData.HII_Fraction = cfg.hii_fraction;
  TestProblemData.HeII_Fraction = cfg.heii_fraction;
  TestProblemData.HeIII_Fraction = cfg.heiii_fraction;
  TestProblemData.HM_Fraction = cfg.hm_fraction;
  TestProblemData.H2I_Fraction = cfg.h2i_fraction;
  TestProblemData.H2II_Fraction = cfg.h2ii_fraction;
  TestProblemData.DeuteriumToHydrogenRatio = cfg.d_to_h_ratio;

  // Step 3: Compute code units via GetUnits and configure NFW ExternalGravity globals.
  Real DensityUnits = Real(1.0), LengthUnits = Real(1.0), TemperatureUnits = Real(1.0),
       TimeUnits = Real(1.0), VelocityUnits = Real(1.0);
  double MassUnits = 1.0;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, MetaData.Time) == FAIL) {
    ENZO_FAIL("ChemicalEvolutionTest: Error in GetUnits.\n");
  }

  const Real gas_dens_code = cfg.gas_density_cgs / DensityUnits;
  const Real gas_temp_code = cfg.gas_temperature_k / TemperatureUnits;
  const Real bg_dens_code =
      ((cfg.gas_distribution == 1) ? cfg.bg_gas_density_cgs : cfg.gas_density_cgs) / DensityUnits;
  const Real bg_temp_code =
      ((cfg.gas_distribution == 1) ? cfg.bg_gas_temperature_k : cfg.gas_temperature_k) /
      TemperatureUnits;

  if (ExternalGravity == 1) {
    double r200_cgs = 0.0;
    double rho_s_cgs = 0.0;
    ComputeNFWHaloScaleCgs(cfg.halo_mass_msun, cfg.concentration, r200_cgs, rho_s_cgs);
    HaloCentralDensity = static_cast<Real>(rho_s_cgs);
    HaloConcentration = cfg.concentration;
    HaloVirialRadius = static_cast<Real>(r200_cgs);
  }

  // Step 4: Load PARSEC ZAMS, OSTAR2002 radiation, and stellar yield tables.
  const auto &indiv_params = enzo::star::GlobalIndividualStarParams();
  if (enzo::star::ParsecZamsTable::instance().ensure_loaded(indiv_params.table_directory) == FAIL) {
    ENZO_FAIL("ChemicalEvolutionTest: Failed to load PARSEC ZAMS table.\n");
  }
  if (StarParticleRadiativeFeedback || RadiativeTransfer || indiv_params.fuv_heating != 0 ||
      indiv_params.lw_radiation != 0 || indiv_params.ir_radiation != 0) {
    if (enzo::star::Ostar2002Table::instance().ensure_loaded(indiv_params.table_directory) ==
        FAIL) {
      ENZO_FAIL("ChemicalEvolutionTest: Failed to load OSTAR2002 radiation tables.\n");
    }
  }
  if (MultiMetals == 2 && enzo::chem::GlobalConfig().follow_stellar_yields != 0) {
    if (enzo::star::StellarYieldTableSet::instance().ensure_loaded(
            indiv_params.stellar_yields_filename, indiv_params.table_directory) == FAIL) {
      ENZO_FAIL("ChemicalEvolutionTest: Failed to load IndividualStarYields.h5.\n");
    }
  }

  // Step 5: Construct single-star specification or parse multi-star catalog on root.
  std::vector<ChemicalEvolutionStarSpec> stars;
  if (cfg.num_stars == 1) {
    ChemicalEvolutionStarSpec sp{};
    for (int d = 0; d < 3; ++d) {
      sp.pos[d] = cfg.star_pos[d];
      sp.vel_kms[d] = cfg.star_vel_kms[d];
    }
    sp.mass_msun = cfg.star_mass_msun;
    sp.secondary_mass_msun = cfg.star_secondary_mass_msun;
    sp.metallicity = cfg.star_metallicity;
    sp.particle_type = cfg.star_type;
    sp.lifetime_myr = cfg.star_lifetime_myr;
    stars.push_back(sp);
  } else if (cfg.num_stars > 1) {
    stars.resize(static_cast<std::size_t>(cfg.num_stars));
    int read_ok = 1;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      FILE *sf = std::fopen(cfg.star_file.c_str(), "r");
      if (sf == nullptr) {
        read_ok = 0;
      } else {
        int idx = 0;
        // Read ASCII star rows: x y z vx vy vz M_msun Z particle_type [life_Myr M2_msun].
        while (idx < cfg.num_stars && std::fgets(line, MAX_LINE_LENGTH, sf) != nullptr) {
          if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') {
            continue;
          }
          double px = 0.5, py = 0.5, pz = 0.5;
          double vx = 0.0, vy = 0.0, vz = 0.0;
          double mm = 25.0, zz = 0.002, lt = -1.0, m2 = 0.0;
          int pt = PARTICLE_TYPE_INDIVIDUAL_STAR;
          const int nread = std::sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %lf %d %lf %lf", &px,
                                        &py, &pz, &vx, &vy, &vz, &mm, &zz, &pt, &lt, &m2);
          if (nread >= 9) {
            ChemicalEvolutionStarSpec &sp = stars[static_cast<std::size_t>(idx)];
            sp.pos[0] = static_cast<FLOAT>(px);
            sp.pos[1] = static_cast<FLOAT>(py);
            sp.pos[2] = static_cast<FLOAT>(pz);
            sp.vel_kms[0] = static_cast<Real>(vx);
            sp.vel_kms[1] = static_cast<Real>(vy);
            sp.vel_kms[2] = static_cast<Real>(vz);
            sp.mass_msun = static_cast<Real>(mm);
            sp.secondary_mass_msun = (nread >= 11) ? static_cast<Real>(m2) : Real(0.0);
            sp.metallicity = static_cast<Real>(zz);
            sp.particle_type = pt;
            sp.lifetime_myr = (nread >= 10) ? static_cast<Real>(lt) : Real(-1.0);
            ++idx;
          }
        }
        std::fclose(sf);
        if (idx < cfg.num_stars) {
          read_ok = 0;
        }
      }
    }
// Broadcast parsed star catalog so every rank sees identical star specifications.
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&read_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
      if (read_ok) {
        MPI_Bcast(stars.data(), static_cast<int>(stars.size() * sizeof(ChemicalEvolutionStarSpec)),
                  MPI_BYTE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      }
    }
#endif
    if (!read_ok) {
      ENZO_VFAIL("ChemicalEvolutionTest: failed to read {} stars from '{}'.\n", cfg.num_stars,
                 cfg.star_file.c_str())
    }
  }

  // Step 6: Build baryon field schema, initialize TopGrid, and refine AMR hierarchy.
  enzo::init::FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  schema.add_hydro(MetaData.TopGridRank, mhd, DualEnergyFormalism != 0);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, mhd && UsePoissonDivergenceCleaning != 0);
  schema.add_cr(CRModel != 0);
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "Grav_Potential");
  schema.add_species(MultiSpecies);
  schema.add_if(cfg.use_metals != 0, Metallicity, "Metal_Density");
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);
  schema.add_fuv_pe_heating(indiv_params.fuv_heating != 0);
  schema.add_if(indiv_params.lw_radiation != 0 && MultiSpecies > 1, kdissH2I, "H2I_kdiss");
  schema.add_if(!RadiativeTransfer && enzo::rt::NeedsHMRadiationField(), kphHM, "HM_kph");
  schema.add_if(!RadiativeTransfer && enzo::rt::NeedsH2IIRadiationField(), kdissH2II, "H2II_kdiss");

  if (PopulateChemicalEvolutionBaryons(TopGrid.GridData, schema, cfg, gas_dens_code, gas_temp_code,
                                       bg_dens_code, bg_temp_code, DensityUnits, LengthUnits,
                                       TemperatureUnits, TimeUnits, VelocityUnits, MassUnits,
                                       /*allocate_fields=*/true) == FAIL) {
    ENZO_FAIL("ChemicalEvolutionTest: Error initializing TopGrid baryons.\n");
  }

  // Deposit stars on TopGrid first so particle-mass flagging (CellFlaggingMethod = 4) can refine
  // around initial stars during RefineHierarchyAtStart!
  if (DepositChemicalEvolutionStars(TopGrid, cfg, stars, MetaData.Time, TimeUnits, VelocityUnits,
                                    MassUnits) == FAIL) {
    ENZO_FAIL("ChemicalEvolutionTest: Error depositing initial stars.\n");
  }

  if (cfg.refine_at_start != 0 && MaximumRefinementLevel > 0) {
    auto init_subgrid = [&](grid *sg, [[maybe_unused]] int level) -> int {
      return PopulateChemicalEvolutionBaryons(sg, schema, cfg, gas_dens_code, gas_temp_code,
                                              bg_dens_code, bg_temp_code, DensityUnits, LengthUnits,
                                              TemperatureUnits, TimeUnits, VelocityUnits, MassUnits,
                                              /*allocate_fields=*/true);
    };
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, init_subgrid) == FAIL) {
      ENZO_FAIL("ChemicalEvolutionTest: Error in RefineHierarchyAtStart.\n");
    }
    // Clear and re-deposit stars onto the finest refined leaf grid so cell-width-scaled
    // ParticleMass matches the host finest grid's dx^3!
    enzo::particles::RankParticleStore::instance().shutdown();
    std::vector<grid *> all_g;
    CollectAllHierarchyGrids(&TopGrid, all_g);
    for (grid *g : all_g) {
      if (g->ReturnProcessorNumber() == MyProcessorNumber && g->ReturnNumberOfParticles() > 0) {
        g->DeleteParticles();
        g->SetNumberOfParticles(0);
      }
    }
    enzo::particles::RankStarChemicalTable::instance().clear();
    if (DepositChemicalEvolutionStars(TopGrid, cfg, stars, MetaData.Time, TimeUnits, VelocityUnits,
                                      MassUnits) == FAIL) {
      ENZO_FAIL("ChemicalEvolutionTest: Error re-depositing stars onto refined leaf grids.\n");
    }
  }

  // Step 7: Register global field schema and write runtime test parameters on root rank.
  enzo::init::RegisterGlobalFieldSchema(schema);

  if (MyProcessorNumber == ROOT_PROCESSOR && Outfptr != nullptr) {
    enzo::write_param(Outfptr, "ChemicalEvolutionTestNumberOfStars", cfg.num_stars);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestGasDistribution", cfg.gas_distribution);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestGasDensity", cfg.gas_density_cgs);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestGasTemperature", cfg.gas_temperature_k);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestGasMetallicity", cfg.gas_metallicity);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestBackgroundGasDensity", cfg.bg_gas_density_cgs);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestBackgroundGasTemperature",
                      cfg.bg_gas_temperature_k);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestConcentration", cfg.concentration);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestHaloMass", cfg.halo_mass_msun);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestGasRadius", cfg.gas_radius_code);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestRefineAtStart", cfg.refine_at_start);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestUseMetals", cfg.use_metals);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestScaledSolarAbundances",
                      cfg.scaled_solar_abundances);
    enzo::write_param_array(Outfptr, "ChemicalEvolutionTestStarPosition", cfg.star_pos, 3);
    enzo::write_param_array(Outfptr, "ChemicalEvolutionTestStarVelocity", cfg.star_vel_kms, 3);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestStarMass", cfg.star_mass_msun);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestStarSecondaryMass",
                      cfg.star_secondary_mass_msun);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestStarMetallicity", cfg.star_metallicity);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestStarType", cfg.star_type);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestStarLifetime", cfg.star_lifetime_myr);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestHFraction", cfg.h_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestHIIFraction", cfg.hii_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestHeIIFraction", cfg.heii_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestHeIIIFraction", cfg.heiii_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestHMFraction", cfg.hm_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestH2IFraction", cfg.h2i_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestH2IIFraction", cfg.h2ii_fraction);
    enzo::write_param(Outfptr, "ChemicalEvolutionTestDeuteriumToHydrogenRatio", cfg.d_to_h_ratio);
  }

  return SUCCESS;
}
