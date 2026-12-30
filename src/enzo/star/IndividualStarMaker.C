/***********************************************************************
/
/  BUG-FIXED STATELESS INDIVIDUAL STAR FORMATION MAKER
/
************************************************************************/

#include "star/IndividualStarMaker.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "EnzoChemicalRegistry.h"
#include "EnzoFormat.h"
#include "EnzoOpenMP.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StarParticleData.h"
#include "particles/RankStarChemicalTable.h"
#include "cooling/CoupledDust.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::star {

namespace {

constexpr double kMeanMetalMolecularWeight = 16.0;
constexpr double kInvSqrt3 = 0.57735026918962576451;

}  // namespace

// Runs stateless individual Pop I/II, Pop III, and unresolved-pool star formation on grid g.
//
// Purpose & Pipeline Role:
//   Single-grid star-formation driver invoked on the MPI rank owning g. Appends newly formed
//   particles into temp_particle_grid (updating num_new_particles_inout), stages chemical birth
//   tags in RankStarChemicalTable, and drains gas mass from the local creation stencil.
//
// Governing Physics & Discretization:
//   - Multi-species mean molecular weight mu_cell includes H, He, e-, optional H-/H2/H2+, and
//     metal weight 1/16; checks T <= temperature_threshold and rho > overdensity threshold.
//   - Free-fall time tdyn = sqrt(3*pi / (32*G*(rho + rho_dm)*d1)) / TimeUnits, Jeans mass
//     M_J = (pi / 6) * rho_cgs^(-1/2) * (pi*c_s^2 / G)^(3/2) / Msun, and optional div v < 0
//     (forward differences on ZEUS, centered 2-cell differences on collocated solvers).
//   - Stencil metallicity (or Chiaki et al. 2017 C/Fe when PopIIIMetalCriticalFraction < 0)
//     selects Pop III vs Pop I/II; formation probability is f_* * (dt / tdyn) * M_gas /
//     M_thresh sampled via deterministic SplitMix64Uniform01.
//   - Pop III optionally draws binary companions for NSM evolution; Pop I/II pools draws below
//     effective_mass_floor_msun into a single unresolved particle.
//   - Birth velocity equals 7-point density-weighted gas velocity plus isotropic Gaussian kick
//     velocity_dispersion_kms / sqrt(3).
//
// Algorithm Steps:
//   Step 1: Verify rank ownership, initialized IMF/PARSEC tables, and chemical schema.
//   Step 2: Resolve baryon/species/metal field indices and pre-map chemical tag fields.
//   Step 3: Load unit conversions, stencil bounds, RNG keys, and fraction reader lambdas.
//   Step 4: Screen each active non-subgrid cell (rho, T, mu, tdyn, Jeans, velocity divergence).
//   Step 5: Accumulate stencil gas/metal/H2 mass, classify Pop III, and test stochastic pstar.
//   Step 6: Draw stellar masses (Pop III binaries or Pop I/II + unresolved pool) <= 0.95*bmass.
//   Step 7: Compute 7-point density-weighted velocity and sample birth chemical fractions once.
//   Step 8: Emit particles with density-code mass and stage pending RankStarChemicalTable tags.
//   Step 9: Drain stencil gas by retain_factor = 1 - clamp(sum_mass / bmass, 0, 0.99).
//
// MPI / OpenMP / Conservation & Determinism Invariants:
//   Runs only on g.ReturnProcessorNumber() == MyProcessorNumber. RankStarChemicalTable schema
//   must be initialized serially before any OpenMP grid loop. RNG uses stateless SplitMix64
//   keyed on (rng_seed, level|grid_id, cell_index, level_cycle, stream) for reproducibility.
//   ParticleMass is stored in density-equivalent code units (M_code / dx*dy*dz); pools
//   use positive +PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED so RankStarTable skips enrollment.
int RunIndividualStarMakerOnGrid(grid &g, const Real *dmfield, const Real *temperature,
                                 Real time_step_code, int max_new_particles,
                                 int &num_new_particles_inout, grid &temp_particle_grid,
                                 bool color_fields_are_fractions, int level) {
  // Step 1: Guard rank ownership, valid inputs, collective tables, and serial chemical schema.
  if (g.ReturnProcessorNumber() != MyProcessorNumber) {
    return SUCCESS;
  }
  if (!(time_step_code > static_cast<Real>(0)) || temperature == nullptr) {
    return SUCCESS;
  }

  const auto &params = GlobalIndividualStarParams();
  const auto &chem_cfg = enzo::chem::GlobalConfig();

  const bool tables_ready = PrimaryImfTable().is_initialized() &&
                            (chem_cfg.pop3_formation == 0 || PopIIIImfTable().is_initialized()) &&
                            ParsecZamsTable::instance().is_loaded();
  if (!tables_ready) {
    ENZO_FAIL(
        "RunIndividualStarMakerOnGrid: individual-star tables are not initialized; "
        "EnsureIndividualStarTablesInitialized() must run collectively in "
        "StarParticleInitialize.\n");
  }

  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  if (!chem_tbl.is_schema_initialized()) {
    if (enzo_omp::in_parallel()) {
      ENZO_FAIL(
          "RunIndividualStarMakerOnGrid: RankStarChemicalTable schema must be initialized "
          "serially before entering the OpenMP grid loop.\n");
    }
    chem_tbl.ensure_schema(chem_cfg);
  }

  // Step 2: Identify baryon, species, metal, and C/Fe indices required by SF criteria.
  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = -1, B2Num = -1, B3Num = -1;
  if (g.IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num) == FAIL) {
    ENZO_FAIL("RunIndividualStarMakerOnGrid: Error in IdentifyPhysicalQuantities.");
  }

  int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
  int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
  if (MultiSpecies > 0) {
    if (g.IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("RunIndividualStarMakerOnGrid: Error in IdentifySpeciesFields.");
    }
  }

  const int nbf = g.ReturnNumberOfBaryonFields();
  Real *const *bf = g.AccessBaryonFieldArray();
  const int MetalNum = g.FindBaryonFieldIndex(Metallicity);
  const int SNColourNum = g.FindBaryonFieldIndex(SNColour);
  const int eff_metal_num = (MetalNum >= 0) ? MetalNum : SNColourNum;

  const int CDensityNum = g.FindBaryonFieldIndex(enzo::chem::primary_element_field(6));
  const int FeDensityNum = g.FindBaryonFieldIndex(enzo::chem::primary_element_field(26));
  int DustNum[enzo::chem::kNumCoupledDustSpecies] = {-1, -1, -1, -1, -1, -1};
  bool has_dust_fields = false;
  for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
    DustNum[di] = g.FindBaryonFieldIndex(static_cast<field_type>(CoupledDustBase + di));
    if (DustNum[di] >= 0) {
      has_dust_fields = true;
    }
  }
  if (chem_cfg.pop3_formation != 0 && PopIIIMetalCriticalFraction < static_cast<Real>(0)) {
    if (CDensityNum < 0 || FeDensityNum < 0) {
      ENZO_FAIL(
          "RunIndividualStarMakerOnGrid: PopIIIMetalCriticalFraction < 0 (Chiaki et al. 2017 C/Fe "
          "criterion) requires C (Z=6) and Fe (Z=26) in StellarYieldsAtomicNumbers / "
          "StellarYieldsElements.");
    }
  }

  // Pre-map RankStarChemicalTable schema fields to grid baryon field indices once per grid.
  const auto &schema_fields = chem_tbl.schema_fields();
  const int num_tags = static_cast<int>(schema_fields.size());
  std::vector<int> tag_baryon_idx(static_cast<std::size_t>(num_tags), -1);
  for (int t = 0; t < num_tags; ++t) {
    const field_type ft = schema_fields[static_cast<std::size_t>(t)];
    if (ft == enzo::chem::primary_element_field(1) || ft == enzo::chem::primary_element_field(2)) {
      tag_baryon_idx[static_cast<std::size_t>(t)] = -2;  // Computed from H / He species sum
    } else {
      tag_baryon_idx[static_cast<std::size_t>(t)] = g.FindBaryonFieldIndex(ft);
    }
  }

  // Passive scalar list for standalone callers that pass color_fields_are_fractions == false.
  std::vector<int> standalone_passive_fields;
  if (!color_fields_are_fractions) {
    int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    g.ReturnFieldType(ftypes);
    for (int f = 0; f < nbf; ++f) {
      if (enzo::chem::is_passive_mass_scalar(ftypes[f])) {
        standalone_passive_fields.push_back(f);
      }
    }
  }

  // Step 3: Cache unit conversions, grid dimensions, stencil half-width, and RNG seed/key.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               g.ReturnTime()) == FAIL) {
    ENZO_FAIL("RunIndividualStarMakerOnGrid: Error in GetUnits.");
  }
  const double mass_units_g = static_cast<double>(DensityUnits) * static_cast<double>(LengthUnits) *
                              static_cast<double>(LengthUnits) * static_cast<double>(LengthUnits);

  const int nx = g.GetGridDimension(0);
  const int ny = g.GetGridDimension(1);
  const int gs0 = g.GetGridStartIndex(0);
  const int ge0 = g.GetGridEndIndex(0);
  const int gs1 = g.GetGridStartIndex(1);
  const int ge1 = g.GetGridEndIndex(1);
  const int gs2 = g.GetGridStartIndex(2);
  const int ge2 = g.GetGridEndIndex(2);

  const double dx = static_cast<double>(g.GetCellWidthSafe(0));
  const double dy = static_cast<double>(g.GetCellWidthSafe(1));
  const double dz = static_cast<double>(g.GetCellWidthSafe(2));
  const double cell_vol_code = dx * dy * dz;
  const double code_dens_to_msun = (cell_vol_code * mass_units_g) / SolarMass;

  const int xo = 1;
  const int yo = nx;
  const int zo = nx * ny;

  // Precompute constant overdensity thresholds when MultiSpecies == 0 (fixed Mu).
  const Real sec_overdens_param = (params.secondary_overdensity_threshold >= static_cast<Real>(0))
                                      ? params.secondary_overdensity_threshold
                                      : StarMakerOverDensityThreshold;
  const double fixed_od_thresh = (MultiSpecies == 0)
                                     ? (static_cast<double>(StarMakerOverDensityThreshold) * mh *
                                        static_cast<double>(Mu) / static_cast<double>(DensityUnits))
                                     : 0.0;
  const double fixed_sec_od_thresh =
      (MultiSpecies == 0) ? (static_cast<double>(sec_overdens_param) * mh *
                             static_cast<double>(Mu) / static_cast<double>(DensityUnits))
                          : 0.0;

  const int stencil_half = std::max(0, (params.creation_stencil_size - 1) / 2);
  const double effective_mass_floor_msun = (params.imf_mass_floor > static_cast<Real>(0))
                                               ? static_cast<double>(params.imf_mass_floor)
                                               : static_cast<double>(params.imf_lower_mass_cutoff);

  // Pack clamped AMR level (high bits) and grid ID (low 40 bits) into a deterministic RNG key.
  const std::uint64_t rng_seed = params.effective_imf_seed();
  const int clamped_lvl = std::clamp(level, 0, MAX_DEPTH_OF_HIERARCHY - 1);
  const std::int64_t grid_id_key = (static_cast<std::int64_t>(clamped_lvl) << 40) |
                                   (static_cast<std::int64_t>(g.GetGridID()) & 0xFFFFFFFFFFLL);
  const std::int64_t level_cycle = static_cast<std::int64_t>(LevelCycleCount[clamped_lvl]);

  const Real *under_subgrid = (nbf >= 0) ? bf[nbf] : nullptr;
  const bool is_zeus = (HydroMethod == Zeus_Hydro);
  const double sigma_1d_code = static_cast<double>(params.velocity_dispersion_kms) * kInvSqrt3 *
                               km_cm * static_cast<double>(TimeUnits) /
                               static_cast<double>(LengthUnits);

  // Helpers normalize tracer fields to mass fractions regardless of caller storage convention.
  auto read_fraction_at = [&](int field_idx, int cell_idx) -> double {
    if (field_idx < 0 || bf[field_idx] == nullptr) {
      return 0.0;
    }
    const double val = static_cast<double>(bf[field_idx][cell_idx]);
    if (color_fields_are_fractions) {
      return val;
    }
    const double rho_c = static_cast<double>(bf[DensNum][cell_idx]);
    return (rho_c > 0.0) ? (val / rho_c) : 0.0;
  };

  // Returns the solid-phase elemental mass fraction locked inside coupled dust species for
  // Z in {6, 8, 12, 14, 26} so newborn stars inherit total (gas + dust) birth abundances.
  auto read_dust_element_fraction_at = [&](int atomic_number, int cell_idx) -> double {
    if (!has_dust_fields) {
      return 0.0;
    }
    const double d_c =
        read_fraction_at(DustNum[0], cell_idx) + read_fraction_at(DustNum[1], cell_idx);
    const double d_mg =
        read_fraction_at(DustNum[2], cell_idx) + read_fraction_at(DustNum[3], cell_idx);
    const double d_fe =
        read_fraction_at(DustNum[4], cell_idx) + read_fraction_at(DustNum[5], cell_idx);
    switch (atomic_number) {
      case 6:
        return std::max(0.0, d_c);
      case 8:
        return std::max(0.0, static_cast<double>(enzo::dust::kOInMgSil) * d_mg +
                                 static_cast<double>(enzo::dust::kOInFeSil) * d_fe);
      case 12:
        return std::max(0.0, static_cast<double>(enzo::dust::kMgInMgSil) * d_mg);
      case 14:
        return std::max(0.0, static_cast<double>(enzo::dust::kSiInMgSil) * d_mg +
                                 static_cast<double>(enzo::dust::kSiInFeSil) * d_fe);
      case 26:
        return std::max(0.0, static_cast<double>(enzo::dust::kFeInFeSil) * d_fe);
      default:
        return 0.0;
    }
  };

  auto read_total_h_fraction_at = [&](int cell_idx, double z_frac) -> double {
    if (MultiSpecies > 0 && HINum >= 0 && HIINum >= 0) {
      double fh = read_fraction_at(HINum, cell_idx) + read_fraction_at(HIINum, cell_idx);
      if (MultiSpecies > 1 && HMNum >= 0 && H2INum >= 0 && H2IINum >= 0) {
        fh += read_fraction_at(HMNum, cell_idx) + read_fraction_at(H2INum, cell_idx) +
              read_fraction_at(H2IINum, cell_idx);
      }
      return std::max(0.0, fh);
    }
    return std::max(0.0, static_cast<double>(CoolData.HydrogenFractionByMass) * (1.0 - z_frac));
  };

  auto read_total_he_fraction_at = [&](int cell_idx, double z_frac) -> double {
    if (MultiSpecies > 0 && HeINum >= 0 && HeIINum >= 0 && HeIIINum >= 0) {
      const double fhe = read_fraction_at(HeINum, cell_idx) + read_fraction_at(HeIINum, cell_idx) +
                         read_fraction_at(HeIIINum, cell_idx);
      return std::max(0.0, fhe);
    }
    return std::max(0.0,
                    (1.0 - static_cast<double>(CoolData.HydrogenFractionByMass)) * (1.0 - z_frac));
  };

  // Step 4: Iterate active interior cells and initialize per-grid summary diagnostics.
  std::vector<Real> cell_tag_fractions(static_cast<std::size_t>(num_tags), static_cast<Real>(0));
  int ii = num_new_particles_inout;
  int created_resolved = 0;
  int created_pop3 = 0;
  int created_unresolved_pools = 0;
  int pooled_unresolved_draws = 0;
  double total_mass_sf_msun = 0.0;
  double total_unresolved_msun = 0.0;

  for (int k = gs2; k <= ge2; ++k) {
    for (int j = gs1; j <= ge1; ++j) {
      for (int i = gs0; i <= ge0; ++i) {
        if (ii >= max_new_particles) {
          break;
        }
        const int index = i + (j + k * ny) * nx;

        // Never form stars in coarse cells covered by a finer AMR subgrid.
        if (under_subgrid != nullptr && under_subgrid[index] != static_cast<Real>(0)) {
          continue;
        }

        const double rho_center = static_cast<double>(bf[DensNum][index]);
        if (!(rho_center > 0.0)) {
          continue;
        }
        const double temp_center = static_cast<double>(temperature[index]);
        if (temp_center > static_cast<double>(params.temperature_threshold)) {
          continue;
        }

        // Compute local mean molecular weight (metals with A=16) and density thresholds.
        double mu_cell = (static_cast<double>(Mu) > 0.0) ? static_cast<double>(Mu) : 0.6;
        double od_thresh = fixed_od_thresh;
        double sec_od_thresh = fixed_sec_od_thresh;
        if (MultiSpecies > 0) {
          double n_per_rho_mh =
              0.25 * (read_fraction_at(HeINum, index) + read_fraction_at(HeIINum, index) +
                      read_fraction_at(HeIIINum, index)) +
              read_fraction_at(HINum, index) + read_fraction_at(HIINum, index) +
              read_fraction_at(DeNum, index);
          if (MultiSpecies > 1) {
            n_per_rho_mh +=
                read_fraction_at(HMNum, index) +
                0.5 * (read_fraction_at(H2INum, index) + read_fraction_at(H2IINum, index));
          }
          if (eff_metal_num >= 0) {
            n_per_rho_mh += read_fraction_at(eff_metal_num, index) / kMeanMetalMolecularWeight;
          }
          mu_cell = (n_per_rho_mh > 1.0e-30) ? (1.0 / n_per_rho_mh) : mu_cell;
          od_thresh = static_cast<double>(StarMakerOverDensityThreshold) * mu_cell * mh /
                      static_cast<double>(DensityUnits);
          sec_od_thresh = static_cast<double>(sec_overdens_param) * mu_cell * mh /
                          static_cast<double>(DensityUnits);
        }

        if (!(rho_center > od_thresh)) {
          continue;
        }

        // Compute dynamical time, optional Jeans mass threshold, and converging velocity check.
        const double center_mass_msun = rho_center * code_dens_to_msun;
        const double dm_here = (dmfield != nullptr) ? static_cast<double>(dmfield[index]) : 0.0;
        const double dtot_cgs =
            std::max(rho_center + dm_here, 1.0e-60) * static_cast<double>(DensityUnits);
        const double tdyn_code =
            std::sqrt(3.0 * pi / (32.0 * GravConst * dtot_cgs)) / static_cast<double>(TimeUnits);

        double jeans_mass_msun = -1.0;
        if (StarMakerUseJeansMass) {
          const double cs2 =
              (kboltz / (std::max(mu_cell, 1.0e-6) * mh)) * std::max(temp_center, 1.0);
          const double rho_gas_cgs = rho_center * static_cast<double>(DensityUnits);
          jeans_mass_msun =
              (pi / (6.0 * std::sqrt(rho_gas_cgs)) * std::pow(pi * cs2 / GravConst, 1.5)) /
              SolarMass;
        }
        if (jeans_mass_msun > center_mass_msun) {
          continue;
        }

        if (params.check_velocity_div != 0) {
          double vel_div = 0.0;
          if (is_zeus) {
            vel_div = static_cast<double>(bf[Vel1Num][index + xo] - bf[Vel1Num][index]) / dx +
                      static_cast<double>(bf[Vel2Num][index + yo] - bf[Vel2Num][index]) / dy +
                      static_cast<double>(bf[Vel3Num][index + zo] - bf[Vel3Num][index]) / dz;
          } else {
            vel_div =
                static_cast<double>(bf[Vel1Num][index + xo] - bf[Vel1Num][index - xo]) /
                    (2.0 * dx) +
                static_cast<double>(bf[Vel2Num][index + yo] - bf[Vel2Num][index - yo]) /
                    (2.0 * dy) +
                static_cast<double>(bf[Vel3Num][index + zo] - bf[Vel3Num][index - zo]) / (2.0 * dz);
          }
          if (!(vel_div < 0.0)) {
            continue;
          }
        }

        // Compute clamped active-interior stencil bounds (never touching ghost zones
        // or subgrid-covered cells).
        const int istart = std::min(i - gs0, stencil_half);
        const int iend = std::min(ge0 - i, stencil_half);
        const int jstart = std::min(j - gs1, stencil_half);
        const int jend = std::min(ge1 - j, stencil_half);
        const int kstart = std::min(k - gs2, stencil_half);
        const int kend = std::min(ge2 - k, stencil_half);

        // Step 5: Accumulate stencil gas/metal/H2 mass, classify Pop III, and test pstar.
        // Fix donor Bug #1: reset stencil accumulators cleanly before the 3^3 loop!
        double bmass_msun = 0.0;
        double metal_mass_msun = 0.0;
        double h2_mass_msun = 0.0;
        int num_sf_cells = 0;

        for (int kl = -kstart; kl <= kend; ++kl) {
          for (int jl = -jstart; jl <= jend; ++jl) {
            for (int il = -istart; il <= iend; ++il) {
              const int loc_idx = (i + il) + ((j + jl) + (k + kl) * ny) * nx;
              if (under_subgrid != nullptr && under_subgrid[loc_idx] != static_cast<Real>(0)) {
                continue;
              }
              const double loc_rho = static_cast<double>(bf[DensNum][loc_idx]);
              const double loc_temp = static_cast<double>(temperature[loc_idx]);
              if (loc_rho > sec_od_thresh &&
                  loc_temp < static_cast<double>(params.temperature_threshold)) {
                const double cell_m_msun = loc_rho * code_dens_to_msun;
                bmass_msun += cell_m_msun;
                if (eff_metal_num >= 0) {
                  metal_mass_msun += read_fraction_at(eff_metal_num, loc_idx) * cell_m_msun;
                }
                if (MultiSpecies > 1 && H2INum >= 0 && H2IINum >= 0) {
                  h2_mass_msun +=
                      (read_fraction_at(H2INum, loc_idx) + read_fraction_at(H2IINum, loc_idx)) *
                      cell_m_msun;
                }
                ++num_sf_cells;
              }
            }
          }
        }

        // Classify Pop III by critical Z or Chiaki et al. (2017) C/Fe when Z_crit < 0.
        const double z_stencil = (bmass_msun > 0.0) ? (metal_mass_msun / bmass_msun) : 0.0;
        bool form_pop3 = false;
        if (chem_cfg.pop3_formation != 0) {
          if (PopIIIMetalCriticalFraction > static_cast<Real>(0)) {
            form_pop3 = (z_stencil <= static_cast<double>(PopIIIMetalCriticalFraction));
          } else {
            const double c_frac =
                read_fraction_at(CDensityNum, index) + read_dust_element_fraction_at(6, index);
            const double fe_frac =
                read_fraction_at(FeDensityNum, index) + read_dust_element_fraction_at(26, index);
            const double h_frac = read_total_h_fraction_at(index, z_stencil);
            form_pop3 = !IsAbovePopIIIChiakiThreshold(c_frac, fe_frac, h_frac);
          }
        }

        // Check Pop III H2 threshold before mass gate and RNG draw so non-H2-rich metal-free
        // cells skip cleanly without consuming RNG or falling back to Pop II.
        if (form_pop3 && MultiSpecies > 1) {
          const double h2_frac_stencil = (bmass_msun > 0.0) ? (h2_mass_msun / bmass_msun) : 0.0;
          if (!(h2_frac_stencil > static_cast<double>(PopIIIH2CriticalFraction))) {
            continue;
          }
        }

        // Fix donor Bug #2: use `continue` (NEVER `break`, which aborted the rest of the x-row!).
        // Under AEOS IndividualStarPopIIIFormation, Pop III always gates against
        // PopIIIUpperMassCutoff and sf_gas_mass_threshold independently of legacy
        // PopIIIInitialMassFunction.
        const double pop3_req_max_msun = (PopIIIUpperMassCutoff > static_cast<Real>(0))
                                             ? static_cast<double>(PopIIIUpperMassCutoff)
                                             : 300.0;
        const double req_upper_cutoff_msun =
            form_pop3 ? pop3_req_max_msun : static_cast<double>(params.imf_upper_mass_cutoff);
        const double max_convertible_msun = bmass_msun * static_cast<double>(params.mass_fraction);
        if (num_sf_cells <= 0 || max_convertible_msun < req_upper_cutoff_msun ||
            max_convertible_msun <= static_cast<double>(params.sf_gas_mass_threshold)) {
          continue;
        }

        const double star_fraction =
            std::min(static_cast<double>(StarMakerMassEfficiency) *
                         static_cast<double>(time_step_code) / std::max(tdyn_code, 1.0e-30),
                     1.0);
        const double mass_to_stars_msun = star_fraction * bmass_msun;
        const double pstar = mass_to_stars_msun / static_cast<double>(params.sf_gas_mass_threshold);

        std::uint32_t stream = 0U;
        const std::int64_t cell_key = static_cast<std::int64_t>(index);
        const double r_sf =
            SplitMix64Uniform01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
        if (!(r_sf < pstar)) {
          continue;
        }

        // Step 6: Draw stellar masses from the IMF up to 95% of the stencil gas budget.
        struct PendingStarDraw {
          double total_mass_msun;
          double birth_mass_msun;
          double secondary_mass_msun;
          int ptype;
          bool is_pop3;
          bool is_binary;
        };
        std::vector<PendingStarDraw> draws;
        double sum_mass_msun = 0.0;
        double mass_counter_msun = static_cast<double>(params.sf_gas_mass_threshold);

        if (form_pop3) {
          const auto &pop3_imf = PopIIIImfTable();
          const auto &nsm_params = GlobalPopIIINSMParams();
          const double min_comp_msun = std::max(0.1, static_cast<double>(PopIIILowerMassCutoff));
          while (mass_counter_msun > 0.0 &&
                 (ii + static_cast<int>(draws.size())) < max_new_particles) {
            const double u_imf =
                SplitMix64Uniform01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
            const double m_draw = pop3_imf.is_initialized() ? pop3_imf.sample_mass_msun(u_imf)
                                                            : static_cast<double>(PopIIIStarMass);
            if (sum_mass_msun + m_draw > 0.95 * bmass_msun) {
              break;
            }
            // Optionally draw a Pop III binary companion if both masses fit under 0.95*bmass.
            double m_sec = 0.0;
            bool is_bin = false;
            if (nsm_params.enabled != 0) {
              const std::int64_t comp_key =
                  cell_key * 1024 + static_cast<std::int64_t>(draws.size());
              if (DrawPopIIIBinaryCompanion(static_cast<PINT>(grid_id_key), comp_key, level_cycle,
                                            m_draw, min_comp_msun, nsm_params, m_sec)) {
                if (sum_mass_msun + m_draw + m_sec <= 0.95 * bmass_msun) {
                  is_bin = true;
                } else {
                  m_sec = 0.0;
                }
              }
            }
            const double m_tot = m_draw + m_sec;
            draws.push_back(
                {m_tot, m_draw, m_sec, -PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII, true, is_bin});
            sum_mass_msun += m_tot;
            mass_counter_msun -= m_tot;
            ++created_pop3;
          }
          // Pop I/II: emit resolved stars >= floor and pool lighter draws into one particle.
        } else {
          const auto &imf = PrimaryImfTable();
          double unresolved_pool_msun = 0.0;
          while (mass_counter_msun > 0.0 &&
                 (ii + static_cast<int>(draws.size()) + 1) < max_new_particles) {
            const double u_imf =
                SplitMix64Uniform01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
            const double m_draw = imf.sample_mass_msun(u_imf);
            if (sum_mass_msun + m_draw > 0.95 * bmass_msun) {
              break;
            }
            if (m_draw < effective_mass_floor_msun) {
              unresolved_pool_msun += m_draw;
              total_unresolved_msun += m_draw;
              ++pooled_unresolved_draws;
            } else {
              draws.push_back({m_draw, m_draw, 0.0, -PARTICLE_TYPE_INDIVIDUAL_STAR, false, false});
              ++created_resolved;
            }
            sum_mass_msun += m_draw;
            mass_counter_msun -= m_draw;
          }
          if (unresolved_pool_msun > 0.0 &&
              (ii + static_cast<int>(draws.size())) < max_new_particles) {
            // Positive +PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED so RankStarTable never enrolls it!
            draws.push_back({unresolved_pool_msun, unresolved_pool_msun, 0.0,
                             PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED, false, false});
            ++created_unresolved_pools;
          }
        }

        if (draws.empty() || !(sum_mass_msun > 0.0)) {
          continue;
        }
        if (sum_mass_msun > 0.99 * bmass_msun) {
          ENZO_VFAIL(
              "RunIndividualStarMakerOnGrid: drawn stellar mass ({:.6e} Msun) exceeds 0.99 * "
              "stencil gas mass ({:.6e} Msun).\n",
              sum_mass_msun, bmass_msun);
        }

        // Step 7: Local 7-point density-weighted gas mean velocity (ZEUS face-averaged).
        const double rho7 = static_cast<double>(bf[DensNum][index] + bf[DensNum][index - xo] +
                                                bf[DensNum][index + xo] + bf[DensNum][index - yo] +
                                                bf[DensNum][index + yo] + bf[DensNum][index - zo] +
                                                bf[DensNum][index + zo]);
        double umean = 0.0, vmean = 0.0, wmean = 0.0;
        if (rho7 > 0.0) {
          if (is_zeus) {
            auto zeus_avg = [&](int vnum, int step) -> double {
              return (0.5 * static_cast<double>(bf[vnum][index] + bf[vnum][index + step]) *
                          static_cast<double>(bf[DensNum][index]) +
                      0.5 *
                          static_cast<double>(bf[vnum][index - xo] + bf[vnum][index - xo + step]) *
                          static_cast<double>(bf[DensNum][index - xo]) +
                      0.5 *
                          static_cast<double>(bf[vnum][index + xo] + bf[vnum][index + xo + step]) *
                          static_cast<double>(bf[DensNum][index + xo]) +
                      0.5 *
                          static_cast<double>(bf[vnum][index - yo] + bf[vnum][index - yo + step]) *
                          static_cast<double>(bf[DensNum][index - yo]) +
                      0.5 *
                          static_cast<double>(bf[vnum][index + yo] + bf[vnum][index + yo + step]) *
                          static_cast<double>(bf[DensNum][index + yo]) +
                      0.5 *
                          static_cast<double>(bf[vnum][index - zo] + bf[vnum][index - zo + step]) *
                          static_cast<double>(bf[DensNum][index - zo]) +
                      0.5 *
                          static_cast<double>(bf[vnum][index + zo] + bf[vnum][index + zo + step]) *
                          static_cast<double>(bf[DensNum][index + zo])) /
                     rho7;
            };
            umean = zeus_avg(Vel1Num, xo);
            vmean = zeus_avg(Vel2Num, yo);
            wmean = zeus_avg(Vel3Num, zo);
            // Collocated solvers weight cell-centered velocities directly by neighbor density.
          } else {
            auto cell_avg = [&](int vnum) -> double {
              return static_cast<double>(bf[vnum][index] * bf[DensNum][index] +
                                         bf[vnum][index - xo] * bf[DensNum][index - xo] +
                                         bf[vnum][index + xo] * bf[DensNum][index + xo] +
                                         bf[vnum][index - yo] * bf[DensNum][index - yo] +
                                         bf[vnum][index + yo] * bf[DensNum][index + yo] +
                                         bf[vnum][index - zo] * bf[DensNum][index - zo] +
                                         bf[vnum][index + zo] * bf[DensNum][index + zo]) /
                     rho7;
            };
            umean = cell_avg(Vel1Num);
            vmean = cell_avg(Vel2Num);
            wmean = cell_avg(Vel3Num);
          }
        }

        // Sample cell birth chemical fractions once for all stars born in this cell event.
        if (num_tags > 0) {
          const double h_tot_frac = read_total_h_fraction_at(index, z_stencil);
          const double he_tot_frac = read_total_he_fraction_at(index, z_stencil);
          for (int t = 0; t < num_tags; ++t) {
            const field_type ft = schema_fields[static_cast<std::size_t>(t)];
            double fval = 0.0;
            if (ft == enzo::chem::primary_element_field(1)) {
              fval = h_tot_frac;
            } else if (ft == enzo::chem::primary_element_field(2)) {
              fval = he_tot_frac;
            } else {
              fval = read_fraction_at(tag_baryon_idx[static_cast<std::size_t>(t)], index);
              if (has_dust_fields && enzo::chem::is_primary_element_density(ft)) {
                fval += read_dust_element_fraction_at(enzo::chem::element_atomic_number(ft), index);
              }
            }
            cell_tag_fractions[static_cast<std::size_t>(t)] = static_cast<Real>(fval);
          }
        }

        // Step 8: Emit particles with uniform sub-cell positions and Gaussian velocity kicks.
        const FLOAT x_left = g.GetCellLeftEdge(0, i);
        const FLOAT y_left = g.GetCellLeftEdge(1, j);
        const FLOAT z_left = g.GetCellLeftEdge(2, k);
        const auto &parsec = ParsecZamsTable::instance();

        for (const PendingStarDraw &dr : draws) {
          double lifetime_code = static_cast<double>(huge_number);
          if (dr.ptype == -PARTICLE_TYPE_INDIVIDUAL_STAR) {
            const ParsecStellarPoint spt = parsec.interpolate(dr.birth_mass_msun, z_stencil, true);
            lifetime_code = spt.lifetime_s / static_cast<double>(TimeUnits);
          } else if (dr.ptype == -PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII) {
            lifetime_code =
                ComputePopIIILifetimeSeconds(dr.birth_mass_msun) / static_cast<double>(TimeUnits);
          }

          const double ux =
              SplitMix64Uniform01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
          const double uy =
              SplitMix64Uniform01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
          const double uz =
              SplitMix64Uniform01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
          const FLOAT p_pos[3] = {
              x_left + static_cast<FLOAT>(ux * dx),
              y_left + static_cast<FLOAT>(uy * dy),
              z_left + static_cast<FLOAT>(uz * dz),
          };

          const double gx =
              SplitMix64Normal01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
          const double gy =
              SplitMix64Normal01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
          const double gz =
              SplitMix64Normal01(rng_seed, grid_id_key, cell_key, level_cycle, stream++);
          const Real p_vel[3] = {
              static_cast<Real>(umean + gx * sigma_1d_code),
              static_cast<Real>(vmean + gy * sigma_1d_code),
              static_cast<Real>(wmean + gz * sigma_1d_code),
          };

          // Store ParticleMass in Enzo density-equivalent code units: (M_code / dx*dy*dz).
          // For binaries, ParticleMass holds M1 + M2 while p_attr[3] records primary M1.
          const Real pmass_dens_code = static_cast<Real>(dr.total_mass_msun / code_dens_to_msun);
          const Real p_attr[4] = {
              static_cast<Real>(g.ReturnTime()),
              static_cast<Real>(lifetime_code),
              static_cast<Real>(z_stencil),
              static_cast<Real>(dr.birth_mass_msun),
          };

          temp_particle_grid.SetParticleAt(ii, pmass_dens_code, INT_UNDEFINED, dr.ptype, p_pos,
                                           p_vel, p_attr, 4);

          enzo::particles::StarChemicalEntryHeaderPOD ch_hdr{};
          ch_hdr.id = -1;
          ch_hdr.birth_time = static_cast<Coord>(g.ReturnTime());
          ch_hdr.death_time = static_cast<Coord>(0);
          ch_hdr.birth_mass_msun = static_cast<Real>(dr.birth_mass_msun);
          ch_hdr.metallicity = static_cast<Real>(z_stencil);
          ch_hdr.particle_type = static_cast<std::int32_t>(enzo::abs(dr.ptype));
          ch_hdr.snia_channel = -1;
          ch_hdr.pop3_flag = dr.is_pop3 ? 1U : 0U;
          if (dr.is_binary) {
            ch_hdr.secondary_birth_mass_msun = static_cast<Real>(dr.secondary_mass_msun);
            ch_hdr.binary_stage = static_cast<std::uint8_t>(PopIIIBinaryStage::kBothAlive);
            ch_hdr.origin_individual_star = 1U;
          }
          chem_tbl.stage_pending_grid_birth(&g, ch_hdr, cell_tag_fractions, p_pos);

          ++ii;
        }

        total_mass_sf_msun += sum_mass_msun;

        // Step 9: Drain stencil gas density in matching Msun units (standalone scales scalars).
        // Fix donor Bug #4: both sum_mass_msun and bmass_msun are in Msun
        // (never mix code mass & Msun!).
        const double drain_frac = std::clamp(sum_mass_msun / bmass_msun, 0.0, 0.99);
        const double retain_factor = 1.0 - drain_frac;
        for (int kl = -kstart; kl <= kend; ++kl) {
          for (int jl = -jstart; jl <= jend; ++jl) {
            for (int il = -istart; il <= iend; ++il) {
              const int loc_idx = (i + il) + ((j + jl) + (k + kl) * ny) * nx;
              if (under_subgrid != nullptr && under_subgrid[loc_idx] != static_cast<Real>(0)) {
                continue;
              }
              const double loc_rho = static_cast<double>(bf[DensNum][loc_idx]);
              const double loc_temp = static_cast<double>(temperature[loc_idx]);
              if (loc_rho > sec_od_thresh &&
                  loc_temp < static_cast<double>(params.temperature_threshold)) {
                bf[DensNum][loc_idx] = static_cast<Real>(loc_rho * retain_factor);
                if (!color_fields_are_fractions) {
                  for (int f_idx : standalone_passive_fields) {
                    bf[f_idx][loc_idx] =
                        static_cast<Real>(static_cast<double>(bf[f_idx][loc_idx]) * retain_factor);
                  }
                }
              }
            }
          }
        }
      }
    }
  }

  // Update caller particle count and emit optional per-grid creation summary when debug is set.
  const int total_created_here = ii - num_new_particles_inout;
  if (debug && total_created_here > 0) {
    enzo::print(
        "P({}): IndividualStarMaker: {} new particles (PopI/II={}, PopIII={}, UnresolvedPools={} "
        "[{} draws], TotalMass={:.4e} Msun, UnresolvedMass={:.4e} Msun)\n",
        MyProcessorNumber, total_created_here, created_resolved, created_pop3,
        created_unresolved_pools, pooled_unresolved_draws, total_mass_sf_msun,
        total_unresolved_msun);
  }

  num_new_particles_inout = ii;
  return SUCCESS;
}

}  // namespace enzo::star
