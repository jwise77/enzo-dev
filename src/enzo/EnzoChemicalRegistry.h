/***********************************************************************
/
/  EXTENSIBLE PERIODIC-TABLE ELEMENT & NUCLEOSYNTHETIC TRACER REGISTRY
/
/  PURPOSE:
/    Single source of truth for periodic-table chemical elements (Z = 1..92),
/    solar abundance tables (Asplund et al. 2009; Lodders 2003), static
/    baryon/particle HDF5 dataset labels, parameter parsing/serialization,
/    and startup baryon-field capacity validation.
/
************************************************************************/

#ifndef ENZO_CHEMICAL_REGISTRY_H_
#define ENZO_CHEMICAL_REGISTRY_H_

#include <cstdio>
#include <string>
#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"

class grid;
struct LevelHierarchyEntry;

namespace enzo {
namespace init {
class FieldSchema;
}  // namespace init

namespace chem {

enum class SolarAbundanceTable : int {
  kAsplund2009 = 0,
  kLodders2003 = 1,
};

struct ElementDescriptor {
  int atomic_number;          // Z = 1..92 (0 for sentinel index 0)
  const char *symbol;         // IUPAC symbol ("H" .. "U")
  const char *baryon_label;   // Static "<Sym>_Density"
  const char *pop3_label;     // Static "<Sym>_Density_2"
  const char *star_label;     // Static "<Sym>_fraction"
  const char *pop3_star_lbl;  // Static "PopIII_<Sym>_fraction"
  double atomic_weight_amu;   // Standard atomic weight [amu]
  double eps_asplund09;       // log10(N_X / N_H) + 12 (-99.0 if short-lived radioactive)
  double eps_lodders03;       // log10(N_X / N_H) + 12 (-99.0 if short-lived radioactive)
};

// Runtime chemical-tracer & multi-element configuration.
struct ChemicalRegistryConfig {
  std::vector<int> atomic_numbers;        // Unique tracked Z in [1, 92] (preserves user order)
  std::vector<int> reset_atomic_numbers;  // Z list to reset on restart when reset_abundances != 0
  int solar_table = 0;                    // 0 = Asplund (2009), 1 = Lodders (2003)
  int scaled_solar_init = 0;              // Initialize element fields to ScaledSolarMassFraction(Z)
  int reset_abundances = 0;               // Reset listed element fields on first step after restart
  int follow_stellar_yields = 0;          // IndividualStarFollowStellarYields
  int pop3_separate_yields = 0;           // IndividualStarPopIIISeparateYields
  int track_agb_metal_density = 0;        // IndividualStarTrackAGBMetalDensity
  int pop3_formation = 0;                 // IndividualStarPopIIIFormation
  int track_wind_density = 0;             // IndividualStarTrackWindDensity
  int track_sn_metal_density = 0;         // IndividualStarTrackSNMetalDensity
  int snia_model = 2;      // IndividualStarSNIaModel (0=off, 1=powerlaw, 2=Ruiter 4ch)
  int rprocess_model = 0;  // IndividualStarRProcessModel
  std::vector<double> galaxy_disk_fractions;
  std::vector<double> galaxy_halo_fractions;

  void clear() {
    atomic_numbers.clear();
    reset_atomic_numbers.clear();
    galaxy_disk_fractions.clear();
    galaxy_halo_fractions.clear();
    solar_table = 0;
    scaled_solar_init = 0;
    reset_abundances = 0;
    follow_stellar_yields = 0;
    pop3_separate_yields = 0;
    track_agb_metal_density = 0;
    pop3_formation = 0;
    track_wind_density = 0;
    track_sn_metal_density = 0;
    snia_model = 2;
    rprocess_model = 0;
  }

  // Count of tracked elements with Z >= 3 (H and He use primordial MultiSpecies fields).
  int num_baryon_element_fields() const noexcept {
    int n = 0;
    for (int z : atomic_numbers) {
      if (z >= 3 && z <= kMaxAtomicNumber) {
        ++n;
      }
    }
    return n;
  }

  bool has_any_baryon_chemical_fields(int multi_metals_flag) const noexcept {
    if (multi_metals_flag == 2) {
      return true;
    }
    if (!atomic_numbers.empty() && (follow_stellar_yields != 0 || multi_metals_flag >= 2)) {
      return true;
    }
    return (track_agb_metal_density != 0) || (pop3_formation != 0 && follow_stellar_yields != 0) ||
           (track_wind_density != 0) || (track_sn_metal_density != 0) || (rprocess_model != 0);
  }
};

// Global singleton configuration (reset in SetDefaultGlobalValues).
ChemicalRegistryConfig &GlobalConfig() noexcept;

// Periodic-table descriptor lookup (Z in [1, 92]; returns sentinel Z=0 descriptor if out of range).
const ElementDescriptor &GetElementDescriptor(int atomic_number) noexcept;

// Case-insensitive symbol lookup ("Fe", "fe", "FE" -> 26; returns 0 if unknown).
int LookupAtomicNumberBySymbol(const char *symbol) noexcept;

// Static labels for any FieldType in ElementDensityBase..ChemicalTracerMax (or legacy tracers).
const char *BaryonFieldLabel(field_type ft) noexcept;
const char *StarAbundanceLabel(field_type ft) noexcept;

// Solar mass fractions (X_sun, Y_sun, Z_sun) and elemental abundances.
double SolarHydrogenMassFraction(int table = 0) noexcept;
double SolarHeliumMassFraction(int table = 0) noexcept;
double SolarMetalMassFraction(int table = 0) noexcept;
bool HasSolarAbundance(int atomic_number, int table = 0) noexcept;
double SolarLogAbundance(int atomic_number, int table = 0);
double AtomicWeightAmu(int atomic_number);
double AtomicMassCgs(int atomic_number);

// Mass fraction f_X(Z) = 10^(eps_X - 12) * X_sun * (A_X / A_H) * (Z / Z_sun) for Z_atomic >= 3.
double ScaledSolarMassFraction(double metallicity_mass_frac, int atomic_number, int table = 0);

// Limongi & Chieffi low-metallicity ([Fe/H] <= -1) alpha-enhancement in dex ([X/Fe]).
// Fixes donor PR #233 typo where Ti (Z=22) was assigned to V (Z=23).
double LimongiAlphaEnhancementDex(int atomic_number) noexcept;

// Thielemann et al. (1986) W7 Type Ia supernova yield in solar masses (atomic_number <= 0 -> M_tot).
double SNIaW7YieldMsun(int atomic_number) noexcept;

// Flexible parser accepting space- or comma-separated atomic numbers OR element symbols.
// Ignores non-positive legacy sentinels (-1, 0) for atomic-number lists, deduplicates while
// preserving order, and throws ENZO_VFAIL on invalid symbols or atomic numbers > 92.
bool ParseElementListParam(const char *line, const char *key, std::vector<int> &out_atomic_numbers);

// Parses a list of floating-point fractions of arbitrary length on a parameter line.
bool ParseFractionListParam(const char *line, const char *key, std::vector<double> &out_fractions);

// Parameter I/O hooks called from SetDefaultGlobalValues, ReadParameterFile, WriteParameterFile.
void ResetGlobalConfigDefaults() noexcept;
int ReadChemicalRegistryParam(const char *line, ChemicalRegistryConfig &cfg = GlobalConfig());
void FinalizeChemicalRegistryConfig(int &multi_metals_flag,
                                    ChemicalRegistryConfig &cfg = GlobalConfig());
void WriteChemicalRegistryParams(std::FILE *fptr,
                                 const ChemicalRegistryConfig &cfg = GlobalConfig());

// Appends all active primary elements (Z >= 3), optional Pop III separate elements, and enabled
// nucleosynthetic channel tracers onto a FieldSchema (skipping any field already present).
void AppendChemicalTracersToSchema(enzo::init::FieldSchema &schema, int multi_metals_flag,
                                   const ChemicalRegistryConfig &cfg = GlobalConfig());

// Initializes registered chemical element & channel tracer fields on a grid using either explicit
// per-element mass fractions (mapped onto cfg.atomic_numbers for Z >= 3), scaled-solar fractions
// proportional to the cell's Metallicity / Density, or tiny_number * Density floor.
void InitializeGridChemicalTracerFields(grid &g,
                                        const std::vector<double> *explicit_z_fractions = nullptr,
                                        const ChemicalRegistryConfig &cfg = GlobalConfig());

// Disk vs. halo chemical tracer initialization for GalaxySimulationInitializeGrid.
void InitializeGalaxyGridChemicalTracerFields(grid &g,
                                              const std::vector<std::uint8_t> &is_disk_cell,
                                              const ChemicalRegistryConfig &cfg = GlobalConfig());

// Resets configured element densities to tiny_number * Density across the hierarchy on restart.
int ResetAbundancesOnHierarchy(LevelHierarchyEntry *LevelArray[],
                               ChemicalRegistryConfig &cfg = GlobalConfig());

// Formats and enforces the compiled ENZO_MAX_BARYONS limit with a descriptive category breakdown.
// Note: Enzo reserves 1 slot at BaryonField[NumberOfBaryonFields] for internal under-subgrid
// masking (Grid_ZeroSolutionUnderSubgrid.C), so active simulation fields must satisfy
// total_requested < MAX_NUMBER_OF_BARYON_FIELDS (or <= max_allowed_active_fields).
std::string FormatBaryonFieldCapacityError(int total_requested, const int *field_types,
                                           int stored_count, const char *context,
                                           int compiled_max_baryons = MAX_NUMBER_OF_BARYON_FIELDS);

void ValidateBaryonFieldCapacity(int total_requested, const int *field_types, int stored_count,
                                 const char *context);

}  // namespace chem
}  // namespace enzo

#endif  // ENZO_CHEMICAL_REGISTRY_H_
