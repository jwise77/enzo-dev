/***********************************************************************
/
/  EXTENSIBLE PERIODIC-TABLE ELEMENT & NUCLEOSYNTHETIC TRACER REGISTRY
/
************************************************************************/

#include "EnzoChemicalRegistry.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "EnzoPhysConstants.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#include "cooling/CoupledDust.h"
#include "phys_constants.h"
#include "star/PopIIINSMPhysics.h"

int FindField(int f, int farray[], int n);

namespace enzo {
namespace chem {

namespace {

#define ENZO_ELEM_ROW(Z, SYM, AMU, ASP09, LOD03)                                             \
  {Z,   SYM,   SYM "_Density", SYM "_Density_2", SYM "_fraction", "PopIII_" SYM "_fraction", \
   AMU, ASP09, LOD03}

// Full IUPAC periodic table Z = 1..92 (H through U) with Asplund et al. (2009, ARA&A 47, 481,
// Table 1 photospheric with meteoritic fallback) and Lodders (2003, ApJ 591, 1220) solar
// logarithmic abundances eps_X = log10(N_X / N_H) + 12.0. Short-lived radioactive elements
// without meteoritic solar abundances (Tc, Pm, Po..Ac, Pa) carry -99.0.
constexpr ElementDescriptor kPeriodicTableData[kMaxAtomicNumber + 1] = {
    {0, "", "Metal_Density", "PopIII_Metal_Density", "metallicity_fraction",
     "PopIII_metal_fraction", 0.0, -99.0, -99.0},
    ENZO_ELEM_ROW(1, "H", 1.007900, 12.00, 12.00),
    ENZO_ELEM_ROW(2, "He", 4.002600, 10.93, 10.984),
    ENZO_ELEM_ROW(3, "Li", 6.941000, 1.05, 3.35),
    ENZO_ELEM_ROW(4, "Be", 9.012200, 1.38, 1.48),
    ENZO_ELEM_ROW(5, "B", 10.811000, 2.70, 2.85),
    ENZO_ELEM_ROW(6, "C", 12.010700, 8.43, 8.46),
    ENZO_ELEM_ROW(7, "N", 14.006700, 7.83, 7.90),
    ENZO_ELEM_ROW(8, "O", 15.999400, 8.69, 8.76),
    ENZO_ELEM_ROW(9, "F", 18.998400, 4.56, 4.53),
    ENZO_ELEM_ROW(10, "Ne", 20.179700, 7.93, 7.95),
    ENZO_ELEM_ROW(11, "Na", 22.989700, 6.24, 6.37),
    ENZO_ELEM_ROW(12, "Mg", 24.305000, 7.60, 7.62),
    ENZO_ELEM_ROW(13, "Al", 26.981500, 6.45, 6.54),
    ENZO_ELEM_ROW(14, "Si", 28.085500, 7.51, 7.61),
    ENZO_ELEM_ROW(15, "P", 30.973800, 5.41, 5.54),
    ENZO_ELEM_ROW(16, "S", 32.065000, 7.12, 7.26),
    ENZO_ELEM_ROW(17, "Cl", 35.453000, 5.50, 5.33),
    ENZO_ELEM_ROW(18, "Ar", 39.948000, 6.40, 6.62),
    ENZO_ELEM_ROW(19, "K", 39.098000, 5.03, 5.18),
    ENZO_ELEM_ROW(20, "Ca", 40.078000, 6.34, 6.41),
    ENZO_ELEM_ROW(21, "Sc", 44.955912, 3.15, 3.15),
    ENZO_ELEM_ROW(22, "Ti", 47.867000, 4.95, 5.00),
    ENZO_ELEM_ROW(23, "V", 50.941500, 3.93, 4.07),
    ENZO_ELEM_ROW(24, "Cr", 51.996100, 5.64, 5.72),
    ENZO_ELEM_ROW(25, "Mn", 54.938045, 5.43, 5.58),
    ENZO_ELEM_ROW(26, "Fe", 55.845000, 7.50, 7.54),
    ENZO_ELEM_ROW(27, "Co", 58.933195, 4.99, 4.98),
    ENZO_ELEM_ROW(28, "Ni", 58.693400, 6.22, 6.29),
    ENZO_ELEM_ROW(29, "Cu", 63.546000, 4.19, 4.34),
    ENZO_ELEM_ROW(30, "Zn", 65.380000, 4.56, 4.70),
    ENZO_ELEM_ROW(31, "Ga", 69.723000, 3.04, 3.17),
    ENZO_ELEM_ROW(32, "Ge", 72.640000, 3.65, 3.70),
    ENZO_ELEM_ROW(33, "As", 74.921600, 2.30, 2.40),
    ENZO_ELEM_ROW(34, "Se", 78.960000, 3.34, 3.43),
    ENZO_ELEM_ROW(35, "Br", 79.904000, 2.54, 2.67),
    ENZO_ELEM_ROW(36, "Kr", 83.798000, 3.25, 3.36),
    ENZO_ELEM_ROW(37, "Rb", 85.467800, 2.52, 2.43),
    ENZO_ELEM_ROW(38, "Sr", 87.620000, 2.87, 2.99),
    ENZO_ELEM_ROW(39, "Y", 88.905850, 2.21, 2.28),
    ENZO_ELEM_ROW(40, "Zr", 91.224000, 2.58, 2.67),
    ENZO_ELEM_ROW(41, "Nb", 92.906380, 1.46, 1.49),
    ENZO_ELEM_ROW(42, "Mo", 95.960000, 1.88, 2.03),
    ENZO_ELEM_ROW(43, "Tc", 97.907200, -99.0, -99.0),
    ENZO_ELEM_ROW(44, "Ru", 101.070000, 1.75, 1.89),
    ENZO_ELEM_ROW(45, "Rh", 102.905500, 0.91, 1.18),
    ENZO_ELEM_ROW(46, "Pd", 106.420000, 1.57, 1.77),
    ENZO_ELEM_ROW(47, "Ag", 107.868200, 0.94, 1.30),
    ENZO_ELEM_ROW(48, "Cd", 112.411000, 1.71, 1.81),
    ENZO_ELEM_ROW(49, "In", 114.818000, 0.80, 0.87),
    ENZO_ELEM_ROW(50, "Sn", 118.710000, 2.04, 2.19),
    ENZO_ELEM_ROW(51, "Sb", 121.760000, 1.01, 1.14),
    ENZO_ELEM_ROW(52, "Te", 127.600000, 2.18, 2.30),
    ENZO_ELEM_ROW(53, "I", 126.904470, 1.55, 1.61),
    ENZO_ELEM_ROW(54, "Xe", 131.293000, 2.24, 2.35),
    ENZO_ELEM_ROW(55, "Cs", 132.905452, 1.08, 1.18),
    ENZO_ELEM_ROW(56, "Ba", 137.327000, 2.18, 2.25),
    ENZO_ELEM_ROW(57, "La", 138.905470, 1.10, 1.25),
    ENZO_ELEM_ROW(58, "Ce", 140.116000, 1.58, 1.68),
    ENZO_ELEM_ROW(59, "Pr", 140.907650, 0.72, 0.85),
    ENZO_ELEM_ROW(60, "Nd", 144.242000, 1.42, 1.54),
    ENZO_ELEM_ROW(61, "Pm", 145.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(62, "Sm", 150.360000, 0.96, 1.02),
    ENZO_ELEM_ROW(63, "Eu", 151.964000, 0.52, 0.60),
    ENZO_ELEM_ROW(64, "Gd", 157.250000, 1.07, 1.13),
    ENZO_ELEM_ROW(65, "Tb", 158.925350, 0.30, 0.38),
    ENZO_ELEM_ROW(66, "Dy", 162.500000, 1.10, 1.21),
    ENZO_ELEM_ROW(67, "Ho", 164.930320, 0.48, 0.56),
    ENZO_ELEM_ROW(68, "Er", 167.259000, 0.92, 1.02),
    ENZO_ELEM_ROW(69, "Tm", 168.934210, 0.10, 0.18),
    ENZO_ELEM_ROW(70, "Yb", 173.054000, 0.84, 1.01),
    ENZO_ELEM_ROW(71, "Lu", 174.966800, 0.10, 0.16),
    ENZO_ELEM_ROW(72, "Hf", 178.490000, 0.85, 0.84),
    ENZO_ELEM_ROW(73, "Ta", 180.947880, -0.12, -0.06),
    ENZO_ELEM_ROW(74, "W", 183.840000, 0.85, 0.72),
    ENZO_ELEM_ROW(75, "Re", 186.207000, 0.26, 0.33),
    ENZO_ELEM_ROW(76, "Os", 190.230000, 1.40, 1.44),
    ENZO_ELEM_ROW(77, "Ir", 192.217000, 1.38, 1.42),
    ENZO_ELEM_ROW(78, "Pt", 195.084000, 1.62, 1.75),
    ENZO_ELEM_ROW(79, "Au", 196.966569, 0.92, 0.91),
    ENZO_ELEM_ROW(80, "Hg", 200.590000, 1.17, 1.23),
    ENZO_ELEM_ROW(81, "Tl", 204.383300, 0.90, 0.88),
    ENZO_ELEM_ROW(82, "Pb", 207.200000, 1.75, 2.13),
    ENZO_ELEM_ROW(83, "Bi", 208.980400, 0.65, 0.76),
    ENZO_ELEM_ROW(84, "Po", 209.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(85, "At", 210.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(86, "Rn", 222.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(87, "Fr", 223.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(88, "Ra", 226.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(89, "Ac", 227.000000, -99.0, -99.0),
    ENZO_ELEM_ROW(90, "Th", 232.037700, 0.02, 0.16),
    ENZO_ELEM_ROW(91, "Pa", 231.035880, -99.0, -99.0),
    ENZO_ELEM_ROW(92, "U", 238.028910, -0.54, -0.42),
};

#undef ENZO_ELEM_ROW

// Matches "key = <rhs>" on a parameter line after skipping leading whitespace and ignoring
// empty or '#' comment lines; sets rhs_out to the trimmed RHS value and returns true on match.
bool MatchKeyAndExtractRHS(const char *line, const char *key, const char *&rhs_out) noexcept {
  if (line == nullptr || key == nullptr) {
    return false;
  }
  const char *p = line;
  while (*p != '\0' && std::isspace(static_cast<unsigned char>(*p))) {
    ++p;
  }
  if (*p == '\0' || *p == '#') {
    return false;
  }
  const std::size_t klen = std::strlen(key);
  if (std::strncmp(p, key, klen) != 0) {
    return false;
  }
  p += klen;
  while (*p != '\0' && (*p == ' ' || *p == '\t')) {
    ++p;
  }
  if (*p != '=') {
    return false;
  }
  ++p;
  while (*p != '\0' && (*p == ' ' || *p == '\t')) {
    ++p;
  }
  rhs_out = p;
  return true;
}

// Case-insensitive null-terminated ASCII string equality helper for element symbol matching.
bool EqualsIgnoreCase(const char *a, const char *b) noexcept {
  while (*a != '\0' && *b != '\0') {
    if (std::tolower(static_cast<unsigned char>(*a)) !=
        std::tolower(static_cast<unsigned char>(*b))) {
      return false;
    }
    ++a;
    ++b;
  }
  return *a == '\0' && *b == '\0';
}

}  // namespace

bool IsPopIIINSMRegistryActive() noexcept {
  return enzo::star::GlobalPopIIINSMParams().enabled != 0;
}

bool IsCoupledDustRegistryActive() noexcept {
  return enzo::dust::IsCoupledDustEnabled();
}

ChemicalRegistryConfig &GlobalConfig() noexcept {
  static ChemicalRegistryConfig cfg;
  return cfg;
}

const ElementDescriptor &GetElementDescriptor(int atomic_number) noexcept {
  if (atomic_number >= 1 && atomic_number <= kMaxAtomicNumber) {
    return kPeriodicTableData[atomic_number];
  }
  return kPeriodicTableData[0];
}

// Performs a case-insensitive lookup of an IUPAC element symbol ("H".."U") in
// kPeriodicTableData, returning atomic number Z in [1, 92] or 0 if unrecognized.
int LookupAtomicNumberBySymbol(const char *symbol) noexcept {
  if (symbol == nullptr || symbol[0] == '\0') {
    return 0;
  }
  for (int z = 1; z <= kMaxAtomicNumber; ++z) {
    if (EqualsIgnoreCase(symbol, kPeriodicTableData[z].symbol)) {
      return z;
    }
  }
  return 0;
}

// Maps an Enzo field_type to its static HDF5 baryon dataset label (primary/Pop III
// elements, nucleosynthetic source channels, heating, or custom slots), or nullptr if none.
const char *BaryonFieldLabel(field_type ft) noexcept {
  if (is_primary_element_density(ft)) {
    return kPeriodicTableData[element_atomic_number(ft)].baryon_label;
  }
  if (is_pop3_element_density(ft)) {
    return kPeriodicTableData[element_atomic_number(ft)].pop3_label;
  }
  // Map nucleosynthetic channel metal tracers, radiation heating, and custom slots.
  switch (ft) {
    case Metallicity:
      return "Metal_Density";
    case SNColour:
      return "SN_Colour";
    case MetalSNIaDensity:
      return "SNIa_Metal_Density";
    case MetalSNIIDensity:
      return "SNII_Metal_Density";
    case MetalAGBDensity:
      return "AGB_Metal_Density";
    case MetalPopIIIDensity:
      return "PopIII_Metal_Density";
    case MetalPISNeDensity:
      return "PopIII_PISNe_Metal_Density";
    case MetalWindIntermediateDensity:
      return "Intermediate_Wind_Metal_Density";
    case MetalWindMassiveDensity:
      return "Massive_Wind_Metal_Density";
    case MetalSNIaSChDensity:
      return "SNIa_sCh_Metal_Density";
    case MetalSNIaSDSDensity:
      return "SNIa_SDS_Metal_Density";
    case MetalSNIaHeRSDensity:
      return "SNIa_HeRS_Metal_Density";
    case MetalRProcessDensity:
      return "RProcess_Metal_Density";
    case FUVRate:
      return "FUV_FluxDensity";
    case PeHeatingRate:
      return "Pe_heating_rate";
    case DustCarbonSmall:
      return "Dust_Carbon_Small_Density";
    case DustCarbonLarge:
      return "Dust_Carbon_Large_Density";
    case DustMgSilSmall:
      return "Dust_MgSil_Small_Density";
    case DustMgSilLarge:
      return "Dust_MgSil_Large_Density";
    case DustFeSilSmall:
      return "Dust_FeSil_Small_Density";
    case DustFeSilLarge:
      return "Dust_FeSil_Large_Density";
    default:
      // Map reserved ChemicalTracerBase..ChemicalTracerMax slots above MetalRProcessDensity.
      if (ft >= ChemicalTracerBase && ft <= ChemicalTracerMax) {
        static constexpr const char *kExtraTracerLabels[7] = {
            "Custom_Chemical_Density_0", "Custom_Chemical_Density_1", "Custom_Chemical_Density_2",
            "Custom_Chemical_Density_3", "Custom_Chemical_Density_4", "Custom_Chemical_Density_5",
            "Custom_Chemical_Density_6"};
        const int idx = ft - (MetalRProcessDensity + 1);
        if (idx >= 0 && idx < 7) {
          return kExtraTracerLabels[idx];
        }
      }
      return nullptr;
  }
}

// Maps a chemical field_type to its star-particle HDF5 abundance attribute name (mass
// fraction relative to stellar mass, including ExtraType0/1 aliases), or nullptr if none.
const char *StarAbundanceLabel(field_type ft) noexcept {
  if (is_primary_element_density(ft)) {
    return kPeriodicTableData[element_atomic_number(ft)].star_label;
  }
  if (is_pop3_element_density(ft)) {
    return kPeriodicTableData[element_atomic_number(ft)].pop3_star_lbl;
  }
  // Map channel metal densities and legacy ExtraType0/1 aliases to star attribute names.
  switch (ft) {
    case Metallicity:
      return "metallicity_fraction";
    case MetalSNIaDensity:
      return "snia_metal_fraction";
    case MetalSNIIDensity:
      return "snii_metal_fraction";
    case MetalAGBDensity:
    case ExtraType0:
      return "agb_metal_fraction";
    case MetalPopIIIDensity:
    case ExtraType1:
      return "popIII_metal_fraction";
    case MetalPISNeDensity:
      return "popIII_pisne_metal_fraction";
    case MetalWindIntermediateDensity:
      return "intermediate_wind_metal_fraction";
    case MetalWindMassiveDensity:
      return "massive_wind_metal_fraction";
    case MetalSNIaSChDensity:
      return "snia_sch_metal_fraction";
    case MetalSNIaSDSDensity:
      return "snia_sds_metal_fraction";
    case MetalSNIaHeRSDensity:
      return "snia_hers_metal_fraction";
    case MetalRProcessDensity:
      return "rprocess_metal_fraction";
    default:
      return nullptr;
  }
}

double SolarHydrogenMassFraction(int table) noexcept {
  return (table == 1) ? 0.7110 : 0.7381;
}

double SolarHeliumMassFraction(int table) noexcept {
  return (table == 1) ? 0.2741 : (1.0 - 0.7381 - 0.0134);
}

double SolarMetalMassFraction(int table) noexcept {
  return (table == 1) ? 0.0149 : 0.0134;
}

// Returns true if atomic_number in [1, 92] has a natural solar abundance (eps > -90.0) in
// table 0 (Asplund et al. 2009) or table 1 (Lodders 2003).
bool HasSolarAbundance(int atomic_number, int table) noexcept {
  if (atomic_number < 1 || atomic_number > kMaxAtomicNumber) {
    return false;
  }
  const double eps = (table == 1) ? kPeriodicTableData[atomic_number].eps_lodders03
                                  : kPeriodicTableData[atomic_number].eps_asplund09;
  return eps > -90.0;
}

// Returns solar logarithmic number abundance log10(N_X / N_H) + 12.0 for Z in [1, 92] from
// Asplund et al. (2009, table=0) or Lodders (2003, table=1). Sentinel values Z = 0, -1, -2
// return total solar metal, H, and He mass fractions; throws ENZO_VFAIL if invalid/unstable.
double SolarLogAbundance(int atomic_number, int table) {
  if (table != 0 && table != 1) {
    ENZO_VFAIL("SolarLogAbundance: unsupported solar abundance table {} (expected 0 or 1).\n",
               table);
  }
  if (atomic_number == 0) {
    return SolarMetalMassFraction(table);
  }
  if (atomic_number == -1) {
    return SolarHydrogenMassFraction(table);
  }
  if (atomic_number == -2) {
    return SolarHeliumMassFraction(table);
  }
  if (atomic_number < 1 || atomic_number > kMaxAtomicNumber) {
    ENZO_VFAIL("SolarLogAbundance: atomic number {} out of supported range [1, {}].\n",
               atomic_number, kMaxAtomicNumber);
  }
  const double eps = (table == 1) ? kPeriodicTableData[atomic_number].eps_lodders03
                                  : kPeriodicTableData[atomic_number].eps_asplund09;
  if (eps <= -90.0) {
    ENZO_VFAIL("SolarLogAbundance: short-lived element Z={} ({}) has no natural solar abundance.\n",
               atomic_number, kPeriodicTableData[atomic_number].symbol);
  }
  return eps;
}

double AtomicWeightAmu(int atomic_number) {
  if (atomic_number < 1 || atomic_number > kMaxAtomicNumber) {
    ENZO_VFAIL("AtomicWeightAmu: atomic number {} out of supported range [1, {}].\n", atomic_number,
               kMaxAtomicNumber);
  }
  return kPeriodicTableData[atomic_number].atomic_weight_amu;
}

double AtomicMassCgs(int atomic_number) {
  return AtomicWeightAmu(atomic_number) * enzo::phys::amu_cgs;
}

// Computes solar-scaled mass fraction f_X(Z) = 10^(eps_X - 12) * X_sun * (A_X / A_H) *
// (Z / Z_sun) for Z in [3, 92], returning 0.0 for unstable elements without solar abundances.
double ScaledSolarMassFraction(double metallicity_mass_frac, int atomic_number, int table) {
  if (atomic_number <= 2 || atomic_number > kMaxAtomicNumber) {
    ENZO_VFAIL("ScaledSolarMassFraction: atomic number {} must be in [3, {}].\n", atomic_number,
               kMaxAtomicNumber);
  }
  if (!HasSolarAbundance(atomic_number, table)) {
    return 0.0;
  }
  const double x_sun = SolarHydrogenMassFraction(table);
  const double z_sun = SolarMetalMassFraction(table);
  const double eps_x = SolarLogAbundance(atomic_number, table);
  const double eps_h = SolarLogAbundance(1, table);
  const double n_ratio = std::pow(10.0, eps_x - eps_h);
  const double f_x_sun = n_ratio * x_sun * (AtomicWeightAmu(atomic_number) / AtomicWeightAmu(1));
  return f_x_sun * (metallicity_mass_frac / z_sun);
}

// Returns the Limongi & Chieffi low-metallicity ([Fe/H] <= -1) alpha-enhancement offset
// [X/Fe] in dex for alpha elements (C, O, Mg, Si, S, Ar, Ca, Ti Z=22), or 0.0 otherwise.
double LimongiAlphaEnhancementDex(int atomic_number) noexcept {
  switch (atomic_number) {
    case 6:  // C
      return 0.18;
    case 8:  // O
      return 0.47;
    case 12:  // Mg
      return 0.27;
    case 14:  // Si
      return 0.37;
    case 16:  // S
      return 0.35;
    case 18:  // Ar
      return 0.35;
    case 20:  // Ca
      return 0.33;
    case 22:  // Ti (atomic number Z=22)
      return 0.23;
    default:
      return 0.0;
  }
}

// Returns the Thielemann et al. (1986, A&A 158, 17) W7 Type Ia supernova yield in solar
// masses (Msun) summed over stable isotopes for Z in [6, 32], or total ejecta mass M_tot
// when atomic_number <= 0.
double SNIaW7YieldMsun(int atomic_number) noexcept {
  if (atomic_number <= 0) {
    return 1.2447714757;
  }
  switch (atomic_number) {
    case 6:
      return 5.0e-2 + 4.5e-13;
    case 7:
      return 2.7e-9 + 4.4e-9;
    case 8:
      return 1.3e-1 + 1.1e-10 + 1.7e-12;
    case 9:
      return 2.5e-13;
    case 10:
      return 1.8e-3 + 1.1e-8 + 2.5e-3;
    case 11:
      return 1.8e-6;
    case 12:
      return 1.6e-6 + 5.8e-6 + 4.0e-6;
    case 13:
      return 4.4e-4;
    // Intermediate-mass alpha and odd-Z elements (Si through Ca, Z = 14..20).
    case 14:
      return 1.5e-1 + 3.0e-4 + 3.4e-3;
    case 15:
      return 1.4e-4;
    case 16:
      return 8.2e-2 + 7.2e-4 + 1.5e-3 + 2.5e-8;
    case 17:
      return 1.2e-4 + 2.8e-5;
    case 18:
      return 1.7e-2 + 1.2e-3;
    case 19:
      return 9.9e-5 + 6.6e-6;
    case 20:
      return 1.5e-2 + 3.6e-5 + 4.2e-8 + 1.8e-5 + 1.3e-9 + 5.7e-12;
    // Iron-peak and light trans-iron yields (Sc through Ge, Z = 21..32).
    case 21:
      return 1.6e-7;
    case 22:
      return 1.9e-5 + 3.1e-7 + 2.0e-4 + 9.3e-6 + 1.6e-6;
    case 23:
      return 5.0e-9 + 2.8e-5;
    case 24:
      return 2.3e-4 + 5.2e-3 + 6.6e-4 + 3.8e-5;
    case 25:
      return 6.7e-3;
    case 26:
      return 9.0e-2 + 6.3e-1 + 2.2e-2 + 2.5e-4;
    case 27:
      return 7.3e-4;
    case 28:
      return 1.3e-2 + 1.4e-2 + 2.4e-4 + 5.1e-3 + 2.6e-7;
    case 29:
      return 2.0e-6 + 8.5e-6;
    case 30:
      return 1.3e-5 + 1.9e-5 + 8.2e-8 + 3.5e-7 + 1.0e-9;
    case 31:
      return 1.0e-7 + 6.1e-9;
    case 32:
      return 8.4e-7 + 5.7e-8 + 8.1e-11 + 1.8e-8;
    default:
      return 0.0;
  }
}

// Returns true when any baryon-grid chemical element or source-channel tracer field is
// active given multi_metals_flag (MultiMetals == 2 always enables registry tracers).
bool ChemicalRegistryConfig::has_any_baryon_chemical_fields(int multi_metals_flag) const noexcept {
  if (multi_metals_flag == 2 || enzo::dust::IsCoupledDustEnabled()) {
    return true;
  }
  bool any = false;
  ForEachChemicalTracerField(*this, multi_metals_flag, /*for_particles=*/false,
                             [&](field_type) noexcept { any = true; });
  return any;
}

// Parses a space- or comma-separated parameter line matching key into a deduplicated,
// order-preserving list of atomic numbers in [1, 92] (or 0 for metallicity when allow_zero
// is true). Accepts integers, IUPAC symbols, or "none"/"off"; throws ENZO_VFAIL on error.
bool ParseElementListParam(const char *line, const char *key, std::vector<int> &out_atomic_numbers,
                           bool allow_zero) {
  const char *p = nullptr;
  if (!MatchKeyAndExtractRHS(line, key, p)) {
    return false;
  }
  std::vector<int> parsed;
  while (*p != '\0' && *p != '#' && *p != '\r' && *p != '\n') {
    while (*p == ' ' || *p == '\t' || *p == ',') {
      ++p;
    }
    if (*p == '\0' || *p == '#' || *p == '\r' || *p == '\n') {
      break;
    }
    if (*p == '-' || *p == '+' || std::isdigit(static_cast<unsigned char>(*p))) {
      char *endptr = nullptr;
      const std::int64_t val = std::strtoll(p, &endptr, 10);
      if (endptr == p || (*endptr != '\0' && *endptr != ' ' && *endptr != '\t' && *endptr != ',' &&
                          *endptr != '#' && *endptr != '\r' && *endptr != '\n')) {
        ENZO_VFAIL("ParseElementListParam({}): invalid integer token starting at '{}'.\n", key, p);
      }
      p = endptr;
      if (val < 0 || (val == 0 && !allow_zero)) {
        // Legacy parameter files pad unused entries with -1 (or 0 when !allow_zero).
        continue;
      }
      if (val > kMaxAtomicNumber) {
        ENZO_VFAIL("ParseElementListParam({}): atomic number {} exceeds supported maximum Z={}.\n",
                   key, val, kMaxAtomicNumber);
      }
      const int z = static_cast<int>(val);
      if (std::find(parsed.begin(), parsed.end(), z) == parsed.end()) {
        parsed.push_back(z);
      }
    } else if (std::isalpha(static_cast<unsigned char>(*p))) {
      // Parse IUPAC element symbol, "none"/"off" clear token, or Z=0 metallicity aliases.
      char sym[16] = {};
      std::size_t slen = 0;
      while (std::isalpha(static_cast<unsigned char>(*p)) && slen + 1 < sizeof(sym)) {
        sym[slen++] = *p++;
      }
      if (std::isalpha(static_cast<unsigned char>(*p))) {
        ENZO_VFAIL("ParseElementListParam({}): element symbol too long in '{}'.\n", key, line);
      }
      if (EqualsIgnoreCase(sym, "none") || EqualsIgnoreCase(sym, "off")) {
        parsed.clear();
        break;
      }
      if (allow_zero && (EqualsIgnoreCase(sym, "Z") || EqualsIgnoreCase(sym, "Metal") ||
                         EqualsIgnoreCase(sym, "Metallicity"))) {
        if (std::find(parsed.begin(), parsed.end(), 0) == parsed.end()) {
          parsed.push_back(0);
        }
        continue;
      }
      const int z = LookupAtomicNumberBySymbol(sym);
      if (z <= 0) {
        ENZO_VFAIL("ParseElementListParam({}): unrecognized IUPAC element symbol '{}'.\n", key,
                   sym);
      }
      if (std::find(parsed.begin(), parsed.end(), z) == parsed.end()) {
        parsed.push_back(z);
      }
    } else {
      ENZO_VFAIL("ParseElementListParam({}): unexpected character '{}' in '{}'.\n", key, *p, line);
    }
  }
  out_atomic_numbers = std::move(parsed);
  return true;
}

// Parses a space- or comma-separated list of floating-point mass fractions for parameter
// key into out_fractions; throws ENZO_VFAIL on malformed numeric tokens.
bool ParseFractionListParam(const char *line, const char *key, std::vector<double> &out_fractions) {
  const char *p = nullptr;
  if (!MatchKeyAndExtractRHS(line, key, p)) {
    return false;
  }
  std::vector<double> vals;
  while (*p != '\0' && *p != '#' && *p != '\r' && *p != '\n') {
    while (*p == ' ' || *p == '\t' || *p == ',') {
      ++p;
    }
    if (*p == '\0' || *p == '#' || *p == '\r' || *p == '\n') {
      break;
    }
    char *endptr = nullptr;
    const double v = std::strtod(p, &endptr);
    if (endptr == p) {
      ENZO_VFAIL("ParseFractionListParam({}): invalid float token at '{}'.\n", key, p);
    }
    p = endptr;
    vals.push_back(v);
  }
  out_fractions = std::move(vals);
  return true;
}

void ResetGlobalConfigDefaults() noexcept {
  GlobalConfig().clear();
}

// Reads all chemical registry element-list, solar-table, abundance-reset, and
// individual-star nucleosynthesis channel parameters from line into cfg; returns match count.
int ReadChemicalRegistryParam(const char *line, ChemicalRegistryConfig &cfg) {
  int ret = 0;
  if (ParseElementListParam(line, "StellarYieldsAtomicNumbers", cfg.atomic_numbers)) {
    ++ret;
  }
  if (ParseElementListParam(line, "StellarYieldsElements", cfg.atomic_numbers)) {
    ++ret;
  }
  if (ParseElementListParam(line, "ChemicalTracerElements", cfg.atomic_numbers)) {
    ++ret;
  }
  if (ParseElementListParam(line, "StellarYieldsResetAtomicNumbers", cfg.reset_atomic_numbers,
                            /*allow_zero=*/true)) {
    ++ret;
  }
  if (ParseElementListParam(line, "StellarYieldsResetElements", cfg.reset_atomic_numbers,
                            /*allow_zero=*/true)) {
    ++ret;
  }
  int ignored_num_species = 0;
  ret += enzo::read_param(line, "StellarYieldsNumberOfSpecies", ignored_num_species);
  ret += enzo::read_param(line, "StellarYieldsSolarAbundanceTable", cfg.solar_table);
  ret += enzo::read_param(line, "StellarYieldsScaledSolarInitialAbundances", cfg.scaled_solar_init);
  ret += enzo::read_param(line, "ResetStellarAbundances", cfg.reset_abundances);
  ret += enzo::read_param(line, "IndividualStarFollowStellarYields", cfg.follow_stellar_yields);
  ret += enzo::read_param(line, "IndividualStarPopIIISeparateYields", cfg.pop3_separate_yields);
  ret += enzo::read_param(line, "IndividualStarTrackAGBMetalDensity", cfg.track_agb_metal_density);
  ret += enzo::read_param(line, "IndividualStarPopIIIFormation", cfg.pop3_formation);
  ret += enzo::read_param(line, "IndividualStarTrackWindDensity", cfg.track_wind_density);
  ret += enzo::read_param(line, "IndividualStarTrackSNMetalDensity", cfg.track_sn_metal_density);
  ret += enzo::read_param(line, "IndividualStarSNIaModel", cfg.snia_model);
  ret += enzo::read_param(line, "IndividualStarRProcessModel", cfg.rprocess_model);
  return ret;
}

// Validates solar_table (0 or 1) and enforces MultiMetals compatibility, rejecting
// MultiMetals = 1 when registry tracers are enabled and auto-promoting 0 to 2.
void FinalizeChemicalRegistryConfig(int &multi_metals_flag, ChemicalRegistryConfig &cfg) {
  if (cfg.solar_table != 0 && cfg.solar_table != 1) {
    ENZO_VFAIL(
        "StellarYieldsSolarAbundanceTable = {} is invalid (expected 0=Asplund09 or "
        "1=Lodders03).\n",
        cfg.solar_table);
  }
  const bool wants_registry_fields = !cfg.atomic_numbers.empty() ||
                                     cfg.follow_stellar_yields != 0 ||
                                     cfg.has_any_baryon_chemical_fields(0);
  if (multi_metals_flag == 1 && wants_registry_fields) {
    ENZO_VFAIL(
        "MultiMetals = 1 (legacy ExtraType0/1) is incompatible with chemical-registry element or "
        "nucleosynthetic channel tracer fields; set MultiMetals = 2 (or 0 to auto-promote).\n");
  }
  if (multi_metals_flag == 0 && wants_registry_fields) {
    multi_metals_flag = 2;
  }
}

// Serializes chemical registry configuration cfg to parameter file stream fptr, writing
// tracked element lists as both atomic numbers and IUPAC symbols.
void WriteChemicalRegistryParams(std::FILE *fptr, const ChemicalRegistryConfig &cfg) {
  if (fptr == nullptr) {
    return;
  }
  enzo::ParamSection sec(fptr, "Chemical Element Registry & Stellar Yields");
  if (!cfg.atomic_numbers.empty()) {
    sec.write_array("StellarYieldsAtomicNumbers", cfg.atomic_numbers.data(),
                    cfg.atomic_numbers.size());
    std::string elem_syms;
    for (std::size_t i = 0; i < cfg.atomic_numbers.size(); ++i) {
      if (i > 0) {
        elem_syms += ' ';
      }
      elem_syms += GetElementDescriptor(cfg.atomic_numbers[i]).symbol;
    }
    sec.write_raw("StellarYieldsElements", elem_syms);
    sec.write("StellarYieldsNumberOfSpecies", static_cast<int>(cfg.atomic_numbers.size()));
  }
  if (!cfg.reset_atomic_numbers.empty()) {
    sec.write_array("StellarYieldsResetAtomicNumbers", cfg.reset_atomic_numbers.data(),
                    cfg.reset_atomic_numbers.size());
  }
  sec.write("ResetStellarAbundances", cfg.reset_abundances);
  sec.write("StellarYieldsSolarAbundanceTable", cfg.solar_table);
  sec.write("StellarYieldsScaledSolarInitialAbundances", cfg.scaled_solar_init);
  sec.write("IndividualStarFollowStellarYields", cfg.follow_stellar_yields);
  sec.write("IndividualStarPopIIISeparateYields", cfg.pop3_separate_yields);
  sec.write("IndividualStarTrackAGBMetalDensity", cfg.track_agb_metal_density);
  sec.write("IndividualStarPopIIIFormation", cfg.pop3_formation);
  sec.write("IndividualStarTrackWindDensity", cfg.track_wind_density);
  sec.write("IndividualStarTrackSNMetalDensity", cfg.track_sn_metal_density);
  sec.write("IndividualStarSNIaModel", cfg.snia_model);
  sec.write("IndividualStarRProcessModel", cfg.rprocess_model);
}

// Appends Metallicity and all active baryon chemical element and channel tracer fields to
// schema via add_unique when any registry tracer is enabled.
void AppendChemicalTracersToSchema(enzo::init::FieldSchema &schema, int multi_metals_flag,
                                   const ChemicalRegistryConfig &cfg) {
  if (!cfg.has_any_baryon_chemical_fields(multi_metals_flag)) {
    return;
  }
  schema.add_unique(Metallicity, "Metal_Density");
  ForEachChemicalTracerField(cfg, multi_metals_flag, /*for_particles=*/false,
                             [&](field_type ft) { schema.add_unique(ft, BaryonFieldLabel(ft)); });
  enzo::dust::AppendCoupledDustToSchema(schema);
}

namespace {

// Seeds primary element, Pop III element, and channel tracer densities on host-resident grid g
// in code mass-density units without running coupled-dust depletion, so galaxy disk/halo
// overrides can complete before InitializeGridCoupledDustFields runs once.
void SeedGridChemicalTracerFieldsNoDust(grid &g, const std::vector<double> *explicit_z_fractions,
                                        const ChemicalRegistryConfig &cfg) {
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
  const int metal_num = FindField(Metallicity, ft_arr, nbf);
  const Real *dens = g.AccessBaryonField(dens_num);
  const Real *metal = (metal_num >= 0) ? g.AccessBaryonField(metal_num) : nullptr;
  const int size = g.GetGridSize();

  // Map explicit fractions (either aligned with cfg.atomic_numbers or only Z >= 3 entries).
  std::vector<int> z_gt2;
  for (int z : cfg.atomic_numbers) {
    if (z >= 3 && z <= kMaxAtomicNumber) {
      z_gt2.push_back(z);
    }
  }

  if (explicit_z_fractions != nullptr && !explicit_z_fractions->empty() &&
      explicit_z_fractions->size() != cfg.atomic_numbers.size() &&
      explicit_z_fractions->size() != z_gt2.size()) {
    ENZO_VFAIL(
        "InitializeGridChemicalTracerFields: explicit fraction list length ({}) matches neither "
        "StellarYieldsElements count ({}) nor Z>=3 element count ({}).\n",
        explicit_z_fractions->size(), cfg.atomic_numbers.size(), z_gt2.size());
  }

  // Resolve an element's explicit mass fraction from either full or Z>=3-filtered lists.
  auto lookup_explicit_frac = [&](int z) -> double {
    if (explicit_z_fractions == nullptr || explicit_z_fractions->empty()) {
      return -1.0;
    }
    if (explicit_z_fractions->size() == cfg.atomic_numbers.size()) {
      for (std::size_t idx = 0; idx < cfg.atomic_numbers.size(); ++idx) {
        if (cfg.atomic_numbers[idx] == z) {
          return (*explicit_z_fractions)[idx];
        }
      }
      return -1.0;
    }
    for (std::size_t idx = 0; idx < z_gt2.size(); ++idx) {
      if (z_gt2[idx] == z) {
        return (*explicit_z_fractions)[idx];
      }
    }
    return -1.0;
  };

  // Populate primary element densities, Pop III separate elements, and channel tracers.
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = ft_arr[f];
    Real *dst = g.AccessBaryonField(f);
    if (dst == nullptr) {
      continue;
    }
    if (is_primary_element_density(ft)) {
      const int z = element_atomic_number(ft);
      const double exp_frac = lookup_explicit_frac(z);
      if (exp_frac >= 0.0) {
        const Real frac = static_cast<Real>(std::max(exp_frac, static_cast<double>(tiny_number)));
        for (int i = 0; i < size; ++i) {
          dst[i] = dens[i] * frac;
        }
      } else if (cfg.scaled_solar_init != 0 && metal != nullptr &&
                 HasSolarAbundance(z, cfg.solar_table)) {
        const double z_ratio_factor = ScaledSolarMassFraction(1.0, z, cfg.solar_table);
        for (int i = 0; i < size; ++i) {
          const double rho = static_cast<double>(dens[i]);
          const double z_loc = (rho > 0.0) ? (static_cast<double>(metal[i]) / rho) : 0.0;
          const double f_x = std::max(z_loc * z_ratio_factor, static_cast<double>(tiny_number));
          dst[i] = static_cast<Real>(rho * f_x);
        }
      } else {
        for (int i = 0; i < size; ++i) {
          dst[i] = dens[i] * Real(tiny_number);
        }
      }
    } else if (is_pop3_element_density(ft) || is_coupled_dust_density(ft) ||
               (ft >= ChemicalTracerBase && ft <= ChemicalTracerMax)) {
      // Initialize Pop III element, coupled dust, and channel tracers to the tiny_number floor.
      for (int i = 0; i < size; ++i) {
        dst[i] = dens[i] * Real(tiny_number);
      }
    }
  }
}

}  // namespace

// Initializes chemical element and channel tracer fields on host-resident grid g in code
// mass-density units. Primary elements (Z >= 3) use explicit_z_fractions if provided, else
// scaled-solar fractions from Metallicity / Density, else tiny_number * Density; Pop III and
// channel tracers start at the tiny_number * Density floor. Runs coupled-dust initial depletion
// once after gas elements are seeded.
void InitializeGridChemicalTracerFields(grid &g, const std::vector<double> *explicit_z_fractions,
                                        const ChemicalRegistryConfig &cfg) {
  SeedGridChemicalTracerFieldsNoDust(g, explicit_z_fractions, cfg);
  enzo::dust::InitializeGridCoupledDustFields(g);
}

// Initializes chemical tracer fields on a galaxy disk/halo grid g using is_disk_cell
// (1 = disk, 0 = halo). Seeds baseline scaled-solar or floor abundances first, applies
// galaxy_disk_fractions and galaxy_halo_fractions overrides (floored at tiny_number * rho),
// and runs coupled-dust initial depletion once on the final gas-element state.
void InitializeGalaxyGridChemicalTracerFields(grid &g,
                                              const std::vector<std::uint8_t> &is_disk_cell,
                                              const ChemicalRegistryConfig &cfg) {
  if (cfg.galaxy_disk_fractions.empty() && cfg.galaxy_halo_fractions.empty()) {
    InitializeGridChemicalTracerFields(g, nullptr, cfg);
    return;
  }
  // Seed baseline gas elements (without dust depletion), apply disk/halo overrides, then deplete.
  SeedGridChemicalTracerFieldsNoDust(g, nullptr, cfg);

  const int nbf = g.ReturnNumberOfBaryonFields();
  const int size = g.GetGridSize();
  if (nbf <= 0 || static_cast<int>(is_disk_cell.size()) != size) {
    enzo::dust::InitializeGridCoupledDustFields(g);
    return;
  }
  int ft_arr[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  g.ReturnFieldType(ft_arr);
  const int dens_num = FindField(Density, ft_arr, nbf);
  if (dens_num < 0 || g.AccessBaryonField(dens_num) == nullptr) {
    return;
  }
  const Real *dens = g.AccessBaryonField(dens_num);

  // Validate that non-empty disk/halo fraction lists match all or Z>=3 registry elements.
  std::vector<int> z_gt2;
  for (int z : cfg.atomic_numbers) {
    if (z >= 3 && z <= kMaxAtomicNumber) {
      z_gt2.push_back(z);
    }
  }
  auto validate_galaxy_frac_len = [&](const std::vector<double> &vec, const char *param_name) {
    if (!vec.empty() && vec.size() != cfg.atomic_numbers.size() && vec.size() != z_gt2.size()) {
      ENZO_VFAIL(
          "{}: fraction list length ({}) matches neither StellarYieldsElements count ({}) nor "
          "Z>=3 element count ({}).\n",
          param_name, vec.size(), cfg.atomic_numbers.size(), z_gt2.size());
    }
  };
  validate_galaxy_frac_len(cfg.galaxy_disk_fractions,
                           "GalaxySimulationInitialSpeciesFractionsDisk");
  validate_galaxy_frac_len(cfg.galaxy_halo_fractions,
                           "GalaxySimulationInitialSpeciesFractionsHalo");

  // Look up target element mass fraction from full-list or Z>=3-only parameter arrays.
  auto lookup_vec = [&](const std::vector<double> &vec, int z) -> double {
    if (vec.empty()) {
      return -1.0;
    }
    if (vec.size() == cfg.atomic_numbers.size()) {
      for (std::size_t idx = 0; idx < cfg.atomic_numbers.size(); ++idx) {
        if (cfg.atomic_numbers[idx] == z) {
          return vec[idx];
        }
      }
      return -1.0;
    }
    for (std::size_t idx = 0; idx < z_gt2.size(); ++idx) {
      if (z_gt2[idx] == z) {
        return vec[idx];
      }
    }
    return -1.0;
  };

  // Override primary element densities cell-by-cell according to disk vs. halo membership.
  for (int f = 0; f < nbf; ++f) {
    if (!is_primary_element_density(ft_arr[f])) {
      continue;
    }
    Real *dst = g.AccessBaryonField(f);
    if (dst == nullptr) {
      continue;
    }
    const int z = element_atomic_number(ft_arr[f]);
    const double d_frac = lookup_vec(cfg.galaxy_disk_fractions, z);
    const double h_frac = lookup_vec(cfg.galaxy_halo_fractions, z);
    if (d_frac < 0.0 && h_frac < 0.0) {
      continue;
    }
    for (int i = 0; i < size; ++i) {
      const double sel = (is_disk_cell[static_cast<std::size_t>(i)] != 0) ? d_frac : h_frac;
      if (sel >= 0.0) {
        dst[i] = dens[i] * static_cast<Real>(std::max(sel, static_cast<double>(tiny_number)));
      }
    }
  }
  enzo::dust::InitializeGridCoupledDustFields(g);
}

// Resets configured metallicity/element fields (cfg.reset_atomic_numbers) to
// tiny_number * Density across all local grids in LevelArray on restart, syncing baryon
// fields to host via RequireOnHost and clearing cfg.reset_abundances. MPI-local per rank.
int ResetAbundancesOnHierarchy(LevelHierarchyEntry *LevelArray[], ChemicalRegistryConfig &cfg) {
  if (cfg.reset_abundances == 0 || cfg.reset_atomic_numbers.empty()) {
    return SUCCESS;
  }
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; ++level) {
    for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp != nullptr;
         Temp = Temp->NextGridThisLevel) {
      grid *g = Temp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int nbf = g->ReturnNumberOfBaryonFields();
      if (nbf <= 0) {
        continue;
      }
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      int ft_arr[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      g->ReturnFieldType(ft_arr);
      const int dens_num = FindField(Density, ft_arr, nbf);
      if (dens_num < 0 || g->AccessBaryonField(dens_num) == nullptr) {
        continue;
      }
      const Real *dens = g->AccessBaryonField(dens_num);
      const int size = g->GetGridSize();
      // Reset selected metallicity (Z=0) or primary/Pop III element (Z>=3) fields to floor.
      for (int z : cfg.reset_atomic_numbers) {
        if (z == 0) {
          const int m_idx = FindField(Metallicity, ft_arr, nbf);
          if (m_idx >= 0 && g->AccessBaryonField(m_idx) != nullptr) {
            Real *dst = g->AccessBaryonField(m_idx);
            for (int i = 0; i < size; ++i) {
              dst[i] = dens[i] * Real(tiny_number);
            }
          }
        } else if (z >= 3 && z <= kMaxAtomicNumber) {
          const int p_idx = FindField(primary_element_field(z), ft_arr, nbf);
          if (p_idx >= 0 && g->AccessBaryonField(p_idx) != nullptr) {
            Real *dst = g->AccessBaryonField(p_idx);
            for (int i = 0; i < size; ++i) {
              dst[i] = dens[i] * Real(tiny_number);
            }
          }
          const int p3_idx = FindField(pop3_element_field(z), ft_arr, nbf);
          if (p3_idx >= 0 && g->AccessBaryonField(p3_idx) != nullptr) {
            Real *dst = g->AccessBaryonField(p3_idx);
            for (int i = 0; i < size; ++i) {
              dst[i] = dens[i] * Real(tiny_number);
            }
          }
        }
      }
    }
  }
  cfg.reset_abundances = 0;
  return SUCCESS;
}

// Formats a capacity diagnostic when active baryon fields exceed compiled_max_baryons
// (accounting for 1 reserved under-subgrid scratch slot), breaking down core, primordial,
// radiation, chemical-element, and metal-tracer field counts.
std::string FormatBaryonFieldCapacityError(int total_requested, const int *field_types,
                                           int stored_count, const char *context,
                                           int compiled_max_baryons) {
  int n_core = 0;
  int n_primordial = 0;
  int n_radiation = 0;
  int n_elements = 0;
  int n_tracers = 0;
  int n_dust = 0;
  const int n_inspect =
      (field_types != nullptr) ? std::min(total_requested, std::max(stored_count, 0)) : 0;
  for (int i = 0; i < n_inspect; ++i) {
    const field_type ft = field_types[i];
    if (is_primordial_species_density(ft) || is_glover_species_density(ft)) {
      ++n_primordial;
    } else if (is_element_density(ft)) {
      ++n_elements;
    } else if (is_coupled_dust_density(ft)) {
      ++n_dust;
    } else if (is_channel_tracer_density(ft)) {
      ++n_tracers;
    } else if (FieldTypeIsRadiation(ft) == TRUE) {
      ++n_radiation;
    } else {
      ++n_core;
    }
  }
  // Account for uninspected overflow fields and 1 reserved under-subgrid scratch slot.
  const int uninspected = std::max(0, total_requested - n_inspect);
  const int max_active = std::max(0, compiled_max_baryons - 1);
  const int recommended = total_requested + 1;
  return enzo::format(
      "{}: Simulation requests {} active baryon fields (+ 1 reserved internal under-subgrid "
      "scratch slot = {} total slots; inspected breakdown: hydro/MHD/other={}, species={}, "
      "radiation={}, chemical_elements={}, coupled_dust={}, metal_tracers={}, "
      "overflow_unrecorded={}), which "
      "exceeds the compiled ENZO_MAX_BARYONS limit of {} (max {} active baryon fields). "
      "Reduce the number of tracked chemical elements/tracers or reconfigure and rebuild Enzo "
      "with -DENZO_MAX_BARYONS={} (or higher).\n",
      (context != nullptr) ? context : "ValidateBaryonFieldCapacity", total_requested,
      total_requested + 1, n_core, n_primordial, n_radiation, n_elements, n_dust, n_tracers,
      uninspected, compiled_max_baryons, max_active, recommended);
}

// Enforces total_requested < MAX_NUMBER_OF_BARYON_FIELDS (reserving 1 slot for
// Grid_ZeroSolutionUnderSubgrid), throwing ENZO_FAIL with a field breakdown if exceeded.
void ValidateBaryonFieldCapacity(int total_requested, const int *field_types, int stored_count,
                                 const char *context) {
  if (total_requested >= MAX_NUMBER_OF_BARYON_FIELDS) {
    const std::string msg = FormatBaryonFieldCapacityError(
        total_requested, field_types, stored_count, context, MAX_NUMBER_OF_BARYON_FIELDS);
    ENZO_FAIL(msg.c_str());
  }
}

}  // namespace chem
}  // namespace enzo
