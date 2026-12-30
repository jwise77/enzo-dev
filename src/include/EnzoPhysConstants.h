#ifndef ENZO_INCLUDE_ENZO_PHYS_CONSTANTS_H_
#define ENZO_INCLUDE_ENZO_PHYS_CONSTANTS_H_

// Single-source physical and astronomical constants (CGS units) shared across
// enzo, anyl, inits, enzohop, ring, and P-GroupFinder.

namespace enzo::phys {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_GPU_GRAPH_DEVICE)
#if _OPENMP >= 202011
#pragma omp begin declare target
#else
#pragma omp declare target
#endif
#endif

#if !(defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4))

// Fundamental physics constants
inline constexpr double h_planck = 6.6260693e-27;     // Planck's constant [erg s]
inline constexpr double kboltz = 1.3806504e-16;       // Boltzmann's constant [erg K^-1]
inline constexpr double mh = 1.67262171e-24;          // Hydrogen mass [g]
inline constexpr double me = 9.10938215e-28;          // Electron mass [g]
inline constexpr double pi = 3.14159265358979323846;  // Pi
inline constexpr double erg_eV = 1.60217653e-12;      // erg per eV
inline constexpr double eV_erg = 6.24150948e11;       // eV per erg
inline constexpr double sigmaHI = 6.345e-18;          // HI ionization cross section [cm^2]
inline constexpr double sigmaH2I_LW = 3.71e-18;       // H2I Lyman-Werner cross section [cm^2]
inline constexpr double sigma_thompson = 6.65e-25;    // Thomson cross section [cm^2]
inline constexpr double sigma_sb = 5.670373e-5;       // Stefan-Boltzmann [erg cm^-2 s^-1 K^-4]
inline constexpr double clight = 2.99792458e10;       // Speed of light [cm s^-1]
inline constexpr double avogadro = 6.02214179e23;     // Avogadro's number [mol^-1]
inline constexpr double amu_cgs = 1.0 / avogadro;     // Atomic mass unit [g]
inline constexpr double rad_const = 4.0 * sigma_sb / clight;  // Radiation constant [erg cm^-3 K^-4]
inline constexpr double gas_const = avogadro * kboltz;  // Molar gas constant [erg mol^-1 K^-1]
inline constexpr double e_charge = 4.80320427e-10;      // Elementary charge [statC / esu]
inline constexpr double spitzer_kappa = 6.0e-7;         // Spitzer thermal conduction coeff
inline constexpr double conduction_saturation_factor =
    4.874e-20;  // Jubelgas et al. (2004) conduction saturation factor
inline constexpr double isothermal_sound_speed_const =
    1.3095e8;  // k_B / (0.6 * m_H) [erg g^-1 K^-1]

// Astronomical & unit conversion constants
inline constexpr double GravConst = 6.67428e-8;    // Gravitational constant [cm^3 g^-1 s^-2]
inline constexpr double SolarMass = 1.9891e33;     // Solar mass [g]
inline constexpr double SolarRadius = 6.96e10;     // Solar radius [cm]
inline constexpr double SolarLuminosity = 3.9e33;  // Solar luminosity [erg s^-1]
inline constexpr double Mpc_cm = 3.0857e24;        // Megaparsec [cm]
inline constexpr double kpc_cm = 3.0857e21;        // Kiloparsec [cm]
inline constexpr double pc_cm = 3.0857e18;         // Parsec [cm]
inline constexpr double AU_in_pc = 4.848e-6;       // 1 AU in parsecs (1 / 206265)
inline constexpr double AU_cm = AU_in_pc * pc_cm;  // Astronomical unit [cm]
inline constexpr double km_cm = 1.0e5;             // Kilometer [cm]
inline constexpr double Myr_s = 3.1556952e13;      // Megayear [s]
inline constexpr double yr_s = 3.1556952e7;        // Year [s]
inline constexpr double hubble_100_s = 100.0 * km_cm / Mpc_cm;  // 100 km/s/Mpc [h s^-1]

// Reference solar metallicities
inline constexpr double Zsun_Cloudy = 0.01295;   // Cloudy v13 / Grackle default solar Z
inline constexpr double Zsun_Legacy = 0.02;      // Legacy Anders & Grevesse reference Z
inline constexpr double Zsun_PARSEC = 0.01524;   // Caffau et al. (2009/2011) PARSEC solar Z
inline constexpr double Zsun_OSTAR2002 = 0.017;  // Grevesse & Sauval (1998) OSTAR2002 solar Z

// Multi-band stellar photon threshold & representative energies [eV]
inline constexpr double IR_threshold_energy_eV = 0.76;
inline constexpr double IR_photon_energy_eV = 2.0;
inline constexpr double FUV_threshold_energy_eV = 5.6;
inline constexpr double FUV_photon_energy_eV = 8.4;
inline constexpr double LW_threshold_energy_eV = 11.2;
inline constexpr double LW_photon_energy_eV = 12.8;
inline constexpr double HI_ionizing_energy_eV = 13.5984;
inline constexpr double HeI_ionizing_energy_eV = 24.5874;
inline constexpr double HeII_ionizing_energy_eV = 54.42;
inline constexpr double PopII_FUV_to_ionizing_photon_ratio = 3.40;  // Schaerer (2003) Pop II FUV/Q0

// Dust FUV absorption & local photoelectric self-shielding cross sections per H nucleon [cm^2]
inline constexpr double sigma_dust_fuv_cm2 = 1.87e-21;
inline constexpr double sigma_dust_pe_cell_cm2 = 1.33e-21;

#else
inline constexpr float pi = 3.14159265358979323846f;
inline constexpr float Mpc_cm = 3.0857e24f;
inline constexpr float Myr_s = 3.1556952e13f;
inline constexpr float sigmaH2I_LW = 3.71e-18f;
#endif  // !(defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4))

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_GPU_GRAPH_DEVICE)
#pragma omp end declare target
#endif

}  // namespace enzo::phys

#endif  // ENZO_INCLUDE_ENZO_PHYS_CONSTANTS_H_
