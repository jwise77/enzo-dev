#ifndef __phys_constants_h_
#define __phys_constants_h_
/***********************************************************************
/
/ DEFINITION OF PHYSICAL CONSTANTS
/
/ written by: Elizabeth Tasker (renamed by Daniel Reynolds)
/ date:       May, 2005
/
/ Note: CGS units. Values are sourced from src/include/EnzoPhysConstants.h.
/
*********************************************************************/

#include "EnzoPhysConstants.h"

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if _OPENMP >= 202011
#pragma omp begin declare target
#else
#pragma omp declare target
#endif
#endif

/* Physics constants */
inline constexpr double h_planck = enzo::phys::h_planck;
inline constexpr double kboltz = enzo::phys::kboltz;
inline constexpr double mh = enzo::phys::mh;
inline constexpr double me = enzo::phys::me;
inline constexpr double pi = enzo::phys::pi;
inline constexpr double erg_eV = enzo::phys::erg_eV;
inline constexpr double eV_erg = enzo::phys::eV_erg;
inline constexpr double sigmaHI = enzo::phys::sigmaHI;
inline constexpr double sigmaH2I_LW = enzo::phys::sigmaH2I_LW;
inline constexpr double sigma_thompson = enzo::phys::sigma_thompson;
inline constexpr double sigma_sb = enzo::phys::sigma_sb;
inline constexpr double e_charge = enzo::phys::e_charge;
inline constexpr double spitzer_kappa = enzo::phys::spitzer_kappa;
inline constexpr double conduction_saturation_factor = enzo::phys::conduction_saturation_factor;
inline constexpr double isothermal_sound_speed_const = enzo::phys::isothermal_sound_speed_const;

/* Astronomical constants */
inline constexpr double clight = enzo::phys::clight;
inline constexpr double GravConst = enzo::phys::GravConst;
inline constexpr double SolarMass = enzo::phys::SolarMass;
inline constexpr double SolarRadius = enzo::phys::SolarRadius;
inline constexpr double SolarLuminosity = enzo::phys::SolarLuminosity;
inline constexpr double Mpc_cm = enzo::phys::Mpc_cm;
inline constexpr double kpc_cm = enzo::phys::kpc_cm;
inline constexpr double pc_cm = enzo::phys::pc_cm;
inline constexpr double one_au_in_pc = enzo::phys::AU_in_pc;
inline constexpr double AU_in_pc = enzo::phys::AU_in_pc;
inline constexpr double AU_cm = enzo::phys::AU_cm;
inline constexpr double km_cm = enzo::phys::km_cm;
inline constexpr double Myr_s = enzo::phys::Myr_s;
inline constexpr double yr_s = enzo::phys::yr_s;
inline constexpr double hubble_100_s = enzo::phys::hubble_100_s;
inline constexpr double amu_cgs = enzo::phys::amu_cgs;

/* Multi-band photon energies [eV] and dust cross sections [cm^2] */
inline constexpr double IR_threshold_energy_eV = enzo::phys::IR_threshold_energy_eV;
inline constexpr double IR_photon_energy_eV = enzo::phys::IR_photon_energy_eV;
inline constexpr double FUV_threshold_energy_eV = enzo::phys::FUV_threshold_energy_eV;
inline constexpr double FUV_photon_energy_eV = enzo::phys::FUV_photon_energy_eV;
inline constexpr double LW_threshold_energy_eV = enzo::phys::LW_threshold_energy_eV;
inline constexpr double LW_photon_energy_eV = enzo::phys::LW_photon_energy_eV;
inline constexpr double HI_ionizing_energy_eV = enzo::phys::HI_ionizing_energy_eV;
inline constexpr double HeI_ionizing_energy_eV = enzo::phys::HeI_ionizing_energy_eV;
inline constexpr double HeII_ionizing_energy_eV = enzo::phys::HeII_ionizing_energy_eV;
inline constexpr double PopII_FUV_to_ionizing_photon_ratio =
    enzo::phys::PopII_FUV_to_ionizing_photon_ratio;
inline constexpr double sigma_dust_fuv_cm2 = enzo::phys::sigma_dust_fuv_cm2;
inline constexpr double sigma_dust_pe_cell_cm2 = enzo::phys::sigma_dust_pe_cell_cm2;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp end declare target
#endif

#endif
