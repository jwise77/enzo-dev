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
inline constexpr double sigmaH2I_LW = 3.71e-18;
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
inline constexpr double one_au_in_pc = 4.848e-6;
inline constexpr double km_cm = enzo::phys::km_cm;
inline constexpr double Myr_s = enzo::phys::Myr_s;
inline constexpr double yr_s = enzo::phys::yr_s;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp end declare target
#endif

#endif
