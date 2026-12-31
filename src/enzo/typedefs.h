#ifndef __typedefs_h_
#define __typedefs_h_
/***********************************************************************
/
/  MISCELANEOUS TYPEDEFS AND ENUMERATIONS
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include "EnzoTarget.h"
#include "CloudyCoolingData.h"
#include "EquilibriumTable.h"
#include "CoolData.h"
#include "RateData.h"
#include "RadiationFieldData.h"
#include "TestProblemData.h"

/* These are the different types of baryon fields. */

using field_type = int;
using boundary_type = int;
using gravity_boundary_type = int;
using interpolation_type = int;
using hydro_method = int;
using star_type = int;
using enum_type = int;
using staggering = int;
using fieldtype = int;
using mhd_ct_method = int;
using forcing_type = int;

ENZO_BEGIN_DECLARE_TARGET
inline constexpr field_type
    Density = 0,
    TotalEnergy = 1, InternalEnergy = 2, Pressure = 3, Velocity1 = 4, Velocity2 = 5, Velocity3 = 6,
    ElectronDensity = 7, HIDensity = 8, HIIDensity = 9, HeIDensity = 10, HeIIDensity = 11,
    HeIIIDensity = 12, HMDensity = 13, H2IDensity = 14, H2IIDensity = 15, DIDensity = 16,
    DIIDensity = 17, HDIDensity = 18, SNColour = 19, Metallicity = 20, ExtraType0 = 21,
    ExtraType1 = 22, kphHI = 23, PhotoGamma = 24, kphHeI = 25, gammaHeI = 26, kphHeII = 27,
    gammaHeII = 28, kdissH2I = 29, GravPotential = 30, Acceleration0 = 31, Acceleration1 = 32,
    Acceleration2 = 33, RadPressure0 = 34, RadPressure1 = 35, RadPressure2 = 36, Emissivity0 = 37,

    /* these pseudo-fields are used to access grid data 
   the "g" prefix is to avoid namespace conflict */

    gParticlePosition = 37, gParticleVelocity = 38, gParticleMass = 39, gParticleAcceleration = 40,
    gParticleNumber = 41, gParticleType = 42, gParticleAttribute = 43, gPotentialField = 44,
    gAccelerationField = 45, gGravitatingMassField = 46, gFlaggingField = 47, gVelocity = 48,

    Bfield1 = 49, Bfield2 = 50, Bfield3 = 51, PhiField = 52, Phi_pField = 53, DebugField = 54,

    DrivingField1 = 55, DrivingField2 = 56, DrivingField3 = 57,

    AccelerationField1 = 58, AccelerationField2 = 59, AccelerationField3 = 60,

    Galaxy1Colour = 61, Galaxy2Colour = 62,
    /* these are required for Sam Skillman's Shock/Cosmic ray models. */
    Mach = 63, PreShockTemperature = 64, PreShockDensity = 65,

    /* these are required for Simon Glover's chemistry (which also needs some of the
   other fields, which are used for MultiSpecies) */
    CIDensity = 66, CIIDensity = 67, OIDensity = 68, OIIDensity = 69, SiIDensity = 70,
    SiIIDensity = 71, SiIIIDensity = 72, CHIDensity = 73, CH2IDensity = 74, CH3IIDensity = 75,
    C2IDensity = 76, COIDensity = 77, HCOIIDensity = 78, OHIDensity = 79, H2OIDensity = 80,
    O2IDensity = 81,

    MBHColour = 82, ForbiddenRefinement = 83,

    /* FLD radiation module stuff (D. Reynolds) */
    RadiationFreq0 = 84, RadiationFreq1 = 85, RadiationFreq2 = 86, RadiationFreq3 = 87,
    RadiationFreq4 = 88, RadiationFreq5 = 89, RadiationFreq6 = 90, RadiationFreq7 = 91,
    RadiationFreq8 = 92, RadiationFreq9 = 93,

    /* Number of ray segments for ray tracing load balancing */
    RaySegments = 94,

    /* Metals from Type Ia SNe */
    MetalSNIaDensity = 95, MetalSNIIDensity = 96,

    /* Cosmic Ray Energy Density */
    CRDensity = 97,

    /* IR photodetachment fields */
    kdissH2II = 98, kphHM = 99,

    /* Real and Imag of Wave Function */
    RePsi = 101, ImPsi = 102, FDMDensity = 103,

    /* Far-UV flux density and photoelectric volumetric heating rate */
    FUVRate = 104, PeHeatingRate = 105,

    /* Contiguous periodic-table elemental mass density fields (Z = 1..92, H through U):
       - Primary yields: ElementDensityBase + (Z - 1) -> "<Sym>_Density"
       - Pop III separate yields: PopIIIElementDensityBase + (Z - 1) -> "<Sym>_Density_2" */
    ElementDensityBase = 110, ElementDensityMax = 201, PopIIIElementDensityBase = 202,
    PopIIIElementDensityMax = 293,

    /* Extensible nucleosynthetic source-channel metal mass density tracers */
    ChemicalTracerBase = 294, MetalAGBDensity = 294, MetalPopIIIDensity = 295,
    MetalPISNeDensity = 296, MetalWindIntermediateDensity = 297, MetalWindMassiveDensity = 298,
    MetalSNIaSChDensity = 299, MetalSNIaSDSDensity = 300, MetalSNIaHeRSDensity = 301,
    MetalRProcessDensity = 302, ChemicalTracerMax = 309,

    /* Gas-coupled two-size ISM dust mass densities (small 0.01 um, large 0.10 um) */
    CoupledDustBase = 310, DustCarbonSmall = 310, DustCarbonLarge = 311, DustMgSilSmall = 312,
    DustMgSilLarge = 313, DustFeSilSmall = 314, DustFeSilLarge = 315, CoupledDustMax = 315,

    FieldUndefined = 316;

namespace enzo {
namespace chem {

inline constexpr int kMaxAtomicNumber = 92;
inline constexpr int kNumCoupledDustSpecies = 6;

inline constexpr bool is_coupled_dust_density(field_type ft) noexcept {
  return ft >= CoupledDustBase && ft <= CoupledDustMax;
}

inline constexpr field_type primary_element_field(int atomic_number) noexcept {
  return (atomic_number >= 1 && atomic_number <= kMaxAtomicNumber)
             ? static_cast<field_type>(ElementDensityBase + (atomic_number - 1))
             : FieldUndefined;
}

inline constexpr field_type pop3_element_field(int atomic_number) noexcept {
  return (atomic_number >= 1 && atomic_number <= kMaxAtomicNumber)
             ? static_cast<field_type>(PopIIIElementDensityBase + (atomic_number - 1))
             : FieldUndefined;
}

inline constexpr bool is_primary_element_density(field_type ft) noexcept {
  return ft >= ElementDensityBase && ft <= ElementDensityMax;
}

inline constexpr bool is_pop3_element_density(field_type ft) noexcept {
  return ft >= PopIIIElementDensityBase && ft <= PopIIIElementDensityMax;
}

inline constexpr bool is_element_density(field_type ft) noexcept {
  return is_primary_element_density(ft) || is_pop3_element_density(ft);
}

inline constexpr int element_atomic_number(field_type ft) noexcept {
  return is_primary_element_density(ft)
             ? static_cast<int>(ft - ElementDensityBase + 1)
             : (is_pop3_element_density(ft) ? static_cast<int>(ft - PopIIIElementDensityBase + 1)
                                            : 0);
}

inline constexpr bool is_channel_tracer_density(field_type ft) noexcept {
  return (ft >= ChemicalTracerBase && ft <= ChemicalTracerMax) || ft == Metallicity ||
         ft == SNColour || ft == MetalSNIaDensity || ft == MetalSNIIDensity || ft == ExtraType0 ||
         ft == ExtraType1 || ft == MBHColour || ft == Galaxy1Colour || ft == Galaxy2Colour;
}

inline constexpr bool is_primordial_species_density(field_type ft) noexcept {
  return ft >= ElectronDensity && ft <= HDIDensity;
}

inline constexpr bool is_glover_species_density(field_type ft) noexcept {
  return ft >= CIDensity && ft <= O2IDensity;
}

inline constexpr bool is_passive_mass_scalar(field_type ft) noexcept {
  return is_primordial_species_density(ft) || is_glover_species_density(ft) ||
         is_element_density(ft) || is_channel_tracer_density(ft) || is_coupled_dust_density(ft);
}

inline constexpr Real kPassiveScalarFloorScale = static_cast<Real>(1.0e-5);

inline constexpr Real passive_scalar_floor(Real tiny_val) noexcept {
  return kPassiveScalarFloorScale * tiny_val;
}

}  // namespace chem
}  // namespace enzo
ENZO_END_DECLARE_TARGET

/*
enum field_type {Density, TotalEnergy, InternalEnergy, Pressure,
		 Velocity1, Velocity2, Velocity3, 
		 ElectronDensity, HIDensity, HIIDensity,  HeIDensity, 
		 HeIIDensity, HeIIIDensity, HMDensity, H2IDensity, 
		 H2IIDensity, DIDensity, DIIDensity, HDIDensity,
                 Metallicity, ExtraType0, ExtraType1, GravPotential,
		 Acceleration0, Acceleration1,Acceleration2,
                 FieldUndefined};
*/

#define FieldTypeIsDensity(A)                                                                      \
  ((((A) >= TotalEnergy && (A) <= Velocity3) || ((A) >= kphHI && (A) <= kdissH2I) ||               \
    ((A) >= GravPotential && (A) <= RadPressure2) || ((A) == kdissH2II) || ((A) == kphHM) ||       \
    ((A) == FUVRate) || ((A) == PeHeatingRate) || ((A) >= RadiationFreq0 && (A) <= RaySegments) || \
    ((A) >= Bfield1 && (A) <= AccelerationField3))                                                 \
       ? FALSE                                                                                     \
       : TRUE)
#define FieldTypeIsRadiation(A)                                                  \
  ((((A) >= kphHI && (A) <= kdissH2I) || ((A) == kdissH2II) || ((A) == kphHM) || \
    ((A) == FUVRate) || ((A) == PeHeatingRate) ||                                \
    ((A) >= RadiationFreq0 && (A) <= RadiationFreq9))                            \
       ? TRUE                                                                    \
       : FALSE)
#define FieldTypeNoInterpolate(A)                                               \
  (((((A) >= Mach) && ((A) <= PreShockDensity)) || ((A) == GravPotential) ||    \
    (((A) >= RadPressure0) && ((A) <= RadPressure2)) || ((A) == RaySegments) || \
    ((A) == PeHeatingRate))                                                     \
       ? TRUE                                                                   \
       : FALSE)

/* Different stochastic forcing types */
const forcing_type None = 0, Peak = 1, Parabolic = 2, Band = 3;

const enum_type
    /* indices used for vectors/Jacobians in SGS model */
    SGSX = 0,
    SGSY = 1, SGSZ = 2,
    /* indices used for symmetric tensors */
    SGSXX = 0, SGSYY = 1, SGSZZ = 2, SGSXY = 3, SGSYZ = 4, SGSXZ = 5, SGSYX = 3, SGSZY = 4,
    SGSZX = 5;

/* These are the different types of fluid boundary conditions. */

const boundary_type reflecting = 0, outflow = 1, inflow = 2, periodic = 3, shearing = 4,
                    hydrostatic = 5, BoundaryUndefined = 6;

// enum boundary_type {reflecting, outflow, inflow, periodic, BoundaryUndefined};

/* These are the different types of gravity boundary conditions. */

const gravity_boundary_type TopGridPeriodic = 0, TopGridIsolated = 1, SubGridIsolated = 2,
                            GravityUndefined = 3;

// enum gravity_boundary_type {TopGridPeriodic, TopGridIsolated,
// 				    SubGridIsolated, GravityUndefined};

/* Interpolation types (FourthOrderPPM5=6 and FifthOrderWENOZ=7 reserved for PR 6B). */

ENZO_BEGIN_DECLARE_TARGET
inline constexpr interpolation_type ThirdOrderA = 0, SecondOrderA = 1, SecondOrderB = 2,
                                    SecondOrderC = 3, FirstOrderA = 4, InterpolationUndefined = 5,
                                    FourthOrderPPM5 = 6, FifthOrderWENOZ = 7;
ENZO_END_DECLARE_TARGET

// enum interpolation_type {ThirdOrderA, SecondOrderA, SecondOrderB, SecondOrderC,
// 			 FirstOrderA, InterpolationUndefined};

/* Hydrodynamics methods. */

ENZO_BEGIN_DECLARE_TARGET
inline constexpr hydro_method PPM_DirectEuler = 0, PPM_LagrangeRemap = 1, Zeus_Hydro = 2, HD_RK = 3,
                              MHD_RK = 4, NoHydro = 5, MHD_Li = 6, HydroMethodUndefined = 7;

/* Radiation/geometry/solver enums (Roe=7, CT_*>=5 reserved for future PRs). */
inline constexpr enum_type iHI = 0, iHeI = 1, iHeII = 2, LW = 3, IR = 4, XRAYS = 5,
                           TRACINGSPECTRUM = 6, H2II = 7, FUVPEHEATING = 8;
inline constexpr enum_type Cartesian = 0, Spherical = 1, Cylindrical = 2;
inline constexpr enum_type PLM = 0, PPM = 1, CENO = 2, WENO3 = 3, WENO5 = 4, ZERO = 5, Hancock = 6,
                           PPM5 = 8, MP5 = 9;
inline constexpr enum_type FluxReconstruction = 0, HLL = 1, Marquina = 2, LLF = 3, HLLC = 4,
                           TwoShock = 5, HLLD = 6, Roe = 7;
inline constexpr enum_type Neumann = 0, Dirichlet = 1;
inline constexpr enum_type Isotropic = 1, Beamed = -2, Episodic = -3;

inline constexpr mhd_ct_method CT_None = 0, CT_BalsaraSpicer = 1, CT_Athena_LF = 2,
                               CT_Athena_Switch = 3, CT_Biermann = 4, CT_SG07 = 5, CT_UCT_HLL = 6,
                               CT_UCT_HLLD = 7, CT_FourthOrder = 8;

/* Definitions for streaming format */

inline constexpr staggering VERTEX_CENTERED = 0, CELL_CENTERED = 1;
inline constexpr fieldtype SCALAR = 1, VECTOR = 3;

/* Star particle types */

inline constexpr star_type PopIII = PARTICLE_TYPE_SINGLE_STAR, PopII = PARTICLE_TYPE_CLUSTER,
                           NormalStar = PARTICLE_TYPE_STAR,
                           SimpleSource = PARTICLE_TYPE_SIMPLE_SOURCE,
                           BlackHole = PARTICLE_TYPE_BLACK_HOLE,
                           PopIII_CF = PARTICLE_TYPE_COLOR_STAR,  // Non-radiating PopIII
    MBH = PARTICLE_TYPE_MBH, RadSource = PARTICLE_TYPE_RAD, Kravtsov = PARTICLE_TYPE_STAR,
                           CenOstriker = PARTICLE_TYPE_STAR,
                           AccretingParticle = PARTICLE_TYPE_MUST_REFINE,
                           IndividualStar = PARTICLE_TYPE_INDIVIDUAL_STAR,
                           IndividualStarWD = PARTICLE_TYPE_INDIVIDUAL_STAR_WD,
                           IndividualStarRemnant = PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
                           IndividualStarPopIII = PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII,
                           IndividualStarUnresolved = PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED,
                           NSBinary = PARTICLE_TYPE_NEUTRON_STAR_BINARY;
ENZO_END_DECLARE_TARGET

/* Define a float/int union. */

union float_int {
  std::int64_t ival;
  PINT IVAL;
  Real fval;
  FLOAT FVAL;
};

//struct ParticleMoveList {
//  int FromGrid;
//  int ToGrid[6];
//  int NumberToMove[6];
//  float_int *Pointer[6];
//};

struct particle_data {
  FLOAT pos[MAX_DIMENSION];
  Real vel[MAX_DIMENSION];
  Real mass;
  Real attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  PINT id;
  int type;
  int grid;
  int proc;
};

struct hilbert_data {
  std::uint64_t hkey_u64;
  double hkey;
  int grid_num;
};

// Used in DepositParticleMassFlaggingField.C
struct two_int {
  int grid;
  int proc;
};

#endif
