/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A COLLAPSE TEST)
/
/  written by: Greg Bryan
/  date:       May, 1998
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoScratchPool.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

#define NTHETA 1000
#define NR 1000

/********************* PROTOTYPES *********************/

Real gasdev();
void Turbulence_Generator(Real **vel, int dim0, int dim1, int dim2, int ind, Real kmin, Real kmax,
                          Real dk, FLOAT **LeftEdge, FLOAT **CellWidth, int seed, bool normalize);

// Used to compute Bonner-Ebert density profile
double BE(double r);
double q(double r);
double Ang(double a1, double a2, double R, double r);

// Returns random velocity from Maxwellian distribution
double Maxwellian(double c_tilda, double vel_unit, double mu, double gamma);
double ERF(double x);

int ComputeRadialVelocity(Real density, double mass, Real r_init, double VelocityUnits,
                          double LengthUnits, Real dm_velrot_corr, double radius_vr[], double Vr[],
                          double exterior_rho[], int Npts);

/*******************************************************/

static int CollapseTestParticleCount = 0;

static Real CosmologySimulationOmegaBaryonNow = 0.0463;
static Real CollapseTestInitialMetallicity = 1e-6;
static Real SphereColour = 1e-6;

// Purpose & pipeline role:
//   Initialize baryon fields and optional dark-matter particles on one grid for the
//   multi-sphere CollapseTest problem. Applies the sphere-collapse field schema, computes
//   cosmological or physical units, integrates sphere 0's NFW hydrostatic profile to
//   NFWProfile.out, runs a 1-pass (hydro) or 2-pass (particle count then init) setup loop,
//   optionally generates a shared turbulent velocity field, and fills all grid cells
//   (including ghosts) plus active-zone dark-matter particles.
//
// Physics, sphere types & units:
//   In comoving mode CriticalDensity = 2.78e11 * h^2 Msun/Mpc^3 and BoxLength is scaled by
//   ExpansionFactor/h in Mpc; otherwise h = 0.74 sets CriticalDensity while forcing
//   HubbleConstantNow = OmegaMatterNow = 1. SphereType branches: 1 uniform, 2 r^-2, 3 NFW
//   (table lookup for T and sigma), 4 Gaussian (ERF mass), 5 cored r^-2, 6 Bonnor-Ebert
//   polynomial BE(r), 7 Keplerian disk, 8 collapsing top-hat with Bertschinger (1985)
//   infall from ComputeRadialVelocity, 9 circumbinary BH disk (Lippai et al. 2008),
//   10 van der Kruit & Searle (1982) exp(-r/R) sech^2(z/H) disk, 11 r^-2 stellar wind, and
//   12 Burkert-Bodenheimer (1993) m=2 perturbed uniform sphere. For types 7 and 9,
//   PointSourceGravityConstant is converted in place to code units (G M / (L V^2)).
//
// Algorithm steps:
//   Step 1: Apply the sphere-collapse field schema and exit early on non-owning MPI ranks.
//   Step 2: Resolve physical/cosmological units and write sphere 0's NFW profile table.
//   Step 3: Execute 1-pass or 2-pass setup, allocating grids on pass 0 and precomputing
//     sphere masses, rotation periods, and sound speeds.
//   Step 4: Optionally generate a power-spectrum turbulent velocity field in ScratchScope.
//   Step 5: Evaluate sphere profiles, smooth-surface tapering, MultiSpecies/metals/colour,
//     velocities, energies, and optional density-proportional dark-matter particles.
//
// MPI / OpenMP / memory invariants:
//   Non-owning ranks return after setting a placeholder NumberOfParticles without
//   allocating BaryonField or opening NFWProfile.out. Every owning rank writes
//   NFWProfile.out. TurbulenceVelocity is backed by enzo::ScratchScope and freed on return.
//   Uses rand() and file-scope CollapseTestParticleCount, so execution is serial only.
int grid::CollapseTestInitializeGrid(
    int NumberOfSpheres, FLOAT SphereRadius[MAX_SPHERES], FLOAT SphereCoreRadius[MAX_SPHERES],
    Real SphereDensity[MAX_SPHERES], Real SphereTemperature[MAX_SPHERES],
    Real SphereMetallicity[MAX_SPHERES], FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
    Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION], Real SphereFracKeplerianRot[MAX_SPHERES],
    int SphereTurbulenceType, Real SphereTurbulence[MAX_SPHERES],
    Real SphereDispersion[MAX_SPHERES], Real SphereCutOff[MAX_SPHERES],
    Real SphereAng1[MAX_SPHERES], Real SphereAng2[MAX_SPHERES], int SphereNumShells[MAX_SPHERES],
    int SphereType[MAX_SPHERES], int SphereConstantPressure[MAX_SPHERES],
    int SphereSmoothSurface[MAX_SPHERES], Real SphereSmoothRadius[MAX_SPHERES],
    Real SphereHII[MAX_SPHERES], Real SphereHeII[MAX_SPHERES], Real SphereHeIII[MAX_SPHERES],
    Real SphereH2I[MAX_SPHERES], int SphereUseParticles, Real ParticleMeanDensity,
    Real UniformVelocity[MAX_DIMENSION], int SphereUseColour, int SphereUseMetals,
    Real InitialTemperature, Real InitialDensity, int level, Real CollapseTestInitialFractionHII,
    Real CollapseTestInitialFractionHeII, Real CollapseTestInitialFractionHeIII,
    Real CollapseTestInitialFractionHM, Real CollapseTestInitialFractionH2I,
    Real CollapseTestInitialFractionH2II) {
  /* declarations */

  int dim, i, j, k, m, sphere;
  int ActiveDim[MAX_DIMENSION] = {0, 0, 0};
  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0, MetalNum = 0;
  Real xdist, ydist, zdist;

  constexpr int kTurbulenceSeed = 191105;
  enzo::ScratchScope turb_scratch;
  Real *TurbulenceVelocity[MAX_DIMENSION] = {NULL, NULL, NULL};

  for (dim = 0; dim < GridRank; dim++) {
    ActiveDim[dim] = this->GetActiveDimension(dim);
  }

  // Step 1: Apply the sphere-collapse field schema and exit early on non-owning ranks.

  const enzo::init::FieldSchema schema = enzo::init::BuildSphereCollapseFieldSchema(
      GridRank, SphereUseMetals != 0, SphereUseColour != 0, "SN_Colour");
  this->ApplyFieldSchema(schema);
  const int ivel = schema.find_or_zero(Velocity1);
  DeNum = schema.find_or_zero(ElectronDensity);
  HINum = schema.find_or_zero(HIDensity);
  HIINum = schema.find_or_zero(HIIDensity);
  HeINum = schema.find_or_zero(HeIDensity);
  HeIINum = schema.find_or_zero(HeIIDensity);
  HeIIINum = schema.find_or_zero(HeIIIDensity);
  HMNum = schema.find_or_zero(HMDensity);
  H2INum = schema.find_or_zero(H2IDensity);
  H2IINum = schema.find_or_zero(H2IIDensity);
  DINum = schema.find_or_zero(DIDensity);
  DIINum = schema.find_or_zero(DIIDensity);
  HDINum = schema.find_or_zero(HDIDensity);
  MetalNum = schema.find_or_zero(Metallicity);
  const int ColourNum = SphereUseColour ? (schema.count() - 1) : schema.count();

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    NumberOfParticles = (SphereUseParticles > 0) ? 1 : 0;
    for (dim = 0; dim < GridRank; dim++)
      NumberOfParticles *= (GridEndIndex[dim] - GridStartIndex[dim] + 1);
    return SUCCESS;
  }

  // Step 2: Resolve physical/comoving units and tabulate sphere 0's NFW profile.

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits,
      CriticalDensity = 1, BoxLength = 1, mu = Mu;

  FLOAT a, dadt, ExpansionFactor = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time, &a, &dadt);
    ExpansionFactor = a / (1.0 + InitialRedshift);
    CriticalDensity = 2.78e11 * enzo::pow(HubbleConstantNow, 2);        // in Msolar/Mpc^3
    BoxLength = ComovingBoxSize * ExpansionFactor / HubbleConstantNow;  // in Mpc
  } else {
    CriticalDensity = 2.78e11 * enzo::pow(0.74, 2);  // in Msolar/Mpc^3 for h=0.74
    BoxLength = LengthUnits / Mpc_cm;
    HubbleConstantNow = 1.0;
    OmegaMatterNow = 1.0;
  }

  /* Compute NFW profile-info. The parameters are SphereCoreRadius (which is
     the "knee radius") and SphereDensity (the overdensity ar the knee
     radius).  The pressure is computed by integrated the hydro-static
     equation and from this comes the temperature and the dm velocity
     dispersion. */

#define NFW_POINTS 500
  Real NFWMass[NFW_POINTS], NFWPressure[NFW_POINTS], NFWTemp[NFW_POINTS], x1,
      NFWDensity[NFW_POINTS], NFWSigma[NFW_POINTS], m200;
  FLOAT NFWRadius[NFW_POINTS];
  double dpdr = 0, dpdr_old;
  sphere = 0;
  m200 = 0;
  NFWPressure[0] = 1.0 * kboltz * InitialTemperature / (mu * mh);
  FILE *fptr = fopen("NFWProfile.out", "w");
  for (i = 0; i < NFW_POINTS; i++) {
    NFWRadius[i] = SphereRadius[sphere] * enzo::pow(10, -3 * (Real(i) / NFW_POINTS));
    x1 = NFWRadius[i] / SphereCoreRadius[sphere];
    NFWDensity[i] = SphereDensity[sphere] / (x1 * (1.0 + x1) * (1.0 + x1));
    NFWMass[i] = 4.0 * pi * SphereDensity[sphere] *
                 (CriticalDensity / enzo::pow(ExpansionFactor, 3)) *
                 enzo::pow(SphereCoreRadius[sphere] * BoxLength, 3) *
                 (log(1.0 + x1) - x1 / (x1 + 1.0));  // in Msolar
    dpdr_old = dpdr;
    dpdr = GravConst * NFWMass[i] * SolarMass * NFWDensity[i] /
           enzo::pow(NFWRadius[i] * BoxLength * Mpc_cm, 2);
    if (i > 0)
      NFWPressure[i] = NFWPressure[i - 1] - 0.5 * (dpdr + dpdr_old) *
                                                (NFWRadius[i] - NFWRadius[i - 1]) * BoxLength *
                                                Mpc_cm;
    NFWTemp[i] = NFWPressure[i] * mu * mh / (kboltz * NFWDensity[i]);  // in K
    NFWSigma[i] = sqrt(kboltz * NFWTemp[i] / (mu * mh));               // in cm/s
    Real mean_overdensity =
        3.0 * SphereDensity[sphere] / (x1 * x1 * x1) * (log(1.0 + x1) - x1 / (x1 + 1.0));
    enzo::print(fptr, "{} {} {:g} {:g} {:g} {:g} {:g} {:g}\n", i, enzo::full_prec(NFWRadius[i]),
                NFWDensity[i], NFWMass[i], NFWPressure[i], NFWTemp[i], NFWSigma[i],
                mean_overdensity);
    if (mean_overdensity > 200 && m200 == 0)
      m200 = NFWMass[i];
  }
  enzo::print(fptr, "#m200 = {:g}\n", m200);
  fclose(fptr);

  // Step 3: Run 1-pass (hydro) or 2-pass (count then allocate/fill DM particles) setup.

  int SetupLoopCount, npart = 0;
  for (SetupLoopCount = 0; SetupLoopCount < 1 + enzo::min(SphereUseParticles, 1);
       SetupLoopCount++) {
    /* Set densities */

    Real BaryonMeanDensity, ParticleCount = 0;
    switch (SphereUseParticles) {
      case 1:
        BaryonMeanDensity = CosmologySimulationOmegaBaryonNow / OmegaMatterNow;
        break;
      case 2:
        BaryonMeanDensity = 1 - CosmologySimulationOmegaBaryonNow / OmegaMatterNow;
        break;
      default:
        BaryonMeanDensity = 1.0;
    }  // ENDSWITCH SphereUseParticles

    if (!ComovingCoordinates)
      BaryonMeanDensity = 1.0;

    if (ParticleMeanDensity == FLOAT_UNDEFINED)
      ParticleMeanDensity = 1.0 - BaryonMeanDensity;
    else
      BaryonMeanDensity = 1.0 - ParticleMeanDensity;

    /* Set particles. */

    if (SphereUseParticles > 0 && SetupLoopCount > 0) {
      /* If particles already exist (coarse particles), then delete. */

      if (NumberOfParticles > 0)
        this->DeleteParticles();

      /* Use count from previous loop to set particle number. */

      NumberOfParticles = npart;
      npart = 0;

      /* Allocate space. */

      this->AllocateNewParticles(NumberOfParticles);

      /* Particle values will be set below. */

    }  // end: particle initialization

    /* allocate fields */

    if (SetupLoopCount == 0)
      this->AllocateGrids();

    /* Loop over the mesh. */

    Real density, dens1 = 0.0, Velocity[MAX_DIMENSION],
                  DiskVelocity[MAX_DIMENSION] = {0.0, 0.0, 0.0}, temperature, temp1, sigma, sigma1,
                  colour, weight, a = 0.0, DMVelocity[MAX_DIMENSION], metallicity, outer_radius;
    FLOAT r, rcyl, x, y = 0, z = 0;
    int n = 0, ibin;

    double SphereRotationalPeriod[MAX_SPHERES];
    double VelocityKep = 0;
    double RotVelocity[MAX_DIMENSION];
    Real DMRotVelocityCorrection = 1, GasRotVelocityCorrection = 1;
    double VelocitySound[MAX_SPHERES];
    double SphereMass = 0.0, SphereCoreMass = 0.0, SphereCoreDens = 0.0;
    double Scale_Factor[MAX_SPHERES];
    double term1, term2;
    double radius_vr[NR], vr[NR], exterior_rho[NR], radial_velocity;
    Real sin_deltaDisk[MAX_SPHERES];
    double SchwarzschildRadius = 0.0, CavityRadius = 0.0, InnerDensity = 0.0,
           InnerTemperature = 0.0, ThickenTransitionRadius = 0.0, BHMass = 0.0, ScaleHeight = 0.0,
           InnerScaleHeight = 0.0;
    double MidplaneDensity, MidplaneTemperature;
    Real HII_Fraction, HeII_Fraction, HeIII_Fraction, H2I_Fraction;

    /* Pre-compute cloud properties before looping over mesh */

    for (sphere = 0; sphere < NumberOfSpheres; sphere++) {
      Scale_Factor[sphere] = SphereCutOff[sphere] / SphereRadius[sphere];
      sin_deltaDisk[sphere] = sin(pi * SphereCutOff[sphere] / 180.0);

      if (SphereFracKeplerianRot[sphere] <= 0.0 &&
          (SphereType[sphere] == 7 || SphereType[sphere] == 9) && PointSourceGravityConstant > 0)
        SphereFracKeplerianRot[sphere] = 1;

      switch (SphereType[sphere]) {
        case 1:
          SphereMass = (4 * pi / 3.0) * enzo::pow((SphereRadius[sphere] * LengthUnits), 3) *
                       (SphereDensity[sphere] * DensityUnits);
          enzo::print("mass = {:g}, lunit = {:g}, dunit = {:g}, rho = {:g}, r = {}\n", SphereMass,
                      LengthUnits, DensityUnits, SphereDensity[sphere],
                      enzo::full_prec(SphereRadius[sphere]));
          break;

        case 2:
          SphereMass = 4 * pi * enzo::pow((SphereRadius[sphere] * LengthUnits), 3) *
                       (SphereDensity[sphere] * DensityUnits);
          enzo::print("mass = {:g}, lunit = {:g}, dunit = {:g}, rho = {:g}, r = {}\n", SphereMass,
                      LengthUnits, DensityUnits, SphereDensity[sphere],
                      enzo::full_prec(SphereRadius[sphere]));
          break;

        case 3:
          SphereMass = m200 * SolarMass;
          break;

        case 4:
          // Integral of a Gaussian
          term1 = 0.25 * sqrt(pi) * 0.3536 *  // 2^(-3/2) = 0.3536
                  enzo::pow((SphereCoreRadius[sphere]), 3) *
                  ERF(SphereRadius[sphere] / SphereCoreRadius[sphere]);
          term2 = 0.25 * SphereRadius[sphere] * enzo::pow(SphereCoreRadius[sphere], 2) *
                  enzo::exp(-0.5 * enzo::pow((SphereRadius[sphere] / SphereCoreRadius[sphere]), 2));
          SphereMass = (4 * pi * SphereDensity[sphere] * DensityUnits) * enzo::pow(LengthUnits, 3) *
                       (term1 - term2);
          break;

        case 5:
          SphereCoreDens = (SphereDensity[sphere] * DensityUnits) *
                           enzo::pow(SphereCoreRadius[sphere] / SphereRadius[sphere], -2);
          SphereCoreMass = (4 * pi / 3.0) * enzo::pow((SphereCoreRadius[sphere] * LengthUnits), 3) *
                           (SphereCoreDens);
          SphereMass = (4 * pi * SphereDensity[sphere] * DensityUnits *
                        enzo::pow(SphereRadius[sphere] * LengthUnits, 2) *
                        ((SphereRadius[sphere] - SphereCoreRadius[sphere]) * LengthUnits)) +
                       SphereCoreMass;
          break;

        case 6:
          SphereMass =
              enzo::pow(VelocitySound[sphere], 3) /
              (sqrt(4 * pi * enzo::pow((GravConst) / (4 * pi), 3) * (SphereDensity[sphere]))) *
              q(SphereCutOff[sphere]);
          SphereMass = SphereMass * DensityUnits * enzo::pow(LengthUnits, 3);
          break;

        case 7:
          enzo::print("PointSourceGravityConstant[P{}][0] = {:g}\n", MyProcessorNumber,
                      PointSourceGravityConstant);
          if (level == 0)
            SphereMass = PointSourceGravityConstant * SolarMass;
          else
            SphereMass = PointSourceGravityConstant *
                         (LengthUnits * VelocityUnits * VelocityUnits) / GravConst;
          // Convert to code units (accel = vel^2 = 1 at dr = 1)
          PointSourceGravityConstant =
              GravConst * SphereMass / (LengthUnits * VelocityUnits * VelocityUnits);
          enzo::print("PointSourceGravityConstant[P{}][1] = {:g}\n", MyProcessorNumber,
                      PointSourceGravityConstant);
          break;

        case 8:
          SphereMass = (4 * pi / 3.0) * enzo::pow((SphereRadius[sphere] * LengthUnits), 3) *
                       (SphereDensity[sphere] * DensityUnits);
          ComputeRadialVelocity(SphereDensity[sphere], SphereMass, SphereRadius[sphere],
                                VelocityUnits, LengthUnits, DMRotVelocityCorrection, radius_vr, vr,
                                exterior_rho, NR);
          GasRotVelocityCorrection = DMRotVelocityCorrection;
          break;

        // Circumbinary BH accretion disk (Lippai et al. 2008)
        case 9:
          enzo::print("PointSourceGravityConstant[P{}][0] = {:g}\n", MyProcessorNumber,
                      PointSourceGravityConstant);
          if (level == 0)
            SphereMass = PointSourceGravityConstant * SolarMass;
          else
            SphereMass = PointSourceGravityConstant *
                         (LengthUnits * VelocityUnits * VelocityUnits) / GravConst;
          // Convert to code units (accel = vel^2 = 1 at dr = 1)
          PointSourceGravityConstant =
              GravConst * SphereMass / (LengthUnits * VelocityUnits * VelocityUnits);
          enzo::print("PointSourceGravityConstant[P{}][1] = {:g}\n", MyProcessorNumber,
                      PointSourceGravityConstant);

          BHMass = SphereMass / SolarMass;  // in solar masses
          SchwarzschildRadius = 2.0 * GravConst * SphereMass / (clight * clight);
          CavityRadius = 117.0 * SchwarzschildRadius * enzo::pow((BHMass / 1e6), 0.08);
          InnerDensity = 4.31e-10 * enzo::pow((BHMass / 1e8), -0.8) *
                         enzo::pow((CavityRadius / SchwarzschildRadius / 1e3), -0.6) / DensityUnits;
          InnerTemperature = 1.7e6 * enzo::pow((BHMass / 1e6), -0.28);
          InnerScaleHeight = 0.46 * CavityRadius * enzo::pow(BHMass / 1e6, -0.12) / LengthUnits;
          ThickenTransitionRadius =
              1.9e3 * SchwarzschildRadius * enzo::pow((BHMass / 1e6), 2.0 / 21) / LengthUnits;
          CavityRadius /= LengthUnits;
          enzo::print("cgs: {:g} {:g} {:g} {:g} {:g} {:g}\n", SchwarzschildRadius,
                      CavityRadius * LengthUnits, InnerDensity * DensityUnits, InnerTemperature,
                      ThickenTransitionRadius * LengthUnits, InnerScaleHeight * LengthUnits);
          enzo::print("code: {:g} {:g} {:g} {:g} {:g} {:g}\n", SchwarzschildRadius / LengthUnits,
                      CavityRadius, InnerDensity, InnerTemperature, ThickenTransitionRadius,
                      InnerScaleHeight);
          break;

        case 12:
          mu = Mu;
          SphereMass = (4.0 * M_PI / 3.0) * enzo::pow((SphereRadius[sphere] * LengthUnits), 3) *
                       (SphereDensity[sphere] * DensityUnits);
          if (debug) {
            enzo::print("{}: Burkert-Bodenheimer sphere mass = {:g}, rho = {:g}, r = {}\n",
                        __FUNCTION__, SphereMass, SphereDensity[sphere],
                        enzo::full_prec(SphereRadius[sphere]));
          }
          break;

      }  // ENDSWITCH SphereType

      enzo::print("\nSphere Mass (M_sun): {:f}\n", SphereMass / SolarMass);
      VelocityKep = sqrt(GravConst * SphereMass / (SphereRadius[sphere] * (LengthUnits)));

      if (SphereFracKeplerianRot[sphere] > 0) {
        SphereRotationalPeriod[sphere] = 2 * pi * SphereRadius[sphere] * (LengthUnits) /
                                         (SphereFracKeplerianRot[sphere] * VelocityKep);
        SphereRotationalPeriod[sphere] /= TimeUnits;
      } else
        SphereRotationalPeriod[sphere] = 0.0;

      enzo::print("\nKeplerian Rotation Period (s): {:g}\n",
                  SphereRotationalPeriod[sphere] * SphereFracKeplerianRot[sphere] * TimeUnits);
      enzo::print("\nSphere Rotation Period (s): {:g}\n",
                  SphereRotationalPeriod[sphere] * TimeUnits);

      // Calculate speed of sound for this sphere
      VelocitySound[sphere] =
          sqrt((SphereTemperature[sphere] * Gamma * kboltz) / (mu * mh)) / VelocityUnits;
      enzo::print("\nVelocitySound (cm s^-1): {:g}\n", VelocitySound[sphere] * VelocityUnits);

    }  // ENDFOR sphere

    // Step 4: Generate optional power-spectrum turbulence once in ScratchScope.
    bool SphereTurbulenceExists = false;
    for (sphere = 0; sphere < NumberOfSpheres; sphere++)
      SphereTurbulenceExists |= (SphereTurbulence[sphere] > Real(0.0));
    if (SphereTurbulenceType == 1 && SphereTurbulenceExists && TurbulenceVelocity[0] == NULL) {
      const int slope = 4;
      const Real k1 = 5.0;
      const Real k2 = 8.0;
      const Real dk = 1.0;
      const int activesize = this->GetActiveSize();
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        TurbulenceVelocity[dim] =
            turb_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(activesize));
      }
      Turbulence_Generator(TurbulenceVelocity, ActiveDim[0], ActiveDim[1], ActiveDim[2], slope, k1,
                           k2, dk, CellLeftEdge, CellWidth, kTurbulenceSeed, true);
    }

    // Step 5: Evaluate sphere profiles, chemistry, energetics, and optional DM particles.
    for (k = 0; k < GridDimension[2]; k++)
      for (j = 0; j < GridDimension[1]; j++)
        for (i = 0; i < GridDimension[0]; i++, n++) {
          /* Compute position */

          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          if (GridRank > 1)
            y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
          if (GridRank > 2)
            z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

          /* Loop over spheres. */

          density = InitialDensity;
          temperature = temp1 = InitialTemperature;
          sigma = sigma1 = 0;
          colour = SphereColour * CoolData.SolarMetalFractionByMass;
          metallicity = CollapseTestInitialMetallicity * CoolData.SolarMetalFractionByMass;
          HII_Fraction = CollapseTestInitialFractionHII;
          HeII_Fraction = CollapseTestInitialFractionHeII;
          HeIII_Fraction = CollapseTestInitialFractionHeIII;
          H2I_Fraction = CollapseTestInitialFractionH2I;
          for (dim = 0; dim < MAX_DIMENSION; dim++) {
            Velocity[dim] = 0;
            DMVelocity[dim] = 0;
          }
          for (sphere = 0; sphere < NumberOfSpheres; sphere++) {
            /* Find distance from center. */

            FLOAT xpos, ypos, zpos;

            xpos = x - SpherePosition[sphere][0];
            ypos = y - SpherePosition[sphere][1];
            zpos = z - SpherePosition[sphere][2];

            r = sqrt(xpos * xpos + ypos * ypos + zpos * zpos);
            rcyl = sqrt(xpos * xpos + ypos * ypos);
            r = enzo::max(r, 0.1 * CellWidth[0][0]);
            rcyl = enzo::max(rcyl, 0.1 * CellWidth[0][0]);

            /* Compute Cartesian coordinates for rotational properties */

            outer_radius = (SphereSmoothSurface[sphere] == TRUE)
                               ? SphereSmoothRadius[sphere] * SphereRadius[sphere]
                               : SphereRadius[sphere];
            if (r < outer_radius) {
              /* Compute spherical coordinate theta */

              if (xpos != 0) {
                if (xpos > 0 && ypos >= 0)
                  ;
                else if (xpos < 0 && ypos >= 0)
                  ;
                else if (xpos < 0 && ypos < 0)
                  ;
                else if (xpos > 0 && ypos < 0)
                  ;
              } else if (xpos == 0 && ypos > 0)
                ;
              else if (xpos == 0 && ypos < 0)
                ;
              else
                ;

              // Find out which shell the cell is in
              a = Ang(SphereAng1[sphere], SphereAng2[sphere], SphereRadius[sphere], r);

              /* Start with solid body rotation and then add in a
		 velocity of a fraction of sound speed in a random
		 direction to create turbulence */

              if (SphereRotationalPeriod[sphere] > 0) {
                RotVelocity[0] =
                    -2 * pi * (ypos * cos(a) + zpos * sin(a)) / SphereRotationalPeriod[sphere];
                RotVelocity[1] = 2 * pi * (xpos * cos(a)) / SphereRotationalPeriod[sphere];
                RotVelocity[2] = 2 * pi * (xpos * sin(a)) / SphereRotationalPeriod[sphere];
                if (SphereType[sphere] == 7 || SphereType[sphere] == 9)
                  GasRotVelocityCorrection = enzo::pow(rcyl / SphereRadius[sphere], -1.5);
                for (dim = 0; dim < MAX_DIMENSION; dim++) {
                  Velocity[dim] = GasRotVelocityCorrection * RotVelocity[dim];
                  DMVelocity[dim] = DMRotVelocityCorrection * RotVelocity[dim];
                }
              } else {
                RotVelocity[0] = RotVelocity[1] = RotVelocity[2] = 0;
              }
              if (SphereTurbulenceType == 0) {
                Velocity[0] += SphereTurbulence[sphere] *
                               Maxwellian(VelocitySound[sphere], VelocityUnits, mu, Gamma);
                Velocity[1] += SphereTurbulence[sphere] *
                               Maxwellian(VelocitySound[sphere], VelocityUnits, mu, Gamma);
                Velocity[2] += SphereTurbulence[sphere] *
                               Maxwellian(VelocitySound[sphere], VelocityUnits, mu, Gamma);
              } else if (SphereTurbulenceType == 1 && TurbulenceVelocity[0] != NULL) {
                if (i >= GridStartIndex[0] && i <= GridEndIndex[0] && j >= GridStartIndex[1] &&
                    j <= GridEndIndex[1] && k >= GridStartIndex[2] && k <= GridEndIndex[2]) {
                  const int igrid = (i - GridStartIndex[0]) +
                                    (j - GridStartIndex[1]) * ActiveDim[0] +
                                    (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1];
                  for (dim = 0; dim < GridRank; dim++) {
                    Velocity[dim] += VelocitySound[sphere] * SphereTurbulence[sphere] *
                                     TurbulenceVelocity[dim][igrid];
                  }
                }
              }
              m = 0;

              /* If collapsing uniform sphere, add radial velocity (see
		 Bertschinger 1985) */

              if (SphereType[sphere] == 8) {
                ibin = (int)floor(r * NR);
                radial_velocity = vr[ibin] + (vr[ibin + 1] - vr[ibin]) /
                                                 (radius_vr[ibin + 1] - radius_vr[ibin]) *
                                                 (r - radius_vr[ibin]);
                Velocity[0] += radial_velocity * xpos / r;
                Velocity[1] += radial_velocity * ypos / r;
                Velocity[2] += radial_velocity * zpos / r;
                DMVelocity[0] += radial_velocity * xpos / r;
                DMVelocity[1] += radial_velocity * ypos / r;
                DMVelocity[2] += radial_velocity * zpos / r;
              }

              /* 1) Uniform */

              if (SphereType[sphere] == 1)
                dens1 = SphereDensity[sphere];

              /* 2) r^-2 POWer law */

              if (SphereType[sphere] == 2)
                dens1 = SphereDensity[sphere] * enzo::pow(r / SphereRadius[sphere], -2);

              /* 3) NFW profile (use look-up table for temperature and
		 velocity dispersion)*/

              if (SphereType[sphere] == 3) {
                x1 = r / SphereCoreRadius[sphere];
                dens1 = SphereDensity[sphere] / (x1 * (1.0 + x1) * (1.0 + x1));
                for (m = 1; m < NFW_POINTS; m++)
                  if (r > NFWRadius[m]) {
                    temp1 = NFWTemp[m] + (NFWTemp[m - 1] - NFWTemp[m]) * (r - NFWRadius[m]) /
                                             (NFWRadius[m - 1] - NFWRadius[m]);
                    sigma1 = NFWSigma[m] + (NFWSigma[m - 1] - NFWSigma[m]) * (r - NFWRadius[m]) /
                                               (NFWRadius[m - 1] - NFWRadius[m]);
                    break;
                  }
              }

              /* 4) Gaussian */

              if (SphereType[sphere] == 4) {
                dens1 = SphereDensity[sphere] *
                        enzo::exp(-0.5 * enzo::pow(r / SphereCoreRadius[sphere], 2));
              }

              /* 5) r^-2 POWer law with core radius */

              if (SphereType[sphere] == 5) {
                if (r < SphereCoreRadius[sphere]) {
                  dens1 = SphereDensity[sphere] *
                          enzo::pow(SphereCoreRadius[sphere] / SphereRadius[sphere], -2);
                } else {
                  dens1 = SphereDensity[sphere] * enzo::pow(r / SphereRadius[sphere], -2);
                }
              }

              /* 6) Bonnor-Ebert Sphere */

              if (SphereType[sphere] == 6) {
                dens1 = SphereDensity[sphere] * BE(r * Scale_Factor[sphere]);
              }

              /* 7) Uniform density, Keplerian disk */

              if (SphereType[sphere] == 7) {
                if (fabs(zpos / r) < sin_deltaDisk[sphere] && r > SphereCoreRadius[sphere]) {
                  dens1 = SphereDensity[sphere];
                  temperature = SphereTemperature[sphere] -
                                GravConst * SphereMass * (mh / kboltz) *
                                    (1.0 / rcyl - 1.0 / sqrt(rcyl * rcyl + zpos * zpos)) /
                                    LengthUnits;
                  //printf("r=%" FSYM", z=%" FSYM", T=%" GSYM"\n", r,zpos,temperature);
                } else
                  dens1 = InitialDensity;
              }

              /* 8) Uniform density, collapsing sphere after
		 turnaround.  Factor of 0.79 compensates for the
		 larger dispersion associated with the top-hat */

              if (SphereType[sphere] == 8) {
                dens1 = SphereDensity[sphere];
                sigma1 = SphereDispersion[sphere] * VelocityKep * r / SphereRadius[sphere];
              }

              /* 9) Circumbinary BH accretion disk (Lippai et al. 2008) */

              if (SphereType[sphere] == 9) {
                MidplaneDensity = InnerDensity * enzo::pow(rcyl / CavityRadius, -0.6);
                MidplaneTemperature = InnerTemperature * enzo::pow(rcyl / CavityRadius, -0.9);
                if (rcyl < ThickenTransitionRadius)
                  ScaleHeight = InnerScaleHeight;
                else
                  ScaleHeight = InnerScaleHeight * enzo::pow(rcyl / ThickenTransitionRadius, 1.05);
                ScaleHeight = enzo::max(ScaleHeight, 2 * CellWidth[0][0]);

                //		printf("r=%" FSYM", z=%" FSYM", h=%" GSYM", rho=%" GSYM", T=%" GSYM"\n",
                //		       rcyl,zpos,ScaleHeight,MidplaneDensity,MidplaneTemperature);
                if (fabs(zpos) < ScaleHeight && rcyl > SphereCoreRadius[sphere] &&
                    rcyl > CavityRadius) {
                  dens1 = MidplaneDensity;
                  temperature = MidplaneTemperature;
                  //		    GravConst * SphereMass * (mh/kboltz) *
                  //		    (1.0/rcyl - 1.0/sqrt(rcyl*rcyl + zpos*zpos)) / LengthUnits;
                  //		  printf("r=%" FSYM", z=%" FSYM", h=%" GSYM", rho=%" GSYM", T=%" GSYM"\n",
                  //			 rcyl, zpos, ScaleHeight, dens1, temperature);
                } else {
                  dens1 = InitialDensity;
                  Velocity[0] = Velocity[1] = Velocity[2] = 0.0f;
                }

              }  // ENDIF type 9

              /* 10) disk (ok, it's not a sphere, ... ) */

              if (SphereType[sphere] == 10) {
                FLOAT xpos, ypos, zpos, xpos1, ypos1, zpos1, zheight, drad;
                FLOAT ScaleHeightz = SphereCoreRadius[sphere] / 6.0,
                      ScaleHeightR = SphereCoreRadius[sphere];

                /* Loop over dims if using Zeus (since vel's face-centered). */

                for (dim = 0; dim < 1 + (HydroMethod == Zeus_Hydro ? GridRank : 0); dim++) {
                  /* Compute position. */

                  xpos = x - SpherePosition[sphere][0] - (dim == 1 ? 0.5 * CellWidth[0][0] : 0.0);
                  ypos = y - SpherePosition[sphere][1] - (dim == 2 ? 0.5 * CellWidth[1][0] : 0.0);
                  zpos = z - SpherePosition[sphere][2] - (dim == 3 ? 0.5 * CellWidth[2][0] : 0.0);

                  /* Compute z and r_perp (SphereVelocity is angular momentum 
		     and must have unit length). */

                  zheight = SphereVelocity[sphere][0] * xpos + SphereVelocity[sphere][1] * ypos +
                            SphereVelocity[sphere][2] * zpos;
                  xpos1 = xpos - zheight * SphereVelocity[sphere][0];
                  ypos1 = ypos - zheight * SphereVelocity[sphere][1];
                  zpos1 = zpos - zheight * SphereVelocity[sphere][2];
                  drad = sqrt(xpos1 * xpos1 + ypos1 * ypos1 + zpos1 * zpos1);

                  /* If we're above the disk, then exit. */

                  //		if (zheight > max(5.0*ScaleHeightz, 2.0*CellWidth[0][0]))
                  //		  continue;

                  /* Compute density (van der Kruit & Searle 1982  1982A&A...110...61V ). */

                  if (dim == 0)
                    dens1 = SphereDensity[sphere] * enzo::exp(-drad / ScaleHeightR) /
                            enzo::pow(cosh(zheight / enzo::max(ScaleHeightz, CellWidth[0][0])), 2);

                  //		if (dens1 < density)
                  //		  break;

                  /* Compute velocity magnitude (divided by drad). 
		     This assumes PointSourceGravityPosition and Sphere center 
		     are the same.  This should be fixed to use the disk mass
		     as well, but that's a bit tricky. */

                  //		float vel = sqrt(PointSourceGravityConstant/drad)/drad;

                  Real accel = PointSourceGravityConstant;
                  if (PointSourceGravity == 1)
                    accel = PointSourceGravityConstant /
                            (enzo::pow(drad, 3) + enzo::pow(PointSourceGravityCoreRadius, 3));
                  if (PointSourceGravity == 2) {
                    x1 = drad / PointSourceGravityCoreRadius;
                    accel = PointSourceGravityConstant * (log(1 + x1) - x1 / (1 + x1)) /
                            enzo::pow(drad, 3);
                  }

                  Real vel = sqrt(accel);

                  /* Compute velocty: L x r_perp. */

                  if (dim == 0 || dim == 1)
                    DiskVelocity[0] = vel * (SphereVelocity[sphere][1] * zpos1 -
                                             SphereVelocity[sphere][2] * ypos1);
                  if (dim == 0 || dim == 2)
                    DiskVelocity[1] = vel * (SphereVelocity[sphere][2] * xpos1 +
                                             SphereVelocity[sphere][0] * zpos1);
                  if (dim == 0 || dim == 3)
                    DiskVelocity[2] = vel * (SphereVelocity[sphere][0] * ypos1 -
                                             SphereVelocity[sphere][1] * xpos1);

                }  // end: loop over dims

              }  // end: disk

              /* 11) stellar wind, with r^-2 POWer law density*/
              if (SphereType[sphere] == 11) {
                radial_velocity = StellarWindSpeed / VelocityUnits;
                dens1 = StellarWindDensity * enzo::pow(r / StellarWindRadius, -2);
                Velocity[0] += radial_velocity * xpos / r;
                Velocity[1] += radial_velocity * ypos / r;
                Velocity[2] += radial_velocity * zpos / r;
              }  // end stellar wind

              /* 12) Burkert-Bodenheimer (1993) m=2 perturbed uniform sphere */
              if (SphereType[sphere] == 12) {
                const FLOAT r_xy2 = xpos * xpos + ypos * ypos;
                const FLOAT cos2phi =
                    (r_xy2 > FLOAT(0.0)) ? ((xpos * xpos - ypos * ypos) / r_xy2) : FLOAT(1.0);
                const Real m2mode = Real(1.0) + Real(0.1) * static_cast<Real>(cos2phi);
                dens1 = SphereDensity[sphere] * m2mode;
              }

              /* If the density is larger than the background (or the previous
		 sphere), then set the velocity. */

              if (dens1 > InitialDensity) {
                if (density <= InitialDensity) {
                  density = dens1;
                } else {
                  density += dens1;
                }
                weight = dens1 / density;

                //	      if (temp1 == InitialTemperature)
                //		temperature = (1-weight)*temperature +
                //		  weight*SphereTemperature[sphere];
                //	      else
                //		temperature = (1-weight)*temperature + weight*temp1;
                //	      temp1 = InitialTemperature;

                if (SphereType[sphere] != 7 && SphereType[sphere] != 9) {
                  if (temp1 == InitialTemperature) {
                    if (SphereConstantPressure[sphere] == TRUE) {
                      temperature = SphereTemperature[sphere] * (SphereDensity[sphere] / dens1);
                    } else {
                      temperature = SphereTemperature[sphere];
                    }
                  } else {
                    temperature = temp1;
                  }
                }

                sigma = sigma1;
                if (SphereType[sphere] != 10)
                  for (dim = 0; dim < GridRank; dim++)
                    Velocity[dim] = Velocity[dim] + SphereVelocity[sphere][dim];
                //		  Velocity[dim] = (1-weight)*Velocity[dim] +
                //		    weight*SphereVelocity[sphere][dim];
                else
                  for (dim = 0; dim < GridRank; dim++)
                    Velocity[dim] = (1 - weight) * Velocity[dim] + weight * DiskVelocity[dim];

                // printf("%" ISYM" %" ISYM" %" ISYM": rho=%" GSYM", w=%" GSYM", T=%" GSYM", V=%" GSYM" %" GSYM" %" GSYM"\n", i, j, k,
                //	  density, weight, temperature, Velocity[0], Velocity[1],
                //	  Velocity[2]);

                /* only mark first sphere */
                if (sphere == 0)
                  colour = SphereColour * CoolData.SolarMetalFractionByMass;

                HII_Fraction = SphereHII[sphere];
                HeII_Fraction = SphereHeII[sphere];
                HeIII_Fraction = SphereHeIII[sphere];
                H2I_Fraction = SphereH2I[sphere];
              }

              //metallicity += SphereMetallicity[sphere];
              metallicity = SphereMetallicity[sphere];

            }  // end: if (r < SphereRadius)
            else {
              /* If collapsing uniform sphere, add radial velocity and
	       density (see Bertschinger 1985) */

              if (SphereType[sphere] == 8) {
                ibin = (int)floor(r * NR);
                radial_velocity = vr[ibin] + (vr[ibin + 1] - vr[ibin]) /
                                                 (radius_vr[ibin + 1] - radius_vr[ibin]) *
                                                 (r - radius_vr[ibin]);
                density = exterior_rho[ibin] + (exterior_rho[ibin + 1] - exterior_rho[ibin]) /
                                                   (radius_vr[ibin + 1] - radius_vr[ibin]) *
                                                   (r - radius_vr[ibin]);

                // IGM in pressure equilibrium (2.388 is the density at
                // the turnaround radius)
                temperature = InitialTemperature / (density / 2.388);

                Velocity[0] += radial_velocity * xpos / r;
                Velocity[1] += radial_velocity * ypos / r;
                Velocity[2] += radial_velocity * zpos / r;
                DMVelocity[0] += radial_velocity * xpos / r;
                DMVelocity[1] += radial_velocity * ypos / r;
                DMVelocity[2] += radial_velocity * zpos / r;

                // Add rotational velocities

                if (SphereRotationalPeriod[sphere] > 0) {
                  RotVelocity[0] =
                      -2 * pi * (ypos * cos(a) + zpos * sin(a)) / SphereRotationalPeriod[sphere];
                  RotVelocity[1] = 2 * pi * (xpos * cos(a)) / SphereRotationalPeriod[sphere];
                  RotVelocity[2] = 2 * pi * (xpos * sin(a)) / SphereRotationalPeriod[sphere];
                  for (dim = 0; dim < MAX_DIMENSION; dim++) {
                    DMVelocity[dim] += DMRotVelocityCorrection * RotVelocity[dim];
                    Velocity[dim] += GasRotVelocityCorrection * RotVelocity[dim];
                  }
                }

              }  // ENDIF type == 8
            }

            if (SphereSmoothSurface[sphere] == TRUE &&
                r < SphereSmoothRadius[sphere] * SphereRadius[sphere] && r > SphereRadius[sphere]) {
              Real ramp = 1.0 - 1.0 * tanh((3.0 / (SphereSmoothRadius[sphere] - 1.0)) *
                                           (r / SphereRadius[sphere] - 1.0));
              ramp = enzo::max(ramp, 1.0 / density);
              density *= ramp;
              if (SphereConstantPressure[sphere] == TRUE) {
                temperature /= ramp;
              }
            }  // end: if (SmoothSurface)

          }  // end: loop over spheres

          /* Set density. */

          BaryonField[0][n] = density * BaryonMeanDensity;

          /* If doing multi-species (HI, etc.), set these. */

          if (MultiSpecies > 0) {
            BaryonField[HIINum][n] = HII_Fraction * CoolData.HydrogenFractionByMass *
                                     BaryonField[0][n] * sqrt(OmegaMatterNow) /
                                     (OmegaMatterNow * BaryonMeanDensity * HubbleConstantNow);
            //	    (CosmologySimulationOmegaBaryonNow*HubbleConstantNow);

            BaryonField[HeIINum][n] =
                HeII_Fraction * BaryonField[0][n] * 4.0 * (1.0 - CoolData.HydrogenFractionByMass);
            BaryonField[HeIIINum][n] =
                HeIII_Fraction * BaryonField[0][n] * 4.0 * (1.0 - CoolData.HydrogenFractionByMass);
            BaryonField[HeINum][n] = (1.0 - CoolData.HydrogenFractionByMass) * BaryonField[0][n] -
                                     BaryonField[HeIINum][n] - BaryonField[HeIIINum][n];

            if (MultiSpecies > 1) {
              BaryonField[HMNum][n] = CollapseTestInitialFractionHM * BaryonField[HIINum][n] *
                                      enzo::pow(temperature, Real(0.88));
              BaryonField[H2IINum][n] = CollapseTestInitialFractionH2II * 2.0 *
                                        BaryonField[HIINum][n] * enzo::pow(temperature, Real(1.8));
              if (ComovingCoordinates)
                BaryonField[H2INum][n] = H2I_Fraction * BaryonField[0][n] *
                                         CoolData.HydrogenFractionByMass * enzo::pow(301.0, 5.1) *
                                         enzo::pow(OmegaMatterNow, Real(1.5)) /
                                         (OmegaMatterNow * BaryonMeanDensity) /
                                         //	      CosmologySimulationOmegaBaryonNow/
                                         HubbleConstantNow * 2.0;
              else
                BaryonField[H2INum][n] =
                    H2I_Fraction * CoolData.HydrogenFractionByMass * BaryonField[0][n];
            }

            BaryonField[HINum][n] =
                CoolData.HydrogenFractionByMass * BaryonField[0][n] - BaryonField[HIINum][n];
            if (MultiSpecies > 1)
              BaryonField[HINum][n] -=
                  BaryonField[HMNum][n] + BaryonField[H2IINum][n] + BaryonField[H2INum][n];

            BaryonField[DeNum][n] = BaryonField[HIINum][n] + 0.25 * BaryonField[HeIINum][n] +
                                    0.5 * BaryonField[HeIIINum][n];
            if (MultiSpecies > 1)
              BaryonField[DeNum][n] += 0.5 * BaryonField[H2IINum][n] - BaryonField[HMNum][n];

            /* Set Deuterium species (assumed to be negligible). */

            if (MultiSpecies > 2) {
              BaryonField[DINum][n] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HINum][n];
              BaryonField[DIINum][n] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HIINum][n];
              BaryonField[HDINum][n] = CoolData.DeuteriumToHydrogenRatio * BaryonField[H2INum][n];
            }
          }

          /* If there are metals, set it. */

          if (SphereUseMetals)
            BaryonField[MetalNum][n] =
                metallicity * CoolData.SolarMetalFractionByMass * BaryonField[0][n];

          /* If there is a colour field, set it. */

          if (SphereUseColour)
            BaryonField[ColourNum][n] = colour * BaryonField[0][n];

          /* Set Velocities. */

          for (dim = 0; dim < GridRank; dim++)
            BaryonField[ivel + dim][n] = Velocity[dim] + UniformVelocity[dim];

          /* Set energy (thermal and then total if necessary). */

          BaryonField[1][n] = temperature / TemperatureUnits / ((Gamma - 1.0) * mu);

          if (DualEnergyFormalism)
            BaryonField[2][n] = BaryonField[1][n];

          if (HydroMethod != Zeus_Hydro)
            for (dim = 0; dim < GridRank; dim++)
              BaryonField[1][n] += 0.5 * enzo::pow(BaryonField[ivel + dim][n], 2);

          /* Set particles if being used (generate a number of particle
	     proportional to density). */

          if (SphereUseParticles)
            if (i >= GridStartIndex[0] && i <= GridEndIndex[0] && j >= GridStartIndex[1] &&
                j <= GridEndIndex[1] && k >= GridStartIndex[2] && k <= GridEndIndex[2]) {
              ParticleCount += density / enzo::pow(Real(RefineBy), GridRank * level);
              while (ParticleCount > 1) {
                if (SetupLoopCount > 0) {
                  ParticleMass[npart] =
                      ParticleMeanDensity * enzo::pow(Real(RefineBy), GridRank * level);
                  ParticleNumber[npart] = CollapseTestParticleCount++;
                  ParticleType[npart] = PARTICLE_TYPE_DARK_MATTER;

                  /* Set random position within cell. */

                  ParticlePosition[0][npart] =
                      x + CellWidth[0][0] * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
                  ParticlePosition[1][npart] =
                      y + CellWidth[1][0] * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
                  ParticlePosition[2][npart] =
                      z + CellWidth[2][0] * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);

                  /* Set bulk velocity. */

                  for (sphere = 0; sphere < NumberOfSpheres; sphere++) {
                    xdist = ParticlePosition[0][npart] - SpherePosition[sphere][0];
                    ydist = ParticlePosition[1][npart] - SpherePosition[sphere][1];
                    zdist = ParticlePosition[2][npart] - SpherePosition[sphere][2];
                    for (dim = 0; dim < GridRank; dim++)
                      if (sqrt(xdist * xdist + ydist * ydist + zdist * zdist) <
                          SphereRadius[sphere]) {  //particle is inside sphere
                        ParticleVelocity[dim][npart] =
                            DMVelocity[dim] + UniformVelocity[dim] + SphereVelocity[sphere][dim];
                      } else {  //particle is outside sphere
                        ParticleVelocity[dim][npart] = DMVelocity[dim] + UniformVelocity[dim];
                      }
                  }
                  /* Add random velocity; */

                  if (sigma != 0)
                    for (dim = 0; dim < GridRank; dim++)
                      ParticleVelocity[dim][npart] += gasdev() * sigma / VelocityUnits;
                }
                npart++;
                ParticleCount -= 1.0;
              }
            }  // end: if statement

        }  // end loop over grid

  }  // end loop SetupLoopCount

  if (SphereUseParticles && debug)
    enzo::print("CollapseTestInitialize: NumberOfParticles = {}\n", NumberOfParticles);

  return SUCCESS;
}

// Cached second deviate for Box-Muller pairing (serial; not thread-safe).
static int gasdev_iset = 0;
static Real gasdev_gset;

// Return a Gaussian random deviate with zero mean and unit variance using the polar
// Box-Muller method (adapted from Numerical Recipes). Reads rand() and static cache state.
Real gasdev() {
  Real v1 = 0.0, v2 = 0.0, r = 0, fac, gasdev_ret;
  if (gasdev_iset == 0) {
    while (r >= 1 || r == 0) {
      v1 = 2.0 * Real(rand()) / (Real(RAND_MAX)) - 1.0;
      v2 = 2.0 * Real(rand()) / (Real(RAND_MAX)) - 1.0;
      r = v1 * v1 + v2 * v2;
    }
    fac = sqrt(-2.0 * log(r) / r);
    gasdev_gset = v1 * fac;
    gasdev_ret = v2 * fac;
    gasdev_iset = 1;
  } else {
    gasdev_ret = gasdev_gset;
    gasdev_iset = 0;
  }
  return gasdev_ret;
}

/************************************************************************/

double BE(double r) {
  double factor;
  factor = 4.8089e-04 * enzo::pow(r, 5) - 1.0173e-02 * enzo::pow(r, 4) +
           7.7899e-02 * enzo::pow(r, 3) - 2.3299e-01 * enzo::pow(r, 2) + 1.4721e-02 * r +
           1.0008e+00;
  return factor;
}

/************************************************************************/

double q(double r) {
  double factor;
  factor = 0.0015970 * enzo::pow(r, 5) - 0.0229113 * enzo::pow(r, 4) + 0.0386709 * enzo::pow(r, 3) +
           0.7350457 * enzo::pow(r, 2) - 0.5490283 * r + 0.0872061;
  return factor;
}

/************************************************************************/

double Ang(double a1, double a2, double R, double r) {
  return ((a2 - a1) / R) * r + a1;
}

/************************************************************************/

// Draw one 1D velocity component (code units) from a thermal Maxwellian with sound speed
// c_tilda (code units), velocity scale vel_unit (cm/s), mean molecular weight mu, and
// adiabatic index gamma, using rand() and Box-Muller transform.
double Maxwellian(double c_tilda, double vel_unit, double mu, double gamma) {
  // Set constants

  // Compute temperature in cgs units
  double c = c_tilda * vel_unit;
  double T = (enzo::pow(c, 2) * mu * mh) / (kboltz * gamma);

  // Compute random Maxwellian velocity
  double mean = 0;
  double stdev = sqrt((kboltz * T) / (mu * mh));
  double u1 = rand();
  u1 = u1 / RAND_MAX;
  double u2 = rand();
  u2 = u2 / RAND_MAX;
  double x1 = mean + stdev * sqrt(-2 * log(u1)) * cos(2 * pi * u2);
  return (x1 / vel_unit);
}

double ERF(double x) {
  return (2.0 / sqrt(pi)) * (x - enzo::pow(x, 3) / 3.0 + enzo::pow(x, 5) / 10.0 -
                             enzo::pow(x, 7) / 42.0 + enzo::pow(x, 9) / 216.0);
}

// Compute Bertschinger (1985) self-similar radial infall velocity and exterior overdensity
// profiles over development angle Theta in [0.5*pi, 1.9*pi]. Inputs: density (sphere mean
// overdensity), mass (g), r_init (code length), VelocityUnits (cm/s), LengthUnits (cm).
// Outputs: radius_vr[0..Npts-1] (code length in [0, 1)), Vr[0..Npts-1] (peculiar velocity
// in code units, Hubble flow removed), exterior_rho[0..Npts-1] (dimensionless overdensity).
// Note: dm_rotvel_corr is passed by value, so its update is not returned to the caller.
int ComputeRadialVelocity(Real density, double mass, Real r_init, double VelocityUnits,
                          double LengthUnits, Real dm_rotvel_corr, double radius_vr[], double Vr[],
                          double exterior_rho[], int Npts) {
  const Real theta0 = 0.5 * pi, theta1 = 1.9 * pi;
  const Real delta_i = 0.5;
  Real dtheta, delta_t[NTHETA], Theta[NTHETA], Lambda[NTHETA], Chi;
  Real beta[NTHETA], little_d[NTHETA];
  Real local_Vr[NTHETA], local_radius[NTHETA], local_rho[NTHETA], vmax, Vl;
  Real t_init, t_i, r_i, dr;
  Real z_vir, t_vir;
  Real t_ta, rho_ci, r_ta_now;
  int i, n, iinit = 0, i_boundary = 0, ithis = 0;

  dtheta = (theta1 - theta0) / (NTHETA - 1.0);
  for (i = 0; i < NTHETA; i++) {
    Theta[i] = theta0 + i * dtheta;
    Lambda[i] =
        enzo::pow(sin(Theta[i] / 2), 2) * enzo::pow((Theta[i] - sin(Theta[i])) / pi, -8.0 / 9);
    delta_t[i] =
        4.5 * enzo::pow((Theta[i] - sin(Theta[i])), 2) / enzo::pow((1.0 - cos(Theta[i])), 3) - 1.0;
    beta[i] = sin(0.5 * Theta[i]) * sin(0.5 * Theta[i]);
    little_d[i] = 0.75 * (Theta[i] - sin(Theta[i]));
    if (delta_t[i] < density)
      iinit = i;
    if (Theta[i] < pi)  // Turnaround
      ;
  }

  t_init = 5.38e8 * yr_s * enzo::pow((1 + InitialRedshift) / 10.0, -1.5);
  z_vir =
      enzo::pow((Theta[iinit] - sin(Theta[iinit])) / (2 * pi), 2.0 / 3.0) * (1 + InitialRedshift) -
      1.0;
  t_vir = 5.38e8 * yr_s * enzo::pow((1 + z_vir) / 10.0, -1.5);
  t_ta = 0.5 * t_vir;
  t_i = t_ta * enzo::pow(delta_i, 1.5) / (3 * pi / 4);
  rho_ci = 1.0 / (6 * pi * GravConst * t_i * t_i);
  r_i = enzo::pow(mass / (4 * pi / 3.0 * rho_ci), 1.0 / 3.0);

  dm_rotvel_corr = 2 * enzo::pow(2 * r_init / r_i, 2);
  //  dm_rotvel_corr = 1;

  r_ta_now = enzo::pow((3 * pi / 4), -8.0 / 9) * enzo::pow(delta_i, 1.0 / 3.0) * r_i *
             enzo::pow(t_init / t_i, 8.0 / 9);

  for (i = 0; i < NTHETA; i++) {
    local_Vr[NTHETA - i - 1] = (Lambda[i] * r_ta_now / t_init) * sin(Theta[i]) *
                               (Theta[i] - sin(Theta[i])) / enzo::pow(1.0 - cos(Theta[i]), 2);
    Vl = local_Vr[NTHETA - i - 1] / (r_ta_now / t_init);

    // Subtract Hubble flow and convert to code units
    local_Vr[NTHETA - i - 1] = (Vl - (2.0 / 3.0) * Lambda[i]) * r_ta_now / t_init;
    local_Vr[NTHETA - i - 1] /= VelocityUnits;
    Chi = 1.0 - 1.5 * Vl / Lambda[i];
    local_rho[NTHETA - i - 1] = enzo::pow(little_d[i], 2) / enzo::pow(beta[i], 3) / (1.0 + 3 * Chi);
    local_radius[NTHETA - i - 1] = Lambda[i] * r_ta_now / LengthUnits;
    if (local_radius[NTHETA - i - 1] > r_init)
      i_boundary = NTHETA - i - 1;
  }

  dr = 1.0 / Npts;
  vmax = local_Vr[i_boundary];
  for (i = 0; i < Npts; i++) {
    radius_vr[i] = i * dr;
    if (radius_vr[i] > r_init) {
      // Find bin (slow, but we only do this in the initialization, so
      // no worries.
      for (n = 0; n < NTHETA - 1; n++)
        if ((radius_vr[i] > local_radius[n] && radius_vr[i] <= local_radius[n + 1]) ||
            n == NTHETA - 2) {
          ithis = n;
          break;
        }

      // Interpolate
      Vr[i] = local_Vr[ithis] + (local_Vr[ithis + 1] - local_Vr[ithis]) /
                                    (local_radius[ithis + 1] - local_radius[ithis]) *
                                    (radius_vr[i] - local_radius[ithis]);
      exterior_rho[i] = local_rho[ithis] + (local_rho[ithis + 1] - local_rho[ithis]) /
                                               (local_radius[ithis + 1] - local_radius[ithis]) *
                                               (radius_vr[i] - local_radius[ithis]);
    } else {
      Vr[i] = radius_vr[i] / r_init * vmax;
      exterior_rho[i] = density;
    }
    //    printf("%" ISYM": r = %" GSYM" pc, v_r = %" GSYM" km/s, rho = %" GSYM"\n",
    //	   i, radius_vr[i]*LengthUnits/pc, Vr[i]*VelocityUnits/1e5,
    //	   exterior_rho[i]);
  }

  return SUCCESS;
}
#undef NFW_POINTS
