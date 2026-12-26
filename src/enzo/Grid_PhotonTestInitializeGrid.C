/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A COLLAPSE TEST WITH PHOTONS)
/
/  written by: Greg Bryan
/  date:       May, 1998
/  modified1:  Oct, 2003 by Tom Abel -- include photons
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "RadiationSource.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

/********************* PROTOTYPES *********************/

Real ph_gasdev();

// Used to compute Bonner-Ebert density profile
double ph_BE(double r);
double ph_q(double r);
double ph_Ang(double a1, double a2, double R, double r);

// Returns random velocity from Maxwellian distribution
double ph_Maxwellian(double c_tilda, double vel_unit, double mu, double gamma);

/*******************************************************/

static int PhotonTestParticleCount = 0;

// ---------------------------------------------------------------------------------------------
// grid::PhotonTestInitializeGrid
//
// Purpose:
//   Initialize baryon fields, optional HDF5 initial profiles, radiative-transfer fields,
//   optional dark-matter particles, and optical-depth refinement flags for photon-transport
//   collapse, ionization, and blastwave test problems.
//
// Governing Physics, Units & Discretization:
//   - Tabulates a 500-point hydrostatic NFW profile (log-spaced from SphereRadius[0] down by
//     10^-3) integrating dP/dr = -G M(<r) rho / r^2 via the trapezoidal rule to yield NFWTemp,
//     NFWSigma, and m200 (written to NFWProfile.out on rank 0).
//   - Overlays up to NumberOfSpheres regions (SphereType: 1 uniform, 2 r^-2, 3 NFW table,
//     4 Gaussian, 5 cored r^-2, 6 free expansion with slope 9, 7 hydrostatic uniform, 10 Kruit
//     & Searle 1982 sech^2 disk), with optional tanh surface smoothing, solid-body rotation,
//     and 1D Maxwellian turbulence (ph_Maxwellian).
//   - Conserves H/He mass fractions under MultiSpecies (1-3) and computes self-consistent mean
//     molecular weight mu_data for thermal/total energy. Inputs: radii and positions in code
//     length; SphereDensity in code density (overdensity for NFW); temperatures in K;
//     velocities in code units; *Filename as "<hdf5_path>/<dataset_name>".
//
// Algorithm Steps:
//   Step 1: Validate RadiativeTransfer + MultiSpecies, register fields, reset photon
//           packages, and read/broadcast optional HDF5 active-region profiles from rank 0.
//   Step 2: Compute unit conversions (and cosmological CriticalDensity/BoxLength) and build
//           the 500-point hydrostatic NFW lookup table.
//   Step 3: Loop once (or twice with SphereUseParticles to count then allocate DM particles),
//           allocate grids, initialize RT fields, and precompute per-sphere properties.
//   Step 4: Sweep mesh cells to overlay HDF5 profiles and overlapping sphere/disk states.
//   Step 5: Write floored density, conserved MultiSpecies fields, colour, velocities, energy,
//           optional DM particles, and optical-depth refinement flags at radiation sources.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   CPU-only. HDF5 profile reads run on ROOT_PROCESSOR and broadcast via enzo::bcast_vector;
//   grid allocation and cell/particle initialization run only on owning ranks. Not thread-
//   safe due to file-scope PhotonTestParticleCount, rand(), and static state in ph_gasdev().
// ---------------------------------------------------------------------------------------------
int grid::PhotonTestInitializeGrid(
    int NumberOfSpheres, Real SphereRadius[MAX_SPHERES], Real SphereCoreRadius[MAX_SPHERES],
    Real SphereDensity[MAX_SPHERES], Real SphereTemperature[MAX_SPHERES],
    FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
    Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION], Real SphereFracKeplerianRot[MAX_SPHERES],
    Real SphereTurbulence[MAX_SPHERES], Real SphereCutOff[MAX_SPHERES],
    Real SphereAng1[MAX_SPHERES], Real SphereAng2[MAX_SPHERES], int SphereNumShells[MAX_SPHERES],
    int SphereType[MAX_SPHERES], int SphereConstantPressure[MAX_SPHERES],
    int SphereSmoothSurface[MAX_SPHERES], Real SphereSmoothRadius[MAX_SPHERES],
    Real SphereHII[MAX_SPHERES], Real SphereHeII[MAX_SPHERES], Real SphereHeIII[MAX_SPHERES],
    Real SphereH2I[MAX_SPHERES], int SphereUseParticles, Real UniformVelocity[MAX_DIMENSION],
    int SphereUseColour, Real InitialTemperature, int level, Real PhotonTestInitialFractionHII,
    Real PhotonTestInitialFractionHeII, Real PhotonTestInitialFractionHeIII,
    Real PhotonTestInitialFractionHM, Real PhotonTestInitialFractionH2I,
    Real PhotonTestInitialFractionH2II, int RefineByOpticalDepth, int TotalRefinement,
    char *DensityFilename, char *HIIFractionFilename, char *HeIIFractionFilename,
    char *HeIIIFractionFilename, char *TemperatureFilename) {
  /* declarations */

  int dim, i, j, k, m, sphere, active_size, index, cindex;
  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0, kphHINum = 0, kdissH2INum = 0,
      kdissH2IINum = 0, kphHMNum = 0;
  Real *density_field = NULL, *HII_field = NULL, *HeII_field = NULL, *HeIII_field = NULL,
       *Temperature_field = NULL;

  // Step 1: Validate RT requires MultiSpecies, register fields, and reset photon packages.
  if (RadiativeTransfer && (MultiSpecies < 1)) {
    ENZO_FAIL("Grid_PhotonTestInitialize: Radiative Transfer but not MultiSpecies set");
  }
  const enzo::init::FieldSchema schema =
      enzo::init::BuildPhotonTestFieldSchema(GridRank, SphereUseColour != 0, "colour");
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
  const int ColourNum = schema.find_or_zero(Metallicity);
  kphHINum = schema.find_or_zero(kphHI);
  kdissH2INum = schema.find_or_zero(kdissH2I);
  kdissH2IINum = schema.find_or_zero(kdissH2II);
  kphHMNum = schema.find_or_zero(kphHM);

  NumberOfPhotonPackages = 0;
  PhotonPackages.clear();

  /* Return if this doesn't concern us. */

  int ReadData =
      (ParallelRootGridIO == FALSE || (ParallelRootGridIO == TRUE && TotalRefinement < 0));

  active_size = 1;
  int ActiveDims[MAX_DIMENSION];
  for (dim = 0; dim < GridRank; dim++) {
    ActiveDims[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    active_size *= ActiveDims[dim];
  }

  // Parse "<hdf5_path>/<dataset_name>" specs on rank 0 (active-grid OutDims reversed for
  // HDF5 row-major layout) and broadcast contiguous vectors to all MPI ranks.
  std::vector<Real> density_vec, HII_vec, HeII_vec, HeIII_vec, Temperature_vec;
  if (ReadData && DensityFilename != NULL) {
    hsize_t OutDims[MAX_DIMENSION];
    for (dim = 0; dim < GridRank; dim++)
      OutDims[GridRank - dim - 1] = GridEndIndex[dim] - GridStartIndex[dim] + 1;

    auto read_profile_hdf5 = [&](const char *filename, std::vector<Real> &out_vec,
                                 const char *label) {
      if (filename == NULL)
        return;
      // Split at the final '/' into file path and dataset name; read active region only.
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        char buf[MAX_LINE_LENGTH];
        std::snprintf(buf, sizeof(buf), "%s", filename);
        char *slash = strrchr(buf, '/');
        if (slash == NULL || slash == buf || slash[1] == '\0') {
          ENZO_VFAIL("Invalid {} profile specification '{}'.\n", label, filename);
        }
        *slash = '\0';
        char *data_filename = buf;
        char *dataset_name = slash + 1;
        hid_t file_id = H5Fopen(data_filename, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file_id == -1) {
          ENZO_VFAIL("Error opening {} field.", label);
        }
        out_vec.resize(static_cast<std::size_t>(active_size));
        this->read_dataset(GridRank, OutDims, dataset_name, file_id, enzo::hdf5_mem_type<Real>(),
                           out_vec.data(), FALSE, NULL, NULL);
        if (H5Fclose(file_id) == -1) {
          ENZO_VFAIL("Error closing {} field.", label);
        }
      }
      if (NumberOfProcessors > 1) {
        enzo::bcast_vector(out_vec);
      }
    };

    read_profile_hdf5(DensityFilename, density_vec, "density");
    read_profile_hdf5(HIIFractionFilename, HII_vec, "HII");
    read_profile_hdf5(HeIIFractionFilename, HeII_vec, "HeII");
    read_profile_hdf5(HeIIIFractionFilename, HeIII_vec, "HeIII");
    read_profile_hdf5(TemperatureFilename, Temperature_vec, "temperature");
  }

  // Non-owning or deferred ParallelRootGridIO grids still populate NumberOfParticles
  // (active cell count when SphereUseParticles > 0) before returning early.
  if (ProcessorNumber != MyProcessorNumber || !ReadData) {
    NumberOfParticles = (SphereUseParticles > 0) ? 1 : 0;
    for (dim = 0; dim < GridRank; dim++)
      NumberOfParticles *= (GridEndIndex[dim] - GridStartIndex[dim] + 1);
    return SUCCESS;
  }

  density_field = density_vec.empty() ? NULL : density_vec.data();
  HII_field = HII_vec.empty() ? NULL : HII_vec.data();
  HeII_field = HeII_vec.empty() ? NULL : HeII_vec.data();
  HeIII_field = HeIII_vec.empty() ? NULL : HeIII_vec.data();
  Temperature_field = Temperature_vec.empty() ? NULL : Temperature_vec.data();

  // Step 2: Compute unit conversions and build the 500-point hydrostatic NFW profile table.

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits,
      CriticalDensity = 1, BoxLength = 1, mu = 0.6, mu_data;

  FLOAT a, dadt, ExpansionFactor = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time, &a, &dadt);
    ExpansionFactor = a / (1.0 + InitialRedshift);
    CriticalDensity = 2.78e11 * pow(HubbleConstantNow, 2);              // in Msolar/Mpc^3
    BoxLength = ComovingBoxSize * ExpansionFactor / HubbleConstantNow;  // in Mpc
  } else {
    BoxLength = LengthUnits / Mpc_cm;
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
  FILE *fptr = NULL;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    fptr = fopen("NFWProfile.out", "w");
  }
  for (i = 0; i < NFW_POINTS; i++) {
    NFWRadius[i] = SphereRadius[sphere] * pow(10, -3 * (Real(i) / NFW_POINTS));
    x1 = NFWRadius[i] / SphereCoreRadius[sphere];
    NFWDensity[i] = SphereDensity[sphere] / (x1 * (1.0 + x1) * (1.0 + x1));
    NFWMass[i] = 4.0 * pi * SphereDensity[sphere] * (CriticalDensity / pow(ExpansionFactor, 3)) *
                 pow(SphereCoreRadius[sphere] * BoxLength, 3) *
                 (log(1.0 + x1) - x1 / (x1 + 1.0));  // in Msolar
    dpdr_old = dpdr;
    dpdr = GravConst * NFWMass[i] * SolarMass * NFWDensity[i] /
           pow(NFWRadius[i] * BoxLength * Mpc_cm, 2);
    if (i > 0)
      NFWPressure[i] = NFWPressure[i - 1] - 0.5 * (dpdr + dpdr_old) *
                                                (NFWRadius[i] - NFWRadius[i - 1]) * BoxLength *
                                                Mpc_cm;
    NFWTemp[i] = NFWPressure[i] * mu * mh / (kboltz * NFWDensity[i]);  // in K
    NFWSigma[i] = sqrt(kboltz * NFWTemp[i] / (mu * mh));               // in cm/s
    Real mean_overdensity =
        3.0 * SphereDensity[sphere] / (x1 * x1 * x1) * (log(1.0 + x1) - x1 / (x1 + 1.0));
    if (fptr != NULL) {
      enzo::print(fptr, "{} {} {:g} {:g} {:g} {:g} {:g} {:g}\n", i, enzo::full_prec(NFWRadius[i]),
                  NFWDensity[i], NFWMass[i], NFWPressure[i], NFWTemp[i], NFWSigma[i],
                  mean_overdensity);
    }
    if (mean_overdensity > 200 && m200 == 0)
      m200 = NFWMass[i];
  }
  if (fptr != NULL) {
    enzo::print(fptr, "#m200 = {:g}\n", m200);
    fclose(fptr);
  }

  // Step 3: Execute one pass (or two passes when SphereUseParticles > 0: count then fill).

  int SetupLoopCount, npart = 0;
  for (SetupLoopCount = 0; SetupLoopCount < 1 + enzo::min(SphereUseParticles, 1);
       SetupLoopCount++) {
    /* Set densities */

    Real BaryonMeanDensity = SphereUseParticles ? 0.174 : 1.0;
    if (SphereUseParticles == 2)
      BaryonMeanDensity = 0.826;
    Real ParticleMeanDensity = 1.0 - BaryonMeanDensity, ParticleCount = 0;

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
    if (SetupLoopCount == 0) {
      this->AllocateGrids();
    }

    /* Initialize radiation fields */

    if (this->InitializeRadiativeTransferFields() == FAIL) {
      ENZO_FAIL("\nError in InitializeRadiativeTransferFields.\n");
    }

    /* Loop over the mesh. */
    Real density = 1.0, dens1 = 0.0, Velocity[MAX_DIMENSION], temperature = InitialTemperature,
         temp1 = InitialTemperature, sigma = 0.0, sigma1 = 0.0, colour = 1.0e-10,
         outer_radius = 0.0;
    Real HII_Fraction = PhotonTestInitialFractionHII, HeII_Fraction = PhotonTestInitialFractionHeII,
         HeIII_Fraction = PhotonTestInitialFractionHeIII,
         H2I_Fraction = PhotonTestInitialFractionH2I;
    FLOAT r, x, y = 0, z = 0;
    int n = 0;

    Real SphereRotationalPeriod[MAX_SPHERES];
    Real HydrostaticTemperature[MAX_SPHERES];
    Real VelocityKep = 0;
    Real VelocitySound[MAX_SPHERES];
    double SphereMass = 0.0, SphereCoreMass = 0.0, SphereCoreDens = 0.0;

    /* Pre-compute cloud properties before looping over mesh */

    for (sphere = 0; sphere < NumberOfSpheres; sphere++) {
      HydrostaticTemperature[sphere] = (2 * pi * GravConst * mh) / (3.0 * kboltz) *
                                       (SphereDensity[sphere] * DensityUnits) *
                                       pow(SphereRadius[sphere] * LengthUnits, 2.0);
      if (SphereFracKeplerianRot[sphere] > 0.0) {
        //      if (SphereType[sphere] == 7)
        //	HydrostaticTemperature[sphere] *= 1.0 - SphereFracKeplerianRot[sphere];
        if (SphereType[sphere] == 5) {
          SphereCoreDens = (SphereDensity[sphere] * DensityUnits) *
                           pow(SphereCoreRadius[sphere] / SphereRadius[sphere], -2);
          SphereCoreMass =
              (4 * pi / 3) * pow((SphereCoreRadius[sphere] * LengthUnits), 3) * (SphereCoreDens);
          SphereMass = (4 * pi * SphereDensity[sphere] * DensityUnits *
                        pow(SphereRadius[sphere] * LengthUnits, 2) *
                        ((SphereRadius[sphere] - SphereCoreRadius[sphere]) * LengthUnits)) +
                       SphereCoreMass;
          enzo::print("\nSphere Mass (M_sun): {:f}\n", SphereMass / SolarMass);
        } else if (SphereType[sphere] == 1 || SphereType[sphere] == 7) {
          SphereMass = double(4 * pi / 3) * pow((SphereRadius[sphere] * LengthUnits), 3) *
                       double(SphereDensity[sphere] * DensityUnits);
          enzo::print("\nSphere Mass (M_sun): {:f}\n", SphereMass / SolarMass);
        } else if (SphereType[sphere] == 6) {
          VelocitySound[sphere] = sqrt((SphereTemperature[sphere] * Gamma) / mu);
          SphereMass = pow(VelocitySound[sphere], 3) /
                       (sqrt(4 * pi * pow((GravConst) / (4 * pi), 3) * (SphereDensity[sphere]))) *
                       ph_q(SphereCutOff[sphere]);
          SphereMass = SphereMass * DensityUnits * pow(LengthUnits, 3);
          enzo::print("\nSphere Mass (M_sun): {:f}\n", SphereMass / SolarMass);
        }

        VelocityKep = sqrt(GravConst * SphereMass / (SphereRadius[sphere] * (LengthUnits)));
        SphereRotationalPeriod[sphere] = 2 * pi * SphereRadius[sphere] * (LengthUnits) /
                                         (SphereFracKeplerianRot[sphere] * VelocityKep);
        SphereRotationalPeriod[sphere] = SphereRotationalPeriod[sphere] / (TimeUnits);

        enzo::print("\nKeplerian Rotation Period (s): {:f}\n",
                    SphereRotationalPeriod[sphere] * SphereFracKeplerianRot[sphere] * TimeUnits);
        enzo::print("\nSphere Rotation Period (s): {:f}\n",
                    SphereRotationalPeriod[sphere] * TimeUnits);
      } else
        SphereRotationalPeriod[sphere] = 0.0;

      // Calculate speed of sound for this sphere
      VelocitySound[sphere] = sqrt((SphereTemperature[sphere] * Gamma) / mu);
      enzo::print("\nVelocitySound (cm s^-1): {:f}\n",
                  VelocitySound[sphere] * (LengthUnits / TimeUnits));

    }  // ENDFOR sphere

    // Step 4: Sweep mesh cells to overlay HDF5 profiles and overlapping sphere/disk regions.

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

          density = 1.0;
          dens1 = 0.0;
          temperature = temp1 = InitialTemperature;
          HII_Fraction = PhotonTestInitialFractionHII;
          HeII_Fraction = PhotonTestInitialFractionHeII;
          HeIII_Fraction = PhotonTestInitialFractionHeIII;

          if (i >= GridStartIndex[0] && i <= GridEndIndex[0] && j >= GridStartIndex[1] &&
              j <= GridEndIndex[1] && k >= GridStartIndex[2] && k <= GridEndIndex[2]) {
            cindex =
                (i - GridStartIndex[0]) +
                ActiveDims[0] * ((j - GridStartIndex[1]) + (k - GridStartIndex[2]) * ActiveDims[1]);
            if (density_field != NULL)
              density = enzo::max(density_field[cindex], 1e-6);
            if (HII_field != NULL)
              HII_Fraction = HII_field[cindex];
            if (HeII_field != NULL)
              HeII_Fraction = HeII_field[cindex];
            if (HeIII_field != NULL)
              HeIII_Fraction = HeIII_field[cindex];
            if (Temperature_field != NULL)
              temperature = temp1 = Temperature_field[cindex];
          }

          H2I_Fraction = PhotonTestInitialFractionH2I;
          sigma = sigma1 = 0;
          colour = 1.0e-10;
          for (dim = 0; dim < MAX_DIMENSION; dim++)
            Velocity[dim] = 0;

          for (sphere = 0; sphere < NumberOfSpheres; sphere++) {
            /* Find distance from center. */

            r = sqrt(pow(fabs(x - SpherePosition[sphere][0]), 2) +
                     pow(fabs(y - SpherePosition[sphere][1]), 2) +
                     pow(fabs(z - SpherePosition[sphere][2]), 2));
            r = enzo::max(r, 0.1 * CellWidth[0][0]);

            outer_radius = (SphereSmoothSurface[sphere] == TRUE)
                               ? SphereSmoothRadius[sphere] * SphereRadius[sphere]
                               : SphereRadius[sphere];
            if (r < outer_radius) {
              /* Compute Cartesian coordinates for rotational properties */

              FLOAT xpos, ypos, zpos;

              xpos = x - SpherePosition[sphere][0] - (dim == 1 ? 0.5 * CellWidth[0][0] : 0.0);
              ypos = y - SpherePosition[sphere][1] - (dim == 2 ? 0.5 * CellWidth[1][0] : 0.0);
              zpos = z - SpherePosition[sphere][2] - (dim == 3 ? 0.5 * CellWidth[2][0] : 0.0);

              // Find out which shell the cell is in
              a = ph_Ang(SphereAng1[sphere], SphereAng2[sphere], SphereRadius[sphere], r);

              /* Start with solid body rotation and then add in a
	       velocity of a fraction of sound speed in a random
	       direction to create turbulence */

              if (SphereRotationalPeriod[sphere] > 0) {
                Velocity[0] =
                    -2 * pi * (ypos * cos(a) + zpos * sin(a)) / SphereRotationalPeriod[sphere];
                Velocity[1] = 2 * pi * (xpos * cos(a)) / SphereRotationalPeriod[sphere];
                Velocity[2] = 2 * pi * (xpos * sin(a)) / SphereRotationalPeriod[sphere];
              }
              Velocity[0] +=
                  SphereTurbulence[sphere] *
                  ph_Maxwellian(VelocitySound[sphere], LengthUnits / TimeUnits, mu, Gamma);
              Velocity[1] +=
                  SphereTurbulence[sphere] *
                  ph_Maxwellian(VelocitySound[sphere], LengthUnits / TimeUnits, mu, Gamma);
              if (dim == 0 || dim == 3)
                Velocity[2] +=
                    SphereTurbulence[sphere] *
                    ph_Maxwellian(VelocitySound[sphere], LengthUnits / TimeUnits, mu, Gamma);
              m = 0;

              /* 1) Uniform */

              if (SphereType[sphere] == 1)
                dens1 = SphereDensity[sphere];

              /* 2) r^-2 power law */

              if (SphereType[sphere] == 2)
                dens1 = SphereDensity[sphere] * pow(r / SphereRadius[sphere], -2);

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
                dens1 =
                    SphereDensity[sphere] * enzo::exp(-0.5 * pow(r / SphereCoreRadius[sphere], 2));
              }

              /* 5) r^-2 power law with core radius */

              if (SphereType[sphere] == 5) {
                if (r < SphereCoreRadius[sphere]) {
                  dens1 = SphereDensity[sphere] *
                          pow(SphereCoreRadius[sphere] / SphereRadius[sphere], -2);
                  //dens1 = dens1*(1.1 + 0.1*cos(2*theta));
                } else {
                  dens1 = SphereDensity[sphere] * pow(r / SphereRadius[sphere], -2);
                  //dens1 = dens1*(1.1 + 0.1*cos(2*theta));
                }
              }

              /* 6) Free expansion blastwave (see FreeExpansionInitialize) */

              if (SphereType[sphere] == 6) {
                const Real DensitySlope = 9.0;
                double M_ej, E_ej, v_max, BlastTime, v_core, normalization, speed;

                M_ej = SphereDensity[sphere] * (4.0 * pi / 3.0) *
                       enzo::pow(SphereRadius[sphere] * LengthUnits, 3.0) * DensityUnits;
                E_ej = M_ej * kboltz * SphereTemperature[sphere] / (mh * mu);

                // Temperature parameter is a proxy for total energy
                // (convert to velocity)
                v_max = 0.333333 * sqrt(2.0 * SphereTemperature[sphere] / TemperatureUnits /
                                        ((Gamma - 1.0) * mu));
                BlastTime = SphereRadius[sphere] / v_max;
                v_core =
                    sqrt((10.0 * E_ej * (DensitySlope - 5)) / (3.0 * M_ej * (DensitySlope - 3)));
                normalization = (10.0 * (DensitySlope - 5) * E_ej) / (4.0 * pi * DensitySlope) /
                                enzo::pow(v_core, 5.0);
                enzo::print("v_max = {:g}\n", v_max * VelocityUnits * 1e-5);

                v_core /= VelocityUnits;
                speed = r / BlastTime;
                if (speed <= v_core)
                  dens1 = normalization / enzo::pow(BlastTime * TimeUnits, 3.0) / DensityUnits;
                else
                  dens1 = normalization / enzo::pow(BlastTime * TimeUnits, 3.0) /
                          enzo::pow(speed / v_core, DensitySlope) / DensityUnits;
                dens1 = enzo::max(dens1, SphereDensity[sphere]);
                Velocity[0] = speed * xpos / r;
                Velocity[1] = speed * ypos / r;
                Velocity[2] = speed * zpos / r;
                temp1 = 10.0;

              }  // ENDIF SphereType 6

              /* 7) Uniform density in hydrostatic equilbrium */

              if (SphereType[sphere] == 7) {
                dens1 = SphereDensity[sphere];
                temp1 = HydrostaticTemperature[sphere] * pow(r / SphereRadius[sphere], 2.0);
                temp1 = enzo::max(temp1, 1.0);
              }  // ENDIF type 7

              /* 10) disk (ok, it's not a sphere, so shoot me) */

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

                  /* Compute density (Kruit & Searle 1982). */

                  if (dim == 0)
                    dens1 = SphereDensity[sphere] * enzo::exp(-drad / ScaleHeightR) /
                            pow(cosh(zheight / enzo::max(ScaleHeightz, CellWidth[0][0])), 2);

                  if (dens1 < density)
                    break;

                  /* Compute velocity magnitude (divided by drad). 
		   This assumes PointSourceGravityPosition and Sphere center 
		   are the same.  This should be fixed to use the disk mass
		   as well, but that's a bit tricky. */

                  //		float vel = sqrt(PointSourceGravityConstant/drad)/drad;

                  Real accel = 0;
                  if (PointSourceGravity == 1)
                    accel = PointSourceGravityConstant /
                            (pow(drad, 3) + pow(PointSourceGravityCoreRadius, 3));
                  if (PointSourceGravity == 2) {
                    x1 = drad / PointSourceGravityCoreRadius;
                    accel =
                        PointSourceGravityConstant * (log(1 + x1) - x1 / (1 + x1)) / pow(drad, 3);
                  }

                  Real vel = sqrt(accel);

                  /* Compute velocty: L x r_perp. */

                  if (dim == 0 || dim == 1)
                    Velocity[0] = vel * (SphereVelocity[sphere][1] * zpos1 -
                                         SphereVelocity[sphere][2] * ypos1);
                  if (dim == 0 || dim == 2)
                    Velocity[1] = vel * (SphereVelocity[sphere][2] * xpos1 +
                                         SphereVelocity[sphere][0] * zpos1);
                  if (dim == 0 || dim == 3)
                    Velocity[2] = vel * (SphereVelocity[sphere][0] * ypos1 -
                                         SphereVelocity[sphere][1] * xpos1);

                }  // end: loop over dims

              }  // end: disk

              /* If the density is larger than the background (or the previous
	       sphere), then set the velocity. */

              if (dens1 > density) {
                density = dens1;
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
                if (SphereType[sphere] != 6 && SphereType[sphere] != 10 &&
                    SphereRotationalPeriod[sphere] <= 0)
                  for (dim = 0; dim < GridRank; dim++)
                    Velocity[dim] = SphereVelocity[sphere][dim];
                if (sphere == 0)
                  colour = dens1; /* only mark first sphere */
                HII_Fraction = SphereHII[sphere];
                HeII_Fraction = SphereHeII[sphere];
                HeIII_Fraction = SphereHeIII[sphere];
                H2I_Fraction = SphereH2I[sphere];
              }

            }  // end: if (r < SphereRadius)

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

          // Step 5: Write floored density, conserved species, velocity, energy, and particles.

          BaryonField[0][n] = enzo::max(density * BaryonMeanDensity, tiny_number);

          /* If doing multi-species (HI, etc.), set these. */

          if (MultiSpecies > 0) {
            BaryonField[HIINum][n] =
                HII_Fraction * CoolData.HydrogenFractionByMass * BaryonField[0][n];
            BaryonField[HeIINum][n] =
                HeII_Fraction * BaryonField[0][n] * 4.0 * (1.0 - CoolData.HydrogenFractionByMass);
            BaryonField[HeIIINum][n] =
                HeIII_Fraction * BaryonField[0][n] * 4.0 * (1.0 - CoolData.HydrogenFractionByMass);
            BaryonField[HeINum][n] = (1.0 - CoolData.HydrogenFractionByMass) * BaryonField[0][n] -
                                     BaryonField[HeIINum][n] - BaryonField[HeIIINum][n];
          }
          if (MultiSpecies > 1) {
            BaryonField[HMNum][n] =
                PhotonTestInitialFractionHM * BaryonField[HIINum][n] * pow(temperature, Real(0.88));
            BaryonField[H2IINum][n] = PhotonTestInitialFractionH2II * 2.0 * BaryonField[HIINum][n] *
                                      pow(temperature, Real(1.8));
            if (ComovingCoordinates)
              BaryonField[H2INum][n] =
                  H2I_Fraction * BaryonField[0][n] * CoolData.HydrogenFractionByMass *
                  pow(301.0, 5.1) * pow(OmegaMatterNow, Real(1.5)) /
                  (OmegaMatterNow * BaryonMeanDensity) / HubbleConstantNow * 2.0;
            else
              BaryonField[H2INum][n] = H2I_Fraction * BaryonField[0][n] *
                                       CoolData.HydrogenFractionByMass * pow(301.0, 5.1) /
                                       (2.0 * BaryonMeanDensity);
            BaryonField[kdissH2INum][n] = 0.0;
            BaryonField[kphHMNum][n] = 0.0;
            BaryonField[kdissH2IINum][n] = 0.0;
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

          /* If there is a colour field, set it. */

          if (SphereUseColour)
            BaryonField[ColourNum][n] = colour;

          /* Set Velocities. */

          for (dim = 0; dim < GridRank; dim++)
            BaryonField[ivel + dim][n] = Velocity[dim] + UniformVelocity[dim];

          /* Set energy (thermal and then total if necessary). */

          if (MultiSpecies) {
            mu_data = 0.25 * (BaryonField[HeINum][n] + BaryonField[HeIINum][n] +
                              BaryonField[HeIIINum][n]) +
                      BaryonField[HINum][n] + BaryonField[HIINum][n] + BaryonField[DeNum][n];
            if (MultiSpecies > 1)
              mu_data +=
                  BaryonField[HMNum][n] + 0.5 * (BaryonField[H2INum][n] + BaryonField[H2IINum][n]);
            mu_data = BaryonField[0][n] / mu_data;
          } else
            mu_data = mu;

          BaryonField[1][n] = temperature / TemperatureUnits / ((Gamma - 1.0) * mu_data);

          if (DualEnergyFormalism)
            BaryonField[2][n] = BaryonField[1][n];

          if (HydroMethod != Zeus_Hydro)
            for (dim = 0; dim < GridRank; dim++)
              BaryonField[1][n] += 0.5 * pow(BaryonField[ivel + dim][n], 2);

          /* Set particles if being used (generate a number of particle
	   proportional to density). */

          if (SphereUseParticles)
            if (i >= GridStartIndex[0] && i <= GridEndIndex[0] && j >= GridStartIndex[1] &&
                j <= GridEndIndex[1] && k >= GridStartIndex[2] && k <= GridEndIndex[2]) {
              ParticleCount += density / pow(Real(RefineBy), GridRank * level);
              while (ParticleCount > 1) {
                if (SetupLoopCount > 0) {
                  ParticleMass[npart] = ParticleMeanDensity * pow(Real(RefineBy), GridRank * level);
                  ParticleNumber[npart] = PhotonTestParticleCount++;
                  ParticleType[npart] = PARTICLE_TYPE_DARK_MATTER;

                  /* Set random position within cell. */

                  ParticlePosition[0][npart] =
                      x + CellWidth[0][0] * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
                  ParticlePosition[1][npart] =
                      y + CellWidth[1][0] * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
                  ParticlePosition[2][npart] =
                      z + CellWidth[2][0] * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);

                  /* Set bulk velocity. */

                  for (dim = 0; dim < GridRank; dim++)
                    ParticleVelocity[dim][npart] = Velocity[dim] + UniformVelocity[dim];

                  /* Add random velocity; */

                  if (sigma != 0)
                    for (dim = 0; dim < GridRank; dim++)
                      ParticleVelocity[dim][npart] += ph_gasdev() * sigma / VelocityUnits;
                }
                npart++;
                ParticleCount -= 1.0;
              }
            }  // end: if statement

        }  // end loop over grid

  }  // end loop SetupLoopCount

  /* If needed, set a radiation field in the cell where the
     sources resides to flag the cells by optical depth */

  FLOAT pos[3];
  int ci[3];
  RadiationSourceEntry *Source = GlobalRadiationSources->NextSource;

  if (RefineByOpticalDepth) {
    while (Source != NULL) {
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        pos[dim] = Source->Position[dim];
        ci[dim] = int((pos[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
      }

      enzo::print("PhotonTest[{}]: Left edge = {:f} {:f} {:f}\n", level, GridLeftEdge[0],
                  GridLeftEdge[1], GridLeftEdge[2]);
      enzo::print("PhotonTest[{}]: source ({:f} {:f} {:f}) in {} {} {}\n", level, pos[0], pos[1],
                  pos[2], ci[0], ci[1], ci[2]);

      if (pos[0] >= GridLeftEdge[0] && pos[0] <= GridRightEdge[0] && pos[1] >= GridLeftEdge[1] &&
          pos[1] <= GridRightEdge[1] && pos[2] >= GridLeftEdge[2] && pos[2] <= GridRightEdge[2]) {
        index = GRIDINDEX(ci[0], ci[1], ci[2]);
        BaryonField[kphHINum][index] = 1;

        enzo::print("PhotonTest[{}]: set kphHI in {} {} {} ({})\n", level, ci[0], ci[1], ci[2],
                    index);

      } /* ENDIF inside grid */

      Source = Source->NextSource;

    } /* ENDWHILE sources */

  } /* ENDIF RefineByOpticalDepth */

  if (SphereUseParticles && debug)
    enzo::print("PhotonTestInitialize: DM NumberOfParticles = {}\n", NumberOfParticles);

  return SUCCESS;
}

/************************************************************************/
// Cached spare deviate state for the Box-Muller polar pair in ph_gasdev().
static int ph_gasdev_iset = 0;
static Real ph_gasdev_gset;

// Return a Gaussian random deviate with zero mean and unit variance using the Numerical
// Recipes polar Box-Muller transform. Uses file-scope static spare state (ph_gasdev_iset,
// ph_gasdev_gset) and rand(), so it is not re-entrant or thread-safe.
Real ph_gasdev() {
  Real v1 = 0.0, v2 = 0.0, r = 0, fac, ph_gasdev_ret;
  if (ph_gasdev_iset == 0) {
    while (r >= 1 || r == 0) {
      v1 = 2.0 * Real(rand()) / (Real(RAND_MAX)) - 1.0;
      v2 = 2.0 * Real(rand()) / (Real(RAND_MAX)) - 1.0;
      r = v1 * v1 + v2 * v2;
    }
    fac = sqrt(-2.0 * log(r) / r);
    ph_gasdev_gset = v1 * fac;
    ph_gasdev_ret = v2 * fac;
    ph_gasdev_iset = 1;
  } else {
    ph_gasdev_ret = ph_gasdev_gset;
    ph_gasdev_iset = 0;
  }
  return ph_gasdev_ret;
}

/************************************************************************/

double ph_BE(double r) {
  double factor;
  factor = 4.8089e-04 * pow(r, 5) - 1.0173e-02 * pow(r, 4) + 7.7899e-02 * pow(r, 3) -
           2.3299e-01 * pow(r, 2) + 1.4721e-02 * r + 1.0008e+00;
  return factor;
}

/************************************************************************/

double ph_q(double r) {
  double factor;
  factor = 0.0015970 * pow(r, 5) - 0.0229113 * pow(r, 4) + 0.0386709 * pow(r, 3) +
           0.7350457 * pow(r, 2) - 0.5490283 * r + 0.0872061;
  return factor;
}

/************************************************************************/

double ph_Ang(double a1, double a2, double R, double r) {
  return ((a2 - a1) / R) * r + a1;
}

/************************************************************************/

// Draw a 1D Maxwellian velocity component (returned in code units) via Box-Muller sampling
// from code sound speed c_tilda, velocity scale vel_unit (cm s^-1), mean molecular weight
// mu, and adiabatic index gamma. Uses rand(), so it is not thread-safe.
double ph_Maxwellian(double c_tilda, double vel_unit, double mu, double gamma) {
  // Compute temperature in cgs units
  double c = c_tilda * vel_unit;
  double T = (pow(c, 2) * mu * mh) / (kboltz * gamma);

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
#undef NFW_POINTS
