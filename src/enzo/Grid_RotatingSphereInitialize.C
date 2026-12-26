/***********************************************************************
/
/   GRID CLASS (INITIALIZE THE GRID FOR ROTATING SPHERE TEST)
/
/   written by: Greg Meece
/   date:          April 2014
/   modified1:   
/
/   PURPOSE: Sets up the grid for the RotatingSphereTestProblem. For details,
/            see Meece 2014 in ApJ. If you are using turbulence, your run directory
/            must include the file 'turbulence.in', which can be generated using the
/            file 'turbulence_generatory.py', which should be in 
/            run/Hydro/Hydro-3D/RotatingSphere
/
/            Note that setting up with turbulence can take a minute or so. If you are
/            trying to initialize with a large number of grids, the initialization might
/            take longer than you would like. There are ways around this (such as making a
/            singleton class to hold the turbulence) which would be faster but a little more
/            complex. Email me (meecegre@msu.edu) if you have questions.
/
/   RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

// Function prototypes
Real get_gas_density(Real r, Real core_radius, Real core_density, Real core_exponent,
                     Real outer_exponent, Real redshift);
Real get_drhodr(Real r, Real core_radius, Real core_density, Real core_exponent,
                Real outer_exponent, Real redshift);
Real get_gas_temperature(Real r, Real core_radius, Real core_density, Real core_exponent,
                         Real outer_exponent, Real redshift, Real exterior_temperature);
Real get_critical_density(Real redshift);

Real integrate_temperature(Real r1, Real r2, Real T1, Real dr, Real core_radius, Real core_density,
                           Real core_exponent, Real outer_exponent, Real redshift,
                           Real exterior_temperature);

Real rk4(Real (*dydt)(Real r, Real T, Real core_radius, Real core_density, Real core_exponent,
                      Real outer_exponent, Real redshift, Real exterior_temperature),
         Real y, Real t, Real dt, Real core_radius, Real core_density, Real core_exponent,
         Real outer_exponent, Real redshift, Real exterior_temperature);

Real dTdr(Real r, Real T, Real core_radius, Real core_density, Real core_exponent,
          Real outer_exponent, Real redshift, Real exterior_temperature);

Real get_grav_accel(Real r);

Real *integrate_mass_energy(Real r_final, Real core_radius, Real core_density, Real core_exponent,
                            Real outer_exponent, Real redshift);

void mass_energy_rk4(Real r,
                     Real *(*derivs)(Real r, Real *mass_energy, Real core_radius, Real core_density,
                                     Real core_exponent, Real outer_exponent, Real redshift),
                     Real *mass_energy, Real core_radius, Real core_density, Real core_exponent,
                     Real outer_exponent, Real redshift, Real dr);

Real *mass_energy_derivs(Real r, Real *mass_energy, Real core_radius, Real core_density,
                         Real core_exponent, Real outer_exponent, Real redshift);

// Physical Constants
const Real VIRIAL_COEFFICIENT = 200.0;  // Use r_200
const Real AMU_CGS = 1.6605402e-24;

// Cosmological parameters, used for computing the critical density
// and setting up the NFW halo. The setup should not be very sensitive
// to changes in these parameters.
const Real HUBBLE_CONSTANT_NOW = 70.0;  // km/s/Mpc
const Real OMEGA_MATTER = 0.3;
const Real OMEGA_LAMBDA = 0.7;

// Simulation constants
// Shouldn't need to change these unless the setup isn't working right.
const int N_RADIAL_BINS = 2048;
const int N_SAMPLES_PER_BIN = 10;
const Real MIN_BIN_RADIUS = 1.0e-1;           // Code units
const Real MAX_BIN_RADIUS = 2.0e3;            // Code units
const Real RS_INTEGRATION_INTERVAL = 1.0e-2;  // Code units

// Purpose:
//   Initialize a rotating, hydrostatic gas sphere embedded in a static
//   NFW dark-matter halo (Meece 2014, ApJ), with optional 3D turbulent
//   velocity perturbations read from 'turbulence.in'.
//
// Physics, Discretization & Units:
//   - GravitationalConstant is set to 4*pi*G*rho_u*t_u^2 in code units.
//   - NFW halo parameters use virial overdensity VIRIAL_COEFFICIENT = 200
//     relative to get_critical_density(z) (H0 = 70 km/s/Mpc, Omega_m = 0.3,
//     Omega_Lambda = 0.7). PointSourceGravityConstant and
//     PointSourceGravityCoreRadius are stored in code units for the radial
//     ODE integrators and converted to CGS (expected by
//     Grid_ComputeAccelerationFieldExternal) only inside the
//     RotatingSphereUseTurbulence branch.
//   - Radial profiles are tabulated on N_RADIAL_BINS = 2048 log-spaced bins
//     over [MIN_BIN_RADIUS, MAX_BIN_RADIUS] code units using
//     N_SAMPLES_PER_BIN = 10 samples per bin. Density uses a broken power
//     law floored at critical density; temperature integrates hydrostatic
//     equilibrium inward by RK4 inside core_radius, follows an adiabat to
//     r_sphere, and stays constant outside.
//   - Angular velocity is normalized from Peebles spin parameter lambda via
//     enclosed mass/binding-energy RK4 integration and cumulative mass
//     exponent RotatingSphereAngularMomentumExponent.
//   - MultiSpecies chemistry initializes species across the entire box
//     with HI/HeI set by conservation and electron density scaled by
//     m_p / m_e. TotalEnergy adds 0.5*v^2 for HydroMethod != Zeus_Hydro.
//
// Algorithm Steps:
//   Step 1: Broadcast optional turbulence.in, guard owning rank, and get
//           field indices and code units.
//   Step 2: Set 4*pi*G and NFW PointSourceGravity parameters (code units).
//   Step 3: Build log-spaced radial tables for density, temperature, and
//           angular velocity.
//   Step 4: Parse and RMS-normalize turbulence.in to nfw_cs, then convert
//           PointSourceGravity parameters to CGS.
//   Step 5: Populate all cells with radial profiles, clamped turbulence,
//           energies, metals, and MultiSpecies, then free turbulence arrays.
//
// MPI / OpenMP / GPU & Preconditions:
//   Step 1's enzo::read_text_file_rank0_bcast is collective across all MPI
//   ranks and must precede the ProcessorNumber != MyProcessorNumber return.
//   All remaining work is host-serial on the owning rank.
int grid::RotatingSphereInitializeGrid(
    Real RotatingSphereNFWMass, Real RotatingSphereNFWConcentration, Real RotatingSphereCoreRadius,
    Real RotatingSphereCentralDensity, Real RotatingSphereCoreDensityExponent,
    Real RotatingSphereOuterDensityExponent, Real RotatingSphereExternalTemperature,
    Real RotatingSphereSpinParameter, Real RotatingSphereAngularMomentumExponent,
    int RotatingSphereUseTurbulence, Real RotatingSphereTurbulenceRMS,
    Real RotatingSphereRedshift) {
  // Step 1: Collectively load optional turbulence.in before returning on
  // non-owning ranks, then resolve field indices and code units.
  std::string turbulence_text;
  if (RotatingSphereUseTurbulence) {
    if (!enzo::read_text_file_rank0_bcast("turbulence.in", turbulence_text)) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print("Could not open file 'turbulence.in', which is needed for turbulence.\n");
        enzo::print("If it is not here, try running the file 'turbulence_generator.py'.\n");
      }
      ENZO_FAIL("Could not open file 'turbulence.in'.\n");
    }
  }

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (debug) {
    enzo::print("Entering RotatingSphereInitializeGrid\n");
    fflush(stdout);
  }

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum, MetalNum;

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  if (MultiSpecies) {
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }
  }

  if ((MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields)) == -1)
    MetalNum = 0;

  // Get the units
  Real DensityUnits, LengthUnits, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  double MassUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  enzo::print("Getting ready to set up the sphere.\n");

  // Step 2: Set 4*pi*G in code units and initialize NFW PointSourceGravity
  // parameters in code units (for the radial ODE integrators below).
  GravitationalConstant = 4.0 * pi * GravConst * DensityUnits * pow(TimeUnits, 2.0);

  // Set up the NFW halo.
  Real g_code, nfw_mvir_code, critical_density_code, c, nfw_scale_density, nfw_scale_radius;
  Real nfw_v_circular, nfw_cs;

  g_code = GravConst * DensityUnits * pow(TimeUnits, 2.0);

  nfw_mvir_code = RotatingSphereNFWMass * SolarMass / MassUnits;
  critical_density_code = get_critical_density(RotatingSphereRedshift);

  c = RotatingSphereNFWConcentration;

  nfw_scale_density = (VIRIAL_COEFFICIENT / 3.0) * critical_density_code * pow(c, 3.0) /
                      (log(1.0 + c) - c / (1.0 + c));
  nfw_scale_radius =
      nfw_mvir_code / (4.0 * pi * nfw_scale_density * (log(1.0 + c) - (c / (1.0 + c))));
  nfw_scale_radius = pow(nfw_scale_radius, 1.0 / 3.0);

  // These are in code units. At the end of initialization,
  // they get changed to cgs units, since that is what is used in
  // Grid_ComputeAccelerationFieldExternal.
  PointSourceGravity = 2;
  PointSourceGravityConstant =
      4.0 * pi * nfw_scale_density * pow(nfw_scale_radius, 3.0) * (log(2.0) - 0.5);
  PointSourceGravityCoreRadius = nfw_scale_radius;

  nfw_v_circular = sqrt(g_code * nfw_mvir_code / (nfw_scale_radius * c));
  nfw_cs = nfw_v_circular * sqrt(Gamma / 2.0);

  enzo::print("Finished setting up the NFW halo.\n");

  // Step 3: Build N_RADIAL_BINS log-spaced radial lookup tables (code units)
  // for density, HSE/adiabatic temperature, and rotational angular velocity.

  Real bin_left_edge[N_RADIAL_BINS];
  Real bin_right_edge[N_RADIAL_BINS];
  Real bin_center[N_RADIAL_BINS];
  Real bin_density[N_RADIAL_BINS];
  Real bin_temperature[N_RADIAL_BINS];
  Real bin_angular_velocity[N_RADIAL_BINS];

  // Set up the radial bins.
  Real log_r_min = log10(MIN_BIN_RADIUS);
  Real log_r_max = log10(MAX_BIN_RADIUS);

  Real bin_step = (log_r_max - log_r_min) / (Real)(N_RADIAL_BINS);
  Real this_bin_log_radius = log_r_min;

  for (int i = 0; i < N_RADIAL_BINS; i++) {
    bin_left_edge[i] = pow(10.0, this_bin_log_radius);
    bin_right_edge[i] = pow(10.0, this_bin_log_radius + bin_step);
    bin_center[i] =
        0.5 * (pow(10.0, this_bin_log_radius) + pow(10.0, this_bin_log_radius + bin_step));
    this_bin_log_radius += bin_step;
  }

  enzo::print("Done setting up radial bins.\n");

  // Set the density.
  for (int i = 0; i < N_RADIAL_BINS; i++) {
    Real dens_sum = 0.0;
    Real rad;

    for (int s = 0; s < N_SAMPLES_PER_BIN; s++) {
      rad = bin_left_edge[i] +
            (bin_right_edge[i] - bin_left_edge[i]) * (Real)s / ((Real)N_SAMPLES_PER_BIN);
      dens_sum += get_gas_density(rad, RotatingSphereCoreRadius, RotatingSphereCentralDensity,
                                  RotatingSphereCoreDensityExponent,
                                  RotatingSphereOuterDensityExponent, RotatingSphereRedshift);
    }

    bin_density[i] = dens_sum / (Real)N_SAMPLES_PER_BIN;
  }

  enzo::print("Done setting up the density.\n");

  // Set the temperature
  for (int i = 0; i < N_RADIAL_BINS; i++) {
    Real temp_sum = 0.0;
    Real rad;

    for (int s = 0; s < N_SAMPLES_PER_BIN; s++) {
      rad = bin_left_edge[i] +
            (bin_right_edge[i] - bin_left_edge[i]) * (Real)s / ((Real)N_SAMPLES_PER_BIN);
      temp_sum +=
          get_gas_temperature(rad, RotatingSphereCoreRadius, RotatingSphereCentralDensity,
                              RotatingSphereCoreDensityExponent, RotatingSphereOuterDensityExponent,
                              RotatingSphereRedshift, RotatingSphereExternalTemperature);
    }
    bin_temperature[i] = temp_sum / (Real)N_SAMPLES_PER_BIN;
  }

  enzo::print("Done setting up the temperature.\n");

  // Set up the rotation.
  Real *mass_energy;
  Real r_sphere = RotatingSphereCoreRadius *
                  pow(RotatingSphereCentralDensity / get_critical_density(RotatingSphereRedshift),
                      1.0 / RotatingSphereOuterDensityExponent);

  mass_energy =
      integrate_mass_energy(r_sphere, RotatingSphereCoreRadius, RotatingSphereCentralDensity,
                            RotatingSphereCoreDensityExponent, RotatingSphereOuterDensityExponent,
                            RotatingSphereRedshift);

  Real total_angular_momentum = RotatingSphereSpinParameter * g_code *
                                pow(mass_energy[0], 5.0 / 2.0) / pow(fabs(mass_energy[2]), 0.5);
  Real total_gas_mass = mass_energy[0];

  for (int i = 0; i < N_RADIAL_BINS; i++) {
    if (bin_center[i] < r_sphere) {
      mass_energy =
          integrate_mass_energy(bin_center[i], RotatingSphereCoreRadius,
                                RotatingSphereCentralDensity, RotatingSphereCoreDensityExponent,
                                RotatingSphereOuterDensityExponent, RotatingSphereRedshift);
      bin_angular_velocity[i] =
          total_angular_momentum *
          ((RotatingSphereAngularMomentumExponent + 1.0) / total_gas_mass) *
          pow(mass_energy[0] / total_gas_mass, RotatingSphereAngularMomentumExponent) *
          pow(bin_center[i], -2.0) * (3.0 / 2.0);
    } else {
      bin_angular_velocity[i] = 0.0;
    }
  }

  enzo::print("Done setting up rotation.\n");

  // Step 4: Parse turbulence.in, RMS-normalize to nfw_cs, and convert
  // PointSourceGravity parameters to CGS when turbulence is enabled.
  int pert_size_x = 0;
  int pert_size_y = 0;
  int pert_size_z = 0;

  Real ***turbulence_field_vx = NULL;
  Real ***turbulence_field_vy = NULL;
  Real ***turbulence_field_vz = NULL;

  if (RotatingSphereUseTurbulence) {
    enzo::MemoryLineReader reader(turbulence_text);

    // Read in comments and the first two lines (the dimension and the grid size)
    int lines_read = 0;
    int pert_dim = 0;
    char line[MAX_LINE_LENGTH];

    while (lines_read < 2 && reader.getline(line, sizeof(line))) {
      if (line[0] != '#') {
        if (lines_read == 0) {
          enzo::scan_values(line, pert_dim);
          lines_read++;
        } else {
          enzo::scan_values(line, pert_size_x, pert_size_y, pert_size_z);
          lines_read++;
        }
      }
    }

    enzo::print("Reading in a {} dim perturbation grid of size {} x {} x {}\n", pert_dim,
                pert_size_x, pert_size_y, pert_size_z);

    // Create an array to hold the turbulence
    turbulence_field_vx = new Real **[pert_size_z];
    turbulence_field_vy = new Real **[pert_size_z];
    turbulence_field_vz = new Real **[pert_size_z];

    for (int j = 0; j < pert_size_z; j++) {
      turbulence_field_vx[j] = new Real *[pert_size_y];
      turbulence_field_vy[j] = new Real *[pert_size_y];
      turbulence_field_vz[j] = new Real *[pert_size_y];

      for (int i = 0; i < pert_size_y; i++) {
        turbulence_field_vx[j][i] = new Real[pert_size_x];
        turbulence_field_vy[j][i] = new Real[pert_size_x];
        turbulence_field_vz[j][i] = new Real[pert_size_x];
      }
    }

    for (int k = 0; k < pert_size_z; k++)
      for (int j = 0; j < pert_size_y; j++)
        for (int i = 0; i < pert_size_x; i++) {
          turbulence_field_vx[k][j][i] = 0.0;
          turbulence_field_vy[k][j][i] = 0.0;
          turbulence_field_vz[k][j][i] = 0.0;
        }

    // Read in the turbulence.
    while (reader.getline(line, sizeof(line))) {
      if (line[0] == '#' || line[0] == '\n' || line[0] == '\r' || line[0] == '\0') {
        continue;
      }
      int x = 0, y = 0, z = 0;
      Real vx = 0.0, vy = 0.0, vz = 0.0;

      enzo::scan_values(line, x, y, z, vx, vy, vz);

      turbulence_field_vx[z][y][x] = vx;
      turbulence_field_vy[z][y][x] = vy;
      turbulence_field_vz[z][y][x] = vz;
    }

    enzo::print("Done reading in turbulence.\n");

    // Normalize the turbulent field so that the RMS velocity
    // is some fraction of the halo sound speed.
    Real ssum = 0.0;

    for (int k = 0; k < pert_size_z; k++)
      for (int j = 0; j < pert_size_y; j++)
        for (int i = 0; i < pert_size_x; i++) {
          ssum += pow(turbulence_field_vx[k][j][i], 2.0) + pow(turbulence_field_vy[k][j][i], 2.0) +
                  pow(turbulence_field_vz[k][j][i], 2.0);
        }
    ssum /= (Real)(pert_size_z * pert_size_y * pert_size_x);
    ssum = sqrt(ssum);

    for (int k = 0; k < pert_size_z; k++)
      for (int j = 0; j < pert_size_y; j++)
        for (int i = 0; i < pert_size_x; i++) {
          turbulence_field_vx[k][j][i] *= (RotatingSphereTurbulenceRMS * nfw_cs / ssum);
          turbulence_field_vy[k][j][i] *= (RotatingSphereTurbulenceRMS * nfw_cs / ssum);
          turbulence_field_vz[k][j][i] *= (RotatingSphereTurbulenceRMS * nfw_cs / ssum);
        }

    // Convert the NFW variables to cgs units. This is confusing,
    // but the acceleration code in Grid_ComputeAccelerationFieldExternal
    // takes these as cgs rather than code.
    PointSourceGravityConstant *= MassUnits;
    PointSourceGravityCoreRadius *= LengthUnits;

    // PointSourceGravity fields set earlier; continue grid setup.

    enzo::print("Finished reading in turbulence.\n");
  }  // End if RotatingSphereUseTurbulence

  // Step 5: Map radial profiles, clamped turbulence, energies, metals, and
  // MultiSpecies onto all grid cells, then free temporary turbulence buffers.
  enzo::print("Setting grid values. This might take a minute.\n");

  int cell_index, bin_index;
  Real x, y, z;
  Real radius, radius_in_plane;

  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        cell_index = k * (GridDimension[1] * GridDimension[0]) + j * GridDimension[0] + i;

        // x, y, z, radius in code units
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

        radius = sqrt(x * x + y * y + z * z);
        radius_in_plane = sqrt(x * x + y * y);

        Real sin_theta, cos_theta, sin_phi;

        if (radius_in_plane > tiny_number) {
          sin_theta = x / radius_in_plane;
          cos_theta = y / radius_in_plane;
        } else {
          sin_theta = 0.0;
          cos_theta = 0.0;
        }
        sin_phi = (radius > tiny_number) ? (radius_in_plane / radius) : 0.0;

        // Figure out which radial bin contains this cell
        bin_index = 0;

        for (int n = 1; n < N_RADIAL_BINS; n++) {
          if (bin_left_edge[n - 1] <= radius && radius < bin_left_edge[n])
            bin_index = n;
        }

        // Set the density
        BaryonField[DensNum][cell_index] = bin_density[bin_index];

        // Set the temperature
        BaryonField[TENum][cell_index] =
            bin_temperature[bin_index] / (TemperatureUnits * (Gamma - 1.0) * Mu);

        if (DualEnergyFormalism)
          BaryonField[GENum][cell_index] =
              bin_temperature[bin_index] / (TemperatureUnits * (Gamma - 1.0) * Mu);

        // Set the velocity
        BaryonField[Vel1Num][cell_index] =
            (bin_angular_velocity[bin_index] * bin_center[bin_index]) * cos_theta * sin_phi;
        BaryonField[Vel2Num][cell_index] =
            -(bin_angular_velocity[bin_index] * bin_center[bin_index]) * sin_theta * sin_phi;
        BaryonField[Vel3Num][cell_index] = 0.0;

        // Add turbulence
        if (RotatingSphereUseTurbulence) {
          int pert_index[3];

          pert_index[0] = floor((Real)pert_size_x * (x - DomainLeftEdge[0]) /
                                (DomainRightEdge[0] - DomainLeftEdge[0]));
          pert_index[1] = floor((Real)pert_size_y * (y - DomainLeftEdge[1]) /
                                (DomainRightEdge[1] - DomainLeftEdge[1]));
          pert_index[2] = floor((Real)pert_size_z * (z - DomainLeftEdge[2]) /
                                (DomainRightEdge[2] - DomainLeftEdge[2]));

          //printf("x, y, z: %e %e %e\n", x, y, z);
          //printf("size x, size y, size z: %" ISYM " %" ISYM " %" ISYM "\n", pert_size_x, pert_size_y, pert_size_z);

          if (pert_index[0] < 0)
            pert_index[0] = 0;
          if (pert_index[1] < 0)
            pert_index[1] = 0;
          if (pert_index[2] < 0)
            pert_index[2] = 0;

          if (pert_index[0] > pert_size_x - 1)
            pert_index[0] = pert_size_x - 1;
          if (pert_index[1] > pert_size_y - 1)
            pert_index[1] = pert_size_y - 1;
          if (pert_index[2] > pert_size_z - 1)
            pert_index[2] = pert_size_z - 1;

          //printf("pert x, pert y, pert z: %" ISYM " %" ISYM " %" ISYM "\n", pert_index[0], pert_index[1], pert_index[2]);

          BaryonField[Vel1Num][cell_index] +=
              turbulence_field_vx[pert_index[2]][pert_index[1]][pert_index[0]];
          BaryonField[Vel2Num][cell_index] +=
              turbulence_field_vy[pert_index[2]][pert_index[1]][pert_index[0]];
          BaryonField[Vel3Num][cell_index] +=
              turbulence_field_vz[pert_index[2]][pert_index[1]][pert_index[0]];
        }

        if (HydroMethod != Zeus_Hydro) {
          const Real vx_tot = BaryonField[Vel1Num][cell_index];
          const Real vy_tot = BaryonField[Vel2Num][cell_index];
          const Real vz_tot = BaryonField[Vel3Num][cell_index];
          BaryonField[TENum][cell_index] +=
              Real(0.5) * (vx_tot * vx_tot + vy_tot * vy_tot + vz_tot * vz_tot);
        }

        // Set up the chemistry.
        if (TestProblemData.UseMetallicityField > 0 && MetalNum >= 0)
          BaryonField[MetalNum][cell_index] =
              BaryonField[DensNum][cell_index] * TestProblemData.MetallicityField_Fraction;

        /* set multispecies values --- EVERYWHERE, not just inside the sphere radius! */

        if (TestProblemData.MultiSpecies) {
          BaryonField[HIINum][cell_index] = TestProblemData.HII_Fraction *
                                            TestProblemData.HydrogenFractionByMass *
                                            BaryonField[DensNum][cell_index];

          BaryonField[HeIINum][cell_index] = TestProblemData.HeII_Fraction *
                                             BaryonField[DensNum][cell_index] *
                                             (1.0 - TestProblemData.HydrogenFractionByMass);

          BaryonField[HeIIINum][cell_index] = TestProblemData.HeIII_Fraction *
                                              BaryonField[DensNum][cell_index] *
                                              (1.0 - TestProblemData.HydrogenFractionByMass);

          BaryonField[HeINum][cell_index] =
              (1.0 - TestProblemData.HydrogenFractionByMass) * BaryonField[DensNum][cell_index] -
              BaryonField[HeIINum][cell_index] - BaryonField[HeIIINum][cell_index];

          if (TestProblemData.MultiSpecies > 1) {
            BaryonField[HMNum][cell_index] =
                TestProblemData.HM_Fraction * BaryonField[HIINum][cell_index];

            BaryonField[H2INum][cell_index] = TestProblemData.H2I_Fraction *
                                              BaryonField[0][cell_index] *
                                              TestProblemData.HydrogenFractionByMass;

            BaryonField[H2IINum][cell_index] =
                TestProblemData.H2II_Fraction * 2.0 * BaryonField[HIINum][cell_index];
          }

          // HI density is calculated by subtracting off the various ionized fractions
          // from the total
          BaryonField[HINum][cell_index] =
              TestProblemData.HydrogenFractionByMass * BaryonField[0][cell_index] -
              BaryonField[HIINum][cell_index];
          if (MultiSpecies > 1)
            BaryonField[HINum][cell_index] -=
                (BaryonField[HMNum][cell_index] + BaryonField[H2IINum][cell_index] +
                 BaryonField[H2INum][cell_index]);

          // Electron "density" (remember, this is a factor of m_p/m_e scaled from the 'normal'
          // density for convenience) is calculated by summing up all of the ionized species.
          // The factors of 0.25 and 0.5 in front of HeII and HeIII are to fix the fact that we're
          // calculating mass density, not number density (because the BaryonField values are 4x as
          // heavy for helium for a single electron)
          BaryonField[DeNum][cell_index] = BaryonField[HIINum][cell_index] +
                                           0.25 * BaryonField[HeIINum][cell_index] +
                                           0.5 * BaryonField[HeIIINum][cell_index];
          if (MultiSpecies > 1)
            BaryonField[DeNum][cell_index] +=
                0.5 * BaryonField[H2IINum][cell_index] - BaryonField[HMNum][cell_index];

          // Set deuterium species (assumed to be a negligible fraction of the total, so not
          // counted in the conservation)
          if (TestProblemData.MultiSpecies > 2) {
            BaryonField[DINum][cell_index] =
                TestProblemData.DeuteriumToHydrogenRatio * BaryonField[HINum][cell_index];
            BaryonField[DIINum][cell_index] =
                TestProblemData.DeuteriumToHydrogenRatio * BaryonField[HIINum][cell_index];
            BaryonField[HDINum][cell_index] =
                0.75 * TestProblemData.DeuteriumToHydrogenRatio * BaryonField[H2INum][cell_index];
          }

        }  // if(TestProblemData.MultiSpecies)

      }  //End loop over i
    }  //End loop over j
  }  //End loop over k

  enzo::print("Finished setting grid values.\n");

  // Free the turbulent velocity array
  if (RotatingSphereUseTurbulence) {
    for (int j = 0; j < pert_size_z; j++) {
      for (int i = 0; i < pert_size_y; i++) {
        delete[] turbulence_field_vx[j][i];
        delete[] turbulence_field_vy[j][i];
        delete[] turbulence_field_vz[j][i];
      }

      delete[] turbulence_field_vx[j];
      delete[] turbulence_field_vy[j];
      delete[] turbulence_field_vz[j];
    }

    delete[] turbulence_field_vx;
    delete[] turbulence_field_vy;
    delete[] turbulence_field_vz;
  }

  enzo::print("All finished initializing this grid.\n");

  // Done with initialization
  if (debug) {
    enzo::print("Exiting RotatingSphereInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}

/* Get the density at radius r
 *
 * Inputs:
 *   r: radius in code units
 *   core_radius: core_radius in code units
 *   core_density: core_density in code units
 *   core_exponent: The core density exponent
 *   outer_exponent: The power law exponent outside of the core
 *   redshift: The redshift
 *
 * Returns:
 *   The density at r in code units
 */
Real get_gas_density(Real r, Real core_radius, Real core_density, Real core_exponent,
                     Real outer_exponent, Real redshift) {
  Real r_hat, dens, critical_density;

  r_hat = r / core_radius;

  dens =
      core_density * pow(r_hat, -core_exponent) * pow(1.0 + r_hat, core_exponent - outer_exponent);
  critical_density = get_critical_density(redshift);

  if (dens < critical_density)
    dens = critical_density;

  return dens;
}

/* Get the density derivative at radius r
 *
 * Inputs:
 *   r: radius in code units
 *   core_radius: core_radius in code units
 *   core_density: core_density in code units
 *   core_exponent: The core density exponent
 *   outer_exponent: The power law exponent outside of the core
 *   redshift: The redshift
 *
 * Returns:
 *   The density derivative d_rho/dr at r in code units
 */
Real get_drhodr(Real r, Real core_radius, Real core_density, Real core_exponent,
                Real outer_exponent, Real redshift) {
  Real r_hat, density, critical_density;
  r_hat = r / core_radius;

  // Need to calculate density to check if we are outside the sphere.
  density = get_gas_density(r, core_radius, core_density, core_exponent, outer_exponent, redshift);
  critical_density = get_critical_density(redshift);

  if (density > critical_density) {
    return -(core_density / core_radius) * pow(r_hat, -core_exponent) *
           pow(1.0 + r_hat, core_exponent - outer_exponent) *
           (core_exponent / r_hat + (outer_exponent - core_exponent) / (1.0 + r_hat));
  }

  else
    return 0;
}

/* Get the temperature at radius r
 *
 * Inputs:
 *   r: radius in code units
 *   core_radius: core_radius in code units
 *   core_density: core_density in code units
 *   core_exponent: The core density exponent
 *   outer_exponent: The power law exponent outside of the core
 *   redshift: The redshift
 *   exterior_temperature: The temperature outside the sphere
 *
 * Returns:
 *   The temperature in K
 */
Real get_gas_temperature(Real r, Real core_radius, Real core_density, Real core_exponent,
                         Real outer_exponent, Real redshift, Real exterior_temperature) {
  Real critical_density, core_boundary_temperature, core_outer_density, density, sphere_radius;

  // Figure out the sphere radius
  critical_density = get_critical_density(redshift);
  sphere_radius = core_radius * pow(core_density / critical_density, 1.0 / outer_exponent);

  // Inside the core, integrate to find the temperature for HSE.
  core_outer_density = get_gas_density(core_radius, core_radius, core_density, core_exponent,
                                       outer_exponent, redshift);
  core_boundary_temperature =
      exterior_temperature * pow(core_outer_density / critical_density, Gamma - 1.0);

  if (r < core_radius) {
    return integrate_temperature(core_radius, r, core_boundary_temperature, RS_INTEGRATION_INTERVAL,
                                 core_radius, core_density, core_exponent, outer_exponent, redshift,
                                 exterior_temperature);
  }

  // Outside of the core, temperature increases adiabatically
  else if (r < sphere_radius) {
    density =
        get_gas_density(r, core_radius, core_density, core_exponent, outer_exponent, redshift);
    return exterior_temperature * pow(density / critical_density, Gamma - 1.0);
  }

  // Outside of the sphere, temperature is constant.
  else {
    return exterior_temperature;
  }
}

/* Uses numerical integration to integrate the temperature derivative from
 * radius r1 to radius r2. Returns the temperature for HSE.
 *
 * Inputs:
 *   r1: The starting radius
 *   r2: The end radius
 *   T1: The temperature at r1
 *   dr: The radial step.
 *
 * Returns:
 *   The temperature at r2 in K
 */
Real integrate_temperature(Real r1, Real r2, Real T1, Real dr, Real core_radius, Real core_density,
                           Real core_exponent, Real outer_exponent, Real redshift,
                           Real exterior_temperature) {
  Real T = T1;
  Real r = r1;

  // Check that the input is valid
  if (r1 < r2) {
    enzo::print("Error! r2 must be less than r1.");
    return 0;
  }

  // Do the integration
  while (r > r2) {
    T = rk4(&dTdr, T, r, -dr, core_radius, core_density, core_exponent, outer_exponent, redshift,
            exterior_temperature);
    r -= dr;
  }

  return T;
}

/* RK4 function for numerical integration
 * Arguments:
 *    dydt: A function pointer to the derivative function
 *    y: The dependent variable at the start of the interval y(t)
 *    t: The independent variable at the beginning of the interval
 *    dt: The step size
 *
 * Returns:
 *    y(t+dt)
 */
Real rk4(Real (*dydt)(Real r, Real T, Real core_radius, Real core_density, Real core_exponent,
                      Real outer_exponent, Real redshift, Real exterior_temperature),
         Real T, Real r, Real dr, Real core_radius, Real core_density, Real core_exponent,
         Real outer_exponent, Real redshift, Real exterior_temperature) {
  Real k1, k2, k3, k4;

  k1 = (*dydt)(r, T, core_radius, core_density, core_exponent, outer_exponent, redshift,
               exterior_temperature);
  k2 = (*dydt)(r + 0.5 * dr, T + 0.5 * dr * k1, core_radius, core_density, core_exponent,
               outer_exponent, redshift, exterior_temperature);
  k3 = (*dydt)(r + 0.5 * dr, T + 0.5 * dr * k2, core_radius, core_density, core_exponent,
               outer_exponent, redshift, exterior_temperature);
  k4 = (*dydt)(r + dr, T + dr * k3, core_radius, core_density, core_exponent, outer_exponent,
               redshift, exterior_temperature);

  return T + dr * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
}

/* Radial derivative of the temperature
 *
 * Inputs:
 *   r: The radius in code units
 *   T: The temperature at that radius in K
 *   core_radius: core_radius in code units
 *   core_density: core_density in code units
 *   core_exponent: The core density exponent
 *   outer_exponent: The power law exponent outside of the core
 *   redshift: The redshift
 *   exterior_temperature: The temperature outside the sphere
 *
 * Returns:
 *   dT/dr at r
 */
Real dTdr(Real r, Real T, Real core_radius, Real core_density, Real core_exponent,
          Real outer_exponent, Real redshift, Real exterior_temperature) {
  Real density, grav_accel, drhodr;
  Real amu_code, kb_code;

  // Get the units
  Real DensityUnits, LengthUnits, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  double MassUnits;
  FLOAT Time = 0.0;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  // Convert the atomic mass unit (in g) to code units
  amu_code = AMU_CGS / (DensityUnits * pow(LengthUnits, 3.0));

  // Convert kb (in cm^2 g s^-2 K^-1) to code units
  kb_code = kboltz / (pow(LengthUnits, 5.0) * DensityUnits / pow(TimeUnits, 2.0));

  density = get_gas_density(r, core_radius, core_density, core_exponent, outer_exponent, redshift);
  grav_accel = get_grav_accel(r);
  drhodr = get_drhodr(r, core_radius, core_density, core_exponent, outer_exponent, redshift);

  return (1.0 / density) * (Mu * amu_code * density * grav_accel / kb_code - T * drhodr);
}

/* Get the gravitational acceleration at radius r due to the dark matter.
 * Currently does not include potential due to gas, which is valid if the gas
 * density is much less than the dark matter density.
 *
 * Inputs:
 *   r: The radius in code units
 *
 * Returns:
 *   The acceleration in code units.
 */
Real get_grav_accel(Real r) {
  Real dm_mass;

  // Get the units
  Real DensityUnits, LengthUnits, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  double MassUnits;
  FLOAT Time = 0.0;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  // Calculate G (in cm^3 g^-1 s^-2) code units
  Real g_code;
  g_code = GravConst * DensityUnits * pow(TimeUnits, 2.0);

  dm_mass = PointSourceGravityConstant *
            (log(1.0 + r / PointSourceGravityCoreRadius) - r / (r + PointSourceGravityCoreRadius)) /
            (log(2.0) - 0.5);

  return -g_code * dm_mass / pow(r, 2.0);
}

/* Computes the critical density of the universe at a given redshift.
 *
 * Inputs:
 *   redshift: The redshift
 *
 * Returns:
 *   The critical density at r in code units
 */
Real get_critical_density(Real redshift) {
  // Get the units
  Real DensityUnits, LengthUnits, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  double MassUnits;
  FLOAT Time = 0.0;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  // Calculate G (in cm^3 g^-1 s^-2) code units
  Real g_code, h_code;
  g_code = GravConst / (1.0 / (DensityUnits * pow(TimeUnits, 2.0)));

  h_code = HUBBLE_CONSTANT_NOW * (km_cm / Mpc_cm);  // Now in cgs
  h_code *= TimeUnits;                              // Now in code units

  Real E = sqrt(OMEGA_MATTER * pow(1.0 + redshift, 3.0) + OMEGA_LAMBDA);

  return 3.0 * pow(h_code * E, 2.0) / (8.0 * pi * g_code);
}

/* Integrates the gas density and dark matter profile to find the gas mass,
 * the total mass, and the binding energy of the gas enclosed within a given
 * radius.
 *
 * Inputs:
 *
 * Returns:
 *   An array containing the gas mass, total mass, and binding energy of the
 *   gas.
 */
Real *integrate_mass_energy(Real r_final, Real core_radius, Real core_density, Real core_exponent,
                            Real outer_exponent, Real redshift) {
  Real dr = RS_INTEGRATION_INTERVAL;
  Real r = RS_INTEGRATION_INTERVAL;

  Real *mass_energy = new Real[3];

  mass_energy[0] = (4.0 * pi * core_density) * pow(r, 3.0) * pow(r / core_radius, -core_exponent) /
                   (3.0 - core_exponent);
  mass_energy[1] = PointSourceGravityConstant *
                   (log((r + PointSourceGravityCoreRadius) / PointSourceGravityCoreRadius) -
                    r / (r + PointSourceGravityCoreRadius)) /
                   (log(2) - 0.5);
  mass_energy[2] = 0.0;  // Not important

  while (r < r_final) {
    if (r + dr > r_final)
      dr = r_final - r;

    mass_energy_rk4(r, &mass_energy_derivs, mass_energy, core_radius, core_density, core_exponent,
                    outer_exponent, redshift, dr);
    r += dr;
  }

  return mass_energy;
}

/* This is the rk4 function for the mass/energy integration.
 * Unlike the other rk4 function, this one solves a system of two
 * equations simultaniously. I'm sure that someone could come up with
 * a more compact and/or more general way to do this, but this method
 * works.
 *
 * Inputs:
 *   r: The outer limit of integration.
 *   derivs: A function which returns an array of derivatives.
 *   mass_energy: The array of gas mass, total mass, and binding energy
 *                enclosed within r.
 *   core_radius: The radius of the core in code units
 *   core_density: The scale density of the core in code units.
 *   core_exponent: The power law index in the core
 *   outer_exponent: The power law index outside of the core
 *   redshift: The redshift of the simulation
 *   dr: The integration interval
 *
 * Returns:
 *   Does not return- modifies the array in place.
 */

void mass_energy_rk4(Real r,
                     Real *(*derivs)(Real r, Real *mass_energy, Real core_radius, Real core_density,
                                     Real core_exponent, Real outer_exponent, Real redshift),
                     Real *mass_energy, Real core_radius, Real core_density, Real core_exponent,
                     Real outer_exponent, Real redshift, Real dr) {
  Real temp_mass_energy[3];

  Real k1[3];
  Real k2[3];
  Real k3[3];
  Real k4[3];

  Real *temp_derivs;

  temp_mass_energy[0] = mass_energy[0];
  temp_mass_energy[1] = mass_energy[1];
  temp_mass_energy[2] = mass_energy[2];

  // Calculate k1
  temp_derivs = (*derivs)(r, temp_mass_energy, core_radius, core_density, core_exponent,
                          outer_exponent, redshift);

  k1[0] = temp_derivs[0];
  k1[1] = temp_derivs[1];
  k1[2] = temp_derivs[2];

  delete[] temp_derivs;

  // Calculate k2
  temp_mass_energy[0] = mass_energy[0] + 0.5 * dr * k1[0];
  temp_mass_energy[1] = mass_energy[1] + 0.5 * dr * k1[1];
  temp_mass_energy[2] = mass_energy[2] + 0.5 * dr * k1[2];

  temp_derivs = (*derivs)(r + 0.5 * dr, temp_mass_energy, core_radius, core_density, core_exponent,
                          outer_exponent, redshift);

  k2[0] = temp_derivs[0];
  k2[1] = temp_derivs[1];
  k2[2] = temp_derivs[2];

  delete[] temp_derivs;

  // Calculate k3
  temp_mass_energy[0] = mass_energy[0] + 0.5 * dr * k2[0];
  temp_mass_energy[1] = mass_energy[1] + 0.5 * dr * k2[1];
  temp_mass_energy[2] = mass_energy[2] + 0.5 * dr * k2[2];

  temp_derivs = (*derivs)(r + 0.5 * dr, temp_mass_energy, core_radius, core_density, core_exponent,
                          outer_exponent, redshift);

  k3[0] = temp_derivs[0];
  k3[1] = temp_derivs[1];
  k3[2] = temp_derivs[2];

  delete[] temp_derivs;

  // Calculate k4
  temp_mass_energy[0] = mass_energy[0] + dr * k3[0];
  temp_mass_energy[1] = mass_energy[1] + dr * k3[1];
  temp_mass_energy[2] = mass_energy[2] + dr * k3[2];

  temp_derivs = (*derivs)(r + dr, temp_mass_energy, core_radius, core_density, core_exponent,
                          outer_exponent, redshift);

  k4[0] = temp_derivs[0];
  k4[1] = temp_derivs[1];
  k4[2] = temp_derivs[2];

  delete[] temp_derivs;

  // Compute the new value of the masses and energies.
  mass_energy[0] += (1.0 / 6.0) * dr * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
  mass_energy[1] += (1.0 / 6.0) * dr * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
  mass_energy[2] += (1.0 / 6.0) * dr * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]);
}

/* Calculates the gas mass, total mass, and binding energy derivatives at radius r
 *
 * Inputs:
 *   r: The radius in code units
 *   mass_energy: Array containing gas mass, total mass, and binding energy in code units.
 *   core_radius: core_radius in code units
 *   core_density: core_density in code units
 *   core_exponent: The core density exponent
 *   outer_exponent: The power law exponent outside of the core
 *   redshift: The redshift
 *
 * Returns:
 *   An array of the derivatives at r.
 */
Real *mass_energy_derivs(Real r, Real *mass_energy, Real core_radius, Real core_density,
                         Real core_exponent, Real outer_exponent, Real redshift) {
  // Get the units
  Real DensityUnits, LengthUnits, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  double MassUnits;
  FLOAT Time = 0.0;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           Time);

  // Calculate G (in cm^3 g^-1 s^-2) code units
  Real g_code;
  g_code = GravConst * DensityUnits * pow(TimeUnits, 2.0);

  // Calculate the dark matter density at r
  Real dm_scale_density, rho_dm, r_hat;

  r_hat = r / PointSourceGravityCoreRadius;
  dm_scale_density = PointSourceGravityConstant /
                     (4.0 * pi * pow(PointSourceGravityCoreRadius, 3.0) * (log(2.0) - 0.5));
  rho_dm = dm_scale_density * pow(r_hat, -1.0) * pow(1.0 + r_hat, -2.0);

  // Calculate the derivatives
  Real *derivs = new Real[3];

  derivs[0] =
      4.0 * pi * pow(r, 2.0) *
      get_gas_density(r, core_radius, core_density, core_exponent, outer_exponent, redshift);
  derivs[1] =
      4.0 * pi * pow(r, 2.0) *
      (get_gas_density(r, core_radius, core_density, core_exponent, outer_exponent, redshift) +
       rho_dm);
  derivs[2] =
      -g_code * mass_energy[1] * 4.0 * pi * r *
      get_gas_density(r, core_radius, core_density, core_exponent, outer_exponent, redshift);

  return derivs;
}
