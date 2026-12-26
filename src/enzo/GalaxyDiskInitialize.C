/***********************************************************************
/
/  INITIALIZE ISOLATED DISK GALAXY
/
/  written by: Peng Wang
/  date:       September, 2007
/  modified1:
/
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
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
#include "phys_constants.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

// Initializes one or more isolated disk galaxies embedded in dark-matter/gas halos
// (up to MAX_SPHERES halos, controlled by NumberOfHalos).
//
// Governing Physics & Units:
//   Obtains CGS-to-code units via GetUnits (Time = 1), computing MagneticUnits =
//   sqrt(4 * pi * DensityUnits) * VelocityUnits and PressureUnits = DensityUnits *
//   VelocityUnits^2. When UsePhysicalUnit is enabled, converts densities, HaloAngVel, and
//   HaloMagneticField to code units. Populates global HaloVirialRadius, HaloConcentration,
//   and HaloCentralDensity from halo 0, and derives IsothermalSoundSpeed from
//   DiskTemperature[0] (using effective gamma = 1 for EOSType == 3) if unset.
//
// Algorithm Steps:
//   Step 1: Initialize halo/disk defaults and parse GalaxyDisk parameters from fptr.
//   Step 2: Scale physical units, set global halo state, and derive IsothermalSoundSpeed.
//   Step 3: Initialize TopGrid and refine AMR hierarchy at start when RefineAtStart is set.
//   Step 4: Register HydroRK baryon, MHD, species, and RT global field schema.
//
// Residency & Invariants:
//   Runs across all MPI ranks; RefineHierarchyAtStart populates newly created child grids
//   per level via GalaxyDiskInitializeGrid.
int GalaxyDiskInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                         TopGridData &MetaData) {
  // Step 1: Initialize halo/disk defaults and parse GalaxyDisk parameters from fptr.

  char line[MAX_LINE_LENGTH];
  int dim, ret, sphere;

  /* set default parameters */

  int NumberOfHalos = 1;
  int RefineAtStart = TRUE;
  int UseParticles = FALSE, UseGas = TRUE;
  Real MediumTemperature = 1000, MediumDensity = 1.0;
  int GalaxyType[MAX_SPHERES];
  Real HaloDensity[MAX_SPHERES], HaloTemperature[MAX_SPHERES],
      HaloVelocity[MAX_SPHERES][MAX_DIMENSION], HaloSpin[MAX_SPHERES], HaloAngVel[MAX_SPHERES],
      DiskDensity[MAX_SPHERES], DiskTemperature[MAX_SPHERES], DiskMassFraction[MAX_SPHERES],
      DiskFlaringParameter[MAX_SPHERES], UniformVelocity[MAX_DIMENSION];
  FLOAT HaloRadius[MAX_SPHERES], HaloCoreRadius[MAX_SPHERES],
      HaloPosition[MAX_SPHERES][MAX_DIMENSION], DiskRadius[MAX_SPHERES], DiskHeight[MAX_SPHERES];
  Real HaloMagneticField = 0.0;

  for (sphere = 0; sphere < MAX_SPHERES; sphere++) {
    HaloRadius[sphere] = 1.0;
    HaloCoreRadius[sphere] = 0.1;
    HaloDensity[sphere] = 1.0;
    HaloSpin[sphere] = 0.05;
    HaloTemperature[sphere] = 1.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      HaloPosition[sphere][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
      HaloVelocity[sphere][dim] = 0;
    }
    GalaxyType[sphere] = 0;
    DiskMassFraction[sphere] = 0.;
    DiskFlaringParameter[sphere] = 10.;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    UniformVelocity[dim] = 0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "NumberOfHalos", NumberOfHalos);
    ret += enzo::read_param(line, "RefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "UseParticles", UseParticles);
    ret += enzo::read_param(line, "UseGas", UseGas);
    ret += enzo::read_param(line, "MediumTemperature", MediumTemperature);
    ret += enzo::read_param(line, "MediumDensity", MediumDensity);
    ret += enzo::read_param(line, "HaloMagneticField", HaloMagneticField);
    ret += enzo::read_param_array(line, "UniformVelocity", UniformVelocity, 3);
    ret += enzo::read_param_indexed(line, "GalaxyType", GalaxyType);
    ret += enzo::read_param_indexed(line, "HaloRadius", HaloRadius);
    ret += enzo::read_param_indexed(line, "HaloCoreRadius", HaloCoreRadius);
    ret += enzo::read_param_indexed(line, "HaloDensity", HaloDensity);
    ret += enzo::read_param_indexed(line, "HaloTemperature", HaloTemperature);
    ret += enzo::read_param_indexed(line, "HaloAngVel", HaloAngVel);
    ret += enzo::read_param_indexed(line, "HaloSpin", HaloSpin);
    ret += enzo::read_param_indexed_array(line, "HaloPosition", HaloPosition);
    ret += enzo::read_param_indexed_array(line, "HaloVelocity", HaloVelocity);
    ret += enzo::read_param_indexed(line, "DiskRadius", DiskRadius);
    ret += enzo::read_param_indexed(line, "DiskHeight", DiskHeight);
    ret += enzo::read_param_indexed(line, "DiskDensity", DiskDensity);
    ret += enzo::read_param_indexed(line, "DiskTemperature", DiskTemperature);

    ret += enzo::read_param_indexed(line, "DiskMassFraction", DiskMassFraction);

    ret += enzo::read_param_indexed(line, "DiskFlaringParameter", DiskFlaringParameter);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "GalaxyDisk") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Scale physical units, set global halo state, and derive IsothermalSoundSpeed.
  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 1);
  Real MagneticUnits = sqrt(DensityUnits * 4.0 * M_PI) * VelocityUnits;
  Real PressureUnits = DensityUnits * pow(VelocityUnits, 2);

  enzo::print("denu={:g}, velu={:g}, timeu={:g}, tempu={:g}, lenu={:g}, bu={:g}, presu={:g}\n",
              DensityUnits, VelocityUnits, TimeUnits, TemperatureUnits, LengthUnits, MagneticUnits,
              PressureUnits);

  enzo::print("timeu={:g}(year)\n", TimeUnits / enzo::phys::yr_s);
  enzo::print("temp={:g}, diskmassf={:g} diskflarF={:g} radius={}, height={}, density={:g}\n",
              DiskTemperature[0], DiskMassFraction[0], DiskFlaringParameter[0],
              enzo::full_prec(DiskRadius[0]), enzo::full_prec(DiskHeight[0]), DiskDensity[0]);

  if (UsePhysicalUnit) {
    MediumDensity /= DensityUnits;
    for (int sphere = 0; sphere < NumberOfHalos; sphere++) {
      HaloDensity[sphere] /= DensityUnits;
      HaloAngVel[sphere] *= TimeUnits;
      DiskDensity[sphere] /= DensityUnits;
    }
    HaloMagneticField /= MagneticUnits;
    enzo::print("halodensity={:g}\n", HaloDensity[0]);
  }

  HaloVirialRadius = HaloRadius[0] * LengthUnits;
  HaloConcentration = HaloVirialRadius / HaloCoreRadius[0] / LengthUnits;
  HaloCentralDensity = HaloDensity[0] * DensityUnits;

  if (DiskTemperature[0] > 0 && IsothermalSoundSpeed <= 0) {
    double tgamma = Gamma;
    if (EOSType == 3)
      tgamma = 1.;
    double c_s = sqrt(tgamma / Mu / mh * kboltz * DiskTemperature[0]) / VelocityUnits;
    enzo::print("IsothermalSoundSpeed was not set.\n");
    enzo::print(
        "Setting IsothermalSoundSpeed based on DiskTemperature[0]={:g} K to {:g} ({:g} in code "
        "units)\n",
        DiskTemperature[0], c_s * VelocityUnits, c_s);
    IsothermalSoundSpeed = c_s;
  }

  // Step 3: Initialize TopGrid and refine AMR hierarchy at start when RefineAtStart is set.

  if (TopGrid.GridData->GalaxyDiskInitializeGrid(
          NumberOfHalos, HaloRadius, HaloCoreRadius, HaloDensity, HaloTemperature, HaloPosition,
          HaloSpin, HaloVelocity, HaloAngVel, HaloMagneticField, DiskRadius, DiskHeight,
          DiskDensity, DiskTemperature, DiskMassFraction, DiskFlaringParameter, GalaxyType,
          UseParticles, UseGas, UniformVelocity, MediumTemperature, MediumDensity, 0) == FAIL) {
    enzo::print(stderr, "Error in GalaxyDiskInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int child_level) {
          if (g->GalaxyDiskInitializeGrid(
                  NumberOfHalos, HaloRadius, HaloCoreRadius, HaloDensity, HaloTemperature,
                  HaloPosition, HaloSpin, HaloVelocity, HaloAngVel, HaloMagneticField, DiskRadius,
                  DiskHeight, DiskDensity, DiskTemperature, DiskMassFraction, DiskFlaringParameter,
                  GalaxyType, UseParticles, UseGas, UniformVelocity, MediumTemperature,
                  MediumDensity, child_level) == FAIL) {
            enzo::print(stderr, "Error in GalaxyDiskInitializeGrid.\n");
            return FAIL;
          }
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  // Step 4: Register HydroRK baryon, MHD, species, and RT global field schema.

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.use_gas = (UseGas != 0);
  schema_opts.include_mhd = true;
  schema_opts.include_phip = true;
  schema_opts.include_species = true;
  schema_opts.include_rt = true;
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  return SUCCESS;
}
