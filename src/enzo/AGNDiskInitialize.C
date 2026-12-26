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
#include "EnzoPhysConstants.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/*
 * Purpose: Initializes an idealized AGN accretion-disk test problem on TopGrid
 * and optional AMR subgrids, optionally converting physical density (g/cm^3) and
 * temperature (K) inputs to code units via GetUnits() at reference time t = 1.
 * Sets up Hydro-RK + MHD + species + RT + gravitational-potential field schema.
 * Residency: CPU-only initialization executed across all MPI ranks.
 */
int AGNDiskInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  int RefineAtStart = 0;
  int DiskType = 1, BlackHoleType = 0;
  Real DiskDensity = 1.0, DiskTemperature = 1.0, BlackHoleMass = 0.0;
  FLOAT DiskRadius = 1.0, DiskHeight = 1.0;
  int UseGas = 1;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */

    enzo::read_param(line, "DiskType", DiskType);
    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "BlackHoleMass", BlackHoleMass);
    enzo::read_param(line, "DiskType", DiskType);
    enzo::read_param(line, "BlackHoleType", BlackHoleType);
    enzo::read_param(line, "UseGas", UseGas);
    enzo::read_param(line, "DiskDensity", DiskDensity);
    enzo::read_param(line, "DiskTemperature", DiskTemperature);
    enzo::read_param(line, "DiskRadius", DiskRadius);
    enzo::read_param(line, "DiskHeight", DiskHeight);

  }  // end input from parameter file

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 1);
  Real MagneticUnits = sqrt(DensityUnits * 4.0 * M_PI) * VelocityUnits;
  Real PressureUnits = DensityUnits * pow(VelocityUnits, 2);

  enzo::print("denu={:g}, velu={:g}, timeu={:g}, tempu={:g}, lenu={:g}, bu={:g}, presu={:g}\n",
              DensityUnits, VelocityUnits, TimeUnits, TemperatureUnits, LengthUnits, MagneticUnits,
              PressureUnits);

  enzo::print("timeu={:g}(year)\n", TimeUnits / enzo::phys::yr_s);
  //printf("temp=%" GSYM", radius=%" GSYM", height=%" GSYM", density=%" GSYM"\n",
  // DiskTemperature[0], DiskRadius[0], DiskHeight[0], DiskDensity[0]);

  if (UsePhysicalUnit) {
    DiskDensity /= DensityUnits;
    DiskTemperature /= TemperatureUnits;
  }

  /* set up grid */

  if (TopGrid.GridData->AGNDiskInitializeGrid(BlackHoleMass, BlackHoleType, DiskType, DiskDensity,
                                              DiskTemperature, DiskRadius, DiskHeight, UseGas,
                                              0) == FAIL) {
    enzo::print(stderr, "Error in GalaxyDiskInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int child_level) {
          if (g->AGNDiskInitializeGrid(BlackHoleMass, BlackHoleType, DiskType, DiskDensity,
                                       DiskTemperature, DiskRadius, DiskHeight, UseGas,
                                       child_level) == FAIL) {
            enzo::print(stderr, "Error in GalaxyDiskInitializeGrid.\n");
            return FAIL;
          }
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.use_gas = (UseGas != 0);
  schema_opts.include_mhd = true;
  schema_opts.include_species = true;
  schema_opts.include_rt = true;
  schema_opts.include_grav_potential = true;
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  return SUCCESS;
}
