/***********************************************************************
/
/  INITIALIZE A SUPERNOVA EXPLOSION FROM A RESTART CALCULATION
/
/  written by: Greg Bryan
/  date:       February, 2000
/  modified1:
/
/  PURPOSE:  This routine reads in a previously generated output file
/            (presumably from a cosmology calculation), and then
/            initializes a supernova explosion in the center.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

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
#include "EnzoProblemInitHelpers.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "fortran.def"
#include "phys_constants.h"

/* function prototypes */

void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
int Group_ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
                      ExternalBoundary *Exterior, Real *Initialdt, bool ReadParticlesOnly = false);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);

// Problem initializer that restarts from a checkpoint snapshot (SupernovaRestartName),
// injects a uniform spherical supernova remnant at SupernovaRestartEjectaCenter, and
// projects the updated solution up the AMR hierarchy.
//
// Physics & unit conversion: Converts SupernovaRestartEjectaMass (M_sun if comoving),
// SupernovaRestartEjectaRadius (pc if comoving), and SupernovaRestartEjectaEnergy (10^51 erg
// if comoving) into code density M / ((4/3) pi R^3) and specific internal energy E / M using
// GetUnits() at the snapshot Time (otherwise inputs are already in code units).
//
// Algorithm steps:
//   Step 1: Set default ejecta parameters and parse SupernovaRestart* inputs from fptr.
//   Step 2: Read restart snapshot, build LevelArray, and convert ejecta to code units.
//   Step 3: Inject ejecta across all AMR levels, project to parents, and log on root.
//
// MPI / OpenMP / GPU: Collective across all MPI ranks (Group_ReadAllData and
// ProjectHierarchyToParents); only ROOT_PROCESSOR echoes status/parameters. CPU-only setup.
int SupernovaRestartInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, ExternalBoundary &Exterior) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, level, ret;
  Real dummyf;
  // Step 1: Set default ejecta parameters and parse SupernovaRestart* inputs from fptr.

  Real SupernovaRestartEjectaMass = 1.0;    // in solar masses
  Real SupernovaRestartEjectaRadius = 1.0;  // in pc
  Real SupernovaRestartEjectaEnergy = 1.0;  // in 10^51 erg
  FLOAT SupernovaRestartEjectaCenter[MAX_DIMENSION];
  int SupernovaRestartColourField = FALSE;

  char *SupernovaRestartName = NULL;

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    SupernovaRestartEjectaCenter[dim] = FLOAT_UNDEFINED;

  /* Error check. */

  /* Read input from file. */

  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* Read parameters */

    ret += enzo::read_param(line, "SupernovaRestartEjectaMass", SupernovaRestartEjectaMass);
    ret += enzo::read_param(line, "SupernovaRestartEjectaRadius", SupernovaRestartEjectaRadius);
    ret += enzo::read_param(line, "SupernovaRestartEjectaEnergy", SupernovaRestartEjectaEnergy);
    ret += enzo::read_param_array(line, "SupernovaRestartEjectaCenter",
                                  SupernovaRestartEjectaCenter, 3);
    ret += enzo::read_param(line, "SupernovaRestartColourField", SupernovaRestartColourField);

    if (enzo::read_param_str(line, "SupernovaRestartName", dummy, MAX_LINE_LENGTH) == 1)
      SupernovaRestartName = dummy;

    /* If the dummy char space was used, then make another. */

    if (dummy[0] != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      dummy[0] = 0;
      ret++;
    }

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "SupernovaRestart") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* More error checking. */

  if (SupernovaRestartName == NULL) {
    ENZO_FAIL("Missing restart file name.\n");
  }

  // Step 2: Read restart snapshot, build LevelArray, and convert ejecta to code units.

  if (debug)
    enzo::print("reading restart parameter file {}\n", SupernovaRestartName);
  if (Group_ReadAllData(SupernovaRestartName, &TopGrid, MetaData, &Exterior, &dummyf) == FAIL) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      ENZO_VFAIL("Error in ParameterFile {}.\n", SupernovaRestartName)
  }
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stderr, "Successfully read restart file {}.\n", SupernovaRestartName);

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    LevelArray[level] = NULL;
  AddLevel(LevelArray, &TopGrid, 0);  // recursively add levels

  /* Convert Mass, Radius and Energy into code units of density, radius
     and thermal energy (by assuming mass and energy is evenly distributed
     within radius).
     If comoving coordinate is set then assume mass is in solar units,
     radius in pc, and energy in 10^51 erg; otherwise do no conversion.*/

  double MassConversion = 1, LengthConversion = 1, EnergyConversion = 1;
  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1;

  FLOAT Time = TopGrid.GridData->ReturnTime();
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    LengthConversion = pc_cm;    // pc
    MassConversion = SolarMass;  // solar masses
    EnergyConversion = 1.0e51;   // 10^51 erg
  }

  Real EjectaRadius = SupernovaRestartEjectaRadius * LengthConversion;
  Real EjectaDensity =
      SupernovaRestartEjectaMass * MassConversion / (4.0 / 3.0 * pi * enzo::pow(EjectaRadius, 3));
  Real EjectaThermalEnergy = SupernovaRestartEjectaEnergy * EnergyConversion /
                             (SupernovaRestartEjectaMass * MassConversion);

  EjectaRadius /= LengthUnits;
  EjectaDensity /= DensityUnits;
  EjectaThermalEnergy /= VelocityUnits * VelocityUnits;

  if (debug) {
    enzo::print("SupernovaRestart: initial T = {:g} K\n",
                EjectaThermalEnergy * TemperatureUnits * (Gamma - 1.0) * 0.6);
    enzo::print("SupernovaRestart: r (code units) = {:g}\n", EjectaRadius);
    enzo::print("SupernovaRestart: density (code units) = {:g}\n", EjectaDensity);
  }

  // Step 3: Inject ejecta across all hierarchy levels, project to parents, and log.

  LevelHierarchyEntry *Temp, *Temp2;
  int NumberOfCellsSet = 0;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    Temp = LevelArray[level];

    while (Temp != NULL) {
      if (Temp->GridData->SupernovaRestartInitialize(
              EjectaDensity, EjectaRadius, EjectaThermalEnergy, SupernovaRestartEjectaCenter,
              SupernovaRestartColourField, &NumberOfCellsSet) == FAIL) {
        ENZO_FAIL("Error in grid->SupernovaRestartInitialize\n");
      }
      Temp = Temp->NextGridThisLevel;
    }
  }
  if (debug)
    enzo::print("SupernovaRestart: NumberOfCellsSet = {}\n", NumberOfCellsSet);

  /* -------------------------------------------------------------------- */
  /* Loop over grid and project solution to parent to maintain consistency. */

  if (enzo::init::ProjectHierarchyToParents(LevelArray, MaximumRefinementLevel) == FAIL) {
    ENZO_FAIL("Error in enzo::init::ProjectHierarchyToParents.\n");
  }
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    Temp = LevelArray[level];
    while (Temp != NULL) {
      Temp2 = Temp->NextGridThisLevel;
      delete Temp;
      Temp = Temp2;
    }
    LevelArray[level] = NULL;
  }

  /* -------------------------------------------------------------------- */
  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "SupernovaRestartEjectaMass   = {:f}\n", SupernovaRestartEjectaMass);
    enzo::print(Outfptr, "SupernovaRestartEjectaRadius = {:f}\n", SupernovaRestartEjectaRadius);
    enzo::print(Outfptr, "SupernovaRestartEjectaEnergy = {:f}\n", SupernovaRestartEjectaEnergy);
    enzo::print(Outfptr, "SupernovaRestartEjectaCenter = ");
    WriteListOfFloats(Outfptr, MetaData.TopGridRank, SupernovaRestartEjectaCenter);
    enzo::print(Outfptr, "SupernovaRestartColourField  = {}\n", SupernovaRestartColourField);
    enzo::print(Outfptr, "SupernovaRestartName         = {}\n", SupernovaRestartName);
  }

  /* Clean up. */

  delete[] dummy;

  return SUCCESS;
}
